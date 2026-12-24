from typing import List, Union
from types import MethodType
import numpy as np

from olga.generation_probability import GenerationProbabilityVJ, GenerationProbabilityVDJ
from olga.utils import nt2codon_rep
from olga.performance.kernels import (
    compute_Pi_L_numba,
    compute_Pi_JinsDJ_given_D_numba,
    compute_Pi_V_insVJ_given_J_numba,
)
from olga.performance import fast_kernels as fk

try:
    import numba as nb
    NUMBA_INSTALLED = True
except ImportError:
    NUMBA_INSTALLED = False


class _MaskResolver:
    """Incremental per-sequence mask resolver with formatting and CSR caching."""

    __slots__ = ('pgen', 'is_v', 'print_warnings', 'default', 'key_to_id',
                 'arrays', 'u_off', 'u_flat', '_built_count')

    def __init__(self, pgen, is_v, print_warnings):
        self.pgen = pgen
        self.is_v = is_v
        self.print_warnings = print_warnings
        self.default = pgen._v_mask_default if is_v else pgen._j_mask_default
        self.key_to_id = {}
        self.arrays = []
        self.u_off = None
        self.u_flat = np.zeros(0, dtype=np.int32)
        self._built_count = 0

    def _resolve_key(self, m):
        if m is None:
            return None
        if type(m) is str:
            return m
        if type(m) is list:
            if len(m) == 1 and type(m[0]) is str:
                return m[0]
            return tuple(m)
        if type(m) is tuple:
            if len(m) == 1 and type(m[0]) is str:
                return m[0]
            return m
        if isinstance(m, str):
            return str(m)
        if isinstance(m, (list, tuple)):
            if len(m) == 1 and isinstance(m[0], str):
                return str(m[0])
            return tuple(m)
        if isinstance(m, np.ndarray):
            if m.size == 1:
                return m.reshape(-1)[0].item()
            return tuple(m.tolist())
        return str(m)

    def _ensure_unique(self):
        cnt = len(self.arrays)
        if self._built_count == cnt:
            return
        u_off = np.zeros(cnt + 1, dtype=np.int64)
        total = 0
        for k, a in enumerate(self.arrays):
            total += len(a)
            u_off[k + 1] = total
        self.u_off = u_off
        self.u_flat = np.concatenate(self.arrays).astype(np.int32, copy=False) if cnt else np.zeros(0, dtype=np.int32)
        self._built_count = cnt

    def prepare_range(self, masks, start, end):
        pgen = self.pgen
        n = end - start
        if n == 0:
            d = self.default
            return d, pgen._empty_off, 1, len(d), len(d)
        key_to_id = self.key_to_id
        arrays = self.arrays
        default = self.default
        is_v = self.is_v
        pw = self.print_warnings
        get = key_to_id.get
        ids_list = None
        block = masks[start:end]
        try:
            ids_list = [key_to_id[m] for m in block]
        except (KeyError, TypeError):
            ids_list = None
        if ids_list is None:
            ids_list = [0] * n
            resolve_key = self._resolve_key
            for k in range(n):
                m = block[k]
                if type(m) is str:
                    key = m
                elif m is None:
                    key = None
                elif (type(m) is list or type(m) is tuple) and len(m) == 1 and type(m[0]) is str:
                    key = m[0]
                else:
                    key = resolve_key(m)
                uid = get(key)
                if uid is None:
                    uid = len(arrays)
                    key_to_id[key] = uid
                    if m is None:
                        arr = default
                    elif is_v:
                        arr = np.asarray(pgen._impl.format_usage_masks(m, None, pw)[0], dtype=np.int32)
                    else:
                        arr = np.asarray(pgen._impl.format_usage_masks(None, m, pw)[1], dtype=np.int32)
                    arrays.append(arr)
                ids_list[k] = uid
        first_id = ids_list[0]
        if ids_list.count(first_id) == n:
            arr = arrays[int(first_id)]
            return arr, pgen._empty_off, 1, len(arr), len(arr)
        ids = np.asarray(ids_list, dtype=np.int32)
        self._ensure_unique()
        lengths = np.diff(self.u_off)
        counts = lengths[ids]
        offsets = np.empty(n + 1, dtype=np.int64)
        offsets[0] = 0
        np.cumsum(counts, out=offsets[1:])
        flat = np.empty(int(offsets[n]), dtype=np.int32)
        fk.build_csr_from_ids(ids, self.u_off, self.u_flat, offsets, flat)
        max_cnt = int(counts.max())
        return flat, offsets, 0, max_cnt, max_cnt


class FastPgen:
    """ A wrapper around OLGA's ``GenerationProbabilityVJ`` /
    ``GenerationProbabilityVDJ`` with fused numba Pgen kernels.

    The public single-sequence API is unchanged (``compute_aa_CDR3_pgen``,
    ``compute_nt_CDR3_pgen``, ...).  In addition, batched entry points
    ``compute_aa_CDR3_pgen_batch`` / ``compute_nt_CDR3_pgen_batch`` process a
    whole list of sequences in one numba call using all CPU threads.
    """

    def __init__(self, impl: Union[GenerationProbabilityVJ, GenerationProbabilityVDJ]) -> None:
        self._impl = impl

        if not NUMBA_INSTALLED:
            raise RuntimeError('FastPgen requires numba. ')

        self._init_common()
        if isinstance(self._impl, GenerationProbabilityVJ):
            self._kind = 'VJ'
            self._init_vj()
        elif isinstance(self._impl, GenerationProbabilityVDJ):
            self._kind = 'VDJ'
            self._init_vdj()
        else:
            raise ValueError('Invalid model passed to FastPgen')

        # Monkey patch to override the default compute_CDR3_pgen
        def _proxy(impl_self, *args, **kwargs):
            return self.compute_CDR3_pgen(*args, **kwargs)
        impl.compute_CDR3_pgen = MethodType(_proxy, impl)

    # ------------------------------------------------------------------
    # Model table preparation (compact flat arrays + codon LUTs)
    # ------------------------------------------------------------------
    def _init_common(self) -> None:
        self.nt2i = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
        self._nt_lut = np.full(256, -1, dtype=np.int8)
        for i, c in enumerate(b'ACGT'):
            self._nt_lut[c] = i

        self.i2aa = list(self.codons_dict.keys())
        self.aa2i = {aa: i for i, aa in enumerate(self.i2aa)}
        self.num_aa = len(self.i2aa)

        self._aa_lut = np.full(256, -1, dtype=np.int16)
        for aa, i in self.aa2i.items():
            o = ord(aa)
            if o < 256:
                self._aa_lut[o] = i

        # byte-translation table used for fast sequence encoding
        trans = bytearray(256)
        for b in range(256):
            v = int(self._aa_lut[b])
            trans[b] = v if 0 <= v < 255 else 255
        self._aa_trans = bytes(trans)
        self._fast_encode_ok = (self.num_aa <= 254)
        ntrans = bytearray(256)
        for b in range(256):
            ntrans[b] = 255
        for i, c in enumerate(b'ACGTacgt'):
            ntrans[c] = i % 4
        self._nt_trans = bytes(ntrans)

        # codon compatibility tables
        num_aa = self.num_aa
        codon_allow = np.zeros((num_aa, 64), dtype=np.uint8)
        for aa, aidx in self.aa2i.items():
            for codon in self.codons_dict[aa]:
                n0 = self.nt2i[codon[0]]
                n1 = self.nt2i[codon[1]]
                n2 = self.nt2i[codon[2]]
                codon_allow[aidx, 16 * n0 + 4 * n1 + n2] = 1
        self._codon_allow = codon_allow
        self._allow_lsf = codon_allow.reshape((num_aa, 4, 4, 4))

        codon_offsets = np.zeros(num_aa + 1, dtype=np.int32)
        codon_codes_list = []
        for aidx, aa in enumerate(self.i2aa):
            for codon in self.codons_dict[aa]:
                codon_codes_list.append(
                    16 * self.nt2i[codon[0]] + 4 * self.nt2i[codon[1]] + self.nt2i[codon[2]]
                )
            codon_offsets[aidx + 1] = len(codon_codes_list)
        self._codon_offsets = codon_offsets
        self._codon_codes = np.asarray(codon_codes_list, dtype=np.int32)

        # Unique codon prefix pairs (first two nucleotides) per amino acid
        aa_pair_offsets = np.zeros(num_aa + 1, dtype=np.int32)
        aa_pairs_list = []
        for aidx, aa in enumerate(self.i2aa):
            seen = set()
            for codon in self.codons_dict[aa]:
                seen.add(4 * self.nt2i[codon[0]] + self.nt2i[codon[1]])
            for p in sorted(seen):
                aa_pairs_list.append(p)
            aa_pair_offsets[aidx + 1] = len(aa_pairs_list)
        self._aa_pair_offsets = aa_pair_offsets
        self._aa_pairs = np.asarray(aa_pairs_list, dtype=np.int32)

        pre1 = np.zeros((num_aa, 4), dtype=np.uint8)
        pre2 = np.zeros((num_aa, 16), dtype=np.uint8)
        suf1 = np.zeros((num_aa, 4), dtype=np.uint8)
        suf2 = np.zeros((num_aa, 16), dtype=np.uint8)
        for aa, aidx in self.aa2i.items():
            for frag in self.sub_codons_left[aa]:
                if len(frag) == 1:
                    pre1[aidx, self.nt2i[frag[0]]] = 1
                elif len(frag) == 2:
                    pre2[aidx, 4 * self.nt2i[frag[0]] + self.nt2i[frag[1]]] = 1
            for frag in self.sub_codons_right[aa]:
                if len(frag) == 1:
                    suf1[aidx, self.nt2i[frag[0]]] = 1
                elif len(frag) == 2:
                    suf2[aidx, 4 * self.nt2i[frag[0]] + self.nt2i[frag[1]]] = 1
        self._pre1 = pre1
        self._pre2 = pre2
        self._suf1 = suf1
        self._suf2 = suf2

        mid_right = np.zeros((num_aa, 16), dtype=np.uint8)
        mid_left = np.zeros((num_aa, 16), dtype=np.uint8)
        ca = self._allow_lsf
        for aidx in range(num_aa):
            for n1 in range(4):
                for n2 in range(4):
                    mr = 0
                    ml = 0
                    for nx in range(4):
                        if ca[aidx, n1, n2, nx] != 0:
                            mr |= (1 << nx)
                        if ca[aidx, nx, n1, n2] != 0:
                            ml |= (1 << nx)
                    mid_right[aidx, 4 * n1 + n2] = mr
                    mid_left[aidx, 4 * n1 + n2] = ml
        self._mid_right_mask = mid_right
        self._mid_left_mask = mid_left

        # codon (sorted lexicographically A,C,G,T triplet) -> codon-symbol aa idx
        # Used by fast nucleotide sequence encoding (nt2codon_rep indices)
        self._codon_lsf_to_aaidx = np.full(64, -1, dtype=np.int16)
        nts = 'ACGT'
        for n0 in range(4):
            for n1 in range(4):
                for n2 in range(4):
                    codon = nts[n0] + nts[n1] + nts[n2]
                    rep = nt2codon_rep(codon)
                    self._codon_lsf_to_aaidx[16 * n0 + 4 * n1 + n2] = self.aa2i[rep]

        self._empty_off = np.zeros(1, dtype=np.int64)

    def _encode_germlines(self, segs):
        num = len(segs)
        maxlen = max([len(s) for s in segs] + [1])
        arr = np.zeros((num, maxlen), dtype=np.int32)
        lens = np.zeros(num, dtype=np.int32)
        for i, seg in enumerate(segs):
            s = seg.upper()
            lens[i] = len(s)
            for j, ch in enumerate(s):
                arr[i, j] = self.nt2i.get(ch, 0)
        return arr, lens

    def _init_vj(self) -> None:
        # legacy stack arrays (kept for API compatibility / warmup helpers)
        self.Svj_stack = np.ascontiguousarray(np.stack([self.Svj[a] for a in self.i2aa]))
        self.Dvj_stack = np.ascontiguousarray(np.stack([self.Dvj[a] for a in self.i2aa]))
        self.Tvj_stack = np.ascontiguousarray(np.stack([self.Tvj[a] for a in self.i2aa]))
        self.lDvj_stack = np.ascontiguousarray(np.stack([self.lDvj[a] for a in self.i2aa]))
        self.lTvj_stack = np.ascontiguousarray(np.stack([self.lTvj[a] for a in self.i2aa]))

        self._v_germ, self._v_len = self._encode_germlines(self._impl.cutV_genomic_CDR3_segs)
        self._j_germ, self._j_len = self._encode_germlines(self._impl.cutJ_genomic_CDR3_segs)

        self._v_pdel = np.ascontiguousarray(self._impl.PdelV_given_V.T, dtype=np.float64)
        self._j_pdel = np.ascontiguousarray(self._impl.PdelJ_given_J.T, dtype=np.float64)
        self._PVJ = np.ascontiguousarray(self._impl.PVJ, dtype=np.float64)

        self._v_mask_default = np.asarray(self._impl.d_V_usage_mask, dtype=np.int32)
        self._j_mask_default = np.asarray(self._impl.d_J_usage_mask, dtype=np.int32)

        self._PinsVJ = np.ascontiguousarray(self._impl.PinsVJ, dtype=np.float64)
        self._fnb_vj = np.ascontiguousarray(self._impl.first_nt_bias_insVJ, dtype=np.float64)
        self._znb_vj = np.ascontiguousarray(self._impl.zero_nt_bias_insVJ, dtype=np.float64)

    def _init_vdj(self) -> None:
        self.Svd_stack = np.ascontiguousarray(np.stack([self.Svd[a] for a in self.i2aa]))
        self.Dvd_stack = np.ascontiguousarray(np.stack([self.Dvd[a] for a in self.i2aa]))
        self.Tvd_stack = np.ascontiguousarray(np.stack([self.Tvd[a] for a in self.i2aa]))
        self.lDvd_stack = np.ascontiguousarray(np.stack([self.lDvd[a] for a in self.i2aa]))
        self.lTvd_stack = np.ascontiguousarray(np.stack([self.lTvd[a] for a in self.i2aa]))

        self.Sdj_stack = np.ascontiguousarray(np.stack([self.Sdj[a] for a in self.i2aa]))
        self.Ddj_stack = np.ascontiguousarray(np.stack([self.Ddj[a] for a in self.i2aa]))
        self.Tdj_stack = np.ascontiguousarray(np.stack([self.Tdj[a] for a in self.i2aa]))
        self.rDdj_stack = np.ascontiguousarray(np.stack([self.rDdj[a] for a in self.i2aa]))
        self.rTdj_stack = np.ascontiguousarray(np.stack([self.rTdj[a] for a in self.i2aa]))

        self._v_germ, self._v_len = self._encode_germlines(self._impl.cutV_genomic_CDR3_segs)
        self._j_germ, self._j_len = self._encode_germlines(self._impl.cutJ_genomic_CDR3_segs)
        self._d_germ, self._d_len = self._encode_germlines(self._impl.cutD_genomic_CDR3_segs)

        self._v_pdel = np.ascontiguousarray(self._impl.PdelV_given_V.T, dtype=np.float64)
        self._j_pdel = np.ascontiguousarray(self._impl.PdelJ_given_J.T, dtype=np.float64)

        self._v_pv = np.ascontiguousarray(self._impl.PV, dtype=np.float64)
        self._j_weight = np.ascontiguousarray(self._impl.PJ, dtype=np.float64)

        pdel_d = self._impl.PdelDldelDr_given_D  # (dell, delr, D)
        self._d_pdel = np.ascontiguousarray(np.transpose(pdel_d, (2, 1, 0)), dtype=np.float64)
        self._d_max = np.ascontiguousarray(self._impl.max_delDl_given_DdelDr, dtype=np.int32)
        self._d_zero = np.ascontiguousarray(self._impl.zeroD_given_D, dtype=np.float64)

        numD = pdel_d.shape[2]
        num_delr = pdel_d.shape[1]
        min_del = self._impl.min_delDl_given_DdelDr
        max_del = self._impl.max_delDl_given_DdelDr
        cutD_segs = self._impl.cutD_genomic_CDR3_segs

        # Precomputed first-codon aggregation and deep-alignment tables for
        # the D kernel.  Frame index: 0 -> offset 3 (16 groups), 1 -> offset 2
        # (4 groups), 2 -> offset 1 (1 group).
        MAXG = 16
        d_coef1 = np.zeros((numD, 4), dtype=np.float64)
        d_coef2_f1 = np.zeros((numD, 16), dtype=np.float64)
        d_agg_c0 = np.zeros((3, numD, MAXG, 4), dtype=np.float64)
        d_agg_c1 = np.zeros((3, numD, MAXG, 16), dtype=np.float64)
        d_agg_c2 = np.zeros((3, numD, MAXG, 64), dtype=np.float64)
        d_deep_off = np.zeros((3, numD, MAXG, 65), dtype=np.int32)
        d_deep_delr = np.zeros((3, numD, MAXG, max(num_delr, 1)), dtype=np.int32)
        frame_group_counts = (16, 4, 1)
        frame_offsets = (3, 2, 1)
        for D in range(numD):
            seg = cutD_segs[D].upper()
            Ld = len(seg)
            if Ld == 0:
                continue
            deep_lists = [[[[] for _ in range(64)] for _ in range(G)]
                          for G in frame_group_counts]

            def nt_at(idx):
                return self.nt2i[seg[idx % Ld]]

            for delr in range(num_delr):
                if min_del[D][delr] == -1:
                    continue
                maxd = max_del[D][delr]
                dpos1 = Ld - delr - 1
                idx1 = self.nt2i[seg[dpos1 % Ld]]
                dpos2 = Ld - delr - 2
                last_idx = self.nt2i[seg[dpos2 % Ld]]
                second_idx = self.nt2i[seg[(dpos2 + 1) % Ld]]
                pair_right = 4 * last_idx + second_idx
                if dpos1 <= maxd:
                    d_coef1[D, idx1] += float(pdel_d[dpos1, delr, D])
                if dpos2 <= maxd:
                    d_coef2_f1[D, pair_right] += float(pdel_d[dpos2, delr, D])

                frame_groups = (pair_right, idx1, 0)
                for fi in range(3):
                    g = frame_groups[fi]
                    D_start = Ld - delr - frame_offsets[fi]
                    if D_start >= 0 and D_start <= maxd:
                        nt0 = nt_at(D_start)
                        d_agg_c0[fi, D, g, nt0] += float(pdel_d[D_start, delr, D])
                    if D_start >= 1:
                        dp = D_start - 1
                        if dp <= maxd:
                            pair = 4 * nt_at(dp) + nt_at(dp + 1)
                            d_agg_c1[fi, D, g, pair] += float(pdel_d[dp, delr, D])
                    if D_start >= 2:
                        dp = D_start - 2
                        trip = (16 * nt_at(dp) + 4 * nt_at(dp + 1) + nt_at(dp + 2))
                        if dp <= maxd:
                            d_agg_c2[fi, D, g, trip] += float(pdel_d[dp, delr, D])
                        deep_lists[fi][g][trip].append(delr)

            for fi in range(3):
                G = frame_group_counts[fi]
                for g in range(G):
                    cnt = 0
                    d_deep_off[fi, D, g, 0] = 0
                    for trip in range(64):
                        for delr in deep_lists[fi][g][trip]:
                            d_deep_delr[fi, D, g, cnt] = delr
                            cnt += 1
                        d_deep_off[fi, D, g, trip + 1] = cnt
        self._d_coef1 = d_coef1
        self._d_coef2_f1 = d_coef2_f1
        self._d_agg_c0 = d_agg_c0
        self._d_agg_c1 = d_agg_c1
        self._d_agg_c2 = d_agg_c2
        self._d_deep_off = d_deep_off
        self._d_deep_delr = d_deep_delr

        d_c1_sp_n = np.zeros((3, numD, MAXG), dtype=np.int32)
        d_c1_sp_pair = np.zeros((3, numD, MAXG, max(num_delr, 1)), dtype=np.int32)
        d_c1_sp_coef = np.zeros((3, numD, MAXG, max(num_delr, 1)), dtype=np.float64)
        for fi in range(3):
            G = frame_group_counts[fi]
            for D in range(numD):
                for g in range(G):
                    cnt = 0
                    for pair in range(16):
                        coef = d_agg_c1[fi, D, g, pair]
                        if coef != 0.0:
                            d_c1_sp_pair[fi, D, g, cnt] = pair
                            d_c1_sp_coef[fi, D, g, cnt] = coef
                            cnt += 1
                    d_c1_sp_n[fi, D, g] = cnt
        self._d_c1_sp_n = d_c1_sp_n
        self._d_c1_sp_pair = d_c1_sp_pair
        self._d_c1_sp_coef = d_c1_sp_coef

        self._PD_given_J = np.ascontiguousarray(self._impl.PD_given_J, dtype=np.float64)

        self._v_mask_default = np.asarray(self._impl.d_V_usage_mask, dtype=np.int32)
        self._j_mask_default = np.asarray(self._impl.d_J_usage_mask, dtype=np.int32)

        self._PinsVD = np.ascontiguousarray(self._impl.PinsVD, dtype=np.float64)
        self._PinsDJ = np.ascontiguousarray(self._impl.PinsDJ, dtype=np.float64)
        self._fnb_vd = np.ascontiguousarray(self._impl.first_nt_bias_insVD, dtype=np.float64)
        self._znb_vd = np.ascontiguousarray(self._impl.zero_nt_bias_insVD, dtype=np.float64)
        self._fnb_dj = np.ascontiguousarray(self._impl.first_nt_bias_insDJ, dtype=np.float64)
        self._znb_dj = np.ascontiguousarray(self._impl.zero_nt_bias_insDJ, dtype=np.float64)

    def __getattr__(self, name):
        return getattr(self._impl, name)

    # ------------------------------------------------------------------
    # Sequence / mask encoding helpers
    # ------------------------------------------------------------------
    def _encode_aa_seq(self, s):
        if len(s) == 0:
            return np.zeros(0, dtype=np.int16)
        if self._fast_encode_ok:
            try:
                raw = s.encode('latin-1')
                tr = raw.translate(self._aa_trans)
                if b'\xff' in tr:
                    return None
                return np.frombuffer(tr, dtype=np.uint8).astype(np.int16)
            except UnicodeEncodeError:
                pass
        out = np.empty(len(s), dtype=np.int16)
        for i, ch in enumerate(s):
            idx = self.aa2i.get(ch, -1)
            if idx < 0:
                return None
            out[i] = idx
        return out

    def _prepare_batch_masks(self, masks, n, is_v, print_warnings):
        default = self._v_mask_default if is_v else self._j_mask_default
        if masks is None:
            return default, self._empty_off, 1, len(default), len(default)
        if isinstance(masks, str):
            if is_v:
                fmt = self._impl.format_usage_masks(masks, None, print_warnings)[0]
            else:
                fmt = self._impl.format_usage_masks(None, masks, print_warnings)[1]
            arr = np.asarray(fmt, dtype=np.int32)
            return arr, self._empty_off, 1, len(arr), len(arr)
        if len(masks) != n:
            raise ValueError('Per-sequence masks must have the same length as CDR3_seqs')
        if n == 0:
            return default, self._empty_off, 1, len(default), len(default)
        return _MaskResolver(self, is_v, print_warnings).prepare_range(masks, 0, n)

    # ------------------------------------------------------------------
    # Single-sequence API
    # ------------------------------------------------------------------
    def _call_single(self, seq_idx, vmask, jmask):
        L = seq_idx.shape[0]
        if self._kind == 'VDJ':
            return fk.pgen_vdj_single(
                seq_idx, L,
                vmask, 0, vmask.shape[0],
                jmask, 0, jmask.shape[0],
                self._codon_allow, self._pre1, self._pre2, self._suf1, self._suf2,
                self._mid_right_mask, self._mid_left_mask,
                self._v_germ, self._v_len, self._v_pdel, self._v_pv,
                self._j_germ, self._j_len, self._j_pdel, self._j_weight,
                self._d_germ, self._d_len, self._d_pdel, self._d_max,
                self._d_zero, self._d_coef1, self._d_coef2_f1,
                self._d_agg_c0, self._d_agg_c1, self._d_agg_c2,
                self._d_deep_off, self._d_deep_delr,
                self._d_c1_sp_n, self._d_c1_sp_pair, self._d_c1_sp_coef,
                self._PD_given_J,
                self._PinsVD, self._fnb_vd, self._znb_vd,
                self.Svd_stack, self.Dvd_stack, self.Tvd_stack,
                self.lDvd_stack, self.lTvd_stack,
                self._PinsDJ, self._fnb_dj, self._znb_dj,
                self.Sdj_stack, self.Ddj_stack, self.Tdj_stack,
                self.rDdj_stack, self.rTdj_stack,
                self._codon_offsets, self._codon_codes,
                self._aa_pair_offsets, self._aa_pairs
            )
        else:
            return fk.pgen_vj_single(
                seq_idx, L,
                vmask, 0, vmask.shape[0],
                jmask, 0, jmask.shape[0],
                self._codon_allow, self._pre1, self._pre2, self._suf1, self._suf2,
                self._mid_right_mask, self._mid_left_mask,
                self._v_germ, self._v_len, self._v_pdel,
                self._j_germ, self._j_len, self._j_pdel,
                self._PVJ,
                self._PinsVJ, self._fnb_vj, self._znb_vj,
                self.Svj_stack, self.Dvj_stack, self.Tvj_stack,
                self.lDvj_stack, self.lTvj_stack
            )

    def _call_chunk(self, aa_seqs, seq_lens, start_i, end_i,
                    v_flat, v_off, v_uniform, v_uniform_len,
                    j_flat, j_off, j_uniform, j_uniform_len,
                    maxJ):
        if self._kind == 'VDJ':
            return fk.pgen_vdj_chunk(
                aa_seqs, seq_lens, start_i, end_i,
                v_flat, v_off, v_uniform, v_uniform_len,
                j_flat, j_off, j_uniform, j_uniform_len,
                self._codon_allow, self._pre1, self._pre2, self._suf1, self._suf2,
                self._mid_right_mask, self._mid_left_mask,
                self._v_germ, self._v_len, self._v_pdel, self._v_pv,
                self._j_germ, self._j_len, self._j_pdel, self._j_weight,
                self._d_germ, self._d_len, self._d_pdel, self._d_max,
                self._d_zero, self._d_coef1, self._d_coef2_f1,
                self._d_agg_c0, self._d_agg_c1, self._d_agg_c2,
                self._d_deep_off, self._d_deep_delr,
                self._d_c1_sp_n, self._d_c1_sp_pair, self._d_c1_sp_coef,
                self._PD_given_J,
                self._PinsVD, self._fnb_vd, self._znb_vd,
                self.Svd_stack, self.Dvd_stack, self.Tvd_stack,
                self.lDvd_stack, self.lTvd_stack,
                self._PinsDJ, self._fnb_dj, self._znb_dj,
                self.Sdj_stack, self.Ddj_stack, self.Tdj_stack,
                self.rDdj_stack, self.rTdj_stack,
                self._codon_offsets, self._codon_codes,
                self._aa_pair_offsets, self._aa_pairs,
                maxJ
            )
        else:
            return fk.pgen_vj_chunk(
                aa_seqs, seq_lens, start_i, end_i,
                v_flat, v_off, v_uniform, v_uniform_len,
                j_flat, j_off, j_uniform, j_uniform_len,
                self._codon_allow, self._pre1, self._pre2, self._suf1, self._suf2,
                self._mid_right_mask, self._mid_left_mask,
                self._v_germ, self._v_len, self._v_pdel,
                self._j_germ, self._j_len, self._j_pdel,
                self._PVJ,
                self._PinsVJ, self._fnb_vj, self._znb_vj,
                self.Svj_stack, self.Dvj_stack, self.Tvj_stack,
                self.lDvj_stack, self.lTvj_stack,
                maxJ
            )

    def _call_batch(self, aa_seqs, seq_lens,
                    v_flat, v_off, v_uniform, v_uniform_len,
                    j_flat, j_off, j_uniform, j_uniform_len,
                    n_chunks, maxJ):
        n = len(seq_lens)
        if n == 0:
            return np.zeros(0, dtype=np.float64)
        aa_seqs = np.ascontiguousarray(aa_seqs, dtype=np.int16)
        seq_lens = np.ascontiguousarray(seq_lens, dtype=np.int32)
        v_flat = np.ascontiguousarray(v_flat, dtype=np.int32)
        v_off = np.ascontiguousarray(v_off, dtype=np.int64)
        j_flat = np.ascontiguousarray(j_flat, dtype=np.int32)
        j_off = np.ascontiguousarray(j_off, dtype=np.int64)
        n_chunks = max(1, min(int(n_chunks), n))
        base = n // n_chunks
        rem = n % n_chunks
        ranges = []
        cur = 0
        for k in range(n_chunks):
            sz = base + (1 if k < rem else 0)
            ranges.append((cur, cur + sz))
            cur += sz
        if n_chunks == 1:
            s, e = ranges[0]
            return self._call_chunk(
                aa_seqs, seq_lens, s, e,
                v_flat, v_off, int(v_uniform), int(v_uniform_len),
                j_flat, j_off, int(j_uniform), int(j_uniform_len),
                int(maxJ)
            )
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=n_chunks) as ex:
            futs = [ex.submit(
                self._call_chunk, aa_seqs, seq_lens, s, e,
                v_flat, v_off, int(v_uniform), int(v_uniform_len),
                j_flat, j_off, int(j_uniform), int(j_uniform_len),
                int(maxJ)
            ) for (s, e) in ranges]
            parts = [f.result() for f in futs]
        return np.concatenate(parts)

    def _warmup_numba(self):
        """Pre-compile kernels (used after unpickling in worker processes)."""
        try:
            dummy = np.zeros(1, dtype=np.int16)
            vm = self._v_mask_default[:1] if len(self._v_mask_default) else np.zeros(1, dtype=np.int32)
            jm = self._j_mask_default[:1] if len(self._j_mask_default) else np.zeros(1, dtype=np.int32)
            self._call_single(dummy, vm, jm)
        except Exception:
            pass

    def __getstate__(self):
        state = self.__dict__.copy()
        if hasattr(self._impl, 'compute_CDR3_pgen'):
            if 'compute_CDR3_pgen' in self._impl.__dict__:
                del self._impl.__dict__['compute_CDR3_pgen']
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        def _proxy(impl_self, *args, **kwargs):
            return self.compute_CDR3_pgen(*args, **kwargs)
        self._impl.compute_CDR3_pgen = MethodType(_proxy, self._impl)
        self._warmup_numba()

    def compute_CDR3_pgen(
        self,
        CDR3_seq: str,
        V_usage_mask: List[int],
        J_usage_mask: List[int]
    ) -> float:
        seq_idx = self._encode_aa_seq(CDR3_seq)
        if seq_idx is None or seq_idx.shape[0] == 0:
            return 0.0
        if V_usage_mask is None:
            vmask = self._v_mask_default
        else:
            vmask = np.ascontiguousarray(V_usage_mask, dtype=np.int32)
        if J_usage_mask is None:
            jmask = self._j_mask_default
        else:
            jmask = np.ascontiguousarray(J_usage_mask, dtype=np.int32)
        return float(self._call_single(seq_idx, vmask, jmask))

    # ------------------------------------------------------------------
    # Batch API
    # ------------------------------------------------------------------
    @staticmethod
    def _resolve_threads(n_jobs, n=None):
        if n_jobs is not None:
            threads = int(n_jobs)
        else:
            try:
                threads = int(nb.get_num_threads())
            except Exception:
                import os
                threads = os.cpu_count() or 1
            if n is not None:
                # Avoid spawning hundreds of workers for small batches.
                threads = min(threads, max(1, (n + 63) // 64))
        return max(1, threads)

    @classmethod
    def _choose_chunks(cls, n, n_jobs):
        threads = cls._resolve_threads(n_jobs, n)
        # Keep at least ~16 sequences per chunk to amortize thread overhead.
        return max(1, min(n, threads, max(1, (n + 15) // 16)))

    def compute_CDR3_pgen_batch(self, seq_idx_codes, seq_lens,
                                 v_flat, v_off, v_uniform, v_uniform_len,
                                 j_flat, j_off, j_uniform, j_uniform_len,
                                 n_jobs=None):
        """Low-level batch entry: requires encoded aa sequences (2D int16)."""
        n = len(seq_lens)
        if n == 0:
            return np.zeros(0, dtype=np.float64)
        n_chunks = self._choose_chunks(n, n_jobs)
        maxJ = max(1, j_uniform_len if j_uniform != 0 else self._max_jmask_len_from_offsets(j_off))
        return self._call_batch(
            np.ascontiguousarray(seq_idx_codes, dtype=np.int16),
            np.ascontiguousarray(seq_lens, dtype=np.int32),
            np.ascontiguousarray(v_flat, dtype=np.int32),
            np.ascontiguousarray(v_off, dtype=np.int64),
            int(v_uniform), int(v_uniform_len),
            np.ascontiguousarray(j_flat, dtype=np.int32),
            np.ascontiguousarray(j_off, dtype=np.int64),
            int(j_uniform), int(j_uniform_len),
            n_chunks, maxJ
        )

    @staticmethod
    def _max_jmask_len_from_offsets(offsets):
        # We only get here for the CSR path inside the public method, which
        # passes the true maxJ separately.  Kept as a safe fallback.
        if len(offsets) < 2:
            return 1
        return max(1, int(np.max(np.diff(offsets))))

    def _encode_aa_batch(self, seqs):
        n = len(seqs)
        if n == 0:
            return np.zeros((0, 1), dtype=np.int16), np.zeros(0, dtype=np.int32), []
        # Fast vectorized path: join all sequences, encode/translate the flat
        # byte buffer once, then scatter into a zero-padded 2D int16 array.
        if self._fast_encode_ok:
            try:
                lens = np.fromiter(map(len, seqs), dtype=np.int32, count=n)
                joined = ''.join(seqs)
                raw = joined.encode('latin-1').translate(self._aa_trans)
                if b'\xff' not in raw:
                    offsets = np.empty(n + 1, dtype=np.int64)
                    offsets[0] = 0
                    np.cumsum(lens, out=offsets[1:])
                    maxlen = max(1, int(lens.max()))
                    buf = np.zeros((n, maxlen), dtype=np.int16)
                    flat = np.frombuffer(raw, dtype=np.uint8)
                    fk.scatter_encoded_to_padded(flat, offsets, lens, buf)
                    return buf, lens, []
            except (TypeError, UnicodeEncodeError, AttributeError, ValueError):
                pass
        # General fallback (non-latin1/custom strings or invalid symbols).
        raw = [None] * n
        fallback = [None] * n
        lens = np.zeros(n, dtype=np.int32)
        maxlen = 0
        invalid = []
        for i, s in enumerate(seqs):
            if not isinstance(s, str):
                s = str(s)
            if len(s) == 0:
                raw[i] = b''
                continue
            if self._fast_encode_ok:
                try:
                    tr = s.encode('latin-1').translate(self._aa_trans)
                    if b'\xff' in tr:
                        invalid.append(i)
                        continue
                    raw[i] = tr
                    L = len(tr)
                    lens[i] = L
                    if L > maxlen:
                        maxlen = L
                    continue
                except UnicodeEncodeError:
                    pass
            arr = self._encode_aa_seq(s)
            if arr is None:
                invalid.append(i)
                continue
            fallback[i] = arr
            L = len(arr)
            lens[i] = L
            if L > maxlen:
                maxlen = L
        maxlen = max(1, maxlen)
        buf = np.zeros((n, maxlen), dtype=np.int16)
        for i in range(n):
            r = raw[i]
            if r:
                buf[i, :len(r)] = np.frombuffer(r, dtype=np.uint8)
            elif fallback[i] is not None:
                a = fallback[i]
                buf[i, :len(a)] = a
        return buf, lens, invalid

    def _compute_aa_streaming(self, seqs, V_usage_masks, J_usage_masks,
                              print_warnings, threads):
        n = len(seqs)
        invalid_all = []

        def encode_block(s, e):
            aa_b, lens_b, inv_b = self._encode_aa_batch(seqs[s:e])
            if inv_b:
                invalid_all.extend(s + k for k in inv_b)
            return aa_b, lens_b

        out = self._compute_streaming(
            n, encode_block, V_usage_masks, J_usage_masks,
            print_warnings, threads)
        return out, invalid_all

    def _compute_streaming(self, n, encode_block, V_usage_masks, J_usage_masks,
                           print_warnings, threads):
        """Block-wise producer-consumer pipeline for large sequence batches.

        The main thread prepares small blocks (encoding + mask CSR) while a
        persistent worker pool computes earlier blocks.  This overlaps the
        serial Python preparation with the GIL-releasing numba kernels and
        gives dynamic load balancing across heterogeneous sequence lengths.
        """
        from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
        if V_usage_masks is None or isinstance(V_usage_masks, str):
            v_static = self._prepare_batch_masks(V_usage_masks, n, True, print_warnings)
            v_resolver = None
        else:
            if len(V_usage_masks) != n:
                raise ValueError('Per-sequence masks must have the same length as CDR3_seqs')
            v_static = None
            v_resolver = _MaskResolver(self, True, print_warnings)
        if J_usage_masks is None or isinstance(J_usage_masks, str):
            j_static = self._prepare_batch_masks(J_usage_masks, n, False, print_warnings)
            j_resolver = None
        else:
            if len(J_usage_masks) != n:
                raise ValueError('Per-sequence masks must have the same length as CDR3_seqs')
            j_static = None
            j_resolver = _MaskResolver(self, False, print_warnings)

        target_blocks = max(threads * 2, 32)
        block_size = max(256, min(1536, (n + target_blocks - 1) // target_blocks))
        block_size = min(block_size, n)
        n_blocks = (n + block_size - 1) // block_size
        workers = min(threads, n_blocks)
        max_outstanding = max(workers * 2, 8)
        out = np.empty(n, dtype=np.float64)
        executor = ThreadPoolExecutor(max_workers=workers)
        pending = {}
        try:
            for b in range(n_blocks):
                s = b * block_size
                e = min(n, s + block_size)
                aa_b, lens_b = encode_block(s, e)
                if v_resolver is None:
                    v_args = v_static
                else:
                    v_args = v_resolver.prepare_range(V_usage_masks, s, e)
                if j_resolver is None:
                    j_args = j_static
                else:
                    j_args = j_resolver.prepare_range(J_usage_masks, s, e)
                maxJ = max(1, int(j_args[3]) if j_args[2] != 0 else int(j_args[4]))
                fut = executor.submit(
                    self._call_chunk, aa_b, lens_b, 0, e - s,
                    v_args[0], v_args[1], int(v_args[2]), int(v_args[3]),
                    j_args[0], j_args[1], int(j_args[2]), int(j_args[3]),
                    maxJ
                )
                pending[fut] = (s, e)
                if len(pending) >= max_outstanding:
                    done, _ = wait(list(pending), return_when=FIRST_COMPLETED)
                    for f in done:
                        s0, e0 = pending.pop(f)
                        out[s0:e0] = f.result()
            while pending:
                done, _ = wait(list(pending), return_when=FIRST_COMPLETED)
                for f in done:
                    s0, e0 = pending.pop(f)
                    out[s0:e0] = f.result()
        finally:
            executor.shutdown(wait=True)
        return out

    def compute_aa_CDR3_pgen_batch(self, CDR3_seqs,
                                   V_usage_masks=None, J_usage_masks=None,
                                   print_warnings=False, n_jobs=None):
        """Compute Pgens for a list of amino-acid CDR3 sequences.

        ``V_usage_masks`` / ``J_usage_masks`` can be None (default masks),
        a single gene string applied to all sequences, or a per-sequence
        list whose entries are None / gene strings / lists of gene strings.
        """
        seqs = list(CDR3_seqs)
        n = len(seqs)
        if n == 0:
            return np.zeros(0, dtype=np.float64)
        threads = self._resolve_threads(n_jobs, n)
        if n >= 4096 and threads > 1:
            out, invalid = self._compute_aa_streaming(
                seqs, V_usage_masks, J_usage_masks, print_warnings, threads)
        else:
            aa_seqs, seq_lens, invalid = self._encode_aa_batch(seqs)
            v_flat, v_off, v_uniform, v_uniform_len, v_maxcnt = \
                self._prepare_batch_masks(V_usage_masks, n, True, print_warnings)
            j_flat, j_off, j_uniform, j_uniform_len, j_maxcnt = \
                self._prepare_batch_masks(J_usage_masks, n, False, print_warnings)
            maxJ = max(1, j_uniform_len if j_uniform != 0 else j_maxcnt)
            n_chunks = self._choose_chunks(n, n_jobs)
            out = self._call_batch(
                aa_seqs, seq_lens,
                v_flat, v_off, v_uniform, v_uniform_len,
                j_flat, j_off, j_uniform, j_uniform_len,
                n_chunks, maxJ
            )
        # Invalid sequences contribute 0; optionally warn.
        for i in invalid:
            if print_warnings:
                print('Invalid amino acid CDR3 sequence: ' + str(seqs[i]))
        return out

    def _encode_nt_batch_aa(self, seqs):
        n = len(seqs)
        if n == 0:
            return np.zeros((0, 1), dtype=np.int16), np.zeros(0, dtype=np.int32)
        try:
            lens_nt = np.fromiter(map(len, seqs), dtype=np.int32, count=n)
            if np.any((lens_nt <= 0) | (lens_nt % 3 != 0)):
                raise ValueError
            joined = ''.join(seqs)
            raw = joined.encode('latin-1').translate(self._nt_trans)
            if b'\xff' in raw:
                raise ValueError
            offsets = np.empty(n + 1, dtype=np.int64)
            offsets[0] = 0
            np.cumsum(lens_nt, out=offsets[1:])
            max_aa = max(1, int(lens_nt.max()) // 3)
            aa_buf = np.zeros((n, max_aa), dtype=np.int16)
            aa_lens = np.zeros(n, dtype=np.int32)
            flat = np.frombuffer(raw, dtype=np.uint8)
            fk.encode_nt_flat_to_aa(
                flat, offsets, lens_nt, self._codon_lsf_to_aaidx, aa_buf, aa_lens)
            return aa_buf, aa_lens
        except (TypeError, UnicodeEncodeError, AttributeError, ValueError):
            pass
        nt_buf, nt_lens, nt_invalid = self._encode_nt_batch(seqs)
        pad3 = (nt_buf.shape[1] // 3) * 3
        if pad3 == 0:
            return np.zeros((n, 1), dtype=np.int16), np.zeros(n, dtype=np.int32)
        codes_arr = nt_buf[:, :pad3].reshape((n, pad3 // 3, 3)).astype(np.int32)
        code = 16 * codes_arr[:, :, 0] + 4 * codes_arr[:, :, 1] + codes_arr[:, :, 2]
        return self._codon_lsf_to_aaidx[code].astype(np.int16), (nt_lens // 3).astype(np.int32)

    def compute_nt_CDR3_pgen_batch(self, CDR3_ntseqs,
                                   V_usage_masks=None, J_usage_masks=None,
                                   print_warnings=False, n_jobs=None):
        """Compute Pgens for in-frame nucleotide CDR3 sequences."""
        seqs = list(CDR3_ntseqs)
        n = len(seqs)
        if n == 0:
            return np.zeros(0, dtype=np.float64)
        threads = self._resolve_threads(n_jobs, n)
        if n >= 4096 and threads > 1:
            return self._compute_streaming(
                n, lambda s, e: self._encode_nt_batch_aa(seqs[s:e]),
                V_usage_masks, J_usage_masks, print_warnings, threads)
        aa_seqs2, aa_lens2 = self._encode_nt_batch_aa(seqs)
        v_flat, v_off, v_uniform, v_uniform_len, v_maxcnt = \
            self._prepare_batch_masks(V_usage_masks, n, True, print_warnings)
        j_flat, j_off, j_uniform, j_uniform_len, j_maxcnt = \
            self._prepare_batch_masks(J_usage_masks, n, False, print_warnings)
        maxJ = max(1, j_uniform_len if j_uniform != 0 else j_maxcnt)
        n_chunks = self._choose_chunks(n, n_jobs)
        return self._call_batch(
            aa_seqs2, aa_lens2,
            v_flat, v_off, v_uniform, v_uniform_len,
            j_flat, j_off, j_uniform, j_uniform_len,
            n_chunks, maxJ
        )

    def _encode_nt_batch(self, seqs):
        n = len(seqs)
        codes = [None] * n
        lens = np.zeros(n, dtype=np.int32)
        maxlen = 3
        trans = bytearray(256)
        for b in range(256):
            trans[b] = 255
        for i, c in enumerate(b'ACGTacgt'):
            trans[c] = i % 4
        trans = bytes(trans)
        for i, s in enumerate(seqs):
            if not isinstance(s, str) or len(s) == 0 or len(s) % 3 != 0:
                continue
            try:
                tr = s.encode('latin-1').translate(trans)
            except UnicodeEncodeError:
                continue
            if b'\xff' in tr:
                continue
            codes[i] = tr
            lens[i] = len(tr)
            if len(tr) > maxlen:
                maxlen = len(tr)
        buf = np.zeros((n, maxlen), dtype=np.uint8)
        for i in range(n):
            r = codes[i]
            if r:
                buf[i, :len(r)] = np.frombuffer(r, dtype=np.uint8)
        return buf, lens, None

    # ------------------------------------------------------------------
    # Legacy helper methods (kept for API compatibility)
    # ------------------------------------------------------------------
    def compute_Pi_V_insVJ_given_J(
        self,
        CDR3_seq: str,
        Pi_V_given_J: List[np.ndarray],
        max_V_align: int
    ) -> np.ndarray:
        L3 = 3 * len(CDR3_seq)
        numD = len(Pi_V_given_J)
        out = np.zeros((numD, 4, L3))
        Pi_V_given_J = np.stack(Pi_V_given_J, axis=0)
        aa_idx_seq = self._aa_lut[np.frombuffer(CDR3_seq.encode('latin-1'), np.uint8)]
        compute_Pi_V_insVJ_given_J_numba(
            out, aa_idx_seq, Pi_V_given_J,
            self.PinsVJ, self.first_nt_bias_insVJ, self.zero_nt_bias_insVJ,
            self.Svj_stack, self.Dvj_stack, self.Tvj_stack,
            self.lDvj_stack, self.lTvj_stack, max_V_align
        )
        return out

    def compute_Pi_JinsDJ_given_D(
        self,
        CDR3_seq: str,
        Pi_J_given_D: List[np.ndarray],
        max_J_align: int
    ) -> np.ndarray:
        L3 = 3 * len(CDR3_seq)
        numD = len(Pi_J_given_D)
        out = np.zeros((numD, 4, L3))
        Pi_J_given_D = np.stack(Pi_J_given_D, axis=0)
        aa_idx_seq = self._aa_lut[np.frombuffer(CDR3_seq.encode('latin-1'), np.uint8)]
        compute_Pi_JinsDJ_given_D_numba(
            out, aa_idx_seq, Pi_J_given_D,
            self.PinsDJ, self.first_nt_bias_insDJ, self.zero_nt_bias_insDJ,
            self.Sdj_stack, self.Ddj_stack, self.Tdj_stack,
            self.rDdj_stack, self.rTdj_stack, max_J_align
        )
        return out

    def compute_Pi_R(self, CDR3_seq: str, Pi_JinsDJ_given_D: np.ndarray) -> np.ndarray:
        L3 = len(CDR3_seq) * 3
        Pi_R = np.zeros((4, L3))
        aa_idx_seq = self._aa_lut[np.frombuffer(CDR3_seq.encode('latin-1'), np.uint8)]
        # accumulate using the compact per-D kernel
        stack = np.ascontiguousarray(Pi_JinsDJ_given_D)
        if stack.ndim == 2:
            stack = stack[None, :, :]
        small = np.empty((4, 4))
        base_pair = np.empty((4, 4))
        v0 = small[0]
        for D in range(self._d_germ.shape[0]):
            fk._d_contribution_one(
                Pi_R, stack[D], L3, D, aa_idx_seq,
                self._d_germ, self._d_len, self._d_pdel, self._d_max,
                self._d_zero, self._d_coef1, self._d_coef2_f1,
                self._d_agg_c0, self._d_agg_c1, self._d_agg_c2,
                self._d_deep_off, self._d_deep_delr,
                self._d_c1_sp_n, self._d_c1_sp_pair, self._d_c1_sp_coef,
                self._suf1, self._suf2, self._codon_allow, self._mid_left_mask,
                self._codon_offsets, self._codon_codes,
                self._aa_pair_offsets, self._aa_pairs, v0, base_pair
            )
        return Pi_R

    def compute_Pi_L(self, CDR3_seq: str, Pi_V: np.ndarray, max_V_align: int) -> np.ndarray:
        L3 = len(CDR3_seq) * 3
        Pi_L = np.zeros((4, L3))
        aa_idx_seq = self._aa_lut[np.frombuffer(CDR3_seq.encode('latin-1'), np.uint8)]
        compute_Pi_L_numba(
            Pi_L, aa_idx_seq, Pi_V,
            self.PinsVD, self.first_nt_bias_insVD, self.zero_nt_bias_insVD,
            self.Svd_stack, self.Dvd_stack, self.Tvd_stack,
            self.lDvd_stack, self.lTvd_stack, max_V_align
        )
        return Pi_L
