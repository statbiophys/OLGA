"""Fused, compact, batch-parallel numba kernels for OLGA Pgen.

The reference OLGA dynamic program (Sethna et al. 2018) is exact but its
Python implementation spends most time in per-sequence Python loops over V/J
alleles and NumPy slice allocations.  The existing FastPgen module moved the
insertion/deletion transfer-matrix steps to numba, but still calls Python
methods for germline alignment, Pi_V / Pi_J assembly, and loops over D genes.

This module implements the same exact computation with:
  1. compact flat model tables (nucleotide codes + amino-acid/codon LUTs),
  2. fused per-sequence kernels (no Python loop over alleles, no temporary
     Python lists or slices),
  3. algebraic factoring of linear insertion transfer operators outside the
     sum over D (VDJ): F(sum_J P(D|J) J_J) = sum_J P(D|J) F(J_J),
  4. active-deletion pruning for the D segment,
  5. batch execution with per-thread workspace reuse and numba threading.
"""
import numba as nb
import numpy as np

from olga.performance.kernels import (
    _fill_from_left,
    _walk_from_right,
    _load4,
    _dot4,
    _dot4_inplace,
    _dot4_axpy4,
    _axpy4,
    _sum4,
)


@nb.njit(inline="always")
def _zero4(buf, L3):
    for k in range(4):
        for pos in range(L3):
            buf[k, pos] = 0.0


@nb.njit(inline="always")
def _zero4_range(buf, start, L3):
    for k in range(4):
        for pos in range(start, L3):
            buf[k, pos] = 0.0


@nb.njit(inline="always")
def _align_left(seq_idx, L, germ, glen, codon_allow, pre1, pre2):
    """Maximal prefix alignment (in nucleotides) of germline V to CDR3."""
    al = 0
    while True:
        ai = al // 3
        if ai >= L:
            return al
        if glen - al < 3:
            break
        code = 16 * germ[al] + 4 * germ[al + 1] + germ[al + 2]
        if codon_allow[seq_idx[ai], code] != 0:
            al += 3
        else:
            break
    ai = al // 3
    if ai >= L:
        return al
    aa = seq_idx[ai]
    if glen - al >= 1:
        n0 = germ[al]
        if pre1[aa, n0] != 0:
            al += 1
            if glen - al >= 1:
                n1 = germ[al]
                if pre2[aa, 4 * n0 + n1] != 0:
                    al += 1
    return al


@nb.njit(inline="always")
def _align_right(seq_idx, L, germ, glen, codon_allow, suf1, suf2):
    """Maximal suffix alignment (in nucleotides) of germline J to CDR3."""
    al = 0
    while True:
        ai = al // 3
        if ai >= L:
            return al
        if glen - al < 3:
            break
        base = glen - al - 3
        code = 16 * germ[base] + 4 * germ[base + 1] + germ[base + 2]
        if codon_allow[seq_idx[L - 1 - ai], code] != 0:
            al += 3
        else:
            break
    ai = al // 3
    if ai >= L:
        return al
    aa = seq_idx[L - 1 - ai]
    if glen - al >= 1:
        n1 = germ[glen - al - 1]
        if suf1[aa, n1] != 0:
            al += 1
            if glen - al >= 1:
                n2 = germ[glen - al - 1]
                if suf2[aa, 4 * n2 + n1] != 0:
                    al += 1
    return al


@nb.njit(fastmath=True, cache=True)
def _fill_from_right_one(
    O, aa_idx_seq, Pij, Pins, fnb, znb, S, D, T, rD, rT,
    max_align, v0, cur, M_codons
):
    """DJ-junction insertion DP (right-to-left) for a single fragment."""
    L = aa_idx_seq.shape[0]

    # Frame 1
    j0 = L - 1
    for init_pos in range(-1, -(max_align + 1), -3):
        _load4(Pij, v0, init_pos)
        _axpy4(Pins[0], v0, O, init_pos)

        aa0 = aa_idx_seq[j0]
        _dot4_axpy4(Pins[1], rD[aa0], v0, O, init_pos - 1)
        _dot4(rT[aa0], v0, cur)

        s = _sum4(cur)
        O[0, init_pos - 2] += Pins[2] * s
        base_ins = 2
        _walk_from_right(base_ins, j0, M_codons, aa_idx_seq, O, init_pos,
                         Pins, S, D, T, cur)
        j0 -= 1

    # Frame 2
    j0 = L - 1
    for init_pos in range(-2, -(max_align + 1), -3):
        _load4(Pij, v0, init_pos)
        _axpy4(Pins[0], v0, O, init_pos)

        for k in range(4):
            cur[k] = v0[k] * fnb[k]

        s = _sum4(cur)
        O[0, init_pos - 1] += Pins[1] * s
        base_ins = 1
        _walk_from_right(base_ins, j0, M_codons, aa_idx_seq, O, init_pos,
                         Pins, S, D, T, cur)
        j0 -= 1

    # Frame 3
    j0 = L - 1
    for init_pos in range(-3, -(max_align + 1), -3):
        a0 = Pij[0, init_pos]
        O[0, init_pos] += Pins[0] * a0

        for k in range(4):
            cur[k] = znb[k] * a0

        base_ins = 0
        _walk_from_right(base_ins, j0, M_codons, aa_idx_seq, O, init_pos,
                         Pins, S, D, T, cur)
        j0 -= 1


@nb.njit(fastmath=True, cache=True)
def _fill_j_vec(vec, seq_idx, L, germ, glen, pdel_j, jweight,
                mid_left_mask, al, num_delJ):
    """Build J contribution vector for an aligned suffix of length al."""
    L3 = 3 * L
    total = 0.0
    for k in range(al):
        pos_j = glen - 1 - k
        if pos_j < 0 or pos_j >= num_delJ:
            continue
        w = jweight * pdel_j[pos_j]
        if w == 0.0:
            continue
        pos = L3 - 1 - k
        rem = k % 3
        if rem == 0:
            row = germ[pos_j]
            vec[row, pos] = w
            total += w
        elif rem == 1:
            aa = seq_idx[pos // 3]
            n1 = germ[pos_j]
            n2 = germ[pos_j + 1] if pos_j + 1 < glen else 0
            m = mid_left_mask[aa, 4 * n1 + n2]
            if m & 1:
                vec[0, pos] = w
                total += w
            if m & 2:
                vec[1, pos] = w
                total += w
            if m & 4:
                vec[2, pos] = w
                total += w
            if m & 8:
                vec[3, pos] = w
                total += w
        else:
            vec[0, pos] = w
            total += w
    return total


@nb.njit(fastmath=True, cache=True, inline="always")
def _d_walk(
    Pi_R, Pdel, maxd, delDr, seq_idx, L3, dseq, Ld,
    pos_start, stop, D_start, base_prob,
    suf1, suf2, codon_allow, mid_left_mask
):
    """Unrolled codon-wise inner D-alignment walk (positions always start
    at codon offset 2 mod 3 across all three frames)."""
    pos = pos_start
    D_pos = D_start
    aa = (pos + L3) // 3
    while pos >= stop:
        # ---- r = 2 (single nucleotide) ----
        idx0 = D_pos
        if idx0 < 0:
            idx0 += Ld
        single = dseq[idx0]
        if suf1[seq_idx[aa], single] == 0:
            return
        curP = 0.0
        if D_pos <= maxd:
            curP = Pdel[delDr, D_pos]
        Pi_R[single, pos] += curP * base_prob

        pos -= 1
        D_pos -= 1
        if pos < stop:
            return
        # ---- r = 1 (two nucleotides) ----
        idx0 = D_pos
        if idx0 < 0:
            idx0 += Ld
        idx1 = D_pos + 1
        if idx1 < 0:
            idx1 += Ld
        pair = 4 * dseq[idx0] + dseq[idx1]
        m = mid_left_mask[seq_idx[aa], pair]
        if m == 0:
            return
        curP = 0.0
        if D_pos <= maxd:
            curP = Pdel[delDr, D_pos]
        w = curP * base_prob
        if m & 1:
            Pi_R[0, pos] += w
        if m & 2:
            Pi_R[1, pos] += w
        if m & 4:
            Pi_R[2, pos] += w
        if m & 8:
            Pi_R[3, pos] += w

        pos -= 1
        D_pos -= 1
        if pos < stop:
            return
        # ---- r = 0 (full codon) ----
        idx0 = D_pos
        if idx0 < 0:
            idx0 += Ld
        idx1 = D_pos + 1
        if idx1 < 0:
            idx1 += Ld
        idx2 = D_pos + 2
        if idx2 < 0:
            idx2 += Ld
        triplet = 16 * dseq[idx0] + 4 * dseq[idx1] + dseq[idx2]
        if codon_allow[seq_idx[aa], triplet] == 0:
            return
        curP = 0.0
        if D_pos <= maxd:
            curP = Pdel[delDr, D_pos]
        Pi_R[0, pos] += curP * base_prob

        pos -= 1
        D_pos -= 1
        aa -= 1


@nb.njit(fastmath=True, cache=True)
def _d_contribution_one(
    Pi_R, Pij, L3, D, seq_idx,
    d_germ, d_len, d_pdel, d_max, d_zero,
        d_coef1, d_coef2_f1,
        d_agg_c0, d_agg_c1, d_agg_c2, d_deep_off, d_deep_delr,
        d_c1_sp_n, d_c1_sp_pair, d_c1_sp_coef,
    suf1, suf2, codon_allow, mid_left_mask,
    codon_offsets, codon_codes, aa_pair_offsets, aa_pairs,
    v0, base_pair_prob
):
    """Add the contribution of one D allele (with all deletions) to Pi_R.

    Algebraic restructuring:
      * right-boundary terms are aggregated over delDr once (d_coef1,
        d_coef2_f1);
      * the first aligned codon (3 nucleotide positions) is summed
        analytically over all deletion pairs into precomputed tables
        d_agg_c0/c1/c2, grouped by the pair/nucleotide carrying the
        boundary weight;
      * only delDr that fully match the first codon enter the unrolled
        deep walk (_d_walk).
    """
    Ld = d_len[D]
    dseq = d_germ[D]
    Pdel = d_pdel[D]
    max_del = d_max[D]
    zeroD = d_zero[D]
    min_pos = -L3

    # ---------------- Frame 1 ----------------
    for init_pos in range(-1, -L3 - 1, -3):
        _load4(Pij, v0, init_pos)
        for k in range(4):
            Pi_R[k, init_pos] += zeroD * v0[k]

        aa0 = seq_idx[(init_pos + L3) // 3]
        for l in range(4):
            for s in range(4):
                base_pair_prob[l, s] = 0.0
        ci0 = codon_offsets[aa0]
        ci1 = codon_offsets[aa0 + 1]
        for ci in range(ci0, ci1):
            code = codon_codes[ci]
            base_pair_prob[code >> 4, (code >> 2) & 3] += v0[code & 3]

        for row in range(4):
            acc = 0.0
            for s in range(4):
                acc += d_coef1[D, s] * base_pair_prob[row, s]
            Pi_R[row, init_pos - 1] += acc

        pos0 = init_pos - 3
        maxk = pos0 + L3
        aa_w = seq_idx[maxk // 3] if maxk >= 0 else 0
        ap0 = aa_pair_offsets[aa0]
        ap1 = aa_pair_offsets[aa0 + 1]
        for api in range(ap0, ap1):
            g = aa_pairs[api]
            base_prob = base_pair_prob[g >> 2, g & 3]
            if base_prob == 0.0:
                continue
            c2 = d_coef2_f1[D, g]
            if c2 != 0.0:
                Pi_R[0, init_pos - 2] += c2 * base_prob

            if maxk >= 0:
                for nt in range(4):
                    coef = d_agg_c0[0, D, g, nt]
                    if coef != 0.0 and suf1[aa_w, nt] != 0:
                        Pi_R[nt, pos0] += coef * base_prob
            if maxk >= 1:
                nsp = d_c1_sp_n[0, D, g]
                for si in range(nsp):
                    pair2 = d_c1_sp_pair[0, D, g, si]
                    m = mid_left_mask[aa_w, pair2]
                    if m == 0:
                        continue
                    w = d_c1_sp_coef[0, D, g, si] * base_prob
                    if m & 1:
                        Pi_R[0, pos0 - 1] += w
                    if m & 2:
                        Pi_R[1, pos0 - 1] += w
                    if m & 4:
                        Pi_R[2, pos0 - 1] += w
                    if m & 8:
                        Pi_R[3, pos0 - 1] += w
            if maxk >= 2:
                c2s = 0.0
                cw0 = codon_offsets[aa_w]
                cw1 = codon_offsets[aa_w + 1]
                for ci in range(cw0, cw1):
                    c2s += d_agg_c2[0, D, g, codon_codes[ci]]
                if c2s != 0.0:
                    Pi_R[0, pos0 - 2] += c2s * base_prob
                if maxk >= 3:
                    for ci in range(cw0, cw1):
                        trip = codon_codes[ci]
                        st = d_deep_off[0, D, g, trip]
                        en = d_deep_off[0, D, g, trip + 1]
                        for gi in range(st, en):
                            delr = d_deep_delr[0, D, g, gi]
                            maxd = max_del[delr]
                            stop = init_pos - Ld + delr
                            if stop < min_pos:
                                stop = min_pos
                            _d_walk(Pi_R, Pdel, maxd, delr, seq_idx, L3,
                                    dseq, Ld, pos0 - 3, stop, Ld - delr - 6,
                                    base_prob, suf1, suf2, codon_allow,
                                    mid_left_mask)

    # ---------------- Frame 2 ----------------
    for init_pos in range(-2, -L3 - 1, -3):
        _load4(Pij, v0, init_pos)
        for k in range(4):
            Pi_R[k, init_pos] += zeroD * v0[k]

        pos0 = init_pos - 2
        maxk = pos0 + L3
        aa_w = seq_idx[maxk // 3] if maxk >= 0 else 0
        for g in range(4):
            base_prob = v0[g]
            if base_prob == 0.0:
                continue
            c1 = d_coef1[D, g]
            if c1 != 0.0:
                Pi_R[0, init_pos - 1] += c1 * base_prob

            if maxk >= 0:
                for nt in range(4):
                    coef = d_agg_c0[1, D, g, nt]
                    if coef != 0.0 and suf1[aa_w, nt] != 0:
                        Pi_R[nt, pos0] += coef * base_prob
            if maxk >= 1:
                nsp = d_c1_sp_n[1, D, g]
                for si in range(nsp):
                    pair2 = d_c1_sp_pair[1, D, g, si]
                    m = mid_left_mask[aa_w, pair2]
                    if m == 0:
                        continue
                    w = d_c1_sp_coef[1, D, g, si] * base_prob
                    if m & 1:
                        Pi_R[0, pos0 - 1] += w
                    if m & 2:
                        Pi_R[1, pos0 - 1] += w
                    if m & 4:
                        Pi_R[2, pos0 - 1] += w
                    if m & 8:
                        Pi_R[3, pos0 - 1] += w
            if maxk >= 2:
                c2s = 0.0
                cw0 = codon_offsets[aa_w]
                cw1 = codon_offsets[aa_w + 1]
                for ci in range(cw0, cw1):
                    c2s += d_agg_c2[1, D, g, codon_codes[ci]]
                if c2s != 0.0:
                    Pi_R[0, pos0 - 2] += c2s * base_prob
                if maxk >= 3:
                    for ci in range(cw0, cw1):
                        trip = codon_codes[ci]
                        st = d_deep_off[1, D, g, trip]
                        en = d_deep_off[1, D, g, trip + 1]
                        for gi in range(st, en):
                            delr = d_deep_delr[1, D, g, gi]
                            maxd = max_del[delr]
                            stop = init_pos - Ld + delr
                            if stop < min_pos:
                                stop = min_pos
                            _d_walk(Pi_R, Pdel, maxd, delr, seq_idx, L3,
                                    dseq, Ld, pos0 - 3, stop, Ld - delr - 5,
                                    base_prob, suf1, suf2, codon_allow,
                                    mid_left_mask)

    # ---------------- Frame 3 ----------------
    for init_pos in range(-3, -L3 - 1, -3):
        pA = Pij[0, init_pos]
        Pi_R[0, init_pos] += zeroD * pA
        if pA == 0.0:
            continue

        pos0 = init_pos - 1
        maxk = pos0 + L3
        aa_w = seq_idx[maxk // 3] if maxk >= 0 else 0
        if maxk >= 0:
            for nt in range(4):
                coef = d_agg_c0[2, D, 0, nt]
                if coef != 0.0 and suf1[aa_w, nt] != 0:
                    Pi_R[nt, pos0] += coef * pA
        if maxk >= 1:
            nsp = d_c1_sp_n[2, D, 0]
            for si in range(nsp):
                pair2 = d_c1_sp_pair[2, D, 0, si]
                m = mid_left_mask[aa_w, pair2]
                if m == 0:
                    continue
                w = d_c1_sp_coef[2, D, 0, si] * pA
                if m & 1:
                    Pi_R[0, pos0 - 1] += w
                if m & 2:
                    Pi_R[1, pos0 - 1] += w
                if m & 4:
                    Pi_R[2, pos0 - 1] += w
                if m & 8:
                    Pi_R[3, pos0 - 1] += w
        if maxk >= 2:
            c2s = 0.0
            cw0 = codon_offsets[aa_w]
            cw1 = codon_offsets[aa_w + 1]
            for ci in range(cw0, cw1):
                c2s += d_agg_c2[2, D, 0, codon_codes[ci]]
            if c2s != 0.0:
                Pi_R[0, pos0 - 2] += c2s * pA
            if maxk >= 3:
                for ci in range(cw0, cw1):
                    trip = codon_codes[ci]
                    st = d_deep_off[2, D, 0, trip]
                    en = d_deep_off[2, D, 0, trip + 1]
                    for gi in range(st, en):
                        delr = d_deep_delr[2, D, 0, gi]
                        maxd = max_del[delr]
                        stop = init_pos - Ld + delr
                        if stop < min_pos:
                            stop = min_pos
                        _d_walk(Pi_R, Pdel, maxd, delr, seq_idx, L3,
                                dseq, Ld, pos0 - 3, stop, Ld - delr - 4,
                                pA, suf1, suf2, codon_allow,
                                mid_left_mask)


@nb.njit(fastmath=True, cache=True)
def _pgen_vdj_one(
    seq_idx, L,
    vmask, v_start, v_end,
    jmask, j_start, j_end,
    codon_allow, pre1, pre2, suf1, suf2, mid_right_mask, mid_left_mask,
    v_germ, v_len, v_pdel, v_pv,
    j_germ, j_len, j_pdel, j_weight,
    d_germ, d_len, d_pdel, d_max, d_zero,
        d_coef1, d_coef2_f1,
        d_agg_c0, d_agg_c1, d_agg_c2, d_deep_off, d_deep_delr,
        d_c1_sp_n, d_c1_sp_pair, d_c1_sp_coef,
    PD_given_J,
    PinsVD, fnb_vd, znb_vd, Svd, Dvd, Tvd, lDvd, lTvd,
    PinsDJ, fnb_dj, znb_dj, Sdj, Ddj, Tdj, rDdj, rTdj,
    codon_offsets, codon_codes, aa_pair_offsets, aa_pairs,
    Pi_V_buf, Pi_L_buf, Pi_R_buf, tmp_buf, G_buf,
    act_j, act_al, small_buf, base_pair_buf
):
    L3 = 3 * L
    if L3 <= 0:
        return 0.0

    Pi_V = Pi_V_buf[:, :L3]
    Pi_L = Pi_L_buf[:, :L3]
    Pi_R = Pi_R_buf[:, :L3]
    tmp = tmp_buf[:, :L3]
    v0 = small_buf[0]
    cur = small_buf[1]

    # ---------------- Left (V + VD insertion) ----------------
    _zero4(Pi_V, L3)
    max_V_align = 0
    num_delV = v_pdel.shape[1]
    for vi in range(v_start, v_end):
        V = vmask[vi]
        gl = v_len[V]
        al = _align_left(seq_idx, L, v_germ[V], gl, codon_allow, pre1, pre2)
        if al > max_V_align:
            max_V_align = al
        if al <= 0:
            continue
        pv = v_pv[V]
        gV = v_germ[V]
        for pos in range(al):
            deli = gl - pos - 1
            if deli < 0 or deli >= num_delV:
                continue
            w = pv * v_pdel[V, deli]
            if w == 0.0:
                continue
            rem = pos % 3
            if rem == 0:
                Pi_V[gV[pos], pos] += w
            elif rem == 2:
                Pi_V[0, pos] += w
            else:
                aa = seq_idx[pos // 3]
                prev = gV[pos - 1]
                curv = gV[pos]
                m = mid_right_mask[aa, 4 * prev + curv]
                if m & 1:
                    Pi_V[0, pos] += w
                if m & 2:
                    Pi_V[1, pos] += w
                if m & 4:
                    Pi_V[2, pos] += w
                if m & 8:
                    Pi_V[3, pos] += w

    _zero4(Pi_L, L3)
    M_vd = (PinsVD.shape[0] - 1) // 3
    _fill_from_left(Pi_L, seq_idx, Pi_V, PinsVD, fnb_vd, znb_vd,
                    Svd, Dvd, Tvd, lDvd, lTvd, max_V_align,
                    v0, cur, M_vd)

    # ---------------- Right (J + DJ insertion), factored by J ----------------
    # G_buf[m] = F_DJ(J_vec(J_m)) for each active J allele
    M_dj = (PinsDJ.shape[0] - 1) // 3
    num_delJ = j_pdel.shape[1]
    m = 0
    max_jrows = G_buf.shape[0]
    for ji in range(j_start, j_end):
        J = jmask[ji]
        gl = j_len[J]
        al = _align_right(seq_idx, L, j_germ[J], gl, codon_allow, suf1, suf2)
        if al <= 0:
            continue
        if m >= max_jrows:
            # safety, should not happen with workspace sized >= mask length
            break
        _zero4(tmp, L3)
        total = _fill_j_vec(tmp, seq_idx, L, j_germ[J], gl,
                            j_pdel[J], j_weight[J], mid_left_mask, al, num_delJ)
        if total == 0.0:
            continue
        G_row = G_buf[m, :, :L3]
        _zero4(G_row, L3)
        _fill_from_right_one(G_row, seq_idx, tmp, PinsDJ, fnb_dj, znb_dj,
                             Sdj, Ddj, Tdj, rDdj, rTdj, al, v0, cur, M_dj)
        act_j[m] = J
        act_al[m] = al
        m += 1

    # ---------------- D + final dot product ----------------
    _zero4(Pi_R, L3)
    numD = d_len.shape[0]
    max_ins_dj = PinsDJ.shape[0] - 1
    if m > 0:
        # Conservative leftmost support for the combined temporary input.
        min_start = L3
        for mm in range(m):
            st = L3 - act_al[mm] - max_ins_dj - 6
            if st < 0:
                st = 0
            if st < min_start:
                min_start = st
        _zero4(tmp, L3)
        for D in range(numD):
            _zero4_range(tmp, min_start, L3)
            for mm in range(m):
                w = PD_given_J[D, act_j[mm]]
                if w == 0.0:
                    continue
                st = L3 - act_al[mm] - max_ins_dj - 6
                if st < 0:
                    st = 0
                if st < min_start:
                    st = min_start
                Grow = G_buf[mm, :, :L3]
                for k in range(4):
                    for pos in range(st, L3):
                        tmp[k, pos] += w * Grow[k, pos]
            _d_contribution_one(
                Pi_R, tmp, L3, D, seq_idx,
                d_germ, d_len, d_pdel, d_max, d_zero,
                d_coef1, d_coef2_f1,
                d_agg_c0, d_agg_c1, d_agg_c2, d_deep_off, d_deep_delr,
                d_c1_sp_n, d_c1_sp_pair, d_c1_sp_coef,
                suf1, suf2, codon_allow, mid_left_mask,
                codon_offsets, codon_codes, aa_pair_offsets, aa_pairs,
                v0, base_pair_buf
            )

    # final contraction: sum_pos <Pi_L[:,pos], Pi_R[:,pos+1]>
    pgen = 0.0
    v0_local = small_buf[2]
    for pos in range(L3 - 1):
        s = 0.0
        for k in range(4):
            s += Pi_L[k, pos] * Pi_R[k, pos + 1]
        pgen += s
    return pgen


@nb.njit(fastmath=True, cache=True)
def _pgen_vj_one(
    seq_idx, L,
    vmask, v_start, v_end,
    jmask, j_start, j_end,
    codon_allow, pre1, pre2, suf1, suf2, mid_right_mask, mid_left_mask,
    v_germ, v_len, v_pdel,
    j_germ, j_len, j_pdel,
    PVJ,
    PinsVJ, fnb_vj, znb_vj, Svj, Dvj, Tvj, lDvj, lTvj,
    PJ_store, PVJ_store, out_buf, act_j, act_al, small_buf
):
    L3 = 3 * L
    if L3 <= 0:
        return 0.0

    v0 = small_buf[0]
    cur = small_buf[1]
    out = out_buf[:, :L3]
    num_delJ = j_pdel.shape[1]
    max_jrows = PJ_store.shape[0]

    # ---------------- J side ----------------
    rJ = 0
    for ji in range(j_start, j_end):
        J = jmask[ji]
        gl = j_len[J]
        al = _align_right(seq_idx, L, j_germ[J], gl, codon_allow, suf1, suf2)
        if al <= 0:
            continue
        if rJ >= max_jrows:
            break
        row = PJ_store[rJ, :, :L3]
        _zero4(row, L3)
        total = _fill_j_vec(row, seq_idx, L, j_germ[J], gl,
                            j_pdel[J], 1.0, mid_left_mask, al, num_delJ)
        if total > 0.0:
            act_j[rJ] = J
            act_al[rJ] = al
            rJ += 1

    if rJ == 0:
        return 0.0

    # ---------------- V side conditioned on J ----------------
    for r in range(rJ):
        _zero4(PVJ_store[r, :, :L3], L3)

    max_V_align = 0
    num_delV = v_pdel.shape[1]
    for vi in range(v_start, v_end):
        V = vmask[vi]
        gl = v_len[V]
        al = _align_left(seq_idx, L, v_germ[V], gl, codon_allow, pre1, pre2)
        if al > max_V_align:
            max_V_align = al
        if al <= 0:
            continue
        gV = v_germ[V]
        # cache per-V PVJ weights over reduced J list
        for pos in range(al):
            deli = gl - pos - 1
            if deli < 0 or deli >= num_delV:
                continue
            w0 = v_pdel[V, deli]
            if w0 == 0.0:
                continue
            rem = pos % 3
            if rem == 0:
                row_n = gV[pos]
                for r in range(rJ):
                    wj = PVJ[V, act_j[r]]
                    if wj != 0.0:
                        PVJ_store[r, row_n, pos] += w0 * wj
            elif rem == 2:
                for r in range(rJ):
                    wj = PVJ[V, act_j[r]]
                    if wj != 0.0:
                        PVJ_store[r, 0, pos] += w0 * wj
            else:
                aa = seq_idx[pos // 3]
                prev = gV[pos - 1]
                curv = gV[pos]
                m = mid_right_mask[aa, 4 * prev + curv]
                if m != 0:
                    for r in range(rJ):
                        wj = PVJ[V, act_j[r]]
                        if wj == 0.0:
                            continue
                        ww = w0 * wj
                        if m & 1:
                            PVJ_store[r, 0, pos] += ww
                        if m & 2:
                            PVJ_store[r, 1, pos] += ww
                        if m & 4:
                            PVJ_store[r, 2, pos] += ww
                        if m & 8:
                            PVJ_store[r, 3, pos] += ww

    # ---------------- Insertions + final contraction ----------------
    pgen = 0.0
    M_vj = (PinsVJ.shape[0] - 1) // 3
    for r in range(rJ):
        _zero4(out, L3)
        _fill_from_left(out, seq_idx, PVJ_store[r, :, :L3], PinsVJ, fnb_vj, znb_vj,
                        Svj, Dvj, Tvj, lDvj, lTvj, max_V_align,
                        v0, cur, M_vj)
        PJr = PJ_store[r, :, :L3]
        for pos in range(L3 - 1):
            s = 0.0
            for k in range(4):
                s += out[k, pos] * PJr[k, pos + 1]
            pgen += s
    return pgen


@nb.njit(fastmath=True, cache=True)
def pgen_vdj_single(
    seq_idx, L,
    vmask, v_start, v_end, jmask, j_start, j_end,
    codon_allow, pre1, pre2, suf1, suf2, mid_right_mask, mid_left_mask,
    v_germ, v_len, v_pdel, v_pv,
    j_germ, j_len, j_pdel, j_weight,
    d_germ, d_len, d_pdel, d_max, d_zero,
        d_coef1, d_coef2_f1,
        d_agg_c0, d_agg_c1, d_agg_c2, d_deep_off, d_deep_delr,
        d_c1_sp_n, d_c1_sp_pair, d_c1_sp_coef,
    PD_given_J,
    PinsVD, fnb_vd, znb_vd, Svd, Dvd, Tvd, lDvd, lTvd,
    PinsDJ, fnb_dj, znb_dj, Sdj, Ddj, Tdj, rDdj, rTdj,
    codon_offsets, codon_codes, aa_pair_offsets, aa_pairs
):
    L3 = 3 * L
    maxL3 = max(L3, 3)
    maxJ = max(j_end - j_start, 1)
    Pi_V_buf = np.empty((4, maxL3))
    Pi_L_buf = np.empty((4, maxL3))
    Pi_R_buf = np.empty((4, maxL3))
    tmp_buf = np.empty((4, maxL3))
    G_buf = np.empty((maxJ, 4, maxL3))
    act_j = np.empty(maxJ, dtype=np.int64)
    act_al = np.empty(maxJ, dtype=np.int64)
    small_buf = np.empty((4, 4))
    base_pair_buf = np.empty((4, 4))
    return _pgen_vdj_one(
        seq_idx, L, vmask, v_start, v_end, jmask, j_start, j_end,
        codon_allow, pre1, pre2, suf1, suf2, mid_right_mask, mid_left_mask,
        v_germ, v_len, v_pdel, v_pv,
        j_germ, j_len, j_pdel, j_weight,
        d_germ, d_len, d_pdel, d_max, d_zero,
        d_coef1, d_coef2_f1,
        d_agg_c0, d_agg_c1, d_agg_c2, d_deep_off, d_deep_delr,
        d_c1_sp_n, d_c1_sp_pair, d_c1_sp_coef,
        PD_given_J,
        PinsVD, fnb_vd, znb_vd, Svd, Dvd, Tvd, lDvd, lTvd,
        PinsDJ, fnb_dj, znb_dj, Sdj, Ddj, Tdj, rDdj, rTdj,
        codon_offsets, codon_codes, aa_pair_offsets, aa_pairs,
        Pi_V_buf, Pi_L_buf, Pi_R_buf, tmp_buf, G_buf,
        act_j, act_al, small_buf, base_pair_buf
    )


@nb.njit(fastmath=True, cache=True)
def pgen_vj_single(
    seq_idx, L,
    vmask, v_start, v_end, jmask, j_start, j_end,
    codon_allow, pre1, pre2, suf1, suf2, mid_right_mask, mid_left_mask,
    v_germ, v_len, v_pdel,
    j_germ, j_len, j_pdel,
    PVJ,
    PinsVJ, fnb_vj, znb_vj, Svj, Dvj, Tvj, lDvj, lTvj
):
    L3 = 3 * L
    maxL3 = max(L3, 3)
    maxJ = max(j_end - j_start, 1)
    PJ_store = np.empty((maxJ, 4, maxL3))
    PVJ_store = np.empty((maxJ, 4, maxL3))
    out_buf = np.empty((4, maxL3))
    act_j = np.empty(maxJ, dtype=np.int64)
    act_al = np.empty(maxJ, dtype=np.int64)
    small_buf = np.empty((4, 4))
    return _pgen_vj_one(
        seq_idx, L, vmask, v_start, v_end, jmask, j_start, j_end,
        codon_allow, pre1, pre2, suf1, suf2, mid_right_mask, mid_left_mask,
        v_germ, v_len, v_pdel,
        j_germ, j_len, j_pdel,
        PVJ,
        PinsVJ, fnb_vj, znb_vj, Svj, Dvj, Tvj, lDvj, lTvj,
        PJ_store, PVJ_store, out_buf, act_j, act_al, small_buf
    )


@nb.njit(cache=True)
def scatter_encoded_to_padded(flat, offsets, lens, out):
    """Copy a flattened encoded sequence buffer into a zero-padded 2D array."""
    n = out.shape[0]
    for i in range(n):
        L = lens[i]
        o = offsets[i]
        for j in range(L):
            out[i, j] = flat[o + j]


@nb.njit(cache=True)
def encode_nt_flat_to_aa(flat, offsets, nt_lens, codon_map, out, out_lens):
    """Convert flattened nucleotide codes directly to codon-symbol indices."""
    n = out.shape[0]
    for i in range(n):
        L = nt_lens[i] // 3
        out_lens[i] = L
        o = offsets[i]
        for c in range(L):
            n0 = flat[o + 3 * c]
            n1 = flat[o + 3 * c + 1]
            n2 = flat[o + 3 * c + 2]
            out[i, c] = codon_map[16 * n0 + 4 * n1 + n2]


@nb.njit(cache=True)
def build_csr_from_ids(mask_ids, u_off, u_flat, out_off, out_flat):
    """Expand per-sequence unique-mask ids into a CSR index array."""
    n = mask_ids.shape[0]
    out_off[0] = 0
    cur = 0
    for i in range(n):
        uid = mask_ids[i]
        s = u_off[uid]
        e = u_off[uid + 1]
        length = e - s
        out_off[i + 1] = cur + length
        for j in range(length):
            out_flat[cur + j] = u_flat[s + j]
        cur += length


@nb.njit(fastmath=True, nogil=True, cache=True)
def pgen_vdj_chunk(
    aa_seqs, seq_lens, start_i, end_i,
    v_flat, v_off, v_uniform, v_uniform_len,
    j_flat, j_off, j_uniform, j_uniform_len,
    codon_allow, pre1, pre2, suf1, suf2, mid_right_mask, mid_left_mask,
    v_germ, v_len, v_pdel, v_pv,
    j_germ, j_len, j_pdel, j_weight,
    d_germ, d_len, d_pdel, d_max, d_zero,
        d_coef1, d_coef2_f1,
        d_agg_c0, d_agg_c1, d_agg_c2, d_deep_off, d_deep_delr,
        d_c1_sp_n, d_c1_sp_pair, d_c1_sp_coef,
    PD_given_J,
    PinsVD, fnb_vd, znb_vd, Svd, Dvd, Tvd, lDvd, lTvd,
    PinsDJ, fnb_dj, znb_dj, Sdj, Ddj, Tdj, rDdj, rTdj,
    codon_offsets, codon_codes, aa_pair_offsets, aa_pairs,
    maxJ
):
    n = end_i - start_i
    out = np.empty(n, dtype=np.float64)
    if n <= 0:
        return out
    maxL = aa_seqs.shape[1]
    maxL3 = max(3 * maxL, 3)
    Pi_V_buf = np.empty((4, maxL3))
    Pi_L_buf = np.empty((4, maxL3))
    Pi_R_buf = np.empty((4, maxL3))
    tmp_buf = np.empty((4, maxL3))
    G_buf = np.empty((maxJ, 4, maxL3))
    act_j = np.empty(maxJ, dtype=np.int64)
    act_al = np.empty(maxJ, dtype=np.int64)
    small_buf = np.empty((4, 4))
    base_pair_buf = np.empty((4, 4))
    for i in range(start_i, end_i):
        L = seq_lens[i]
        if v_uniform != 0:
            vs = 0
            ve = v_uniform_len
        else:
            vs = v_off[i]
            ve = v_off[i + 1]
        if j_uniform != 0:
            js = 0
            je = j_uniform_len
        else:
            js = j_off[i]
            je = j_off[i + 1]
        out[i - start_i] = _pgen_vdj_one(
            aa_seqs[i, :L], L, v_flat, vs, ve, j_flat, js, je,
            codon_allow, pre1, pre2, suf1, suf2, mid_right_mask, mid_left_mask,
            v_germ, v_len, v_pdel, v_pv,
            j_germ, j_len, j_pdel, j_weight,
            d_germ, d_len, d_pdel, d_max, d_zero,
            d_coef1, d_coef2_f1,
            d_agg_c0, d_agg_c1, d_agg_c2, d_deep_off, d_deep_delr,
            d_c1_sp_n, d_c1_sp_pair, d_c1_sp_coef,
            PD_given_J,
            PinsVD, fnb_vd, znb_vd, Svd, Dvd, Tvd, lDvd, lTvd,
            PinsDJ, fnb_dj, znb_dj, Sdj, Ddj, Tdj, rDdj, rTdj,
            codon_offsets, codon_codes, aa_pair_offsets, aa_pairs,
            Pi_V_buf, Pi_L_buf, Pi_R_buf, tmp_buf, G_buf,
            act_j, act_al, small_buf, base_pair_buf
        )
    return out


@nb.njit(fastmath=True, nogil=True, cache=True)
def pgen_vj_chunk(
    aa_seqs, seq_lens, start_i, end_i,
    v_flat, v_off, v_uniform, v_uniform_len,
    j_flat, j_off, j_uniform, j_uniform_len,
    codon_allow, pre1, pre2, suf1, suf2, mid_right_mask, mid_left_mask,
    v_germ, v_len, v_pdel,
    j_germ, j_len, j_pdel,
    PVJ,
    PinsVJ, fnb_vj, znb_vj, Svj, Dvj, Tvj, lDvj, lTvj,
    maxJ
):
    n = end_i - start_i
    out = np.empty(n, dtype=np.float64)
    if n <= 0:
        return out
    maxL = aa_seqs.shape[1]
    maxL3 = max(3 * maxL, 3)
    PJ_store = np.empty((maxJ, 4, maxL3))
    PVJ_store = np.empty((maxJ, 4, maxL3))
    out_buf = np.empty((4, maxL3))
    act_j = np.empty(maxJ, dtype=np.int64)
    act_al = np.empty(maxJ, dtype=np.int64)
    small_buf = np.empty((4, 4))
    for i in range(start_i, end_i):
        L = seq_lens[i]
        if v_uniform != 0:
            vs = 0
            ve = v_uniform_len
        else:
            vs = v_off[i]
            ve = v_off[i + 1]
        if j_uniform != 0:
            js = 0
            je = j_uniform_len
        else:
            js = j_off[i]
            je = j_off[i + 1]
        out[i - start_i] = _pgen_vj_one(
            aa_seqs[i, :L], L, v_flat, vs, ve, j_flat, js, je,
            codon_allow, pre1, pre2, suf1, suf2, mid_right_mask, mid_left_mask,
            v_germ, v_len, v_pdel,
            j_germ, j_len, j_pdel,
            PVJ,
            PinsVJ, fnb_vj, znb_vj, Svj, Dvj, Tvj, lDvj, lTvj,
            PJ_store, PVJ_store, out_buf, act_j, act_al, small_buf
        )
    return out
