"""Tests for the FastPgen batch API (compute_*_CDR3_pgen_batch)."""
import numpy as np
import pytest
from olga.performance.fast_pgen import FastPgen

AA_SEQS = ['CASSTGQANYGYTF', 'CASSLGQAYEQYF', 'CAWSVAPDRGGYTF', 'CASSPGTGGNEQFF']
NT_SEQS = ['TGTGCCAGCAGTGACGCACAGGGGCGTAATCGTGGGACTGAAGCTTTCTTT',
           'TGTGCCAGTAGTATAACAACCCAGGGCTTGTACGAGCAGTACTTC']


@pytest.fixture(params=['human_t_beta_model', 'human_t_alpha_model'])
def fast_model(request):
    """FastPgen wrapping a VDJ (TRB) and a VJ (TRA) model."""
    pgen_model = request.getfixturevalue(request.param)['pgen_model']
    return pgen_model, FastPgen(pgen_model)


def test_aa_batch_matches_single(fast_model):
    pgen_model, fast = fast_model
    batch = fast.compute_aa_CDR3_pgen_batch(AA_SEQS)
    assert batch.shape == (len(AA_SEQS),)
    expected = [pgen_model.compute_aa_CDR3_pgen(s) for s in AA_SEQS]
    assert np.allclose(batch, expected, rtol=1e-9, atol=0)


def test_nt_batch_matches_single(fast_model):
    pgen_model, fast = fast_model
    batch = fast.compute_nt_CDR3_pgen_batch(NT_SEQS)
    expected = [pgen_model.compute_nt_CDR3_pgen(s, print_warnings=False) for s in NT_SEQS]
    assert np.allclose(batch, expected, rtol=1e-9, atol=0)


def test_aa_batch_with_masks(fast_model):
    pgen_model, fast = fast_model
    v = list(pgen_model.V_allele_names[:2])
    j = list(pgen_model.J_allele_names[:2])
    # Shared masks (list of genes applied to all) vs per-sequence masks
    per_seq_v = [v] * len(AA_SEQS)
    per_seq_j = [j] * len(AA_SEQS)
    batch = fast.compute_aa_CDR3_pgen_batch(AA_SEQS, per_seq_v, per_seq_j)
    expected = [pgen_model.compute_aa_CDR3_pgen(s, v, j) for s in AA_SEQS]
    assert np.allclose(batch, expected, rtol=1e-9, atol=0)
    # Heterogeneous masks: None for some sequences
    mixed_v = [v, None, v, None]
    batch = fast.compute_aa_CDR3_pgen_batch(AA_SEQS, mixed_v, None)
    expected = [pgen_model.compute_aa_CDR3_pgen(s, m) for s, m in zip(AA_SEQS, mixed_v)]
    assert np.allclose(batch, expected, rtol=1e-9, atol=0)


def test_empty_batch(fast_model):
    _, fast = fast_model
    assert fast.compute_aa_CDR3_pgen_batch([]).shape == (0,)
    assert fast.compute_nt_CDR3_pgen_batch([]).shape == (0,)


def test_invalid_sequence_gives_zero(fast_model):
    pgen_model, fast = fast_model
    seqs = [AA_SEQS[0], 'CAS#1ZF', AA_SEQS[1]]
    out = fast.compute_aa_CDR3_pgen_batch(seqs)
    expected = [pgen_model.compute_aa_CDR3_pgen(x, print_warnings=False) for x in seqs]
    assert expected[1] == 0
    assert out[1] == 0
    assert np.allclose(out, expected, rtol=1e-9, atol=0)


@pytest.mark.parametrize('n_jobs', [1, 2, 4])
def test_n_jobs_does_not_change_result(fast_model, n_jobs):
    _, fast = fast_model
    ref = fast.compute_aa_CDR3_pgen_batch(AA_SEQS * 10, n_jobs=1)
    out = fast.compute_aa_CDR3_pgen_batch(AA_SEQS * 10, n_jobs=n_jobs)
    assert np.array_equal(ref, out)


@pytest.mark.slow
def test_large_batch_streaming_path(human_t_beta_model):
    """n >= 4096 with several threads takes the streaming code path."""
    pgen_model = human_t_beta_model['pgen_model']
    fast = FastPgen(pgen_model)
    seqs = (AA_SEQS * 1100)[:4400]
    small = fast.compute_aa_CDR3_pgen_batch(AA_SEQS, n_jobs=1)
    big = fast.compute_aa_CDR3_pgen_batch(seqs, n_jobs=4)
    assert big.shape == (4400,)
    assert np.allclose(big, np.tile(small, 1100), rtol=1e-12, atol=0)
    nt_big = fast.compute_nt_CDR3_pgen_batch((NT_SEQS * 2200)[:4400], n_jobs=4)
    nt_small = fast.compute_nt_CDR3_pgen_batch(NT_SEQS, n_jobs=1)
    assert np.allclose(nt_big, np.tile(nt_small, 2200), rtol=1e-12, atol=0)
