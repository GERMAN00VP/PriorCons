"""Tests of the filling and of the restoration of the trusted assembly structure."""
import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from priorcons.consensus import fill_consensus, restore_trusted_structure
from priorcons.report import rescued_features
from priorcons.windows import accepted_positions, sliding_windows, trusted_missing_mask


def test_fill_only_missing_positions_with_acgt():
    cons, rescued = fill_consensus("--ACNNNNGTNN--", "TTAGACRN-TACGG", np.ones(14, bool))
    # trusted bases kept although the candidate differs; R, N and gap of the candidate not written
    assert cons == "TTACACNNGTACGG"
    assert rescued.tolist() == [1, 1, 0, 0, 1, 1, 0, 0, 0, 0, 1, 1, 1, 1]
    cons, rescued = fill_consensus("NNNN", "ACGT", np.zeros(4, bool))
    assert cons == "NNNN" and not rescued.any()
    with pytest.raises(ValueError):
        fill_consensus("ACG", "ACGT", np.ones(3, bool))


sequences = st.text(alphabet="ACGTNRY-", min_size=120, max_size=300)


@settings(max_examples=200, deadline=None)
@given(trusted=sequences, candidate=sequences, data=st.data())
def test_property_trusted_calls_never_change_and_only_acgt_is_added(trusted, candidate, data):
    n = min(len(trusted), len(candidate))
    trusted, candidate = trusted[:n], candidate[:n]
    windows = sliding_windows(n, 40, 20)
    passed = data.draw(st.lists(st.booleans(), min_size=len(windows), max_size=len(windows)))
    rows = [{"start": s, "end": e, "passed": p} for (s, e), p in zip(windows, passed)]
    cons, rescued = fill_consensus(trusted, candidate, accepted_positions(rows, n))
    fillable = trusted_missing_mask(trusted)
    for i, (t, c, o) in enumerate(zip(trusted, candidate, cons)):
        if fillable[i] and rescued[i]:
            assert o == c and c in "ACGT"
        else:
            assert o == t


def test_long_trusted_insertions_are_kept():
    dup = "ACGT" * 18  # 72 nt, like the RSV-A G duplication
    final = restore_trusted_structure("AAAA" + dup + "CCCC", "AAAA" + "-" * 72 + "CCCC", "AAAACCCC")
    assert final.sequence == "AAAA" + dup + "CCCC" and final.insertions == [(3, dup)]
    assert final.coordinates.tolist() == [0, 1, 2, 3, 76, 77, 78, 79]


def test_n_only_insertions_skipped_and_mixed_kept():
    final = restore_trusted_structure("AANNCCNANGG", "AA--CC---GG", "AACCGG")
    assert final.sequence == "AACCNANGG"
    assert final.insertions == [(3, "NAN")] and final.skipped_insertions == [(1, "NN")]


def test_insertions_at_both_ends():
    final = restore_trusted_structure("TTACGG", "--ACG-", "ACG")
    assert final.sequence == "TTACGG" and final.insertions == [(-1, "TT"), (2, "G")]


def test_long_gaps_masked_short_kept():
    cons = "A" * 5 + "-" * 16 + "C" * 5 + "-" * 15 + "G"
    ref = "A" * len(cons)
    final = restore_trusted_structure(ref, ref, cons, max_deletion_length=15)
    assert final.sequence == "A" * 5 + "N" * 16 + "C" * 5 + "G" and final.masked_gaps == [(5, 16)]
    assert final.coordinates[21:26].tolist() == [21, 22, 23, 24, 25] and final.coordinates[26] == -1
    final = restore_trusted_structure(ref, ref, cons, max_deletion_length=0)
    assert final.sequence == "A" * 5 + "C" * 5 + "G" and final.masked_gaps == []
    with pytest.raises(ValueError):
        restore_trusted_structure("ACG", "ACG", "AC")


def test_rescued_features_split_by_insertions():
    final = restore_trusted_structure("AAGGGAA", "AA---AA", "AAAA")
    rescued = np.array([False, True, True, False])
    assert rescued_features(rescued, final.coordinates) == [(1, 2), (5, 6)]
