"""Tests of the sliding windows and the window checks."""
import numpy as np
import pytest

from priorcons.windows import (
    WINDOW_STATUSES,
    accepted_positions,
    evaluate_windows,
    sliding_windows,
    trusted_missing_mask,
)


@pytest.mark.parametrize("length,win,overlap", [(100, 100, 50), (1000, 100, 50), (1027, 100, 50),
                                                (15277, 100, 50), (250, 100, 0), (101, 100, 99)])
def test_sliding_windows_cover_every_position(length, win, overlap):
    windows = sliding_windows(length, win, overlap)
    covered = np.zeros(length, dtype=int)
    for s, e in windows:
        assert e - s == win and 0 <= s < e <= length
        covered[s:e] += 1
    assert covered.min() >= 1 and windows[-1][1] == length and len(set(windows)) == len(windows)
    assert sliding_windows(1027, 100, 50)[-1] == (927, 1027)


@pytest.mark.parametrize("length,win,overlap", [(50, 100, 10), (1000, 100, 100), (1000, 100, 150),
                                                (1000, 0, 0), (1000, 100, -1)])
def test_sliding_windows_invalid(length, win, overlap):
    with pytest.raises(ValueError):
        sliding_windows(length, win, overlap)


def test_trusted_missing_mask():
    assert trusted_missing_mask("--ACNN-T--").tolist() == [1, 1, 0, 0, 1, 1, 0, 0, 1, 1]
    assert trusted_missing_mask("ACRYT").tolist() == [0] * 5  # ambiguity symbols are calls
    assert trusted_missing_mask("----").all()


def statuses(trusted, candidate, novel=None, anchors=(), **kwargs):
    """Status of every 20-nt window (overlap 10) of a 40-nt example."""
    novel = np.zeros(len(trusted), bool) if novel is None else novel
    rows = evaluate_windows(sliding_windows(len(trusted), 20, 10), trusted, candidate, novel,
                            list(anchors), **kwargs)
    return [row["status"] for row in rows]


def test_status_pass_and_trusted_complete(genome):
    g = genome(40)
    assert statuses(g[:25] + "NNNNN" + g[30:], g) == ["trusted_complete", "pass", "pass"]


def test_status_no_gain_incomplete_fragmented(genome):
    g = genome(40)
    t = "N" * 20 + g[20:]
    assert statuses(t, "N" * 20 + g[20:])[0] == "no_gain"
    assert statuses(t, "RYKMS" + "N" * 15 + g[20:])[0] == "no_gain"  # ambiguity is never written
    assert statuses(t, g[:15] + "NNNNN" + g[20:], max_candidate_missing=5)[0] == "candidate_too_incomplete"
    assert statuses(t, "AC-GT-AC-GTACGTACGTA" + g[20:])[0] == "candidate_fragmented"


def test_status_candidate_insertion(genome):
    g = genome(40)
    assert statuses("N" * 5 + g[5:], g, anchors=[12])[0] == "candidate_insertion"
    # after position 15: inside windows 0-20 and 10-30 only
    assert statuses("N" * 40, g, anchors=[15]) == ["candidate_insertion", "candidate_insertion", "pass"]
    # after position 19: between windows 0-20 and 20-40, both edges count
    assert statuses("N" * 40, g, anchors=[19]) == ["candidate_insertion"] * 3


def test_status_discordant(genome):
    g = genome(40)
    c = g[:10] + ("A" if g[10] != "A" else "C") + g[11:]
    assert statuses("N" * 5 + g[5:], c)[0] == "discordant"
    assert statuses("N" * 5 + g[5:], c, max_discordant=1)[0] == "pass"


def test_status_neighbor_novel_counts_only_bases_to_write(genome):
    g = genome(40)
    novel = np.zeros(40, bool)
    novel[2] = True
    assert statuses("N" * 5 + g[5:], g, novel=novel)[0] == "neighbor_novel"
    # a novel base at a position the trusted consensus already calls is not written: no effect
    assert statuses("N" * 5 + g[5:], g, novel=np.roll(novel, 10))[0] == "pass"


def test_all_statuses_listed():
    assert len(set(WINDOW_STATUSES)) == 8 and WINDOW_STATUSES[-1] == "pass"


def test_accepted_positions_require_every_covering_window():
    rows = [{"start": 0, "end": 10, "passed": True}, {"start": 5, "end": 15, "passed": False},
            {"start": 10, "end": 20, "passed": True}]
    assert accepted_positions(rows, 20).tolist() == [True] * 5 + [False] * 10 + [True] * 5
    assert np.array_equal(accepted_positions(rows[::-1], 20), accepted_positions(rows, 20))
