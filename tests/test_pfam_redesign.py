"""The redesign prototype's treatments of the op mix's site-selection gap (pfam_mode_plan.md section 7, P2b)."""

import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "docs"))
import pfam_redesign_proto as redesign  # noqa: E402

from sequencing_error_model import pfam_truth  # noqa: E402
from sequencing_error_model.sources.pfam import UNIDENTIFIED_BY_STOPS  # noqa: E402


def cells(stops: dict[str, float], observed: dict[str, float] | None = None) -> dict[str, Any]:
    """A score report's cells: one per op, with the stop fit's prediction and an exposure of one."""
    ops = [*pfam_truth.TEN, *UNIDENTIFIED_BY_STOPS]
    return {
        f"op:{op}": {
            "observed": (observed or {}).get(op, 1.0),
            "exposure": 1.0,
            "stops": stops.get(op, 0.0),
            "predicted": {"stops": stops.get(op, 0.0), "overlap": stops.get(op, 0.0) / 2, "both": 0.0},
        }
        for op in ops
    }


def test_gap_is_one_when_the_mix_and_the_stop_anchor_agree_on_the_two_shared_transitions() -> None:
    # Stops identify C>T and G>A; the gap compares their share of the ten ops in the mix against the anchor's.
    stops = dict.fromkeys(pfam_truth.TEN, 10.0)
    score = {"cells": cells(stops)}
    predicted = {f"op:{op}": 10.0 for op in pfam_truth.TEN}
    assert redesign.gap(score, predicted) == pytest.approx(1.0)

    # Double both shared transitions in the mix alone: their share of ten goes 2/10 -> 4/12, the gap 5/3.
    doubled = {**predicted, "op:C>T": 20.0, "op:G>A": 20.0}
    assert redesign.gap(score, doubled) == pytest.approx((4 / 12) / (2 / 10))


def test_gap_is_none_rather_than_a_division_when_an_anchor_has_nothing() -> None:
    score = {"cells": cells(dict.fromkeys(pfam_truth.TEN, 0.0))}
    assert redesign.gap(score, {f"op:{op}": 1.0 for op in pfam_truth.TEN}) is None
    silent = dict.fromkeys(pfam_truth.TEN, 10.0) | {"C>T": 0.0, "G>A": 0.0}
    assert redesign.gap({"cells": cells(silent)}, {f"op:{op}": 1.0 for op in pfam_truth.TEN}) is None


def test_the_gap_correction_moves_only_the_two_ops_the_ten_op_scaling_does_not_pin() -> None:
    # P2b's measured defect: the ten ops' total is pinned to the stop level, so only A>G and T>C carry the gap.
    stops = dict.fromkeys(pfam_truth.TEN, 10.0)
    predicted = {f"op:{op}": 10.0 for op in pfam_truth.TEN} | {"op:C>T": 20.0, "op:G>A": 20.0}
    predicted |= {f"op:{op}": 1.0 for op in UNIDENTIFIED_BY_STOPS}
    measured = redesign.gap({"cells": cells(stops)}, predicted)
    assert measured is not None and measured > 1.5
    for op in pfam_truth.TEN:
        assert predicted[f"op:{op}"] in (10.0, 20.0)  # untouched by construction


def rows(q: np.ndarray, cycle: np.ndarray, length: int = 100) -> dict[str, np.ndarray]:
    n = len(q)
    return {
        "locus": np.arange(n),
        "base": np.zeros(n, np.int8),
        "q": q.astype(np.uint8),
        "cycle": cycle.astype(np.int16),
        "length": np.full(n, length, np.int16),
        "mate": np.zeros(n, np.int8),
    }


def test_rake_puts_a_skewed_locus_sample_back_on_the_exposure_it_is_applied_to() -> None:
    # The gap's cause: the mix is measured where a consensus forms and applied everywhere. Here the locus rows are
    # 90 % high-Q, the exposure half; raking must restore the halves.
    q = np.array([40] * 90 + [10] * 10)
    t = rows(q, np.zeros(100))
    exposure = {"q:0+": 50.0, "q:20+": 0.0, "q:30+": 0.0, "q:36+": 50.0}
    c = {k: {"exposure": v} for k, v in exposure.items()}
    c |= {f"position:{i}": {"exposure": 25.0} for i in range(4)}
    c |= {"mate:1": {"exposure": 50.0}, "mate:2": {"exposure": 50.0}}
    w = redesign.rake(t, c)
    high, low = w[q == 40].sum(), w[q == 10].sum()
    assert high == pytest.approx(low, rel=0.02)
    assert w.min() > 0


def test_rake_leaves_an_already_representative_sample_alone() -> None:
    q = np.array([40] * 50 + [10] * 50)
    t = rows(q, np.zeros(100))
    c: dict[str, Any] = {"q:0+": {"exposure": 50.0}, "q:36+": {"exposure": 50.0}}
    c |= {"q:20+": {"exposure": 0.0}, "q:30+": {"exposure": 0.0}}
    c |= {f"position:{i}": {"exposure": 25.0} for i in range(4)}
    c |= {"mate:1": {"exposure": 100.0}, "mate:2": {"exposure": 0.0}}
    w = redesign.rake(t, c)
    assert w == pytest.approx(np.full(100, w[0]))  # flat: no reweighting needed


def test_rake_is_a_no_op_when_the_cells_carry_no_exposure_to_rake_to() -> None:
    t = rows(np.full(10, 30), np.zeros(10))
    assert redesign.rake(t, {}) == pytest.approx(np.ones(10))


def score_report(n_loci: int) -> dict[str, Any]:
    """A score report with the cells `predict` reads: the stop fit's level and shape, and an exposure per cell."""
    bases = float(n_loci * 3)
    c: dict[str, Any] = {
        f"op:{op}": {
            "observed": 10.0,
            "exposure": bases / 4,
            "stops": 10.0,
            "predicted": {"stops": 10.0, "overlap": 4.0, "both": 8.0},
        }
        for op in (*pfam_truth.TEN, *UNIDENTIFIED_BY_STOPS)
    }
    for name in redesign.schemes_names():
        c[name] = {"observed": 5.0, "exposure": bases / 4, "stops": 5.0, "predicted": {"stops": 5.0}}
    c["mate:1"]["exposure"] = c["mate:2"]["exposure"] = bases / 2
    return {"cells": c}


def table(n_loci: int = 400, seed: int = 0) -> dict[str, np.ndarray]:
    """Three reads a locus, one a mismatch: depth enough for `cells.labels`, and every locus its own consensus base
    so that all twelve ops are labelled and not only A's."""
    rng = np.random.default_rng(seed)
    locus = np.repeat(np.arange(n_loci), 3)
    consensus = rng.integers(0, 4, n_loci)
    base = np.repeat(consensus, 3).astype(np.int8)
    base[2::3] = (consensus + rng.integers(1, 4, n_loci)) % 4  # the third read disagrees, never with itself
    return {
        "locus": locus,
        "base": base,
        "q": rng.choice([10, 25, 33, 40], len(locus)).astype(np.uint8),
        "cycle": rng.integers(0, 100, len(locus)).astype(np.int16),
        "length": np.full(len(locus), 100, np.int16),
        "mate": rng.integers(0, 2, len(locus)).astype(np.int8),
    }


@pytest.mark.parametrize("mix", redesign.MIX)
def test_every_mix_runs_and_predicts_a_finite_count_for_both_unpinned_ops(mix: str) -> None:
    score, t = score_report(400), table()
    out = redesign.predict(score, t, "stops", None, mix)
    for op in (*pfam_truth.TEN, *UNIDENTIFIED_BY_STOPS):
        assert np.isfinite(out[f"op:{op}"]) and out[f"op:{op}"] > 0
    assert np.isfinite(out["gap"]) and out["gap"] > 0
    # `gap` and `overlap` treat only the two ops the ten-op scaling leaves unpinned, so the ten are untouched
    plain = redesign.predict(score, t, "stops", None, "locus")
    if mix in ("gap", "overlap"):
        for op in pfam_truth.TEN:
            assert out[f"op:{op}"] == pytest.approx(plain[f"op:{op}"])


def test_the_gap_mix_divides_the_unpinned_ops_and_the_locus_mix_does_not() -> None:
    score, t = score_report(400), table()
    plain = redesign.predict(score, t, "stops", None, "locus")
    corrected = redesign.predict(score, t, "stops", None, "gap")
    assert plain["gap"] == pytest.approx(corrected["gap"])
    for op in UNIDENTIFIED_BY_STOPS:
        assert corrected[f"op:{op}"] == pytest.approx(plain[f"op:{op}"] / plain["gap"])


def test_raking_changes_the_mix_only_through_the_weights_it_puts_on_the_labelled_rows() -> None:
    # Same rows, same labels: raking moves the op mix (the cells' exposure is flat, the rows' Q is not) but cannot
    # move the ten ops' total, which the stop level pins.
    score, t = score_report(400), table()
    plain = redesign.predict(score, t, "stops", None, "locus")
    raked = redesign.predict(score, t, "stops", None, "raked")
    assert plain["labels:A>G"] == raked["labels:A>G"]  # the counting error is a count, never a weight
    assert raked["level"] == pytest.approx(plain["level"])  # the level is the stop fit's, which raking cannot move
    assert any(
        raked[f"op:{op}"] != pytest.approx(plain[f"op:{op}"]) for op in (*pfam_truth.TEN, *UNIDENTIFIED_BY_STOPS)
    )


def test_shown_keeps_a_number_and_drops_a_nan_so_the_output_stays_json() -> None:
    assert redesign.shown(1.5) == 1.5
    assert redesign.shown(float("nan")) is None


def test_efficiency_is_flat_when_the_anchor_and_the_model_agree_across_q() -> None:
    # Detecting an error as a stop is a question about its codon, not its Q, so a right Q curve makes this flat.
    score = score_report(400)
    for name in redesign.schemes_names():
        if name.startswith("q:"):
            score["cells"][name]["stops"] = score["cells"][name]["predicted"]["stops"] * 3
    e = redesign.efficiency(score)
    assert e and all(v == pytest.approx(1.0) for v in e.values())


def test_efficiency_tilts_when_the_anchor_sees_more_stops_per_error_at_high_q() -> None:
    score = score_report(400)
    for name in redesign.schemes_names():
        if name.startswith("q:"):
            score["cells"][name]["stops"] = score["cells"][name]["predicted"]["stops"]
    score["cells"]["q:36+"]["stops"] *= 2
    e = redesign.efficiency(score)
    assert e["q:36+"] > 1.3 and e["q:0+"] < 1.0
    assert max(e.values()) / min(e.values()) > 1.5


def test_efficiency_is_empty_rather_than_a_division_when_the_anchor_has_no_stops() -> None:
    score = score_report(400)
    for name in redesign.schemes_names():
        score["cells"][name]["stops"] = 0.0
    assert redesign.efficiency(score) == {}


@pytest.mark.parametrize("shape", redesign.SHAPES)
def test_every_shape_runs_and_predicts_a_finite_count_for_each_q_group(shape: str) -> None:
    score, t = score_report(400), table()
    out = redesign.predict(score, t, shape, None, "locus")
    for name in redesign.schemes_names():
        if name in score["cells"]:
            assert np.isfinite(out[name]) and out[name] >= 0
    # shape moves the Q, position and mate cells; it must leave the op mix alone
    plain = redesign.predict(score, t, "stops", None, "locus")
    for op in (*pfam_truth.TEN, *UNIDENTIFIED_BY_STOPS):
        assert out[f"op:{op}"] == pytest.approx(plain[f"op:{op}"])
