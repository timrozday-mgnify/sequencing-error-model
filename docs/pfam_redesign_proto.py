"""Prototype: P2's redesign, scored on P2's data as development, never as a verdict (pfam_mode_plan.md §7 P2).

P2's diagnosis kept three of the four pieces, each for one job, and dropped the mate-overlap anchor:

- **level**: the stop anchor's fitted ten-op rate per base (P2's `stops` fit, read from P2's score report);
- **shape** over Q group, read-position quarter and mate: `stops` (the default) keeps the stop fit's own curve; or the
  within-locus contrast, `mismatch with the locus'
  majority = b(locus) + e(cell)`, on the ten ops stops identify. `additive` (the contrast's own form): the level plus
  e(cell), centred over the cells' bases; `relative`: (mean + e) / mean times the level. Both carry the shape of the
  locus bases, which are cleaner than the rest by different amounts in different Q groups (P2's diagnosis), so
  neither is the library's shape exactly. **Measured on P2b (2026-12-02), and `stops` wins in all seven libraries**:
  worst cell 0.06-0.79, against 0.78-2.64 for `relative` and 0.41-15.1 for `additive`. Both contrasts blow up in the
  top Q group exactly, 2.5 to 3.6 times high, because a locus mismatch there is mostly biology and not error -- the
  true rate is ~1e-4 while strain variation does not thin out with Q -- so the contrast reads biology as error where
  errors are rarest. An earlier note here, that `relative` is "better in the small high-Q cells", was wrong and is
  withdrawn; it is where it is worst. A shape's `passed` is not the column to read either, since a cell that far out
  is `untested` for want of power: SRR15702472 passes under `relative` with its top Q group at 3.64;
- **op mix**: each substitution's locus label rate (a base against the unanimous base of two or more other reads),
  scaled so the ten ops sum to the level. It is the only source of A>G / T>C here. With `--locus`, each op's labels
  are scaled by the share that P2's locus mixture calls errors (`error_share`), which takes out strains' transitions;
  not where omega >= `MAX_OMEGA`, where the mixture cannot split biology from error.

`--mix` treats the op mix's measured defect, that locus sites are not a representative sample of the library's sites
(P2b's diagnosis, plan section 7). `locus` is the mix as P2b ran it. All three treatments are now measured:

- `gap` divides the two transitions stops cannot identify by the disagreement measured on the two it can (`gap`).
  It is the one that works: five of P2b's seven libraries pass under it against three under `locus`, and of the two
  that still fail, one is its own over-correction (SRR23926931 `A>G` 0.69) and the other never had a mix problem
  (SRR33795049 at 1.03 and 1.05, failing on its Q tail instead). **This is exactly the five-of-seven bar, and it may
  not be read as one** -- it was chosen after seeing these libraries, so reaching the bar on them is what overfitting
  looks like, not evidence. Only libraries that did not choose it can judge it;
- `raked` reweights the labelled rows to P2's whole exposure before the mix is taken (`rake`). **Measured, and it
  changes nothing**: the ratios move in the third decimal (SRR32316197 `A>G` 1.37 -> 1.38, every other library
  unmoved), and no library's verdict changes. So the site selection does not act through Q, read position or mate,
  which are the only margins P2's cells resolve -- it acts through something they do not hold, sequence context or
  coverage or the locus itself. Poststratifying on what is there cannot fix it, and the code is kept for the day the
  cells carry more, not because it helps;
- `overlap` takes the two from the mate-overlap anchor instead. **Measured, and it fails**: 10 times low on exactly
  the four libraries the gap afflicts, and it loses the two libraries `locus` already got right.

The default stays `locus`, which is P2b as it ran, because the one treatment that works is not validated.

Nothing here reads the truth: the shape and the op mix come from the reads alone (`pfam_p2_cells` tables, built from
reads and hits), the level from the stop fit. The truth enters only to judge, against P2's score cells (masked
variant sites, MAPQ >= 20) under P2's rule (`pfam_truth.checks`): ten-op total within 15 %, no cell outside 25 % + 2 sd.

    python docs/pfam_redesign_proto.py SCORE.json TABLE.npz [--locus LOCUS.json] [--output RUN.json]
    python docs/pfam_redesign_proto.py verdict RUN.json ... [--output verdict_p2b]        # P2b's go / no-go (plan §7)
"""

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import pfam_contrast_proto as proto  # noqa: E402
import pfam_p2_cells as cells  # noqa: E402

from sequencing_error_model import pfam_truth  # noqa: E402

BASES = "ACGT"
TEN = np.array([[f"{a}>{b}" in pfam_truth.TEN for b in BASES] for a in BASES])  # source x read base
COMP = str.maketrans("ACGT", "TGCA")
MAX_OMEGA = 0.5  # above it, biology looks like error (missense near synonymous) and the mixture cannot split them


def error_share(locus: dict[str, Any], flank: int = 12, others: int = 2) -> dict[str, float] | None:
    """Per read-orientation substitution, the share of locus labels that are errors, from P2's mixture (`pfam_locus`).

    The mixture is on the coding strand; reads cover both strands of a gene, so a read's X>Y is the coding X>Y on
    one and its complement on the other. Each op takes its complementary pair's share: strains hit both strands
    alike, and the label's own strand asymmetry (8-oxoG G>T against C>A) is kept. None where omega is too high.
    """
    row = next(x for x in locus["loci"] if x["flank"] == flank and x["others"] == others)
    if not (row["omega"] < MAX_OMEGA) or not row["ops"]:
        return None
    ops = locus["ops"]
    errors = {op: row["ops"][op] * sum(row["chance"][i]) for i, op in enumerate(ops)}
    labels = {op: sum(row["labels"][i]) for i, op in enumerate(ops)}
    out = {}
    for op in ops:
        pair = (op, op.translate(COMP))
        n = sum(labels[x] for x in pair)
        out[op] = min(sum(errors[x] for x in pair) / n, 1.0) if n else 1.0
    return out


MIX = ("locus", "gap", "raked", "overlap")
SEEN_BY_STOPS = ("C>T", "G>A")  # the two transitions stops identify, which stand in for the two they cannot


def gap(score: dict[str, Any], predicted: dict[str, float]) -> float | None:
    """How far the locus mix's transition share sits above the stop anchor's, where both can see one.

    The locus sites the mix is measured on are the well-covered conserved subset, whose error spectrum is not the
    library's: transversions thin out there faster than transitions, so the mix over-states transitions, and most of
    all where transitions are a small share of errors to begin with. Stops identify two of the four transitions, so
    their locus-vs-stops disagreement measures that gap for the two stops cannot identify. No truth is read, so this
    carries to P3's real libraries. None where either anchor has nothing here.
    """
    c = score["cells"]
    ten = [f"op:{op}" for op in pfam_truth.TEN if f"op:{op}" in c]
    seen = [f"op:{op}" for op in SEEN_BY_STOPS if f"op:{op}" in c]
    mix, anchor = sum(predicted[k] for k in ten), sum(c[k]["predicted"]["stops"] for k in ten)
    if not (mix and anchor and seen):
        return None
    theirs = sum(c[k]["predicted"]["stops"] for k in seen) / anchor
    return (sum(predicted[k] for k in seen) / mix) / theirs if theirs else None


def rake(t: dict[str, np.ndarray], c: dict[str, Any], rounds: int = 4) -> np.ndarray:
    """A weight per row of `t` putting the locus rows' Q, read-position and mate composition on P2's whole exposure.

    The mix's bias is a sampling one: it is measured where a locus consensus forms and applied everywhere. P2's cells
    give the target composition as marginals only, so this rakes over the three of them (iterative proportional
    fitting) rather than reweighting a joint it cannot see. It corrects the share of the gap that Q, position and mate
    carry; whatever is left is context the cells do not resolve.
    """
    margins = [  # once, not once a round: P2's tables run to tens of millions of rows
        (z, np.array([c[x]["exposure"] if x in c else 0.0 for x in names]), len(names))
        for z, names in schemes(t).values()
    ]
    w = np.ones(len(t["q"]))
    for _ in range(rounds):
        for z, target, n in margins:
            have = np.bincount(z, weights=w, minlength=n)[:n]
            if not (target.sum() and have.sum()):
                continue
            f = np.divide(target / target.sum(), have / have.sum(), out=np.ones(n), where=have > 0)
            w *= f[z]
    return w


COLUMNS = {"locus": np.int64, "base": np.int8, "q": np.uint8, "cycle": np.int16, "length": np.int16, "mate": np.int8}


def load(path: Path, max_rows: int = 50_000_000) -> tuple[dict[str, np.ndarray], int]:
    """Rows in loci, aligned or not (nothing here needs the genome), and every k-th locus beyond `max_rows`.

    Both the contrast and the op mix use loci only, and both stay unbiased on a subset of loci: this bounds memory
    at P2's ~240 M rows a library.
    """
    with np.load(path) as z:
        locus = z["locus"]
        on = locus >= 0
        every = max(1, math.ceil(int(on.sum()) / max_rows))
        keep = on & (locus % every == 0)
        del locus, on
        return {k: z[k][keep].astype(dtype) for k, dtype in COLUMNS.items()}, every


def schemes_names() -> list[str]:
    return [
        *(f"q:{x}+" for x in (0, *pfam_truth._Q_EDGES)),
        *(f"position:{i}" for i in range(pfam_truth._POSITIONS)),
        "mate:1",
        "mate:2",
    ]


def schemes(t: dict[str, np.ndarray]) -> dict[str, tuple[np.ndarray, list[str]]]:
    """Each row's Q, position and mate cell, as `pfam_truth._Cells.groups` names them."""
    position = (t["cycle"].astype(np.int32) * pfam_truth._POSITIONS) // (t["length"].astype(np.int32) + 1)
    edges = (0, *pfam_truth._Q_EDGES)
    return {
        "q": (np.digitize(t["q"], pfam_truth._Q_EDGES).astype(np.int8), [f"q:{x}+" for x in edges]),
        "position": (position.astype(np.int8), [f"position:{i}" for i in range(pfam_truth._POSITIONS)]),
        "mate": (t["mate"], ["mate:1", "mate:2"]),
    }


def predict(
    score: dict[str, Any],
    t: dict[str, np.ndarray],
    shape: str = "stops",
    share: dict[str, float] | None = None,
    mix: str = "locus",
) -> dict[str, float]:
    """Predicted errors per cell of `score` (P2's cells), from the stop fit's level and the reads."""
    c = score["cells"]
    bases = c["mate:1"]["exposure"] + c["mate:2"]["exposure"]
    ten_ops = [f"op:{op}" for op in pfam_truth.TEN]
    level = sum(c[k]["predicted"]["stops"] for k in ten_ops if k in c) / bases  # ten-op errors per base
    counts = cells.locus_counts(t)
    out: dict[str, float] = {}
    if shape == "stops":  # the stop fit's own Q / position / mate curve
        out.update({name: c[name]["predicted"]["stops"] for name in schemes_names() if name in c})
    else:
        # shape: the contrast on ten-op mismatches with the locus majority, every read of a locus of three or more
        at = np.where(t["locus"] >= 0, t["locus"], 0)
        deep = (t["locus"] >= 0) & (counts.sum(1)[at] >= proto.MIN_DEPTH["locus"])
        group = t["locus"][deep]
        majority = counts.argmax(1)[group]
        y = ((t["base"][deep] != majority) & TEN[majority, t["base"][deep]]).astype(np.float64)
        del at, majority
        ybar = float(y.mean())
        for z, names in schemes(t).values():
            e = proto.contrast(group, z[deep], y)
            n = np.array([c[x]["exposure"] if x in c else 0.0 for x in names[: len(e)]])
            if shape == "additive":
                rate = level + e - n @ e / n.sum()  # centred over P2's bases in these cells
            else:
                relative = (ybar + e) / ybar
                rate = level * relative / (n @ relative / n.sum())
            for name, r, k in zip(names, rate, n, strict=False):
                out[name] = max(float(r), 0.0) * k
        del y, group, deep
    # op mix: label rates per substitution, scaled so the ten ops sum to the level
    lab, cons = cells.labels(t, counts)
    src, got = cons[lab], t["base"][lab]
    key16 = src.astype(np.int64) * 4 + got
    labels = np.bincount(key16, minlength=16).reshape(4, 4).astype(float)  # counted, for the mix's counting error
    w = rake(t, c)[lab] if mix == "raked" else None  # the labelled rows on P2's whole exposure
    pairs = np.bincount(key16, weights=w, minlength=16).reshape(4, 4).astype(float)
    per_source = np.bincount(src, weights=w, minlength=4).astype(float)
    if share is not None:  # biology out of the labels, op by op
        pairs *= np.array([[share.get(f"{a}>{b}", 1.0) if a != b else 1.0 for b in BASES] for a in BASES])
    rate = pairs / np.maximum(per_source, 1)[:, None]  # per base of the source
    ten_label = float((pairs * TEN).sum() / per_source.sum())
    for a in range(4):
        for b in range(4):
            if a != b and f"op:{BASES[a]}>{BASES[b]}" in c:
                key = f"op:{BASES[a]}>{BASES[b]}"
                out[key] = float(rate[a, b]) * level / ten_label * c[key]["exposure"]
                out[f"labels:{BASES[a]}>{BASES[b]}"] = float(labels[a, b])
    # the gap is reported whatever the mix: it costs nothing and reads no truth, so it is a diagnostic in its own right
    measured = gap(score, out)
    out["gap"] = measured if measured is not None else float("nan")
    if mix == "gap" and measured:
        for op in pfam_truth.UNIDENTIFIED_BY_STOPS:  # the two ops the ten-op scaling does not pin
            if f"op:{op}" in c:
                out[f"op:{op}"] /= measured
    elif mix == "overlap":  # the anchor's mix only: its own level is 1.4 to 2.2 times low on P2b's libraries
        ten = [f"op:{op}" for op in pfam_truth.TEN if f"op:{op}" in c]
        theirs = sum(c[k]["predicted"]["overlap"] for k in ten)
        for op in pfam_truth.UNIDENTIFIED_BY_STOPS:
            if f"op:{op}" in c and theirs:
                out[f"op:{op}"] = (
                    c[f"op:{op}"]["predicted"]["overlap"] * sum(c[k]["predicted"]["stops"] for k in ten) / theirs
                )
    out["level"] = level
    return out


SHAPES = ("stops", "relative", "additive")


def efficiency(score: dict[str, Any], spec: str = "stops") -> dict[str, float]:
    """Per Q group, the stop anchor's own stops over the model's errors, each as a share of its total.

    Detecting an error as a stop asks whether its codon was one substitution from `TAA`, `TAG` or `TGA`, which is a
    question about the codon and not about the base's Q. So a model whose Q curve is right makes this flat, and a
    tilt in it is the Q curve bending the wrong way -- measured without a genome, so it carries to P3.

    On P2b's libraries it tilts up by 6 to 51 % from `q:0+` to `q:36+`, so the curve is wrong, but the tilt does not
    predict the sign of the error against truth and so is a diagnostic rather than a correction. The likely cause is
    one the fit does not model: the lowest Q group errs at 3 to 9 % a base, where a codon often carries two errors or
    three and still yields at most one stop, so stops per error must fall where the rate is highest.
    """
    c = score["cells"]
    q = [name for name in schemes_names() if name.startswith("q:") and name in c and c[name]["stops"]]
    stops, errors = sum(c[k]["stops"] for k in q), sum(c[k]["predicted"].get(spec, 0.0) for k in q)
    if not (stops and errors):
        return {}
    return {k: (c[k]["stops"] / stops) / (c[k]["predicted"][spec] / errors) for k in q if c[k]["predicted"].get(spec)}


def shown(x: float) -> float | None:
    """NaN out of anything written as JSON: `NaN` is not JSON and a reader of it is a trap (as the screen's gate is)."""
    return x if x == x else None


def judge(score: dict[str, Any], predicted: dict[str, float]) -> dict[str, Any]:
    """P2's checks (`pfam_truth.checks`) with the prototype's predictions in place of a fit's."""
    report = {
        **score,
        "cells": {
            k: {**v, "predicted": {**v["predicted"], "redesign": predicted.get(k, v["predicted"]["stops"])}}
            for k, v in score["cells"].items()
        },
    }
    found = pfam_truth.checks(report, "redesign")
    passed = pfam_truth.passed(found)
    # P2b also judges A>G and T>C, which the locus gives: sd from the op's labels, its observed errors and the level's stops
    stops = sum(score["cells"][f"op:{op}"]["stops"] for op in pfam_truth.TEN if f"op:{op}" in score["cells"])
    for op in pfam_truth.UNIDENTIFIED_BY_STOPS:
        cell, n = score["cells"].get(f"op:{op}"), predicted.get(f"labels:{op}", 0.0)
        if not cell or not cell["observed"]:
            continue
        ratio = predicted[f"op:{op}"] / cell["observed"]
        sd = ratio * math.sqrt(1 / n + 1 / cell["observed"] + 1 / stops) if n and stops else math.inf
        tol = pfam_truth.CELL
        off = abs(ratio - 1)
        result = (
            "untested"
            if not sd <= tol / 2
            else "within"
            if off <= tol
            else "outside"
            if off > tol + 2 * sd
            else "unclear"
        )
        found.append({"check": f"op:{op}", "ratio": ratio, "sd": sd, "tolerance": tol, "result": result})
    if passed is not None:
        passed = passed and not any(c["result"] == "outside" for c in found)
    return {"passed": passed, "checks": found}


def verdict(paths: list[Path], needed: int = 5, out: Path | None = None) -> dict[str, Any]:
    """P2b's go / no-go over the libraries' outputs of this script: go at `needed` passes, no-go once too many failed."""
    runs = {path.name.split(".")[0]: json.loads(path.read_text()) for path in paths}
    passed = {n: r["redesign"]["passed"] for n, r in runs.items()}
    n, failed = sum(x is True for x in passed.values()), sum(x is False for x in passed.values())
    # as pfam_truth.verdict: no-go only when enough libraries failed that the rest could not make it up
    go = "go" if n >= needed else "no-go" if len(runs) >= needed and len(runs) - failed < needed else "undecided"
    result = {"verdict": go, "passed": n, "failed": failed, "libraries": len(runs), "needed": needed, "runs": runs}
    lines = [
        f"# P2b verdict: {go}",
        "",
        f"{n} of {len(runs)} libraries pass ({failed} failed); {needed} are needed.",
        "",
        "| library | passed | mix | gap | tilt | ten-op total | A>G | T>C | outside | both-anchor fit passed |"
        " stops alone passed |",
        "|---|---|---|---|---|---|---|---|---|---|---|",
    ]
    for name, r in sorted(runs.items()):
        by = {c["check"]: c for c in r["redesign"]["checks"]}

        def cell(k: str, by: dict[str, Any] = by) -> str:
            return f"{by[k]['ratio']:.2f} ± {by[k]['sd']:.2f}" if k in by else "-"

        outside = ", ".join(c["check"] for c in r["redesign"]["checks"] if c["result"] == "outside") or "-"
        measured = r.get("gap")
        gap_shown = f"{measured:.2f}" if isinstance(measured, float) and measured == measured else "-"
        # tilt: the stop detection efficiency's spread over the Q groups, which is flat only if the Q curve is right
        eff = [v for v in (r.get("efficiency") or {}).values() if v]
        tilt = f"{max(eff) / min(eff):.2f}" if len(eff) > 1 else "-"
        lines.append(
            f"| {name} | {r['redesign']['passed']} | {r.get('mix', 'locus')} | {gap_shown} | {tilt} | {cell('total')} "
            f"| {cell('op:A>G')} | {cell('op:T>C')} | {outside} | {r['both']['passed']} | {r['stops']['passed']} |"
        )
    if out:
        out.with_suffix(".json").write_text(json.dumps(result, indent=1, default=float))
        out.with_suffix(".md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    return result


def main() -> None:
    if sys.argv[1:2] == ["verdict"]:
        v = argparse.ArgumentParser(prog="pfam_redesign_proto.py verdict", description="P2b's go / no-go")
        v.add_argument("runs", type=Path, nargs="+", help="this script's <run>.json outputs")
        v.add_argument("--needed", type=int, default=5)
        v.add_argument("--output", type=Path, help="prefix: writes PREFIX.md and PREFIX.json")
        args = v.parse_args(sys.argv[2:])
        verdict(args.runs, args.needed, args.output)
        return
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("score", type=Path, help="P2's score/<run>.json")
    p.add_argument("table", type=Path, help="the run's pfam_p2_cells table, .npz")
    p.add_argument("--shape", choices=("stops", "relative", "additive"), default="stops")
    p.add_argument("--mix", choices=MIX, default="locus", help="treat the op mix's site-selection gap (see above)")
    p.add_argument("--compare", action="store_true", help="also report every other --mix, on the one table load")
    p.add_argument("--max-rows", type=int, default=50_000_000, help="every k-th locus beyond this many rows")
    p.add_argument("--locus", type=Path, help="P2's locus/<run>.0.json: take biology out of the op mix by its mixture")
    p.add_argument("--output", type=Path)
    a = p.parse_args()
    score = json.loads(a.score.read_text())
    table, every = load(a.table, a.max_rows)
    share = error_share(json.loads(a.locus.read_text())) if a.locus else None
    predicted = predict(score, table, a.shape, share, a.mix)
    # every mix and every shape on the one table load, which is what costs here: the comparison is a run, not seven.
    # Mix and shape are independent -- mix moves the op cells, shape the Q, position and mate ones -- so they are
    # varied one at a time rather than over all twenty-one pairs.
    others = {name: predict(score, table, a.shape, share, name) for name in MIX if a.compare and name != a.mix}
    shapes = {name: predict(score, table, name, share, a.mix) for name in SHAPES if a.compare and name != a.shape}
    del table
    out = {
        "predicted": predicted,
        "redesign": judge(score, predicted),
        "shape": a.shape,
        "mix": a.mix,
        "gap": shown(predicted["gap"]),
        "efficiency": efficiency(score),  # the Q curve's own tell, read without the genome
        "loci_every": every,
        "error_share": share,
    }
    for spec in ("both", "stops"):
        found = pfam_truth.checks(score, spec)
        out[spec] = {"passed": pfam_truth.passed(found), "checks": found}
    for name, other in ({a.mix: predicted} | others).items() if a.compare else {}.items():
        judged = judge(score, other)
        seen = {c["check"]: c for c in judged["checks"]}
        out.setdefault("mixes", {})[name] = {
            "passed": judged["passed"],
            "gap": shown(other["gap"]),
            **{op: seen[f"op:{op}"]["ratio"] for op in pfam_truth.UNIDENTIFIED_BY_STOPS if f"op:{op}" in seen},
        }
    # the shapes the design offers but P2b never ran, since its default is `stops`: judged here on the same libraries
    for name, other in ({a.shape: predicted} | shapes).items() if a.compare else {}.items():
        judged = judge(score, other)
        seen = {c["check"]: c for c in judged["checks"]}
        cells_q = [k for k in seen if k.startswith(("q:", "position:", "mate:"))]
        out.setdefault("shapes", {})[name] = {
            "passed": judged["passed"],
            "worst": max((abs(seen[k]["ratio"] - 1) for k in cells_q if "ratio" in seen[k]), default=None),
            **{k: seen[k]["ratio"] for k in sorted(cells_q) if "ratio" in seen[k]},
        }
    by = {s: {c["check"]: c for c in out[s]["checks"]} for s in ("both", "stops", "redesign")}
    print(f"passed: both {out['both']['passed']}, stops {out['stops']['passed']}, redesign {out['redesign']['passed']}")
    print(f"{'check':>11} {'both':>14} {'stops':>14} {'redesign':>14}")
    # P2 does not judge A>G and T>C (stops cannot identify them); P2b does (in the checks): shown here against both fits
    for op in pfam_truth.UNIDENTIFIED_BY_STOPS:
        cell = score["cells"].get(f"op:{op}")
        if cell and cell["observed"]:
            fits = {s: cell["predicted"][s] / cell["observed"] for s in ("both", "stops")}
            fits["redesign"] = predicted[f"op:{op}"] / cell["observed"]
            out.setdefault("unjudged", {})[op] = fits
            print(f"{op} (P2: not judged; P2b: judged): " + ", ".join(f"{s} {r:.2f}" for s, r in fits.items()))
    if a.output:
        a.output.write_text(json.dumps(out, indent=1, default=float))
    for name in by["redesign"]:
        row = []
        for s in ("both", "stops", "redesign"):
            x = by[s].get(name, {})
            if "ratio" in x:
                mark = {"within": " ", "outside": "*", "unclear": "?", "untested": "-"}[x["result"]]
                row.append(f"{x['ratio']:>6.2f} ± {x['sd']:.2f}{mark}")
            else:
                row.append(f"{x.get('result', ''):>14}")
        print(f"{name:>11} " + " ".join(f"{r:>14}" for r in row))


if __name__ == "__main__":
    main()
