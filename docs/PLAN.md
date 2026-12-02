# Plan: sequencing-error-model

The working plan. It holds the purpose, where the work stands, the questions that are open, and a dated record of
what has been measured and decided.

It replaces the phase-and-exit-criteria structure of
[IMPLEMENTATION_PLAN.md](IMPLEMENTATION_PLAN.md), which stays as the reference and the archive: its model
formulation (§5), feasibility analysis (§6), architecture (§7), mode matrix (§8) and landscape (§4) are still the
authority on those things and are referenced from here. Its phase numbering, exit criteria and status markers are
retired. Nothing in it has been deleted, and the findings recorded under its phases remain the detailed record of
how each piece came to be; this plan carries their conclusions forward, not their text.

---

## 1. What this is for

A Python package and CLI that learns a sequencing error model from evidence that carries its own truth, generates
reads from it, and exports it to the simulators people already use.

The question the project exists to answer: **can a usable error model be learned without a reference genome, and
how much is lost against one?**

Four things follow from that, and they are the deliverables:

1. **Learn** from any of several independent kinds of evidence — paired-end overlap, alignment to a reference or
   self-assembly, k-mer consensus, protein-coding structure — each training the same kind of model, so models from
   different evidence can be compared directly.
2. **Model bases and qualities jointly.** The core quantity is a base's error profile *given its own quality score,
   the surrounding bases and qualities*, and context such as read position, mate, strand and read-level state.
3. **Generate** reads with that model, emitting both bases and qualities, keeping the `FASTA in → FASTQ + CIGAR
   out` contract.
4. **Export** to the native formats of maintained simulators, so it plugs into existing pipelines.

Two rules are not negotiable and are repeated in `CLAUDE.md`:

- **Reported quality is a feature and an output, never evidence of error.** No code path derives an error label or
  rate from Q. Error labels come only from truth-bearing sources.
- **Default mode works against an unmodified, pinned skiver release.** No default-mode path depends on fork-only
  outputs.

Out of scope: signal-level simulation, variant calling as a product, abundance and community modelling, error
correction. Quality recalibration is a diagnostic, never a read-rewriting tool.

---

## 2. How to use this plan

There are no phases to complete in order and no exit criteria. The work is research: most of what is written down
here was learned by measuring something, and several things that looked certain turned out to be wrong. The
structure is there to keep that honest, not to schedule it.

**Choosing what to do next.** Take the cheapest measurement that could change your mind. §4 lists the open
questions with, for each, what would settle it and what the next measurement is. Prefer a question whose answer
closes off a direction over one that confirms a direction — a negative result that retires an approach is worth
more than another number supporting one, because it is what stops the work sprawling.

**Develop on samples you have seen; trust a fix only on samples that had no part in making it.** This is how the
work will actually go, and the structure should expect it rather than fight it: a shortcoming turns up on some
samples, a fix is developed by staring at exactly those samples, the fix is then tried on fresh ones, which turn
up a different shortcoming, and so on. Several rounds. The tool is ready not when a bar is cleared but when a
round of fresh samples stops turning up defects worth fixing.

Two things follow, and they are the whole discipline:

- **Keep a ledger of which samples are spent.** A sample used to find or tune a fix cannot also judge it. Record,
  per mode, which datasets have been looked at and which are held unseen — `pfam_mode_plan.md` §1.1 is the
  pattern. Then spend the unseen pool deliberately, a few samples a round, rather than discovering late that
  everything with usable truth has already been used for development.
- **Choose the fresh set before looking at it.** Not a pre-committed pass bar — those were the exit criteria and
  they are gone — but the set itself, and what it would take to say the fix held. Writing down "this is the round
  that judges `gap`" beforehand is cheap; deciding afterwards which libraries counted is not honest.

A fix's status is therefore not pass or fail but **developed on X, survived Y** — and until there is a Y, say so
plainly. The §6 entry for 2026-12-02 is what it looks like when a correction reaches a bar on the samples that
chose it: not a result, just a measurement waiting for data it has not seen.

**When something is measured, record it in §6** with the date, the numbers, and what it changed. When something is
decided, record it in §5 with the reasoning and what would reverse it. Both logs are append-only: a later entry
may withdraw an earlier one, and says so, but does not edit it away. A withdrawn claim is more useful than a
vanished one, because the next person to have the same idea can see it was tried.

**Keep the stages in §3 current** — what holds, what is open — and move detail out to a mode's own document when a
section outgrows a paragraph.

---

## 3. Where the work stands

Five strands. They are not sequential: evidence and variation inform each other, and export work can start on any
mode that is settled.

### 3.1 Foundations — settled

The observation schema, FASTQ statistics, the skiver `analyze` parsers, the model spec with both heads
(error and quality), fitting from exact-position observations, and the native generator with recovery tests.
Repository, CI, and the PR policy. These hold and are not expected to change; the formulation is
IMPLEMENTATION_PLAN.md §5.

### 3.2 Evidence — the live strand

Where a model's error labels come from. Each source is independent of the others, which is the point: they can be
cross-checked.

| source | state | holds | open |
|---|---|---|---|
| `pe-overlap` | the yardstick | Illumina, reference-free, variant-immune by construction, exact positions, full quality windows | `Tile`, an error-head position spline on fixed-length reads, fitting cost |
| `reference` | the other yardstick | all platforms, full model | cross-mode comparison detail |
| `kmer` (default skiver) | **narrowed, not dropped** | the spectrum and the op composition, to three digits, invariant to everything known to be wrong with it | the level, which moves 1.6x with `beta` and 22 % with `p0`; no read ids, so no per-read anything |
| `kmer` (enhanced skiver) | not started | — | needs a new minimal fork; waits on whether the default's niche is worth it |
| `pfam` (coding structure) | **a no-go, diagnosed** | the stop anchor's level, and its Q curve where the errors are (the lowest Q group, 75-90 % of the budget, predicted to 0.98-1.01) | the op mix's site selection, and the high-Q tail. See [pfam_mode_plan.md](pfam_mode_plan.md) |

The `kmer` default-mode question — keep, narrow or drop — was the thing everything else was waiting on under the
old structure. It is answered as *narrow*: see §5, 2026-10-13. What that costs and what it still buys is
IMPLEMENTATION_PLAN.md §6.5.

### 3.3 Variation — in progress

Telling biological variation from sequencing error. A minimal variation simulator exists to size the problem, and
variant-site posteriors exist to separate the two. Both are instruments, not products.

This is where several of the hardest results live, and it keeps turning up in places that look unrelated: the
`pfam` mode's op-mix bias and its high-Q shape failure are both real variation leaking into labels that were
supposed to be errors (§6, 2026-12-02). Expect it anywhere a label comes from agreement between reads rather than
from a reference.

Open: `sites.keys` at position granularity; the cost of whole-key discard biasing surviving context toward
conserved sequence, which is measured nowhere yet.

### 3.4 Export — waiting, deliberately

Exporters read a spec, so they are mostly independent of which evidence produced it. Wave 1 targets ART/art_modern,
InSilicoSeq, Badread and PBSIM3; then wrapper recipes for CAMISIM and MeSS.

Every exporter needs a round-trip test: export, simulate, re-estimate, compare rates within tolerance. That is a
hard requirement, not a gate — an exporter without one is not finished.

Held back because there is no point exporting a model whose level is not trusted. `pe-overlap` and `reference` are
settled enough to export from today, and that is the sensible place to start when this strand opens.

### 3.5 Reports and release — not started

`sem report` as a single HTML page: coverage and filter diagnostics, both heads' fitted effects, calibration
(empirical against reported Q, by context and position), identifiability flags, variation diagnostics, cross-mode
comparison, per-export fidelity, selection traces. Then PyPI, bioconda, and a container image.

---

## 4. Open questions

Each has what would settle it and the next thing to measure. Ordered by what a cheap answer would unblock, not by
importance.

1. **Does the `kmer` level have a trustworthy anchor?** Four remedies are identified and none measured: a
   ridge-free or penalty-swept refit of the hazard window, a level from `kvmer.csv` over the
   `consensus_count_up_to_v*` exposure, the fit-free `summary_read_position.csv` anchor, and `beta` plus a
   sensitivity band on every level. *Next:* all four, on skiver outputs already on disk — arithmetic, no cluster.
   *Settled if* two independent anchors agree inside the band; if they do not, the narrowed mode exports a
   spectrum and declines to state a level.

2. **What does the `pfam` op mix's site selection act through?** Not Q, read position or mate — raking on those
   moves nothing (§6, 2026-12-02). So it acts through something the cells do not hold: sequence context, coverage,
   or locus identity. *Next:* the Pfam profile's own emission distribution, which is free, is per-column, and is
   independent of all three margins that failed — bin the existing locus disagreements by its log-odds and see
   whether the biology fraction tracks it (`pfam_mode_plan.md` §1.3 item 2). *Settled if* some margin removes the
   transition bias at its source; the `gap` correction measures the bias instead of modelling it and works, but
   nothing explains it yet.

3. **The `pfam` high-Q tail.** No candidate fix is in hand: the contrast shapes are worse there, no other anchor's
   Q curve is usable, and the multi-error-codon cause was withdrawn analytically (§6, 2026-12-02). *Next:* nothing
   cheap. Park it — the tail holds most of the bases but little of the error budget, and the mode is a no-go on
   other grounds anyway.

4. **The read-position shape gap** (`kmer` against `reference`, restricted to the overlap's own rows). The one old
   exit that was neither met nor explained. *Next:* one local k = 21 run.

5. **How much does whole-key discard bias surviving context?** Structural, suspected, never sized. *Next:* a
   `bias.py` collision scenario on a repeat-bearing genome at k = 11/15/21, from a ~500 kb excerpt of a real
   assembly rather than a random one.

6. **Does the reference-free multiplicity flag work, and what does it cost on clonal data?** *Next:* `kvmer.csv`
   arithmetic plus one small synthetic run.

7. **`Tile`, and read-level state generally.** Needs real read names: `ERR4334351` has full MiSeq names and
   `ERR10889147` the HiSeq form, so the parser must take both the 5- and 7-field variants.

8. **Does any of this hold on a real metagenome?** Every mode is established on clonal simulations and near-clonal
   real data — isolates, spike-ins, amplicon mocks. The step to a real community is the one that has not been
   taken, and §3.3 is why it is being approached carefully.

9. **What unseen data does each mode still have?** Only `pfam` has a ledger (`pfam_mode_plan.md` §1.1), and
   writing it revealed that all fourteen of its truth-bearing libraries are spent. `pe-overlap`, `reference` and
   `kmer` have no such accounting, and some of their datasets have been looked at repeatedly across the phases
   recorded in the reference plan. *Next:* one table per mode, naming what has been used and what is held.
   *Settled if* each mode can name a fresh set before its next round, rather than after.

10. **Should the model carry a per-molecule error component that never sees Q?** Errors the sample carries into
    the sequencer -- PCR misincorporation, oxidative and deamination damage, end-repair artefacts -- are read
    correctly by the instrument, so Q is blind to them; and they are shared by both mates and by PCR duplicates,
    where sequencing errors are independent. The model has no such component and the generator never emits one
    (reference plan §8: PCR/library errors, Generative "–"). Phase 5 already measured it without naming it as a
    component, and it fits a flat ~2e-4 per base added to the overlap's Q-dependent rate -- **65-74 % of all errors
    at Q36** (§6, 2026-12-02). Two consequences beyond the error model: simulated reads without it lack the main
    source of false low-frequency variants, which matters to anyone benchmarking a caller on them; and `pe-overlap`,
    which cancels it, becomes the clean estimator of the *other* component rather than a biased estimate of the
    whole. *Next:* the per-read/per-molecule split by Q on the P2b libraries, which are paired and have genomes
    (`pfam_snv_calling.md` §5.5). *Settled if* each library shows a floor of its own; then the model gets an
    additive Q-free head with the prep signatures as covariates (op, context, read orientation, position in the
    fragment), and the generator applies it once per fragment, to both mates.

---

## 5. Decisions

Append-only. Each says what was decided, why, and what would reverse it.

**2026-12-02 — the `pfam` mode's defaults stay as they ran, though a correction clears the old bar.** The `gap`
correction takes five of seven libraries where the shipped default takes three, which was the retired rule's go
bar. It does not change the default and is not read as a go. *Why:* it was chosen after seeing those libraries'
results, so clearing their bar is what overfitting looks like rather than evidence. *Reversed by:* a round on libraries
that had no part in choosing it, with that set named before it is looked at.

**2026-12-02 — this plan replaces the phase-and-exit structure.** *Why:* the exit criteria were set before the
measurements that would decide them, and in a research project that mostly produced criteria either already met or
quietly unmeetable, plus an ordering that made unrelated work wait on a gate. What replaces them is not a lighter
set of bars but a rolling loop (§2): find a defect on samples you have, fix it there, then try the fix on samples
you have not. Expect several rounds, and track which samples each round spends, because that pool is the limit.
*Reversed by:* finding that the logs here drift out of date in a way the phase markers did not, in which case the
problem was discipline and not structure.

**2026-10-13 — `kmer` default mode is narrowed, not dropped.** It keeps the spectrum and the op composition, which
measurement found invariant to everything known to be wrong with it, to three digits. It does not claim a level
until question 1 is answered. *Why:* its unique value is a model with no reference, no alignment and no assembly,
which matters for long reads and for Illumina whose mates do not overlap; for the Illumina-first case
`pe-overlap` is also reference-free and strictly better. *Reversed by:* question 1 producing a trustworthy
anchor, which would widen it again.

**Standing — quality is never evidence of error**, and **default mode never depends on fork-only skiver outputs.**
Both predate this log, are in `CLAUDE.md`, and are not up for revision as part of ordinary work.

---

## 6. Results

Append-only, newest first. Measured numbers, and what each changed.

### 2026-12-02 — Phase 5's flat excess is a Q-blind, per-molecule error component

A reinterpretation of numbers already in the reference plan's phase 5, with one new fit. `pe-overlap` labels an
error only where the mates disagree, so an error both mates carry cancels; `reference` sees it. On short inserts
the overlap's rate plus a flat ~0.02 percentage points reproduces the reference rate at every Q but one:

| reported Q | overlap + 0.02 pp | reference | share carried by both mates |
|---|---|---|---|
| 14 | 5.04 / 5.71 % | 4.99 / 5.64 % | ~0 % |
| 27 | 0.194 / 0.253 % | 0.202 / 0.256 % | 9-14 % |
| 32 | 0.073 / 0.063 % | 0.069 / 0.069 % | 23-38 % |
| 36 | 0.029 / 0.028 % | 0.025 / 0.031 % | **65-74 %** |

Q21 is the exception phase 5 already explained (the overlap covers late cycles, cleaner within that bin). About
0.005 pp recurs at a site and is reference error or minor variants, so the prep part is somewhat under 2e-4.

What it changed: **at the top of the Q range, most errors are ones Q cannot see.** Q's discrimination is
discrimination of sequencing error, and it runs out where a per-library floor takes over. Recorded as question 10,
and as a two-component model in `pfam_snv_calling.md` §12, where it matters most -- a caller that counts reads
rather than molecules turns one damaged molecule into a confident variant. One library, one prep, so not yet a
general result.

### 2026-12-02 — `pfam` mode: the P2b redesign measured, and three of four candidate fixes closed

Seven libraries, each judged against its genome. Detail and tables in
[pfam_mode_plan.md](pfam_mode_plan.md) §7. The outcome was a no-go, on two distinct defects.

- **The op mix is estimated on sites that are not a sample of the library.** All four transitions are
  over-predicted together, 1.22 to 1.60, while transversions sit at 0.90-1.04. Not the label's fault: on its own
  sites the locus label's Ti/Tv matches truth to 1-4 % in six of seven libraries, and a stricter consensus does
  not move it. It is the site set — truth's own Ti/Tv on locus sites over all scored sites is 1.17 to 1.30 in
  exactly the afflicted libraries and 0.99 to 1.01 in the others. Transversions thin out faster than transitions
  where a locus consensus forms, and it bites where transitions are a small share of errors to begin with.
- **Of three treatments, one works and two are closed.** `gap`, which measures the bias from the two transitions
  the stop anchor can see and divides the two it cannot by it, takes five of seven libraries (see §5). `raked`,
  which reweights the labelled rows to the whole exposure, **changes nothing** — third decimal at most — so the
  selection does not act through Q, read position or mate, the only margins the cells resolve. `overlap` is ten
  times low on exactly the four libraries that need it.
- **The Q residual is in the tail that holds the bases, not the errors.** The lowest Q group carries 75-90 % of
  the observed errors, at 3 to 9 % a base, and is predicted to 0.98-1.01 in every library. The top group is
  70-98 % of the *bases* and 1.4-17 % of the budget, and that is where 0.77-1.30 sits.
- **Both contrast shapes are worse, and worst where they were offered for.** `stops` wins in all seven, worst cell
  0.06-0.79, against 0.78-2.64 for `relative` and 0.41-15.1 for `additive`; both break 2.5 to 3.6 times high in
  the top Q group. A locus mismatch there is mostly not an error — the true rate is ~1e-4 while strain variation
  does not thin out with Q — so the contrast reads biology as error where errors are rarest. The prototype's claim
  that `relative` is better in the small high-Q cells is **withdrawn**.
- **One claimed cause withdrawn the same day, analytically.** Multi-error codons were blamed for the stop
  anchor's Q tilt. Stops per codon is, to leading order, `p` times the number of single substitutions of that
  codon making a stop, and errors per codon is `3p`, so their ratio is a property of the codon with no dependence
  on `p` at all. The effect enters an order later, pulls both ways, and bounds near 9 % against tilts measured to
  1.49. No change to the stop fit's codon accounting is warranted.
- **What this cost, and the lesson.** Three of the four candidate fixes were closed by measurement and one by
  arithmetic — a good day's work. But the one that survived reached the bar on the libraries that chose it, which
  makes it *developed*, not validated, and the fourteen libraries with truth that this mode has are now all spent
  on development. The lesson is not that the correction is wrong; it is that there was no ledger, so nobody
  noticed the unseen pool emptying. Hence §2's two rules and `pfam_mode_plan.md` §1.1.
- **One library was excluded before any of this**, and that part worked: `ERR16012166` is 56.6 % dark-cycle
  poly-G artefact against 0.0 % for the other six, and the `stopless` screen written to catch it admitted its
  replacement at 0.013 %, the cleanest of the set. A screen written before the data is the structure doing its
  job.

### Earlier

Results from before this log are recorded under their phases in
[IMPLEMENTATION_PLAN.md](IMPLEMENTATION_PLAN.md) — in particular `pe-overlap` (§phase 4), `reference` and
cross-mode comparison (5), `kmer` and its diagnosis (6, 6b), the variation simulator (7) and separating variation
from error (8). The `kmer` default-mode findings that drove the 2026-10-13 decision are collected in §6.5.1.

---

## 7. Reference

- [IMPLEMENTATION_PLAN.md](IMPLEMENTATION_PLAN.md) — model formulation (§5), feasibility and limitations (§6),
  architecture (§7), mode capability matrix (§8), landscape and prior art (§4), testing strategy (§10). Phase
  structure retired; findings intact.
- [pfam_mode_plan.md](pfam_mode_plan.md) — the coding-structure evidence mode in full.
- [pfam_snv_calling.md](pfam_snv_calling.md) — **out of scope** (§1), kept as a pointer: what the `pfam` mode's
  measurements imply for calling SNVs from a Pfam-profile pileup, which several of its negative results support
  rather than block. A spin-off tool for kfpfam/kap or its own repository, not a deliverable here.
- [pe_overlap.md](pe_overlap.md) — the overlap mode.
- [skiver_paper.md](skiver_paper.md), [skiver_paper_review.md](skiver_paper_review.md) — what skiver does and where
  it is weak.
- [test_cost.md](test_cost.md) — the suite's runtime budget.
- `~/Documents/skiver` — the fork, for prior art: `scripts/lib/context_error_models.py`, `error_application.py`,
  `model_selection.py`, `docs/hmm_error_model.md`. Port ideas and tests; not its torch-pickle artifact format.
