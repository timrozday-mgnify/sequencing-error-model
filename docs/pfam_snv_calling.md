# Calling SNVs from a Pfam-profile pileup

**Status: a direction, not started.** Everything numbered here was measured for a different purpose — the `pfam`
evidence mode ([pfam_mode_plan.md](pfam_mode_plan.md)) — and is reinterpreted. Nothing has been measured *as* a
variant caller, and the first step (§5.1) is the measurement that would turn one real library's numbers into seven
with truth.

**Scope warning, read first.** Variant calling is explicitly out of this project's scope: [PLAN.md](PLAN.md) §1
puts "variant calling and mutation models as products" outside it, with variation machinery existing only to
separate variation from error. So this is a **spin-off tool, not a deliverable of `sequencing-error-model`**, and
it belongs in kfpfam/kap's repository or its own. This document lives here because the measurements it rests on
are here, and because the pointer is worth more than the tidiness: without it, the next person to ask the question
would re-derive it from a 950-line plan whose headline is a no-go.

---

## 1. The inversion

The `pfam` mode tried to learn a sequencing error model from reads stacked on Pfam profiles. Its most decisive
negative result was that a **consensus per Pfam column does not work** — recorded, verbatim, as: *"a column holds
many genomes, and a rare allele one change from a common one is nearly always another genome."*

Read as a variant caller, that sentence says the column pileup's disagreements are real sequence differences at
high precision. The measurement behind it, from [pfam_mode_plan.md](pfam_mode_plan.md) §12:

| grouping | share of disagreements that are **error** | usable codons (real reads) |
|---|---|---|
| Pfam column, dominant ≥ 50 % | **0.5 %** | 63 % |
| Pfam column, top alleles (any seen twice) | **4 %** | 78 % |
| Pfam column, dominant ≥ 99 %, ≥ 20 deep | 16 % | < 1 % |
| same 4 residues each side (protein) | 50 % | 52 % |
| same 10 residues each side (protein) | 84 % | 27 % |
| locus: same 12 bases each side | 98 % | 53 % |
| locus: same 18 bases each side | 99 % | 46 % |

The error-model work wanted the bottom of that table, where disagreements are almost all error. A caller wants the
top. **The same pileup, read at two resolutions, gives both**, and that is the design.

Every "share that is error" figure above comes from the three-genome rehearsal, which has **no strain variation**,
so its column disagreements were differences between species. The "usable codons" column is real reads
(ERR10889147, 535,458 reads). Mixing provenances in one table is how the original was written; §5 is about fixing
that.

---

## 2. The design

**Two groupings over one pass of one pileup, each the other's control.**

- The **column** — what kap/kfp gives directly — groups homologous positions across the whole family. Its
  disagreements are differences *between* homologues: which taxon, strain or paralog differs at this family
  position.
- The **locus** — the same 12 to 18 bases of flank on either side, over the same reads — groups a molecule with
  neighbours that are the same gene in the same strain. Its disagreements are within-locus: the SNV-like unit.
  Needs ≥ 3 fragments at the locus.

A base that disagrees with its column but agrees with its locus neighbours is a difference between homologues. One
that disagrees with both is an error. The error rate itself comes from the same reads, with the profiles as the
only reference, so the caller is self-calibrating: no training set, no truth, no genome.

**Which resolution answers which question is the thing to be most careful about.** The column's 0.5 % was measured
where there was no strain variation at all, so it is a precision figure for *between-taxon* differences, which are
not genomic SNVs. The locus is the SNV-like unit, and there the honest number is the real-reads one: at 12 bases
of flank on a gut metagenome, about **38 % of disagreements are error, so 62 % are biology** — a workable prior,
and far better than the 2 % that a conserved mock column suggests.

---

## 3. What a reading frame buys that no genomic caller has

**The effect spectrum is a reference-free false-discovery estimate.** Per opportunity, sequencing error is flat
across synonymous, missense and nonsense; biology is not — synonymous ≫ missense ≫ nonsense. So a candidate set's
own effect composition says what fraction of it is real, with no truth set, no training data and no reference.

Measured on real reads at locus resolution, per 10⁻⁴ opportunities: **synonymous 13.8, missense 3.0, nonsense
1.6**. Taking nonsense as approximately all error and error as flat per opportunity calibrates the error rate at
about 1.6, which gives:

| disagreement | share that is real |
|---|---|
| synonymous | **~88 %** |
| missense | **~47 %** |
| nonsense | **~0 %** |

**The uncertainty on this is large and it is the first thing to fix.** The nonsense counts behind it are 7 to 13
reads, so ±30 %, which puts the calibrated error rate anywhere in 1.1–2.1 and the shares at 85–92 % synonymous and
30–63 % missense. One library, one biome, counts in the teens. §5.1 is how that becomes seven libraries with
genomes.

ω — the missense-to-synonymous ratio among alleles that recur — is the parameter that turns effect counts into a
biology fraction, and `pfam_locus.py` already estimates it per sample with no reference, inside the mixture
`rate = E + b × (1, ω, 0)`. Two known limits carried over: ω is taken from recurring alleles, and singleton
variants are younger and less purged, so the true ω is higher and the error term `E` is biased **up**; and ω
depends on divergence (pN/pS near 1 between very close strains, falling to about 0.1 with divergence — Rocha et
al. 2006, Garud et al. 2019, both cited from memory in the source plan and unverified).

---

## 4. What exists already

Reusable without modification:

- **[pfam_locus.py](../src/sequencing_error_model/pfam_locus.py)** — the locus rows, the effect split, recurring
  alleles, ω, and the mixture. It is most of the caller's statistical core. On the mock its per-base rate was
  5.02 ± 0.13 (12 bases), 4.87 (18) and 5.18 (9) against truth 5.03, 4.87 and 5.28.
- **[sources/pfam.py](../src/sequencing_error_model/sources/pfam.py)** — ORF calling, hit reading, and the stop
  anchor, which gives a reference-free error rate that landed within 15 % of the ten-op total in all seven
  libraries with genomes. That is the caller's null hypothesis, obtained from the reads.
- **The `stopless` screen** (`sources.pfam.screen`) — see §6.2.
- **The locus output of fourteen libraries with genomes**, already computed and already brought back. §5.1 needs
  no new runs.

The error model's own measured behaviour is favourable here. Its worst defect — the op mix is estimated at covered
loci and extrapolated library-wide — is not a defect for a caller, which never leaves the pileup, so the biased
domain *is* the domain. Its Q curve is right where the errors are (the lowest Q group holds 75–90 % of the error
budget and is predicted to 0.98–1.01 in every library). Its high-Q tail is wrong by 0.77–1.30, and that one does
matter, because a confident call lives at high Q — though it is small against the likelihood ratio between a
variant and an error.

**Yield:** the locus grouping produced about 15 times the labelled events of the stop anchor from the same reads
(2,170 against 149 in the mock; about 420 against 30 in ERR10889147).

---

## 5. What to measure, cheapest first

### 5.1 Re-score the existing locus output by effect class against truth

The one measurement that costs nothing new. Fourteen libraries with genomes have locus output on disk, and their
effect-split disagreements have never been scored against their genomes *as candidate variants*. That turns §3's
88/47/0 % — one real library, counts in the teens — into seven or fourteen libraries with truth and counts in the
thousands, and it either confirms that the effect spectrum estimates the false-discovery rate or kills the idea
before any tool is written.

It also measures the thing §1's table could not: those libraries are Zymo standards and isolates, so D6331 (five
*E. coli* strains) and the multi-strain standards carry real within-species variation, which the three-genome
rehearsal did not.

### 5.2 Separate the two resolutions on the same reads

Score column-level and locus-level disagreements against the genomes side by side, on libraries where both are
available, to get the precision of each as a caller rather than as an error source. §1's 0.5 % needs redoing on
data that has strain variation in it.

### 5.3 The profile as a prior — see §9, which is the idea with the most in it

### 5.4 Calling at 1× coverage, where no pileup caller can call anything — **stratified by Q**

The one capability with no equivalent elsewhere, and §11 is the argument. Where a locus has no second read,
MGnify members supply an outside consensus: 80 % of exposed codons have a member matching every other residue of
the read, and of those 2,889 of 2,894 agree at the codon too. The five mismatches ran at 1.7 × 10⁻³ per codon
(0.6–4 × 10⁻³) against about 0.5 × 10⁻³ expected of error, so about 70 % are real — which for an error model was a
dead end and for a caller is the signal. Measured on 212 reads over 40 families, so an indication and not a result.

**What makes this worth doing properly is Q.** That 70 % is an average over the whole Q range, and the measured
per-Q rates span 274 to 1013× within a library (§10), so the honest version of this measurement splits those
mismatches by the Q of the differing base. §11's table estimates the result at ~77 % for `q:36+` down to ~0.6 %
for `q:0+`. Re-running it with enough reads to fill the Q bins is the measurement that would turn the single most
valuable claim in this document from arithmetic into a result, and it needs no new sequencing — only more families
than the 40 the original slice covered.

---

## 6. Traps, all of them measured

### 6.1 Never resolve a disagreement by quality

The mate-overlap anchor did, and it failed twice over: its op mix came out 10 times short of the transitions, and
its Q curve collapsed to 0.04–0.08 in the top Q group. One mechanism explains both — if a disagreeing pair is
settled by quality, an error in a high-Q base against a correct low-Q one is blamed on the wrong read, so high-Q
errors go missing and low-Q ones are invented. A caller that breaks ties by quality will inherit exactly this.

### 6.2 Screen inputs for stop-free reads before anything else

ERR16012166 was 56.6 % dark-cycle poly-G artefact, against 0.0 % for six comparable libraries. Two-colour
chemistry reads a dead cluster as G; such a read translates to glycine in the three forward frames and proline in
the three reverse ones (its ORFs were 14.2 % P and 14.1 % G in near-equal counts); and GC-rich junk has no stop
codon, so every frame yields a full-length ORF that matches Pfam's P- and G-rich repeat families in vast numbers.
It cost a week of cluster time and made no progress at all. The screen that catches it costs an hour, admitted its
replacement at 0.013 % stopless — the cleanest of seven — and puts the coding baseline at 0.014–0.33 %.

### 6.3 A column is not a locus, and a mock is not a metagenome

Both of §1's headline figures come from a rehearsal with no strain variation. The 38 % that matters comes from one
real library. The gap between 98 % and 38 % is the entire dynamic range of the problem, and neither end has been
measured on the data a tool would run on.

### 6.4 Requiring clean flanks is a selection on error

Errors cluster, so demanding identical flanks drops the reads that carry them: −2 % of reads at 12 bases and −5 %
at 18 on simulated data, roughly even across Q. Real reads may be worse, and the effect is a downward bias on any
rate estimated this way. An error hotspot that recurs will also be counted as biology, while a PCR error will be
counted as an error.

---

## 7. Sample ledger

Per [PLAN.md](PLAN.md) §2: a sample used to find or tune something cannot also judge it.

**Available for development here, but not independent.** The fourteen libraries with genomes, plus ERR10889147.
None has been looked at as a variant-calling problem, so they are unseen *for this question* — but they are the
libraries the whole `pfam` design was tuned on, so they share its selection, its filters and its thresholds. They
are the right place to do §5.1 and §5.2, and doing so **spends them.**

**To be held back, and chosen before being looked at.** A fresh set, picked once §5.1 says whether there is
anything here. What it needs, from what the error-model rounds learned: reads of 90 bp or more; studies none of
the fourteen came from, so no shared library prep; the `stopless` screen run first; a spread of instrument
chemistries; and — new for this question — **real within-species variation with truth**, which rules out the
three-genome rehearsal and makes D6331-style multi-strain standards and sequenced isolate panels the targets.

---

## 8. Decisions

**2026-12-02 — written up as a separate tool, not as a mode of this project.** *Why:* variant calling is out of
scope per [PLAN.md](PLAN.md) §1, and the honest place for it is kfpfam/kap's repository or its own. *Reversed by:*
a deliberate scope change, which is the user's call and not a side effect of this document existing.

**2026-12-02 — the first step is re-scoring data already on disk, not writing a tool.** *Why:* the whole case rests
on 88/47/0 % from one library with nonsense counts in the teens, and fourteen libraries with genomes can test it
for the cost of an afternoon. *Reversed by:* nothing cheaper appearing.

**2026-12-02 — Q is a stratifier of the measured null, never a probability.** Every rate the caller uses is
measured per Q group in the library at hand; no code path converts a Phred value into an error rate. *Why:* it is
[PLAN.md](PLAN.md) §1's standing rule, and §10 shows what obeying it buys rather than costs -- the nominal Q is
wrong by 2.7 to 7.9× between libraries in the same bin, in both directions. *Reversed by:* nothing; this one is
not up for revision.

**2026-12-02 — the high-Q tail is unparked for this tool, though it stays parked for the error model.** *Why:* the
parking argument was that the top Q group holds most of the bases but little of the error budget. A caller divides
by the high-Q error rate on every confident low-depth call, so the same residual that barely moved a library's
error rate puts a calibrated 45 % posterior anywhere in 39-52 % (§11.1). *Reversed by:* the tool turning out to
need only a ranking and not a probability, in which case 0.77-1.30 is tolerable.

---

## 9. The profile itself as a prior

The idea with the most in it, and untested. A Pfam HMM carries, per match state, an emission distribution over
the twenty residues, fitted to the family's whole alignment. kfpfam already computes the match, so for every
candidate disagreement that distribution is already in hand: `p(b | c)` for the residue the read shows at column
`c`, beside `p(a | c)` for the one its neighbours show.

**The statistic is the ratio, not the probability.** `log p(b | c) / p(a | c)`. A column where everything is
tolerated — a loop, a linker — carries no information and the ratio goes to zero on its own, where a bare
`p(b | c)` would have to be thresholded against the column's entropy by hand. Pfam already reports per-position
information content in bits, which is the same quantity from the other side and worth having in the output either
way.

**What makes it worth more than the other candidates:**

- **It grades missense, which is exactly where the effect spectrum is weakest.** §3 puts synonymous at ~88 % real
  and nonsense at ~0 %, both tight enough to act on; missense sits at ~47 % with a 30–63 % band, which is close to
  useless. The profile says nothing about a synonymous change (same residue, so the ratio is 1 by construction)
  and nothing useful about nonsense (a match state gives a stop ~0 anyway, so it only restates the stop anchor).
  It speaks to missense and almost nothing else. The two signals are therefore complementary rather than
  overlapping: the effect class splits synonymous from the rest, and the profile grades the rest.
- **It is independent of coverage**, so it works at 1× where there is no pileup at all (§5.4) — and it needs no
  database lookup, unlike the MGnify-member route.
- **It is independent of Q, read position and mate**, which is the one measured fact that makes it interesting
  beyond this document: those three are precisely the covariates that could *not* explain the error model's op-mix
  bias (`--mix raked` moved nothing), so a per-column biology prior is a candidate answer to that open question
  as well. See [pfam_mode_plan.md](pfam_mode_plan.md) §1.3.

**Why it is a weak prior, and must be used as one.** Pfam emissions are family-wide and old: they describe what
the family tolerates across its whole divergence, not what this species tolerates now. A residue that is rare in
the family can be fixed in a clade, so the prior is biased toward calling clade-specific variants error — which is
the same direction of bias as everything else in this mode, and so the thing to watch. The emissions are also
Dirichlet-mixture smoothed, so no residue ever gets zero; "the profile forbids it" is never absolute, which is
good for the arithmetic and bad for anyone wanting a hard filter. And it applies only at match states; insert
states have no emission prior worth using.

**The cheap test, same cost class as §5.1.** Take the existing locus disagreements that have truth, bin them by
`log p(b | c) / p(a | c)`, and see whether the biology fraction rises monotonically with it. One pass over data
already on disk, no new runs, and it is a clean negative if the bins come out flat. Do it on the missense
disagreements specifically, since that is the only class it claims anything about.

---

## 10. Quality scores: calibrated, not trusted

Q is the most informative covariate available and the project's rule does not stand in its way. The rule
([PLAN.md](PLAN.md) §1) forbids *deriving* an error rate from Q -- no `10^(-Q/10)` anywhere -- which is close to
what most callers do. It does not forbid conditioning on Q, which is what the error model is for: the rate is
**measured** per Q group from truth-bearing evidence, and Q is the index into that table rather than a probability
in its own right.

The measured table, per base, from the seven libraries with genomes:

| library | `q:0+` | `q:20+` | `q:30+` | `q:36+` | within-library range |
|---|---|---|---|---|---|
| SRR11558947 | 7.19e-02 | 4.23e-03 | 7.63e-04 | 7.10e-05 | **1013x** |
| SRR15702472 | 3.29e-02 | 1.34e-03 | 2.14e-04 | 1.20e-04 | 274x |
| SRR16925273 | 3.83e-02 | 1.52e-03 | 3.05e-04 | 1.24e-04 | 309x |
| SRR23926931 | 4.64e-02 | - | 1.68e-03 | - | |
| SRR32316197 | 6.65e-02 | 1.68e-03 | - | 1.88e-04 | 354x |
| SRR33710516 | 8.47e-02 | 3.13e-03 | - | 9.68e-05 | 875x |
| SRR33795049 | 8.93e-02 | 4.74e-03 | 5.55e-04 | 1.32e-04 | 676x |
| **spread between libraries at the same Q** | **2.7x** | **3.5x** | **7.9x** | **2.7x** | |
| what the Phred value claims | >= 1e-2 | 1e-2 .. 1e-3 | 1e-3 .. 2.5e-4 | <= 2.5e-4 | |

Two things follow, and together they are the case for measuring rather than assuming:

- **Q is worth 274 to 1013x of discrimination within a library.** Nothing else on offer here comes close. A
  disagreement carried by a `q:36+` base and one carried by a `q:0+` base are different events by three orders of
  magnitude, and that is before context.
- **The nominal Q is wrong by 2.7 to 7.9x between libraries in the same bin**, which is exactly the factor a
  per-library measured table recovers and a Phred assumption throws away. Mostly the claim is pessimistic -- every
  library's `q:36+` is below the 2.5e-4 it promises -- but not always: SRR23926931's nominal `q:30+` bases err at
  1.68e-3, worse than the Q30 claim by about 1.7x. A caller trusting Phred would be over-confident there and
  under-confident in the other six, by different amounts.

So Q enters the caller as the first stratifier of the null, not as the null. The same table is what §11 carries into
low-depth calls.

---

## 11. Depth: what high coverage lends to 1x

**This is the architectural reason to want an error model under the caller at all**, rather than a caller alone.
The model is a *library-level* object -- P(error | base, Q, context, position, mate) -- estimated by pooling every
read. Where a column is deep, the pileup carries its own evidence and the model mostly just sets the null. Where a
column is shallow, the pileup carries nothing, and a model estimated **elsewhere in the same library** is the only
thing that can put a number on a single observation. High depth pays for the confidence attached to low depth.

The two anchors turn out to be complementary in depth, not only in which ops they see:

| anchor | depth it needs | what it gives |
|---|---|---|
| in-frame stops | **none** -- a single read in a Pfam hit | the level, within 15 % of the ten-op total in all seven libraries, and the Q curve |
| locus consensus | >= 3 fragments at the locus | about **15x** the labelled events, and all twelve ops |

So deep loci train the model richly and the stop anchor extends it to the whole library, 1x regions included, while
cross-checking the part the deep loci fitted. That symmetry is why this mode was interesting in the first place:
*an error rate from reads at 1x coverage, with no assembly, no matching genome and no mate overlap.*

**What a 1x call compares against**, since there is no local consensus: the profile's emission distribution (§9),
an MGnify member matching the rest of the read (§5.4), or the family's other loci at the same column. The member
route is the one with numbers: mismatches ran at 1.7e-3 per codon against about 0.5e-3 expected of error, so about
**70 %** of them are real -- a confidence on a single read, with no depth anywhere near it.

**Stratifying that by Q is the whole idea, and it is arithmetic on what is already measured.** Taking biology at
about 4e-4 per base from the figure above and the median measured error rate per Q group:

| the one read's base | measured error rate | P(real \| it mismatches) |
|---|---|---|
| `q:36+` | 1.2e-04 | **~77 %** |
| `q:30+` | 5.6e-04 | ~42 % |
| `q:20+` | 3.1e-03 | ~11 % |
| `q:0+` | 6.7e-02 | **~0.6 %** |

A single read's mismatch is worth 77 % at the top of the Q range and under 1 % at the bottom -- a swing of about
130x in the posterior, from a table the library measures on itself, with no Phred assumption, no reference and no
depth. **That is the confidence value, and it is what the error model buys that a caller cannot get alone.**

Treat the table as illustrative: it multiplies a biology prior from 212 reads over 40 families by per-Q rates from
seven libraries, and every number in it should move once §5.1 and a Q-stratified version of §5.4 are run. The
structure is sound; the digits are not yet.

It also makes depth a continuum rather than a cutoff. Callers use hard depth thresholds largely because they have
no calibrated per-observation error rate; with one, two reads at `q:36+` and six at `q:20+` are just different
likelihoods, and the tool can report a posterior at every depth instead of refusing below one.

### 11.1 This unparks the high-Q tail

[pfam_mode_plan.md](pfam_mode_plan.md) §1.2 parks the high-Q residual on the grounds that the top Q group holds
most of the *bases* but little of the error budget, so it is the cheapest of the mode's defects to leave open. **For
a caller that reasoning inverts.** Every confident low-depth call divides by the high-Q error rate, so the one
defect with no candidate fix is the one this tool leans on hardest.

How much it costs, on the table above: the residual is 0.77-1.30, so the `q:36+` posterior of 77 % is really
72-81 %. Tolerable for ranking candidates. But the damage grows as the biology prior falls -- at 1e-4 per base,
which is what a rarer variant class looks like, the same residual turns 45 % into 39-52 %, and that straddles any
decision boundary you would want to put there. So: fine for ordering candidates, not yet fine for a calibrated
probability, and the fix is worth more here than it was to the error model.
