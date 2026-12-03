# The `pfam` evidence mode: reads on Pfam profiles, with the profiles as the only reference

**Where it stands: a no-go, twice, with both defects of the redesign diagnosed.** The idea works for the
substitution rate and most of the spectrum (§2, §3), but measured against genomes it does not yet predict them
well enough to be a source. Nothing here is finished or abandoned; §1 says what holds, §1.3 what the live
questions are, and §7 what every run measured.

This document is the mode's own working plan, under [PLAN.md](PLAN.md), whose §2 sets how it is used: take the
cheapest measurement that could change your mind, develop a fix on libraries you have seen, and trust it only once
it survives libraries that had no part in making it. §1.1's ledger is what keeps that honest here, since
truth-bearing libraries are the thing this mode can run out of.

`P0`, `P1`, `P2` and `P2b` below are the names of runs that happened, not stages to pass through: the code uses
them (`runs_p2b.csv`, `params.p2b`, `VERDICT_P2B`), so they stay as identifiers. The gates they used to carry --
each one blocking the next, with an exit criterion written as a bar -- are retired, for the reasons in PLAN.md §5.

**Idea.** Stack a metagenome's reads on Pfam profiles with [kfpfam](https://github.com/timrozday-mgnify/kfpfam).
Biological variation differs from column to column; sequencing error is the same everywhere. Use that to
separate them, with the profiles as the only reference.

## 1. Where it stands

**The idea is sound and the premise holds: anchor on something biology cannot explain.** The shared-component idea
does not identify the error on its own (§2). Two anchors do: **in-frame stops** (any read, ten ops) and **mate
overlap** (paired reads that overlap, all twelve ops; §3.8). They are complementary, which was the design's
whole hope, and §1.2's last entry is what became of the second one.

**What it would give that no other mode can:** an error rate from reads at **1x coverage, with no assembly, no
matching genome and no mate overlap**. ERR10889147, the development library, is such a case -- only 3 % of its
pairs place in `pe-overlap`, and those are contaminated by repeats.

**What it will not give:** `A>G` / `T>C` from stops at all, a full `Context(L,R)`, or a fine-grained model from a
small library. Its scope is a **rate, op-composition and Q / position / mate source**, and a check on the other
modes. Not a fourth full mode.

**What two runs against truth measured** (§7):

| | holds | does not |
|---|---|---|
| `P2`, both anchors | the stop anchor alone gets the ten-op total within 15 % in all seven libraries | the mate-overlap anchor undershoots in six and pulls the combined fit to 0.67-0.93 |
| `P2b`, the redesign | the level, and the Q curve where the errors are: the lowest Q group is 75-90 % of the error budget and is predicted to 0.98-1.01 everywhere | the op mix, which is estimated on sites that are not a sample of the library; and the high-Q tail, 0.77-1.30 |

So the honest summary is: **the level is good, the shape is good where it matters, the op mix is biased by site
selection, and the high-Q tail is wrong with no fix in hand.** Two of those three problems have a measured cause
and one of them has a correction that works but is not yet trusted (§1.2).

### 1.1 Sample ledger

Libraries with truth are the resource this mode spends. A fix found by looking at a library cannot also be judged
by it, so each round of development burns some, and the ledger is what stops a correction being called validated
on the data that shaped it.

**Spent on development** -- these can measure a mechanism but can no longer judge a fix:

| library | standard | used by | why it is spent |
|---|---|---|---|
| ERR10889147 | none (real gut) | `P0`, `P1` | the whole design was tuned on it: T1, the exposure weight, family weights, the overlap guard |
| `P2`'s seven | D6300, D6305/6, D6331, K-12 | `P2` | the no-go, and then the redesign was built by diagnosing them |
| `P2b`'s seven | D6300, D6305/6, D6331, K-12 | `P2b` | the second no-go, and all three mix treatments and all three shapes were chosen by looking at them |

Fourteen libraries with genomes, plus the development library. Two notes on what that pool is worth: SRR23926931
came from `P2`'s own study (the only D6331 without a human background), so it was never fully independent even in
`P2b`; and SRR16925273 was a named spare, held out before any `P2b` data existed and swapped in for ERR16012166 on
2026-12-01 when that library turned out to be artefact -- which is the one place the old structure worked exactly
as intended.

**Unseen, and what the next round needs.** Not yet chosen. The pool is not scarce in principle -- Zymo D6300,
D6305/D6306 and D6331 runs are plentiful in the SRA and the standards' genomes cover them -- but a set has to be
picked, and picked **before** looking at any of it. Requirements, from what the two runs learned: reads of 90 bp or
more (§6); studies none of the fourteen came from, so no shared library prep; the `stopless` screen run first
(§7, `P2b`), which costs an hour and would have saved a week; and a spread of instrument chemistries, because the
two-colour / four-colour split turned out to matter for the artefact and for the Ti/Tv spread that drives the mix
bias.

### 1.2 Decisions

Append-only. What was decided, why, and what would reverse it.

**2026-12-02 -- the defaults stay as `P2b` ran them, though `gap` clears the old bar.** The `gap` correction takes
five of seven libraries where the shipped default takes three. The default stays `locus` and the no-go stands.
*Why:* `gap` was chosen by looking at those libraries, so clearing their bar is what overfitting looks like. This
is not a verdict on `gap`, which may well be right -- it is a statement that these libraries cannot be the ones to
say so. *Reversed by:* a round on unseen libraries (§1.1) in which `gap` holds.

**2026-12-02 -- `raked` and `overlap` are closed, and the code kept.** Both measured and both fail, for reasons
that are now understood rather than suspected (§7). *Why keep them:* the next person to have either idea should be
able to see it was tried and what it did. `raked` additionally becomes useful the day the cells table carries more
than Q, position and mate. *Reversed by:* a richer cells table, for `raked` only.

**2026-12-02 -- the high-Q tail is parked, not being worked.** *Why:* no candidate fix survives (the contrasts are
worse there, no other anchor's Q curve is usable, the multi-error-codon cause was withdrawn analytically), and the
tail holds most of the bases but little of the error budget, so it is the least costly of the mode's defects to
leave open. *Reversed by:* a candidate appearing, or the mode becoming usable otherwise and the tail becoming the
thing that blocks it. **A candidate cause, noted the same day:** a per-library error floor that Q cannot see
(errors the sample carried in before sequencing), which would stop the rate falling at the top of the Q range by a
library-specific amount. The two libraries where `q:30+` to `q:36+` flattens most (1.78x, 2.46x) are the two most
under-predicted (0.77, 0.87); three of four are monotone, the isolate breaks it, and instrument Q binning confounds
it ([pfam_snv_calling.md](pfam_snv_calling.md) §11.1, §12; the test is its §5.5). **Also noted:** for the spin-off caller of §1.4 the parking argument inverts, since
every confident low-depth call divides by the high-Q error rate -- so if that tool is built, this becomes its first
problem rather than its last ([pfam_snv_calling.md](pfam_snv_calling.md) §11.1).

**2026-12-01 -- ERR16012166 is excluded as unanalysable, and a human named the spare.** Measured at 56.6 %
dark-cycle artefact before it returned any result (§7, `P2b`). *Why a human:* a library quietly dropped would move
whatever bar is in use; an exclusion recorded with its measurement and its replacement does not. *Reversed by:*
nothing -- the measurement stands and the library cannot be searched.

**2026-11-25 -- the mate-overlap anchor is dropped from the design.** `P2` showed it undershooting in six of seven
libraries and pulling the combined fit low. `P2b` then measured why, twice over: if a disagreeing pair is settled
by quality, an error in a high-Q base against a correct low-Q one is blamed on the wrong mate, so high-Q errors go
missing and low-Q ones are invented -- which shows up as both a 10x deficit in its op mix and a collapse of its Q
curve to 0.04-0.08 in the top group. *Reversed by:* a direction assignment that does not use quality.

### 1.3 What is live

Ordered by what a cheap answer would unblock.

1. **Pick the unseen set** (§1.1). Nothing else can be trusted until this exists, and it costs an afternoon of
   accession-hunting plus the `stopless` screen. Do it before the next fix, not after.
2. **What does the op mix's site selection act through?** Not Q, read position or mate -- raking on those moves
   nothing. So it is sequence context, coverage, or locus identity, and one candidate covariate added to the cells
   table would test it. A cause here would replace `gap`'s measurement of the bias with a model of it.

   **The best candidate covariate is the profile's own emission distribution**, and it is free: kfpfam already
   computes the match, so every column carries `p(residue | column)` over the family's whole alignment. The ratio
   `log p(observed | c) / p(consensus | c)` is a per-column prior on whether a disagreement is a residue the family
   tolerates, and it is independent of Q, position and mate by construction -- which is exactly what the three
   margins that failed are not. It speaks only to missense changes (a synonymous one has the same residue, so the
   ratio is 1; a nonsense one the profile scores near zero anyway, which only restates the stop anchor), and that
   is a fair match to the defect: the transition excess is concentrated in the ops real variation favours.
   Cheap test, no new runs: bin the existing locus disagreements that have truth by that ratio and see whether the
   biology fraction rises with it. Flat bins kill it. Caveat the result will need: Pfam emissions describe what the
   family tolerates over its whole divergence, not what this clade tolerates now, so a residue rare in the family
   can be fixed in a strain and the prior is biased toward calling clade-specific variants error -- the same
   direction as every other bias in this mode. [pfam_snv_calling.md](pfam_snv_calling.md) §9 has it in full, since
   it matters more for a caller than for the error model.
3. **Real libraries, for plausibility rather than accuracy** (no genomes, so no truth): the three biome runs long
   enough (freshwater 145 bp, human gut 112, marine 151), the two 250 bp runs (DRR160704 soil, DRR092732 deep sea),
   and ERR10889147, each 5 M pairs by stride (`observations.subset`; file order is biased). Soil ERR5866877 (75 bp)
   and bird gut ERR6785304 (72 bp, DNBSEQ) are too short (§6) and are worth running only to show the mode refuses
   them. Report rate, ops, Q / position / mate curves, the floor interval, the T1 plateau, standard additions at
   two doses, and a stop-code check (per-stop `TAA`/`TAG`/`TGA` excess by family, to catch recoding: code 4, 11,
   15, and selenocysteine). Compare with `pe-overlap` where it works and with `kmer` default mode's spectrum on the
   same reads (§14) -- whether the stops' rate holds outside coding DNA and stop-adjacent contexts.
4. **Tiers 2 and 3** (§4, §13.2). Tier 2 against `A>G` / `T>C` truth in the mocks, worth keeping only if it gets
   within 25 % at Illumina rates. Both are downstream of the mix being fixed, since they inherit it.
5. **Long reads.** One ONT R10 and one HiFi mock, with BATH or frameshift-joined kfpfam hits, for indel rate and
   length mod 3 against `reference`. Independent of the substitution problems above, so it could go first if long
   reads become the priority.
6. **Integration, if the mode ever becomes a source.** §1.1, §5.6 and §8 of the reference plan, the README, the
   user guide, and a repeat of the novelty search. No exporter work: exporters read a spec, and this adds a source, not
   a component.

### 1.4 A spin-off this mode's negatives point at

The column-consensus result of §12 — that a consensus per Pfam column does not identify the error, because a rare
allele one change from a common one is nearly always another genome — is a variant caller's positive. The same
pileup read at two resolutions gives a caller both its signal and its null, and a reading frame makes the effect
spectrum a reference-free false-discovery estimate, which no genomic caller has.
[pfam_snv_calling.md](pfam_snv_calling.md) collects what is already measured and what the cheap first test is. It
is **out of this project's scope** (PLAN.md §1 puts variant calling outside it), so it is a separate tool and not
a direction of this mode; it is recorded because the measurements it rests on are here.

### 1.5 The two things that worked

Worth keeping in view, because both were cheap and both paid:

- **The `stopless` screen.** Written before the data, to catch what ERR16012166 turned out to be. It admitted that
  library's replacement at 0.013 % stopless, the cleanest of seven, and it costs an hour against the week
  ERR16012166 cost (§7, `P2b`).
- **Naming a spare in advance.** It meant a library could be excluded on a measurement without anyone having to
  argue about whether the exclusion was convenient.

## 2. Why the shared component needs an anchor

For a codon of a read at column k of family f, with true codon c and observed codon y:

    P(y | f, k, z) = Σ_c π_fk(c) · E_z(y | c)

π is the biology, free per column. E is the error, shared, and a function of covariates z (Q window, cycle, mate).
Knowing only that E is shared is not enough. Any error rate can be traded for diversity in every π, so a plain
matrix factorisation (NMF, topic model) has no unique answer. It becomes unique if some columns are known to
have π = 0 at some codons. This is the "anchor word" / separability condition of topic models.

| Anchor | Where π is ~0 | Identifies | Measured biological floor |
|---|---|---|---|
| **Mate overlap on one molecule** (added 2026-11-24, user's question) | not needed: both mates carry the same biology | all 12 ops, every context and Q, at overlapped cycles. Not PCR errors | none from biology; PCR errors cancel, and misplaced pairs are the risk (§3.8) |
| **In-frame stop inside a domain** | every column | the rate; 10 of 12 ops; Q, position, mate effects | ≤ 2 × 10⁻⁴ per base (§3) |
| **Frameshift inside a domain** (indel length not a multiple of 3) | every column | indel rate, and length mod 3 | not measured; too few at 125 bp |
| **Non-consensus codon at an invariant column** | a few hundred columns | all 12 ops, in principle | 2–7 × 10⁻³ non-consensus codons (§3.6) |
| **Within-column contrast** (same column, different Q, cycle or mate) | not needed: biology does not depend on cycle | the *shape* over Q, cycle, mate. Never the level | none; it has no level |

The stop anchor is the nonsense-mutation-target method, used in virology to estimate mutation rates
([Cuevas et al. 2009](https://www.uv.es/rsanjuan/Cuevas%20JVirol%2009.pdf);
[Pauly et al. 2017](https://elifesciences.org/articles/26437)). There, the stops that cannot survive count
replication errors, and sequencing error is the nuisance. Here sequencing error is the target. A search found no
earlier use for metagenomic sequencing error. The nearest relatives are DRISEE (artifactual duplicates,
[PMC3369934](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3369934/)) and shadow regression
([PMC3495688](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3495688/)), neither of which uses coding constraint.
That search was short, and P5 repeats it before anything is claimed as new.

**Two ops are invisible to stops.** No `A>G` or `T>C` change, on either strand, turns a sense codon into a stop
(`pfam_proto.py check` enumerates them). The other ten do. Genes lie on either strand of a read, so all ten are seen in
read orientation.

## 3. What was measured

ERR10889147 (HiSeq 2 × 125, human gut, 1.07 M reads), Pfam 38.2, kfpfam Mode A, ungapped HMMER hits.

**3.1 Exposure.** A codon is *exposed* when the rest of the read still places it, without that codon: one side scores
≥ T1 = 30 bits and the other ≥ 6. A codon's own errors therefore cannot decide whether it is counted, which is the
answer to the "don't select reads by similarity" warning in phase 11. 2.8 M exposed codons, 148,000 reads,
3,689 families. The top 500 families hold 67 % of it, and 1,000 hold 86 %.

**3.2 Standard additions.** Uniform substitutions were added to 400,000 reads, then **ORF calling, kfpfam and
HMMER were all rerun**. The recovered increment over the undosed run, divided by the dose, should be 1:

| | dose 0.002 | dose 0.01 |
|---|---|---|
| T1 25, hits cut at 25 bits (first rule) | 0.51 | **0.40** |
| T1 25, hits not cut | 1.06 | 0.91 |
| **T1 30** | 1.16 ± 0.10 | **1.02 ± 0.03** |
| T1 35 | 1.20 ± 0.11 | 1.01 ± 0.04 |
| T1 40 | 1.16 ± 0.13 | 1.00 ± 0.05 |
| T1 45 | 1.24 ± 0.15 | 0.97 ± 0.06 |

- **The first rule loses half the errors, and a weaker test hid it.** Injecting errors *after* the hits were found gave
  1.00–1.05. The rule compared raw profile bits with HMMER's domain score, which is several bits lower. A
  stop-truncated ORF then passed the exposure test and still missed the hit cut.
- **Any GA-only alignment table has this problem.** See P1.
- At T1 25 the undosed run has 483 stops against 77 at T1 30: chance homology in wrong frames. **The plateau over T1
  is itself the diagnostic**, and every report prints it.
- The 0.002 column is 1.5–2 standard errors high, with a shared baseline, so its rows are not independent. P2 settles it.

**3.3 Spectrum.** An EM assigns each stop to the codon it came from. At dose 0.01 (3.3 × 10⁻³ per op) all ten ops
come back at 2.6–3.8 × 10⁻³, end to end (0.77–1.15 of the truth). Attribution needs the **sample's own stack** as prior:
with the HMM's emissions alone `C>T` / `G>A` came out 1.45x too high and `A>C`, `C>G`, `T>G` collapsed to 0. This
is the part of the original idea that pays: the column's own reads say what the codon was. In a second test with a skewed
spectrum (rates 2 × 10⁻⁴ to 3 × 10⁻³, errors added after the hits, first rule), the stack gave the eight better-exposed ops 0.83–1.24 of
the truth, but `A>C` 0.68 and `T>G` 0.36: those have the fewest events and are still biased low. The prior weight (1) was set after
seeing that table, so P1 chooses it on held-out data.

**3.4 It behaves like error.** Five families excluded (3.5), T1 35, stops per 10⁶ codons:

| lowest Q in the codon | < 15 | 15–19 | 20–29 | 30–35 | ≥ 36 | | R1 | R2 |
|---|---|---|---|---|---|---|---|---|
| | 160 (5 stops) | 550 (18) | 100 (10) | 16 (5) | 21 (33) | | 29 (30) | 40 (41) |

A 25-fold range between Q 15–19 and Q ≥ 30, with Q entering only as a covariate of counted stops, never as a label. Position is flat
within noise. Estimated base rate 4.5–7 × 10⁻⁴ (T1 40 to 30), floor included.

**3.5 The floor is biology, and partly not bacteria.** Five families hold 37 of 108 stops. The worst, `PF29843`
`ORF2p_C`, is by its name **human LINE-1** (dead retroelement copies in host reads; not checked by mapping): 19 stops in 978 codons, and `PUB_ORF2p` adds 2 in
65. The others are a transposase (`Y1_Tnp`), `Zincin_1` (8 stops in 115 codons, at one column) and `NAD-GH`. The five are 0.3 % of the codons. Stops at Q ≥ 36 stay flat at
21 per 10⁶ codons, i.e. ≤ 2 × 10⁻⁴ per base, as an upper bound on the remaining floor: it may be pseudogenes, recoded
genomes or real errors. Reported Q cannot split these, and this plan does not use it to.

**3.6 Invariant columns are weak for Illumina.** At columns that never varied in half the reads (≥ 30 codons), 0.7 % of
held-out codons differ (0.2 % at ≥ 100 codons and 99 % conserved), flat in Q, so it is biology. As a substitution rate that is 1–3 × 10⁻³, 2–6x the
error we want, and the ≥ 100 case is only 6 columns. Usable at ONT error rates, or for `A>G` / `T>C` with the mixture model and far more data.

**3.7 Indels.** About a dozen candidate frameshift pairs in 1.07 M reads. Too few at 125 bp, as expected (§6).

**3.8 Mate overlap as a second anchor.** Two facts.

*It makes the original idea work.* With π_fk free per column and E shared, one read per base does not determine E:
four starts of an EM on exact counts give 0.017–0.031 for a true 0.0168. Both mates over one base do: every start
returns 0.0168, for every op, **because columns differ**. The same two-mate data with every column alike gives
0.15–0.18. So diverse biological variation is what identifies the shared error, once each molecule is read twice
(`pfam_proto.py identify`; infinite data, no Q or context, so a statement about identifiability, not precision). The stack also tells
which mate erred, which `pe-overlap` decides from base composition and its own symmetry.

*It gives a second, independent estimate here.* Pairs whose mates sit on opposite strands of the same family and columns
propose an overlap; the bases outside the counted codons confirm it (≥ 20 of them, ≤ 2 % mismatched, so the
check never sees the counted bases). Of 1,018 pairs, 801 match outside and 161 disagree there by > 20 %: **false
overlaps from tandem-repeat families** (`SH3_5`, `Choline_bind`, `S1`, `YadA_head`, `CshA_repeat`, ...), which a panel can
exclude by name. The 751 pairs that pass at ≤ 2 % hold 20,871 bases and 31 mismatches: 7 × 10⁻⁴ per base per mate, or **2 × 10⁻⁴** without one
family's two pairs, which hold 22 of the 31. (That exclusion looks at the outcome, so it is a range, not an estimate.) The
stop anchor gives 4.5–7 × 10⁻⁴, with floor and PCR error inside and over all cycles. The two agree to within what 9–31
events allow.

*What overlap cannot do alone.* It exists only for short inserts, only at overlapped (late) cycles, never for long or single-end reads, and it is
blind to PCR errors. So the anchors serve different purposes:

| | Stops | Overlap |
|---|---|---|
| Libraries | any reads, any depth | short inserts |
| Ops, contexts | ten ops, stop-adjacent | all |
| PCR/library error | included | excluded |
| Pseudogene floor | inside the rate | **measures it**: a stop in both mates is biology or PCR, in one mate is the sequencer |
| Needs the other? | overlap splits its floor | stops check cycles and reads that do not overlap |

The last row is why both belong in one fit. A stop read by both mates is not a sequencing error, whatever its Q, so the overlap gives a
**Q-free floor**, which 3.5 could not. Here it has no power: 1.4 stops expected in the shared codons, one found, in one mate.

## 4. Inference

Tiers, each kept only if it beats the one before on held-out data and on mocks.

- **Tier 1: stop anchor (P1).** The EM of 3.3. For each stop, a fractional count per candidate source op; for
  each sense codon, the ops that *would* have made a stop. This is a partially observed categorical: a base
  exposes some ops only. It maps on to head E through one change: `fit.error._mask` already drops the impossible
  self-substitution, so let a row also carry the set of ops it can show, and condition the softmax on `=` plus that set.
  Output is the existing `CountTable` with fractional counts, `truth=True`, fields `op, q, q±1, pos_start, pos_end, mate`.
  Family random effects (a Gamma or Beta-Binomial on the stop rate) replace the Poisson cut in 3.5, so a family with
  excess stops loses weight instead of being dropped by hand.
- **Tier 1b: overlap anchor (P1).** Two-view EM over (family, column) with the stack as prior, sharing E with Tier 1, so stops
  constrain the rate and overlap the twelve ops. Reuse `pe_overlap.place` and its rival guard, and require its offset to equal
  the one the HMM columns imply: **two independent placements**, which should rescue part of what failed on ERR10889147. Both
  mates' rows then go through the existing soft-EM, with π_fk in place of base composition.
- **Tier 2: whole-codon mixture (P4, only if needed).** The model of §2 with π_fk a Dirichlet around the stack,
  fitted by EM over all codons with a point mass at "invariant". It adds `A>G` / `T>C`, and more events. It is expected to fail for Illumina by 3.6 and
  to be useful for ONT.
- **Tier 3: covariate contrast (P4; §13.2).** A logit with a fixed effect per column. It adds the shape of `A>G` / `T>C` over Q and
  cycle, with the level left `identified = false` (§5.6's convention for flagged components).
- **Not planned:** plain NMF, a VAE or a Bayesian hierarchical sampler. They re-create the identifiability problem of
  §2 and add nothing the EM lacks.

**Level.** Report the stop rate with the floor **inside** it, and a separate interval for the floor from P2. Never subtract a
floor inferred from reported Q.

## 5. Where it fits the rules and the existing modes

- Q is never a label: stops are labelled by the profile and the genetic code. 3.4 is a diagnostic.
- `kmer` default mode and its pinned skiver are untouched.
- Truth failures are unlike the other three modes': it needs coding sequence and the standard code (table 11), and it counts PCR
  errors. `pe-overlap` minus `pfam` is therefore another PCR/library estimate, where a library supports both.
- Bias to expect: coding DNA only, conserved families, and stop-adjacent contexts. On the coding strand `C>T` is only seen
  at `CAA`/`CAG`/`CGA` and `G>A` only at `TGG`. So a rate per op is an average over these contexts, and it differs from the
  genome-wide one if error is context-dependent. `Context(L,R)` is fixed at 0 and flagged.

| Component | `pfam` mode |
|---|---|
| Substitution rate, 10 ops | yes |
| `A>G`, `T>C` | where mates overlap (Tier 1b); otherwise no (Tier 2 or 3) |
| centre Q, Q window, position, mate, tile | yes, given enough stops |
| `Context(L,R)`, homopolymer, clustering | no |
| indels | long reads; short reads by locus if §13.1 pays |
| head Q | from the FASTQ, as in `kmer` |

## 6. Yield: what reads buy

At 125 bp and T1 30, one million reads give about 270 stops per 10⁻³ of error (**at P1's T1 35: about 200**, so
multiply the reads below by 1.3). The opportunity is 0.8 M per million
reads, summed over ops; rare ops get 4 %.

| Target | Stops | Reads at 10⁻³ |
|---|---|---|
| total rate to 5 % | 400 | 1.5 M |
| each of the 10 ops to 10 % | ~100 for the rarest | ~10 M |
| Q × position × mate as in `pe-overlap` | ~10,000 | ~37 M |
| `QualityWindow(m)` | ~100,000 | ~370 M: not a real option |

Illumina libraries of 10–50 M pairs fit this. Reads under 90 bp will lose most exposure, since T1 needs about 25 codons
of domain, and that was not measured. Long reads gain twice: one anchor covers several domains, and frameshifts
become usable, but **HMMER's ungapped ORF search is the wrong aligner there**. It needs a frameshift-aware
profile aligner ([BATH](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11223822/), HMMER-derived), and at ONT error rates ORFs
break too often for kfpfam's six-frame input. P4 tests this.

## 7. Results

Newest first. Each entry is what a run measured and what it changed. A later entry may withdraw an earlier claim
and says so; nothing is edited away, because an idea that was tried and failed is worth more on the record than
one that vanished.

### 2026-12-02 -- `P2b`: the redesign against truth, on libraries `P2` did not use (HPC)

**Design, fixed by the prototype above** (`pfam_redesign_proto.py`, default `--shape stops` with `--locus`): the stop fit of P2 (T1 35, T2 6, Pfam
39.0, kfpfam Mode A) gives the level and the Q / position / mate shape; the substitution mix is the locus label (a base against the unanimous base of two
or more other reads of its locus, 12 bases each side), each op scaled by its complementary pair's error share from the locus mixture
(`pfam_locus`), except where the mixture's omega is 0.5 or more, where the raw label is used. The mate-overlap anchor is not used. No standard additions.

**Libraries** (`workflows/pfam/runs_p2b.csv`), seven, none of them P2's and six from studies P2 did not use:

| run | standard | instrument | read length | pairs kept | study |
|---|---|---|---|---|---|
| SRR32316197 | D6305 | NovaSeq 6000 | 151 | every 4th of 18.0 M | PRJNA1222139 |
| SRR33710516 | D6300 | NovaSeq 6000 | 134 | every 6th of 28.3 M | PRJNA1268178 |
| SRR15702472 | D6300 | NextSeq 500 | 142 | every 5th of 21.2 M | PRJNA759733 |
| SRR16925273 | D6300 | NextSeq 500 | 140 mean | all 4.90 M | PRJNA777429; **the spare, swapped in 2026-12-01** for ERR16012166 (below) |
| SRR33795049 | D6305/D6306 | MiSeq | 301 | every 4th of 15.2 M | PRJNA1271121 |
| SRR23926931 | D6331 | NovaSeq 6000 | 150 | every 6th of 28.0 M | PRJNA804004, **P2's study** (SRR23926920): not independent, the only D6331 without a human background |
| SRR11558947 | *E. coli* K-12 MG1655 (isolate) | HiSeq 2000 | 150 | every 2nd of 7.5 M | PRJNA615952; truth U00096.3 |

The truth is P2's (`pfam_truth score`: minimap2 to the genomes, MAPQ >= 20, variant sites at >= 20 % masked). The std genomes cover D6300, D6305/D6306
(same ten strains); D6331's 21. SRR16925273 (D6300, NextSeq 500, 4.9 M pairs, PRJNA777429) was held out of the seven on 2026-11-27 so that P2's bar
stays as agreed, and is the spare that replaced ERR16012166 on 2026-12-01. The rule and the count of seven are unchanged: the replacement was named
before any P2b data existed, and the library it replaced returned no result to choose on. ENA gives SRR16925273 4,895,959 pairs and 1,368,451,825 bases,
so 140 bases a read on average and no stride (`every_n` 1), which keeps it in family with the 3.8-4.7 M pairs of the others. Screen it for the artefact
below before the run: it is a NextSeq 500, the same two-colour chemistry, though the set's other NextSeq 500 is clean.

**ERR16012166 is dark-cycle artefact, measured 2026-12-01, before it returned any result.** 56.6 % of its 2.03 M kept R1 reads carry a run of 20 or more
G; SRR33795049's are 0.0 %. Two-colour chemistry reads a dead cluster as G, and such a read translates to glycine in the three forward frames and to
proline in the three reverse ones: its ORFs are 14.2 % P and 14.1 % G in near-equal counts, against about 4.7 % and 7 % in protein. GC-rich junk has no
stop codon, so every frame yields a full-length ORF (mean 41.6 aa of a 150 bp read) and those low-complexity peptides match Pfam's P- and G-rich repeat
families in vast numbers at Mode A's `E <= 1000`. The library's SEARCH therefore made no progress at all: one block of 400,000 ORFs in five hours on two
different nodes, against one every 2.9 seconds for the other six, while 32 threads stayed pegged. It is the smallest library of the seven by ORF count,
so this is its sequence, not its size.

Filtering the artefact out cannot rescue it: that removes 56.6 % of its reads and leaves a half-depth library whose exposure is not comparable with the
others'. The exclusion is on sequence, not on quality scores (section 5), and not on any result of the design, since it produced none.

**The screen, pre-registered 2026-12-01, before P3 and before any further P2b result.** `pfam screen` counts, on the strided reads a run
analyses, the fraction of reads with no stop codon in any of their six frames (`stopless`), and reports the stops per position against what the
reads' own base composition predicts (`ratio`) and the GC. `SCREEN` runs it per library on the undosed reads, publishes `screen/<run>.0.screen.json`
beside the verdict, and **stops the run** when `stopless` exceeds `--max_stopless`, which is **1 %**.

- Why `stopless`: a stop codon at any offset of either strand falls in exactly one of the six frames, so a read with none contains none of TAA, TAG,
  TGA, TTA, CTA, TCA -- one substring test. A homopolymer read is stopless whichever base it is: TAA needs a T, so poly-A qualifies as surely as
  poly-G.
- **Measured on P2b's six good libraries, 2026-12-01**, which is what the threshold should be read against rather than the 10⁻⁶ of random sequence:

  | library | instrument | `stopless` | `ratio` | gc |
  |---|---|---|---|---|
  | SRR33710516 | NovaSeq 6000 | 0.33 % | 0.852 | 0.498 |
  | SRR32316197 | NovaSeq 6000 | 0.21 % | 0.871 | 0.463 |
  | SRR15702472 | NextSeq 500 | 0.18 % | 0.877 | 0.461 |
  | SRR23926931 | NovaSeq 6000 | 0.10 % | 0.818 | 0.478 |
  | SRR11558947 | HiSeq 2000 | 0.020 % | 0.847 | 0.512 |
  | SRR33795049 | MiSeq | 0.014 % | 0.866 | 0.456 |

  Real libraries are 100 to 3,000 times the random-sequence expectation, so 1 % sits a factor of 3 above the worst of them and 57 below
  ERR16012166's 56.6 %: it catches a library that cannot be analysed, not one that is merely imperfect. The threshold stands, since it still
  separates them; the earlier claim of four orders of magnitude of headroom below it was wrong, and these six are QC baselines, not a result of the
  design, so recording them does not touch the rule.
- The stopless fraction tracks the chemistry: the three two-colour instruments give 0.10-0.33 %, the MiSeq and HiSeq 0.014-0.020 %, a factor of 10 to
  20. A low background of the same dark-cycle artefact is in every two-colour library, and only in ERR16012166 does it take the library over.
- Open, not acted on: a surviving fraction of a few tenths of a percent still adds exposure with no stops, biasing the rate down by however much of
  it clears T1. Whether low-complexity ORFs reach 35 bits at all is measurable from the fits, and until it is, dropping stopless reads from exposure
  is an unmeasured change rather than a fix.
- Why it stops the run rather than dropping the library: the rule counts libraries, five of seven to go and three to no-go, so a library quietly
  excluded would move the bar. A human excludes it, names the spare, and records it here, as was done for ERR16012166.
- Why not quality: section 5 forbids deriving error from Q, and a Q filter would miss this anyway -- two-colour chemistry reads a dead cluster as a
  confident G. The screen looks only at sequence. Trimming the Q range would also remove the data that calibrates the model's low-Q end.
- `ratio` and `gc` are reported, not gated: the expectation uses each library's own composition, so random sequence sits at 1 whatever its GC and a
  departure means the library is a mixture rather than one thing. The six above put the coding baseline at 0.82-0.88, tight enough that a threshold
  could be set once the seventh is in -- but a mixture of artefact and real reads raises the ratio (0.57 poly-G in random sequence gives 1.95), so
  anything gated on it must be two-sided, and `stopless` already catches what P2b met.
- The trial of P2's step 2 now runs every library at 20,000 pairs, not one, which is what would have caught ERR16012166 in an hour.

The criterion catches that one library and nothing else. Of the kept R1 reads, the fraction carrying a run of 20 or more G is 56.6 % for ERR16012166 and
0.0 % for every other library of the seven: SRR32316197, SRR33710516, SRR15702472, SRR23926931, SRR33795049 and SRR11558947. SRR15702472 is a NextSeq 500
and SRR33710516 and SRR32316197 are NovaSeqs, so it is not two-colour chemistry that is being excluded, it is this run. Before a library joins the set,
screen it:

```bash
zcat <r1>.fastq.gz | awk 'NR%4==2' | awk '{n++} /GGGGGGGGGGGGGGGGGGGG/ {g++} END {printf "%.1f%% of %d\n", 100*g/n, n}'
```

**The rule this run was judged against** (`pfam_redesign_proto.py verdict`), recorded as it stood: agreed 2026-11-27, before any `P2b`
data, and not changed after. It is history now, not a live bar -- PLAN.md §5 retires the structure -- but it is why the result below
could not be argued with afterwards, and §1.2's first entry is what it cost. A library passed if, for the design:
- P2's checks pass (`pfam_truth.checks`, `passed`): the ten-op total within 15 %, the floor's 95 % bound <= 2 × 10⁻⁴, no op, Q group, mate or position
  quarter `outside` 25 % + 2 sd, each check counted only where its sd is at most half its tolerance; and
- **`A>G` and `T>C` are judged too**, at 25 % + 2 sd, with sd = ratio × √(1 / labels of that op + 1 / observed + 1 / stops in the fit), and the same
  power condition. A library whose total has no power neither passes nor fails.

**Go** if five of the seven pass, **no-go** once three have failed. Reported, not judged: the both-anchor and stops-alone fits on the same libraries, and
the locus and contrast scoring of `diagnose.sh`.

**Result (2026-12-02): no-go.** Three of seven pass, four failed, five were needed. The screen admitted SRR16925273 at 0.013 % stopless, the cleanest of
the seven, and all seven searches ran at the measured block rate, so the run itself is sound. The rule stood as written.

| library | passed | ten-op total | A>G | T>C | 4 transitions | 8 transversions | Ti/Tv | truth Ti/Tv |
|---|---|---|---|---|---|---|---|---|
| SRR11558947 | yes | 1.00 | 1.03 | 0.97 | 1.01 | 1.00 | 1.02 | 0.341 |
| SRR33710516 | yes | 0.97 | 1.11 | 1.01 | 0.99 | 0.98 | 1.01 | 0.607 |
| SRR15702472 | yes | 0.94 | 1.16 | 1.26 | 1.22 | 0.93 | 1.31 | 0.085 |
| SRR16925273 | no | 0.91 | 1.19 | 1.36 | 1.23 | 0.90 | 1.37 | 0.071 |
| SRR32316197 | no | 1.05 | 1.37 | 1.41 | 1.36 | 1.04 | 1.31 | 0.061 |
| SRR23926931 | no | 1.04 | 1.32 | 1.76 | 1.60 | 1.02 | 1.56 | 0.058 |
| SRR33795049 | no | 1.13 | 1.10 | 1.12 | 1.14 | 1.13 | 1.01 | 0.319 |

**Two failures, not one.**

- **The op mix is measured on sites that are not a sample of the library (four libraries).** All *four* transitions are over-predicted together while the
  transversions sit at 0.90-1.04; `C>T` reaches 2.20 and `G>A` 1.54 in SRR23926931 but both are `untested` for want of labels, so `A>G` and `T>C` are
  not specially broken, they are the only transitions with the power to show it. What makes them the ones that fail is structural: `level / ten_label`
  pins the ten ops' *total* to the independently fitted stop level, which absorbs the aggregate error, and the two transitions ride the same scale
  factor with nothing pinning them.
- **The Q shape (SRR33795049).** Its mix is right (Ti/Tv 1.01) and its whole error is a rise in Q: 1.09, 1.21, 1.29, 1.43 at `q:0+`, `q:20+`, `q:30+`,
  `q:36+`. The sign flips between libraries (SRR15702472 and SRR16925273 *fall* to 0.72 and 0.79 at `q:36+`), so it is the known approximation of the
  design above -- the locus bases are cleaner than the rest by different amounts in different Q groups -- and not a bias. It fails only here because
  this is the deepest library, where the error bars are tightest. Examined next.

**The Q shape, examined (2026-12-02).** With each fit's own level divided out, so that this is shape and nothing else:

| library | `q:0+` | `q:20+` | `q:30+` | `q:36+` | budget in `q:0+` | rate in `q:0+` | rate in `q:36+` | tilt |
|---|---|---|---|---|---|---|---|---|
| SRR11558947 | 1.01 | 0.94 | 0.97 | 0.96 | 86.4 % | 7.2e-02 | 7.1e-05 | 1.57 |
| SRR15702472 | 1.01 | 1.16 | 1.02 | 0.77 | 90.0 % | 3.3e-02 | 1.2e-04 | 1.44 |
| SRR16925273 | 1.01 | 1.01 | 0.99 | 0.87 | 90.5 % | 3.8e-02 | 1.2e-04 | 1.16 |
| SRR23926931 | 1.73 | - | 1.00 | - | 0.0 % | 4.6e-02 | - | 1.70 |
| SRR32316197 | 0.98 | 0.99 | - | 1.12 | 83.8 % | 6.7e-02 | 1.9e-04 | 1.24 |
| SRR33710516 | 1.00 | 1.05 | - | 0.98 | 75.4 % | 8.5e-02 | 9.7e-05 | 1.32 |
| SRR33795049 | 0.98 | 1.10 | 1.17 | 1.30 | 90.0 % | 8.9e-02 | 1.3e-04 | 1.13 |

- **The residual is confined to the high-Q tail, and the error budget is not there.** `q:0+` carries 75-90 % of the observed errors, at 3 to 9 % a base,
  and is predicted to 0.98-1.01 in every library. `q:36+` is 70-98 % of the *bases* but 1.4-17 % of the budget, and that is where 0.77-1.30 sits. So the
  design is accurate where the errors are and out by up to 30 % where the bases are. It still matters -- a generator emits those bases -- but it is not
  the rate that is wrong.
- **No other anchor's Q curve is usable.** Each fit's shape spread over the Q groups: the stop fit 1.07-1.73, the both-anchor fit 1.08-4.56, the overlap
  anchor 1.50-32.1, collapsing to 0.04-0.08 at `q:36+`. The overlap anchor barely sees a high-Q error at all, which also explains its op mix (above): if
  a disagreeing pair is settled by quality, an error in a high-Q base against a correct low-Q one is blamed on the wrong mate, so high-Q errors go
  missing and low-Q ones are invented. Taking the shape from it, as `--mix overlap` takes the op mix, is dead for the same reason.
- **The anchor's own numbers say the curve is wrong, without a genome** (`efficiency`, reported every run, `tilt` in the verdict table). Whether an error
  is detected as a stop is a question about its codon, not about the base's Q, so the stops the anchor holds per error the model predicts should be flat
  across the Q groups. It is not: it tilts up by 6 to 51 % from `q:0+` to `q:36+`. That is a genome-free tell, and it carries to P3.
- **It is a diagnostic and not a correction.** The tilt does not predict the sign of the residual against truth (1.51 against a truth 0.96; 1.06 against
  0.87; 0.90 against 1.30), so nothing may be divided by it.
- **The multi-error-codon cause, withdrawn (same day, analytically).** It was the wrong size by construction, and the argument needs no run. Stops per
  codon is sum over error patterns of P(pattern) times whether the read codon is a stop; to leading order that is `p` times the number of single
  substitutions of the codon that make a stop, and errors per codon is `3p`, so their ratio is a property of the codon and carries **no dependence on
  `p` at all**. Multi-error effects enter one order of `p` later and pull both ways -- a second error can destroy the stop the first made, but it also
  opens paths to stops from codons two substitutions away -- so at 9 % a base they bound the tilt near 9 % with no settled sign, against detection tilts
  measured up to 1.49. It is a minor term, not the cause, and no change to the stop fit's codon accounting is warranted on this evidence.
- **The decomposition that replaces it**, from `stops` and truth's `observed` in the same cells, so no model enters: `detection` is the anchor's stops
  per *true* error, and `curve` is the model's errors per true error (the residual itself).

  | library | detection `q:0+` -> `q:36+` | tilt | curve `q:0+` -> `q:36+` |
  |---|---|---|---|
  | SRR11558947 | 0.97, 1.11, 1.23, 1.44 | 1.49 | 1.01, 0.94, 0.97, 0.96 |
  | SRR15702472 | 1.00, 1.00, 1.00, 0.95 | 1.05 | 1.01, 1.16, 1.02, 0.77 |
  | SRR16925273 | 1.01, 0.92, 0.98, 0.92 | 1.09 | 1.01, 1.01, 0.99, 0.87 |
  | SRR32316197 | 0.95, 0.97, -, 1.35 | 1.41 | 0.98, 0.99, -, 1.12 |
  | SRR33710516 | 0.95, 0.99, -, 1.23 | 1.30 | 1.00, 1.05, -, 0.98 |
  | SRR33795049 | 1.00, 0.99, 1.11, 1.16 | 1.17 | 0.98, 1.10, 1.17, 1.30 |

  Detection is **not flat** -- it moves by 5 to 49 % across the Q groups -- so how often an error lands in a stop-forming codon really does vary with
  the base's Q. Since being one substitution from a stop is a property of the codon, that is Q correlated with codon context in these libraries, which
  the stop anchor's Q curve is confounded by.
- **But the two do not line up, and that is the finding.** SRR11558947 has the largest detection tilt of the set, 1.49, and a flat curve, 0.96-1.01: the
  fit absorbed it. SRR15702472 has the flattest detection, 1.05, and the worst curve, 0.77. So the tail's residual is not inherited anchor bias -- the
  fit handles that where it is largest -- it is the fit's Q-by-context interaction, which is a thing the design can hold and does not everywhere. That
  is what makes the untried shapes the right next measurement rather than any correction: the within-locus contrast conditions on the locus, so it does
  not have to get that interaction right from the stop labels alone.
- **What P2b never ran.** The design fixes `--shape stops`, so `relative` and `additive` -- the within-locus contrast, which the design offers for
  exactly this reason, being "better in the small high-Q cells" -- have never been judged on these libraries. `--compare` now scores all three shapes as
  well as all four mixes on the one table load, so one rerun of REDESIGN settles both. The tables are not in the results brought back, so neither this
  nor `--mix raked` is measured yet.

**What the mix's bias is not.** On its own sites the locus label's Ti/Tv matches genome truth to within 1-4 % in six of seven libraries, and the one
18 % outlier is SRR11558947, which passes. A stricter consensus does not move it (`others` 4, `flank` 18: unchanged). So the label is not biased and
biology leaking into it is not the cause -- the 0.1-13 % transition-biased contamination the mixture leaves behind is real but an order too small, and
removing it perfectly would move nothing.

**What it is.** Genome truth's Ti/Tv *on locus sites* over the same quantity *on all scored sites* tracks the prediction bias library by library: 1.01,
0.99, 1.00 for the three with no bias; 1.22, 1.25, 1.30, 1.17 for the four with it. The sites where a consensus forms -- two or more covering reads
agreeing, inside a Pfam hit with a flank -- are the well-covered conserved subset, and transversions thin out there faster than transitions do, so the
subset's transition share is the wrong one to extrapolate. It bites hardest where transitions are a small share of errors to begin with: the four
afflicted libraries have truth Ti/Tv 0.058-0.085, the three clean ones 0.32-0.61.

**Treatments** (`pfam_redesign_proto.py --mix`, `--compare` scores all four on one table load; `params.mix` in the workflow). Each was chosen after
seeing these libraries, so each is development and none may judge anything here; the default stays `locus`, which is P2b as run.

- `gap` divides the two unpinned ops by the disagreement measured on the two transitions stops *can* identify (`C>T`, `G>A`). It reads no truth, so it
  carries to P3's real libraries. On these seven the worst deviation of the pair goes 76 % -> 31 %, and the one residual is an over-correction
  (SRR23926931 `A>G` 1.32 -> 0.69); `T>C` lands in 0.87-1.09 for all seven. Gaps measured: 1.06, 1.39, 1.25, 1.92, 1.51, 1.16, 1.07.
- `raked` reweights the labelled rows to P2's whole exposure over Q, read position and mate before the mix is taken, treating the cause rather than the
  symptom. The cells give marginals only, so it rakes over the three of them rather than a joint it cannot see, and whatever context they do not resolve
  is left. **Not yet measured**: it needs the `pfam_p2_cells` tables, which are not in the results brought back.
- `overlap` takes the two ops from the mate-overlap anchor, which is the only anchor that identifies them directly. **Measured and it fails**: the
  anchor's own level is 1.4-2.2 times low, and once that is divided out it is still 10 times low on exactly the four libraries that need it (`A>G` /
  `T>C` of 0.24 / 0.09, 0.26 / 0.10, 0.24 / 0.09, 0.65 / 0.74 against 1.09 / 1.14 on SRR11558947). Kept as an option because it was tried, not because
  it works. Combining it with the locus mix cannot help while its bias runs the opposite way and an order larger.

The honest test of `gap` and `raked` is libraries that did not choose them. Until then the mix's defect is diagnosed and the no-go stands.

**Measured (2026-12-02), on the tables the no-go run left**, by `--compare` over all four mixes and all three shapes. `A>G` / `T>C` against truth, and
whether the library passes:

| library | `locus` | `gap` | `raked` | `overlap` |
|---|---|---|---|---|
| SRR11558947 | 1.03, 0.97 pass | 0.98, 0.92 pass | 1.03, 0.97 pass | 1.09, 1.14 pass |
| SRR15702472 | 1.16, 1.26 pass | 0.83, 0.91 pass | 1.16, 1.26 pass | 0.24, 0.09 fail |
| SRR16925273 | 1.19, 1.36 fail | 0.96, 1.09 **pass** | 1.19, 1.36 fail | 0.26, 0.10 fail |
| SRR23926931 | 1.32, 1.76 fail | 0.69, 0.91 fail | 1.32, 1.76 fail | 0.24, 0.09 fail |
| SRR32316197 | 1.37, 1.41 fail | 0.91, 0.93 **pass** | 1.38, 1.41 fail | 0.65, 0.74 fail |
| SRR33710516 | 1.11, 1.01 pass | 0.95, 0.87 pass | 1.11, 1.01 pass | 0.64, 0.66 fail |
| SRR33795049 | 1.10, 1.12 fail | 1.03, 1.05 fail | 1.11, 1.12 fail | 0.93, 0.88 fail |
| **passing** | **3** | **5** | **3** | **1** |

- **`gap` reaches five of seven, and that may not be read as a go.** The rule's bar is five, and `gap` is not the design the rule names (`--shape stops`
  with `--locus`): it was chosen after seeing these libraries' results, so clearing their bar is what overfitting looks like and not evidence. The
  no-go stands. What the number does say is that the diagnosis was right about the mechanism: the two libraries still failing fail for the two reasons
  already named, SRR23926931 on `gap`'s own over-correction (`A>G` 0.69, 31 % low) and SRR33795049 on its Q tail, its transitions landing at 1.03 and
  1.05 once the gap is out. Validation needs libraries that did not choose the correction, with the correction written down first.
- **`raked` changes nothing, which is itself the result.** Every library's ratios move in the third decimal at most (SRR32316197's `A>G` 1.37 to 1.38;
  the rest unmoved) and no verdict changes. So the site selection does **not** act through Q, read position or mate -- the only margins P2's cells
  resolve -- and poststratifying on them cannot touch it. It acts through something the cells do not hold: sequence context, coverage, or locus identity.
  That makes `gap`, which measures the bias rather than modelling it, the only treatment of this defect that can work on the cells as they are, and it
  closes off the line of attack that looked most principled going in.
- **`overlap` fails as predicted**, and loses two libraries `locus` already had right.

**The shapes, measured, and `stops` wins everywhere.** Worst cell over the Q, position and mate checks:

| library | `stops` | `relative` | `additive` | `relative` by Q group (`q:0+` to `q:36+`) |
|---|---|---|---|---|
| SRR11558947 | **0.07** | 0.78 | 4.58 | 0.98, 0.84, 0.87, 1.78 |
| SRR15702472 | **0.28** | 2.64 | 2.67 | 0.78, 0.88, 1.93, 3.64 |
| SRR16925273 | **0.21** | 1.56 | 3.07 | 0.83, 0.66, 1.00, 2.56 |
| SRR23926931 | **0.79** | 0.98 | 0.98 | 0.02, -, 1.04, - |
| SRR32316197 | **0.17** | 1.64 | 2.04 | 0.84, 0.83, -, 2.64 |
| SRR33710516 | **0.06** | 2.00 | 0.41 | 0.55, 0.47, -, 3.00 |
| SRR33795049 | **0.43** | 1.48 | 15.10 | 1.10, 0.89, 1.03, 2.48 |

- **Both contrasts break in the top Q group, 2.5 to 3.6 times high**, which is the one place the design offered them for. A locus mismatch at `q:36+` is
  mostly not an error: the true rate there is ~1e-4 while strain variation does not thin out with Q, so the contrast reads biology as error exactly
  where errors are rarest. It is the same contaminant as the op mix's transitions, in the same direction, and it is worst where the stop fit's own
  residual already was.
- **The claim it was offered on is withdrawn.** The prototype said `relative` is "better in the small high-Q cells"; it is where it is worst, by a
  factor of 3. Corrected there too.
- **Read `worst`, not `passed`, for a shape.** A cell that far out is `untested` for want of power, so a bad shape can pass: SRR15702472 passes under
  `relative` with its top Q group at 3.64.
- **So nothing in the design fixes the Q tail**, and the stop fit's own curve, 0.06-0.79 worst cell, is the best there is. With the multi-error-codon
  cause withdrawn analytically, the contrast measured and worse, and no other anchor usable, the tail is an open defect with no candidate fix in hand
  -- which is a cleaner place to stand than the three candidates it had this morning, all of which are now closed.

### 2026-11-27 -- `P2`: mock communities and an isolate, with truth (HPC)

**Libraries** (`workflows/pfam/runs.csv`): six ZymoBIOMICS runs (ERR2984773, SRR12324253, SRR12829160, ERR2935805, SRR23926920, SRR32629731; two are
about 100 bp, where yield is uncertain) and SRR24523812, the isolate with all three modes fitted (phases 5–6), each as 3.6–4.8 M pairs by stride.

**What runs** ([workflows/pfam](../workflows/pfam/README.md)): undosed, +0.002 and +0.01 copies, searched against Pfam 39.0; a fit of both anchors at each dose and of
each anchor alone undosed; the undosed reads aligned to the genomes (hit tables and alignments kept in `results/keep/` on HPC, §13). `pfam_truth score` then, per library:
- classifies every counted stop by the genome under it: `error` (a sense codon there), `genome` (a stop there: pseudogene, gene end, misplaced read),
  `variant` (a site where these reads carry another base at ≥ 20 %), `indel` or `unaligned`;
- labels **every base of every exposed codon**, not only the stop-adjacent ones a fit saw, and compares each fit's predicted errors with the observed ones per
  op, Q, mate and read position.

**The rule this run was judged against** (`pfam_truth.verdict`; **agreed 2026-11-25, before any `P2` run**, so not to be changed after seeing its results). A library passes if, for the fit with both anchors:
- the ten ops' total is within 15 % of the genomes', and its floor's 95 % bound is ≤ 2 × 10⁻⁴ per base (`genome` + `variant` stops the fit kept);
- no single op, Q group, mate or position quarter is `outside` 25 %, that is off by more than 25 % + 2 sd.

A check counts only where its sd, from the stops and errors counted, is at most half its tolerance. A library whose total has no power neither passes nor fails. **Go** if five of seven
pass, **no-go** once too many have failed for five to pass. This replaces the earlier "curves inside `reference`'s intervals", which a truth measured
on millions of bases would have made impossible to meet. Reported but not judged: standard additions, each anchor alone, `A>G` and `T>C` (the anchor test).

**The laptop rehearsal: what it changed before any HPC time was spent.** Reads were simulated from the ten genomes of ZymoBIOMICS' standard with ERR10889147's fitted heads
and searched with all of Pfam 38.2.
- **The floor criterion would have failed.** Error-free reads (250,000 pairs, 3x on the bacteria) give 109 stops in 3.9 M exposed codons at T1 35: 2.3 × 10⁻⁴ per base. T1 does not remove it (2.2 at 40, 2.0 at
  45), nor does T2 (2.0 × 10⁻⁴ at 10, 2.1 at 15, rising beyond), and family weights cannot, as the stops are spread over about 100 families. They concentrate in *L. fermentum*, *Salmonella* and *E. coli*:
  real pseudogenes.
- **A stop that recurs at its locus is biology** (`pfam.replicates`, `drop_replicated`): same codon between the same 12-base flanks in other fragments, more often than errors at 1 %
  could explain (p < 0.01). No Q, no genome, 2 seconds. It drops 80 of 114 at 3x, and nearly all that stay have no second read. **So it needs coverage: at 1x most of the floor remains.**
- **Rehearsal with errors** (150,000 pairs, 5x on three bacteria, errors at 1.2 × 10⁻³; kit code throughout):

  | | |
  |---|---|
  | stops | 279 found: 149 errors (none dropped), 128 in the genomes (113 dropped), 2 unaligned (both dropped) |
  | floor per base | 4.4 × 10⁻⁴ → 5.2 × 10⁻⁵ (95 % bound 8 × 10⁻⁵) |
  | ten-op total, fit over genomes | 1.00 ± 0.08 |
  | standard additions, +0.002 / +0.01 | 1.02 / 0.99 |
  | anchors alone (ten ops) | stops 1.10, overlap 1.09 |
  | `A>G`, `T>C` | both 0.81, 1.25; stops alone 0.70, 1.34; overlap alone 0.82, 1.21 |

  149 error stops are too few to test single ops, and the stop anchor's `A>G` / `T>C` are extrapolations. 4–5 M pairs should give 1,000–4,500, depending on the platform.
- **On ERR10889147** the same filter drops 4 of 52 stops; 23 are contradicted by another read and 25 have none to compare with. Of the added errors 26 % have none, so
  the undosed excess of unsupported stops (25, where 26 % of about 31 would be 8) is probably biology in rare genomes, and the crude rate an overestimate there. To be turned into an estimate in P3, after P2's
  truth shows whether the argument holds: real errors also cluster in reads whose flanks are bad.

**Result (2026-11-27): no-go.** 1 of 7 pass, all 7 with power. All seven ran on Slurm with the real images and Pfam 39.0, reads from FIRE. 3.6–4.8 M pairs each;
88–99 % of exposed reads align, except SRR23926920 (82 %) and SRR32629731 (85 %). Ten-op total, fit over genomes:

| library | both (judged) | passes | stops alone | overlap alone | floor, 95 % bound | additions +0.002 / +0.01 |
|---|---|---|---|---|---|---|
| ERR2935805 (D6310, 101 bp) | 0.93 ± 0.02 | yes | 1.08 | 0.71 | 9.9 × 10⁻⁶ | 0.96 / 0.99 |
| ERR2984773 (D6300) | 0.76 ± 0.01 | no | 0.98 | 0.72 | 3.3 × 10⁻⁵ | 0.99 / 0.98 |
| SRR12324253 (D6300) | 0.67 ± 0.01 | no | 0.91 | 0.22 | 1.3 × 10⁻⁵ | 0.98 / 0.97 |
| SRR12829160 (D6300) | 0.84 ± 0.01 | no | 1.01 | 0.88 | 3.2 × 10⁻⁵ | 0.98 / 0.98 |
| SRR23926920 (D6331, 150 bp) | 0.84 ± 0.01 | no | 0.99 | 0.47 | 1.7 × 10⁻⁵ | 0.96 / 0.96 |
| SRR24523812 (isolate) | 0.81 ± 0.00 | no | 0.87 | 0.56 | 1.2 × 10⁻⁵ | 0.91 / 0.91 |
| SRR32629731 (D6331, 99 bp) | 0.90 ± 0.03 | no (`C>T`, `q:30+`) | 0.98 | 0.80 | 5.8 × 10⁻⁵ | 1.00 / 1.00 |

- **The floor holds everywhere**, at most 5.8 × 10⁻⁵ against the 2 × 10⁻⁴ allowed: locus replication and family weights did what the rehearsal said, at real coverage.
- **Standard additions hold** (0.96–1.00; the isolate 0.91), so the shortfall is not selection on error.
- **The mate-overlap anchor undercounts on real Illumina reads** (0.22–0.88), which it did not in the rehearsal (1.09), and combining it with the stops pulls the fit down.
  The stop anchor alone is within 15 % in 7 of 7 and would pass in 3 (ERR2935805, SRR12829160, SRR32629731); the other four miss 1–3 cells, most often `T>G` (0.45–0.67 in four).
  **This is exploratory**: choosing the anchor after seeing the result does not change the verdict.
- **Locus consensus** (reported, not judged): the mixture estimate is within about 2 % of the truth **on the codons it labels** in six libraries (e.g. 8.33 vs 8.40 × 10⁻⁴); the isolate 5.43 vs 6.70 × 10⁻³.
  Those codons are cleaner than the rest: against the truth over all exposed bases the mixture is 0.69–0.95 (0.49 the isolate), so the locus selects on error too, less than the overlap.
- Next, if the mode is kept, all on P2's `keep/` (hit tables, undosed reads and alignments; no new search): why the overlap anchor undercounts here (§3.8); the
  `T>G` deficit of the stop anchor; the locus mixture (Tier 1c, §13.2 item 2) and the within-locus contrast (Tier 3, §13.2 item 1) scored per op, Q, mate and
  position against the same truth, which P2 did not do. A fit of stops and locus without the overlap is then a new design: its rule is to be agreed before it
  sees libraries P2 did not use. Results: `results/` on HPC.

**Diagnosis (2026-11-27)**, on 1 M pairs each of SRR12324253, ERR2935805 and SRR23926920 cut from `keep/`, and 200,000 of ERR2984773 (1x, from FIRE):
[pfam_overlap_diag.py](pfam_overlap_diag.py) and [pfam_p2_cells.py](pfam_p2_cells.py); all seven with `workflows/pfam/diagnose.sh`.
- **The overlap anchor misses two kinds of error, so it cannot set the level.** Neither is a bug.
  - *Errors in the template*, which both mates read alike. The share of errors the overlap can see is 0.50 in SRR12324253, 0.87 in ERR2935805, 0.96 in
    SRR23926920 and 1.00 in ERR2984773. SRR12324253's errors in both mates are 98 % unique to one molecule (sites ≥ 5 deep, no other read with the base) and are
    C>A and G>T (2,286 and 1,031 in mate-1 orientation): oxidative damage (8-oxoG) from library preparation, not strains.
  - *Insert size*: mates overlap only below two read lengths, and error rises with insert size **with Q, cycle quarter and mate held fixed**:
    8.3 × 10⁻⁴ (50–100 bp) to 1.3 × 10⁻³ (≥ 350) in ERR2935805, 8 × 10⁻⁴ to 3 × 10⁻³ (700) in SRR12324253, flat to 300 then 2–9 × 10⁻³ beyond 500 in
    SRR23926920. At Q ≥ 36 in ERR2984773, 5.8 × 10⁻⁵ inside the overlap against 5.9 × 10⁻⁴ outside. The long-insert excess is mostly mate 2 (T>G, A>C, A>T,
    3.5–4.8x against 1.1–3.3x on mate 1): read-2 chemistry, not damage.
- **The locus label is right on the bases it labels** (ERR2935805 5.92 against 5.91 × 10⁻⁴; SRR12324253 1.02 against 1.00 × 10⁻³), and it sees template damage
  (C>A 0.93, G>T 0.94 of the truth in SRR12324253). But those bases are cleaner than the rest: 0.67 (ERR2935805) and 0.90 (SRR12324253) of the truth over all
  exposed bases, and still 0.75 within Q < 30 groups, so weighting by Q does not fix it; reads without a proper pair and long inserts are under-covered (0.55–0.67).
  In D6331 the strains' transitions are 2.4–2.8x the truth in the label: the mixture is needed there (P2's removed it).
- **The within-locus contrast gets the shape right**: on its own bases, within 25 % in every testable cell of all three libraries (Q 0.90–1.02, position, mate,
  insert 0.80–1.05), D6331's strains included. SRR12324253 and SRR23926920 have binned Q, so their Q shape is not tested.
- **Insert size is a covariate of error here**, in the exposed Pfam bases too (ERR2935805: 6.8 × 10⁻⁴ under 150 bp, 1.35 × 10⁻³ at ≥ 350). Only an alignment
  shows it beyond the overlap, so modelling it is a question for `reference` mode in the main plan, not this one.
- **Correction (2026-11-27), settled with a masked truth.** The locus figures just above came from `pfam_p2_cells`, whose truth then neither masked
  strain-variant sites nor required MAPQ >= 20. It now masks as `pfam_truth` does, and over all seven full libraries its truth equals P2's to the
  third digit, counting all twelve ops (P2's Q, position and mate cells count the ten stops identify; the "4–37 % above P2" first given here was mostly
  that). Unmasked it was 2–6 % high, but 2.0x in SRR12829160. Masked, on the full libraries:

  | | ERR2935805 | ERR2984773 | SRR12324253 | SRR12829160 | SRR23926920 | SRR24523812 | SRR32629731 |
  |---|---|---|---|---|---|---|---|
  | locus bases' error / all exposed | 0.71 | 0.61 | 0.87 | 0.55 | 0.66 | 0.56 | 0.83 |
  | contrast shape within 25 % | 17/17 | 14/17 | 13/13 | 17/17 | 13/13 | 15/17 | 15/16 |

  The locus does label cleaner bases, within Q groups too (ERR2984773 0.67 at Q < 20, 0.90 at Q >= 36; SRR12829160 about 0.70 in every Q group, falling
  from 0.70 to 0.51 with insert size). The contrast misses are small high-Q cells (ERR2984773, the isolate) and SRR32629731's Q 20–29 (1.68).

**Redesign prototype (2026-11-27; development on P2's data, not a verdict)** ([pfam_redesign_proto.py](pfam_redesign_proto.py)). The overlap anchor is
dropped; each remaining piece does one job, from the reads and the stop fit alone, and P2's masked score cells judge it under P2's rule:

| design | level | Q, position, mate | op mix | passes (of 7) |
|---|---|---|---|---|
| P2's `both` | stops + overlap | the fit | the fit | 1 |
| `stops` alone | stops | the fit | the fit | 3 |
| contrast shape (`--shape relative` / `additive`) | stops | within-locus contrast | locus label | 1 / 3 |
| **hybrid** (`--shape stops`, the default) | stops | the stop fit's own | locus label | **5** |

- The locus op mix removes the stop fit's op failures: `T>G`, outside in four libraries with stops alone (0.45–0.67), is within in all seven. What remains
  outside in the hybrid is one cell each in two libraries: Q ≥ 36 in ERR2984773 (1.80, the stop fit's own Q curve) and `A>T` in SRR12829160 (0.71).
- `A>G` / `T>C`, which P2 does not judge, come from the locus label at 0.90–1.24 of the truth where there are no strains (both: 0.01–0.84); in D6331 the
  label's strain transitions push them to 1.29–2.56, and the isolate's `T>C` is 1.49.
- **With P2's locus mixture** (`--locus`: each op's labels times its complementary pair's error share on the coding strand; not where omega ≥ 0.5, as in
  the isolate, 0.89, where biology looks like error) the passes stay 5 of 7 and D6331 comes down only part of the way: SRR32629731 `A>G` 1.29 → 1.02,
  `T>C` 2.56 → 2.03; SRR23926920 1.59 → 1.41 and 1.85 → 1.65. The mixture's omega is from recurring alleles, and singleton variants are less purged
  (`pfam_locus`), so it leaves strain transitions in. Without strains it changes little (0.99–1.22).
- The contrast's shape, right on its own bases, is wrong on all bases (Q ≥ 36 1.6–3.1, Q < 20 0.58–0.67): the locus bases are not equally clean in every
  Q group, so their shape is not the library's. The contrast stays a check, not a source of the shape.
- **Chosen after seeing P2, on P2's libraries**, so it cannot reverse P2's no-go. Before a P2b: the mixture-corrected op mix for `A>G` / `T>C`, the
  masked truth in `pfam_p2_cells`, a rule written down first, and libraries P2 did not use.

- **No-go** outcome is still useful: report the floor and keep the mode as a lower-effort check, or drop it.

### `P1`: `sources/pfam.py`, and what the real run changed from the prototype (local)

Both anchors, gapped hits, `orfs` and `fit` commands, `pfam` as a spec mode; per-row op sets in `fit.error` (a full set reproduces the old
fit to the bit) and `compare.op_rates`. 16 tests in `tests/test_pfam.py`, 3 in `tests/test_fit_error.py`.

**What P1 changed from the plan, each found by a test or by the real run:**
- **T1 is 35, not 30.** On ERR10889147 the undosed crude rate falls 6.4, 4.1, 3.4, 2.1 × 10⁻⁴ over T1 30, 35, 40, 45 before family weights and
  3.0, 2.8, 2.1 over 35, 40, 45 after. `fit` warns when the plateau fails. P0's 4.5–7 × 10⁻⁴ (T1 30) included chance homology.
- **Exposure is weighted by P(codon clean).** Errors cluster in low-Q runs, so a codon counted as clean often is not. Without the weight the rate
  reads −4 % (0.2–0.6 % error), −9 % (1.1 %), −18 % (2.9 %). With it, six seeds each: 0.98 ± 0.03 (0.24 %), 1.01 ± 0.02 (0.6 %),
  1.02 ± 0.02 (1.1 %), 1.09 ± 0.03 (2.9 %). **Valid to about 1 % error per base.**
- **Family weights** are a spike-and-slab (negative binomial null) on each family's expected stops under head E, over its own codons. A flat rate per
  codon flags families for their codon usage. They do the panel's job, so there is no panel file (`read_hits` takes one if cost needs it).
- **Overlap needs `pe_overlap.place` to agree** with the column offset, plus ≥ 20 outside bases at ≤ 5 % mismatch, plus a family weight. Without the
  agreement, repeat families (`CshA_repeat`, `Rib`, `DivIVA`, ...) put `A>G` at 2.6 × 10⁻³.
- A codon the overlap uses is not offered to the stop anchor as well.

**ERR10889147, every 2nd pair, 535,458 reads, T1 35, errors added before ORF calling** (9 minutes and 3.2 GB per fit):

| | Undosed | +0.002 | +0.01 |
|---|---|---|---|
| stops | 52 | 313 | 1,137 |
| overlapped bases / disagreements | 9,186 / 15 | 8,775 / 43 | 7,194 / 151 |
| recovered, ten ops, full fit | | 1.10 (± 0.07 counting error) | **0.97** (± 0.03) |
| recovered, all twelve | | 1.22 | 1.05 |
| crude stop rate, T1 35 / 40 / 45 | | 1.05 / 1.18 / 1.06 | 0.95 / 0.97 / 0.95 |
| per-op range, ten ops | | 0.83–1.43 | 0.79–1.17 |
| `A>G`, `T>C` (overlap only) | 2.6, 1.2 × 10⁻⁴ | 1.42, 2.31 | 1.28, 1.58 |

- Before the overlap fix (and at T1 30) the same fits recovered 0.90 at both doses.
- The `A>G` / `T>C` excess is sampling: at 0.01 the errors that fell on the overlapped bases were 17 each, **1.49x** expected, and the fit
  follows them. Over all ops, injected over expected was 1.03 at both doses, so the overlap does not select against errors. A library with 3 % placed pairs cannot pin these two ops.
- Undosed: 3.7 × 10⁻⁴ per base (R1 2.8, R2 4.6), falling from 1.9 × 10⁻² at Q < 20 to 1.3 × 10⁻⁴ at Q ≥ 36. 52 stops, so ± 14 % before the floor. Downweighted:
  `PF29843` (LINE-1 ORF2p), `PF06262`, `PF26139`, `PF23714`; overlaps `PF08481` (`GBS_Bsp-like`), `PF05103` (`DivIVA`).
- The floor has no power here: 0 stops in both mates of 3,062 shared codons (95 % bound 9.8 × 10⁻⁴ per codon).

**What this was meant to show, and what it showed.**
- Standard additions at 0.97–1.03 end to end: **met at 0.01 (0.97, on the edge); not testable at 0.002**, whose counting error is ± 7 %. The gap
  at 0.01 is within counting error, but so is a 3 % loss.
- Ten ops within phase 2's tolerances on generated reads: **not shown.** The total is within its counting error; per op, the test allows 0.4–2.5 and a
  geometric mean of 0.75–1.25, because 20,000 reads give too few stops per op. P2's read numbers are what can test it.

**Not done:** the RawR / hmmalign parquet adapter (question 1 below; `pairs.tsv` only), panel file, the `Tile` term, indels.

### `P0`: the prototype (`pfam_proto.py`)

Its measurements are §3; §7's later entries say where `P1` corrects one.

## 8. HPC preparation

Done for P2: [workflows/pfam](../workflows/pfam/README.md) has the workflow, images, inputs, layout, commands, cost and what to bring back. The `test` profile runs it on a laptop
without containers. It reuses `sem-tools.sif` (phase 6b), and the kfpfam image, Pfam 39.0 prep and index of B11. P3 uses the same workflow with other rows in `runs.csv`, but `ALIGN`, `SCORE` and
`VERDICT` need genomes, so it will need a switch to skip them.

## 9. Risks

| Risk | Where it bites | Guard |
|---|---|---|
| **Selection on error**: recruitment drops error-rich reads | P1. Already cost a factor of 2 (3.2) | the standard-addition run, end to end, in every report |
| **False homology** at low T1 | T1 25 gives 6x the stops | the T1 plateau |
| **Biological floor** (pseudogenes, retroelements, recoding, phage): measured at 2.3 × 10⁻⁴ on error-free Zymo reads | Illumina below ~3 × 10⁻⁴ | locus replication where a locus has ≥ 2 reads; family weights; P2 truth |
| **Locus replication drops real errors** that recur (a hotspot, PCR copies) | deep libraries | none dropped of 149 in the rehearsal; P2's truth keeps them and will show it |
| **Host reads** | human LINE-1 in a gut sample | host depletion first, and the panel |
| **Stop-adjacent context only** | a rate that is not genome-wide | reported as such; compared on shared contexts |
| **Reads < 90 bp, DNBSEQ** | no exposure | yield table; refuse under a threshold |
| **Wrong source-codon prior** | per-op split (3.3) | stack prior; per-op dose-response |
| **Scooped** | novelty not checked deeply | P5 |

## 10. Standing questions

Questions about the mode itself, as opposed to the live work in §1.3.

1. **The hmmalign parquet:** where is it, and does it have GA-only or all hits, nucleotides or residues? The
   adapter for it was never written; `pairs.tsv` is the only input path.
2. **Does the stop anchor's rate hold outside stop-adjacent contexts?** Structural, and the thing that decides
   whether a rate from this mode is genome-wide or not. §1.3 item 3 is how it gets tested.
3. ~~A go / no-go rule for `P2`~~: agreed 2026-11-25, applied 2026-11-27, no-go; a second for `P2b`, agreed
   2026-11-27, applied 2026-12-02, also a no-go. Both are now records in §7 rather than live rules, and PLAN.md §5
   says why that structure is retired.
4. ~~Whether this mode needs its own exception to the `kmer` decision gate~~: moot, the gate is retired.

## 11. Reproduce

Needs kfpfam's `data/` and ERR10889147 (both local, untracked). Local times: 2 minutes per dose for 400,000 reads.

```bash
python docs/pfam_proto.py check
python docs/pfam_proto.py orfs R1.fastq.gz R2.fastq.gz out --n 400000 --dose 0.002
FILTER_MIN_GAPPED=21.25 filter join data/prep data/index/k4T6.5.tidx 17 16.5 400000 out.faa out.filter.tsv
python recruit/pairs.py data/pfam/Pfam-A.h3m data/prep/models.tsv out.faa out.filter.tsv 21.25 6 out.pairs.tsv
python docs/pfam_proto.py exposure R1 R2 data/prep out.pairs.tsv out.coords.tsv out.npy --n 400000 --dose 0.002 --t1 30 --hit 0
python docs/pfam_proto.py fit data/prep out.npy baseline.npy
```

## 12. Explored: a consensus of the stack, and MGnify members (2026-11-25)

Two questions: can the dominant allele(s) of the stacked reads be a second basis for the error model, and would assigning the reads to MGnify
proteins (kmer-functional-profiler's `pfam-anchor`) make the stacks clean enough for that? Code: [pfam_locus.py](../src/sequencing_error_model/pfam_locus.py) (the locus rows; the column and MGnify rows were a prototype, not kept). Nothing here
is in the `pfam` fit. Every grouping is judged the same way: each exposed codon (T1 35) against the **unanimous codon of ≥ 2 other fragments** of its group, disagreements split by effect. Pure error gives
equal rates per opportunity for synonymous, missense and nonsense; biology gives synonymous ≫ missense ≫ nonsense.

| Grouping | Mock¹: labels that are errors | Real²: syn / mis / non × 10⁻⁴ | Codons usable (real) |
|---|---|---|---|
| Pfam column, dominant ≥ 50 % | 0.5 % | 1,850 / 170 / 1.5 | 63 % |
| Pfam column, dominant ≥ 99 %, ≥ 20 deep | 16 % | 483 / 13 / 0 | < 1 % |
| Pfam column, top alleles (any seen twice) | 4 % | not split | 78 % |
| same 4 residues each side (protein) | 50 % | 165 / 7.4 / 2.1 | 52 % |
| same 10 residues each side (protein) | 84 % | 73 / 4.0 / 2.3 | 27 % |
| **locus: same 12 bases each side** | **98 %** | 13.8 / 3.0 / 1.6 | 53 % |
| locus: same 18 bases each side | 99 % | 8.3 / 2.9 / 1.7 | 46 % |

¹ The three-genome rehearsal of §7 P2 (no strain variation). ² ERR10889147, 535,458 reads; nonsense counts are 7–13, so ± 30 %.

**1. A consensus per column does not work, and more alleles or depth do not save it.** A column holds many genomes, and a rare allele one change from a common one is nearly always another genome. At 10⁻² added error, 29–51 % of
top-allele labels were errors; at the mock's 5 × 10⁻⁴, 4 %.

**2. A consensus per locus does, as a mixture and not as hard labels.** It is the stacking idea at the resolution where a molecule's neighbours are the same gene in the same strain.
- What leaks in on real reads is strain variation, and it is mostly synonymous: 12 bases each side leave about 38 % of the labels errors, but about 70 % of the missense and nonsense ones.
- **The codon effect separates the two.** Model per substitution: rate = E + b × (1, ω, 0) for synonymous, missense, nonsense. ω is the sample's own missense-to-synonymous ratio among **alleles that recur** (≥ 3 fragments), which are biology. No
  Q, no reference, and all twelve substitutions are identified, since `A>G` and `T>C` have synonymous and missense forms.

| | Stop anchor | Locus mixture | Truth |
|---|---|---|---|
| mock, per base × 10⁻⁴ (149 stops; 2,264 labels) | ± 8 % | 5.02 ± 0.13 (12 bases), 4.87 (18), 5.18 (9) | 5.03, 4.87, 5.28 |
| mock, per substitution | 0.8–1.5 of truth (with overlaps) | 0.84–1.05 of truth | |
| ERR10889147, undosed × 10⁻⁴ | 3.8 crude; 2.4 if unsupported stops are biology | 2.15 ± 0.5 (12), 2.06 (18), 1.82 (9) | unknown |
| +0.01 recovered | 0.97 (§7 P1) | 0.98 (9 and 12), 0.99 (18) | 1 |

- **Yield:** about 15 times the errors (2,170 against 149 in the mock, about 420 against 30 in ERR10889147), from the same reads.
- On ERR10889147 the total is not more precise than the stops' (± 24 % with ω from 30 recurring alleles): the biology has to be subtracted. The gain is the spectrum, `A>G` / `T>C`, and in deeper or less diverse samples the rate.
- The naive count falls from 5.6 to 3.8 × 10⁻⁴ between 12 and 18 bases; the mixture does not move. That stability, and agreement with the stops, are the checks a real library allows.
- A cheap use needs none of the mixture: the reads that **contradict a stop give its source codon**, where the stack gives a prior (119 of 140 stops in the mock, 23 of 48 in ERR10889147).

**3. MGnify members would not make the stack cleaner, and could help elsewhere.**
- *As a grouping they are too coarse.* A unit is a protein at 90 % identity, and the error model is nucleotide: species sharing a protein differ at every synonymous site. The protein rows above are the best case (identical residues) and leave synonymous rates 5–12 times the locus'. Grouping the reads' own
  bases does better with no database. Assignment is also ambiguous: a median of 8 tied units per codon, 244 at the 90th percentile (real reads, the local slice of 40 complete families).
- *As an outside consensus where no second read exists, nearly but not enough.* 80 % of exposed codons have a member that matches every other residue of the read, and of those 2,889 of 2,894 match it at the codon too. Five
  mismatches, 1.7 × 10⁻³ per codon (0.6–4 × 10⁻³), against about 0.5 × 10⁻³ expected of errors. So most are novel biology, there is no synonymous class, and no way to estimate ω, hence nothing to subtract with. 212 reads only.
- *Where they can help:* the **source residue of a stop** (a member's residue at that column, right to 99.8 % when any tie counts, 98.6 % by majority), for the stops without a second read; and those stops' gene ends and chance placements, **not** strain pseudogenes, which have intact relatives in MGnify.
  Only 40 families could be tested here. Worth a test only if P2 shows per-substitution error from the stack prior to matter.

**Limits of what was measured.** Real strain variation has no truth here: the mock has none, and the dose only shows that errors are recovered in its presence. ω comes from recurring alleles, and singleton variants are younger and less purged, so the true ω is higher and **E is biased up**; P2's D6331 (five *E. coli* strains) tests that.
That ω depends on divergence is known from genomes: within-species pN/pS is near 1 between very close strains and falls to about 0.1 with
divergence (Rocha et al. 2006, bacterial genome pairs; Garud et al. 2019, gut strains; both cited from memory, to be checked in P5). It can be
measured three ways: (1) P2's truth, already reported (`truth.omega`, the biology labels, beside the recurring-allele ω), with power in D6331;
(2) a per-family table from public genomes, pN/pS on the same Pfam domains between conspecific pairs at the locus' divergence (identical 12-base
flanks, a few differences per kb), built once from MGnify's species catalogues or GTDB; (3) a sample's own assembly where it has one (variants
≥ 20 %, as P2's `variant` class). **Order:** (1) measures the bias; build (2) only if the bias is large, to replace or correct the sample's ω.
Requiring clean flanks drops reads where errors cluster: −2 % at 12 bases and −5 % at 18 on simulated heads, about even across Q; real reads may be worse. An error hotspot that recurs counts as biology, a PCR error as an error. It needs ≥ 3 fragments at a locus. It is `kmer` mode's idea (a key
and the consensus of what follows) with two things `kmer` lacks: flanks on both sides and a reading frame, hence the effect classes. The same split could be tried on skiver's output where a frame is known.

**Recommendation.**
1. **Add a `locus` anchor (Tier 1c)**: rows for every base of a codon with ≥ 2 agreeing fragments, weighted by the mixture's P(error | substitution, effect), in the same fit as the stops and the overlap. Nonsense rows overlap the stop anchor's and are counted once.
2. **Before P2 runs on HPC**, add its scoring only: the two tables above (counts and opportunities by substitution and effect, and recurring alleles) and the share of labels that the genomes call errors. They are a few hundred numbers per library, and D6331 and D6310 are where its one unproven part, ω, has truth. **Reported, not judged**: the agreed go rule (§7) stays as it is. **Done 2026-11-25:** [pfam_locus.py](../src/sequencing_error_model/pfam_locus.py) and a `LOCUS` step in the workflow, shown in `verdict.md`. On ERR10889147 the module reproduces the table above (2.15, 2.06, 1.82 × 10⁻⁴ undosed) and recovers +0.002 at 1.00 and +0.01 at 0.97–0.98.
3. Do now, whatever else: use contradicting reads for a stop's source codon. **Prototyped 2026-11-25** ([pfam_source_proto.py](pfam_source_proto.py)): the reads of
   a stop's locus that agree on a sense codon name its source right 99.3-100 % of the time (mock, against the genome), where the stack prior's best
   is right 88-89 %. But the spectrum hardly needs it: with equal rates per op, the stack prior puts 0.9 % of stops on the wrong op at +0.01
   (2,648 error stops) and 5.0 % undosed (149), the locus where it exists 0.5 % and 2.6 %, both under the counting error of an op at P2's depth.
   The prior's errors mostly cancel across ops. Coverage: 60 % of error stops at +0.01 and 87 % undosed (mock, 5x); 31 % and 43 % in ERR10889147,
   where the locus agrees with the prior's best for 15 of 16 and 445 of 483. **So:** a cheap hard assignment where a locus exists, worth taking
   when the fit is next touched, not a reason to; its value is where the prior is weakest (58 % right on the mock's stops with no locus) and in
   samples with more strain variation per column, which the mock lacks. **In the fit since 2026-11-25** (`Stop.source`, set by `drop_replicated`; `codon_weight`
   puts `LOCUS_RIGHT` = 0.99 on it, the rest by the stack). Mock refit: 119 of 140 kept stops sourced undosed, 1,856 of 2,345 at +0.01; against the
   genomes, the mean |log ratio| over the twelve ops 0.139 → 0.138 and +0.01 recovered 0.986 → 0.985, as the prototype predicted.
4. Not the column consensus. Not MGnify grouping; revisit members for source residues after P2.

## 13. Proposed: indels, and the codons no anchor labels (2026-11-25)

Two ideas from the user's questions, not yet tested. Both run on the hit tables and reads that P2 already makes, so neither needs a new search.

**13.1 Indels by locus (short reads).** Today the mode is substitution only. Gaps in a hit are whole codons, which are biology, and a 1–2 base
sequencing indel breaks the frame. The planned anchor is the frameshift pair: two hits of one family in one read, in different frames, at adjacent
columns. That gives about a dozen per million 125 bp reads (§3.7), so it pays only on long reads with a frameshift-aware aligner (P4).
The locus gives a second route. A read whose left 12-base flank matches a locus, and whose right flank matches the others at an offset of ±1 or ±2
bases, has an indel between them. Strain indels in coding sequence are mostly multiples of 3, so the frame splits error from biology, as the codon
effect does for substitutions. Indel rate and length mod 3 come out per locus; homopolymer length can be read from the flanks.
- Test: P2's mocks, against indels in the aligned reads. Yield is the open question: Illumina indels are about 10⁻⁵ to 10⁻⁶, so it may only show a
  rate, not covariates.
- Mate overlap could also show an indel as a change in offset along the overlap. Check whether `pe_overlap.place` allows one before using it.
- **Prototyped 2026-11-25** ([pfam_indel_proto.py](pfam_indel_proto.py)). Each read's next 24 bases after a locus' 12-base key are compared with
  the consensus of the locus' other reads; at the first difference the next 10 bases must match it exactly as a substitution, or after a shift of
  1-3 (every compared consensus base confident: letting unclear ones match anything made 3 × 10⁻³ false calls per base). Mock (150,000 pairs, three
  genomes, none with indels as simulated), 5 × 10⁻⁴ indels added (lengths 1 / 2 / 3 at 60 / 20 / 20 %, half insertions):

  | Locus membership | Indels at the positions it covers | Found | Calls that are real | False calls, mock without indels |
  |---|---|---|---|---|
  | own exposed codon, search rerun | 9.6 × 10⁻⁵, 58 % of them in frame | 90 % | 100 % | 0 in 3.5 M positions |
  | 12-base key, search rerun | 4.2 × 10⁻⁴ | 64 % | 99 % | 21 in 7.8 M (2.7 × 10⁻⁶) |
  | **12-base key, loci from the undosed reads, no second search** | **5.15 × 10⁻⁴** | **64 %** (64, 65, 63 % by length) | **98 %** | as above |

  - **Exposure selects on the error counted**: a frameshift ends the hit, so the codons before it stop being exposed, and frameshifts are seen at
    1/10 of their rate (in-frame at 1/2). Reads mostly keep a hit (87 % with a frameshift, 91 % in frame), so the loss is local. A key that joins
    reads by the 12 bases before the window does not look at the window, which is the rule of §3.1.
  - **Sensitivity is 64 % at every length**, so standard additions calibrate it, and they need no second search: loci are placed by the undosed
    reads and a dosed copy is scanned for their keys. P2's `keep/` (undosed reads and hit tables) is therefore enough.
  - **ERR10889147** (535,458 reads, 4.9 M positions covered): 45 frameshift calls (38 one-base deletions) and 15 in frame. 9.3 × 10⁻⁶ per base raw,
    1.0-1.5 × 10⁻⁵ after sensitivity and the mock's false-call rate, in Illumina's expected range. At P2's 9 M reads, about 750 a library: a rate
    and a length split, not covariates.
  - **Not shown:** real indels' truth (P2: the CIGARs of `keep/`'s alignments), the false-call rate on real reads, strain indels (D6331), and
    homopolymer context. Scanning every read rather than those with a hit removes the last 13 % of selection.

**13.2 The codons no anchor labels: anchors set the level, the rest the shape.** Every exposed codon is already used: as a row that showed no
error (the denominator, and the Q / position / mate covariates), as the stack prior for a stop's source codon, and in the overlap and the locus.
What is not used is a plain disagreement with the column consensus, which biology swamps at Illumina rates (§3.6). Three ways to use more:
1. **Within-locus contrast (Tier 3; prototyped 2026-11-25, [pfam_contrast_proto.py](pfam_contrast_proto.py)).** Biology at a site does not depend
   on the cycle, Q or mate it was read at; error does. So `mismatch with the group's consensus = b(group) + e(covariates)`, a fixed effect per group,
   fitted by alternating means. e is identified up to a constant: **the contrast gives the shape, the anchors the level** (stops for ten ops,
   overlap and locus for `A>G` / `T>C`). Q stays a covariate, never a label.
   - **Per column it fails.** 36 % of bases differ from their column's consensus (many genomes per column), and that variance swamps the error:
     on the mock the cycle curve was ± 1 × 10⁻³ against a signal of 7 × 10⁻⁴, and on ERR10889147 the dose came back at +2 × 10⁻² in one Q bin.
   - **Per locus it works** (column, codon base, strand and 12 bases each side; ≥ 3 reads). Mock (150,000 pairs, three genomes, truth from the
     alignment), level from the truth: Q curve from 6.5 × 10⁻² (Q 15–19) to 3.90 × 10⁻⁴ (Q ≥ 38) against 6.6 × 10⁻² and 3.85 × 10⁻⁴; cycle from
     8.9 to 2.3 × 10⁻⁴ against 8.8 to 1.9; **all twelve ops, `A>G` / `T>C` included**, within their sd in three Q bins (`A>G` 3.6 × 10⁻², 2.4 × 10⁻³,
     2.1 × 10⁻⁴ against 3.7 × 10⁻², 2.4 × 10⁻³, 2.0 × 10⁻⁴). The locus keeps 41 % of exposed bases, the same share in every Q bin, and their error
     is that of all exposed bases (5.1 against 5.3 × 10⁻⁴).
   - **ERR10889147** (535,458 reads, 1.4 M bases in 332,874 loci): +0.01 comes back flat over Q within ± 1.5 × 10⁻³, the most in the sparse
     low-Q bins. R1 and R2 agree to 3 × 10⁻⁶ ± 2 × 10⁻⁵; the stops' R1 2.8 / R2 4.6 × 10⁻⁴ (52 stops) is within their counting error. With the
     stops' 3.7 × 10⁻⁴ as level, the Q curve runs 9.6 × 10⁻³ (Q < 15), 2.1 × 10⁻³ (20–24), 4.3 × 10⁻⁴ (30–34), 2.3 × 10⁻⁴ (≥ 38).
   - **Not shown:** that the fixed effect removes real strain variation (the mock has none: there, the plain locus mismatch did as well), that
     errors clustered in real reads do not bias it through the clean flanks (simulated errors may cluster less), and mate on the mock (98 % of
     its loci hold one mate only, as simulated). D6331 in P2's `keep/` tests the first two.
2. **The locus mixture as Tier 1c in the same fit** (§12, recommendation 1). It is checked by the stops it overlaps: the two agree on the mock
   (5.02 against 5.03 × 10⁻⁴).
3. **Contradicting reads give a stop's source codon** (§12, recommendation 3): 119 of 140 stops in the mock, 23 of 48 in ERR10889147.

Context is a fourth use: stops see only stop-adjacent contexts, and the contrast and the locus see all, so together they test whether the stops'
rate is genome-wide (§5).

**Where they land.** P3: 13.1, and 13.2 (1) scored on P2's kept hit tables against P2's truth (D6331 for strain variation). P4: 13.2 (1) as Tier 3 in the fit, if
it beats the anchors alone on held-out data.

## 14. Explored: k-mer evidence beside the anchors (2026-11-27)

The question: would k-mer evidence fit alongside the locus, with broader coverage of the reads, to give more shape? **Not for shape.** The locus already is
k-mer evidence (§12: a key and the consensus of what follows, with flanks on both sides and a frame), and its measured fault is selection: the bases it
labels hold 0.67-0.95 of the true error, and the within-locus contrast's shape is wrong on all bases (Q >= 36 1.6-3.1x; §7, P2). A k-mer key has the
same rule, an error-free run before the value, so broader coverage adds bases with the same bias that depends on Q. A correction would come from the stops,
so it would be no stronger than the stop fit where the stop fit is weak (the high-Q groups). So:

- **Level and shape stay with the stops, the op mix with the locus** (P2b's design, unchanged).
- **The selection is measured, from the stops.** `pfam_locus.selection`, in every locus report: the stop rate on codons whose locus' other fragments agree on a
  sense codon, over that on all exposed codons. Being keyed depends on the other fragments only, never on the codon itself, and a stop's label is the genetic
  code's, so the ratio is the clean-flank rule's bias with no genome. With truth it also gives the factor over every base, which tests whether the stops' factor
  holds for all ops. Simulated uniform errors give 1.22 ± 0.15 and 1.08 ± 0.19 (truth 1.01, 0.96). It runs on P2's `keep/` in `diagnose.sh`
  (`--mask-variants`: P2's truth, MAPQ >= 20 and strain sites masked). **Reported, not judged.** If the stops' factor matches the truth's, it is a
  truth-free correction for the locus level, and for any k-mer level built the same way.
- **K-mers for what pfam cannot see**: non-coding DNA, genes without a Pfam hit, every context, homopolymers and indels. That is the spectrum and context
  that the main plan's gate (§6.5.1) expects default mode to keep; P3 compares them (above).
- **pfam as `kmer` mode's level**: outcome (b) of that gate takes the level from another mode, and `sources.kmer --level-rate RATE --level-ops ...`
  (`fit.kmer.anchored`) puts it on the stop anchor: a level with no reference and no mate overlap. The ops' share is of skiver's error mass, so a
  composition gap between coding DNA and the genome passes into the level (recorded in the spec's `level_anchor`).
- Default mode is untouched: joining k-mers to pfam bases one by one needs base or read ids, which `skiver analyze` does not give, so it is done
  with pfam's own keys (`pfam_locus`), never with skiver output.
