# workflows/pfam: P2, the pfam mode against truth (Slurm + Singularity)

Runs phase P2 of [docs/pfam_mode_plan.md](../../docs/pfam_mode_plan.md): seven libraries whose genomes are known, and the
go / no-go on the `pfam` mode. You run it; nothing here is submitted by an agent.

| Run | What | Pairs kept |
|---|---|---|
| ERR2984773, SRR12324253, SRR12829160 | ZymoBIOMICS D6300 / D6305 even mix, 151, 150, 151 bp | 4.4, 4.7, 4.5 M |
| ERR2935805 | D6310 log mix, 101 bp | 4.8 M |
| SRR23926920, SRR32629731 | D6331 gut standard, 150 and 99 bp | 4.7, 3.6 M |
| SRR24523812 | the isolate of phases 5 and 6, against its shovill assembly | 4.0 M |

Every library gives undosed reads and two standard additions (+0.002 and +0.01 errors per base, added before ORF calling). Each is searched
with kfpfam's Mode A and HMMER (E <= 1000), then fitted: both anchors at each dose, and each anchor alone undosed. The undosed reads are aligned to the
genomes with minimap2, and `pfam_truth score` classifies every counted stop and compares every fit with the genomes. `VERDICT` applies the rule
(plan §7, P2).

## What it needs on the HPC

Most of it exists from earlier work:

| Input | From |
|---|---|
| `sem-tools.sif` | `workflows/hpc` (phase 6b). Rebuild only if `uv.lock` changed: `bash workflows/hpc/build.sh --sif` |
| `kfpfam-filter.sif`, `prep/`, `index/k4T6.5.tidx` (Pfam 39.0) | B11's `kfpfam_setup.sh`. The image must hold pyhmmer (kfpfam `3ccf01c` or later): see step 2 |
| `Pfam-A.hmm` 39.0 | B11's `pfam_setup.sh`: the file `prep` was built from |
| `recruit/pairs.py` | a kfpfam checkout (bound as a file; it is not in the image) |
| `truth/refs/{std,d6331}/refs.fna` | B9's `truth.sh refs` |
| `SRR24523812_contigs.fa` | `~/Downloads/SRR24523812_shovill/run/contigs.fa`, already copied for phase 6b |

The local prototype used Pfam 38.2; this uses 39.0. `pfam.read_hits` refuses hits whose accessions are not in `prep`.

## Steps

On the HPC login node, as for B11's kfpfam runs: export the directories once, then submit everything with `sbatch`.

```bash
export BASE=/hps/nobackup/<group>/<user>          # holds sequencing-error-model/ and sequencing-error-model_runs/
export B9_DIR=/hps/nobackup/<...>/nar-review-B9   # B9's truth.sh refs output
export B11_DIR=/hps/nobackup/<...>/nar-review-B11 # B11's pfam_setup.sh output
export KF_DIR=<nar-review-response checkout>/hpc/B11_pfam_arms/kfpfam   # where kfpfam_setup.sh was run
export RUNS=$BASE/sequencing-error-model_runs/sem-pfam
export REPO=$BASE/sequencing-error-model
```

Add `export QUEUE=<partition> ACCOUNT=<account>` if your site needs them, and `export KFPFAM=<path>` if the kfpfam checkout is not
`~/src/kfpfam`. Jobs see these (`--export=ALL`).

Reads come from FIRE, as raw-reads-analysis-pipeline's `--use_fire_download` fetches them: a `FIRE` task per library runs boto3 against
`hl.fire.sdo.ebi.ac.uk` (`era-public`, unsigned) and declares the `FIRE_ACCESS_KEY` and `FIRE_SECRET_KEY` Nextflow secrets, so both must be set
(`nextflow secrets set ...`; the preflight checks). Its image is RawR's boto3 one, pulled into `singularity_cache`. Pass `--fire false` to `run.sh`
to fetch the `runs.csv` URLs instead.

1. Update the checkout (the image holds no repo code; it is bound from here):

   ```bash
   git -C $REPO switch main && git -C $REPO pull
   ```

   `sem-tools.sif` needs no rebuild: neither its Dockerfile nor `uv.lock` has changed since phase 6b. The preflight checks it runs this code.

2. **Preflight, then the trial chained on it.** The preflight checks every input, that `Pfam-A.hmm` is the file `prep` was built
   from, that both images work, that ENA is reachable and the disk has room; builds each genome's `.fai` once; and writes
   `$RUNS/site.config`. It exits non-zero unless it ends `READY`, so the trial (one library, 20,000 pairs) starts only then:

   ```bash
   mkdir -p $RUNS/p2 && cd $RUNS && p=$(sbatch --parsable $REPO/workflows/pfam/preflight.sh) && cd p2 && sbatch --dependency=afterok:$p $REPO/workflows/pfam/run.sh --max_pairs 20000 --outdir trial
   ```

   Every library, not one: 20,000 pairs each costs minutes and is the cheapest way to find a library the search cannot
   handle. ERR16012166 of P2b spent five hours on one block of 400,000 ORFs, and a trial of all seven would have said so
   in an hour (plan section 7).

   ```bash
   squeue --me
   ```

   ```bash
   cat $RUNS/sem-pfam-preflight.*.log
   ```

   If it says `NOT READY`, the trial stays pending (`DependencyNeverSatisfied`): `scancel` it, fix every `FIX` line, and submit the
   line above again. If `site.config` already existed and differs, the preflight writes `site.config.new` beside it, with the diff in its log.

3. **Check the trial** (`$RUNS/p2/sem-pfam.<job>.log`; minutes once it starts). Every library's SEARCH should finish, and
   `trial/screen/<run>.0.screen.json` should give a `stopless` near zero (SCREEN gates on it: over `--max_stopless`, 1 % by
   default, the run stops rather than judge a library of instrument artefact). `trial/verdict.md` should say no power. In
   `trial/score/ERR2984773.json`: `stats.reads_aligned` close to `stats.reads_exposed`, and `stops.unaligned` small. And:

   ```bash
   ls $RUNS/p2/trial/locus $RUNS/p2/trial/keep/ERR2984773/*
   ```

   `ERR2984773.0.json` and `ERR2984773.0.01.json`; `aligned.sam`, `ERR2984773.kept_{1,2}.fastq.gz` (undosed only) and a `pairs.tsv` per dose.
   Then remove it: `rm -rf $RUNS/p2/trial`.

4. **The run:**

   ```bash
   cd $RUNS/p2 && sbatch $REPO/workflows/pfam/run.sh
   ```

   Re-submitting resumes. `--only A,B` runs some libraries; the verdict then counts those only.

Nextflow may warn about an `undefined parameter` (`container`, `filter_container`); it is harmless, the images named in `site.config` are used.

If the head job cannot reach ENA (`Can't stage file`; see [workflows/hpc/README.md](../hpc/README.md)), fetch the FASTQs where that works and set
`params.fastq_dir` to their directory. The names are ENA's, and only the files named in `runs.csv` are read.

## Cost

From the laptop: 1.2 core-ms per read for the search, ORFs included. Seven libraries x three doses x about 9 M reads = 190 M reads, so 65 core-hours there. **kfpfam's
README measured 13 times its laptop figure on the HPC's x86 nodes** before its kernels were rewritten, so expect 100-900 core-hours of `SEARCH`. A fit took 1.8 GB and 3 minutes at 0.3 M
reads of a simulated mock (half of its reads place, against 15 % in ERR10889147), so about 35 GB and 90 minutes for 9 M: 64 GB is asked for. Scoring holds every exposed codon: 128 GB is asked
for, unmeasured at that size. A task killed for memory retries with more.
Work directories hold the SAM (about 5 GB a library) and the hit tables (1-2 GB): budget about 150 GB, removable after the run. Copies of
both, and the undosed reads, go to `results/keep/` (9-12 GB a library, about 80 GB in all): **keep it on HPC**. Later analyses (plan sections 12-13) start from it
instead of searching again, which is most of the run's cost.

## Bring back

Megabytes: `results/verdict.*`, `results/score/*.json`, `results/locus/*.json` and `results/fits/` (specs and their reports). Not `results/keep/`.

```bash
rsync -av --exclude keep/ $HPC:$RUNS/p2/results/ results-pfam-p2/
```

## P2b: the redesign on new libraries

[docs/pfam_mode_plan.md](../../docs/pfam_mode_plan.md) §7, P2b: seven libraries P2 did not use (`runs_p2b.csv`), judged by a rule agreed before any of
their data. `--p2b` adds three steps, CELLS (a per-base locus table from the reads and hits), REDESIGN (the stop fit's level and shape with the locus
mixture's op mix, checked against the genomes) and VERDICT_P2B, and runs no standard additions. The scripts are `docs/` prototypes, staged into each task.

P2b ran and was a no-go; §7 records the result and why. Two things were wrong, and `--compare` (on by default in the workflow) scores every treatment
of both on the one table load, so comparing them is a rerun of REDESIGN and not of the pipeline:

- the op mix is measured where a locus consensus forms and applied everywhere, which over-states transitions. `--mix`: `locus` (the default, P2b as it
  ran), `gap`, `raked` or `overlap`. The measured gap is reported whatever the mix, as `gap` per library and `tilt`'s neighbour in the verdict table;
- the Q curve's high-Q tail, where most bases but few errors are. `--shape`: `stops` (the default), `relative` or `additive`. `efficiency` and the
  verdict's `tilt` column read the curve's error off the anchor alone, with no genome, so they work on P3's libraries too.

All of them are now measured (§7, 2026-12-02) and the defaults do not change: `gap` is the only mix that works, reaching five of seven against three,
but it was chosen on these libraries so clearing their bar is not evidence; `raked` moves nothing, so the site selection does not act through Q,
position or mate; `overlap` fails. For the shape, `stops` wins in all seven, both contrasts breaking 2.5 to 3.6 times high in the top Q group, which is
the one place they were offered for. Read a shape's `worst`, not its `passed`: a cell that far out is `untested` for want of power.

1. The K-12 genome (the isolate's truth), once:

   ```bash
   curl -s "https://www.ebi.ac.uk/ena/browser/api/fasta/U00096.3" > $BASE/sequencing-error-model_runs/sem-hpc/data/U00096.3.fna
   ```

2. Preflight with `P2B=1`, which requires that genome and adds `k12` to `site.config`. The existing `site.config` differs, so the new one is written
   beside it: check the diff in the log, then move it into place.

   ```bash
   cd $RUNS && P2B=1 sbatch $REPO/workflows/pfam/preflight.sh
   ```

   ```bash
   mv $RUNS/site.config.new $RUNS/site.config
   ```

3. The run, in its own directory beside `p2`:

   ```bash
   mkdir -p $RUNS/p2b && cd $RUNS/p2b && sbatch $REPO/workflows/pfam/run.sh -c $REPO/workflows/pfam/resources.config \
       --runs $REPO/workflows/pfam/runs_p2b.csv --p2b
   ```

   About a third of P2's search per library (no doses). CELLS and REDESIGN ask for 48 GB. `resources.config` is the knobs: a
   second `-c` over `nextflow.config`'s labels, where SEARCH's memory, cpus and wall time are already raised above the defaults
   that exit 140 (a Slurm limit kill) on these libraries. Edit it rather than `nextflow.config`; it says how to tell which limit
   hit. SEARCH prints each of its two stages' wall time, and the candidates between them, to its `.command.err`.

   Measured on the P2b libraries at 32 cpus: 13-38 minutes a library, 7-20 core-hours, 255-841 M candidates on 55-96 M ORFs.
   That is inside the estimate under "Cost", so a SEARCH killed at a limit is not a figure to raise. `filter join` prints a
   line per block of 400,000 ORFs to `.command.log`, about one every three seconds, and the blocks of every P2b library have
   the same shape (13-15 M postings, 490-560 K groups, 750-860 MB). So compare rates, not totals: a task whose block lines
   have stopped advancing is a stalled node, whatever the library's size, and `sacct -o TotalCPU,Elapsed,NodeList` says so
   (TotalCPU far below cpus x Elapsed). `scancel` that one task and site.config's retry rule moves it to another node, with
   every other library's work still cached. Sharding divides the blocks between tasks and cannot mend the rate of one.

   If a library still cannot be searched inside one task's wall limit, shard it: `--shard_orfs <N>` cuts each library's ORFs
   into tasks of N, each its own `filter join` and HMMER on its own node, merged back into the one `pairs.tsv` per dose that
   everything downstream reads. Wall time is then one shard's, not one library's, at a few minutes of merging. N is ORFs per
   shard rather than a shard count, so a task costs the same whatever the library's size; the shard count is what grows.

4. Bring back `results/verdict_p2b.*`, `results/p2b/` (`<run>.redesign.json`, named apart from `score/<run>.json`: an output
   of the same name is written through its staged link, onto the file it read), `results/verdict.*` (P2's own verdict on these libraries, reported beside), `results/score/`,
   `results/locus/`, `results/fits/` and `results/screen/` (the per-library stop-information numbers, kept with the verdict); not `keep/`.

   ```bash
   cd $RUNS/p2b/results && tar czf $RUNS/p2b/results-pfam-p2b.tar.gz verdict* p2b score locus fits screen
   ```

### Re-measuring the treatments on tables already built

P2b's measurements of `--mix raked` and of the `relative` and `additive` shapes are the only ones outstanding, and they need
the `pfam_p2_cells` tables, which CELLS writes into the work directory and never publishes. Rebuilding them is the whole cost
of P2b's tail, so reuse them: `--tables <dir>` takes `<run>.cells.npz` from a directory in place of running CELLS, and only
REDESIGN and VERDICT_P2B run -- minutes on one node, not hours on seven.

1. Collect the tables the finished run left, as symlinks (they are large, and `work/` is still there):

   ```bash
   mkdir -p $RUNS/p2b/tables && cd $RUNS/p2b && find work -name '*.cells.npz' | sort | while read -r f; do ln -sf "$PWD/$f" "tables/$(basename "$f")"; done && ls -l tables | head
   ```

   Seven links, one per library. A library whose CELLS was retried has the file under two work directories and the last wins;
   either is that task's own output. If a link is missing, that library's CELLS output was cleaned and only it needs rebuilding
   (leave `--tables` off for a run restricted to it with `--only <run>`).

2. Run the comparison. `--compare` is already on, so one run scores all four mixes and all three shapes per library:

   ```bash
   cd $RUNS/p2b && sbatch $REPO/workflows/pfam/run.sh -c $REPO/workflows/pfam/resources.config        --runs $REPO/workflows/pfam/runs_p2b.csv --p2b --tables $RUNS/p2b/tables --outdir results_mix
   ```

   A separate `--outdir` so the published no-go stays as it was. `relative` and `additive` each run the within-locus contrast
   over the table, so REDESIGN costs a few times what it did -- three predictions where there was one, plus three more for the
   mixes. It keeps the `locus` label, which `resources.config` raises to 96 GB, and the contrast holds one table at a time; if
   it is killed for memory, raise that label rather than dropping a treatment, since the point of the run is to compare them.

3. Bring back the comparison alone -- `mixes` and `shapes` in each `<run>.redesign.json` carry every treatment's ratios, and
   `efficiency` the genome-free tilt:

   ```bash
   cd $RUNS/p2b/results_mix && tar czf $RUNS/p2b/compare-pfam-p2b.tar.gz verdict_p2b.* p2b
   ```

Note for later edits: each P2b step is now staged only the prototypes it imports, so changing `pfam_redesign_proto.py` no
longer invalidates CELLS. That protects every run after this one; it cannot protect tables built before the split, which is
what step 1 is for.

## On a laptop

```bash
nextflow run workflows/pfam -profile test --runs my_runs.csv -c my.config \
    --filter_bin ~/Documents/kfpfam/filter/target/release/filter --pyhmmer_python <venv with pyhmmer>/bin/python
```

`my_runs.csv` has the columns of `runs.csv` with local FASTQ paths, and `my.config` sets `prep`, `index`, `hmm`, `pairs_py` and `genomes` as
`site.config` does. `test` keeps 2,000 pairs and one dose.
