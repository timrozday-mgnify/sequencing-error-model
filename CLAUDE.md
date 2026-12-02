# CLAUDE.md

Guidance for AI agents working in this repo.

- The plan is `docs/PLAN.md`: purpose, where the work stands, the open questions, and append-only logs of decisions and results.
  There are no phases to finish in order and no exit criteria. Pick the cheapest measurement that could change your mind.
  Develop a fix on samples you have seen; it is trusted only once it survives samples that had no part in making it, so keep
  each mode's sample ledger current (`pfam_mode_plan.md` §1.1 is the pattern) and choose the fresh set before looking at it.
  Expect several rounds of defect-then-fix; record what you measured and what you decided, with dates. A later entry may
  withdraw an earlier one and says so, but never edits it away.
- `docs/IMPLEMENTATION_PLAN.md` is the reference and the archive: its model formulation, feasibility, architecture and mode
  matrix are still authoritative, and the findings under its phases are the detailed record. Its phase order, exit criteria
  and status markers are retired -- don't work to them or update them.
- Tooling is uv + ruff + mypy (strict) + pytest, and CI runs exactly `task lint` and `task test`.
- **Never run the full pytest suite locally** -- it takes about 7 minutes and GitHub Actions is the gate for it. Locally run only
  `task lint` (fast) and the test files covering what you changed; a docs-only change needs no pytest at all. Read the result from
  the PR's checks, not from a local run.
- `main` only accepts PRs with green `lint` and `test` checks. Never push to `main` directly.
- Prior art lives in `~/Documents/skiver` (fork of GZHoffie/skiver): `scripts/lib/context_error_models.py`, `error_application.py`, `model_selection.py` and `docs/hmm_error_model.md`. Port ideas and tests from there; don't copy its torch-pickle artifact format.
- **Default mode must work with an unmodified, pinned skiver release.** Never make a default-mode code path depend on fork-only outputs (`skiver dump`, `windows.bin`, `fragment_id`, `read_id`).
- **Reported quality scores are a feature and an output, never evidence of error.** No code path may derive error labels or error rates from Q (e.g. 10^(−Q/10)). Error models condition on the base, its quality, and the surrounding bases and qualities; the generator always emits bases and qualities (plan §5).
- Every exporter needs a round-trip test: export, simulate, re-estimate, compare rates within tolerance.
- Don't commit large skiver outputs or trained models. Test fixtures must be small (under 1 MB; the pre-commit hook enforces this).
