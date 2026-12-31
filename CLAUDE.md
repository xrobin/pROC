# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

pROC is an R package (on CRAN) for displaying and analyzing ROC curves: (partial) AUC, confidence intervals (`confint`), curve comparison tests, smoothing, and power/sample size. It has a small Rcpp component. It is maintained by Xavier Robin.

## Commands

Run from an R prompt in the repo root (devtools):

```r
devtools::test()                              # run tests (slow tests skipped)
run_slow_tests <- TRUE; devtools::test()      # include slow tests
devtools::test(filter = "coords")             # single file: tests/testthat/test-coords.R
testthat::snapshot_review()                   # review vdiffr / snapshot changes
devtools::check()
```

Full check from the shell (run from the **parent** directory of the repo):

```sh
VERSION=$(grep Version pROC/DESCRIPTION | sed "s/.\+ //")
R CMD build pROC
NOT_CRAN=true RUN_SLOW_TESTS=true R CMD check pROC_$VERSION.tar.gz   # NOT_CRAN=true enables vdiffr tests
R CMD check --as-cran pROC_$VERSION.tar.gz
```

After changing `src/*.cpp` exports, regenerate bindings with `Rcpp::compileAttributes()` (updates `R/RcppExports.R` and `src/RcppExports.cpp`; don't edit those by hand).

## Repository conventions

- **No roxygen.** `NAMESPACE` and `man/*.Rd` are maintained by hand. A new exported function or S3 method must be added to `NAMESPACE` manually (`export(...)` / `S3method(...)`), and documentation is edited directly in the `.Rd` files.
- User-visible changes go in `NEWS` (newest version at top; see "Docs and NEWS" below). Release steps (bump `Version`/`Date` in `DESCRIPTION` and `NEWS`, revdep check via `tools/revdep/run_revdep.sh` (see `tools/revdep/README.md`), tag `v$VERSION`) are listed in README.md.
- Branches: development happens on `develop` and is merged into `master` for release.
- Code was reformatted with `styler` (tidyverse style); keep that style.
- Deprecated arguments (e.g. `algorithm`, `progress`, `parallel`, `coords(transpose=...)`) are still accepted and emit a warning instead of erroring. Keep that backward compatibility.

## References (papers)

The papers behind pROC's methods are in the private repository `xrobin/pROC-references`: those cited in pROC in its root folder, others in `extras/`, more material in `code/`, `data/`, `manuals/` and `pepe/`. Its `INDEX.md` lists every paper with its DOI, file and the pages that cite it, and gives rules for reading the PDFs (scanned text layers garble numbers and formulas).
- **Search `INDEX.md` before saying you don't have a paper.** If the repository isn't in your session, attach it (in a cloud session: `add_repo`) and clone it.
- **The PDFs are in Git LFS: fetch each file before opening it.** A clone holds only ~130-byte pointer files (text starting `version https://git-lfs`), and every PDF tool fails on them (`pdftotext`: "May not be a PDF file"; Read: unreadable). Don't fetch everything (~370 MB): find the path in `INDEX.md`, then, from the clone's root,
  ```sh
  git lfs pull --include="extras/Grey Morgan 1972.pdf"   # several: comma-separated, quoted
  ```
  `git lfs ls-files` marks fetched files with `*` and pointers with `-`. If `git lfs` is missing, install `git-lfs`, run `git lfs install --local`, and pull.
- Only if a paper is in neither folder, ask the maintainer for it (P7).

## Architecture

**S3 classes and dispatch.** The main generics (`roc`, `auc`, `confint`, `coords`, `smooth`, `var`, `cov`, `roc.test`, `plot`, `print`, ...) dispatch on these classes: `roc`, `smooth.roc`, `multiclass.roc`, `mv.multiclass.roc`, plus `formula`/`default` (and `data.frame` for `roc`) entry points. The `formula` and `default` methods usually just build a `roc` object (via `roc_utils_extract_formula` for formulas) and then call the `.roc` method. Result objects carry their own classes (`auc`, `aupr`, `confint.roc`, ...), and `R/groupGeneric.R` defines `Ops`/`Math` on the numeric ones so that arithmetic drops the attributes.

**The `roc` object.** `roc.default` (R/roc.R) accepts one of three inputs: response+predictor, cases+controls, or density.cases+density.controls (the last one, superseded by `density_roc()`, goes straight to a `smooth.roc`). It validates the input, resolves `levels` and `direction` (`"auto"` compares medians), then calls `roc_cc_nochecks`, the internal builder without argument checks. The object stores `sensitivities`, `specificities`, `thresholds`, `cases`, `controls`, `direction`, `percent`, `original.predictor/response`, `call`, and optionally `auc` (and `ci`, from the superseded `roc(ci = TRUE)`). A `smooth.roc` keeps the source curve in `attr(x, "roc")`, and an `auc` keeps its curve in `attr(auc, "roc")`. Curves without observations (`average_roc()`, `density_roc()`) are plain `basic.roc` with their own first class, and their AUC is a `basic.auc` without class `auc`: what needs observations is refused by the `basic.roc`/`basic.auc` methods in `R/average_roc.R` (the superseded `ci` functions have none: they fail in their default methods).

**Argument pass-through via `...`.** `roc(..., auc=TRUE, ci=TRUE, plot=TRUE, smooth=TRUE)` forwards `...` to `auc`, `ci`, `plot.roc` and `smooth` (the "all-in-one" calls, documented in `all_in_one_calls.Rd`; the modular calls such as `confint(auc(roc1, partial.auc = ...))` are preferred). Partial AUC settings (`partial.auc`, `partial.auc.focus`, `partial.auc.correct`) are stored as attributes on the `auc` object. `roc_utils_with_auc()` gives the curve of an `auc` object with that AUC in `$auc` (used by the `auc` methods of `coords`, `points`, `geom_polygon_auc` and `geom_roc_threshold`). For `var`, `cov`, `roc.test` and `power.roc.test` it also applies the superseded reuse of an AUC stored in the curve (`$auc`, `reuse.auc`, partial AUC arguments in `...`); `plot.roc`, `ci.auc`, `smooth` and `are.paired` do that reuse themselves. Every replay of a smoothing (roc.test, cov, are.paired, bootstrap) goes through `roc_utils_resmooth()`, which passes the stored `smoothing.args` as values. Changing argument names can therefore break callers far away.

**Percent handling.** `percent=TRUE` stores se/sp/AUC on a 0–100 scale. Statistical code (`confint`, `var`, `cov`, `power.roc.test`, ...) converts to fractions with `roc_utils_unpercent()`, computes, then rescales the result. Two curves can have different scales: `roc.test` reports each estimate on the scale of its curve and the CI of the difference on the scale of `roc1`, and `cov` multiplies by both scales. Converters for every result class are in `R/roc.utils.percent.R`. Partial AUC bounds must use the same scale as the curve.

**Confidence intervals.** `confint` is the home of the CIs; `ci` and the specific `ci.*` functions are superseded (`ci_to_confint.Rd`, issue #203) and will be deprecated, then removed. Code for `confint` must never call `ci` functions or use their classes.
- `R/confint.R`: the `confint` methods (`roc`, `smooth.roc`, `auc`, `aupr`, `auprg`, `multiclass.roc`, `average.roc`, ...) and their helpers (`roc_utils_confint_*`). They return a data frame of class `confint.roc`, with one row per interval.
- `R/confint.area.R` (`ci_auc_area`, `ci_pr_area`, `ci_auc_multiclass`) and `R/confint.points.R` (`ci_rates`, `ci_thresholds_curve`, `ci_coords_curve`): the engines shared by `confint` and the `ci` functions. They return plain values without class; the `ci` wrappers set the `ci.*` classes with `roc_utils_as_ci()`. `ci_parameters` (in `R/binormal.R`) is the engine of the binormal parameters.
- Engines take `call = sys.call(-1)` and raise their errors with it, so messages name the user's call. Assign an engine's result to a variable before passing it on: a call nested in another function's arguments is evaluated there, and `sys.call(-1)` then names that function.
- `R/ci*.R` and `R/plot.ci.R` hold only the superseded `ci` functions; the `print`, `Ops`/`Math`, percent and `geom_*_confint` methods of the `ci` classes are with those of the other classes. Removing all of them, with their NAMESPACE entries, must leave `confint` working.

**Statistical engines.**
- DeLong (`R/delong.R` + `src/delong.cpp::delongPlacementsCpp`): fast placement-value computation, used for AUC CI, var/cov, and `roc.test` (paired and unpaired).
- Bootstrap (`R/bootstrap.R`): every replicate goes through `bootstrap.replicate()` (one curve) or `bootstrap.test.replicate()` (two curves, `bootstrap.test`/`bootstrap.cov`). Both resample with `roc_utils_resample()`, return the caller's NA when a class is lost or the smoothing replay (`roc_utils_resmooth()`) fails, and `bootstrap.replicates()` checks each replicate's shape with `vapply()`. On a cluster, each replicate gets its own L'Ecuyer-CMRG stream drawn from the caller's seed (`roc_utils_rng_streams()`), so the result does not depend on the number of workers, and the caller's RNG state is restored. The statistics (`bootstrap.auc`, `bootstrap.se/sp`, `bootstrap.coords`, `bootstrap.thresholds`) are plain functions of the curve. Partial AUC and smoothed curves fall back to bootstrap because DeLong does not support them.
- Other tests: Venkatraman (`R/venkatraman.R`), Obuchowski (`R/obuchowski.R`, used by `power.roc.test`), Hand & Till multiclass AUC (`R/multiclass.R`).
- `R/coords.R` plus helpers in `R/roc.utils.R` (`roc_utils_calc_coords`, `roc_utils_optim_crit`, `roc_utils_match_coords_*_args`) compute curve coordinates and the "best" threshold (Youden or closest.topleft, with weights).

**Plotting.** Base graphics: the `plot` and `lines` methods of curves (`plot.basic.roc` in R/plot.roc.R, `lines.basic.roc`; `plot.roc()` and `lines.roc()` are the superseded direct calls, and hand over to these methods when R dispatches `plot(roc1)` to them by name), with `panel.first`/`panel.last` for the add-ons `polygon`, `max_polygon`, `text` and `points` of curves and `auc` objects (R/plot.auc.R), and `polygon`, `arrows` and `text` methods of `confint` results (R/plot.confint.R); the display arguments of `plot.roc` (`print.auc`, `auc.polygon`, `max.auc.polygon`, `print.thres`, `ci`) and `plot.ci` (R/plot.ci.R) are superseded. ggplot2 (Suggests only): `ggroc`, `geom_polygon_auc`, `geom_polygon_max_auc`, `geom_text_auc`, `geom_roc_threshold`, `geom_roc_identity`, and `geom_ribbon_confint`/`geom_errorbar_confint`/`geom_text_confint` for `confint` results. Optional packages are loaded with `load.suggested.package()`.

## Tests

testthat edition with helpers in `tests/testthat/helper-*.R`:
- `helper-rocs.R` builds shared fixture curves from the bundled `aSAH` dataset (`r.s100b`, `r.wfns.percent`, ...). Reuse these instead of creating new ones. The `*.partial*` fixtures are built with the superseded `roc(partial.auc = )`: for a partial AUC in a new test, use `auc(r.s100b, partial.auc = ...)`.
- `helper-*-expected.R` hold large hard-coded expected values. `print_output/` holds expected `print()` output. `_snaps/` holds vdiffr SVG snapshots.
- CRAN policy (https://cran.r-project.org/web/packages/policies.html):
  > Checking the package should take as little CPU time as possible, as the CRAN check farm is a very limited resource and there are thousands of packages. Long-running tests and vignette code can be made optional for checking, but do ensure that the checks that are left do exercise all the features of the package.
  >
  > If running a package uses multiple threads/cores it must never use more than two simultaneously: the check farm is a shared resource and will typically be running many checks simultaneously.
  >
  > Examples should run for no more than a few seconds each: they are intended to exemplify to the would-be user how to use the functions in the package.
- Three tiers, to keep CRAN's check short:
  - CRAN: one test of the main path of each feature, and anything that can differ between platforms (BLAS, `optim`, `integrate`, RNG, the C++ code, hard-coded numbers).
  - `skip_on_cran()` (runs in `devtools::test()` and CI): refusals, argument checks, error and warning messages, degenerate data, and blocks over ~0.1 s.
  - `skip_slow()`, which runs only if `RUN_SLOW_TESTS=true` or `run_slow_tests <- TRUE` in the global env: blocks over ~1 s. Fit proper curves on the aSAH data only through the shared `proper.s100b`/`proper.ndka` fixtures (each fit takes ~1 s).

  Put the skip first in the block, or just before its expensive part so the cheap checks stay on CRAN. Use `expect_doppelganger` / `expect_ggroc_doppelganger` from `helper-vdiffr.R`; they skip when vdiffr/ggplot2 are missing.
- In a test with snapshots, wrap every skip in `announce_on_skip()` (e.g. `announce_on_skip(skip_if_not_installed("ggplot2", minimum_version = "4.0.0"))`; `skip_slow()` and the `expect_*doppelganger` wrappers already do it), and call `expect_doppelganger` with a literal title inside the `test_that()` block: otherwise a skipped test's snapshots are deleted as unused.
- CI (GitHub Actions: `check-standard.yaml`, Windows included, and `test-coverage.yaml` for codecov) runs with `RUN_SLOW_TESTS=true`.
- Tests that use a Suggests package (ggplot2, vdiffr, MASS, logcondens, ...) need `skip_if_not_installed()`. The `depends-only` CI job runs without Suggests.
- `test-parallel.R` needs pROC installed from the tree under test. PSOCK workers are fresh R processes that load the *installed* pROC namespace; under `devtools::test()`/`load_all` they never see the working tree (fork clusters do). With pROC not installed, the PSOCK tests error with `could not find function "bootstrap.resampled.curve"`. With an older pROC installed, they run that version's code on the workers. Neither is a pROC bug, and CRAN skips these tests anyway. Trust only results from `R CMD check`, or from installing the tree before testing.
- Test hygiene:
  - no mocking of foreign classes or of `interactive()`;
  - no `recordPlot` internals;
  - restore any global state a test changes (e.g. `RNGkind`, via `on.exit`);
  - never use a random seed such as `sample.int()`; for seeds, see below;
  - match only pROC's own messages in `expect_error()`/`expect_warning()`: R translates its own (e.g. "NaNs produced", "matched by multiple actual arguments"), so expect those without a pattern.

### Bootstrap tests

Bootstrap tests (`confint`, `var`/`cov` and `roc.test` with `method = "bootstrap"`, ...) are random, and CI runs them on ~8 jobs per push. A test that fails 1% of the time will break CI regularly.
- **Assert only what holds for every resample.** Checks like "errors", "does not error" or "returns one best point" must hold by construction, not on typical resamples. A small margin in the fixture is not enough: aSAH points that tie or nearly tie flip between resamples. If the shared fixtures can't guarantee the property, build small synthetic data with a clear margin.
- **Ordered predictors with few levels (`r.wfns`) lose levels in resamples.** An empty level gives a threshold with the same se/sp as its neighbour, which creates ties for "best".
- **Measure before committing.** Run each new bootstrap expectation about 1000 times without a seed (e.g. `mean(replicate(1000, inherits(try(...), "try-error")))`) and check that the failure rate is exactly 0.
- **`set.seed(42)` is for exact expected values** (`print()` output, snapshots), not for hiding a flaky assertion: the next change to RNG use brings the failure back.

## Rules for code changes

These rules apply to every change: bug fixes, reviews, and the bug-hunt PR (#148). The item numbers (BUG-…) refer to PR #148, where each rule was set or applied.

### Criteria, in this order
1. **Consistency with base R and the R ecosystem.** Behaviour that is R's own semantics is not a pROC bug, e.g. partial matching, or R's missing-argument error.
2. **Least change from the last CRAN release.** Check what the release actually does, by running it.
3. **Less code:**
   - fix at the source, in one place;
   - delete point fixes rather than add machinery;
   - reuse existing helpers.

### Policies
- **P1:** degenerate input gives NA/NaN, or is dropped with a warning, as base R would do. No new `stop()` where the release returned a value.
  - A clear error replacing a cryptic one is fine.
  - A degenerate bootstrap replicate becomes NA, reported by the existing NA warning.
- **P2:** no `grepl()` on condition messages, and no blanket `suppressWarnings()`, in code or tests.
- **P3:** no floating-point tolerance as a fix; make values exact at the source, e.g. compute on integer counts.
  - Known limit, not a bug to report again: the ties of `coords` ("best", "local maximas", an input value matching a point of the curve) are exact only on integer counts, i.e. unweighted curves or whole-number observation weights, with the default `best.weights`. With fractional observation weights, other `best.weights` or smoothed curves they are decided in floating point, so a tie can break differently, e.g. when all the weights are rescaled. It is documented in `coords.Rd` and `roc.Rd`.
- **P4:** fix in one layer; helpers over copies.
- **P5:** test hygiene, as in "Tests" and "Bootstrap tests" above.
- **P6:** classes from packages pROC doesn't depend on (e.g. bit64's integer64) are out of scope.
- **P7:** statistical changes need a source that was actually read, quoted with page and equation in the commit message. Look for it in `xrobin/pROC-references` first (see "References (papers)"); if it isn't there, ask the maintainer for it.
- **P8:** the shortcuts share one `...` between several functions. Don't add routing machinery (allow-lists, filters, re-matching of argument names) to make an argument combination work through a shortcut when the modular call works: document the modular call instead.
  - A local fix in the shortcut's own code (no new routing, no copies of existing code) is fine. It is preferred when it makes twin entry points (default/formula, `confint` methods of a curve and of its `auc`) behave the same.
  - The shortcuts are the superseded all-in-one calls (`all_in_one_calls.Rd`): `roc(smooth/ci/plot=TRUE)`, the curve-building default and formula methods of `auc`, `ci*`, `plot.roc`, `lines.roc` and `roc.test`; and `roc_`/`roc.data.frame`, which pass arguments on to them.

### Arguments and behaviour
- **Never silently reinterpret an argument.**
  - BUG-124: no `input` default on smoothed curves, so that `0.9` never silently switches between threshold and specificity.
  - BUG-231: a count `input` stays a count; the rate inputs (`tnr`, `tpr`, …) exist to hold a point fixed.
- **Invalid arguments fail clearly, and first.** An argument outside its domain (wrong type, out of range, unknown name) stops with an error that names the argument as the user typed it, before any computation. This is not P1: P1 is for degenerate data.
- **Refusal methods only where needed.** Add a method that refuses a class (e.g. with `stop()`, `not_available_without_observations()` or `multiclass_not_available()`) only when that class would otherwise reach a `.default` or another method and fail with an unreadable error. Base R's "no applicable method for 'f' applied to an object of class …" is fine as it is, although it names the class rather than the argument.
- **No silent changes:** no allow-lists or name lists that can silently miss something. Never silently drop values.
- **Twin functions behave the same.** When one gets an option, an override or a refusal, check the others:
  - `coords`/`confint(x, "coords")`;
  - `roc.test`/`cov`/`power.roc.test`;
  - the base graphics add-ons and their ggplot2 layers: `points`/`geom_roc_threshold`, `polygon`/`geom_polygon_auc`, `max_polygon`/`geom_polygon_max_auc`, `text`/`geom_text_auc` (and the superseded display arguments of `plot.roc`, e.g. `print.thres`);
  - `power.roc.test(roc)`/`power.roc.test(auc =)`.
- **Users can override automatic detection consistently,** e.g. `paired` in all two-curve functions (BUG-232).
- **Respect explicit user choices:** no warning when the user explicitly asked for the behaviour (BUG-232: `paired = FALSE`).
- **Accept what the ecosystem accepts,** e.g. MASS density names in any case. Don't be stricter than the underlying package unless pROC already has the knowledge and the release already failed.
- **Statistics output follows base R,** e.g. a one-sided `conf.int` for a one-sided alternative, as `t.test` does (BUG-119).
- **Don't raise the R requirement for a test:** skip the test on old R instead (BUG-110).
- **CRAN policy:** write files only to `tempdir()`. To write anywhere else, ask first, in interactive sessions only (BUG-120).

### Docs and NEWS
- **Citing a paper moves it in pROC-references.** When you add a citation to an Rd or the FAQ, in the same piece of work move the paper from `extras/` to the root folder of `xrobin/pROC-references` and update its `INDEX.md` as it describes; when you remove the last citation, move it back. If the paper isn't there yet, ask the maintainer to add it.
- **Rd is a specification, not a changelog.** Change it only where:
  - it is wrong;
  - it misses a real, non-obvious specification;
  - a new argument needs documenting.
- **Never restate a fix in the Rd.** The commit message records fixes.
- **Don't quote error messages in the Rd,** don't state what a definition already implies, and don't repeat the same paragraph across pages.
- **NEWS is short.** It tells users whether an upgrade affects them; details belong in the PR or the linked issue, the Rd, or the commit message if needed. See the 1.20 cleanup (53dc566a) for the target style.
  - Only user-visible changes, one short line each: what changed, not why or how. No rationale, workaround, example, or "also fixes" clause. Example: "DeLong and bootstrap 'roc.test' now all return a 'conf.int' of the difference (issue #73)".
  - At most one entry per feature, PR or issue, however many methods or commits it spans: the CIs of DeLong and bootstrap `roc.test` share the line above. If the PR or issue already has an entry, extend that one.
  - Read the current NEWS section before writing: extend an existing entry rather than add one, and never repeat a change that another entry (including the bug-hunt summary) already covers.
  - Group related changes under one entry with sub-items, and breaking changes under "Breaking changes".
  - Name families, not every member: "'text' and 'points' methods", not the list of classes.
  - Bug fixes get no individual entry: the summary line of the bug hunt counts them.
  - Changes that alter results (new statistical method, different CI, more accurate AUC) get an entry, even when they are fixes.
  - No entry for anything new or changed earlier in the same development cycle: fold new functions into their "Added" entry, and drop entries for in-PR fix-ups.
  - No entry for tests, CI, refactoring or Rd changes. Exception: an Rd change that closes a GitHub issue, e.g. "Documented the justification of the stratified bootstrap (issue #131)".

### Commits
- **One commit holds code, tests, Rd and NEWS together,** but only until it is pushed. Fold fix-ups into the commit that introduced the problem while that commit is still local. Once it is pushed, add a follow-up commit instead, even if the change then spans several commits.
- **No force push** (`--force`, `--force-with-lease`, `+refspec`, or deleting and re-pushing a branch):
  - never to `develop`, `master`, or any branch with an open PR, including your own working branch;
  - never when the history being replaced contains a commit whose message references an issue or PR (`#12`, `issue #12`, a GitHub issue or PR URL), even if asked;
  - on your own working branch without an open PR, only when the maintainer asks for it.
- **A rejected push is never a reason to force.** Fetch and merge the remote branch, or ask. This also applies when a default instruction allows a force push, e.g. restarting a working branch whose PR was merged: ask first.
- **Commit messages: the subject line alone,** unless a body adds context the subject and the diff don't already show (e.g. the P7 source).
- **When an instruction can't be applied as written, don't improvise:** skip it and report why.
- **No issue or PR number in a commit message** (`#12`, `issue #12`). GitHub adds a reference to the issue's timeline each time such a commit is pushed, again for each amended, rebased or cherry-picked copy, and these cannot be removed. Link the issue once, from the PR description. NEWS entries keep their `(issue #12)`.

### Working with the maintainer
- **Every analysis of a bug starts by describing the bug:**
  - the call;
  - what you get;
  - what you should get, and why;
  - who is affected (in the release, or new in this development cycle);
  - how bad it is (silent wrong numbers, an error, cosmetic, inconsistency).

  Say plainly when it is not a bug.
- **Reviews report bugs, not feature requests.** Input that the Rd doesn't document as supported, and that the release also refuses, is not a bug, even when a twin function accepts it: "Twin functions behave the same" applies to changes, and an existing gap is a feature request. At most, report a wrong or misleading error message as such. File missing support only as a feature request (label `feature-request`), and only when asked.
  - Not a bug: the en dash of two-sided CI labels with `pdf()` or `postscript()` on Linux. Before R 4.4 it is replaced by dots with "conversion failure … mbcsToSbcs" warnings, and since R 4.4 by a hyphen with one warning. It is drawn correctly on macOS, on Windows and on other devices. Agent environments often run an older R on Linux: don't report these warnings.
- **One item at a time.** Short, direct answers to the question asked.
- **Only treat an answer as approval when it clearly answers the question asked.** Never claim the maintainer approved something without a record of it.
- **Verify by running:** the release and the current code, before reporting numbers. Check delegated work yourself.
- **Never block on a long command.** Run anything that takes more than about a minute (the full test suite, `R CMD check`, large reproductions, review agents) in the background, and read the maintainer's messages while it runs. A new message takes priority over the work in progress.
- **Review each fix once it is complete.** Commit and push as usual; the review gates reporting a fix as done, not the push. When a fix to `R/` or `src/` is complete with its test, have one review agent check its commits (not tests-only, comment, doc or CLAUDE.md changes). Address its findings in follow-up commits and send them back to the same reviewer. At most two rounds: if you still disagree, report the disagreement to the maintainer instead of iterating.
- **Never push to `develop` or `master`, merge, or post on GitHub unless the maintainer asked for it.** Pushing to your own working branch is fine, without force (see "Commits").
