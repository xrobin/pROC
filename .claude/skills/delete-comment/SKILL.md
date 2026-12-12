---
name: delete-comment
description: Clean up code comments in one pROC source file (R/*.R or src/*.cpp) by sorting each comment into tautology, stale, excuse or decision record, deleting the first two and reporting the others. Use when asked to clean up, prune or delete comments in pROC.
---

# Delete comments

Adapted from Matt Pocock's comment-cleanup prompt (20 Nov 2026). Comments are
not checked by anything, so they drift, and agents trust them as much as the
code. Keep only the comments that tell a reader something the code cannot.

Work on **one file per run** (the argument, e.g. `R/roc.R`). Never touch
generated files (`R/RcppExports.R`, `src/RcppExports.cpp`) or the license
header.

## 1. Sort every comment

Read the whole file first. Put each comment (full-line and inline) in one
category:

| Category | Test | Action |
|---|---|---|
| **Tautology** | Says what the next line, a function/variable name or an error message already says. Section headers like `# Check arguments`, `# compute AUC`. Inline argument descriptions that the `.Rd` file already documents. | Delete |
| **Stale** | No longer true of the code (wrong name, describes removed behaviour, half of what the code now does, garbled). | Delete |
| **Excuse** | Admits a hack, TODO, FIXME or workaround that should be fixed in the code. | Keep, and list it in the report for the maintainer. Do not file a GitHub issue. |
| **Decision record** | Says *why*: a non-obvious constraint, an R quirk (`# dropped by [`), a reason for an evaluation trick, a statistical source (P7), a link to another function that depends on this one. | Keep as is. If it is about the design as a whole rather than this spot, propose moving it to the "Architecture" section of CLAUDE.md. |

When in doubt between tautology and decision record, keep it: the cost of a
lost "why" (agents breaking a workaround) is higher than the cost of a
redundant line.

## 2. Edit

- Delete only comments; never change code in the same pass, except to rejoin
  lines a deleted comment had split (e.g. `}` / `# header` / `else if` becomes
  `} else if`), so the file stays in styler's tidyverse style.
- Don't leave double blank lines or trailing spaces where a comment was.

## 3. Verify

- `Rscript -e 'invisible(parse("R/<file>.R"))'` (or recompile for C++).
- Run the tests that cover the file: `Rscript -e 'devtools::test(filter = "<name>")'`.
- `git diff --stat` must show only deletions (plus any rejoined lines).

## 4. Report

Give the maintainer a short table: count per category, the excuses kept (with
line numbers), any decision records proposed for CLAUDE.md, and the test
result. Commit (subject line only) on the working branch only when asked.
