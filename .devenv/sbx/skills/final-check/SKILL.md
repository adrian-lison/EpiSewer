---
name: final-check
description: Final full check of the current branch before it is handed back. Styles and lints the R files changed since the branch split off develop (plus uncommitted work), checks that generated docs and Stan metadata are up to date, then runs R CMD build and R CMD check on the tarball and builds the full pkgdown site. Commits its own fixes as a separate commit if the tree was clean, and reports all failures, warnings and notes. Use when the user asks for a final check or a final full check.
argument-hint: "[lint-only] [--base REF]"
---

# Final check

Run the steps below in order, from the repo root. Arguments: `$ARGUMENTS`

- If the arguments contain `lint-only`, run only steps 0, 1 and 5 (with the same commit rules), then report.
- If they contain `--base REF`, pass it to `lint-changed` and use REF as the base in step 2.

## 0. Record the starting state

Run `git status --porcelain` and note whether the working tree is **clean** (no output). This decides in step 5 whether the check's own changes get committed. Uncommitted or untracked work from before the check makes the tree not clean.

## 1. Style and lint the changed files

```bash
.claude/skills/final-check/lint-changed
```

- It collects the `.R`, `.Rmd`, `.qmd` and `.Rprofile` files changed since the merge base with `host/develop` (falling back to `develop`, then `origin/develop`), plus uncommitted and untracked files. It restyles them in place with styler and lints them with lintr, using the repo's `.lintr`.
- Fix every reported lint by editing the code, then rerun the script until it reports no lints. The lint job in CI fails on any lint, so pre-existing lints in changed files need fixing too.
- Do not silence lints with `# nolint` or by changing `.lintr`, unless a lint cannot reasonably be fixed. Then ask the user first.
- Only the changed files are touched. Do not restyle or lint-fix other files.

## 2. Generated files are up to date

- Documentation: run `Rscript -e 'devtools::document()'`. If `man/` or `NAMESPACE` changes, the docs were stale. Keep the changes and mention them.
- README: if `README.Rmd` changed since the base (`git diff --name-only <merge-base> -- README.Rmd`), render it only to check that it works: `Rscript -e 'rmarkdown::render("README.Rmd", output_format = "github_document"); unlink("README.html")'`. Then discard the rendered output with `git restore README.md man/figures`, and delete any new untracked files in `man/figures/`. The rendered README is never committed.
- Stan: if anything under `inst/stan/` changed since the base, run the fast syntax check `$CMDSTAN/bin/stanc --include-paths=inst/stan inst/stan/EpiSewer_main.stan --o=/tmp/check.hpp`, then `Rscript docker/prepare_docker.R`. If `stan_digest.txt` or the `scalar_*_vars.txt` files change, the metadata was stale.

## 3. R CMD build and R CMD check

Build and check in a temporary directory, so no tarball or `.Rcheck` folder lands in the repo:

```bash
repo="$PWD"; tmp="$(mktemp -d)"
cd "$tmp" && R CMD build "$repo" && R CMD check --no-manual EpiSewer_*.tar.gz
```

- This includes the tests and vignettes. The tests compile the Stan model, so the check takes several minutes: use a long timeout or run it in the background.
- `--no-manual` skips the PDF manual, which needs LaTeX. Drop it when `pdflatex` is available.
- Afterwards, read `$tmp/EpiSewer.Rcheck/00check.log`. On failures, also read `00install.out` and `tests/testthat.Rout.fail` there.

## 4. Full pkgdown site

```bash
Rscript -e 'pkgdown::build_site_github_pages(install = TRUE)'
```

- Output goes to `docs/`, which is gitignored.
- The build writes plot files into `vignettes/figures/`. Unless the user asked to re-render the vignettes, restore changed files there with `git restore vignettes/figures` and delete new untracked ones, so they do not end up in a commit.

## 5. Commit the check's changes

Decide by the state recorded in step 0:

- **Clean at the start, and the check changed files:** commit them as one separate commit.
  1. Stage everything except plot files and temporary vignettes: `git add -A -- . ':!vignettes/figures' ':!vignettes/local'`.
  2. Review `git diff --cached --stat`. Unstage anything that is not a result of the check, such as build outputs or compiled executables.
  3. Commit with the subject `Style, lint and regenerate docs (final check)`. In the body, list briefly what was done, such as restyled files, lint fixes and regenerated `man/` pages. Do not add AI attribution lines.
  4. Commit even if step 3 or 4 failed: their failures are not caused by these fixes. Report the failures clearly.
- **Clean at the start, and the check changed nothing:** do not commit.
- **Not clean at the start:** do not commit. Styler also restyled the earlier uncommitted work, so the check's changes cannot be separated from it. Report what the check changed and let the user decide.

In every case:

- Never push.
- Never amend, squash or rebase existing commits.
- Never commit `vignettes/figures/` or `vignettes/local/`.

## 6. Report

Give a short summary with one line per step:

- Step 1: files restyled, lints fixed (count and kind), any lints left.
- Step 2: whether docs, README or Stan metadata were stale, and which files changed.
- Step 3: the final `Status:` line of `00check.log`, and every ERROR, WARNING and NOTE with its text.
- Step 4: whether the site built, and any warnings.
- Step 5: the commit hash and subject, or why nothing was committed.

End with `git status --short`, so any changes left uncommitted are visible.
