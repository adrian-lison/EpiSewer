---
name: final-check
description: Final full check of the current branch before it is handed back. Styles and lints the R files changed since the branch split off develop, or main for hotfix branches (plus uncommitted work), checks that generated docs and Stan metadata are up to date, updates NEWS.md and the "What has changed" vignette, then runs R CMD build and R CMD check on the tarball and builds the full pkgdown site. Commits its own changes separately if the tree was clean, and reports all failures, warnings and notes. Use when the user asks for a final check or a final full check.
argument-hint: "[lint-only] [--base REF]"
---

# Final check

Run the steps below in order, from the repo root. Arguments: `$ARGUMENTS`

- If the arguments contain `lint-only`, run only steps 0, 1 and 6 (with the same commit rules), then report.
- The base is `host/develop`, or `host/main` if the current branch is named `hotfix/...`. `lint-changed` selects it automatically and prints it as `Base:`. Use the same base and merge base in steps 2 and 3.
- If the arguments contain `--base REF`, pass it to `lint-changed` and use REF as the base instead.
- If the user calls the work a hotfix but the branch has no `hotfix/` prefix, use `--base host/main`.

## 0. Record the starting state

Run `git status --porcelain` and note whether the working tree is **clean** (no output). This decides in step 6 whether the check's own changes get committed. Uncommitted or untracked work from before the check makes the tree not clean.

## 1. Style and lint the changed files

```bash
.claude/skills/final-check/lint-changed
```

- It collects the `.R`, `.Rmd`, `.qmd` and `.Rprofile` files changed since the merge base with the base branch (falling back to the local branch, then the one on `origin`), plus uncommitted and untracked files. It restyles them in place with styler and lints them with lintr, using the repo's `.lintr`.
- Fix every reported lint by editing the code, then rerun the script until it reports no lints. The lint job in CI fails on any lint, so pre-existing lints in changed files need fixing too.
- Do not silence lints with `# nolint` or by changing `.lintr`, unless a lint cannot reasonably be fixed. Then ask the user first.
- Only the changed files are touched. Do not restyle or lint-fix other files.

## 2. Generated files are up to date

- Documentation: run `Rscript -e 'devtools::document()'`. If `man/` or `NAMESPACE` changes, the docs were stale. Keep the changes and mention them.
- README: if `README.Rmd` changed since the base (`git diff --name-only <merge-base> -- README.Rmd`), render it only to check that it works: `Rscript -e 'rmarkdown::render("README.Rmd", output_format = "github_document"); unlink("README.html")'`. Then discard the rendered output with `git restore README.md man/figures`, and delete any new untracked files in `man/figures/`. The rendered README is never committed.
- Stan: if anything under `inst/stan/` changed since the base, run the fast syntax check `$CMDSTAN/bin/stanc --include-paths=inst/stan inst/stan/EpiSewer_main.stan --o=/tmp/check.hpp`, then `Rscript docker/prepare_docker.R`. If `stan_digest.txt` or the `scalar_*_vars.txt` files change, the metadata was stale.

## 3. NEWS.md and the "What has changed" vignette

Review all changes since the base (`git log <merge-base>..HEAD`, `git diff <merge-base>`, plus uncommitted work) and check whether `NEWS.md` and `vignettes/what-has-changed.Rmd` cover them. Add what is missing and correct entries that the branch has made outdated. If nothing is relevant for users, leave both files unchanged and say so in the report. Follow the language guide (`.devenv/sbx/language-guide.md`).

If one of the two files does not exist at the base of a hotfix, do not create it, because this would conflict with the version on `develop`. Give the proposed entry in the report instead.

To find breaking changes, look at exported functions in particular: removed or renamed functions and arguments, changed defaults, and changed meaning or output. Verify each claim against the code, not only against commit messages.

**`NEWS.md`**

- Add entries under the top heading `# EpiSewer (development version)`. If the top heading is a released version, add a new development version heading above it. On a hotfix branch whose version is already higher than on `host/main`, add them under the heading of this new version instead.
- Use the existing subsections (Breaking changes, Model, Model fitting, User interface and plotting, Bug fixes, Documentation and data), and omit empty ones.
- Be concise. Cover all breaking changes, including those described in the vignette, and other important changes for users, and group related changes into one bullet. Leave out CI, linting, tests, developer tooling, and fixes to features that were never released.
- For bug fixes that affect results, state what was wrong and which results are affected.
- Do not add PR numbers to new entries. The workflow `news-pr-numbers.yaml` adds them after the PR has been merged. Keep existing numbers.
- Write each entry on a single line, and, if possible, avoid rewording entries from earlier PRs that have no number yet. The workflow uses the commit that last changed the line to find the PR.

**`vignettes/what-has-changed.Rmd`**

This vignette shows users how to update their code. Most branches do not need a new entry.

- Include only the really important breaking changes from the user interface perspective. They are listed in `NEWS.md` as well: the vignette explains them in more detail and never replaces the `NEWS.md` entry. Less important breaking changes and all other changes are only listed in `NEWS.md`.
- Order from newest to oldest, both the version sections and the changes within them. Add new entries at the top of `## Development version`, and create that section if it is missing. On a hotfix branch whose version is already higher than on `host/main`, use the section `## Version X.Y.Z` of this new version instead.
- Give each change its own `###` heading that states what is different now, followed by a short explanation of what changed and why.
- If users have to edit their code, show short code examples under "Before:" and "Now:".
- If only a default has changed, do not use "Before:" and "Now:", because this can look like a recommendation to undo the change. Instead, show one code block under "The new default is equivalent to:". Mention how to return to the old setting only in the text, e.g. for cases where comparability with earlier results is important.
- Warn explicitly if existing code still runs but now behaves differently.
- Code is only shown and never executed (`{r, eval = FALSE}`). Run the new "Now:" and default examples once yourself to check that they work.

If the vignette was changed, rerun `lint-changed` from step 1.

## 4. R CMD build and R CMD check

Build and check in a temporary directory, so no tarball or `.Rcheck` folder lands in the repo:

```bash
repo="$PWD"; tmp="$(mktemp -d)"
cd "$tmp" && R CMD build "$repo" && R CMD check --no-manual EpiSewer_*.tar.gz
```

- This includes the tests and vignettes. The tests compile the Stan model, so the check takes several minutes: use a long timeout or run it in the background.
- `--no-manual` skips the PDF manual, which needs LaTeX. Drop it when `pdflatex` is available.
- Afterwards, read `$tmp/EpiSewer.Rcheck/00check.log`. On failures, also read `00install.out` and `tests/testthat.Rout.fail` there.

## 5. Full pkgdown site

```bash
Rscript -e 'pkgdown::build_site_github_pages(install = TRUE)'
```

- Output goes to `docs/`, which is gitignored.
- The build writes plot files into `vignettes/figures/`. Unless the user asked to re-render the vignettes, restore changed files there with `git restore vignettes/figures` and delete new untracked ones, so they do not end up in a commit.

## 6. Commit the check's changes

Decide by the state recorded in step 0:

- **Clean at the start, and the check changed files:** commit them separately from the earlier work, in up to two commits.
  1. If step 3 changed `NEWS.md` or the vignette, commit these files first: `git add NEWS.md vignettes/what-has-changed.Rmd`, with the subject `Update NEWS.md` or `Update NEWS.md and breaking changes vignette`.
  2. Stage everything else except plot files and temporary vignettes: `git add -A -- . ':!vignettes/figures' ':!vignettes/local'`.
  3. Review `git diff --cached --stat`. Unstage anything that is not a result of the check, such as build outputs or compiled executables.
  4. If anything is staged, commit with the subject `Style, lint and regenerate docs (final check)`. In the body, list briefly what was done, such as restyled files, lint fixes and regenerated `man/` pages. Do not add AI attribution lines.
  5. Commit even if step 4 or 5 failed: their failures are not caused by these fixes. Report the failures clearly.
- **Clean at the start, and the check changed nothing:** do not commit.
- **Not clean at the start:** do not commit. Styler also restyled the earlier uncommitted work, so the check's changes cannot be separated from it. Report what the check changed and let the user decide.

In every case:

- Never push.
- Never amend, squash or rebase existing commits.
- Never commit `vignettes/figures/` or `vignettes/local/`.

## 7. Report

Give a short summary with one line per step:

- Step 1: files restyled, lints fixed (count and kind), any lints left.
- Step 2: whether docs, README or Stan metadata were stale, and which files changed.
- Step 3: the entries added or changed in `NEWS.md` and the vignette, so the user can review the wording, or that no update was needed.
- Step 4: the final `Status:` line of `00check.log`, and every ERROR, WARNING and NOTE with its text.
- Step 5: whether the site built, and any warnings.
- Step 6: the hash and subject of each commit, or why nothing was committed.
- The base that was used. For a hotfix, also say whether the version in `DESCRIPTION` is higher than on `host/main`, which is required if package code changed. Remind the user that merging the PR into `main` publishes the release, and to merge the PR that the workflow "Publish release" opens into `develop` with a merge commit.

End with `git status --short`, so any changes left uncommitted are visible.
