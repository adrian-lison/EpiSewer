## EpiSewer development environment (sbx)

R, CmdStan and all package dependencies live in the conda env `/opt/episewer-env`, which is already on `PATH`. `CMDSTAN` is set. Do not use `conda activate`, and do not create a new environment.

- Before starting new work, run `git fetch host` and create a local branch with a suitable name from `host/develop`: `git switch --no-track -c <name> host/develop`. Commit your work to that branch in the local clone.
- If the user asks for a **hotfix**, use `main` as the reference instead of `develop`: `git switch --no-track -c hotfix/<name> host/main`.
  - Always use the prefix `hotfix/`, because the final check and `lint-changed` use it to select `host/main` as the base.
  - Keep the change minimal, and do not merge or cherry-pick anything from `develop`.
  - If package code changed, set the new version as the last step: add the fix to `NEWS.md` under `# EpiSewer (development version)`, then run `Rscript .github/scripts/release.R bump patch` and commit. This only works once 0.1.0 has been released. Before that, `main` has neither the script nor `NEWS.md`: ask the user how to handle the version.
  - When you hand back the work, remind the user to merge the PR into `main` with a merge commit, run the workflow "Publish release" on `main`, and merge the PR it opens into `develop` with a merge commit (no squash or cherry-pick), so that `develop` gets the fix and its `NEWS.md` entry gets the right PR number. If package code did not change, there is no release, and `main` is merged back into `develop` directly.
- Never change the version on feature branches. Releases are described in `CONTRIBUTING.md`.
- Never push, to `host` or `origin`. `host` is a read-only mount, and the user fetches your branches from the clone.
- Keep commit messages short and to the point. Focus on what the change does, not which issue it addresses. Don't reference issue numbers in commit messages.

**Language**
- When writing or reviewing documentation (roxygen, vignettes, README), inline comments, and test descriptions and comments, follow the language guide (`.devenv/sbx/language-guide.md`):

@language-guide.md

**Running code and tests**
- Load the package: `Rscript -e 'devtools::load_all()'`.
- Run all tests: `Rscript -e 'devtools::test()'`. For one file, use `devtools::test(filter = "fit_default")`.
- `tests/testthat/setup_fit.R` runs `sewer_compile(model = "main")`. The first run compiles the Stan model, which takes about 1–2 minutes, and caches the executable at `inst/stan/EpiSewer_main`.
- `test-docker-backend.R` skips itself, because there is no `episewer` docker image here.
- Package check: `Rscript -e 'devtools::check(document = FALSE, vignettes = FALSE)'`.
- When asked for a final (full) check, use the `final-check` skill (`/final-check`).
- Documentation: `Rscript -e 'devtools::document()'`, after editing roxygen comments.

**Stan models (`inst/stan/`)**
- Fast syntax and type check, with no C++ compile: `$CMDSTAN/bin/stanc --include-paths=inst/stan inst/stan/EpiSewer_main.stan --o=/tmp/check.hpp`.
- After changing `.stan` files:
  - Recompile with `Rscript -e 'devtools::load_all(); sewer_compile(force_recompile = TRUE)'`.
  - Refresh the metadata with `Rscript docker/prepare_docker.R`, which updates `stan_digest.txt` and the `scalar_*_vars.txt` files.
- Never commit compiled executables, such as `inst/stan/EpiSewer_main`.

**Linting and style**
- After editing an R file, run `Rscript -e 'lintr::lint("R/<file>.R")'` and `Rscript -e 'styler::style_file("R/<file>.R")'`.
- Fix the lints you introduced. Do not restyle files you did not touch.
- All changed files at once (since the branch split off `develop`, or `main` for `hotfix/` branches, plus uncommitted work): `.claude/skills/final-check/lint-changed`. Add `--dry` to only report what styler would change.
- Repo-wide: `lintr::lint_package()`. It uses the repo `.lintr` config.

**pkgdown site (README and vignettes in the browser)**
- To build the full site and serve it, run `episewer-site`. It takes about 40 s. Output goes to `docs/`, which is gitignored, and it is served on sandbox port 8000.
- If only the README or home page changed, run `Rscript -e 'pkgdown::build_home()'` and then `episewer-site --no-build`. For vignette changes, rerun `episewer-site` or `episewer-site --article <name>`. Plain `pkgdown::build_article()` fails, because the vignettes need the package to be installed.
- To show the user only one vignette, run `episewer-site --article <name>`, where `<name>` is the `.Rmd` file name without its extension, e.g. `detailed-example`.
  - It takes about 10–15 s.
  - It builds just that vignette into a separate folder and serves only it, and `/` redirects to it. Other pages are not exposed.
  - Give the user the URL it prints.
- Stop the server with `episewer-site --stop`.

**Temporary ("local") vignettes vs. official vignettes**
- If the user asks for a *temporary* or *local* vignette, they want it only to inspect your work visually.
  - Create it as `vignettes/local/<name>.Rmd`, following the YAML header and setup chunk of the existing vignettes.
  - Build and expose it on its own with `episewer-site --article <name>`, and give the user the printed URL.
- Temporary vignettes are **never committed by default.**
  - `vignettes/local/` is gitignored and `.Rbuildignore`d. Never `git add -f` it.
  - Do not link to it from official docs.
  - Do not list it in `_pkgdown.yml`. The `internal` section with `starts_with("local/")` already covers it and must stay.
  - When the user asks you to commit, commit everything else as usual and mention that the temporary vignette was left uncommitted.
- Only when the user explicitly says to make a temporary vignette *official* or *public*:
  1. Move it with `mv vignettes/local/<name>.Rmd vignettes/<name>.Rmd`, along with any figures or files it uses. Fix relative paths if needed.
  2. Add `<name>` to a suitable section under `articles:` in `_pkgdown.yml`. If no section obviously fits, ask which one.
  3. Rebuild the full site with `episewer-site` to check that it renders and appears in the navbar.
  4. Commit the vignette and the `_pkgdown.yml` change.
- Site builds write plot files into `vignettes/figures/`, because the vignettes set `fig.path = "figures/..."`. Do not commit new or changed files there unless the user asked to re-render the vignettes; restore or delete them before committing.
- Edit only `README.Rmd`. Never commit rendered output (`README.md` or the `README-*` plots in `man/figures/`).
  - A site preview may still need a local render: `Rscript -e 'rmarkdown::render("README.Rmd", output_format = "github_document"); unlink("README.html")'`. Afterwards, restore the output with `git restore README.md man/figures` and delete any new untracked files in `man/figures/`.
- You cannot publish ports yourself. If the user cannot reach the site, tell them to run `sbx port publish <sandbox> 8000:8000` on the host and open http://localhost:8000.

**Dependencies**
- `episewer-check-deps` checks that every DESCRIPTION dependency is installed. Add `--install` to fetch missing ones from CRAN.
- If you add a dependency, also add it to `.devenv/env.yml` as `r-<name>`, so the dev environments stay in sync.
