# Contributing

## Project organization

### R files

R code files have one of three prefixes:

- `model_`: Code for a modeling module
- `sewer_`: Model-specific functions and information
- `utils_`: General utility code, not specific to the modeling

## Versions and releases

Features are merged into `develop`, and `main` only receives releases
and hotfixes. Every PR into `main` that changes package code comes with
a new version, so that a version number identifies exactly one state of
the code. PRs that only change documentation or CI do not need a new
version.

On `develop`, the version has a fourth component (e.g. `0.1.0.9000`),
which marks unreleased code. Feature PRs do not change the version, but
add their user-facing changes to `NEWS.md` under
`# EpiSewer (development version)`.

Until version 1.0.0, we use the following convention:

- **Patch** (0.1.1): bug fixes only
- **Minor** (0.2.0): new features or breaking changes. Breaking changes
  are listed first in `NEWS.md`.

### Making a release

1.  Run the workflow “Prepare release” on `develop` and select `patch`,
    `minor` or `major`. It sets the version on a new branch
    `release/vX.Y.Z`, builds a new Docker image if the Stan model or the
    Docker files have changed, and opens a PR into `main` with the
    entries from `NEWS.md`.
2.  Review the PR and merge it with a merge commit (no squash or
    rebase), so that the branches do not diverge. **This publishes the
    release**: the workflow “Publish release” starts automatically, tags
    `main`, creates the GitHub release, and updates the image on Docker
    Hub.
3.  “Publish release” also opens a PR into `develop` that merges `main`
    back and sets the next development version. Merge this PR with a
    merge commit as well, and before any other PR into `develop`.
    Otherwise, new entries in `NEWS.md` can end up under the released
    version.

If a feature branch was started before the release, please check after
merging `develop` into it that its `NEWS.md` entries are still under the
development version.

### Making a hotfix

1.  Create a branch `hotfix/<name>` from `main`, fix the bug, and
    describe the fix in `NEWS.md` under a new top heading
    `# EpiSewer (development version)`.
2.  Run `Rscript .github/scripts/release.R bump patch` and commit the
    changes.
3.  Open a PR into `main`. The check `check-version` fails if package
    files have changed without a new version. If the check
    `check-docker` fails, run the workflow “Publish docker backend” on
    the hotfix branch, which builds a new image and commits its digest
    to the branch.
4.  Continue with step 2 of a normal release.

### Merging `main` back manually

If a hotfix conflicts with changes on `develop`, “Publish release” still
creates the release, but cannot open the PR into `develop`. In this
case, merge `main` on a new branch from `develop`:

``` bash
git fetch origin
git switch --no-track -c start-dev/vX.Y.Z.9000 origin/develop
git merge --no-ff --no-commit origin/main
Rscript .github/scripts/release.R start-dev origin/main
```

The script sets the development version and resolves the conflicts
between the version sections in `NEWS.md` and the “What has changed”
vignette. Other conflicts remain marked in the files and are listed by
the script or by `git status`. Resolve them by hand (without running the
script again, as this would overwrite your changes), commit the merge,
and open a PR into `develop`.

## Model components and modeldata

### Model components

Each part of the EpiSewer model (e.g. the outliers, the Rt model, or the
noise model of the measurements) is specified by a model component.
Users choose a component by calling one of its helper functions (e.g.
[`outliers_estimate()`](https://adrian-lison.github.io/EpiSewer/reference/outliers_estimate.md))
and passing the result to the corresponding module function
(e.g. [`model_sampling()`](https://adrian-lison.github.io/EpiSewer/reference/model_sampling.md)),
which is in turn passed to
[`EpiSewer()`](https://adrian-lison.github.io/EpiSewer/reference/EpiSewer.md).

Every helper function returns a
[`model_component()`](https://adrian-lison.github.io/EpiSewer/reference/model_component.md),
as in the following example:

``` r

outliers_estimate <- function(gev_prior_mu = 0, gev_prior_sigma = 2e-8,
                              gev_prior_xi = 4) {
  model_component("outliers_estimate", "outliers", {
    md_set("outliers", TRUE)
    md_set_prior(
      "epsilon", dist = "gev", mu = gev_prior_mu,
      sigma = gev_prior_sigma, xi = gev_prior_xi
    )
    md_set_init("epsilon", rep(1e-4, md_get("T")))

    return(modeldata)
  })
}
```

The first two arguments of
[`model_component()`](https://adrian-lison.github.io/EpiSewer/reference/model_component.md)
are the name of the helper function and the slot that the component
fills (see
[`all_components()`](https://adrian-lison.github.io/EpiSewer/reference/all_components.md)).
The third argument is the body of the component, an expression that adds
the component’s variables to the modeldata and must end with
`return(modeldata)`. Within the body, you can use all arguments of the
helper function by name.
[`model_component()`](https://adrian-lison.github.io/EpiSewer/reference/model_component.md)
captures these arguments, together with any local variables computed in
the helper before
[`model_component()`](https://adrian-lison.github.io/EpiSewer/reference/model_component.md)
is called.

When the helper function is called, the body is only stored in the
component.
[`EpiSewer()`](https://adrian-lison.github.io/EpiSewer/reference/EpiSewer.md)
later collects all components and compiles them into the modeldata via
[`modeldata_compile()`](https://adrian-lison.github.io/EpiSewer/reference/modeldata_compile.md).
During compilation, the arguments of all components are first published
to the spec tree, which allows components to read each other’s arguments
via
[`md_spec()`](https://adrian-lison.github.io/EpiSewer/reference/md_spec.md).
The component bodies are then executed in the fixed order given by
[`component_slot_order()`](https://adrian-lison.github.io/EpiSewer/reference/component_slot_order.md).
If your component reads variables from another component, make sure that
the other component comes earlier in this order.

If a component needs user data or assumptions, declare them via the
`requires_data` and `requires_assumptions` arguments of
[`model_component()`](https://adrian-lison.github.io/EpiSewer/reference/model_component.md).
Missing inputs of all components are then reported to the user in a
single error before any component is executed. For example,
[`residence_dist_assume()`](https://adrian-lison.github.io/EpiSewer/reference/residence_dist_assume.md)
declares `requires_assumptions = "residence_dist"` and retrieves the
assumption in its body via
`md_get_assumptions("residence_dist", "residence_dist")`.

### Reading and writing modeldata

Within a component body, please use the following functions to write to
the modeldata and to read variables from other components. This keeps
the dependencies between components explicit and allows derived
variables to be computed on demand.

- `md_get("T")`: get a variable provided by another component or a
  derived variable. If the variable is derived (see
  [`modeldata_derivations()`](https://adrian-lison.github.io/EpiSewer/reference/modeldata_derivations.md))
  and not yet available, it is computed on demand. Use `default = NULL`
  if the variable is optional, for example because the component
  providing it may be missing.
- `md_set("outliers", TRUE)`: set a Stan data variable.
- `md_get_metainfo("length_I")` and `md_set_metainfo("length_I", 20)`:
  get and set variables in the metainfo, which contains information
  about the model that is not passed to Stan.
- `md_set_prior("epsilon", dist = "gev", mu = 0, sigma = 1, xi = 4)` and
  `md_get_prior("epsilon")`: set and get priors.
  [`md_set_prior()`](https://adrian-lison.github.io/EpiSewer/reference/md_set.md)
  also supports alternative parameterizations, for example normal priors
  defined via quantiles, and vectorized priors for parameters with
  several components (see
  [`set_prior()`](https://adrian-lison.github.io/EpiSewer/reference/set_prior.md)).
  Priors are stored in the `.priors` section of the modeldata and
  translated into the Stan data variable `epsilon_prior` when the job is
  created. Since Stan reads the prior parameters by position, please
  give them in the order expected by the Stan model.
- `md_set_prior_none("eta")`: mark the prior of a parameter that is not
  used in the current model specification. Use the `placeholder`
  argument if the Stan model declares the prior with a fixed length.
- `md_set_init("epsilon", 0)` and `md_get_init("epsilon")`: set and get
  the init values of model parameters.
- `md_set_init_none("epsilon")`: mark a parameter that is not sampled in
  the current model specification, e.g. because it is not used or fixed
  by its prior. As for priors, use the `placeholder` argument if the
  Stan model declares the parameter with a minimum size.
- `md_get_data("concentrations", "measurements")` and
  `md_get_assumptions("residence_dist", "residence_dist")`: get user
  inputs that can be supplied either directly to the helper function or
  centrally via
  [`sewer_data()`](https://adrian-lison.github.io/EpiSewer/reference/sewer_data.md)
  and
  [`sewer_assumptions()`](https://adrian-lison.github.io/EpiSewer/reference/sewer_assumptions.md).
  The first argument is the slot of the component and the second the
  name of the input.
- [`md_set_staging()`](https://adrian-lison.github.io/EpiSewer/reference/md_set_staging.md)
  and
  [`md_get_staging()`](https://adrian-lison.github.io/EpiSewer/reference/md_set_staging.md):
  pass intermediate objects from one component to another (e.g. the raw
  measurements), which are dropped after compilation.
- [`md_set_check()`](https://adrian-lison.github.io/EpiSewer/reference/md_set_check.md)
  and
  [`md_get_check()`](https://adrian-lison.github.io/EpiSewer/reference/md_set_check.md):
  register checks that are run at the end of compilation, once all
  variables are available.

Inside a component body, you do not need to pass the modeldata to these
functions, as they find it in the calling environment. This also works
in internal helper functions, as long as their modeldata argument is
called `modeldata`. In all other cases (e.g. in derivations and checks,
which receive the modeldata as `md`), pass it explicitly by name, for
example `md_get("T", modeldata = md)`.

Variables that depend on the results of several components (e.g. the
length of the modeled time series) are computed by derivations, which
are registered in
[`modeldata_derivations()`](https://adrian-lison.github.io/EpiSewer/reference/modeldata_derivations.md)
in `sewer_derivations.R`. If you add such a variable, please register a
derivation for it, so that the variable is available regardless of which
components the user chooses.

### Testing

The tests in `test-model_configs.R` build the job for each configuration
of a battery (see `helper-model_configs.R`) and check that the job
provides all data and inits declared in the Stan model, and that the
dimensions of the modeled time series are consistent. If you add a new
model component, please add a configuration that uses it to the battery.

The tests in `test-model_<module>.R` check the modeldata set by the
individual components, for example the model switches and the values
that follow directly from the arguments of a helper. The helpers
`build_example_job()` and `build_config_job()` build a job for the
example data without fitting, which makes these tests fast.
