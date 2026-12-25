# Stage or retrieve intermediate inputs between components

The staging area (`.staging`) holds intermediate objects that one
component passes on to another. Since these objects are not needed for
model fitting, the staging area is dropped after compilation. For
example, the concentrations component stages the raw measurements, which
are later used by
[`load_per_case_calibrate()`](https://adrian-lison.github.io/EpiSewer/reference/load_per_case_calibrate.md).

- `md_set_staging("measurements", x)` stages `x` under the name
  `measurements`.

- `md_get_staging("measurements")` retrieves it. Use `default = NULL` if
  the component that stages the object is optional.

## Usage

``` r
md_set_staging(
  name,
  value,
  ...,
  modeldata = md_caller_modeldata(parent.frame())
)

md_get_staging(
  name,
  ...,
  default,
  modeldata = md_caller_modeldata(parent.frame())
)
```

## Arguments

- name:

  Name of the staged object.

- value:

  The object to stage.

- ...:

  Not used. This forces `default` and `modeldata` to be passed by name,
  so that a modeldata passed by position cannot be mistaken for a
  default.

- modeldata:

  Modeldata environment. If omitted, it is looked up in the calling
  environment (see
  [`md_caller_modeldata()`](https://adrian-lison.github.io/EpiSewer/reference/md_caller_modeldata.md)).

- default:

  Value returned if the variable is neither present nor derivable. If
  `default` is missing, this raises an error.

## Value

`md_set_staging()` returns the modeldata invisibly, and
`md_get_staging()` returns the staged object.
