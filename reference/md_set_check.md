# Register or retrieve a modeldata check

Checks are functions that
[`modeldata_compile()`](https://adrian-lison.github.io/EpiSewer/reference/modeldata_compile.md)
runs at the very end, after all components and derivations, as
`check(md, data, assumptions)`. Here, `md` is the compiled modeldata
environment, and `data` and `assumptions` are the central inputs from
[`sewer_data()`](https://adrian-lison.github.io/EpiSewer/reference/sewer_data.md)
and
[`sewer_assumptions()`](https://adrian-lison.github.io/EpiSewer/reference/sewer_assumptions.md).
A check should throw an error or inform the user, and its return value
is ignored.

- `md_set_check("check_replicate_ids", function(md, ...) {...})`
  registers a check and replaces any existing check of the same name.

- `md_get_check("check_replicate_ids")` retrieves it.

## Usage

``` r
md_set_check(name, check, ..., modeldata = md_caller_modeldata(parent.frame()))

md_get_check(
  name,
  ...,
  default,
  modeldata = md_caller_modeldata(parent.frame())
)
```

## Arguments

- name:

  Name of the check.

- check:

  The check function, with signature `function(md, data, assumptions)`
  or `function(md, ...)`.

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

`md_set_check()` returns the modeldata invisibly, and `md_get_check()`
returns the check function.

## Details

Because checks receive the modeldata under the name `md`, modeldata
accessors such as
[`md_get()`](https://adrian-lison.github.io/EpiSewer/reference/md_get.md)
must be given `modeldata = md` explicitly inside a check. Note that
setters should not be used in checks, as changes made at this stage are
not carried over to the compiled modeldata.
