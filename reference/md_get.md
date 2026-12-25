# Get a modeldata variable and resolve it if necessary

Inside a component, use `md_get()` to access all modeldata variables
that the component does not compute itself, regardless of whether they
are provided by another model component or are derived variables (see
[`modeldata_derivations()`](https://adrian-lison.github.io/EpiSewer/reference/modeldata_derivations.md)).
`md_get()` proceeds as follows:

- If the variable is already present in the modeldata, it is returned.

- Otherwise, if a derivation is registered for the variable, the
  derivation is resolved recursively and its results are stored in the
  modeldata, so that each derived variable is computed at most once.
  Circular dependencies are reported together with the full chain of
  derivations.

- Otherwise, `default` is returned if supplied. If not, an error is
  thrown, which typically means that the component providing the
  variable is missing from the model.

`md_get_metainfo()` is a shortcut for variables in `.metainfo`, i.e.
`md_get_metainfo("length_I")` is equivalent to
`md_get(".metainfo$length_I")`.

## Usage

``` r
md_get(path, ..., default, modeldata = md_caller_modeldata(parent.frame()))

md_get_metainfo(
  name,
  ...,
  default,
  modeldata = md_caller_modeldata(parent.frame())
)
```

## Arguments

- path:

  A `$`-separated variable path, e.g. `"T"` or `".metainfo$length_I"`.

- ...:

  Not used. This forces `default` and `modeldata` to be passed by name,
  so that a modeldata passed by position cannot be mistaken for a
  default.

- default:

  Value returned if the variable is neither present nor derivable. If
  `default` is missing, this raises an error.

- modeldata:

  Modeldata environment. If omitted, it is looked up in the calling
  environment (see
  [`md_caller_modeldata()`](https://adrian-lison.github.io/EpiSewer/reference/md_caller_modeldata.md)).

- name:

  Name of the metainfo variable, e.g. `"length_I"`.

## Value

The value of the variable.
