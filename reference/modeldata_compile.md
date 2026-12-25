# Compile model components into a modeldata object

This function first publishes the arguments of all components and the
central inputs to the spec tree, and checks whether all required user
inputs are available. It then executes the component bodies in the order
given by
[`component_slot_order()`](https://adrian-lison.github.io/EpiSewer/reference/component_slot_order.md),
resolves the remaining derivations, inserts defaults for optional Stan
variables, and finally runs the registered checks.

## Usage

``` r
modeldata_compile(components, data = list(), assumptions = list())
```

## Arguments

- components:

  A list of `model_component` objects and module bundles. Slots may be
  missing, which allows partial compilation (e.g. in tests), but each
  slot may only be specified once.

- data:

  Central observation data, as provided by
  [`sewer_data()`](https://adrian-lison.github.io/EpiSewer/reference/sewer_data.md).

- assumptions:

  Central assumptions, as provided by
  [`sewer_assumptions()`](https://adrian-lison.github.io/EpiSewer/reference/sewer_assumptions.md).

## Value

A `modeldata` object (plain list) with the Stan data variables at the
top level, together with `.init`, `.metainfo`, `.checks`, `.str` and a
trimmed `.spec`.
