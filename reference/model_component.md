# Create a model component object

A `model_component` bundles the specification of one model component,
consisting of the name of the public helper function, the component slot
it fills, the arguments captured from the helper function, the user
inputs it requires, and a function that applies the component to the
modeldata. Components do nothing until they are executed by
[`modeldata_compile()`](https://adrian-lison.github.io/EpiSewer/reference/modeldata_compile.md),
which runs them in a fixed slot order (see
[`component_slot_order()`](https://adrian-lison.github.io/EpiSewer/reference/component_slot_order.md)).

## Usage

``` r
model_component(
  name,
  slot,
  .e,
  args = as.list(parent.frame()),
  requires_data = character(0),
  requires_assumptions = character(0)
)
```

## Arguments

- name:

  Name of the public helper function that created this component (e.g.
  `"noise_estimate_dPCR"`). It is used to attribute errors and in the
  model structure summary.

- slot:

  The component slot this component fills. Must be one of
  [`all_components()`](https://adrian-lison.github.io/EpiSewer/reference/all_components.md).

- .e:

  An expression that defines the component by modifying the modeldata,
  typically via
  [`md_set()`](https://adrian-lison.github.io/EpiSewer/reference/md_set.md)
  and friends. The expression can use all captured arguments by name and
  must end with (or explicitly return) `modeldata`.

- args:

  Arguments captured for the component. By default, these are all
  variables in the frame of the calling helper function, i.e. its
  arguments and any local variables computed before `model_component()`
  is called. The arguments are published to the spec tree
  (`modeldata$.spec[[slot]]`) before any component body is executed.

- requires_data:

  Character vector of data inputs that the component needs, which are
  checked before any component is executed. Alternatives can be
  expressed as `"a|b"`. For requirements that depend on the model
  specification, you can also supply a `function(spec)` that returns
  such a vector.

- requires_assumptions:

  Like `requires_data`, but for assumptions.

## Value

An object of class `model_component`.
