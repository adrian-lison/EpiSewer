# Read a component argument from the spec tree

The spec tree (`md$.spec`) contains the arguments of all model
components, which are published before any component body is executed.
You can therefore use `md_spec()` to read an argument of another
component (e.g. the `observation_type` of the concentrations component),
also from within a derivation.

## Usage

``` r
md_spec(md, slot, name, default)
```

## Arguments

- md:

  Modeldata environment.

- slot:

  The component slot to read from (e.g. `"noise"`).

- name:

  The argument name. If missing, the whole specification of the slot is
  returned, including the name of the helper function in `.helper`.

- default:

  Value returned when the slot or argument is absent, which is also the
  case when the helper chosen for the slot does not have this argument.
  If `default` is missing, an absent argument raises an error.
