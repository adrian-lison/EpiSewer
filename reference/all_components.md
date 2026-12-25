# Names of all model component slots

Returns the names of the slots that model components can fill (see
[`model_component()`](https://adrian-lison.github.io/EpiSewer/reference/model_component.md)).
The order in which the slots are executed during compilation is given by
[`component_slot_order()`](https://adrian-lison.github.io/EpiSewer/reference/component_slot_order.md).

## Usage

``` r
all_components()
```

## Value

A character vector with the slot names.
