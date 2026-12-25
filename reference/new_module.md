# Create a module bundle of model components

Create a module bundle of model components

## Usage

``` r
new_module(module, components)
```

## Arguments

- module:

  Name of the module (e.g. "measurements").

- components:

  Named list of `model_component` objects, keyed by slot.

## Value

The component list, classed as `EpiSewer_module`, with the module name
attached as an attribute.
