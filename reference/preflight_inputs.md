# Check the required user inputs of all components

For every component, the inputs declared in `requires_data` and
`requires_assumptions` are looked up in the arguments of the component
and in the central data and assumptions. All missing inputs are reported
together in a single error, so that users can supply them at once.

## Usage

``` r
preflight_inputs(components, md)
```
