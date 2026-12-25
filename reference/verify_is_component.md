# Verify that an argument is a model component for the right slot

The module functions use this to throw an informative error when the
user supplies something other than the result of a suitable component
helper.

## Usage

``` r
verify_is_component(component, arg_name)
```

## Arguments

- component:

  The object to check.

- arg_name:

  Name of the module function argument (equal to the slot).
