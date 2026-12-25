# The execution order of component slots

Model components are executed in this fixed order, which is the only
place where an execution order is defined. Each slot comes after the
slots whose results its component bodies read (see the comments next to
each entry). Derived variables are resolved on demand via
[`md_get()`](https://adrian-lison.github.io/EpiSewer/reference/md_get.md)
and therefore do not affect the order.

## Usage

``` r
component_slot_order()
```
