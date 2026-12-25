# Resolve all remaining satisfiable derivations

This step runs after all component bodies. It resolves every registered
derivation whose requirements can be (recursively) satisfied, so that
the derived metainfo is complete even if no component requested it.
Derivations with unsatisfiable requirements are skipped silently, which
is needed for partial compilation.

## Usage

``` r
settle_derivations(md)
```
