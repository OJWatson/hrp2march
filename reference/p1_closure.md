# The model's lookup of the chance of exactly one wild-type strain

Hosts that carry wild-type strains are tracked by their summed number of
deleted strains, so the model needs the chance that exactly one strain
is wild-type given the strain count and that sum. It reads a table built
from a zero-truncated binomial in the wild-type count (exact for one or
two strains) and interpolates it bilinearly. This function is the same
lookup in R, for checking.

## Usage

``` r
p1_closure(n, d, tb = p1_table())
```

## Arguments

- n:

  strain count of the host (counts above the table's maximum are
  capped).

- d:

  mean number of deleted strains among hosts with that count.

- tb:

  the lookup table, from the model's table builder; the default is the
  table the model uses.

## Value

The chance that exactly one strain is wild-type, the same length as `n`.

## Examples

``` r
p1_closure(n = c(1, 2, 5, 20), d = c(0, 0.5, 3, 15))
#> Warning: NaNs produced
#> Warning: NAs introduced by coercion to integer range
#> Warning: NAs introduced by coercion to integer range
#> Warning: NAs introduced by coercion to integer range
#> Warning: NAs introduced by coercion to integer range
#> [1] 1.00000000 0.50000000 0.34500549 0.02163593
```
