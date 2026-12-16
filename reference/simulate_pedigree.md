# Simulate a pedigree

Non-overlapping generations with random mating and nested full- and
half-sib families: each generation, `n_sires` sires are each mated to
`dams_per_sire` dams.

## Usage

``` r
simulate_pedigree(n_gen = 4, n_per_gen = 500, n_sires = 50, dams_per_sire = 2)
```

## Arguments

- n_gen:

  Number of generations after the founders.

- n_per_gen:

  Individuals per generation (founders included).

- n_sires:

  Sires used per generation.

- dams_per_sire:

  Dams mated to each sire.

## Value

A data frame with columns `animal`, `dam`, `sire` and `gen`, parents
before offspring. Founders have `NA` parents.

## Examples

``` r
ped <- simulate_pedigree(n_gen = 2, n_per_gen = 100, n_sires = 10)
head(ped)
#>   animal  dam sire gen
#> 1   g0_1 <NA> <NA>   0
#> 2   g0_2 <NA> <NA>   0
#> 3   g0_3 <NA> <NA>   0
#> 4   g0_4 <NA> <NA>   0
#> 5   g0_5 <NA> <NA>   0
#> 6   g0_6 <NA> <NA>   0
```
