# Put the matrices of several networks in one

[`pairwise_matrix()`](https://p-schaefer.github.io/ihydro/reference/pairwise_matrix.md)
returns one matrix for each stream network, because reaches of different
networks have no distance along the streams. `combine_networks()` joins
them into a single matrix, and puts the value you give between reaches
of different networks.

Which value is right depends on what the matrix is for:

- `Inf`, for "never neighbours", where infinite distances are
  understood;

- a number larger than every distance within a network, for methods that
  need finite values, such as
  [`stats::hclust()`](https://rdrr.io/r/stats/hclust.html): the networks
  are then the last to be merged, and a cut into at least as many
  clusters as there are networks never puts two networks in one cluster;

- 1 for `measure = "shared_catchment"` and `"tail_up"`, which are 1 for
  reaches that share no water;

- `NA`, to leave them out.

## Usage

``` r
combine_networks(x, between)
```

## Arguments

- x:

  A list of square matrices with row and column names, from
  [`pairwise_matrix()`](https://p-schaefer.github.io/ihydro/reference/pairwise_matrix.md).

- between:

  A single number, `Inf` or `NA`: the value between reaches of different
  networks. It has no default.

## Value

A square numeric matrix between all reaches of `x`, in the order of the
networks and of the reaches in them.

## See also

[`pairwise_matrix()`](https://p-schaefer.github.io/ihydro/reference/pairwise_matrix.md).

## Examples

``` r
# Two networks, of three and two reaches
networks <- list(
  "1" = matrix(
    c(0, 100, 250, 100, 0, 150, 250, 150, 0),
    nrow = 3,
    dimnames = list(c("1", "2", "3"), c("1", "2", "3"))
  ),
  "7" = matrix(
    c(0, 400, 400, 0),
    nrow = 2,
    dimnames = list(c("7", "8"), c("7", "8"))
  )
)
combine_networks(networks, between = Inf)
#>     1   2   3   7   8
#> 1   0 100 250 Inf Inf
#> 2 100   0 150 Inf Inf
#> 3 250 150   0 Inf Inf
#> 7 Inf Inf Inf   0 400
#> 8 Inf Inf Inf 400   0

# further apart than any two reaches of a network, but finite
combine_networks(networks, between = 2 * max(unlist(networks)))
#>     1   2   3   7   8
#> 1   0 100 250 800 800
#> 2 100   0 150 800 800
#> 3 250 150   0 800 800
#> 7 800 800 800   0 400
#> 8 800 800 800 400   0
```
