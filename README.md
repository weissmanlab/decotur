# DeCoTUR
## Detecting Coevolving Traits Using Relatives

DeCoTUR is an R package for detecting associations between genetic
traits by examining correlated patterns of evolutionary change
among closely related samples.

The method and coevolution score are described in
[the original manuscript](https://link.springer.com/article/10.1186/s12859-023-05363-4).

For questions, please contact rohan.mehta@elmhurst.edu.

## What's new in version 1.0.0

- Substantially improved computational efficiency and memory usage.
- Automatic compression of identical directional-change patterns.
- Exact Poisson-binomial significance testing.
- Return only statistically significant trait associations.
- Improved input validation, including checks for mismatched genome
  ordering and missing presence-absence values.
- Updated documentation, vignettes, and example datasets.

See [NEWS.md](NEWS.md) for additional details.

## Installation

Install the `remotes` package if it is not already available:

```r
install.packages("remotes")
```

Install DeCoTUR directly from GitHub:

```r
remotes::install_github("weissmanlab/decotur")
```

Load the package:

```r
library(decotur)
```

Required R package dependencies are installed automatically.

## Quick start

DeCoTUR includes example data from 180 *Staphylococcus aureus*
genomes.

```r
library(decotur)

data(example_trait_matrix)
data(example_distance_matrix)

scores <- get_scores(
    pa_matrix = trait_matrix,
    distance_matrix = distance_matrix,
    closepair_method = "fixednumber",
    closepair_params = list(500, 1, TRUE),
    downweight = TRUE,
    verbose = TRUE
)

head(scores)
```

This analysis selects 500 close pairs, calculates trait association
scores, evaluates statistical significance, and returns significant
trait associations.

## Input data

DeCoTUR requires two inputs: a presence-absence matrix and a
pairwise distance matrix.

### Presence-absence matrix

Each row represents a trait, such as a gene family, allele,
or binary phenotype. Each column represents a sample.

| Trait  | Sample1 | Sample2 | Sample3 | Sample4 |
|--------|---------|---------|---------|---------|
| Trait1 | 1       | 0       | 1       | 1       |
| Trait2 | 1       | 1       | 0       | 0       |
| Trait3 | 0       | 1       | 1       | 0       |
| Trait4 | 0       | 0       | 1       | 1       |

Entries must be either 0 (absence) or 1 (presence).
Missing values are not supported.

Row names should identify traits, and column names should
identify samples.

### Distance matrix

Each row and column represents a sample, and each entry
represents the genetic distance between two samples.

|         | Sample1 | Sample2 | Sample3 | Sample4 |
|---------|---------|---------|---------|---------|
| Sample1 | 0       | 0.001   | 0.020   | 0.025   |
| Sample2 | 0.001   | 0       | 0.019   | 0.024   |
| Sample3 | 0.020   | 0.019   | 0       | 0.005   |
| Sample4 | 0.025   | 0.024   | 0.005   | 0       |

The distance matrix should be square and symmetric,
with zero entries along the diagonal.

**The samples must appear in the same order in both
input matrices.**

For named matrices, this can be verified using:

```r
identical(colnames(pa_matrix), rownames(distance_matrix))
identical(colnames(pa_matrix), colnames(distance_matrix))
```

Both expressions should return `TRUE`.

If the matrices contain the same samples but in different
orders, they can be aligned using:

```r
pa_matrix <- pa_matrix[
    , rownames(distance_matrix),
    drop = FALSE
]
```

Both matrices and data frames are supported.

## Choosing close pairs

DeCoTUR calculates associations using changes in trait states
between closely related samples.

Three methods are available for selecting close pairs:

| Method | Parameters | Description |
|--------|------------|-------------|
| `distance` | `list(distance_cutoff, show_hist)` | Select pairs within a specified distance cutoff. |
| `fraction` | `list(distance_fraction, show_hist)` | Determine the cutoff using a quantile of pairwise distances. |
| `fixednumber` | `list(number_close_pairs, seed, show_hist)` | Select a specified number of close pairs, downsampling if necessary. |

For example, to select 1,000 close pairs using random seed 1
and display a histogram of pairwise distances:

```r
closepair_method = "fixednumber"
closepair_params = list(1000, 1, TRUE)
```

For an explicit distance cutoff:

```r
closepair_method = "distance"
closepair_params = list(0.0005, TRUE)
```

For a cutoff corresponding to the smallest 5% of
pairwise distances:

```r
closepair_method = "fraction"
closepair_params = list(0.05, TRUE)
```

The number of pairs selected by the fraction method may
differ from the requested fraction because of ties and
the choice of quantile cutoff.

There is no universally optimal distance cutoff or number
of close pairs. The appropriate choice depends on the
genetic diversity and sampling structure of the dataset.

## Additional arguments

### Downweighting close-pair classes

```r
downweight = TRUE
```

By default, close pairs belonging to the same equivalence
class (or bush) are downweighted to reduce redundancy
among related comparisons.

Set `downweight = FALSE` to assign equal weights to all
close pairs.

### Progress reporting

```r
verbose = TRUE
```

Displays progress messages and progress bars during
the analysis. The default is `FALSE`.

## Interpreting the output

`get_scores()` returns a data frame containing only
statistically significant trait associations.

| Column | Description |
|--------|-------------|
| `Trait1` | First trait identifier |
| `Trait2` | Second trait identifier |
| `PositiveAssociation` | Weighted number of concordant directional changes |
| `NegativeAssociation` | Weighted number of opposing directional changes |
| `Score` | Maximum of the positive and negative association scores |
| `UnweightedPositive` | Unweighted number of concordant changes |
| `UnweightedNegative` | Unweighted number of opposing changes |
| `pvalue` | Unadjusted upper-tail Poisson-binomial p-value |
| `sig` | Significance after Bonferroni correction |

Positive associations indicate that two traits tend to change
in the same direction across close pairs. Negative associations
indicate that the traits tend to change in opposite directions.

Statistical significance is calculated from the total number
of unweighted joint discordances using exact Poisson-binomial
convolution.

A Bonferroni correction is applied across all distinct pairs
of retained traits. The returned p-values are unadjusted;
multiple-testing correction is applied to the significance
threshold.

Associations can be ranked by score:

```r
scores <- scores[order(-scores$Score), ]
head(scores)
```

Or by statistical significance:

```r
scores <- scores[order(scores$pvalue), ]
head(scores)
```

If no significant associations are detected, an empty data
frame with the same output columns is returned.

Results can be exported using:

```r
write.csv(scores, "decotur_results.csv", row.names = FALSE)
```

## Computational performance

DeCoTUR reduces computational requirements by:

- Grouping traits with identical directional-change patterns.
- Computing association scores using matrix multiplication.
- Avoiding repeated calculations of identical null distributions.
- Expanding pattern-level associations into individual trait
  pairs only after significance testing.

In an example benchmark using 1,153 genomes and 26,063
initial traits, the following performance was observed:

| Quantity | Value |
|----------|------:|
| Close pairs | 1,000 |
| Retained traits | 9,525 |
| Potential trait-pair tests | 45,358,050 |
| Unique directional-change patterns | 5,146 |
| Unique null distributions | 23,590 |
| Significant trait associations | 65,216 |
| Elapsed runtime | 92.2 seconds |

This benchmark used exact Poisson-binomial significance
testing. Runtime and memory requirements depend on the
dataset, number of close pairs, number of distinct
directional-change patterns, and available hardware.

## Documentation

For documentation of the main function:

```r
?get_scores
```

For tutorials on running DeCoTUR and selecting close pairs,
install the package with vignette building enabled:

```r
remotes::install_github(
    "weissmanlab/decotur",
    build_vignettes = TRUE
)
```

Then access the available vignettes:

```r
browseVignettes("decotur")
```

## Troubleshooting

### Missing FFTW dependency on Linux

If installation of the `PoissonBinomial` dependency fails
with an error such as:

```
PoissonBinomial.cpp:4:10: fatal error: fftw3.h:
No such file or directory
```

On Debian or Ubuntu, install the FFTW development library:

```bash
sudo apt-get install libfftw3-dev
```

Then retry the package installation.

### Windows installation

If compilation from source is required, install the version
of [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
appropriate for your R installation.

### Mismatched genome ordering

If DeCoTUR reports that genome names or ordering differ
between the input matrices, verify that both matrices
contain the same samples and explicitly align them before
running the analysis.

## Citation

If you use DeCoTUR in your research, please cite
[the original manuscript](https://link.springer.com/article/10.1186/s12859-023-05363-4).

## License

GPL-3
