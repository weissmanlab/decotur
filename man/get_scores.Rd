\name{get_scores}
\alias{get_scores}
\title{Detect associations between genetic traits}

\usage{
get_scores(
  pa_matrix,
  distance_matrix,
  closepair_method,
  closepair_params,
  downweight = TRUE,
  verbose = FALSE
)
}

\arguments{
\item{pa_matrix}{
A binary presence-absence matrix containing traits (genes, alleles,
phenotypes, etc.) in rows and samples in columns.
Entries must be 0 or 1, with no missing values.
Row names identify traits and column names identify samples.
}

\item{distance_matrix}{
A square matrix of pairwise distances between samples.
Samples must appear in the same order as the columns of
\code{pa_matrix}.
}

\item{closepair_method}{
Method for selecting close pairs. One of \code{"distance"},
\code{"fraction"}, or \code{"fixednumber"}.
}

\item{closepair_params}{
A list of parameters for the selected close-pair method:
\describe{
  \item{\code{"distance"}}{
    Distance cutoff and a logical value indicating whether
    to display a histogram.
  }
  \item{\code{"fraction"}}{
    Distance fraction and a logical value indicating whether
    to display a histogram.
  }
  \item{\code{"fixednumber"}}{
    Number of close pairs, random seed, and a logical value
    indicating whether to display a histogram.
  }
}
}

\item{downweight}{
Logical. If \code{TRUE}, downweight close pairs according to
their close-pair classes. If \code{FALSE}, assign equal
weight to all close pairs.
}

\item{verbose}{
Logical. If \code{TRUE}, display progress messages and progress
bars during the analysis.
}
}

\description{
Detects associations between traits by comparing patterns of
presence-absence changes across closely related samples.
Only statistically significant trait associations are returned.
}

\details{
Traits are filtered according to their presence-absence patterns
among samples participating in close pairs.

Traits with identical directional-change patterns are grouped
to reduce redundant computations. Association scores are calculated
for unique pattern pairs and subsequently expanded into individual
trait pairs.

Statistical significance is evaluated using the Poisson-binomial
distribution, with probabilities calculated by exact convolution.
A Bonferroni correction is applied using the total number of
distinct trait pairs among retained traits.

Only associations with unadjusted p-values below the
Bonferroni-corrected significance threshold are returned.
}

\value{
A data frame containing statistically significant trait
associations, with the following columns:
\describe{
  \item{Trait1}{Identifier of the first trait.}
  \item{Trait2}{Identifier of the second trait.}
  \item{PositiveAssociation}{
    Weighted number of concordant directional changes.
  }
  \item{NegativeAssociation}{
    Weighted number of opposing directional changes.
  }
  \item{Score}{
    Maximum of PositiveAssociation and NegativeAssociation.
  }
  \item{UnweightedPositive}{
    Unweighted number of concordant directional changes.
  }
  \item{UnweightedNegative}{
    Unweighted number of opposing directional changes.
  }
  \item{pvalue}{
    Unadjusted upper-tail Poisson-binomial p-value.
  }
  \item{sig}{
    Logical indicator of significance after Bonferroni correction.
  }
}

Each unordered trait pair appears at most once. Self-associations
are excluded. If no significant associations are found, an empty
data frame with the same columns is returned.
}

\examples{
data(example_trait_matrix)
data(example_distance_matrix)

scores <- get_scores(
  pa_matrix = trait_matrix,
  distance_matrix = distance_matrix,
  closepair_method = "fixednumber",
  closepair_params = list(100, 1, FALSE),
  downweight = TRUE,
  verbose = FALSE
)

head(scores)
}
