\name{get_closepairs_fraction}
\alias{get_closepairs_fraction}
\title{Select close pairs using a distance quantile}

\usage{
get_closepairs_fraction(
  distance_matrix,
  distance_fraction,
  show_hist,
  verbose
)
}

\arguments{
\item{distance_matrix}{
A square matrix of pairwise distances between samples.
}

\item{distance_fraction}{
Numeric. Fraction of pairwise distances used to determine
the distance cutoff, between 0 and 1.
}

\item{show_hist}{
Logical. Whether to display a histogram of pairwise
distances with the selected cutoff.
}

\item{verbose}{
Logical. Whether to report the selected distance cutoff.
}
}

\description{
Selects close pairs using a distance cutoff determined
by a specified quantile of the pairwise distance
distribution.
}

\details{
Pairs with distances less than or equal to the selected
cutoff are retained. Consequently, ties at the cutoff
may result in a larger fraction of pairs being retained
than requested.
}

\value{
A two-column matrix containing the indices of the samples
in each selected close pair. Each row represents one
unordered pair of distinct samples.
}

\seealso{
\code{\link{get_closepairs_distance}},
\code{\link{get_closepairs_fixednumber}},
\code{\link{get_scores}}
}

\examples{
dm <- as.matrix(dist(c(0, 1, 3, 7, 10)))

close_pairs <- get_closepairs_fraction(
  dm,
  distance_fraction = 0.3,
  show_hist = FALSE,
  verbose = FALSE
)

close_pairs
}
