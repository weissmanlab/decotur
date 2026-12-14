\name{get_closepairs_distance}
\alias{get_closepairs_distance}
\title{Select close pairs using a distance cutoff}

\usage{
get_closepairs_distance(
  distance_matrix,
  distance_cutoff,
  show_hist,
  verbose
)
}

\arguments{
\item{distance_matrix}{
A square matrix of pairwise distances between samples.
}

\item{distance_cutoff}{
Numeric. Inclusive maximum distance between samples
in a close pair.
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
Selects pairs of samples whose pairwise distances are
less than or equal to a specified distance cutoff.
}

\value{
A two-column matrix containing the indices of the samples
in each selected close pair. Each row represents one
unordered pair of distinct samples.
}

\seealso{
\code{\link{get_closepairs_fraction}},
\code{\link{get_closepairs_fixednumber}},
\code{\link{get_scores}}
}

\examples{
dm <- as.matrix(dist(c(0, 1, 3, 7, 10)))

close_pairs <- get_closepairs_distance(
  dm,
  distance_cutoff = 3,
  show_hist = FALSE,
  verbose = FALSE
)

close_pairs
}
