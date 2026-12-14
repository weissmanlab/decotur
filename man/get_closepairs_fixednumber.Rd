\name{get_closepairs_fixednumber}
\alias{get_closepairs_fixednumber}
\title{Select a specified number of close pairs}

\usage{
get_closepairs_fixednumber(
  distance_matrix,
  number_close_pairs,
  seed,
  show_hist,
  verbose
)
}

\arguments{
\item{distance_matrix}{
A square matrix of pairwise distances between samples.
}

\item{number_close_pairs}{
Integer. Desired number of close pairs to retain.
}

\item{seed}{
Random seed used for reproducible downsampling when
necessary.
}

\item{show_hist}{
Logical. Whether to display a histogram of pairwise
distances with the selected cutoff.
}

\item{verbose}{
Logical. Whether to report the selected distance cutoff
and any downsampling performed.
}
}

\description{
Selects a specified number of close pairs using a
distance-based cutoff and random downsampling when
necessary.
}

\details{
A distance cutoff is determined from the requested
number of close pairs. If more eligible pairs are
available than requested, they are randomly downsampled
using the supplied seed.
}

\value{
A two-column matrix containing the indices of the samples
in each selected close pair. Each row represents one
unordered pair of distinct samples.
}

\seealso{
\code{\link{get_closepairs_distance}},
\code{\link{get_closepairs_fraction}},
\code{\link{get_scores}}
}

\examples{
dm <- as.matrix(dist(c(0, 1, 3, 7, 10)))

close_pairs <- get_closepairs_fixednumber(
  dm,
  number_close_pairs = 4,
  seed = 1,
  show_hist = FALSE,
  verbose = FALSE
)

close_pairs
}
