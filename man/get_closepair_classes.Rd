\name{get_closepair_classes}
\alias{get_closepair_classes}
\title{Identify close-pair equivalence classes}

\usage{
get_closepair_classes(close_pairs)
}

\arguments{
\item{close_pairs}{
A two-column matrix containing the sample indices of each
close pair, as returned by
\code{\link{get_closepairs_distance}},
\code{\link{get_closepairs_fraction}}, or
\code{\link{get_closepairs_fixednumber}}.
}
}

\description{
Groups close pairs into equivalence classes (bushes)
based on connectivity among samples.
}

\details{
Samples belong to the same equivalence class if they are
connected by a path of close pairs. For example, if samples
1 and 2 form a close pair and samples 2 and 3 form another
close pair, all three samples belong to the same class,
regardless of whether samples 1 and 3 form a close pair.

These classes are used to account for redundancy among
close pairs when calculating trait association scores.
}

\value{
Class assignments for each close pair, in the same order
as the rows of \code{close_pairs}.
}

\seealso{
\code{\link{get_classweights}},
\code{\link{get_closepairs_distance}},
\code{\link{get_closepairs_fraction}},
\code{\link{get_closepairs_fixednumber}}
}

\examples{
close_pairs <- rbind(
  c(1, 2),
  c(2, 3),
  c(4, 5),
  c(5, 6)
)

classes <- get_closepair_classes(close_pairs)
classes
}
