\name{get_classweights}
\alias{get_classweights}
\title{Calculate close-pair weights}

\usage{
get_classweights(classes)
}

\arguments{
\item{classes}{
Close-pair class assignments returned by
\code{\link{get_closepair_classes}}.
}
}

\description{
Calculates weights for close pairs based on their class membership
and class sizes.
}

\details{
Close pairs belonging to the same class provide potentially
redundant evolutionary information. Class-based weighting reduces
the contribution of redundant close pairs to trait association scores.
}

\value{
A numeric vector containing one weight per close pair, in the
same order as the input class assignments.
}

\seealso{
\code{\link{get_closepair_classes}},
\code{\link{get_scores}}
}

\examples{
close_pairs <- rbind(
  c(1, 2),
  c(1, 3),
  c(2, 3),
  c(4, 5)
)

classes <- get_closepair_classes(close_pairs)
weights <- get_classweights(classes)

weights
}
