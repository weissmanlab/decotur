\name{get_discordances_row}
\alias{get_discordances_row}
\title{Count close-pair discordances for a single trait}

\usage{
get_discordances_row(pa_matrix_row, closepairs)
}

\arguments{
\item{pa_matrix_row}{
A binary vector or single-row matrix representing
the presence-absence states of a trait across samples.
}

\item{closepairs}{
A two-column matrix containing the sample indices
of each close pair.
}
}

\description{
Counts close pairs in which two samples differ in
their presence-absence state for a single trait.
}

\details{
Each close pair contributes one discordance if its
two samples have different trait states, and zero
otherwise. The direction of change is not considered.

This function is a helper for
\code{\link{get_discordances}}.
}

\value{
The number of discordant close pairs when supplied
with a vector. If a named single-row matrix is supplied,
the result also includes its row name.
}

\seealso{
\code{\link{get_discordances}}
}

\examples{
pa <- c(1, 1, 0, 0)

close_pairs <- rbind(
  c(1, 2),
  c(2, 3),
  c(3, 4)
)

get_discordances_row(pa, close_pairs)
}
