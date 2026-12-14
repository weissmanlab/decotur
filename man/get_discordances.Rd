\name{get_discordances}
\alias{get_discordances}
\title{Count close-pair discordances for multiple traits}

\usage{
get_discordances(pa_matrix, closepairs, verbose)
}

\arguments{
\item{pa_matrix}{
A binary presence-absence matrix with traits in rows
and samples in columns. Row names identify traits.
}

\item{closepairs}{
A two-column matrix containing the sample indices
of each close pair.
}

\item{verbose}{
Logical. Whether to display a progress bar.
}
}

\description{
Counts the number of close pairs in which samples
differ in their presence-absence state for each trait.
}

\details{
A discordance occurs when a trait is present in one
sample of a close pair but absent in the other.
The direction of change is not considered.
}

\value{
A data frame containing trait identifiers and their
corresponding discordance counts.
}

\seealso{
\code{\link{get_discordances_row}},
\code{\link{get_scores}}
}

\examples{
pa <- rbind(
  gene1 = c(1, 1, 0, 0),
  gene2 = c(0, 1, 1, 0)
)

close_pairs <- rbind(
  c(1, 2),
  c(2, 3),
  c(3, 4)
)

get_discordances(pa, close_pairs, verbose = FALSE)
}
