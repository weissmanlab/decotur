\name{example_trait_matrix}
\alias{example_trait_matrix}
\alias{trait_matrix}
\docType{data}
\title{Example presence-absence matrix for Staphylococcus aureus}

\description{
A binary gene presence-absence matrix for a representative
subsample of 180 \emph{Staphylococcus aureus} genomes.
}

\usage{
data(example_trait_matrix)
}

\format{
A binary matrix with 18,423 rows and 180 columns.
Rows represent genes or gene families, and columns
represent individual genomes.

An entry of 1 indicates presence of a gene family,
and an entry of 0 indicates absence.
}

\details{
This dataset is provided as an example input for DECoTUR.
The genomes correspond to those in the accompanying
\code{\link{distance_matrix}} dataset.
}

\seealso{
\code{\link{distance_matrix}},
\code{\link{get_scores}}
}

\examples{
data(example_trait_matrix)
dim(trait_matrix)
trait_matrix[1:5, 1:5]
}

\keyword{datasets}
