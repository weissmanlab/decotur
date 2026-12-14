\name{example_distance_matrix}
\alias{example_distance_matrix}
\alias{distance_matrix}
\docType{data}
\title{Example distance matrix for Staphylococcus aureus}

\description{
A matrix of pairwise distances between 180 representative
\emph{Staphylococcus aureus} genomes.
}

\usage{
data(example_distance_matrix)
}

\format{
A numeric matrix with 180 rows and 180 columns.
Row and column names identify individual genomes.
}

\details{
This dataset is provided as an example input for DECoTUR.
The genomes correspond to those in the accompanying
\code{\link{trait_matrix}} dataset.
}

\seealso{
\code{\link{trait_matrix}},
\code{\link{get_scores}}
}

\examples{
data(example_distance_matrix)
dim(distance_matrix)
distance_matrix[1:5, 1:5]
}

\keyword{datasets}
