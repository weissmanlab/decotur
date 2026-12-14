\name{filter_traits_by_closepairs}
\alias{filter_traits_by_closepairs}
\title{Filter traits and samples using close pairs}

\usage{
filter_traits_by_closepairs(pa_matrix, closepairs)
}

\arguments{
\item{pa_matrix}{
A binary presence-absence matrix containing traits
in rows and samples in columns.
}

\item{closepairs}{
A two-column matrix containing the sample indices
of each close pair.
}
}

\description{
Subsets a presence-absence matrix to samples
participating in close pairs and removes traits
that do not satisfy the presence-absence filtering
criteria.
}

\details{
Only samples participating in at least one close
pair are retained.

Among these samples, traits are retained if they
are present in at least two samples and absent
in at least one sample.

Close-pair indices are remapped to correspond to
the columns of the filtered presence-absence matrix.
}

\value{
A list containing two elements:
\describe{
  \item{First element}{
    The filtered presence-absence matrix.
  }
  \item{Second element}{
    The close-pair matrix with updated sample indices.
  }
}
}

\seealso{
\code{\link{get_scores}}
}

\examples{
pa <- rbind(
  gene1 = c(1, 1, 0, 0),
  gene2 = c(0, 0, 0, 1),
  gene3 = c(1, 1, 1, 1)
)

close_pairs <- rbind(
  c(1, 2),
  c(2, 3),
  c(3, 4)
)

filtered <- filter_traits_by_closepairs(pa, close_pairs)

filtered[[1]]
filtered[[2]]
}
