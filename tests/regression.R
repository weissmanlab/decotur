library(decotur)

# Synthetic input data
pa <- rbind(
  gene1 = c(1, 1, 0, 0),
  gene2 = c(0, 1, 1, 0),
  gene3 = c(1, 0, 0, 1)
)

colnames(pa) <- paste0("g", 1:4)

dm <- as.matrix(dist(c(0, 1, 3, 7)))
dimnames(dm) <- list(colnames(pa), colnames(pa))

run_test <- function(p = pa, d = dm) {
  get_scores(
    p, d,
    closepair_method = "fixednumber",
    closepair_params = list(4, 1, FALSE),
    verbose = FALSE
  )
}

expect_error <- function(expr) {
  stopifnot(inherits(
    try(expr, silent = TRUE),
    "try-error"
  ))
}

# Missing presence-absence values
pa_na <- pa
pa_na[1, 1] <- NA
expect_error(run_test(pa_na))

# Nonbinary values
pa_bad <- pa
pa_bad[1, 1] <- 2
expect_error(run_test(pa_bad))

# Misaligned genomes
expect_error(run_test(pa[, 4:1]))

# Mismatched dimensions
expect_error(run_test(pa[, 1:3]))

# Nonfinite distances
dm_bad <- dm
dm_bad[1, 2] <- Inf
expect_error(run_test(pa, dm_bad))

# Nonsquare distance matrix
expect_error(run_test(pa, dm[, 1:3]))

# Zero retained traits
pa_zero <- pa
pa_zero[,] <- 1

stopifnot(
  identical(dim(run_test(pa_zero)), c(0L, 9L))
)

# One retained trait
pa_one <- pa
pa_one[2:3, ] <- 1

stopifnot(
  identical(dim(run_test(pa_one)), c(0L, 9L))
)

# Data frame compatibility
stopifnot(
  identical(run_test(pa), run_test(as.data.frame(pa)))
)

# Bundled dataset integrity
data(example_trait_matrix)
data(example_distance_matrix)

stopifnot(
  identical(colnames(trait_matrix),
            rownames(distance_matrix)),
  identical(rownames(distance_matrix),
            colnames(distance_matrix)),
  !anyNA(trait_matrix),
  all(as.matrix(trait_matrix) %in% c(0, 1))
)

# End-to-end analysis using bundled data
scores <- get_scores(
  trait_matrix,
  distance_matrix,
  closepair_method = "fixednumber",
  closepair_params = list(500, 1, FALSE),
  verbose = FALSE
)

stopifnot(
  ncol(scores) == 9L,
  all(scores$sig),
  all(is.finite(scores$pvalue)),
  all(scores$pvalue >= 0),
  all(scores$pvalue <= 1),
  all(scores$Trait1 != scores$Trait2)
)

# No duplicate unordered trait pairs
stopifnot(
  !anyDuplicated(data.frame(
    Trait1 = pmin(scores$Trait1, scores$Trait2),
    Trait2 = pmax(scores$Trait1, scores$Trait2)
  ))
)
