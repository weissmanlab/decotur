#' get_scores
#'
#' Computes DeCoTUR scores and identifies significantly associated trait pairs.
#'
#' This function identifies close pairs of samples, computes close-pair weights,
#' collapses traits with identical directional discordance patterns, calculates
#' DeCoTUR scores and significance at the pattern level, and returns the
#' significant associations expanded to individual trait pairs.
#'
#' @param pa_matrix A presence-absence matrix. Rows are traits and columns are
#'   samples. Row names should contain trait names.
#' @param distance_matrix A pairwise distance matrix. Row and column order
#'   should correspond to the columns of `pa_matrix`.
#' @param closepair_method Method used to select close pairs. One of
#'   `"distance"`, `"fraction"`, or `"fixednumber"`.
#' @param closepair_params A list of parameters for the selected close-pair
#'   method. For `"distance"`, supply the distance cutoff and `show_hist`.
#'   For `"fraction"`, supply the distance fraction and `show_hist`.
#'   For `"fixednumber"`, supply the number of close pairs, random seed,
#'   and `show_hist`.
#' @param downweight Logical; whether to downweight close-pair classes.
#' @param verbose Logical; whether to display progress messages.
#'
#' @return A data frame containing significantly associated trait pairs and
#'   their DeCoTUR scores.
#'
#' @export
get_scores <- function(pa_matrix, distance_matrix, closepair_method, closepair_params, downweight = TRUE, verbose = FALSE) {
  .verbose_message(verbose, "Starting analysis.")
  ## ------------------------------------------------------------
  ## 0. Check input
  ## ------------------------------------------------------------
  pa_matrix <- as.matrix(pa_matrix)
  distance_matrix <- as.matrix(distance_matrix)
  if (nrow(distance_matrix) != ncol(distance_matrix)) {
    stop("Distance matrix must be square.")
}

if (ncol(pa_matrix) != nrow(distance_matrix)) {
    stop("Presence/absence and distance matrix dimensions do not match.")
}

if (anyNA(pa_matrix)) {
    stop("Presence/absence matrix contains missing values.")
}

if (!all(pa_matrix %in% c(0, 1))) {
    stop("Presence/absence matrix must contain only 0 and 1.")
}

if (any(!is.finite(distance_matrix))) {
    stop("Distance matrix contains non-finite values.")
}

if (!is.null(colnames(pa_matrix)) &&
    !is.null(rownames(distance_matrix))) {

    if (!identical(colnames(pa_matrix),
                   rownames(distance_matrix))) {
        stop("Genome names or ordering differ between input matrices.")
    }
}

if (!is.null(rownames(distance_matrix)) &&
    !is.null(colnames(distance_matrix))) {

    if (!identical(rownames(distance_matrix),
                   colnames(distance_matrix))) {
        stop("Distance matrix row and column names do not match.")
    }
}
  ## ------------------------------------------------------------
  ## 1. Obtain close pairs
  ## ------------------------------------------------------------
  if (closepair_method == "distance") {
    if (length(closepair_params) != 2) {stop("Incorrect number of closepair_params for method 'distance'. ", "Expected: distance cutoff and show_hist.")}
    close_pairs <- get_closepairs_distance(distance_matrix, closepair_params[[1]], closepair_params[[2]], verbose)
  } else if (closepair_method == "fraction") {
    if (length(closepair_params) != 2) {stop("Incorrect number of closepair_params for method 'fraction'. ", "Expected: distance fraction and show_hist.")}
    close_pairs <- get_closepairs_fraction(distance_matrix, closepair_params[[1]], closepair_params[[2]], verbose)
  } else if (closepair_method == "fixednumber") {
    if (length(closepair_params) != 3) {stop("Incorrect number of closepair_params for method 'fixednumber'. ", "Expected: number of close pairs, seed, and show_hist.")}
    close_pairs <- get_closepairs_fixednumber(distance_matrix, closepair_params[[1]], closepair_params[[2]], closepair_params[[3]], verbose)
  } else {stop("Unidentified close-pair method. Use 'distance', ", "'fraction', or 'fixednumber'.")}
  .verbose_message(verbose, "Obtained ", nrow(close_pairs), " close pairs.")
  ## ------------------------------------------------------------
  ## 2. Save close-pair distances BEFORE reindexing
  ## ------------------------------------------------------------
  # close_pairs currently indexes the original distance matrix.
  # filter_traits_by_closepairs() subsequently reindexes these pairs
  # relative to the subsetted presence-absence matrix.
  dpds <- as.numeric(distance_matrix[close_pairs])
  ## ------------------------------------------------------------
  ## 3. Calculate close-pair weights
  ## ------------------------------------------------------------
  classes <- get_closepair_classes(close_pairs)
  if (downweight) {
    class_weights <- get_classweights(classes)
  } else {
    class_weights <- rep(1, nrow(close_pairs))
  }
  .verbose_message(verbose, "Obtained close-pair weights.")
  ## ------------------------------------------------------------
  ## 4. Filter traits and samples
  ## ------------------------------------------------------------
  pam <- filter_traits_by_closepairs(pa_matrix, close_pairs)
  pa_matrix <- pam[[1]]
  close_pairs <- pam[[2]]
  n_traits <- nrow(pa_matrix)
  if (n_traits < 2L) {
    .verbose_message(verbose, "Fewer than two traits retained. No associations to test.")
    return(data.frame(Trait1 = character(), Trait2 = character(), PositiveAssociation = numeric(), NegativeAssociation = numeric(), Score = numeric(),
        UnweightedPositive = numeric(), UnweightedNegative = numeric(), pvalue = numeric(), sig = logical(), stringsAsFactors = FALSE))
  }
  n_tests <- choose(n_traits, 2)
  .verbose_message(verbose, "Retained ", n_traits, " traits representing ", format(n_tests, big.mark = ","), " trait-pair tests.")
  ## ------------------------------------------------------------
  ## 5. Compute compressed pattern scores
  ## ------------------------------------------------------------
  scores <- .get_scores_pa_closepairs(pa_matrix = pa_matrix, close_pairs = close_pairs, classweights = class_weights, verbose = verbose)
  pattern_map <- attr(scores, "pattern_map")
  ## ------------------------------------------------------------
  ## 6. Prepare close-pair distances for null model
  ## ------------------------------------------------------------
  if (any(!is.finite(dpds))) {stop("Close-pair distances contain non-finite values.")}
  if (any(dpds < 0)) {
    warning(sum(dpds < 0), " negative close-pair distances were set to zero.")
    dpds[dpds < 0] <- 0
  }
  if (sum(dpds) == 0) {stop("Close-pair distances must contain at least one positive value.")}
  ndpds <- dpds / sum(dpds)
## ------------------------------------------------------------
## 7. Compute significance at the pattern level
## ------------------------------------------------------------
.verbose_message(verbose, "Computing significance.")
scores$Observed <- scores$UnweightedPositive + scores$UnweightedNegative
scores$dprod <- scores$Discordance1 * scores$Discordance2
alpha <- 0.05 / n_tests
q <- ndpds^2
## Unique statistical tests
tests <- unique(scores[, c("dprod", "Observed")])
.verbose_message(verbose, "Evaluating ", nrow(tests), " unique null/observation combinations.")
groups <- split(seq_len(nrow(tests)), tests$dprod)
tests$pvalue <- NA_real_
.verbose_message(verbose, "Evaluating ", length(groups), " unique null distributions for ", nrow(tests), " null/observation combinations." )
if (verbose) {
    pb <- progress::progress_bar$new(
      format = "  Computing significance [:bar] :percent eta: :eta",
      total = length(groups),
      clear = FALSE
    )
    pb$tick(0)
  }
for (g in groups) {
    d <- tests$dprod[g[1]]
    probs <- d * q
    probs[!is.finite(probs)] <- 0
    probs <- pmin(pmax(probs, 0), 1)
    tests$pvalue[g] <- PoissonBinomial::ppbinom(tests$Observed[g] - 1, probs, method = "Convolve", lower.tail = FALSE)
    if (verbose) {pb$tick()}
  }
    tests$sig <- tests$pvalue < alpha
    test_key <- paste(tests$dprod, tests$Observed, sep = ":")
    score_key <- paste(scores$dprod, scores$Observed, sep = ":")
    m <- match(score_key, test_key)
    scores$pvalue <- tests$pvalue[m]
    scores$sig <- tests$sig[m]
    scores$dprod <- NULL
    
  ## ------------------------------------------------------------
  ## 8. Keep significant patterns and expand to trait pairs
  ## ------------------------------------------------------------

  significant_scores <- scores[scores$sig,,drop = FALSE]
  if (nrow(significant_scores) == 0) {
    .verbose_message(verbose, "No significant trait associations found.")
    return(
      data.frame(
        Trait1 = character(),
        Trait2 = character(),
        PositiveAssociation = numeric(),
        NegativeAssociation = numeric(),
        Score = numeric(),
        UnweightedPositive = numeric(),
        UnweightedNegative = numeric(),
        pvalue = numeric(),
        sig = logical(),
        stringsAsFactors = FALSE
      )
    )
  }
  scores <- .expand_pattern_scores(significant_scores, pattern_map)
  .verbose_message(verbose, "Returning ", format(nrow(scores), big.mark = ","), " significant trait pairs.")
  scores
}
