#' Specify within-class dependence
#'
#' Both specifications use the same probit item model. Under strict independence
#' the residual correlation matrix is the identity. Under approximate independence
#' a single positive-definite correlation matrix is estimated across classes.
#'
#' @param correlation_sd Marginal prior standard deviation of each latent
#'   residual correlation, strictly between 0 and 1. With p items, standardizing
#'   a covariance with inverse-Wishart prior IW(p - 2 + 1/correlation_sd^2, I)
#'   gives this marginal SD. The SD is on the latent response scale.
#' @param structure Currently only `"shared"` is implemented.
#' @return A dependence specification for [blca()].
#' @examples
#' dep_independence()
#' dep_approx(0.05)
#' @export
dep_approx <- function(correlation_sd = 0.05, structure = "shared") {
  if (!identical(structure, "shared")) {
    stop("Only a shared residual correlation matrix is implemented.", call. = FALSE)
  }
  if (!is.numeric(correlation_sd) || length(correlation_sd) != 1L ||
      !is.finite(correlation_sd) || correlation_sd <= 0 || correlation_sd >= 1 ||
      !is.finite(1 / correlation_sd^2)) {
    stop("correlation_sd must be between 0 and 1 with finite implied degrees of freedom.",
         call. = FALSE)
  }
  list(mode = "approximate", structure = structure, correlation_sd = correlation_sd)
}

#' @rdname dep_approx
#' @export
dep_independence <- function() {
  list(mode = "independence", structure = "identity", correlation_sd = 0)
}
