# Invert the weighted cross-product used in a nuisance influence function.
inverse_inference_gram <- function(gram, design, covariates, weights, use_chol = FALSE) {
  units <- NULL
  if (!isTRUE(rcond(gram) >= .Machine$double.eps)) {
    singular <- paste0("The ", design, " is singular. Consider removing some covariates.")
    diagonal <- diag(gram)
    if (any(!is.finite(diagonal) | diagonal <= 0)) stop(singular)
    units <- sqrt(diagonal)
    # For D = diag(units), check D^-1 G D^-1 in dimensionless coordinates.
    gram <- sweep(sweep(gram, 1L, units, "/"), 2L, units, "/")
    condition <- rcond(gram)
    if (!isTRUE(condition >= .Machine$double.eps)) stop(singular)
    # Roundoff in a summed cross-product can mask an exact alias. Near its
    # rounding-error scale, verify rank on the weighted design itself.
    if (condition <= nrow(covariates) * .Machine$double.eps * ncol(gram)) {
      keep <- weights > 0
      x <- covariates[keep, , drop = FALSE] * sqrt(weights[keep])
      x <- sweep(x, 2L, units, "/")
      if (qr(x, tol = sqrt(.Machine$double.eps))$rank < ncol(gram)) stop(singular)
    }
  }
  inverse <- if (use_chol) chol2inv(chol(gram)) else solve(gram)
  if (!is.null(units)) {
    inverse <- sweep(sweep(inverse, 1L, units, "/"), 2L, units, "/")
    if (any(!is.finite(inverse))) stop(singular)
  }
  inverse
}
