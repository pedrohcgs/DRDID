test_that("changing covariate units preserves panel and repeated-cross-section inference", {
  d <- expand.grid(x = -2:2, D = 0:1, post = 0:1, j = 1:3)
  w <- with(d, 1 + (x + 2) * (D + post + 1) / 6 + j / 3)
  y0 <- with(d, x / 2 + j)
  y1 <- y0 + with(d, (j + x^2) / 3 + D * (1 + x / 4))
  y <- ifelse(d$post == 1, y1, y0)
  X <- with(d, cbind(1, x, x^2))
  X_large <- X
  X_large[, 2] <- 1e10 * X[, 2]

  for (fit in list(
    function(X) drdid_panel(y1, y0, d$D, X, w, inffunc = TRUE),
    function(X) drdid_rc(y, d$post, d$D, X, w, inffunc = TRUE)
  )) {
    reference <- fit(X)
    recoded <- fit(X_large)
    expect_equal(recoded$ATT, reference$ATT, tolerance = 1e-8)
    expect_equal(recoded$se, reference$se, tolerance = 1e-8)
    expect_equal(recoded$att.inf.func, reference$att.inf.func, tolerance = 1e-8)
  }
})

test_that("rescaling cannot supply missing variation within an outcome regression", {
  d <- expand.grid(x = -2:2, D = 0:1, post = 0:1)
  X <- with(d, cbind(1, x, z = x^2))
  treated_post <- d$D == 1 & d$post == 1
  X[treated_post, "z"] <- d$x[treated_post]
  y <- with(d, x + D * post)
  expect_error(drdid_rc(y, d$post, d$D, X),
               "post-treatment is singular|NA components")
})

test_that("cross-product roundoff cannot supply a missing control direction", {
  set.seed(2)
  n <- 500
  D <- rep(0:1, each = n / 2)
  # Binary fractions make z = x1 + x2 exact for every control observation.
  x1 <- round(rnorm(n) * 2^25) / 2^25
  x2 <- round(rnorm(n) * 2^25) / 2^25
  z <- x1 + x2
  z[D == 1] <- z[D == 1] + rnorm(n / 2)
  X <- cbind(1, x1, x2, 2^30 * z)
  y0 <- rnorm(n)
  y1 <- y0 + 0.4 * D + 0.25 * x1 + rnorm(n)
  expect_error(drdid_panel(y1, y0, D, X), "singular|NA components")
})
