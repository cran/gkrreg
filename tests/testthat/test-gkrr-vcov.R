test_that("HC0 reproduces the sandwich computed during fitting", {
  data(stars_cyg)
  fit <- gkrr(log_light ~ log_temp, data = stars_cyg, sigma_method = "s4")

  expect_equal(gkrr_vcov(fit, "HC0"), fit$sandwich$vcov,
               ignore_attr = TRUE, tolerance = 1e-10)
  expect_equal(vcov(fit), fit$sandwich$vcov, ignore_attr = TRUE)
  expect_equal(sqrt(diag(gkrr_vcov(fit, "HC0"))), fit$sandwich$se,
               ignore_attr = TRUE, tolerance = 1e-10)
})


test_that("the HC family nests the classical HC estimators as gamma^2 -> Inf", {
  # Proposition: k_ii -> 1, w_i -> 1, q_i -> h_ii, m_i -> h_ii, c_i -> 1,
  # so every GKRReg-HC estimator reduces to its classical counterpart.
  data(stars_cyg)
  fit <- gkrr(log_light ~ log_temp, data = stars_cyg, sigma_method = 1e12)
  m   <- lm(log_light ~ log_temp, data = stars_cyg)

  X    <- model.matrix(m)
  r    <- residuals(m)
  h    <- stats::hatvalues(m)
  n    <- nrow(X)
  p    <- ncol(X)
  XtXi <- solve(crossprod(X))
  classical <- function(rt) XtXi %*% crossprod(X * rt^2, X) %*% XtXi

  targets <- list(
    HC0 = r,
    HC1 = r * sqrt(n / (n - p)),
    HC2 = r / sqrt(1 - h),
    HC3 = r / (1 - h)
  )
  for (ty in names(targets)) {
    got  <- sqrt(diag(gkrr_vcov(fit, ty, neff = "sum")))
    want <- sqrt(diag(classical(targets[[ty]])))
    expect_equal(got, want, ignore_attr = TRUE, tolerance = 1e-6,
                 info = ty)
  }
})


test_that("corrections are ordered HC0 <= HC2 <= HC3 on a clean fit", {
  set.seed(42)
  d   <- data.frame(x = runif(60, 10, 20))
  d$y <- 1.7 + 2 * d$x + rnorm(60)
  fit <- gkrr(y ~ x, data = d, sigma_method = "s3")

  se <- sapply(c("HC0", "HC2", "HC3"),
               function(ty) sqrt(diag(gkrr_vcov(fit, ty))))
  expect_true(all(se["x", "HC0"] <= se["x", "HC2"] + 1e-12))
  expect_true(all(se["x", "HC2"] <= se["x", "HC3"] + 1e-12))
})


test_that("HC1 uses the effective sample size, not n", {
  data(stars_cyg)
  fit  <- gkrr(log_light ~ log_temp, data = stars_cyg, sigma_method = "s4")
  neff <- sum(fit$weights)
  n    <- nrow(stars_cyg)
  p    <- length(coef(fit))

  se0 <- sqrt(diag(gkrr_vcov(fit, "HC0")))
  se1 <- sqrt(diag(gkrr_vcov(fit, "HC1", neff = "sum")))
  seN <- sqrt(diag(gkrr_vcov(fit, "HC1", neff = "nominal")))

  expect_equal(unname(se1 / se0), rep(sqrt(neff / (neff - p)), p),
               tolerance = 1e-8)
  expect_equal(unname(seN / se0), rep(sqrt(n / (n - p)), p),
               tolerance = 1e-8)
  # stars_cyg has n_eff well below n, so the two differ materially
  expect_true(all(se1 > seN))
})


test_that("the weighted leverage can leave [0,1] and the fallback is used", {
  # w_i = k_ii (1 - 2 r_i^2 / gamma^2) < 0 whenever |r_i| > gamma/sqrt(2),
  # so W need not be positive definite.
  data(stars_cyg)
  fit <- gkrr(log_light ~ log_temp, data = stars_cyg, sigma_method = "s4")
  V   <- gkrr_vcov(fit, "HC3")

  expect_gt(attr(V, "n_wneg"), 0L)
  expect_gt(attr(V, "n_fallback"), 0L)
  expect_true(all(is.finite(V)))
  expect_true(all(diag(V) > 0))
})


test_that("the kernel leverage is always admissible", {
  for (nm in c("stars_cyg", "delivery", "mammals")) {
    e <- new.env(); utils::data(list = nm, package = "gkrreg", envir = e)
    d <- get(nm, envir = e)
    fml <- switch(nm,
      stars_cyg = log_light ~ log_temp,
      delivery  = delivery_time ~ n_products + distance,
      mammals   = { d$log_body <- log(d$body_mass)
                    d$log_brain <- log(d$brain_mass)
                    log_brain ~ log_body })
    fit <- gkrr(fml, data = d, sigma_method = "s3")
    X   <- model.matrix(fit$terms, fit$model)
    k   <- fit$weights
    h   <- k * rowSums((X %*% solve(crossprod(X * k, X))) * X)
    expect_true(all(h >= -1e-8 & h <= 1 + 1e-8), info = nm)
    expect_equal(sum(h), ncol(X), tolerance = 1e-6, info = nm)  # trace = p
  }
})


test_that("gkrr_vcov_all returns one row per distinct variant", {
  data(cloud_point)
  fit <- gkrr(cloud_point ~ percentage_i8, data = cloud_point,
              sigma_method = "s2")
  out <- gkrr_vcov_all(fit)

  expect_s3_class(out$se, "data.frame")
  expect_true(all(c("type", "leverage", "neff") %in% names(out$se)))
  expect_equal(nrow(out$se), length(out$vcov))
  expect_equal(sum(out$se$type == "HC0"), 1L)   # HC0 kept only once
  expect_equal(sum(out$se$type == "HC1"), 2L)   # one per n_eff
  expect_equal(sum(out$se$type == "HC2"), 2L)   # one per leverage
  expect_true(all(vapply(out$vcov, function(V) all(is.finite(V)), TRUE)))
  expect_true(all(c("neff_sum", "neff_kish", "n_wneg", "n_fallback") %in%
                    names(out$diagnostics)))
})


test_that("the one-step jackknife matches exact refits at moderate leverage", {
  data(cloud_point)
  fit <- gkrr(cloud_point ~ percentage_i8, data = cloud_point,
              sigma_method = "s2")
  jk  <- gkrr_jackknife(fit)

  expect_equal(nrow(jk), nrow(cloud_point))
  expect_true(all(jk$converged))
  ok <- is.finite(jk$rel_error) & !jk$fallback & jk$m < 0.9
  expect_lt(median(abs(jk$rel_error[ok])), 0.01)
  expect_lt(max(abs(jk$rel_error[ok])), 0.05)
})


test_that("sigma_method = 's1' is reproducible when a seed is supplied", {
  data(kootenay)
  a <- gkrr(newgate ~ libby, data = kootenay, sigma_method = "s1", seed = 1)
  b <- gkrr(newgate ~ libby, data = kootenay, sigma_method = "s1", seed = 1)
  c <- gkrr(newgate ~ libby, data = kootenay, sigma_method = "s1", seed = 2)

  expect_equal(a$gamma2, b$gamma2)
  expect_equal(coef(a), coef(b))
  expect_false(isTRUE(all.equal(a$gamma2, c$gamma2)))
})


test_that("the seed does not disturb the caller's random stream", {
  data(kootenay)
  set.seed(99); target <- runif(3)
  set.seed(99)
  invisible(gkrr(newgate ~ libby, data = kootenay,
                 sigma_method = "s1", seed = 7))
  expect_equal(runif(3), target)
})


test_that("sigma2_s1 honours its own seed argument", {
  set.seed(1)
  y <- rnorm(40); yhat <- y + rnorm(40, sd = 0.2)
  expect_equal(sigma2_s1(y, yhat, seed = 5), sigma2_s1(y, yhat, seed = 5))
})
