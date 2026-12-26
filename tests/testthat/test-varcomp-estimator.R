## Components of the ratio estimator beside the expansion estimator

.unequal_frame <- function(seed = 11, A = 40) {
  set.seed(seed)
  Ni <- sample(8:79, A, replace = TRUE)
  pop <- lapply(Ni, function(n) rnorm(n, mean = 0.4 * n, sd = 5))
  data.frame(y = unlist(pop), psu = rep(seq_len(A), Ni))
}

## The with-replacement relvariance of each estimator at a common take
.closed_form <- function(fr, a, m, ratio) {
  pop <- split(fr$y, fr$psu)
  A <- length(pop)
  Ni <- lengths(pop)
  ti <- vapply(pop, sum, 0)
  tU <- sum(ti)
  S2 <- vapply(pop, var, 0)
  spread <- if (ratio) sum((ti - Ni * tU / sum(Ni))^2) / (A - 1) else var(ti)
  (A^2 * spread / a + A * sum(Ni^2 * S2) / (a * m)) / tU^2
}

test_that("each estimator's components reproduce its closed form", {
  fr <- .unequal_frame()
  expansion <- varcomp(y ~ psu, data = fr, estimator = "expansion")
  ratio <- varcomp(y ~ psu, data = fr, estimator = "ratio")
  expect_identical(expansion$estimator, "expansion")
  expect_identical(ratio$estimator, "ratio")
  for (design in list(c(8, 5), c(15, 3))) {
    expect_equal(
      prec_cluster(n = design, icc = expansion)$cv^2,
      .closed_form(fr, design[1], design[2], ratio = FALSE),
      tolerance = 1e-10
    )
    expect_equal(
      prec_cluster(n = design, icc = ratio)$cv^2,
      .closed_form(fr, design[1], design[2], ratio = TRUE),
      tolerance = 1e-10
    )
  }
  expect_lt(ratio$between_relvar, expansion$between_relvar)
  expect_equal(ratio$within_relvar, expansion$within_relvar)
  expect_equal(ratio$unit_relvar, expansion$unit_relvar)

  vec <- varcomp(fr$y, stage_id = list(fr$psu), estimator = "ratio")
  expect_equal(vec$between_relvar, ratio$between_relvar)
})

test_that("the estimators agree at equal sizes and under size-proportional draws", {
  set.seed(3)
  eq <- data.frame(psu = rep(1:20, each = 10))
  eq$y <- 5 + rep(rnorm(20), each = 10) + rnorm(200)
  a <- varcomp(y ~ psu, data = eq, estimator = "expansion")
  b <- varcomp(y ~ psu, data = eq, estimator = "ratio")
  expect_equal(b$between_relvar, a$between_relvar, tolerance = 1e-12)
  expect_equal(b$icc, a$icc, tolerance = 1e-12)

  fr <- .unequal_frame()
  fr$pp <- ave(fr$y, fr$psu, FUN = length) / nrow(fr)
  a <- varcomp(y ~ psu, data = fr, prob = ~pp, estimator = "expansion")
  b <- varcomp(y ~ psu, data = fr, prob = ~pp, estimator = "ratio")
  expect_equal(b$between_relvar, a$between_relvar, tolerance = 1e-10)
  expect_equal(b$icc, a$icc, tolerance = 1e-10)
})

test_that("three stages, strata and weights support the ratio estimator", {
  fr <- .unequal_frame()
  fr$ssu <- ave(seq_along(fr$y), fr$psu, FUN = function(i) {
    (seq_along(i) - 1) %/% 4
  })
  two <- varcomp(y ~ psu, data = fr, estimator = "ratio")
  three <- varcomp(y ~ psu / ssu, data = fr, estimator = "ratio")
  expect_equal(three$between_relvar, two$between_relvar, tolerance = 1e-12)
  expect_identical(three$estimator, "ratio")
  expect_lt(
    three$within_relvar[["within_relvar_1"]],
    varcomp(y ~ psu / ssu, data = fr, estimator = "expansion")$within_relvar[[
      "within_relvar_1"
    ]]
  )

  fr$st <- ifelse(fr$psu <= 20, "a", "b")
  by_stratum <- varcomp(y ~ psu, data = fr, strata = ~st, estimator = "ratio")
  expect_identical(by_stratum$estimator, "ratio")
  expect_equal(
    by_stratum$strata$icc_1[1],
    varcomp(y ~ psu, data = fr[fr$st == "a", ], estimator = "ratio")$icc
  )

  set.seed(5)
  kept <- unlist(lapply(split(seq_len(nrow(fr)), fr$psu), function(i) {
    i[sort(sample.int(length(i), ceiling(length(i) / 2)))]
  }))
  sub <- fr[kept, ]
  sub$w <- ave(fr$y, fr$psu, FUN = length)[kept] /
    ave(sub$y, sub$psu, FUN = length)
  weighted <- varcomp(y ~ psu, data = sub, weights = ~w, estimator = "ratio")
  expect_identical(weighted$input, "weighted")
  sub$z <- sub$y - sum(sub$w * sub$y) / sum(sub$w)
  centered <- suppressWarnings(varcomp(
    z ~ psu,
    data = sub,
    weights = ~w,
    estimator = "expansion"
  ))
  expect_equal(weighted$icc, centered$icc, tolerance = 1e-10)
  expect_equal(weighted$var_ratio, centered$var_ratio, tolerance = 1e-10)
})

test_that("a survey design passes the estimator through", {
  skip_if_not_installed("survey")
  fr <- .unequal_frame()
  fr$w <- 1
  design <- survey::svydesign(ids = ~psu, weights = ~w, data = fr)
  expect_equal(
    varcomp(design, ~y, estimator = "ratio")$icc,
    varcomp(y ~ psu, data = fr, estimator = "ratio")$icc,
    tolerance = 1e-10
  )
})

test_that("the estimator is named in the print and is an error for a derived icc", {
  fr <- .unequal_frame()
  for (e in c("ratio", "expansion")) {
    out <- capture.output(print(varcomp(y ~ psu, data = fr, estimator = e)))
    expect_match(out, paste(e, "estimator"), fixed = TRUE, all = FALSE)
  }
  out <- capture.output(print(varcomp(deff = 2, take = 10)))
  expect_no_match(out, "estimator", fixed = TRUE)
  for (e in c("ratio", "expansion")) {
    expect_error(
      varcomp(deff = 2, take = 10, estimator = e),
      "without 'estimator'"
    )
  }
  expect_true(is.na(varcomp(deff = 2, take = 10)$estimator))
  expect_error(
    varcomp(y ~ psu, data = fr, estimator = "mean"),
    "'estimator' must be one of"
  )
})

test_that("every data interface plans a ratio by default", {
  fr <- .unequal_frame()
  ratio <- varcomp(y ~ psu, data = fr, estimator = "ratio")
  by_default <- list(
    varcomp(y ~ psu, data = fr),
    varcomp(fr$y, stage_id = list(fr$psu))
  )
  for (vc in by_default) {
    expect_identical(vc$estimator, "ratio")
    expect_equal(vc$icc, ratio$icc, tolerance = 1e-12)
  }
  skip_if_not_installed("survey")
  design <- survey::svydesign(ids = ~psu, weights = rep(1, nrow(fr)), data = fr)
  expect_identical(varcomp(design, ~y)$estimator, "ratio")
})

## Rung 2. Every sample of 6 PSUs of 14 is enumerated. The variance of the
## subsampling is added in closed form, given the PSUs.
test_that("the default plan has the exact cv of a mean and expansion that of a total", {
  set.seed(4)
  A <- 14
  a <- 6
  m <- 8
  Ni <- round(seq(40, 100, length.out = A))
  pop <- Map(function(n, u) 50 + u + rnorm(n, 0, 15), Ni, rnorm(A, 0, 5))
  fr <- data.frame(y = unlist(pop), psu = rep(seq_len(A), Ni))
  ybar <- vapply(pop, mean, 0)
  noise <- (1 / m - 1 / Ni) * vapply(pop, var, 0)
  picks <- utils::combn(A, a)
  exact <- apply(picks, 2, function(k) {
    share <- Ni[k] / sum(Ni[k])
    c(
      (sum(share * ybar[k]) - mean(fr$y))^2 + sum(share^2 * noise[k]),
      (A / a * sum(Ni[k] * ybar[k]) - sum(fr$y))^2 +
        (A / a)^2 * sum(Ni[k]^2 * noise[k])
    )
  })
  cv_mean <- sqrt(mean(exact[1, ])) / mean(fr$y)
  cv_total <- sqrt(mean(exact[2, ])) / sum(fr$y)
  planned <- function(vc) {
    prec_cluster(n = c(a, m), icc = vc, N = c(A, sum(Ni)))$cv
  }
  expect_equal(planned(varcomp(y ~ psu, data = fr)), cv_mean, tolerance = 0.01)
  expect_equal(
    planned(varcomp(y ~ psu, data = fr, estimator = "expansion")),
    cv_total,
    tolerance = 0.01
  )
  expect_gt(cv_total, 1.8 * cv_mean)
})
