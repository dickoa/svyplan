## Whether a sample identifies a between component

vi_frame <- function(icc, A = 200, M = 100, seed = 1) {
  set.seed(seed)
  fr <- data.frame(psu = rep(seq_len(A), each = M))
  fr$y <- 10 + rnorm(A, 0, sqrt(icc))[fr$psu] + rnorm(A * M, 0, sqrt(1 - icc))
  fr
}
vi_sample <- function(fr, seed, a, b, M = 100) {
  set.seed(seed)
  rows <- split(seq_len(nrow(fr)), fr$psu)
  s <- fr[
    unlist(lapply(sample(length(rows), a), function(i) sample(rows[[i]], b))),
  ]
  s$w <- M / b
  s
}

test_that("the noise share and threshold of a two-stage sample are their definitions", {
  s <- vi_sample(vi_frame(0.05), 3, a = 10, b = 5)
  vc <- quiet_unidentified(varcomp(y ~ psu, data = s, weights = ~w))
  t_i <- tapply(s$w * s$y, s$psu, sum)
  M_i <- tapply(s$w, s$psu, sum)
  n_i <- tapply(s$y, s$psu, length)
  noise <- M_i^2 * (1 - n_i / M_i) * tapply(s$y, s$psu, var) / n_i
  d <- vc$diagnostics
  expect_identical(d$stage, "psu")
  expect_equal(d$noise_share, mean(noise) / var(t_i), tolerance = 1e-12)
  expect_equal(d$threshold, 1 / qf(0.95, 9, sum(n_i - 1)), tolerance = 1e-12)
  expect_identical(d$identified, d$noise_share <= d$threshold)
})

test_that("the unfloored value is between_relvar while the floor is slack", {
  s <- vi_sample(vi_frame(0.2), 4, a = 30, b = 20)
  expect_no_warning(vc <- varcomp(y ~ psu, data = s, weights = ~w))
  expect_true(vc$diagnostics$identified)
  expect_equal(vc$diagnostics$unfloored, vc$between_relvar, tolerance = 1e-12)
})

test_that("a floored sample keeps its negative estimate and warns", {
  fr <- vi_frame(0)
  seeds <- 1:40
  floored <- Filter(
    function(seed) {
      vc <- quiet_unidentified(
        varcomp(
          y ~ psu,
          data = vi_sample(fr, seed, a = 10, b = 5),
          weights = ~w
        )
      )
      vc$diagnostics$noise_share > 1
    },
    seeds
  )
  expect_gt(length(floored), 0)
  s <- vi_sample(fr, floored[1], a = 10, b = 5)
  w <- expect_warning(
    vc <- varcomp(y ~ psu, data = s, weights = ~w),
    class = "svyplan_warning_component_unidentified"
  )
  expect_match(conditionMessage(w), "floored, and 'icc' is 0")
  expect_identical(vc$between_relvar, 0)
  expect_identical(vc$icc, 0)
  expect_lt(vc$diagnostics$unfloored, 0)
  expect_false(vc$diagnostics$identified)
})

test_that("an unidentified sample that is not floored warns without the floor sentence", {
  fr <- vi_frame(0.05)
  for (seed in 1:40) {
    s <- vi_sample(fr, seed, a = 10, b = 5)
    vc <- quiet_unidentified(varcomp(y ~ psu, data = s, weights = ~w))
    d <- vc$diagnostics
    if (!d$identified && d$noise_share <= 1) break
  }
  expect_false(d$identified)
  w <- expect_warning(
    varcomp(y ~ psu, data = s, weights = ~w),
    class = "svyplan_warning_component_unidentified"
  )
  expect_match(
    conditionMessage(w),
    "between-PSU component is not identified from this sample"
  )
  expect_no_match(conditionMessage(w), "floored")
  expect_equal(vc$diagnostics$unfloored, vc$between_relvar, tolerance = 1e-12)
})

test_that("a frame and a derived icc have no diagnostics", {
  fr <- vi_frame(0.05, A = 20, M = 10)
  expect_no_warning(vc <- varcomp(y ~ psu, data = fr))
  expect_null(vc$diagnostics)
  expect_null(varcomp(deff = 1.8, take = 20)$diagnostics)
})

test_that("a PPS sample reports the same pair", {
  fr <- vi_frame(0.2, A = 60, M = 100)
  s <- vi_sample(fr, 5, a = 20, b = 20)
  s$pp <- 1 / 20
  expect_no_warning(vc <- varcomp(y ~ psu, data = s, prob = ~pp, weights = ~w))
  expect_true(vc$diagnostics$identified)
  expect_equal(vc$diagnostics$unfloored, vc$between_relvar, tolerance = 1e-12)
})

test_that("a three-stage sample reports both stages on their degrees of freedom", {
  set.seed(11)
  fr <- expand.grid(k = 1:20, ssu = 1:20, psu = 1:40)
  fr$y <- 50 +
    rnorm(40, 0, 3)[fr$psu] +
    rnorm(800, 0, 8)[(fr$psu - 1) * 20 + fr$ssu] +
    rnorm(nrow(fr), 0, 3)
  set.seed(7)
  s <- do.call(
    rbind,
    lapply(sample(40, 10), function(i) {
      do.call(
        rbind,
        lapply(sample(20, 2), function(j) {
          u <- fr[fr$psu == i & fr$ssu == j, ][sample(20, 10), ]
          u$w2 <- 10
          u$w3 <- 2
          u
        })
      )
    })
  )
  vc <- quiet_unidentified(varcomp(
    y ~ psu / ssu,
    data = s,
    weights = ~ w2 + w3
  ))
  d <- vc$diagnostics
  expect_identical(d$stage, c("psu", "ssu"))
  expect_equal(
    d$threshold,
    1 / qf(0.95, c(9, 10), c(10, 180)),
    tolerance = 1e-12
  )
  s$w <- s$w2 * s$w3
  one <- quiet_unidentified(varcomp(y ~ psu / ssu, data = s, weights = ~w))
  expect_equal(
    one$diagnostics$threshold[1],
    1 / qf(0.95, 9, 180),
    tolerance = 1e-12
  )
})

test_that("a stratified sample warns once per stage and names its strata", {
  s1 <- vi_sample(vi_frame(0), 2, a = 10, b = 5)
  s1$st <- "weak"
  s2 <- vi_sample(vi_frame(0.2), 4, a = 30, b = 20)
  s2$st <- "strong"
  s <- rbind(s1, s2)
  s$psu <- paste(s$st, s$psu)
  warnings <- list()
  vc <- withCallingHandlers(
    varcomp(y ~ psu, data = s, weights = ~w, strata = ~st),
    svyplan_warning_component_unidentified = function(w) {
      warnings[[length(warnings) + 1L]] <<- w
      invokeRestart("muffleWarning")
    }
  )
  d <- vc$diagnostics
  expect_identical(d$stratum, c("weak", "strong"))
  expect_identical(d$identified, c(FALSE, TRUE))
  expect_length(warnings, 1L)
  expect_match(conditionMessage(warnings[[1]]), "in stratum 'weak'")
})

## The rule is a 5% test, so with no between variance it fires in about 95%
## of samples, and on a strongly clustered frame it does not fire.
test_that("the rule fires on a frame without clustering and not on a clustered one", {
  rate <- function(fr, a, b) {
    mean(vapply(
      1:60,
      function(seed) {
        vc <- quiet_unidentified(
          varcomp(y ~ psu, data = vi_sample(fr, seed, a, b), weights = ~w)
        )
        !vc$diagnostics$identified
      },
      logical(1)
    ))
  }
  expect_gt(rate(vi_frame(0), a = 20, b = 10), 0.85)
  expect_identical(rate(vi_frame(0.2), a = 30, b = 20), 0)
})

test_that("the SSU component is floored once, as its diagnostic reads it", {
  ## Rung 3, band fixed in advance: on a frame with no SSU effect the mean
  ## of within_relvar_1 over 300 samples lies within 15% of the frame value.
  A <- 20
  B <- 10
  C <- 10
  set.seed(1)
  fr <- expand.grid(el = 1:C, ssu = 1:B, psu = 1:A)
  fr$y <- 50 + rnorm(A)[fr$psu] + rnorm(nrow(fr), 0, 3)
  truth <- varcomp(y ~ psu / ssu, data = fr)
  key <- split(seq_len(nrow(fr)), list(fr$ssu, fr$psu))
  out <- t(vapply(
    seq_len(300),
    function(i) {
      rows <- unlist(lapply(sample(A, 10), function(p) {
        lapply(sample(B, 3), function(b) {
          sample(key[[paste(b, p, sep = ".")]], 4)
        })
      }))
      smp <- fr[rows, ]
      smp$w2 <- B / 3
      smp$w3 <- C / 4
      v <- suppressWarnings(varcomp(
        y ~ psu / ssu,
        data = smp,
        weights = ~ w2 + w3
      ))
      d <- v$diagnostics[v$diagnostics$stage == "ssu", ]
      c(v$within_relvar[[1]], d$noise_share, v$icc[[2]])
    },
    numeric(3)
  ))
  expect_lt(abs(mean(out[, 1]) / truth$within_relvar[[1]] - 1), 0.15)
  expect_identical(out[, 2] >= 1, out[, 3] == 0)
  expect_gt(sum(out[, 3] == 0), 10)
})
