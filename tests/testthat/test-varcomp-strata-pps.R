## The stratum rows of a PPS sample

# Two strata of 100 PSUs, half of 10 units around 10 and half of 100 units
# around 100, so the large PSUs dominate a PPS draw.
pps_frame <- function(seed) {
  set.seed(seed)
  do.call(
    rbind,
    lapply(c("A", "B"), function(s) {
      size <- rep(c(10, 100), each = 50)
      do.call(
        rbind,
        lapply(seq_along(size), function(i) {
          data.frame(
            stratum = s,
            psu = paste0(s, i),
            M = size[i],
            y = rnorm(size[i], if (size[i] == 10) 10 else 100, 8)
          )
        })
      )
    })
  )
}
pps_sample <- function(pop, seed, m = 40, take = 5) {
  set.seed(seed)
  do.call(
    rbind,
    lapply(split(pop, pop$stratum), function(p) {
      sizes <- tapply(p$M, p$psu, `[`, 1)
      pick <- sample(names(sizes), m, replace = TRUE, prob = sizes)
      out <- do.call(
        rbind,
        lapply(seq_along(pick), function(k) {
          u <- p[p$psu == pick[k], ]
          u <- u[sample(nrow(u), take), ]
          u$draw <- paste(pick[k], k)
          u$w2 <- u$M[1] / take
          u
        })
      )
      out$prob <- out$M / sum(tapply(out$M, out$draw, `[`, 1))
      out
    })
  )
}

# Rung 2. On the complete frame each row is the stratum's own mean and sd.
test_that("a frame's stratum rows are the stratum mean and sd", {
  pop <- pps_frame(1)
  pop$prob <- pop$M / 5500
  vc <- varcomp(y ~ psu, data = pop, prob = ~prob, strata = ~stratum)
  for (s in c("A", "B")) {
    y <- pop$y[pop$stratum == s]
    row <- vc$strata[vc$strata$stratum == s, ]
    expect_equal(row$mean, mean(y), tolerance = 1e-12)
    expect_equal(row$sd, sd(y), tolerance = 1e-12)
  }
})

test_that("a sample's stratum row agrees with its own unit_relvar", {
  sam <- pps_sample(pps_frame(1), 2)
  fits <- list(
    formula = varcomp(
      y ~ draw,
      data = sam,
      prob = ~prob,
      weights = ~w2,
      strata = ~stratum
    ),
    vector = varcomp(
      sam$y,
      stage_id = list(sam$draw),
      prob = sam$prob,
      weights = sam$w2,
      strata = sam$stratum
    )
  )
  if (requireNamespace("survey", quietly = TRUE)) {
    d <- survey::svydesign(
      ids = ~draw,
      strata = ~stratum,
      weights = ~w2,
      data = sam
    )
    fits$design <- varcomp(d, ~y, prob = sam$prob, weights = ~w2)
  }
  for (nm in names(fits)) {
    st <- fits[[nm]]$strata
    expect_equal(
      st$sd^2 / st$mean^2,
      st$unit_relvar,
      tolerance = 1e-12,
      info = nm
    )
    expect_equal(st, fits$formula$strata, info = nm)
  }
  expect_length(fits, 3L)
})

# Rung 3. Over 200 samples the row mean and variance sit within 4 Monte
# Carlo standard errors of the frame's. The within weight alone was off by
# about 190 of them.
test_that(
  "a PPS sample's stratum mean and variance are unbiased",
  quiet_unidentified({
    pop <- pps_frame(1)
    a <- pop[pop$stratum == "A", ]
    est <- t(vapply(
      seq_len(200),
      function(r) {
        row <- varcomp(
          y ~ draw,
          data = pps_sample(a, 1000 + r),
          prob = ~prob,
          weights = ~w2,
          strata = ~stratum
        )$strata
        c(row$mean, row$sd^2)
      },
      numeric(2)
    ))
    z <- (colMeans(est) - c(mean(a$y), var(a$y))) /
      (apply(est, 2, sd) / sqrt(nrow(est)))
    expect_true(all(abs(z) < 4))
  })
)

test_that("a survey.design reads prob from its own variables", {
  skip_if_not_installed("survey")
  sam <- pps_sample(pps_frame(1), 2)
  d <- survey::svydesign(
    ids = ~draw,
    strata = ~stratum,
    weights = ~w2,
    data = sam
  )
  expect_equal(
    varcomp(d, ~y, prob = ~prob, weights = ~w2),
    varcomp(d, ~y, prob = sam$prob, weights = ~w2)
  )
  expect_error(
    varcomp(d, ~y, prob = ~nothere, weights = ~w2),
    "variable 'nothere' not found in design variables"
  )
})
