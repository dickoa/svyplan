## The unit relvariance of a clustered sample

# Rung 3. A pooled variance drops the variance of the mean, so it ran 13%
# low on these frames. 200 PSUs keep the first-stage fraction small.
test_that(
  "a two-stage sample's unit_relvar and var_ratio are unbiased",
  quiet_unidentified({
    set.seed(11)
    fr <- expand.grid(k = 1:100, psu = 1:200)
    fr$y <- 50 + rnorm(200, 0, 8)[fr$psu] + rnorm(nrow(fr), 0, 6)
    by <- split(fr, fr$psu)
    truth <- varcomp(y ~ psu, data = fr)
    est <- t(vapply(
      seq_len(400),
      function(r) {
        set.seed(900 + r)
        s <- do.call(
          rbind,
          lapply(sample(200, 5), function(i) {
            u <- by[[i]][sample(100, 20), ]
            u$w <- 5
            u
          })
        )
        v <- varcomp(y ~ psu, data = s, weights = ~w)
        c(v$unit_relvar, v$var_ratio)
      },
      numeric(2)
    ))
    z <- (mean(est[, 1]) - truth$unit_relvar) / (sd(est[, 1]) / 20)
    expect_lt(abs(z), 4)
    expect_lt(abs(mean(est[, 2]) / truth$var_ratio - 1), 0.01)
  })
)

test_that("a three-stage sample's unit_relvar is unbiased", {
  set.seed(12)
  fr <- expand.grid(k = 1:10, ssu = 1:10, psu = 1:200)
  fr$y <- 50 +
    rnorm(200, 0, 8)[fr$psu] +
    rnorm(2000, 0, 4)[(fr$psu - 1) * 10 + fr$ssu] +
    rnorm(nrow(fr), 0, 4)
  by <- split(fr, fr$psu)
  truth <- suppressWarnings(varcomp(y ~ psu / ssu, data = fr))
  est <- vapply(
    seq_len(400),
    function(r) {
      set.seed(700 + r)
      s <- do.call(
        rbind,
        lapply(sample(200, 5), function(i) {
          u <- by[[i]][by[[i]]$ssu %in% sample(10, 4), ]
          u <- u[unlist(lapply(split(seq_len(nrow(u)), u$ssu), sample, 5)), ]
          u$w2 <- 2.5
          u$w3 <- 2
          u
        })
      )
      suppressWarnings(varcomp(
        y ~ psu / ssu,
        data = s,
        weights = ~ w2 + w3
      ))$unit_relvar
    },
    numeric(1)
  )
  z <- (mean(est) - truth$unit_relvar) / (sd(est) / 20)
  expect_lt(abs(z), 4)
})
