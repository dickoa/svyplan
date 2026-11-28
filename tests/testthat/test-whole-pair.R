## Whole sizes of an unequal two-occasion pair

test_that("the whole pair of n_change() round-trips at the overlap bound", {
  seen <- 0L
  for (ratio in c(1.25, 1.5, 2, 3)) {
    for (moe in seq(1, 3, by = 0.1)) {
      fit <- n_change(
        var = 100,
        moe = moe,
        ratio = ratio,
        overlap = 1 / ratio,
        overlap_cor = 0.5
      )
      whole <- as.integer(fit)
      expect_lte(1 / ratio, whole[2] / whole[1])
      back <- prec_change(fit, n = as.numeric(whole))
      expect_lte(back$moe, moe * (1 + 1e-9))
      expect_identical(summary(fit)$n$field, as.numeric(whole))
      expect_match(
        capture.output(print(fit))[2],
        sprintf("n = %d then %d", whole[1], whole[2]),
        fixed = TRUE
      )
      seen <- seen + 1L
    }
  }
  expect_identical(seen, 84L)
})

test_that("the whole pair of the power functions round-trips at the bound", {
  seen <- character()
  for (ratio in c(1.25, 1.5, 2)) {
    for (d in seq(0.05, 0.3, by = 0.025)) {
      ov <- 1 / ratio
      fm <- power_mean(
        effect = 10 * d,
        var = 100,
        ratio = ratio,
        overlap = ov,
        overlap_cor = 0.5
      )
      fp <- power_prop(
        p1 = 0.3,
        p2 = 0.3 + d,
        ratio = ratio,
        overlap = ov,
        overlap_cor = 0.5
      )
      for (fit in list(fm, fp)) {
        whole <- as.integer(fit)
        expect_lte(ov, whole[2] / whole[1])
        back <- if (identical(fit$type, "mean")) {
          power_mean(
            effect = 10 * d,
            var = 100,
            n = as.numeric(whole),
            power = NULL,
            overlap = ov,
            overlap_cor = 0.5
          )
        } else {
          power_prop(
            p1 = 0.3,
            p2 = 0.3 + d,
            n = as.numeric(whole),
            power = NULL,
            overlap = ov,
            overlap_cor = 0.5
          )
        }
        expect_gte(back$power, 0.8 - 1e-9)
        expect_match(
          capture.output(print(fit))[2],
          sprintf("= %d, .* = %d ", whole[1], whole[2])
        )
        seen <- c(seen, paste(fit$type, ratio, d))
      }
    }
  }
  expect_length(unique(seen), 2L * 3L * 11L)
})

test_that("an equal pair and a single size round as before", {
  fit <- n_change(var = 100, moe = 1.5, overlap = 0.5, overlap_cor = 0.5)
  expect_identical(as.integer(fit), as.integer(ceiling(fit$n)))
  expect_null(fit$n_int)
})

test_that("a frame-bound pair is the smallest whole pair that fits", {
  fit <- n_change(
    var = c(1, 0.25),
    N = 8,
    overlap = 0.25,
    ratio = 0.5,
    moe = 0.982
  )
  expect_identical(as.numeric(fit$n_int), c(3, 4))
  moe <- function(n) {
    prec_change(var = c(1, 0.25), n = n, N = 8, overlap = 0.25)$moe
  }
  expect_lte(moe(c(3, 4)), 0.982)
  expect_gt(moe(c(3, 3)), 0.982)
})

test_that("the whole pair near the frame bound matches enumeration", {
  ## Rung 2: every whole pair of a frame of N units. The rule is the
  ## smallest small size from its ceiling up, then the smallest partner.
  grid <- expand.grid(
    N = c(8, 20),
    ratio = c(0.5, 2),
    overlap = c(0.25, 0.5),
    rho = c(0, 0.8),
    var2 = c(0.25, 4),
    frac = c(0.9, 0.99),
    fun = c("n_change", "power_mean", "power_prop"),
    stringsAsFactors = FALSE
  )
  grid <- grid[grid$overlap <= 1 / grid$ratio, ]
  fits <- function(p, N, ov) {
    p[2] >= ov * p[1] - 1e-9 && p[2] + (1 - ov) * p[1] <= N + 1e-9
  }
  seen <- character()
  bound <- 0L
  none <- 0L
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    n1 <- g$frac * min(g$N, g$N * g$ratio, g$N / (1 + 1 / g$ratio - g$overlap))
    cont <- c(n1, n1 / g$ratio)
    if (g$fun == "n_change") {
      a <- list(
        var = c(1, g$var2),
        N = g$N,
        overlap = g$overlap,
        overlap_cor = g$rho
      )
      tgt <- do.call(prec_change, c(a, list(n = cont)))$moe
      solve <- function() {
        do.call(n_change, c(a, list(moe = tgt, ratio = g$ratio)))
      }
      meets <- function(p) {
        do.call(prec_change, c(a, list(n = p)))$moe <= tgt * (1 + 1e-9)
      }
    } else {
      a <- if (g$fun == "power_mean") {
        list(
          sd = sqrt(c(1, g$var2)),
          effect = 1.5,
          N = g$N,
          overlap = g$overlap,
          overlap_cor = g$rho
        )
      } else {
        list(
          p1 = 0.3,
          p2 = 0.3 + 0.2 * sqrt(g$var2),
          N = g$N,
          overlap = g$overlap,
          overlap_cor = g$rho / 2
        )
      }
      f <- match.fun(g$fun)
      tgt <- do.call(f, c(a, list(n = cont, power = NULL)))$power
      if (tgt > 0.999 || tgt < 0.1) {
        next
      }
      solve <- function() do.call(f, c(a, list(power = tgt, ratio = g$ratio)))
      meets <- function(p) {
        do.call(f, c(a, list(n = p, power = NULL)))$power >= tgt - 1e-9
      }
    }
    fit <- tryCatch(solve(), error = identity)
    n <- if (inherits(fit, "error")) cont else fit$n
    w <- ceiling(n - 1e-9)
    s <- which.min(n)
    l <- 3L - s
    oracle <- NULL
    for (sm in seq.int(w[s], w[l])) {
      for (bg in seq.int(sm, max(w[l], sm))) {
        p <- numeric(2)
        p[c(s, l)] <- c(sm, bg)
        if (fits(p, g$N, g$overlap) && meets(p)) {
          oracle <- p
          break
        }
      }
      if (!is.null(oracle)) break
    }
    label <- paste(g, collapse = " ")
    if (is.null(oracle)) {
      expect_error(
        solve(),
        "no whole pair of sizes within the frame",
        label = label
      )
      none <- none + 1L
    } else {
      expect_identical(as.numeric(fit$n_int), oracle, label = label)
    }
    if (!fits(w, g$N, g$overlap)) {
      bound <- bound + 1L
    }
    seen <- c(seen, label)
  }
  expect_length(unique(seen), 152L)
  expect_identical(c(bound, none), c(49L, 5L))
})

test_that("a power target from a whole first-occasion size keeps that size", {
  pa <- list(p1 = 0.3, p2 = 0.7, N = 20, overlap = 0.25, overlap_cor = 0)
  target <- do.call(
    power_prop,
    c(pa, list(n = c(9, 11.25), power = NULL))
  )$power
  fit <- do.call(power_prop, c(pa, list(power = target, ratio = 0.8)))
  expect_identical(fit$n, c(9, 11.25))
  expect_identical(as.numeric(fit$n_int), c(9, 12))
  past <- 0L
  seen <- 0L
  for (n1 in 3:15) {
    for (r in c(0.5, 0.75, 0.8, 1.25, 2)) {
      for (N in c(Inf, 60)) {
        n <- c(n1, n1 / r)
        if (any(n < 2)) {
          next
        }
        p <- power_prop(p1 = 0.3, p2 = 0.6, n = n, power = NULL, N = N)$power
        if (p > 0.999 || p < 0.06) {
          next
        }
        fit <- power_prop(p1 = 0.3, p2 = 0.6, power = p, ratio = r, N = N)
        past <- past + any(fit$n_int > ceiling(n - 1e-9))
        seen <- seen + 1L
      }
    }
  }
  expect_identical(c(seen, past), c(128L, 0L))
})

test_that("a whole pair stays within a fractional frame on each occasion", {
  ## Rung 2: every partner of the largest small size the frame holds.
  for (N in list(c(8.5, 21), c(8.5, Inf))) {
    a <- list(var = c(1, 1), N = N, overlap = 0)
    goal <- do.call(prec_change, c(a, list(n = c(8.4, 16.8))))$moe
    fit <- do.call(n_change, c(a, list(ratio = 0.5, moe = goal)))
    big <- 8:min(N[2], 400)
    meets <- vapply(
      big,
      function(b) {
        do.call(prec_change, c(a, list(n = c(8, b))))$moe <= goal * (1 + 1e-9)
      },
      logical(1)
    )
    expect_identical(as.numeric(fit$n_int), c(8, big[meets][1]))
    expect_no_error(do.call(prec_change, c(a, list(n = fit$n_int))))
  }
  N <- c(8.5, 21)
  target <- power_mean(
    var = 1,
    effect = 0.4,
    n = c(8.4, 16.8),
    N = N,
    power = NULL
  )$power
  fit <- power_mean(var = 1, effect = 0.4, ratio = 0.5, N = N, power = target)
  expect_identical(as.numeric(fit$n_int), c(8, 19))
  expect_gte(
    power_mean(var = 1, effect = 0.4, n = fit$n_int, N = N, power = NULL)$power,
    target - 1e-9
  )
})

test_that("a whole size stays within a large fractional frame", {
  ## Oracle: the frame's whole count, and the target read back at the field
  ## pair. A relative tolerance once let 2e9 + 1 units into 2e9 + 0.5.
  N <- c(2e9 + 0.5, 2e10)
  goal <- prec_change(var = 1, N = N, n = c(2e9 + 0.4, 4e9 + 0.8))$moe
  fit <- n_change(var = 1, N = N, ratio = 0.5, moe = goal)
  expect_lte(fit$n_int[1L], 2e9)
  expect_lte(prec_change(var = 1, N = N, n = fit$n_int)$moe, goal * (1 + 1e-9))
  expect_error(
    .check_gross_n(2e9 + 1, 2e9 + 0.5, whole = TRUE),
    "exceeds the population"
  )
  expect_error(
    n_change(
      var = 1,
      N = N,
      ratio = 1,
      moe = prec_change(var = 1, N = N, n = c(2e9 + 0.1, 2e9 + 0.1))$moe
    ),
    "holds only before rounding up"
  )
  expect_identical(
    .whole_floor(c(2e9 + 0.5, 10.5, 1000 - 1e-10, Inf)),
    c(2e9, 10, 1000, Inf)
  )
})

test_that("a single size the frame holds only before rounding up is refused", {
  ## Oracle: the assessment refuses 11 units from N = 10.5.
  N <- 10.5
  expect_error(prec_mean(var = 1, N = N, n = 11), "exceeds the population")
  calls <- list(
    function() {
      n_mean(var = 1, N = N, moe = prec_mean(var = 1, N = N, n = 10.1)$moe)
    },
    function() {
      n_prop(p = 0.3, N = N, moe = prec_prop(p = 0.3, N = N, n = 10.1)$moe)
    },
    function() {
      n_prop(p = 0.3, N = N, rmoe = prec_prop(p = 0.3, N = N, n = 10.1)$rmoe)
    },
    function() {
      a <- list(r = 2, cv_num = 0.5, cv_den = 0.4, component_cor = 0.3, N = N)
      do.call(
        n_ratio,
        c(a, list(cv = do.call(prec_ratio, c(a, list(n = 10.1)))$cv))
      )
    }
  )
  for (f in calls) {
    expect_error(f(), "holds only before rounding up")
  }
  expect_identical(
    as.integer(n_mean(
      var = 1,
      N = 12,
      moe = prec_mean(var = 1, N = 12, n = 10.1)$moe
    )),
    11L
  )
})

test_that("the census snap keeps a size the whole frame holds", {
  ## Oracle: the target read back at the whole size, below the frame's
  ## whole count. An integer frame keeps its census.
  N <- 2e8 + 0.5
  goal <- prec_mean(var = 1, N = N, n = 2e8 - 0.1)$moe
  fit <- n_mean(var = 1, N = N, moe = goal)
  expect_identical(as.integer(fit), 200000000L)
  expect_lte(prec_mean(var = 1, N = N, n = as.integer(fit))$moe, goal)
  census <- suppressWarnings(
    n_mean(
      var = 1,
      N = 1000,
      moe = prec_mean(var = 1, N = 1000, n = 999.99999)$moe
    )
  )
  expect_identical(census$n, 1000)
})

test_that("a whole size within rounding of the frame's whole count is kept", {
  ## Oracle: the whole size the target was read from. A round trip landing
  ## a hair above it was once snapped to the census and refused.
  seen <- 0L
  for (cap in c(1e4, 1e6, 98765432)) {
    for (frac in c(1e-4, 0.01, 0.3, 0.9)) {
      for (resp in c(0.6, 1)) {
        a <- list(n = cap, N = cap + frac, resp_rate = resp, deff = 1.23)
        for (type in c("mean", "prop", "ratio")) {
          z <- switch(
            type,
            mean = list(var = 1.137),
            prop = list(p = 0.29),
            ratio = list(r = 2, cv_num = 0.5, cv_den = 0.4, component_cor = 0.3)
          )
          goal <- do.call(match.fun(paste0("prec_", type)), c(a, z))$moe
          fit <- suppressWarnings(do.call(
            match.fun(paste0("n_", type)),
            c(a[setdiff(names(a), "n")], z, list(moe = goal))
          ))
          expect_lte(as.integer(fit), cap)
          seen <- seen + 1L
        }
      }
    }
  }
  expect_identical(seen, 72L)
})
