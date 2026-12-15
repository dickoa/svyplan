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
      expect_identical(summary(fit)$n$integer, as.numeric(whole))
      expect_identical(
        capture.output(print(fit))[2],
        sprintf("  n            %d then %d", whole[1], whole[2])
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
        out <- capture.output(print(fit))
        expect_match(out[2L], sprintf("^  n1 +%d$", whole[1L]))
        expect_match(out[3L], sprintf("^  n2 +%d$", whole[2L]))
        seen <- c(seen, paste(fit$type, ratio, d))
      }
    }
  }
  expect_length(unique(seen), 2L * 3L * 11L)
})

test_that("an equal pair and a single size round as before", {
  fit <- n_change(var = 100, moe = 1.5, overlap = 0.5, overlap_cor = 0.5)
  expect_identical(as.integer(fit), as.integer(ceiling(fit$n)))
  expect_identical(fit$integer$n, ceiling(fit$n))
})

## The continuous pair is (2.76, 5.52). The partner's whole size 6 needs
## 8.25 distinct units of a frame of 8, so the pair takes the largest
## partner the frame holds, and keeps as much of the ratio as it can.
test_that("a frame-bound pair takes the largest partner the frame holds", {
  fit <- n_change(
    var = c(1, 0.25),
    N = 8,
    overlap = 0.25,
    ratio = 0.5,
    moe = 0.982
  )
  expect_identical(as.numeric(fit$integer$n), c(3, 5))
  moe <- function(n) {
    prec_change(var = c(1, 0.25), n = n, N = 8, overlap = 0.25)$moe
  }
  expect_lte(moe(c(3, 5)), 0.982)
  expect_error(moe(c(3, 6)), "finite population overlap is infeasible")
})

test_that("the whole pair near the frame bound matches enumeration", {
  ## Rung 2: every whole pair of a frame of N units. The rule is the
  ## smallest small size from its ceiling up, then the smallest partner
  ## from its own size rounded up, or the largest the frame takes below
  ## it. When no such pair meets the target, the largest small size below
  ## the ceiling with any partner the frame takes.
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
        isTRUE(tryCatch(
          do.call(prec_change, c(a, list(n = p)))$moe <= tgt * (1 + 1e-9),
          error = function(e) FALSE
        ))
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
        isTRUE(tryCatch(
          do.call(f, c(a, list(n = p, power = NULL)))$power >= tgt - 1e-9,
          error = function(e) FALSE
        ))
      }
    }
    fit <- tryCatch(solve(), error = identity)
    n <- if (inherits(fit, "error")) cont else fit$n
    w <- ceiling(n - 1e-9)
    s <- which.min(n)
    l <- 3L - s
    at <- function(sm, bg) {
      p <- numeric(2)
      p[c(s, l)] <- c(sm, bg)
      p
    }
    oracle <- NULL
    for (sm in seq.int(w[s], w[l])) {
      if (!fits(at(sm, sm), g$N, g$overlap)) {
        break
      }
      base <- max(sm, min(w[l], floor(g$N)))
      while (!fits(at(sm, base), g$N, g$overlap)) {
        base <- base - 1
      }
      for (bg in seq.int(base, max(base, floor(g$N)))) {
        p <- at(sm, bg)
        if (fits(p, g$N, g$overlap) && meets(p)) {
          oracle <- p
          break
        }
      }
      if (!is.null(oracle)) break
    }
    for (sm in rev(seq_len(w[s] - 1))) {
      if (!is.null(oracle)) {
        break
      }
      for (bg in seq.int(sm, floor(g$N))) {
        p <- at(sm, bg)
        if (fits(p, g$N, g$overlap) && meets(p)) {
          oracle <- p
          break
        }
      }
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
      expect_identical(as.numeric(fit$integer$n), oracle, label = label)
    }
    if (!fits(w, g$N, g$overlap)) {
      bound <- bound + 1L
    }
    seen <- c(seen, label)
  }
  expect_length(unique(seen), 152L)
  expect_identical(c(bound, none), c(49L, 3L))
})

test_that("a power target from a whole first-occasion size keeps that size", {
  pa <- list(p1 = 0.3, p2 = 0.7, N = 20, overlap = 0.25, overlap_cor = 0)
  target <- do.call(
    power_prop,
    c(pa, list(n = c(9, 11.25), power = NULL))
  )$power
  fit <- do.call(power_prop, c(pa, list(power = target, ratio = 0.8)))
  expect_identical(fit$n, c(9, 11.25))
  expect_identical(as.numeric(fit$integer$n), c(9, 12))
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
        past <- past + any(fit$integer$n > ceiling(n - 1e-9))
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
    expect_identical(as.numeric(fit$integer$n), c(8, big[meets][1]))
    expect_no_error(do.call(prec_change, c(a, list(n = fit$integer$n))))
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
  expect_identical(as.numeric(fit$integer$n), c(8, 19))
  expect_gte(
    power_mean(
      var = 1,
      effect = 0.4,
      n = fit$integer$n,
      N = N,
      power = NULL
    )$power,
    target - 1e-9
  )
})

test_that("a whole size stays within a large fractional frame", {
  ## Oracle: the frame's whole count, and the target read back at the field
  ## pair. A relative tolerance once let 2e9 + 1 units into 2e9 + 0.5.
  N <- c(2e9 + 0.5, 2e10)
  goal <- prec_change(var = 1, N = N, n = c(2e9 + 0.4, 4e9 + 0.8))$moe
  fit <- n_change(var = 1, N = N, ratio = 0.5, moe = goal)
  expect_lte(fit$integer$n[1L], 2e9)
  expect_lte(
    prec_change(var = 1, N = N, n = fit$integer$n)$moe,
    goal * (1 + 1e-9)
  )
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
    "contains only before rounding up"
  )
  expect_identical(
    .whole_floor(c(2e9 + 0.5, 10.5, 1000 - 1e-10, Inf)),
    c(2e9, 10, 1000, Inf)
  )
})

test_that("a single size the frame contains only before rounding up is an error", {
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
    expect_error(f(), "contains only before rounding up")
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

## Whole pairs with no frame cap, and power_did()

## With N infinite the partner search stopped at the partner's ceiling
## whenever the small size sat at its own, so n_change(var = c(1000, 10),
## ratio = 2) was refused while (802, 401) meets the target. The pair also
## dropped the requested ratio for an equal pair when that pair met the
## target, as (922, 922) for a continuous (921.95, 1843.90). power_did()
## rounded each size up on its own and failed on a fractional frame.
## Rung 2: the rule of the enumeration above, with fits and meets read
## through the public precision and power functions.
test_that("a whole pair with no frame cap matches enumeration", {
  grid <- expand.grid(
    fun = c("n_change", "power_mean", "power_prop", "power_did"),
    N = c(Inf, 300),
    ratio = c(0.5, 1.5, 2),
    overlap = c(0, 0.5),
    rho = c(0.5, 0.9),
    vr = c(0.01, 1),
    stringsAsFactors = FALSE
  )
  grid <- grid[is.infinite(grid$N) | grid$fun == "power_did", ]
  seen <- character()
  kept <- 0L
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    n2 <- if (is.finite(g$N)) 60.37 else 400.49
    cont <- c(g$ratio * n2, n2)
    if (g$fun == "n_change") {
      a <- list(
        var = c(1000, 1000 * g$vr),
        N = g$N,
        overlap = g$overlap,
        overlap_cor = g$rho
      )
      tgt <- do.call(prec_change, c(a, list(n = cont)))$moe
      solve <- function() {
        do.call(n_change, c(a, list(moe = tgt, ratio = g$ratio)))
      }
      value <- function(p) do.call(prec_change, c(a, list(n = p)))$moe
      meets <- function(p) value(p) <= tgt * (1 + 1e-9)
    } else {
      a <- switch(
        g$fun,
        power_mean = list(
          var = c(100, 100 * g$vr),
          effect = 2,
          N = g$N,
          overlap = g$overlap,
          overlap_cor = g$rho
        ),
        power_prop = list(
          p1 = 0.3,
          p2 = 0.3 + 0.12 * sqrt(g$vr),
          N = g$N,
          overlap = g$overlap,
          overlap_cor = g$rho / 2
        ),
        power_did = list(
          treat = c(50, 53),
          control = c(50, 50),
          var = 100,
          N = g$N,
          overlap = g$overlap,
          overlap_cor = g$rho
        )
      )
      f <- match.fun(g$fun)
      tgt <- do.call(f, c(a, list(n = cont, power = NULL)))$power
      if (tgt > 0.999 || tgt < 0.1) {
        next
      }
      solve <- function() do.call(f, c(a, list(power = tgt, ratio = g$ratio)))
      value <- function(p) do.call(f, c(a, list(n = p, power = NULL)))$power
      meets <- function(p) value(p) >= tgt - 1e-9
    }
    fits <- function(p) {
      all(p <= floor(g$N)) &&
        !inherits(try(value(p), silent = TRUE), "try-error")
    }
    fit <- solve()
    n <- fit$n
    w <- ceiling(n - 1e-9)
    s <- which.min(n)
    l <- 3L - s
    at <- function(sm, bg) {
      p <- numeric(2)
      p[c(s, l)] <- c(sm, bg)
      p
    }
    oracle <- NULL
    for (sm in seq.int(w[s], w[l])) {
      if (!fits(at(sm, sm))) {
        break
      }
      base <- max(sm, min(w[l], floor(g$N)))
      while (!fits(at(sm, base))) {
        base <- base - 1
      }
      top <- if (is.finite(g$N)) floor(g$N) else 4 * base
      for (bg in seq.int(base, max(base, top))) {
        p <- at(sm, bg)
        if (fits(p) && meets(p)) {
          oracle <- p
          break
        }
      }
      if (!is.null(oracle)) break
    }
    label <- paste(g, collapse = " ")
    expect_identical(as.numeric(fit$integer$n), oracle, label = label)
    kept <- kept + all(oracle == w)
    seen <- c(seen, label)
  }
  expect_length(unique(seen), 101L)
  expect_identical(kept, 99L)
})

test_that("the reported pairs keep the ratio and reach the target", {
  target <- qnorm(0.975) * sqrt(420 / 400.49)
  fit <- n_change(
    var = c(1000, 10),
    moe = target,
    overlap = 0.5,
    overlap_cor = 0.9,
    ratio = 2
  )
  expect_identical(as.numeric(fit$integer$n), c(802, 401))
  ch <- n_change(
    var = c(1000, 10),
    moe = 2,
    overlap = 0.5,
    overlap_cor = 0.9,
    ratio = 0.5
  )
  expect_identical(as.numeric(ch$integer$n), c(922, 1844))
  did <- power_did(
    treat = c(50, 55.35),
    control = c(50, 50),
    var = 100,
    N = 100,
    ratio = 1.5,
    overlap = 0.5,
    overlap_cor = 0.5
  )
  expect_identical(as.numeric(did$integer$n), c(66, 45))
  expect_equal(
    did$integer$power,
    power_did(
      treat = c(50, 55.35),
      control = c(50, 50),
      var = 100,
      N = 100,
      n = c(66, 45),
      power = NULL,
      overlap = 0.5,
      overlap_cor = 0.5
    )$power
  )
  expect_error(
    power_did(treat = c(50, 50.05), control = c(50, 50), var = 100, N = 100.4),
    "which the frame contains only before rounding up"
  )
})

## Whole pairs under a frame cap

## The pair search started at the rounded-up small size and stopped there
## when the frame refused it, although a smaller small size with a larger
## partner fits. power_did() refused a target that (133, 270) reaches, and
## power_mean() one that (146, 111) reaches. Oracle (rung 2): every small
## size ranked above the returned one, from the rounded-up size up to the
## partner's, then down to the returned one, has no partner the frame takes
## that meets the target, and the returned partner is the least that does.
test_that("a frame that excludes the rounded pair gives a smaller small size", {
  skip_on_cran()
  ranked_first <- function(eval_pair, n, got, cap) {
    s <- which.min(n)
    l <- 3L - s
    pair <- function(small, big) {
      out <- numeric(2L)
      out[s] <- small
      out[l] <- big
      out
    }
    status <- function(small, big) eval_pair(pair(small, big))
    largest <- function(small) {
      lo <- small
      hi <- cap + 1
      if (!status(small, lo)$fits) {
        return(NA)
      }
      while (hi - lo > 1) {
        mid <- (lo + hi) %/% 2
        if (status(small, mid)$fits) lo <- mid else hi <- mid
      }
      lo
    }
    first <- ceiling(n[s])
    above <- c(seq.int(first, ceiling(n[l])), rev(seq_len(first - 1)))
    above <- above[seq_len(match(got[s], above) - 1L)]
    for (small in above) {
      big <- largest(small)
      if (!is.na(big)) {
        expect_false(status(small, big)$meets, info = small)
      }
    }
    expect_true(status(got[s], got[l])$fits)
    expect_true(status(got[s], got[l])$meets)
    expect_false(status(got[s], got[l] - 1)$meets)
  }
  outcome <- function(f, target) {
    function(n) {
      r <- tryCatch(f(n), error = function(e) NULL)
      list(fits = !is.null(r), meets = !is.null(r) && r$power >= target)
    }
  }

  did <- function(n, power = NULL, ratio = 1) {
    power_did(
      treat = c(50, 55),
      control = c(50, 50),
      sd = 20,
      n = n,
      power = power,
      ratio = ratio,
      N = c(200, 1000),
      overlap = 0.5,
      overlap_cor = 0.5
    )
  }
  target <- did(c(133.2, 266.4))$power
  fit <- did(NULL, power = target, ratio = 0.5)
  expect_identical(fit$integer$n, c(133, 268))
  ranked_first(outcome(did, target), fit$n, fit$integer$n, 200)

  ## Only the small group's frame is finite, so the partner has no cap.
  did_open <- function(n, power = NULL, ratio = 1) {
    power_did(
      treat = c(50, 55),
      control = c(50, 50),
      sd = 20,
      n = n,
      power = power,
      ratio = ratio,
      N = c(200, Inf),
      overlap = 0.5,
      overlap_cor = 0.5
    )
  }
  target <- did_open(c(133.2, 266.4))$power
  fit <- did_open(NULL, power = target, ratio = 0.5)
  expect_identical(fit$integer$n, c(133, 268))
  ranked_first(outcome(did_open, target), fit$n, fit$integer$n, 2^20)

  mean_pair <- function(n, power = NULL, ratio = 1) {
    power_mean(
      effect = 10,
      var = c(2000, 200),
      n = n,
      power = power,
      ratio = ratio,
      N = 184,
      overlap = 0.5,
      overlap_cor = 0.5
    )
  }
  target <- mean_pair(c(144.365, 111.05))$power
  fit <- mean_pair(NULL, power = target, ratio = 1.3)
  expect_identical(fit$integer$n, c(145, 111))
  ranked_first(outcome(mean_pair, target), fit$n, fit$integer$n, 184)
})

test_that("the downward pair scan stops once the partner is at its cap", {
  ## With the partner at its cap and the target missed, a smaller small size
  ## only raises the variance, so no smaller size is examined.
  smallest <- Inf
  meets <- function(p) {
    smallest <<- min(smallest, p[1])
    1 / p[1] + 1 / p[2] <= 0.0266
  }
  fits <- function(p) {
    smallest <<- min(smallest, p[1])
    if (p[1] + p[2] > 150.6) stop("the frame holds 150 units")
  }
  expect_error(
    .whole_pair(c(50.5, 100.2), 0, meets, fits, N = c(Inf, 100)),
    "the frame holds 150 units"
  )
  expect_identical(smallest, 50)
})

test_that("the downward pair scan stops when a partner without a cap misses", {
  ## The small size alone misses the target, so no partner meets it and a
  ## smaller small size only raises the variance.
  smallest <- Inf
  meets <- function(p) {
    smallest <<- min(smallest, p[1])
    1 / p[1] + 1 / p[2] <= 0.0099
  }
  fits <- function(p) {
    smallest <<- min(smallest, p[1])
    if (p[1] > 100) stop("the frame holds 100 units")
  }
  expect_error(
    .whole_pair(c(101.5, 300), 0, meets, fits, N = c(100, Inf)),
    "the frame holds 100 units"
  )
  expect_identical(smallest, 99)
})

## The rounded-up size check rewrapped the frame's refusal as a new error,
## so a class the refusal carried was lost.
test_that("a whole size the frame excludes keeps the class of its error", {
  refuse <- function(n) {
    stop(errorCondition("the frame holds 10 units", class = "frame_full"))
  }
  expect_error(
    .check_whole_size(9.5, refuse, " units"),
    "At the whole size 10, the frame holds 10 units",
    class = "frame_full"
  )
})

## The partner search without a cap doubled past 2^50 on its last step and
## returned 1.2e15. Its steps beyond the partner's own size now stop at
## 2^50, and a target that needs more than that is refused.
test_that("the search for a partner without a cap stops at 2^50", {
  arm_one <- function(n) {
    if (n[1] > 50.75) stop("first arm exceeds its frame")
  }
  expect_error(
    .whole_pair(
      c(50.5, 100),
      overlap = 0,
      meets = function(n) 1 / n[1] + 1 / n[2] <= 1 / 50 + 1 / (1.1 * 2^50),
      fits = arm_one,
      N = c(50.75, Inf)
    ),
    "first arm exceeds its frame"
  )
  pair <- .whole_pair(
    c(50.5, 100),
    overlap = 0,
    meets = function(n) 1 / n[1] + 1 / n[2] <= 1 / 50 + 1 / (0.9 * 2^50),
    fits = arm_one,
    N = c(50.75, Inf)
  )
  expect_identical(pair[1], 50)
  expect_lte(pair[2], 2^50)
  expect_gt(pair[2], 2^49)
})

## The downward scan built every smaller size in reverse before checking the
## first, two vectors of 4 MB at a first arm of one million.
test_that("the pair scans allocate nothing in proportion to the sizes", {
  skip_if_not(capabilities("profmem"))
  fit <- function(n, power, ratio = 1) {
    power_did(
      treat = c(0, 1e-6),
      control = c(0, 0),
      var = c(1, 1e-8),
      n = n,
      power = power,
      ratio = ratio,
      N = c(1000000.75, Inf)
    )
  }
  n <- c(1000000.5, 3000000)
  goal <- fit(n, NULL)$power
  log <- tempfile()
  on.exit(unlink(log), add = TRUE)
  utils::Rprofmem(log, threshold = 1e6)
  expect_error(fit(NULL, goal, n[1] / n[2]), "no whole pair")
  utils::Rprofmem(NULL)
  ## Page records ("new page:") carry no size and depend on the heap.
  large <- grep(
    "^[0-9]+[[:space:]]*:.*[.]whole_pair",
    readLines(log),
    value = TRUE
  )
  expect_identical(large, character(0))
})

## At 2^53, small + 1 == small, so the scan over the small size evaluated the
## same size forever when no pair met the target. It now stops there, and a
## pair past 2^53 is refused before the search. A partner of 2^53 that
## misses is a range refusal.
test_that("the pair scan ends at 2^53", {
  steps <- numeric()
  meets <- function(n) {
    steps <<- c(steps, n[1] - 2^53)
    if (length(steps) > 10L) {
      stop("repeated size")
    }
    FALSE
  }
  expect_error(
    .whole_pair(c(2^53 - 2, 2^53), 0, meets, fits = function(n) NULL),
    "above 2\\^53",
    class = "svyplan_error_count_range"
  )
  expect_identical(steps, c(-2, -1, 0))
  expect_error(
    .whole_pair(c(2^53, 2^53 + 4), 0, meets, fits = function(n) NULL),
    class = "svyplan_error_count_range"
  )
})

## A frame of 2^54 put the partner bisection above 2^53, where doubles are
## two apart, so the midpoint rounded onto an endpoint and power_did()
## evaluated one partner forever. A frame past 2^53 now holds 2^53, and a
## target that a partner of 2^53 misses is a range refusal.
test_that("a frame past 2^53 bounds the partner search at 2^53", {
  seen <- numeric()
  meets <- function(n) {
    seen <<- c(seen, n[2])
    if (length(seen) > 200L) {
      stop("repeated partner")
    }
    1 / n[1] + 1 / n[2] <= 1 / 50 + 1 / (2^53 + 2^52)
  }
  arm_one <- function(n) {
    if (n[1] > 50.75) stop("first arm exceeds its frame")
  }
  expect_error(
    .whole_pair(c(50.5, 2^53 - 1e9), 0, meets, arm_one, N = c(50.75, 2^54)),
    "above 2\\^53",
    class = "svyplan_error_count_range"
  )
  expect_true(all(seen <= 2^53))

  did <- function(n, power, ratio = 1, N) {
    power_did(
      treat = c(0, 3e-7),
      control = c(0, 0),
      var = c(1, 1),
      n = n,
      power = power,
      ratio = ratio,
      alternative = "one.sided",
      N = N
    )
  }
  n <- c(1e14, 2^51)
  goal <- did(n, NULL, N = c(2e14, Inf))$power
  open <- did(NULL, goal, n[1] / n[2], N = c(2e14, Inf))
  framed <- did(NULL, goal, n[1] / n[2], N = c(2e14, 2^54))
  expect_identical(open$integer$n[2], 2^51)
  expect_lte(framed$integer$n[2], 2^53)
  expect_gt(framed$integer$n[2], 2^50)
})
