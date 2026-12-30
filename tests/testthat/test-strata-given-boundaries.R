## Boundaries fixed in advance in strata_bound(boundaries = )
##
## Contract: the strata are those of the boundaries, right-closed, and their
## allocation is the one of the searched boundaries. The first tests compute
## the assignment with cut() and the sizes by hand and by enumeration.

given_x <- function(n = 400) {
  set.seed(867)
  round(rlnorm(n, 3.3, 0.9)) + 1
}

## Stratum table of units and boundaries, without package code
hand_strata <- function(x, b) {
  class <- cut(x, c(-Inf, b, Inf), labels = FALSE)
  class <- factor(class, seq_len(length(b) + 1))
  data.frame(
    N = as.integer(table(class)),
    mean = as.numeric(tapply(x, class, mean)),
    sd = as.numeric(tapply(x, class, sd))
  )
}

hand_variance <- function(f, n, deff = 1, resp = 1, elig = 1) {
  W <- f$N / sum(f$N)
  sum(deff * W^2 * f$sd^2 * (1 / (n * resp * elig) - 1 / (f$N * elig)))
}

test_that("each unit is in the stratum of its interval", {
  x <- sample(given_x())
  b <- c(16, 28, 53)
  fit <- strata_bound(x, boundaries = b, n = 60)
  hand <- hand_strata(x, b)
  expect_identical(fit$boundaries, b)
  expect_equal(fit$n_strata, 4)
  expect_equal(fit$strata[c("N", "mean", "sd")], hand, ignore_attr = TRUE)
  expect_identical(
    as.integer(predict(fit, x)),
    cut(x, c(-Inf, b, Inf), labels = FALSE)
  )
  ## Boundaries themselves, and values outside the range of x
  expect_identical(
    as.integer(predict(fit, c(-5, 16, 16.1, 28, 53, 54, 1e6))),
    c(1L, 1L, 2L, 2L, 3L, 4L, 4L)
  )
  ## Integer classes 10 to 19, 20 to 49, and 50 or more
  size <- rep(10:60, 2)
  classes <- strata_bound(size, boundaries = c(19, 49), n = 20)
  expect_equal(classes$strata$N, 2 * c(10, 30, 11))
  expect_identical(as.integer(predict(classes, c(19, 20, 49, 50))), c(1:2, 2:3))
})

test_that("the sizes are the Neyman sizes of the given strata", {
  x <- given_x()
  b <- c(25, 80)
  f <- hand_strata(x, b)
  W <- f$N / sum(f$N)
  for (r in list(c(1, 1, 1), c(1.4, 0.8, 0.9))) {
    run <- function(...) {
      strata_bound(
        x,
        boundaries = b,
        ...,
        deff = r[1],
        resp_rate = r[2],
        eligibility_rate = r[3]
      )
    }
    V <- (0.05 * mean(x))^2
    size <- r[1] *
      sum(W * f$sd)^2 /
      (r[2] * r[3]) /
      (V + r[1] * sum(W * f$sd^2) / sum(f$N) / r[3])
    share <- size * W * f$sd / sum(W * f$sd)
    expect_true(all(share > 2 & share < f$N))
    fit <- run(cv = 0.05)
    expect_equal(fit$params$cv_continuous, 0.05)
    expect_gte(fit$n, size)
    expect_lte(fit$n, ceiling(size) + 1)
    se <- sqrt(hand_variance(f, fit$strata$n, r[1], r[2], r[3]))
    expect_equal(fit$cv, se / mean(x))
    expect_lte(fit$cv, 0.05)

    fit <- run(n = 90)
    share <- 90 * W * f$sd / sum(W * f$sd)
    expect_true(all(abs(fit$strata$n - share) < 1))
    expect_equal(sum(fit$strata$n), 90)
    se <- sqrt(hand_variance(f, fit$strata$n, r[1], r[2], r[3]))
    expect_equal(fit$cv, se / mean(x))
  }
})

test_that("no smaller or cheaper whole allocation meets the cv", {
  set.seed(3)
  for (k in 1:6) {
    x <- c(runif(15, 1, 10), runif(12, 10.1, 20), runif(9, 20.1, 60))
    b <- c(10, 20)
    f <- hand_strata(x, b)
    cost <- list(c(1, 1, 1), c(1, 3, 6))[[k %% 2 + 1]]
    cv <- c(0.05, 0.08, 0.12)[k %% 3 + 1]
    fit <- strata_bound(x, boundaries = b, cv = cv, unit_cost = cost)
    grid <- as.matrix(expand.grid(2:15, 2:12, 2:9))
    V <- apply(grid, 1, function(n) hand_variance(f, n))
    met <- V <= (cv * mean(x))^2
    expect_equal(
      sum(fit$strata$n * cost),
      min((grid %*% cost)[met]),
      label = paste("cost", k)
    )
    expect_lte(hand_variance(f, fit$strata$n), (cv * mean(x))^2)
  }
})

test_that("the boundaries of a search give its design again", {
  x <- given_x(800)
  requests <- list(
    list(cv = 0.05),
    list(n = 100),
    list(cv = 0.05, deff = 1.4, resp_rate = 0.8, eligibility_rate = 0.9)
  )
  for (method in c("lh", "kozak", "cumrootf", "geo")) {
    for (alloc in c("optimal", "neyman", "proportional", "power")) {
      for (request in requests) {
        args <- c(list(x, alloc = alloc), request)
        first <- do.call(
          strata_bound,
          c(args, list(n_strata = 4, method = method))
        )
        again <- do.call(
          strata_bound,
          c(args, list(boundaries = first$boundaries))
        )
        same <- c("boundaries", "n_strata", "n", "cv", "strata", "alloc")
        expect_equal(again[same], first[same], label = paste(method, alloc))
        expect_identical(again$method, "given")
        expect_identical(again$converged, NA)
      }
    }
  }
})

test_that("a take-all threshold adds a stratum above the boundaries", {
  x <- c(pmin(given_x(), 250), 300, 300, 420)
  first <- strata_bound(x, n_strata = 4, cv = 0.05, take_all_above = 300)
  again <- strata_bound(
    x,
    boundaries = head(first$boundaries, -1),
    cv = 0.05,
    take_all_above = 300
  )
  expect_equal(again$strata, first$strata)
  expect_identical(again$strata$take_all, c(FALSE, FALSE, FALSE, TRUE))
  expect_equal(again$strata$N[4], 3)
  expect_equal(again$strata$n[4], 3)
  expect_identical(as.integer(predict(again, c(299, 300))), 3:4)

  one <- strata_bound(x, boundaries = numeric(0), n = 50, take_all_above = 300)
  expect_equal(one$strata$N, c(400, 3))
  expect_equal(one$strata$n, c(47, 3))
})

test_that("a take-all stratum can use the whole variance of the target", {
  ## se = 1/4 from the take-all stratum of variance 1, and a mean of 7/4
  run <- function(x, cv) {
    strata_bound(
      x,
      boundaries = numeric(0),
      cv = cv,
      take_all_above = 2,
      resp_rate = 0.5
    )
  }
  x <- c(rep(1, 4), 2, 2, 2, 4)
  fit <- run(x, 1 / 7)
  expect_equal(fit$strata$n, c(2, 4))
  expect_equal(fit$cv, 1 / 7)
  expect_error(run(x, 0.1428), "the take-all stratum alone gives cv")
  x[2] <- 1.5
  expect_error(run(x, 1 / 4 / mean(x)), "unattainable for these strata")
})

test_that("a cv that a size attains exactly gives that size", {
  run <- function(x, k, ...) {
    strata_bound(
      x * k,
      boundaries = numeric(0),
      take_all_above = 2 * k,
      resp_rate = 0.5,
      ...
    )
  }
  for (k in c(1, 3, 1e-6, 1e6)) {
    ## Only the full size attains 1/4
    expect_equal(run(c(1, 1, 2, 4), k, cv = 0.25)$n, 4)
    expect_error(run(c(1, 1, 2, 4), k, cv = 0.2499), "above the target")
    ## Both the sampled and the take-all stratum have variance
    x <- c(1, 1.2, 1.5, 1.7, 2, 3, 4)
    full <- run(x, k, n = 7)$cv
    expect_equal(run(x, k, cv = full)$n, 7)
    expect_error(run(x, k, cv = full * (1 - 1e-7)), "unattainable")
    expect_equal(run(x, k, cv = run(x, k, n = 5)$cv)$n, 5)
  }
  set.seed(7)
  for (i in 1:60) {
    x <- c(sample(1:20, 12, TRUE) / 3, sample(30:60, 3, TRUE))
    fit <- function(...) {
      strata_bound(
        x,
        boundaries = numeric(0),
        take_all_above = 30,
        resp_rate = 0.7,
        ...
      )
    }
    for (n in c(5, 15)) {
      expect_equal(fit(cv = fit(n = n)$cv)$n, n, label = paste("frame", i))
    }
  }
})

test_that("a call without boundaries inside the range has one stratum", {
  x <- given_x()
  n <- var(x) / ((0.05 * mean(x))^2 + var(x) / 400)
  fit <- strata_bound(x, boundaries = numeric(0), cv = 0.05)
  expect_equal(fit$n, ceiling(n))
  expect_equal(fit$strata$N, 400)
  expect_identical(as.integer(predict(fit, c(-1, 1e6))), c(1L, 1L))
  expect_equal(design_df(fit)$df, fit$n - 1)
  expect_output(print(fit), "Strata boundaries (1 stratum)", fixed = TRUE)
  same <- strata_bound(x, 1, boundaries = numeric(0), cv = 0.05)
  expect_equal(same$strata, fit$strata)
  expect_error(strata_bound(x, 1, cv = 0.05), "n_strata")
  expect_equal(
    strata_bound(x, 3, boundaries = NULL, cv = 0.05)$strata,
    strata_bound(x, 3, cv = 0.05)$strata
  )
})

test_that("a stratum may have one unit", {
  x <- c(given_x(), 5000)
  b <- c(16, 28, 53, 1000)
  for (request in list(list(cv = 0.05), list(n = 60))) {
    fit <- do.call(strata_bound, c(list(x, boundaries = b), request))
    expect_equal(fit$strata$N[5], 1)
    expect_equal(fit$strata$n[5], 1)
    expect_equal(fit$strata$sd[5], 0)
    expect_false(fit$strata$take_all[5])
    expect_true(all(fit$strata$n[1:4] >= 2))
    f <- hand_strata(x, b)
    f$sd[5] <- 0
    expect_equal(
      fit$cv,
      sqrt(hand_variance(f, fit$strata$n)) / mean(x)
    )
    expect_no_warning(d <- design_df(fit))
    expect_identical(d$strata$.status, c(rep("ok", 4), "census"))
  }
  frame <- cbind(stratum = 1:5, hand_strata(x, b))
  expect_equal(
    n_alloc(frame, cv = 0.05, min_n_stratum = 2)$detail$.n,
    strata_bound(x, boundaries = b, cv = 0.05)$strata$n
  )

  ## The smallest feasible size is 2 + 2 + 2 + 2 + 1
  expect_equal(
    strata_bound(x, boundaries = b, n = 9)$strata$n,
    c(2, 2, 2, 2, 1)
  )
  expect_error(
    strata_bound(x, boundaries = b, n = 8),
    "minimum feasible is 9"
  )
  expect_equal(strata_bound(1:4, boundaries = 1:3, n = 4)$strata$n, rep(1, 4))
  expect_error(strata_bound(1:4, boundaries = 1:3), "supply 'n' or 'cv'")

  ## A search still requires two units in each sampled stratum
  expect_error(
    strata_bound(c(1, 2, 3, 4, 1000), n_strata = 2, method = "geo", n = 4),
    "at least two population units"
  )
})

test_that("negative values, a zero mean and named boundaries are accepted", {
  x <- c(-6, -4, -3, -1, 1, 3, 4, 6)
  fit <- strata_bound(x, boundaries = c(middle = 0), n = 6)
  expect_null(names(fit$boundaries))
  expect_equal(fit$strata$n, c(3, 3))
  expect_error(strata_bound(x, boundaries = 0, cv = 0.1), "mean zero")
  y <- given_x()
  q <- quantile(y, c(0.25, 0.5, 0.75))
  expect_equal(
    strata_bound(y, boundaries = q, n = 50)$strata$N,
    hand_strata(y, unname(q))$N
  )
  ## Without n and cv, the allocation at half the population
  expect_equal(strata_bound(y, boundaries = q)$n, 200)
})

test_that("boundaries that differ in the last digit keep their strata", {
  b <- 1 + (0:2) * .Machine$double.eps
  x <- c(b, 2)
  fit <- strata_bound(x, boundaries = b, n = 4)
  expect_equal(fit$strata$N, rep(1, 4))
  expect_identical(as.integer(predict(fit, x)), 1:4)
  expect_length(unique(levels(predict(fit, x))), 4)
})

test_that("a method and the search controls are errors with boundaries", {
  x <- given_x()
  for (plan in list(NULL, svyplan(deff = 1.2))) {
    run <- function(...) {
      strata_bound(x, boundaries = c(16, 53), cv = 0.05, plan = plan, ...)
    }
    for (method in list("lh", "geo", c("lh", "kozak"), character(0), "none")) {
      expect_error(
        run(method = method),
        "'method' searches for boundaries and 'boundaries' gives them"
      )
    }
    for (control in c("n_class", "max_iter", "n_restart")) {
      expect_error(
        do.call(run, stats::setNames(list(5), control)),
        sprintf("'%s' controls a search for boundaries", control)
      )
    }
    expect_error(run(n_strata = 4), "'boundaries' gives 3 strata")
    expect_equal(run(n_strata = 3)$n, run()$n)
  }
  expect_equal(
    strata_bound(x, boundaries = 20, cv = 0.05, plan = plan)$strata,
    strata_bound(x, boundaries = 20, cv = 0.05, deff = 1.2)$strata
  )
})

test_that("a misspelled argument is an error with a plan", {
  x <- given_x()
  for (plan in list(NULL, svyplan(deff = 1.2))) {
    expect_error(
      strata_bound(x, 2, boundary = 20, cv = 0.05, plan = plan),
      "unused argument: 'boundary'"
    )
  }
})

test_that("the values of the boundaries are checked", {
  x <- given_x()
  run <- function(b, ...) strata_bound(x, boundaries = b, n = 40, ...)
  expect_error(run("a"), "must be a numeric vector without NA")
  expect_error(run(c(16, NA)), "must be a numeric vector without NA")
  expect_error(run(c(16, Inf)), "without the two ends")
  expect_error(run(c(-Inf, 16)), "without the two ends")
  expect_error(run(c(16, 28, 28)), "must be distinct. Repeated: 28.")
  expect_error(run(c(28, 16)), "increasing order")
  expect_error(run(c(16, 1e6)), "Empty: (1e+06,Inf]", fixed = TRUE)
  expect_error(run(c(0, 16)), "Empty: [-Inf,0]", fixed = TRUE)
  expect_error(run(c(16, 50), take_all_above = 50), "below 'take_all_above'")
  expect_error(run(16, take_all_above = NA_real_), "finite numeric scalar")
  expect_error(
    strata_bound(
      c(1:5, 20:25),
      boundaries = c(3, 8),
      n = 10,
      take_all_above = 20
    ),
    "Empty: (8,20)",
    fixed = TRUE
  )
  expect_error(strata_bound(x), "'n_strata' is required, or 'boundaries'")
})

test_that("the print and the plot name the given boundaries", {
  old <- options(width = 80)
  on.exit(options(old))
  fit <- strata_bound(given_x(), boundaries = c(16, 28, 53), cv = 0.05)
  out <- capture.output(print(fit))
  expect_true(all(nchar(out) <= 80))
  expect_true(any(grepl("^  method +given boundaries$", out)))
  expect_false(any(grepl("converged", out)))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(fit))
})
