## One indicator on one design is one answer, whichever interface states it.
## The comparisons run at a negligible sampling fraction, where all four agree.

.eq_cv <- 0.10
.eq_p <- 0.30
.eq_relvar <- (1 - .eq_p) / .eq_p

## A population large enough that 1 - n / N is inert to the tolerances used.
.eq_N <- 2e8
.eq_N_psu <- 1e7

.eq_alloc_frame <- function(icc, m) {
  data.frame(
    stratum = "S",
    N = .eq_N,
    mean = .eq_p,
    sd = sqrt(.eq_p * (1 - .eq_p)),
    icc_1 = icc,
    take_2 = m,
    N_1 = .eq_N_psu,
    cost_1 = 300,
    cost_2 = 25
  )
}

.eq_targets <- data.frame(
  name = "y",
  domain = ".overall",
  level = NA,
  cv = .eq_cv
)

## T1. Two-stage: all four interfaces return the same PSU count

test_that("two-stage cluster interfaces agree at full response", {
  icc <- 0.05
  m <- 20

  by_cluster <- n_cluster(
    icc = icc,
    stage_n = c(NA, m),
    cv = .eq_cv,
    unit_relvar = .eq_relvar,
    stage_cost = c(300, 25)
  )$continuous$n[["stage_1"]]

  by_multi <- n_cluster(
    data.frame(name = "y", p = .eq_p, cv = .eq_cv, icc_1 = icc),
    stage_n = c(NA, m),
    stage_cost = c(300, 25)
  )$continuous$n[["stage_1"]]

  by_alloc <- n_alloc(
    .eq_alloc_frame(icc, m),
    cv = .eq_cv,
    fpc = "unit"
  )$continuous$detail$.n /
    m

  by_generalized <- n_alloc_joint(
    data.frame(
      stratum = "S",
      N = .eq_N,
      N_1 = .eq_N_psu,
      take_2 = m,
      cost_1 = 300,
      cost_2 = 25
    ),
    measures = data.frame(
      stratum = "S",
      name = "y",
      p = .eq_p,
      icc_1 = icc,
      var_ratio_1 = 1
    ),
    targets = .eq_targets,
    fpc = "unit"
  )$continuous$detail$.n /
    m

  expect_equal(by_multi, by_cluster, tolerance = 1e-6)
  expect_equal(by_alloc, by_cluster, tolerance = 1e-4)
  expect_equal(by_generalized, by_cluster, tolerance = 1e-4)
})

test_that("two-stage cluster interfaces agree below full response", {
  icc <- 0.05
  m <- 20
  rr <- 0.5

  by_cluster <- n_cluster(
    icc = icc,
    stage_n = c(NA, m),
    cv = .eq_cv,
    resp_rate = rr,
    unit_relvar = .eq_relvar,
    stage_cost = c(300, 25)
  )$continuous$n[["stage_1"]]

  by_multi <- n_cluster(
    data.frame(name = "y", p = .eq_p, cv = .eq_cv, icc_1 = icc),
    stage_n = c(NA, m),
    resp_rate = rr,
    stage_cost = c(300, 25)
  )$continuous$n[["stage_1"]]

  by_alloc <- n_alloc(
    .eq_alloc_frame(icc, m),
    cv = .eq_cv,
    resp_rate = rr,
    fpc = "unit"
  )$continuous$detail$.n /
    m

  by_generalized <- n_alloc_joint(
    data.frame(
      stratum = "S",
      N = .eq_N,
      N_1 = .eq_N_psu,
      take_2 = m,
      cost_1 = 300,
      cost_2 = 25
    ),
    measures = data.frame(
      stratum = "S",
      name = "y",
      p = .eq_p,
      icc_1 = icc,
      var_ratio_1 = 1,
      resp_rate = rr
    ),
    targets = .eq_targets,
    fpc = "unit"
  )$continuous$detail$.n /
    m

  expect_equal(by_multi, by_cluster, tolerance = 1e-6)
  expect_equal(by_alloc, by_cluster, tolerance = 1e-4)
  expect_equal(by_generalized, by_cluster, tolerance = 1e-4)
})

## T2. Three-stage, where the correction is not a single take substitution

test_that("three-stage cluster interfaces agree below full response", {
  d1 <- 0.05
  d2 <- 0.10
  m <- 5
  q <- 4
  rr <- 0.5

  by_cluster <- n_cluster(
    icc = c(d1, d2),
    stage_n = c(NA, m, q),
    cv = .eq_cv,
    resp_rate = rr,
    unit_relvar = .eq_relvar,
    stage_cost = c(300, 50, 25)
  )$continuous$n[["stage_1"]]

  by_generalized <- n_alloc_joint(
    data.frame(
      stratum = "S",
      N = .eq_N,
      N_1 = .eq_N_psu,
      N_2 = 4e7,
      take_2 = m,
      take_3 = q,
      cost_1 = 300,
      cost_2 = 50,
      cost_3 = 25
    ),
    measures = data.frame(
      stratum = "S",
      name = "y",
      p = .eq_p,
      icc_1 = d1,
      icc_2 = d2,
      var_ratio_1 = 1,
      resp_rate = rr
    ),
    targets = .eq_targets,
    fpc = "unit"
  )$continuous$detail$.n /
    (m * q)

  expect_equal(by_generalized, by_cluster, tolerance = 1e-4)
})

## T3. Each rate acts at the stage it names, and none stands in for another

test_that("ultimate-unit response enters the clustering bracket", {
  icc <- 0.05
  m <- 20
  rr <- 0.5
  gross <- 1 + icc * (m - 1)
  responding <- 1 + icc * (m * rr - 1)

  n_psu <- n_alloc_joint(
    data.frame(
      stratum = "S",
      N = .eq_N,
      N_1 = .eq_N_psu,
      take_2 = m,
      cost_1 = 300,
      cost_2 = 25
    ),
    measures = data.frame(
      stratum = "S",
      name = "y",
      p = .eq_p,
      icc_1 = icc,
      var_ratio_1 = 1,
      resp_rate = rr
    ),
    targets = .eq_targets,
    fpc = "unit"
  )$continuous$detail$.n /
    m

  # a = V * bracket / (cv^2 * m * r), so the bracket is recoverable exactly.
  recovered <- n_psu * .eq_cv^2 * m * rr / .eq_relvar
  expect_equal(recovered, responding, tolerance = 1e-4)
  expect_false(isTRUE(all.equal(recovered, gross, tolerance = 1e-3)))
})

test_that("PSU response scales the design without touching the bracket", {
  icc <- 0.05
  m <- 20
  rr <- 0.5

  size <- function(psu_rate) {
    n_alloc_joint(
      data.frame(
        stratum = "S",
        N = .eq_N,
        N_1 = .eq_N_psu,
        take_2 = m,
        cost_1 = 300,
        cost_2 = 25
      ),
      measures = data.frame(
        stratum = "S",
        name = "y",
        p = .eq_p,
        icc_1 = icc,
        var_ratio_1 = 1,
        resp_rate = rr,
        resp_rate_1 = psu_rate
      ),
      targets = .eq_targets,
      fpc = "unit"
    )$continuous$detail$.n /
      m
  }

  # Losing whole PSUs is a pure sample-size loss, so it divides the whole
  # requirement and leaves the clustering penalty where it was.
  expect_equal(size(0.8), size(1) / 0.8, tolerance = 1e-4)
  expect_equal(
    size(0.8),
    n_cluster(
      icc = icc,
      stage_n = c(NA, m),
      cv = .eq_cv,
      resp_rate = c(0.8, rr),
      unit_relvar = .eq_relvar,
      stage_cost = c(300, 25)
    )$continuous$n[["stage_1"]],
    tolerance = 1e-4
  )
})

test_that("the two stage rates are not recoverable from one another", {
  icc <- 0.05
  m <- 20

  size <- function(...) {
    n_alloc_joint(
      data.frame(
        stratum = "S",
        N = .eq_N,
        N_1 = .eq_N_psu,
        take_2 = m,
        cost_1 = 300,
        cost_2 = 25
      ),
      measures = data.frame(
        stratum = "S",
        name = "y",
        p = .eq_p,
        icc_1 = icc,
        var_ratio_1 = 1,
        ...
      ),
      targets = .eq_targets
    )$continuous$detail$.n /
      m
  }

  # Same product of rates, different designs, because only the ultimate-unit
  # rate shrinks the realized cluster.
  expect_false(
    isTRUE(all.equal(
      size(resp_rate = 0.5, resp_rate_1 = 0.8),
      size(resp_rate = 0.8, resp_rate_1 = 0.5),
      tolerance = 1e-3
    ))
  )
})

test_that("a stage rate naming an absent stage is an error", {
  frame_1 <- data.frame(stratum = "S", N = 1e5)
  measures_1 <- data.frame(
    stratum = "S",
    name = "y",
    p = .eq_p,
    resp_rate_1 = 0.8
  )
  expect_error(
    n_alloc_joint(frame_1, measures = measures_1, targets = .eq_targets),
    "does not have"
  )

  frame_2 <- data.frame(
    stratum = "S",
    N = .eq_N,
    N_1 = .eq_N_psu,
    take_2 = 20,
    cost_1 = 300,
    cost_2 = 25
  )
  measures_2 <- data.frame(
    stratum = "S",
    name = "y",
    p = .eq_p,
    icc_1 = 0.05,
    var_ratio_1 = 1,
    resp_rate_2 = 0.9
  )
  expect_error(
    n_alloc_joint(frame_2, measures = measures_2, targets = .eq_targets),
    "does not have"
  )
})

## T4. The reported design effect describes the variance model that was used

test_that("design_effect() of a cluster allocation reads the responding take", {
  frame <- data.frame(
    stratum = "S",
    N = 2e5,
    mean = .eq_p,
    sd = sqrt(.eq_p * (1 - .eq_p)),
    icc_1 = 0.05,
    take_2 = 20,
    N_1 = 1e4,
    cost_1 = 300,
    cost_2 = 25
  )
  expect_equal(
    design_effect(n_alloc(frame, cv = .eq_cv))$deff_allocation,
    1 + 0.05 * (20 - 1)
  )
  expect_equal(
    design_effect(n_alloc(frame, cv = .eq_cv, resp_rate = 0.5))$deff_allocation,
    1 + 0.05 * (20 * 0.5 - 1)
  )
})

## T5. Where the interfaces part company, and by how much
## The factor 1 - n / N exceeds both exact stage factors, so it is conservative.

test_that("the allocation FPC sits between no correction and the exact one", {
  icc <- 0.05
  m <- 20
  for (N in c(2e5, 5e4, 2e4)) {
    frame <- data.frame(
      stratum = "S",
      N = N,
      mean = .eq_p,
      sd = sqrt(.eq_p * (1 - .eq_p)),
      icc_1 = icc,
      take_2 = m,
      N_1 = N / m,
      cost_1 = 300,
      cost_2 = 25
    )
    got <- n_alloc(frame, cv = .eq_cv)$continuous$detail$.n

    no_fpc <- .eq_relvar * (1 + icc * (m - 1)) / .eq_cv^2
    expect_lte(got, no_fpc + 1e-6)

    # A lower reference on the exact S1^2, not the planning model, so it bounds
    # the default correction and equals it only as M grows.
    M <- m
    A_pop <- N / M
    a <- got / m
    S2 <- .eq_p * (1 - .eq_p)
    between <- (1 - a / A_pop) * S2 * (1 + icc * (M - 1)) / (a * M)
    within <- (1 - m / M) * S2 * (1 - icc) / (a * m)
    exact_var <- between + within
    got_var <- S2 * (1 + icc * (m - 1)) * (1 / got - 1 / N)
    expect_gte(got_var, exact_var - 1e-12)
  }
})

## T6. One row of indicators is the scalar pair
## Both directions are checked, since stage rates can reach one and not the other.

.eq_one_row <- function(stages, rr, rp, rs) {
  row <- data.frame(
    name = "y",
    p = .eq_p,
    cv = .eq_cv,
    icc_1 = 0.05,
    resp_rate = rr,
    resp_rate_1 = rp
  )
  if (stages == 3L) {
    row$icc_2 <- 0.10
    row$resp_rate_2 <- rs
  }
  row
}

.eq_scalar_args <- function(stages, rr, rp, rs) {
  list(
    icc = if (stages == 2L) 0.05 else c(0.05, 0.10),
    unit_relvar = .eq_relvar,
    stage_cost = if (stages == 2L) c(300, 25) else c(300, 50, 25),
    resp_rate = if (stages == 2L) c(rp, rr) else c(rp, rs, rr)
  )
}

.eq_rate_grid <- function(stages) {
  rates <- list(c(1, 1, 1), c(0.6, 1, 1), c(1, 0.8, 1), c(0.6, 0.8, 1))
  if (stages == 3L) {
    rates <- c(rates, list(c(1, 1, 0.9), c(0.6, 0.8, 0.9)))
  }
  rates
}

test_that("one row of indicators reproduces the scalar allocation", {
  for (stages in c(2L, 3L)) {
    for (mode in c("cv", "budget")) {
      for (r in .eq_rate_grid(stages)) {
        label <- sprintf(
          "%d-stage %s, rates %s",
          stages,
          mode,
          paste(r, collapse = "/")
        )
        constraint <- if (mode == "cv") {
          list(cv = .eq_cv)
        } else {
          list(budget = 5e5)
        }
        scalar <- do.call(
          n_cluster,
          c(.eq_scalar_args(stages, r[1L], r[2L], r[3L]), constraint)
        )
        multi_args <- c(
          list(
            x = .eq_one_row(stages, r[1L], r[2L], r[3L]),
            stage_cost = if (stages == 2L) c(300, 25) else c(300, 50, 25)
          ),
          constraint[names(constraint) == "budget"]
        )
        multi <- do.call(n_cluster, multi_args)
        # The indicators branch minimizes a maximum over rows by search
        # wherever the scalar branch has a closed form, so the continuous
        # optima agree to the search tolerance while the fielded integer
        # design agrees exactly.
        tol <- if (stages == 3L) {
          1e-4
        } else if (mode == "budget") {
          1e-6
        } else {
          1e-8
        }
        expect_equal(
          unname(multi$continuous$n),
          unname(scalar$continuous$n),
          tolerance = tol,
          info = label
        )
        expect_identical(
          as.integer(multi$n),
          as.integer(scalar$n),
          info = label
        )
        expect_equal(
          multi$continuous$cv,
          scalar$continuous$cv,
          tolerance = tol,
          info = label
        )
      }
    }
  }
})

test_that("one row of indicators reproduces the scalar precision", {
  for (stages in c(2L, 3L)) {
    sizes <- if (stages == 2L) c(80, 20) else c(80, 5, 4)
    for (r in .eq_rate_grid(stages)) {
      label <- sprintf("%d-stage, rates %s", stages, paste(r, collapse = "/"))
      row <- .eq_one_row(stages, r[1L], r[2L], r[3L])
      row$cv <- NULL
      row$n_1 <- sizes[1L]
      row$take_2 <- sizes[2L]
      if (stages == 3L) {
        row$take_3 <- sizes[3L]
      }

      scalar_args <- .eq_scalar_args(stages, r[1L], r[2L], r[3L])
      scalar_args$stage_cost <- NULL
      scalar_args$n <- sizes
      scalar <- do.call(prec_cluster, scalar_args)

      multi <- prec_cluster(row)
      expect_equal(multi$detail$.cv, scalar$cv, tolerance = 1e-10, info = label)
    }
  }
})

## T7. The pair round-trips in both directions

test_that("an indicators allocation reports the target it was sized against", {
  row <- data.frame(name = "y", p = .eq_p, cv = .eq_cv, icc_1 = 0.05)
  fit <- n_cluster(row, stage_cost = c(300, 25))
  expect_equal(
    prec_cluster(fit, solution = "continuous")$detail$.cv,
    .eq_cv,
    tolerance = 1e-8
  )
})

test_that("an indicators precision rebuilds the design it describes", {
  row <- data.frame(
    name = c("y", "z"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  fit <- n_cluster(row, stage_cost = c(300, 25))
  back <- n_cluster(prec_cluster(fit, solution = "continuous"))
  expect_equal(
    unname(back$continuous$n),
    unname(fit$continuous$n),
    tolerance = 1e-6
  )
  expect_equal(back$continuous$cv, fit$continuous$cv, tolerance = 1e-6)
})

test_that("a costed indicators precision sizes the design it describes", {
  row <- data.frame(
    name = c("y", "z"),
    p = c(0.30, 0.10),
    n_1 = c(80, 80),
    take_2 = c(20, 20),
    icc_1 = c(0.02, 0.05)
  )
  prec <- prec_cluster(row, stage_cost = c(300, 25))
  fit <- n_cluster(prec)
  expect_equal(prec_cluster(fit)$detail$.cv, prec$detail$.cv, tolerance = 1e-8)
})

## The stage correction is one model in both interfaces
## Their continuous designs coincide at any sampling fraction.

.eq_stage_frame <- data.frame(
  N = 4900,
  N_1 = 100,
  sd = sqrt(54),
  mean = 10,
  icc_1 = 5 / 54,
  cost_1 = 12,
  cost_2 = 3,
  resp_rate_1 = 0.9
)

.eq_stage_cluster <- function(...) {
  n_cluster(
    stage_cost = c(12, 3),
    icc = 5 / 54,
    unit_relvar = 54 / 100,
    fpc = "stage",
    N = c(100, 4900),
    resp_rate = c(0.9, 0.8),
    ...
  )
}

test_that("n_cluster and n_alloc agree under the stage correction", {
  for (mode in list(list(budget = 1000), list(cv = 0.06))) {
    by_alloc <- do.call(
      n_alloc,
      c(list(.eq_stage_frame, resp_rate = 0.8, fpc = "stage"), mode)
    )
    by_cluster <- do.call(.eq_stage_cluster, mode)
    expect_equal(
      by_cluster$continuous$n[["stage_2"]],
      by_alloc$continuous$detail$.take_2,
      tolerance = 1e-10
    )
    expect_equal(
      by_cluster$continuous$n[["stage_1"]],
      by_alloc$continuous$detail$.n_1,
      tolerance = 1e-10
    )
    expect_equal(
      by_cluster$continuous$cv,
      by_alloc$continuous$cv,
      tolerance = 1e-10
    )
  }
})

test_that("prec_cluster and prec_alloc agree under the stage correction", {
  frame <- transform(.eq_stage_frame, take_2 = 6)
  by_alloc <- prec_alloc(frame, n = 6 * 40, resp_rate = 0.8, fpc = "stage")
  by_cluster <- prec_cluster(
    n = c(40, 6),
    icc = 5 / 54,
    unit_relvar = 54 / 100,
    fpc = "stage",
    N = c(100, 4900),
    resp_rate = c(0.9, 0.8)
  )
  expect_equal(by_cluster$cv, by_alloc$cv, tolerance = 1e-10)
})

test_that("three-stage n_cluster and n_alloc agree under the stage correction", {
  p <- 0.3
  for (rr in c(1, 0.8)) {
    by_alloc <- n_alloc_joint(
      data.frame(
        stratum = "S",
        N = 6000,
        N_1 = 60,
        N_2 = 600,
        take_2 = 5,
        take_3 = 4,
        cost_1 = 300,
        cost_2 = 50,
        cost_3 = 25
      ),
      measures = data.frame(
        stratum = "S",
        name = "y",
        p = p,
        icc_1 = 0.05,
        icc_2 = 0.10,
        var_ratio_1 = 1,
        resp_rate = rr
      ),
      targets = .eq_targets,
      fpc = "stage"
    )$continuous$detail$.n /
      20
    by_cluster <- n_cluster(
      icc = c(0.05, 0.10),
      stage_n = c(NA, 5, 4),
      cv = .eq_cv,
      resp_rate = rr,
      unit_relvar = (1 - p) / p,
      stage_cost = c(300, 50, 25),
      fpc = "stage",
      N = c(60, 600, 6000)
    )$continuous$n[["stage_1"]]
    expect_equal(by_alloc, by_cluster, tolerance = 1e-6)
  }
})

## One indicator under the stage correction is one design, whichever mode

.eq_stage_pair <- function(stages, mode, rr) {
  common <- list(fpc = "stage", resp_rate = rr)
  if (stages == 2L) {
    common <- c(common, list(stage_cost = c(120, 10), N = c(60, 3000)))
    icc <- 0.06
    row <- data.frame(name = "y", p = .eq_p, cv = .eq_cv, icc_1 = icc)
  } else {
    common <- c(
      common,
      list(stage_cost = c(300, 50, 10), N = c(40, 400, 12000))
    )
    icc <- c(0.04, 0.10)
    row <- data.frame(
      name = "y",
      p = .eq_p,
      cv = .eq_cv,
      icc_1 = icc[1],
      icc_2 = icc[2]
    )
  }
  scalar <- do.call(
    n_cluster,
    c(
      common,
      mode,
      list(
        icc = icc,
        unit_relvar = .eq_relvar,
        cv = if (is.null(mode$budget)) .eq_cv
      )
    )
  )
  several <- do.call(n_cluster, c(list(x = row), common, mode))
  list(scalar = scalar, several = several)
}

test_that("one indicator under the stage correction returns the scalar design", {
  modes <- list(list(), list(budget = 9000), list(stage_n = c(30, NA)))
  for (stages in 2:3) {
    for (mode in modes) {
      for (rr in c(1, 0.7)) {
        if (stages == 3L && !is.null(mode$budget)) {
          mode$budget <- 40000
        }
        if (stages == 3L && !is.null(mode$stage_n)) {
          mode$stage_n <- c(35, NA, NA)
        }
        got <- .eq_stage_pair(stages, mode, rr)
        tol <- if (stages == 2L) 1e-6 else 1e-4
        expect_equal(
          got$several$continuous$n,
          got$scalar$continuous$n,
          tolerance = tol
        )
        expect_equal(
          got$several$continuous$cv,
          got$scalar$continuous$cv,
          tolerance = tol
        )
        expect_equal(
          got$several$n,
          got$scalar$n,
          tolerance = 0
        )
      }
    }
  }
})

## Stage names in a response rate given to a result

test_that("a result accepts response rates named by its stages", {
  two <- c(ea = 1, hh = 0.8)
  three <- c(ea = 0.9, seg = 1, hh = 0.8)
  one_row <- function(cost, icc) {
    n_cluster(cost, icc = icc, p = 0.3, cv = 0.1)
  }
  several <- function(cost, icc_2 = NULL) {
    tab <- data.frame(
      name = c("a", "b"),
      p = c(0.3, 0.1),
      cv = c(0.1, 0.15),
      icc_1 = c(0.02, 0.05)
    )
    tab$icc_2 <- icc_2
    n_cluster(tab, stage_cost = cost)
  }
  cost_2 <- c(ea = 500, hh = 50)
  cost_3 <- c(ea = 500, seg = 100, hh = 50)
  cv_of <- function(x) x$detail$.cv %||% x$cv

  cases <- list(
    list(fit = one_row(cost_2, 0.05), rate = two),
    list(fit = one_row(cost_3, c(0.02, 0.05)), rate = three),
    list(fit = several(cost_2), rate = two),
    list(fit = several(cost_3, 0.05), rate = three)
  )
  for (case in cases) {
    fit <- case$fit
    rate <- case$rate
    stages <- length(rate)
    keys <- list(
      names(rate),
      paste0("stage_", seq_len(stages)),
      c(paste0("resp_rate_", seq_len(stages - 1)), "resp_rate")
    )
    single <- is.null(fit$indicators)
    cv <- cv_of(prec_cluster(fit, resp_rate = unname(rate)))
    expect_false(isTRUE(all.equal(cv, cv_of(prec_cluster(fit)))))
    for (key in keys) {
      named <- rev(setNames(rate, key))
      expect_equal(cv_of(prec_cluster(fit, resp_rate = named)), cv)
      if (single) {
        # Without population counts the effective size is V / cv^2.
        size <- (0.7 / 0.3) / cv^2
        prec <- prec_cluster(fit)
        expect_equal(as.numeric(effective_n(fit, resp_rate = named)), size)
        expect_equal(as.numeric(effective_n(prec, resp_rate = named)), size)
      }
    }
    wrong <- setNames(rate, c("village", names(rate)[-1]))
    expect_error(prec_cluster(fit, resp_rate = wrong), "must match the stages")
    if (single) {
      expect_error(effective_n(fit, resp_rate = wrong), "must match the stages")
    }
  }
})
