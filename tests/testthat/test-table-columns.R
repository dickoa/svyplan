## Columns of input tables hold one value per row

second_column <- function(x) {
  if (is.numeric(x)) {
    if (all(is.na(x) | (x >= 0 & x <= 1))) x * 0.61 else x * 1.37
  } else if (is.logical(x)) {
    !x
  } else {
    rev(x)
  }
}

table_cases <- function() {
  ind <- data.frame(
    name = c("stunting", "vaccination", "anemia"),
    p = c(0.30, 0.70, 0.10),
    moe = c(0.05, 0.05, 0.03),
    deff = c(2, 1.5, 2.5)
  )
  dt <- data.frame(
    region = c("N", "N", "S", "S"),
    name = c("a", "b", "a", "b"),
    p = c(.3, .4, .3, .4),
    moe = 0.05
  )
  pm <- data.frame(name = c("s", "a"), p = c(0.3, 0.1), n = c(400, 400))
  ci <- data.frame(
    name = c("stunting", "anemia"),
    p = c(0.3, 0.1),
    cv = c(0.1, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  pc <- data.frame(
    name = c("stunting", "anemia"),
    p = c(0.3, 0.1),
    n_1 = c(60, 60),
    take_2 = c(12, 12),
    icc_1 = c(0.02, 0.05)
  )
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55),
    unit_cost = c(1, 1.5, 1)
  )
  fd <- data.frame(
    province = c("North", "North", "South", "South"),
    stratum = c("Urban", "Rural", "Urban", "Rural"),
    N = c(2000, 3000, 1800, 3200),
    sd = c(12, 18, 10, 16),
    mean = c(55, 48, 58, 50)
  )
  fcl <- data.frame(
    stratum = c("Urban", "Rural"),
    N = c(50000, 150000),
    sd = c(0.45, 0.48),
    mean = c(0.35, 0.25),
    icc_1 = c(0.03, 0.08),
    cost_1 = c(300, 600),
    cost_2 = c(40, 60)
  )
  jf <- data.frame(
    stratum = c("North urban", "North rural", "South urban"),
    region = c("North", "North", "South"),
    N = c(1000, 1800, 1200)
  )
  jm <- data.frame(
    stratum = rep(jf$stratum, 2),
    name = rep(c("coverage", "income"), each = 3),
    p = c(0.5, 0.4, 0.6, NA, NA, NA),
    mean = c(NA, NA, NA, 50, 55, 60),
    sd = c(NA, NA, NA, 10, 12, 15)
  )
  jt <- data.frame(
    name = c("coverage", "income"),
    domain = c(".overall", "region"),
    level = c(NA, "North"),
    cv = c(0.06, NA),
    moe = c(NA, 3)
  )
  jo <- data.frame(name = c("coverage", "income"), priority = c(1, 2))
  mnd <- data.frame(domain = "region", level = "South", min_n = 150)
  amnd <- data.frame(
    domain = "province",
    level = c("North", "South"),
    min_n = c(300, 100)
  )
  jn <- c(100, 150, 120)
  rf <- data.frame(stratum = c("A", "B"), N = 1000, take_2 = 10)
  rp <- data.frame(stratum = rep(c("A", "B"), each = 20), psu_id = 1:40, N = 50)
  rm <- data.frame(stratum = c("A", "B"), name = "y", p = .3, icc_1 = .08)
  rt <- data.frame(name = "y", cv = .2, domain = "stratum", level = c("A", "B"))
  tf <- data.frame(
    stratum = c("A", "B", "C", "D"),
    share = c(0.35, 0.25, 0.25, 0.15),
    sd = c(12, 25, 8, 40),
    mean = c(40, 70, 35, 90),
    unit_cost = c(20, 50, 10, 90)
  )
  ptf <- transform(tf[1:2, ], share = c(0.6, 0.4), nu = c(0.4, 0.6))
  sf <- data.frame(
    N = c(50000, 120000),
    n = c(600, 400),
    sd = c(12, 20),
    mean = c(55, 48)
  )
  list(
    list("n_multi", "indicators", ind, function(t) n_multi(t)),
    list("n_multi domains", "indicators", dt, function(t) {
      n_multi(t, domains = "region")
    }),
    list("prec_multi", "indicators", pm, function(t) prec_multi(t)),
    list("n_cluster", "x", ci, function(t) {
      n_cluster(t, stage_cost = c(500, 50))
    }),
    list("prec_cluster", "x", pc, function(t) prec_cluster(t)),
    list("n_alloc", "frame", fr, function(t) n_alloc(t, cv = 0.03)),
    list("n_alloc domains", "frame", fd, function(t) {
      n_alloc(t, domains = "province", cv = 0.04)
    }),
    list("n_alloc domains", "min_n_domain", amnd, function(t) {
      n_alloc(fd, domains = "province", cv = 0.04, min_n_domain = t)
    }),
    list("n_alloc cluster", "frame", fcl, function(t) n_alloc(t, cv = 0.05)),
    list("prec_alloc", "frame", fr[1:4], function(t) {
      prec_alloc(t, n = c(200, 200, 200))
    }),
    list("n_alloc_joint", "frame", jf, function(t) {
      n_alloc_joint(t, jm, targets = jt)
    }),
    list("n_alloc_joint", "measures", jm, function(t) {
      n_alloc_joint(jf, t, targets = jt)
    }),
    list("n_alloc_joint", "targets", jt, function(t) {
      n_alloc_joint(jf, jm, targets = t)
    }),
    list("n_alloc_joint", "objective", jo, function(t) {
      n_alloc_joint(jf, jm, targets = jt, objective = t, budget = 400)
    }),
    list("n_alloc_joint", "min_n_domain", mnd, function(t) {
      n_alloc_joint(
        jf,
        jm,
        targets = jt,
        objective = "income",
        budget = 400,
        min_n_domain = t
      )
    }),
    list("n_alloc_joint", "psu", rp, function(t) {
      n_alloc_joint(rf, measures = rm, targets = rt, psu = t)
    }),
    list("prec_alloc_joint", "frame", jf, function(t) {
      prec_alloc_joint(t, jm, targets = jt, n = jn)
    }),
    list("prec_alloc_joint", "measures", jm, function(t) {
      prec_alloc_joint(jf, t, targets = jt, n = jn)
    }),
    list("prec_alloc_joint", "targets", jt, function(t) {
      prec_alloc_joint(jf, jm, targets = t, n = jn)
    }),
    list("prec_alloc_joint", "objective", jo, function(t) {
      prec_alloc_joint(jf, jm, targets = jt, objective = t, n = jn)
    }),
    list("prec_alloc_joint", "min_n_domain", mnd, function(t) {
      prec_alloc_joint(jf, jm, targets = jt, min_n_domain = t, n = jn)
    }),
    list("prec_alloc_joint", "psu", rp, function(t) {
      prec_alloc_joint(rf, measures = rm, targets = rt, psu = t, n = c(10, 10))
    }),
    list("n_twophase", "frame", tf, function(t) {
      n_twophase(t, phase1_cost = 1, budget = 50000)
    }),
    list("prec_twophase", "frame", ptf, function(t) {
      prec_twophase(t, n_phase1 = 2000, phase1_cost = 1)
    }),
    list("design_effect", "strata", sf, function(t) design_effect(strata = t))
  )
}

test_that("a column with several columns is an error that names it", {
  ## Oracle: the message names the table and the column. The first column
  ## of each wide variant is the original, so a silent result would pass
  ## the reader's own checks.
  checked <- character(0)
  for (case in table_cases()) {
    label <- case[[1]]
    arg <- case[[2]]
    tbl <- case[[3]]
    call <- case[[4]]
    for (col in names(tbl)) {
      wide <- list(
        mat = cbind(tbl[[col]], second_column(tbl[[col]])),
        df = data.frame(a = tbl[[col]], b = second_column(tbl[[col]]))
      )
      for (v in names(wide)) {
        t2 <- tbl
        t2[[col]] <- wide[[v]]
        expect_error(
          call(t2),
          paste0(
            "each column of '",
            arg,
            "' must hold one value per row. .",
            col,
            ". has several columns"
          ),
          label = paste(label, arg, col, v)
        )
      }
    }
    checked <- c(checked, paste(label, arg))
  }
  expect_setequal(
    checked,
    c(
      "n_multi indicators",
      "n_multi domains indicators",
      "prec_multi indicators",
      "n_cluster x",
      "prec_cluster x",
      "n_alloc frame",
      "n_alloc domains frame",
      "n_alloc cluster frame",
      "prec_alloc frame",
      "n_alloc_joint frame",
      "n_alloc_joint measures",
      "n_alloc_joint targets",
      "n_alloc_joint objective",
      "n_alloc_joint min_n_domain",
      "n_alloc_joint psu",
      "n_alloc domains min_n_domain",
      "prec_alloc_joint frame",
      "prec_alloc_joint measures",
      "prec_alloc_joint targets",
      "prec_alloc_joint objective",
      "prec_alloc_joint min_n_domain",
      "prec_alloc_joint psu",
      "n_twophase frame",
      "prec_twophase frame",
      "design_effect strata"
    )
  )
})

test_that("a one-column matrix or data frame gives the result of its vector", {
  ## Rung 5: the same call on the original table
  checked <- character(0)
  for (case in table_cases()) {
    tbl <- case[[3]]
    call <- case[[4]]
    base <- suppressWarnings(call(tbl))
    for (col in names(tbl)) {
      for (narrow in list(matrix(tbl[[col]]), data.frame(a = tbl[[col]]))) {
        t1 <- tbl
        t1[[col]] <- narrow
        expect_equal(
          suppressWarnings(call(t1)),
          base,
          label = paste(case[[1]], case[[2]], col)
        )
      }
    }
    checked <- c(checked, paste(case[[1]], case[[2]]))
  }
  expect_length(checked, 25L)
})

test_that("an unused column is checked, a list column is accepted", {
  fr <- data.frame(
    stratum = c("A", "B"),
    N = c(1000, 1500),
    sd = c(5, 9),
    mean = c(10, 20)
  )
  base <- n_alloc(fr, cv = 0.05)
  coords <- fr
  coords$xy <- cbind(c(1, 2), c(3, 4))
  expect_error(
    n_alloc(coords, cv = 0.05),
    "each column of 'frame' must hold one value per row. .xy. has several"
  )
  listed <- fr
  listed$shape <- list(1:2, 3:5)
  expect_identical(as.integer(n_alloc(listed, cv = 0.05)), as.integer(base))
})

test_that("the profile route and a refit reach the column check", {
  fr <- data.frame(stratum = c("A", "B"), N = c(1000, 1500), sd = c(5, 9))
  fr$mean <- cbind(c(10, 20), c(1, 2))
  expect_error(
    n_alloc(fr, cv = 0.05, plan = svyplan(deff = 1.5)),
    "each column of 'frame'"
  )
  expect_error(
    svyplan(deff = 1.5) |> n_alloc(fr, cv = 0.05),
    "each column of 'frame'"
  )
  ind <- data.frame(name = "a", p = 0.3, n = 400)
  ind$deff <- cbind(1.5, 2)
  expect_error(prec_multi(ind), "each column of 'indicators'")
})

## varcomp() reads its outcome as one value per unit

varcomp_sample <- function() {
  set.seed(314)
  data.frame(
    income = rnorm(200, 50000, 10000),
    district = rep(1:20, each = 10)
  )
}

test_that("a wide outcome is an error in each varcomp() interface", {
  d <- varcomp_sample()
  wide <- cbind(d$income, d$income / 1000)
  w <- d
  w$income <- wide
  expect_error(
    varcomp(income ~ district, data = w),
    "the outcome 'income' must hold one value per row"
  )
  expect_error(
    varcomp(wide, stage_id = list(d$district)),
    "the outcome 'x' must hold one value per row"
  )
  skip_if_not_installed("survey")
  des <- survey::svydesign(ids = ~district, weights = ~1, data = w)
  expect_error(
    varcomp(des, ~income),
    "the outcome 'income' must hold one value per row"
  )
})

test_that("a one-column outcome gives the components of its vector", {
  ## Rung 5: the same data with the outcome as a plain vector
  d <- varcomp_sample()
  plain <- d
  plain$income <- as.vector(scale(d$income))
  ref <- suppressWarnings(varcomp(income ~ district, data = plain))
  s <- d
  s$income <- scale(d$income)
  fit <- suppressWarnings(varcomp(income ~ district, data = s))
  expect_null(dim(fit$var_ratio))
  expect_equal(fit$var_ratio, ref$var_ratio, tolerance = 1e-12)
  expect_equal(fit$icc, ref$icc, tolerance = 1e-12)
  vec <- suppressWarnings(
    varcomp(scale(d$income), stage_id = list(d$district))
  )
  expect_equal(vec$var_ratio, ref$var_ratio, tolerance = 1e-12)
})

test_that("two conditional weights are two variables or a list of two vectors", {
  ## Rung 5: the formula form ~ w2 + w3 on the same sample
  set.seed(1618)
  f <- data.frame(
    income = rnorm(400, 50000, 10000),
    district = rep(1:20, each = 20),
    village = rep(1:100, each = 4)
  )
  s <- f[sort(sample(400, 120)), ]
  s$w2 <- 5 / 2
  s$w3 <- 4 / 2
  expect_warning(
    ref <- varcomp(income ~ district / village, data = s, weights = ~ w2 + w3),
    class = "svyplan_warning_component_unidentified"
  )
  ids <- list(s$district, s$village)
  expect_warning(
    listed <- varcomp(s$income, stage_id = ids, weights = list(s$w2, s$w3)),
    class = "svyplan_warning_component_unidentified"
  )
  expect_equal(listed$var_ratio, ref$var_ratio, tolerance = 1e-12)
  expect_equal(listed$within_relvar, ref$within_relvar, tolerance = 1e-12)
  expect_error(
    varcomp(s$income, stage_id = ids, weights = cbind(s$w2, s$w3)),
    "or a list of two vectors"
  )
  s$W <- cbind(s$w2, s$w3)
  expect_error(
    varcomp(income ~ district / village, data = s, weights = ~W),
    "'W' has several columns. Give the stage-2 and stage-3 weights as two variables"
  )
})

test_that("a one-column matrix in newdata gives the prediction of its vector", {
  fit <- n_prop(p = .3, moe = .05)
  grid <- data.frame(moe = c(.05, .04))
  base <- predict(fit, grid)
  for (narrow in list(matrix(grid$moe), data.frame(a = grid$moe))) {
    nd <- data.frame(id = 1:2)[, 0, drop = FALSE]
    nd$moe <- narrow
    expect_identical(predict(fit, nd), base)
  }
})
