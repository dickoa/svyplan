test_that("varcomp 2-stage SRS formula interface works", {
  set.seed(1031)
  frame <- data.frame(
    income = rnorm(200, 50000, 10000),
    district = rep(1:20, each = 10)
  )
  result <- varcomp(income ~ district, data = frame)
  expect_s3_class(result, "svyplan_varcomp")
  expect_equal(result$stages, 2L)
  expect_true(result$icc >= 0 && result$icc <= 1)
  expect_true(result$var_ratio > 0)
  expect_true(result$unit_relvar > 0)
})

test_that("varcomp 2-stage SRS vector interface matches formula", {
  set.seed(1033)
  frame <- data.frame(
    income = rnorm(200, 50000, 10000),
    district = rep(1:20, each = 10)
  )
  result_formula <- varcomp(income ~ district, data = frame)
  result_vector <- varcomp(frame$income, stage_id = list(frame$district))

  expect_equal(
    result_vector$between_relvar,
    result_formula$between_relvar,
    tolerance = 1e-10
  )
  expect_equal(
    result_vector$within_relvar,
    result_formula$within_relvar,
    tolerance = 1e-10
  )
  expect_equal(result_vector$icc, result_formula$icc, tolerance = 1e-10)
})

test_that("unstratified variance components have explicit export schemas", {
  set.seed(1217)
  y <- rnorm(200, 50, 10)
  psu <- rep(seq_len(20), each = 10)
  ssu <- rep(seq_len(100), each = 2)

  two_stage <- varcomp(y, stage_id = list(psu))
  three_stage <- varcomp(y, stage_id = list(psu, ssu))
  two_df <- as.data.frame(two_stage)
  three_df <- as.data.frame(three_stage)

  expect_identical(
    names(two_df),
    c(
      "stages",
      "between_relvar",
      "within_relvar",
      "icc",
      "var_ratio",
      "unit_relvar"
    )
  )
  expect_identical(
    names(three_df),
    c(
      "stages",
      "between_relvar",
      "within_relvar_1",
      "within_relvar_2",
      "icc_1",
      "icc_2",
      "var_ratio_1",
      "var_ratio_2",
      "unit_relvar"
    )
  )
  expect_equal(two_df$icc, two_stage$icc)
  expect_equal(three_df$icc_1, three_stage$icc[["icc_1"]])
})

test_that("varcomp 2-stage SRS known values", {
  # Manually construct a known case
  set.seed(123)
  psu_id <- rep(1:10, each = 5)
  y <- rnorm(50, 100, 20)

  result <- varcomp(y, stage_id = list(psu_id))

  # Replicate ANOVA decomposition
  M <- 10L
  Ni <- as.numeric(table(psu_id))
  ti <- as.numeric(by(y, INDICES = psu_id, FUN = sum))
  S2Ui <- as.numeric(by(y, INDICES = psu_id, FUN = var))
  tbarU <- mean(ti)
  tU <- M * tbarU
  S2U1 <- var(ti)
  B2 <- S2U1 / tbarU^2
  W2 <- M * sum(Ni^2 * S2Ui) / tU^2

  expect_equal(result$between_relvar, B2, tolerance = 1e-10)
  expect_equal(result$within_relvar, W2, tolerance = 1e-10)
  expect_equal(result$icc, B2 / (B2 + W2), tolerance = 1e-10)
})

test_that("varcomp 2-stage PPS known values", {
  set.seed(456)
  psu_id <- rep(1:10, each = 5)
  y <- rnorm(50, 100, 20)
  pp <- rep(1 / 10, 10)

  result <- varcomp(y, stage_id = list(psu_id), prob = pp)
  expect_s3_class(result, "svyplan_varcomp")
  expect_equal(result$stages, 2L)

  # Replicate PPS decomposition
  Ni <- as.numeric(table(psu_id))
  cl_tots <- as.numeric(by(y, INDICES = psu_id, FUN = sum))
  cl_vars <- as.numeric(by(y, INDICES = psu_id, FUN = var))
  tU <- sum(cl_tots)
  S2U1 <- sum(pp * (cl_tots / pp - tU)^2)
  B2 <- S2U1 / tU^2
  W2 <- sum(Ni^2 * cl_vars / pp) / tU^2

  expect_equal(result$between_relvar, B2, tolerance = 1e-10)
  expect_equal(result$within_relvar, W2, tolerance = 1e-10)
})

test_that("varcomp 2-stage PPS with formula prob", {
  set.seed(789)
  frame <- data.frame(
    income = rnorm(50, 50000, 10000),
    district = rep(1:10, each = 5),
    pp = rep(1 / 10, 50)
  )
  result <- varcomp(income ~ district, data = frame, prob = ~pp)
  expect_s3_class(result, "svyplan_varcomp")
})

test_that("varcomp integrates with n_cluster", {
  set.seed(1039)
  frame <- data.frame(
    income = rnorm(200, 50000, 10000),
    district = rep(1:20, each = 10)
  )
  vc <- varcomp(income ~ district, data = frame)
  expect_warning(
    plan <- n_cluster(stage_cost = c(500, 50), icc = vc, budget = 100000),
    "the plan has 100 PSUs and the frame of 'icc' has 20"
  )
  expect_s3_class(plan, "svyplan_cluster")
})

test_that("varcomp validates inputs", {
  expect_error(varcomp("not_numeric"), "must be a formula")
  expect_error(varcomp(1:10), "'stage_id' must be a list")
  expect_error(varcomp(~x, data = data.frame(x = 1:10)), "must have a response")
  expect_error(
    varcomp(income ~ district, data = data.frame(x = 1:10)),
    "not found"
  )
})

test_that("varcomp handles lonely SSUs", {
  # One cluster with a single element
  psu_id <- c(1, 2, 2, 3, 3, 3)
  y <- c(10, 20, 25, 30, 35, 40)
  result <- varcomp(y, stage_id = list(psu_id))
  expect_s3_class(result, "svyplan_varcomp")
  expect_false(is.na(result$icc))
})

test_that("varcomp.survey.design matches formula interface", {
  skip_if_not_installed("survey")
  set.seed(1049)
  frame <- data.frame(
    income = rnorm(200, 50000, 10000),
    district = rep(1:20, each = 10)
  )
  ref <- varcomp(income ~ district, data = frame)

  dsgn <- survey::svydesign(
    ids = ~district,
    data = frame,
    weights = rep(1, 200)
  )
  result <- varcomp(dsgn, ~income)

  expect_s3_class(result, "svyplan_varcomp")
  expect_equal(result$between_relvar, ref$between_relvar, tolerance = 1e-10)
  expect_equal(result$within_relvar, ref$within_relvar, tolerance = 1e-10)
  expect_equal(result$icc, ref$icc, tolerance = 1e-10)
})

test_that("varcomp.survey.design works with strata", {
  skip_if_not_installed("survey")
  set.seed(1)
  frame <- data.frame(
    y = rnorm(200, 50, 10),
    cluster = rep(1:20, each = 10),
    stratum = rep(1:4, each = 50)
  )
  dsgn <- survey::svydesign(
    ids = ~cluster,
    strata = ~stratum,
    data = frame,
    weights = rep(1, 200),
    nest = TRUE
  )
  result <- varcomp(dsgn, ~y)
  expect_s3_class(result, "svyplan_varcomp")
  expect_equal(result$stages, 2L)

  # The design's own strata are used, so the result is per-stratum without
  # having to name them again. Asserting only that an icc is in [0, 1] would
  # pass whether or not they were read.
  expect_false(is.null(result$strata))
  expect_equal(nrow(result$strata), 4L)
  expect_setequal(as.character(result$strata$stratum), as.character(1:4))
  expect_true(all(result$strata$icc_1 >= 0 & result$strata$icc_1 <= 1))

  # and naming them explicitly is the same calculation
  explicit <- varcomp(dsgn, ~y, strata = ~stratum)
  expect_equal(result$strata$icc_1, explicit$strata$icc_1)
})

test_that("an explicit strata argument overrides the design's own", {
  skip_if_not_installed("survey")
  set.seed(1)
  frame <- data.frame(
    y = rnorm(200, 50, 10),
    cluster = rep(1:20, each = 10),
    stratum = rep(1:4, each = 50),
    other = rep(c("a", "b"), each = 100)
  )
  dsgn <- survey::svydesign(
    ids = ~cluster,
    strata = ~stratum,
    data = frame,
    weights = rep(1, 200),
    nest = TRUE
  )
  native <- varcomp(dsgn, ~y)
  override <- varcomp(dsgn, ~y, strata = ~other)
  expect_equal(nrow(native$strata), 4L)
  expect_equal(nrow(override$strata), 2L)
  expect_setequal(as.character(override$strata$stratum), c("a", "b"))
})

test_that("varcomp.survey.design gives an icc for n_cluster", {
  skip_if_not_installed("survey")
  set.seed(2)
  frame <- data.frame(
    income = rnorm(200, 50000, 10000),
    district = rep(1:20, each = 10)
  )
  dsgn <- survey::svydesign(
    ids = ~district,
    data = frame,
    weights = rep(1, 200)
  )
  vc <- varcomp(dsgn, ~income)
  plan <- n_cluster(stage_cost = c(500, 50), icc = vc, budget = 100000)
  expect_s3_class(plan, "svyplan_cluster")
})

test_that("3-stage varcomp with non-nested SSU IDs matches nested", {
  set.seed(3)
  psu_id <- rep(1:5, each = 10)
  ssu_id_non_nested <- rep(rep(1:2, each = 5), 5)
  ssu_id_nested <- interaction(psu_id, ssu_id_non_nested, drop = TRUE)
  y <- rnorm(50, 100, 20)
  pp <- rep(0.2, 5)

  res_non <- varcomp(y, stage_id = list(psu_id, ssu_id_non_nested), prob = pp)
  res_nested <- varcomp(y, stage_id = list(psu_id, ssu_id_nested), prob = pp)

  expect_equal(res_non$icc, res_nested$icc, tolerance = 1e-10)
  expect_equal(
    res_non$between_relvar,
    res_nested$between_relvar,
    tolerance = 1e-10
  )
  expect_equal(
    res_non$within_relvar,
    res_nested$within_relvar,
    tolerance = 1e-10
  )
})

test_that("all-singleton 2-stage returns icc = 1 with warning", {
  psu_id <- 1:10
  y <- rnorm(10, 100, 20)
  expect_warning(
    res <- varcomp(y, stage_id = list(psu_id)),
    "all clusters are singletons"
  )
  expect_equal(res$icc, 1)
  expect_false(is.nan(res$icc))
  expect_true(is.finite(res$var_ratio))
})

test_that("varcomp.survey.design validates inputs", {
  skip_if_not_installed("survey")
  frame <- data.frame(y = rnorm(50), cl = rep(1:10, each = 5))
  dsgn <- survey::svydesign(ids = ~cl, data = frame, weights = rep(1, 50))

  expect_error(varcomp(dsgn), "one-sided formula")
  expect_error(varcomp(dsgn, ~nonexistent), "not found")

  dsgn_nocl <- survey::svydesign(ids = ~1, data = frame, weights = rep(1, 50))
  expect_error(varcomp(dsgn_nocl, ~y), "no clusters")
})

test_that("a mismatched stage_id length is an error in varcomp", {
  expect_error(
    varcomp(1:10, stage_id = list(1:5)),
    "same as outcome vector"
  )
})

test_that("an empty stage_id is an error in varcomp", {
  expect_error(
    varcomp(1:10, stage_id = list()),
    "must not be empty"
  )
})

test_that("varcomp 2-stage SRS constant y gives icc = 0 with warning", {
  y <- rep(42, 50)
  psu_id <- rep(1:10, each = 5)
  expect_warning(
    res <- varcomp(y, stage_id = list(psu_id)),
    "no variance to split"
  )
  expect_equal(res$icc, 0)
  expect_equal(res$var_ratio, 1)
  expect_true(is.finite(res$icc))
  expect_true(is.finite(res$var_ratio))
})

test_that("varcomp 2-stage PPS constant y gives icc = 0 with warning", {
  y <- rep(42, 50)
  psu_id <- rep(1:10, each = 5)
  pp <- rep(0.1, 10)
  expect_warning(
    res <- varcomp(y, stage_id = list(psu_id), prob = pp),
    "no variance to split"
  )
  expect_equal(res$icc, 0)
  expect_equal(res$var_ratio, 1)
  expect_true(is.finite(res$icc))
  expect_true(is.finite(res$var_ratio))
})

test_that("varcomp 3-stage PPS constant y gives finite icc with warning", {
  y <- rep(42, 60)
  psu_id <- rep(1:6, each = 10)
  ssu_id <- rep(rep(1:2, each = 5), 6)
  pp <- rep(1 / 6, 6)
  expect_warning(
    res <- varcomp(y, stage_id = list(psu_id, ssu_id), prob = pp),
    "no variance to split"
  )
  expect_length(res$icc, 2)
  expect_true(all(is.finite(res$icc)))
  expect_true(all(is.finite(res$var_ratio)))
})

test_that("NA in the outcome vector is an error in varcomp", {
  expect_error(
    varcomp(c(1, 2, NA), stage_id = list(c(1, 1, 2))),
    "must not contain NA"
  )
})

test_that("an empty outcome vector is an error in varcomp", {
  expect_error(
    varcomp(numeric(0), stage_id = list(integer(0))),
    "non-empty numeric"
  )
})

test_that("varcomp accepts '/' and '%in%' for multi-stage formula", {
  set.seed(1)
  frame <- data.frame(
    y = rnorm(40),
    psu = rep(1:5, each = 8),
    ssu = rep(1:20, each = 2),
    pp = rep(1 / 5, 40)
  )
  expect_error(
    varcomp(y ~ psu + ssu, data = frame, prob = ~pp),
    "must express nesting"
  )
  expect_error(
    varcomp(y ~ psu * ssu, data = frame, prob = ~pp),
    "must express nesting"
  )
  expect_error(
    varcomp(y ~ psu + ssu + psu:ssu, data = frame, prob = ~pp),
    "must express nesting"
  )
  res_slash <- varcomp(y ~ psu / ssu, data = frame, prob = ~pp)
  res_in <- varcomp(y ~ ssu %in% psu, data = frame, prob = ~pp)
  expect_equal(res_slash$icc, res_in$icc, tolerance = 1e-10)
  expect_equal(
    res_slash$between_relvar,
    res_in$between_relvar,
    tolerance = 1e-10
  )
  expect_equal(res_slash$within_relvar, res_in$within_relvar, tolerance = 1e-10)
})

test_that("3-stage SRS works without prob", {
  set.seed(99)
  frame <- data.frame(
    y = rnorm(400, 50, 10),
    psu = rep(1:20, each = 20),
    ssu = rep(1:100, each = 4)
  )
  vc <- varcomp(y ~ psu / ssu, data = frame)
  expect_s3_class(vc, "svyplan_varcomp")
  expect_equal(vc$stages, 3L)
  expect_length(vc$icc, 2L)
  expect_length(vc$var_ratio, 2L)
  expect_true(all(vc$icc >= 0 & vc$icc <= 1))
})

test_that("3-stage SRS differs from PPS with uniform prob only in the between term", {
  set.seed(99)
  M <- 20
  frame <- data.frame(
    y = rnorm(400, 50, 10),
    psu = rep(1:M, each = 20),
    ssu = rep(1:100, each = 4),
    pp = rep(1 / M, 400),
    w = runif(400, 1, 3)
  )
  vc_srs <- varcomp(y ~ psu / ssu, data = frame)
  vc_pps <- varcomp(y ~ psu / ssu, data = frame, prob = ~pp)
  # SRS divides the spread of PSU totals by M - 1, the PPS expression by M.
  expect_equal(
    vc_srs$between_relvar,
    vc_pps$between_relvar * M / (M - 1),
    tolerance = 1e-10
  )
  expect_equal(vc_srs$within_relvar, vc_pps$within_relvar, tolerance = 1e-10)
  expect_equal(vc_srs$unit_relvar, vc_pps$unit_relvar, tolerance = 1e-10)
  expect_equal(vc_srs$icc[["icc_2"]], vc_pps$icc[["icc_2"]], tolerance = 1e-10)
  expect_equal(
    vc_srs$var_ratio[["var_ratio_2"]],
    vc_pps$var_ratio[["var_ratio_2"]],
    tolerance = 1e-10
  )
  within <- function(vc) vc$var_ratio[[1L]] * (1 - vc$icc[[1L]])
  expect_equal(within(vc_srs), within(vc_pps), tolerance = 1e-10)

  w_srs <- varcomp(y ~ psu / ssu, data = frame, weights = ~w)
  w_pps <- varcomp(y ~ psu / ssu, data = frame, prob = ~pp, weights = ~w)
  # A sample at equal draw probabilities is an SRS of the PSUs.
  expect_equal(w_srs$between_relvar, w_pps$between_relvar, tolerance = 1e-10)
  expect_equal(w_srs$within_relvar, w_pps$within_relvar, tolerance = 1e-10)
})

test_that("3-stage SRS between term matches the 2-stage one on the same PSUs", {
  set.seed(7)
  frame <- data.frame(
    y = rnorm(120, 20, 4) + rep(rnorm(6, 0, 3), each = 20),
    psu = rep(1:6, each = 20),
    ssu = rep(1:30, each = 4)
  )
  vc3 <- varcomp(frame$y, stage_id = list(frame$psu, frame$ssu))
  vc2 <- varcomp(frame$y, stage_id = list(frame$psu))
  expect_equal(vc3$between_relvar, vc2$between_relvar, tolerance = 1e-12)
})

test_that("3-stage SRS works with vector interface", {
  set.seed(99)
  y <- rnorm(400, 50, 10)
  psu <- rep(1:20, each = 20)
  ssu <- rep(1:100, each = 4)
  vc_vec <- varcomp(y, stage_id = list(psu, ssu))
  vc_frm <- varcomp(y ~ psu / ssu, data = data.frame(y, psu, ssu))
  expect_equal(vc_vec$icc, vc_frm$icc, tolerance = 1e-10)
  expect_equal(vc_vec$var_ratio, vc_frm$var_ratio, tolerance = 1e-10)
})

test_that("survey.design census of PSUs matches frame", {
  skip_if_not_installed("survey")
  set.seed(1051)
  frame <- data.frame(
    income = rnorm(200, 50000, 10000),
    district = rep(1:20, each = 10),
    N = 20
  )
  ref <- varcomp(income ~ district, data = frame)
  dsgn <- survey::svydesign(
    ids = ~district,
    data = frame,
    weights = rep(1, 200),
    fpc = ~N
  )
  result <- varcomp(dsgn, ~income)
  expect_equal(result$between_relvar, ref$between_relvar, tolerance = 1e-12)
  expect_equal(result$within_relvar, ref$within_relvar, tolerance = 1e-12)
  expect_equal(result$icc, ref$icc, tolerance = 1e-12)
  expect_equal(result$unit_relvar, ref$unit_relvar, tolerance = 1e-12)
  ## Without fpc the same PSUs are a with-replacement sample.
  wr <- varcomp(
    survey::svydesign(ids = ~district, data = frame, weights = rep(1, 200)),
    ~income
  )
  expect_equal(wr$icc, ref$icc, tolerance = 1e-12)
  expect_false(isTRUE(all.equal(wr$unit_relvar, ref$unit_relvar)))
})

test_that(
  "weighted correction shrinks the between component",
  quiet_unidentified({
    skip_if_not_installed("survey")
    set.seed(1061)
    frame <- data.frame(
      income = rnorm(200, 50000, 10000),
      district = rep(1:20, each = 10)
    )
    ref <- varcomp(income ~ district, data = frame)
    dsgn <- survey::svydesign(
      ids = ~district,
      data = frame,
      weights = rep(7, 200)
    )
    result <- varcomp(dsgn, ~income, weights = rep(7, 200))
    expect_lt(result$between_relvar, ref$between_relvar)
    expect_equal(result$within_relvar, ref$within_relvar, tolerance = 1e-12)
  })
)

test_that("survey.design method applies within-cluster weights", {
  skip_if_not_installed("survey")
  set.seed(7)
  M <- 50
  pop <- data.frame(psu = rep(seq_len(M), each = 80))
  pop$y <- rnorm(nrow(pop), rnorm(M, 100, 15)[pop$psu], 20)
  truth <- varcomp(y ~ psu, data = pop, estimator = "expansion")

  s <- do.call(
    rbind,
    lapply(split(pop, pop$psu), function(d) {
      q <- if (d$psu[1] %% 2 == 0) 8L else 24L
      out <- d[sample.int(nrow(d), q), ]
      out$w <- nrow(d) / q
      out
    })
  )
  dsgn <- survey::svydesign(ids = ~psu, weights = ~w, data = s)
  wtd <- varcomp(dsgn, ~y, weights = ~w, estimator = "expansion")
  unw <- varcomp(s$y, stage_id = list(s$psu), estimator = "expansion")

  expect_lt(abs(wtd$icc - truth$icc), 0.1)
  expect_lt(abs(wtd$icc - truth$icc), abs(unw$icc - truth$icc))
})

test_that("weighted 2-stage PPS recovers the population icc", {
  skip_if_not_installed("survey")
  set.seed(21)
  M <- 40
  sizes <- rep(c(60, 120), length.out = M)
  pop <- data.frame(psu = rep(seq_len(M), times = sizes))
  pop$y <- rnorm(nrow(pop), rnorm(M, 100, 15)[pop$psu], 20)
  pp <- sizes / sum(sizes)
  truth <- varcomp(pop$y, stage_id = list(pop$psu), prob = pp)

  s <- do.call(
    rbind,
    lapply(split(pop, pop$psu), function(d) {
      q <- if (nrow(d) > 100) 10L else 30L
      out <- d[sample.int(nrow(d), q), ]
      out$w <- nrow(d) / q
      out
    })
  )
  dsgn <- survey::svydesign(ids = ~psu, weights = ~w, data = s)
  wtd <- varcomp(dsgn, ~y, prob = pp, weights = ~w)
  unw <- varcomp(s$y, stage_id = list(s$psu), prob = pp)

  expect_lt(abs(wtd$icc - truth$icc), 0.1)
  expect_lt(abs(wtd$icc - truth$icc), abs(unw$icc - truth$icc))
})

test_that("per-stratum weighted results do not depend on other strata", {
  skip_if_not_installed("survey")
  set.seed(1063)
  d <- data.frame(
    y = rnorm(400, rep(c(10, 20), each = 200)),
    psu = rep(1:40, each = 10),
    region = rep(c("N", "S"), each = 200),
    w = rep(c(2, 8), each = 200)
  )
  dsgn <- survey::svydesign(ids = ~psu, weights = ~w, data = d)
  vc <- varcomp(dsgn, ~y, strata = ~region, weights = ~w)

  for (s in c("N", "S")) {
    sub <- d[d$region == s, ]
    dsub <- survey::svydesign(ids = ~psu, weights = ~w, data = sub)
    ref <- varcomp(dsub, ~y, weights = ~w)
    i <- match(s, vc$strata$stratum)
    expect_equal(vc$strata$icc_1[i], ref$icc)
    expect_equal(vc$strata$var_ratio_1[i], ref$var_ratio)
  }
})

test_that("3-stage survey.design census of PSUs matches frame", {
  skip_if_not_installed("survey")
  set.seed(11)
  M <- 30
  frame <- data.frame(
    psu = rep(1:M, each = 60),
    ssu = rep(rep(1:6, each = 10), times = M),
    N1 = M,
    N2 = 6
  )
  frame$y <- rnorm(nrow(frame), rnorm(M, 100, 12)[frame$psu], 15)
  ref <- varcomp(y ~ psu / ssu, data = frame)
  dsgn <- survey::svydesign(
    ids = ~ psu + ssu,
    data = frame,
    fpc = ~ N1 + N2
  )
  result <- varcomp(dsgn, ~y)
  expect_equal(result$icc, ref$icc, tolerance = 1e-12)
  expect_equal(result$within_relvar, ref$within_relvar, tolerance = 1e-12)
  expect_equal(result$unit_relvar, ref$unit_relvar, tolerance = 1e-12)
})

test_that("3-stage weighted components stay finite and bounded", {
  skip_if_not_installed("survey")
  set.seed(13)
  M <- 20
  frame <- data.frame(
    psu = rep(1:M, each = 40),
    ssu = rep(rep(1:4, each = 10), times = M)
  )
  frame$y <- rnorm(nrow(frame), rnorm(M, 100, 12)[frame$psu], 15)
  s <- frame[
    unlist(lapply(split(seq_len(nrow(frame)), frame$psu), function(ix) {
      sample(ix, 24)
    })),
  ]
  s$w <- 40 / 24
  dsgn <- survey::svydesign(ids = ~ psu + ssu, data = s, weights = ~w)
  res <- varcomp(dsgn, ~y, weights = ~w)
  expect_true(all(is.finite(res$icc)))
  expect_true(all(res$icc >= 0 & res$icc <= 1))
  expect_true(all(res$var_ratio > 0))
})

test_that("non-finite weights are an error in the survey.design method", {
  skip_if_not_installed("survey")
  frame <- data.frame(y = rnorm(50), cl = rep(1:10, each = 5))
  dsgn <- survey::svydesign(ids = ~cl, data = frame, weights = rep(1, 50))
  dsgn$prob <- rep(0, 50)
  expect_error(varcomp(dsgn, ~y), "positive and finite")
})

test_that("strata gives per-stratum components matching manual splits", {
  set.seed(3)
  d <- data.frame(
    region = rep(c("N", "S"), each = 400),
    ea = rep(1:40, each = 20),
    y = rnorm(800, rep(c(50, 70), each = 400), 15)
  )
  vc <- varcomp(y ~ ea, data = d, strata = ~region)
  expect_null(vc$icc)
  expect_equal(nrow(vc$strata), 2L)
  expect_equal(vc$strata$stratum, c("N", "S"))

  for (s in c("N", "S")) {
    sub <- d[d$region == s, ]
    ref <- varcomp(sub$y, stage_id = list(sub$ea))
    i <- match(s, vc$strata$stratum)
    expect_equal(vc$strata$icc_1[i], ref$icc)
    expect_equal(vc$strata$var_ratio_1[i], ref$var_ratio)
    expect_equal(vc$strata$unit_relvar[i], ref$unit_relvar)
    expect_equal(vc$strata$sd[i], sd(sub$y))
    expect_equal(vc$strata$mean[i], mean(sub$y))
  }

  expect_identical(as.data.frame(vc), vc$strata)
  expect_output(print(vc), "(2 stages, 2 strata)", fixed = TRUE)
})

test_that("strata works for 3-stage and the vector interface", {
  set.seed(5)
  d <- data.frame(
    dom = rep(c("A", "B"), each = 240),
    psu = rep(1:24, each = 20),
    ssu = rep(rep(1:4, each = 5), times = 24),
    y = rnorm(480, 100, 20)
  )
  vc <- varcomp(d$y, stage_id = list(d$psu, d$ssu), strata = d$dom)
  expect_equal(vc$stages, 3L)
  expect_true(all(
    c(
      "icc_1",
      "icc_2",
      "var_ratio_1",
      "var_ratio_2",
      "within_relvar_1",
      "within_relvar_2"
    ) %in%
      names(vc$strata)
  ))
})

test_that("strata works on survey.design objects", {
  skip_if_not_installed("survey")
  set.seed(9)
  d <- data.frame(
    region = rep(c("N", "S"), each = 300),
    ea = rep(1:30, each = 20),
    y = rnorm(600, 60, 12)
  )
  dsgn <- survey::svydesign(ids = ~ea, data = d, weights = rep(1, 600))
  vc <- varcomp(dsgn, ~y, strata = ~region)
  ref <- varcomp(y ~ ea, data = d, weights = rep(1, 600), strata = ~region)
  expect_equal(vc$strata, ref$strata)
})

test_that("a stratified varcomp is an error where an overall one is required", {
  set.seed(3)
  d <- data.frame(
    region = rep(c("N", "S"), each = 200),
    ea = rep(1:20, each = 20),
    y = rnorm(400, 50, 10)
  )
  vc <- varcomp(y ~ ea, data = d, strata = ~region)
  expect_error(
    n_cluster(stage_cost = c(500, 50), icc = vc, cv = 0.05),
    "stratified varcomp"
  )
  expect_error(design_effect(vc, take = 10), "stratified varcomp")
  expect_error(prec_cluster(n = c(20, 10), icc = vc), "stratified varcomp")
  pooled <- varcomp(y ~ ea, data = d)
  pooled_df <- as.data.frame(pooled)
  expect_equal(nrow(pooled_df), 1L)
  expect_equal(pooled_df$icc, pooled$icc)
})

test_that("strata validates inputs", {
  y <- rnorm(40)
  id <- rep(1:4, each = 10)
  expect_error(
    varcomp(y, stage_id = list(id), strata = rep("a", 39)),
    "same length"
  )
  expect_error(
    varcomp(
      y,
      stage_id = list(rep(1:6, each = 5)),
      strata = rep(c("a", "b"), each = 20)
    ),
    "must have length 40"
  )
  expect_error(
    varcomp(y, stage_id = list(id), strata = c(NA, rep("a", 39))),
    "NA"
  )
  expect_error(
    varcomp(
      y,
      stage_id = list(id),
      strata = rep(c("a", "b"), each = 20),
      prob = rep(0.25, 4)
    ),
    "one value per observation"
  )
})

test_that("single-PSU data is an error with a clear message", {
  y <- rnorm(20)
  expect_error(varcomp(y, stage_id = list(rep(1, 20))), "at least two PSUs")
  d <- data.frame(
    y = rnorm(60),
    psu = c(rep(1, 20), rep(2:3, each = 20)),
    region = c(rep("Solo", 20), rep("Duo", 40))
  )
  expect_error(
    varcomp(y ~ psu, data = d, strata = ~region),
    "stratum 'Solo': at least two PSUs"
  )
  expect_error(
    varcomp(y ~ psu, data = d, strata = ~region),
    "n_alloc_joint\\(psu =\\), leave its icc_1 NA"
  )
  ## The stratum's error kept its message and lost its class, so a caller
  ## catching svyplan_error_single_psu missed it only when the data had strata.
  expect_error(
    varcomp(y ~ psu, data = d, strata = ~region),
    "stratum 'Solo'",
    class = "svyplan_error_single_psu"
  )
  expect_error(
    varcomp(y, stage_id = list(rep(1, 20))),
    class = "svyplan_error_single_psu"
  )
  # The register hint is for strata only. An unstratified call has no
  # stratum to leave out.
  err <- tryCatch(
    varcomp(y, stage_id = list(rep(1, 20))),
    error = conditionMessage
  )
  expect_false(grepl("n_alloc", err))
})

test_that("a single-PSU stratum gets the same message under PPS", {
  d <- data.frame(
    y = rnorm(60),
    psu = c(rep(1, 20), rep(2:3, each = 20)),
    region = c(rep("Solo", 20), rep("Duo", 40))
  )
  d$share <- ave(d$y, d$psu, FUN = length) / ave(d$y, d$region, FUN = length)
  expect_error(
    varcomp(y ~ psu, data = d, strata = ~region, prob = ~share),
    "stratum 'Solo': at least two PSUs"
  )
  expect_error(
    varcomp(y ~ psu, data = d, strata = ~region, prob = ~share),
    "n_alloc_joint\\(psu =\\), leave its icc_1 NA"
  )
  expect_error(
    varcomp(rnorm(20), stage_id = list(rep(1, 20)), prob = 1),
    "at least two PSUs"
  )
})

test_that("varcomp validates outcomes, stage ids, and probabilities", {
  psu <- rep(1:3, each = 2)
  expect_error(varcomp(c(1, 2, Inf, 4, 5, 6), stage_id = list(psu)), "finite")
  expect_error(
    varcomp(1:6, stage_id = list(c(1, 1, NA, NA, 3, 3))),
    "must not contain NA"
  )
  expect_error(
    varcomp(1:6, stage_id = list(psu), prob = c(1.2, -0.1, -0.1)),
    "strictly between 0 and 1"
  )
  expect_error(
    varcomp(1:6, stage_id = list(psu), prob = c(0.5, 0.5, 0)),
    "strictly between 0 and 1"
  )
  expect_error(
    varcomp(1:6, stage_id = list(psu), prob = c(0.2, 0.8, 0.3, 0.3, 0.5, 0.5)),
    "constant within each PSU"
  )
})

test_that("named per-PSU probabilities are matched by PSU id", {
  psu <- rep(1:3, each = 2)
  a <- varcomp(
    1:6,
    stage_id = list(psu),
    prob = c("1" = 0.2, "2" = 0.3, "3" = 0.5)
  )
  b <- varcomp(
    1:6,
    stage_id = list(psu),
    prob = c("3" = 0.5, "1" = 0.2, "2" = 0.3)
  )
  expect_equal(a$between_relvar, b$between_relvar)
  expect_equal(a$icc, b$icc)
  expect_error(
    varcomp(
      1:6,
      stage_id = list(psu),
      prob = c("1" = 0.2, "2" = 0.3, "9" = 0.5)
    ),
    "must match the PSU identifiers"
  )
})

test_that("formula and vector 'weights' match the survey.design method", {
  skip_if_not_installed("survey")
  set.seed(11)
  s <- data.frame(
    y = rnorm(120, rep(c(10, 20, 30), each = 40)),
    psu = rep(1:12, each = 10),
    w = rep(c(5, 9), each = 60)
  )
  dsgn <- survey::svydesign(ids = ~psu, weights = ~w, data = s)
  ref <- varcomp(dsgn, ~y, weights = ~w)

  frm <- varcomp(y ~ psu, data = s, weights = ~w)
  expect_equal(frm$between_relvar, ref$between_relvar, tolerance = 1e-12)
  expect_equal(frm$within_relvar, ref$within_relvar, tolerance = 1e-12)
  expect_equal(frm$icc, ref$icc, tolerance = 1e-12)

  vec <- varcomp(s$y, stage_id = list(s$psu), weights = s$w)
  expect_equal(vec$icc, ref$icc, tolerance = 1e-12)
  expect_equal(vec$var_ratio, ref$var_ratio, tolerance = 1e-12)
})

test_that("'weights' works with a PPS first stage and with strata", {
  skip_if_not_installed("survey")
  set.seed(12)
  s <- data.frame(
    y = rnorm(160, rep(c(5, 15, 25, 35), each = 40)),
    psu = rep(1:16, each = 10),
    region = rep(c("N", "S"), each = 80),
    w = rep(c(4, 8), times = 80)
  )
  pp <- rep(1 / 16, 16)
  dsgn <- survey::svydesign(ids = ~psu, weights = ~w, data = s)
  ref <- varcomp(dsgn, ~y, prob = pp, weights = ~w)
  frm <- varcomp(y ~ psu, data = s, weights = ~w, prob = pp)
  expect_equal(frm$between_relvar, ref$between_relvar, tolerance = 1e-12)
  expect_equal(frm$icc, ref$icc, tolerance = 1e-12)

  ref_s <- varcomp(dsgn, ~y, strata = ~region, weights = ~w)
  frm_s <- varcomp(y ~ psu, data = s, weights = ~w, strata = ~region)
  expect_equal(frm_s$strata$icc_1, ref_s$strata$icc_1, tolerance = 1e-12)
  expect_equal(frm_s$strata$sd, ref_s$strata$sd, tolerance = 1e-12)
})

test_that("unit 'weights' keep the frame icc and mark a sample", {
  set.seed(13)
  frame <- data.frame(
    y = rnorm(100, 50, 10),
    psu = rep(1:10, each = 10)
  )
  ref <- varcomp(y ~ psu, data = frame)
  wtd <- varcomp(y ~ psu, data = frame, weights = rep(1, 100))
  expect_equal(wtd$icc, ref$icc, tolerance = 1e-12)
  expect_identical(wtd$input, "weighted")
  expect_false(isTRUE(all.equal(wtd$unit_relvar, ref$unit_relvar)))
})

test_that("'weights' argument is validated", {
  s <- data.frame(y = rnorm(20), psu = rep(1:4, each = 5), w = 2)
  expect_error(
    varcomp(y ~ psu, data = s, weights = rep(-1, 20)),
    "positive and finite"
  )
  expect_error(
    varcomp(y ~ psu, data = s, weights = rep(NA_real_, 20)),
    "positive and finite"
  )
  expect_error(
    varcomp(s$y, stage_id = list(s$psu), weights = c(2, 2)),
    "same length as the outcome"
  )
  expect_error(
    varcomp(y ~ psu, data = s, weights = ~nope),
    "not found in 'data'"
  )
  expect_error(
    varcomp(y ~ psu, data = s, weights = ~ w + y + psu),
    "one variable, or two for the stage-2 and stage-3 weights"
  )
  expect_error(
    varcomp(s$y, stage_id = list(s$psu), weights = list(s$w, s$w)),
    "this design has two stages"
  )
})

test_that("formula interface warns on a samplyr sample without weights", {
  ## PSU means far apart, so the between component is always identified.
  y <- rep(c(1, 3, 6, 10), each = 5) + rep(-2:2, 4) / 4
  s <- data.frame(y = y, psu = rep(1:4, each = 5), w = 2)
  class(s) <- c("tbl_sample", "data.frame")
  expect_warning(varcomp(y ~ psu, data = s), "population frame")
  expect_no_warning(varcomp(y ~ psu, data = s, weights = ~w))
})

test_that("a zero-mean outcome keeps icc and var_ratio, which do not use the mean", {
  # nonconstant, but centred on zero: every relvariance is infinite while the
  # split between the components is unaffected
  y <- rep(c(-2, -1, 1, 2), each = 4) + rep(c(-0.2, -0.1, 0.1, 0.2), 4)
  psu_id <- rep(seq_len(4), each = 4)
  expect_gt(var(y), 1)
  expect_equal(mean(y), 0)

  expect_warning(
    res <- varcomp(y, stage_id = list(psu_id)),
    "mean is approximately zero"
  )
  expect_true(is.infinite(res$between_relvar))
  expect_true(is.infinite(res$unit_relvar))

  # the same components read off a shifted copy, where nothing is degenerate
  shifted <- varcomp(y + 100, stage_id = list(psu_id))
  expect_equal(res$icc, shifted$icc)
  expect_equal(res$var_ratio, shifted$var_ratio)
  expect_gt(res$icc, 0.9)
})

test_that("a mean left just off zero by rounding is still treated as zero", {
  # whether the terms of a centred outcome cancel to exactly zero depends on
  # the width of the accumulator, so the same data gives a mean of 0 on one
  # platform and of 1e-17 on another. Both are the same zero mean.
  y <- rep(c(-2, -1, 1, 2), each = 4) + rep(c(-0.2, -0.1, 0.1, 0.2), 4)
  y[1] <- y[1] + 1e-15
  psu_id <- rep(seq_len(4), each = 4)
  expect_gt(abs(mean(y)), 0)

  expect_warning(
    res <- varcomp(y, stage_id = list(psu_id)),
    "mean is approximately zero"
  )
  expect_true(is.infinite(res$between_relvar))
  expect_true(is.infinite(res$within_relvar))
  expect_true(is.infinite(res$unit_relvar))

  shifted <- varcomp(y + 100, stage_id = list(psu_id))
  expect_equal(res$icc, shifted$icc)
  expect_equal(res$var_ratio, shifted$var_ratio)
})

test_that("relvariances do not depend on the outcome's unit of measurement", {
  y <- rep(c(-2, -1, 1, 2), each = 4) + rep(c(-0.2, -0.1, 0.1, 0.2), 4) + 3
  psu_id <- rep(seq_len(4), each = 4)
  ref <- varcomp(y, stage_id = list(psu_id))
  tiny <- varcomp(y * 1e-9, stage_id = list(psu_id))

  expect_equal(tiny$between_relvar, ref$between_relvar)
  expect_equal(tiny$unit_relvar, ref$unit_relvar)
  expect_equal(tiny$icc, ref$icc)
})

test_that("a zero mean and a constant outcome give different warnings", {
  psu_id <- rep(seq_len(4), each = 4)
  collect <- function(expr) {
    msgs <- character()
    withCallingHandlers(
      expr,
      warning = function(w) {
        msgs <<- c(msgs, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    msgs
  }

  zero_mean <- collect(varcomp(rep(c(-1, 1), 8), stage_id = list(psu_id)))
  constant <- collect(varcomp(rep(7, 16), stage_id = list(psu_id)))

  expect_true(any(grepl("mean is approximately zero", zero_mean)))
  expect_false(any(grepl("no variance to split", zero_mean)))
  expect_true(any(grepl("no variance to split", constant)))
  expect_false(any(grepl("mean is approximately zero", constant)))
})

test_that("a constant outcome is degenerate whether or not weights are given", {
  # centring a constant outcome cancels exactly under equal weights only, so
  # the weighted variance bottoms out at rounding noise rather than at zero
  psu_id <- rep(seq_len(4), each = 3)
  for (seed in c(1L, 4L, 7L, 8L)) {
    set.seed(seed)
    w <- runif(12, 1.3, 10)
    expect_warning(
      res <- varcomp(rep(7, 12), stage_id = list(psu_id), weights = w),
      "no variance to split"
    )
    expect_identical(res$icc, 0)
    expect_identical(res$var_ratio, 1)
  }
})

## Back-out of an icc from a published design effect

test_that("varcomp inverts the two-stage clustering identity", {
  vc <- varcomp(deff = 1.8, take = 20)
  expect_s3_class(vc, "svyplan_varcomp")
  expect_identical(vc$source, "deff")
  expect_identical(vc$stages, 2L)
  expect_equal(vc$icc, (1.8 - 1) / 19)
  expect_identical(vc$var_ratio, 1)
  expect_identical(vc$params$take, 20)

  vk <- varcomp(deff = 1.8, take = 20, var_ratio = 1.2)
  expect_equal(vk$icc, (1.8 / 1.2 - 1) / 19)
  expect_identical(vk$var_ratio, 1.2)
})

test_that("a design effect identifies icc and var_ratio and nothing else", {
  vc <- varcomp(deff = 1.8, take = 20)
  expect_identical(vc$between_relvar, NA_real_)
  expect_identical(vc$within_relvar, NA_real_)
  expect_identical(vc$unit_relvar, NA_real_)
  expect_null(vc$strata)
})

test_that("the round trip returns the design effect at the source take", {
  vc <- varcomp(deff = 1.8, take = 20)
  expect_equal(as.double(design_effect(vc, take = 20)), 1.8)
  vk <- varcomp(deff = 2.4, take = 15, var_ratio = 1.3)
  expect_equal(as.double(design_effect(vk, take = 15)), 2.4)
})

test_that("re-planning at another take moves the design effect", {
  vc <- varcomp(deff = 1.8, take = 20)
  smaller <- as.double(design_effect(vc, take = 12))
  expect_lt(smaller, 1.8)
  expect_equal(smaller, 1 + vc$icc * 11)
})

test_that("design_effect does not read the source take back", {
  vc <- varcomp(deff = 1.8, take = 20)
  expect_error(design_effect(vc), "give the planned take")
  expect_error(design_effect(vc), "take = 20")
})

test_that("the identifying take is the size-weighted average", {
  takes <- c(18, 22, 20, 25, 15)
  vc <- varcomp(deff = 1.8, take = takes)
  b_star <- sum(takes^2) / sum(takes)
  expect_equal(vc$params$take, b_star)
  expect_equal(vc$params$take_nominal, mean(takes))
  expect_equal(vc$icc, (1.8 - 1) / (b_star - 1))

  # b* = b_bar (1 + cv_b^2) with the population cv, and never below b_bar
  cv_b <- sqrt(mean((takes - mean(takes))^2)) / mean(takes)
  expect_equal(b_star, mean(takes) * (1 + cv_b^2))
  expect_gt(b_star, mean(takes))
})

test_that("a constant take reduces to itself", {
  vc <- varcomp(deff = 1.8, take = rep(20, 7))
  expect_equal(vc$params$take, 20)
  expect_equal(vc$icc, varcomp(deff = 1.8, take = 20)$icc)
  expect_equal(
    varcomp(deff = 1.8, take = 20, cv_take = 0)$icc,
    varcomp(deff = 1.8, take = 20)$icc
  )
})

test_that("cv_take is the summary form of the same reduction", {
  takes <- c(18, 22, 20, 25, 15)
  cv_b <- sqrt(mean((takes - mean(takes))^2)) / mean(takes)
  expect_equal(
    varcomp(deff = 1.8, take = mean(takes), cv_take = cv_b)$icc,
    varcomp(deff = 1.8, take = takes)$icc
  )
})

test_that("the nominal take overstates a positive icc", {
  nominal <- varcomp(deff = 1.8, take = 20)$icc
  weighted <- varcomp(deff = 1.8, take = 20, cv_take = 0.3)$icc
  expect_lt(weighted, nominal)
  expect_equal(c(nominal, weighted), c(0.8 / 19, 0.8 / 20.8))
  # The relative overstatement tracks the relative gap in the take.
  expect_equal(
    (nominal - weighted) / weighted,
    (20 * 1.09 - 20) / (20 - 1),
    tolerance = 0.02
  )
})

test_that("a published standard error forms the same design effect", {
  se <- 0.021
  p <- 0.30
  n <- 1200
  deff <- se^2 / (p * (1 - p) / n)
  expect_equal(
    varcomp(se = se, p = p, n = n, take = 20)$icc,
    varcomp(deff = deff, take = 20)$icc
  )
  expect_equal(
    varcomp(se = 1.2, var = 900, n = 1200, take = 20)$icc,
    varcomp(deff = 1.2^2 / (900 / 1200), take = 20)$icc
  )
})

test_that("a published DEFT is squared and its weighting loss divided out", {
  deft <- 1.582
  published <- varcomp(deff = deft^2, take = 12.3)
  expect_equal(published$icc, (deft^2 - 1) / 11.3)
  expect_equal(round(published$icc, 3), 0.133)
  clustering <- varcomp(deff = deft^2 / 1.4, take = 12.3)
  expect_equal(round(clustering$icc, 3), 0.070)

  carried <- varcomp(deff = deft^2, take = 12.3, var_ratio = 1.4)
  expect_equal(carried$icc, clustering$icc)
  expect_equal(
    as.double(design_effect(carried, take = 15)),
    1.4 * as.double(design_effect(clustering, take = 15))
  )

  kish <- design_effect(weights = rep(c(1, 4), c(300, 100)))
  expect_equal(as.double(kish), 76 / 49)
  expect_equal(
    varcomp(deff = deft^2 / kish, take = 12.3)$icc,
    (deft^2 * 49 / 76 - 1) / 11.3
  )
  restored <- design_effect(clustering, take = 15) * kish
  expect_equal(
    n_prop(p = 0.28, cv = 0.05, deff = restored)$params$deff,
    as.double(restored)
  )

  se <- 0.021
  formed <- se^2 / (0.30 * 0.70 / 1200)
  expect_equal(
    varcomp(deff = formed / kish, take = 20)$icc,
    varcomp(se = se, p = 0.30, n = 1200, take = 20, var_ratio = kish)$icc
  )
})

test_that("a design effect below var_ratio gives a negative icc and warns", {
  expect_warning(
    vc <- varcomp(deff = 0.8, take = 20),
    "design effect without clustering is 'var_ratio'"
  )
  expect_lt(vc$icc, 0)
  expect_equal(vc$icc, (0.8 - 1) / 19)
  # the warning says where the value will be refused
  expect_error(design_effect(vc, take = 20), "must be in \\[0, 1\\]")
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = vc,
      budget = 1e5,
      unit_relvar = 0.6
    ),
    "must be in \\[0, 1\\]"
  )
})

test_that("an icc above 1 warns rather than being clamped", {
  expect_warning(vc <- varcomp(deff = 30, take = 20), "unequal weighting")
  expect_gt(vc$icc, 1)
})

test_that("the derivation validates its inputs", {
  expect_error(varcomp(deff = 1.8), "'take' is required")
  expect_error(varcomp(deff = 1.8, take = 1), "must exceed 1")
  expect_error(varcomp(deff = 1.8, take = 0.5), "must exceed 1")
  expect_error(varcomp(deff = 1.8, take = -2), "positive and finite")
  expect_error(varcomp(deff = 1.8, take = NA_real_), "positive and finite")
  expect_error(varcomp(deff = 0, take = 20), "'deff' must be positive")
  expect_error(varcomp(deff = 1.8, take = 20, cv_take = -0.1), "non-negative")
  expect_error(
    varcomp(deff = 1.8, take = c(10, 20), cv_take = 0.2),
    "takes that were not supplied"
  )
  expect_error(
    varcomp(deff = 1.8, take = 20, var_ratio = 0),
    "'var_ratio' must be positive"
  )
})

test_that("an icc derived from a design effect is two-stage, and a take vector gives PSU sizes", {
  vc <- varcomp(deff = 1.8, take = c(20, 4))
  expect_identical(vc$stages, 2L)
  take <- sum(c(20, 4)^2) / sum(c(20, 4))
  expect_equal(vc$icc, (1.8 - 1) / (take - 1))
  expect_error(varcomp(deff = 1.8, take = 20, take_3 = 4), "unused argument")
})

test_that("the two derivation entry points do not combine", {
  expect_error(
    varcomp(deff = 1.8, se = 0.02, take = 20),
    "either 'deff' or 'se'"
  )
  expect_error(
    varcomp(deff = 1.8, take = 20, p = 0.3),
    "'deff' is already the design effect"
  )
  expect_error(
    varcomp(se = 0.021, n = 1200, take = 20),
    "'p' for a proportion or 'var' for a mean"
  )
  expect_error(
    varcomp(se = 0.021, p = 0.3, var = 4, n = 1200, take = 20),
    "'p' for a proportion or 'var' for a mean"
  )
  expect_error(
    varcomp(se = 0.021, p = 1.3, n = 1200, take = 20),
    "'p' must be in \\(0, 1\\)"
  )
})

test_that("derivation arguments and data do not combine", {
  set.seed(88)
  y <- rnorm(40)
  psu <- rep(1:8, each = 5)
  expect_error(
    varcomp(y, stage_id = list(psu), deff = 1.8, take = 20),
    "takes no data"
  )
  expect_error(
    varcomp(y, stage_id = list(psu), take = 20),
    "belongs to the design effect back-out"
  )
  expect_error(
    varcomp(y, stage_id = list(psu), cv_take = 0.2, var_ratio = 2),
    "belong to the design effect back-out"
  )
})

test_that("an estimated varcomp keeps the data provenance", {
  set.seed(404)
  frame <- data.frame(y = rnorm(200, 50, 10), psu = rep(1:20, each = 10))
  vc <- varcomp(y ~ psu, data = frame)
  expect_identical(vc$source, "data")
  expect_identical(vc$params, list())
  expect_identical(varcomp(y ~ psu, data = frame, strata = NULL)$source, "data")
})

test_that("a design effect without unit_relvar plans a budget but no cv", {
  vc <- varcomp(deff = 1.8, take = 20)
  expect_true(is.na(
    n_cluster(stage_cost = c(500, 50), icc = vc, budget = 1e5)$continuous$cv
  ))
  expect_true(is.na(prec_cluster(n = c(40, 20), icc = vc)$cv))
  expect_error(
    n_cluster(stage_cost = c(500, 50), icc = vc, cv = 0.05),
    "a 'cv' target requires 'unit_relvar'"
  )

  res <- n_cluster(
    stage_cost = c(500, 50),
    icc = vc,
    budget = 1e5,
    unit_relvar = 0.6
  )
  expect_s3_class(res, "svyplan_cluster")
  expect_equal(res$params$unit_relvar, 0.6)
  expect_equal(unname(res$params$icc), vc$icc)
})

test_that("a plan supplies the unit relvariance a design effect cannot", {
  vc <- varcomp(deff = 1.8, take = 20)
  bare <- svyplan(stage_cost = c(500, 50))
  expect_true(is.na(
    n_cluster(icc = vc, budget = 1e5, plan = bare)$continuous$cv
  ))
  filled <- svyplan(stage_cost = c(500, 50), unit_relvar = 0.6)
  expect_equal(
    n_cluster(icc = vc, budget = 1e5, plan = filled)$continuous$cv,
    n_cluster(
      stage_cost = c(500, 50),
      icc = vc,
      budget = 1e5,
      unit_relvar = 0.6
    )$continuous$cv
  )
})

test_that("a unit relvariance given with an estimated varcomp is an error", {
  set.seed(77)
  frame <- data.frame(y = rnorm(200, 50, 10), psu = rep(1:20, each = 10))
  vc <- varcomp(y ~ psu, data = frame)
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = vc,
      budget = 1e5,
      unit_relvar = 99
    ),
    "'unit_relvar' is set by the varcomp\\(\\) result"
  )
  expect_error(
    prec_cluster(n = c(40, 20), icc = vc, unit_relvar = 99),
    "Leave it unset in prec_cluster\\(\\)"
  )
})

test_that("a variance ratio given with a varcomp is an error", {
  set.seed(77)
  frame <- data.frame(y = rnorm(200, 50, 10), psu = rep(1:20, each = 10))
  est <- varcomp(y ~ psu, data = frame)
  back <- varcomp(deff = 1.8, take = 20)
  expect_error(
    n_cluster(stage_cost = c(500, 50), icc = est, cv = 0.05, var_ratio = 3),
    "or pass 'icc' as numbers"
  )
  expect_error(
    n_cluster(
      stage_cost = c(500, 50),
      icc = back,
      cv = 0.05,
      unit_relvar = 0.6,
      var_ratio = 3
    ),
    "varcomp\\(deff = , var_ratio = \\)"
  )
  expect_error(
    prec_cluster(n = c(40, 20), icc = back, unit_relvar = 0.6, var_ratio = 3),
    "'var_ratio' is set by the varcomp\\(\\) result"
  )
  expect_equal(
    n_cluster(
      stage_cost = c(500, 50),
      icc = varcomp(deff = 1.8, take = 20, var_ratio = 1.2),
      cv = 0.05,
      unit_relvar = 0.6
    )$params$var_ratio[[1]],
    1.2
  )
})

test_that("a profile's components yield to a varcomp passed as icc", {
  set.seed(77)
  frame <- data.frame(y = rnorm(200, 50, 10), psu = rep(1:20, each = 10))
  est <- varcomp(y ~ psu, data = frame)
  back <- varcomp(deff = 1.8, take = 20)
  pl <- svyplan(stage_cost = c(500, 50), unit_relvar = 5, var_ratio = 3)
  expect_equal(
    n_cluster(icc = est, cv = 0.05, plan = pl)$continuous$n,
    n_cluster(stage_cost = c(500, 50), icc = est, cv = 0.05)$continuous$n
  )
  more_psus <- "the plan has 40 PSUs and the frame of 'icc' has 20"
  expect_warning(
    by_plan <- prec_cluster(n = c(40, 20), icc = est, plan = pl),
    more_psus
  )
  expect_warning(direct <- prec_cluster(n = c(40, 20), icc = est), more_psus)
  expect_equal(by_plan$cv, direct$cv)
  expect_equal(
    n_cluster(icc = back, cv = 0.05, plan = pl)$continuous$n,
    n_cluster(
      stage_cost = c(500, 50),
      icc = back,
      cv = 0.05,
      unit_relvar = 5
    )$continuous$n
  )
  in_plan <- svyplan(stage_cost = c(500, 50), icc = est, unit_relvar = 5)
  expect_equal(
    n_cluster(cv = 0.05, plan = in_plan)$continuous$n,
    n_cluster(stage_cost = c(500, 50), icc = est, cv = 0.05)$continuous$n
  )
  expect_error(
    n_cluster(cv = 0.05, plan = in_plan, var_ratio = 2),
    "'var_ratio' is set by the varcomp\\(\\) result"
  )
})

test_that("a derived varcomp prints and exports its source", {
  vc <- varcomp(deff = 1.8, take = 20, cv_take = 0.3)
  out <- capture.output(print(vc))
  expect_match(out[1], "from a design effect")
  expect_match(out[4], "^  basis +deff = 1.8 at take = 21.8")
  expect_match(out[4], "nominal 20")
  expect_match(
    out[5],
    "^  note +between_relvar, within_relvar and unit_relvar are not identified"
  )
  expect_match(format(vc), "from deff")

  df <- as.data.frame(vc)
  expect_identical(nrow(df), 1L)
  expect_identical(df$source, "deff")
  expect_equal(df$take, 21.8)
  expect_true(is.na(df$unit_relvar))

  plain <- capture.output(print(varcomp(deff = 1.8, take = 20)))
  expect_false(grepl("nominal", plain[4]))
})

test_that("a derived icc is accepted by the cluster functions", {
  vc <- varcomp(deff = 2.0, take = 25)
  deff_at_10 <- as.double(design_effect(vc, take = 10))
  expect_equal(effective_n(vc, n = 1000, take = 10), 1000 / deff_at_10)
  prec <- prec_cluster(n = c(50, 10), icc = vc, unit_relvar = 0.5)
  expect_equal(
    prec$cv,
    sqrt(0.5 / 500 * (1 + vc$icc * 9)),
    tolerance = 1e-8
  )
})

test_that("data arguments with a design effect are an error", {
  expect_error(
    varcomp(deff = 1.8, take = 20, weights = rep(1, 4)),
    "without 'weights'"
  )
  expect_error(
    varcomp(deff = 1.8, take = 20, strata = ~region),
    "without 'strata'"
  )
  expect_error(
    varcomp(deff = 1.8, take = 20, prob = rep(0.25, 4)),
    "without 'prob'"
  )
})

test_that("two-stage probs recover the conditional weights exactly", {
  skip_if_not_installed("survey")
  set.seed(4242)
  NP <- 40
  nb <- 20
  psu <- rep(seq_len(NP), each = nb)
  y <- rnorm(NP, 0, 1)[psu] + rnorm(NP * nb, 0, 3)
  keep <- sort(sample(NP, 10))
  s <- do.call(
    rbind,
    lapply(keep, function(g) {
      ix <- sample(which(psu == g), 5)
      data.frame(
        psu = g,
        y = y[ix],
        p1 = 10 / NP,
        p2 = 5 / nb,
        w_full = (NP / 10) * (nb / 5),
        w_within = nb / 5
      )
    })
  )

  # The stage probabilities are kept apart, so the method recovers exactly the
  # within-cluster weights the estimator documents that it needs.
  auto <- varcomp(
    survey::svydesign(ids = ~psu, probs = ~ p1 + p2, data = s),
    ~y
  )
  ref <- varcomp(s$y, stage_id = list(s$psu), weights = s$w_within)
  expect_equal(auto$icc, ref$icc, tolerance = 1e-12)
  expect_equal(auto$between_relvar, ref$between_relvar, tolerance = 1e-12)

  # The full design weight is a different, wrong answer, which is what makes
  # the recovery worth doing rather than a refactor.
  wrong <- varcomp(s$y, stage_id = list(s$psu), weights = s$w_full)
  expect_false(isTRUE(all.equal(wrong$icc, ref$icc, tolerance = 1e-3)))
})

test_that("three-stage probs recover the conditional weights", {
  skip_if_not_installed("survey")
  set.seed(4243)
  s <- expand.grid(el = 1:3, ssu = 1:4, psu = 1:12)
  s$y <- rnorm(12, 0, 1)[s$psu] +
    rnorm(48, 0, 0.7)[with(s, (psu - 1) * 4 + ssu)] +
    rnorm(nrow(s), 0, 2)
  s$p1 <- 0.25
  s$p2 <- 0.5
  s$p3 <- 0.6

  auto <- varcomp(
    survey::svydesign(ids = ~ psu + ssu, probs = ~ p1 + p2 + p3, data = s),
    ~y
  )
  ref <- varcomp(
    s$y,
    stage_id = list(s$psu, s$ssu),
    weights = list(rep(1 / 0.5, nrow(s)), rep(1 / 0.6, nrow(s)))
  )
  expect_equal(auto$icc, ref$icc, tolerance = 1e-12)
  expect_equal(auto$stages, 3L)

  # One combined column reads the element-stage fraction as f2 * f3, so it
  # differs once f3 is not small.
  combined <- varcomp(
    s$y,
    stage_id = list(s$psu, s$ssu),
    weights = rep(1 / (0.5 * 0.6), nrow(s))
  )
  expect_false(isTRUE(all.equal(combined$icc, ref$icc, tolerance = 1e-3)))
})

test_that(
  "a weights-only multistage design is refused, not guessed at",
  quiet_unidentified({
    skip_if_not_installed("survey")
    set.seed(4244)
    s <- data.frame(psu = rep(1:10, each = 5), y = rnorm(50), w = 16)
    dsgn <- survey::svydesign(ids = ~psu, weights = ~w, data = s)

    # A constant full weight is equally consistent with a census inside each
    # cluster and with a two-stage design that folded stage 2 into the weight.
    expect_error(varcomp(dsgn, ~y), "cannot be recovered")
    expect_error(varcomp(dsgn, ~y), "weights=")

    # Naming the conditional weights resolves it.
    expect_s3_class(varcomp(dsgn, ~y, weights = rep(4, 50)), "svyplan_varcomp")

    # Unit weights carry no stage to separate, so they still go straight through.
    unit <- survey::svydesign(ids = ~psu, weights = rep(1, 50), data = s)
    expect_equal(
      varcomp(unit, ~y)$icc,
      varcomp(y ~ psu, data = s)$icc,
      tolerance = 1e-12
    )
  })
)

test_that(
  "recovered components are near-unbiased for the frame components",
  quiet_unidentified({
    skip_if_not_installed("survey")
    set.seed(4245)
    NP <- 60
    nb <- 30

    # The estimand is the frame's own B^2 / W^2 relvariance icc, recomputed per
    # replicate, not the superpopulation ratio sigma_b^2 / (sigma_b^2 +
    # sigma_w^2). Benchmarking against the latter measures the wrong thing and
    # makes the biased estimator look like the better one.
    one <- function() {
      psu <- rep(seq_len(NP), each = nb)
      y <- rnorm(NP, 0, 1)[psu] + rnorm(NP * nb, 0, 3)
      keep <- sort(sample(NP, 15))
      s <- do.call(
        rbind,
        lapply(keep, function(g) {
          ix <- sample(which(psu == g), 6)
          data.frame(
            psu = g,
            y = y[ix],
            p1 = 15 / NP,
            p2 = 6 / nb,
            w_full = (NP / 15) * (nb / 6)
          )
        })
      )
      c(
        frame = varcomp(y, stage_id = list(psu))$icc,
        recovered = varcomp(
          survey::svydesign(ids = ~psu, probs = ~ p1 + p2, data = s),
          ~y
        )$icc,
        full = varcomp(s$y, stage_id = list(s$psu), weights = s$w_full)$icc
      )
    }
    est <- vapply(seq_len(60), function(i) one(), numeric(3L))
    bias_recovered <- mean(est["recovered", ] - est["frame", ])
    bias_full <- mean(est["full", ] - est["frame", ])

    # Averaged over replicates, so the test does not turn on one draw.
    expect_lt(abs(bias_recovered), 0.015)
    expect_lt(abs(bias_recovered), abs(bias_full))
  })
)

## How the components were obtained travels with them

.vc_unequal_frame <- function(seed = 11) {
  set.seed(seed)
  sizes <- rpois(60, 8) + 2
  fr <- data.frame(
    psu = rep(rep(1:12, each = 5), sizes),
    ssu = rep(1:60, sizes),
    y = rnorm(sum(sizes), 50, 8)
  )
  n_psu <- ave(fr$y, fr$psu, FUN = length)
  fr$psu_share <- n_psu / nrow(fr)
  fr$ssu_share <- ave(fr$y, fr$ssu, FUN = length) / n_psu
  fr
}

test_that("every estimation route records its selection and input", {
  fr <- .vc_unequal_frame()
  srs2 <- varcomp(y ~ psu, data = fr)
  expect_identical(srs2$selection, c(stage_1 = "srs"))
  expect_identical(srs2$input, "frame")
  pps2 <- varcomp(y ~ psu, data = fr, prob = ~psu_share)
  expect_identical(pps2$selection, c(stage_1 = "pps"))
  expect_warning(
    w2 <- varcomp(y ~ psu, data = fr, weights = rep(2, nrow(fr))),
    class = "svyplan_warning_component_unidentified"
  )
  expect_identical(w2$input, "weighted")
  three <- varcomp(y ~ psu / ssu, data = fr)
  expect_identical(three$selection, c(stage_1 = "srs", stage_2 = "srs"))
  both <- varcomp(y ~ psu / ssu, data = fr, prob = list(~psu_share, ~ssu_share))
  expect_identical(both$selection, c(stage_1 = "pps", stage_2 = "pps"))
  st <- varcomp(y ~ psu, data = fr, strata = ifelse(fr$psu <= 6, "a", "b"))
  expect_identical(st$selection, c(stage_1 = "srs"))
  expect_identical(varcomp(deff = 1.8, take = 20)$input, "deff")
  expect_true(is.na(varcomp(deff = 1.8, take = 20)$selection))
  expect_identical(
    varcomp(se = 0.021, p = 0.3, n = 1200, take = 20)$input,
    "se"
  )
})

test_that("print names the selection of each stage", {
  fr <- .vc_unequal_frame()
  out <- capture.output(
    print(varcomp(y ~ psu / ssu, data = fr, prob = list(NULL, ~ssu_share)))
  )
  expect_match(out[1], "(3 stages)", fixed = TRUE)
  expect_match(
    out,
    "^  design +SRS stage 1, PPS stage 2, frame, ratio estimator$",
    all = FALSE
  )
})

## A second-stage prob describes SSUs drawn proportional to size

test_that("the PPS second stage follows the one-draw formulas", {
  fr <- .vc_unequal_frame()
  vc <- varcomp(y ~ psu / ssu, data = fr, prob = list(~psu_share, ~ssu_share))
  p_i <- tapply(fr$psu_share, fr$psu, `[`, 1)
  t_U <- sum(fr$y)
  W2 <- 0
  W3 <- 0
  for (i in unique(fr$psu)) {
    d <- fr[fr$psu == i, ]
    t_j <- tapply(d$y, d$ssu, sum)
    q_j <- tapply(d$ssu_share, d$ssu, `[`, 1)
    Q_j <- tapply(d$y, d$ssu, length)
    S_j <- tapply(d$y, d$ssu, var)
    W2 <- W2 + sum(q_j * (t_j / q_j - sum(d$y))^2) / p_i[[as.character(i)]]
    W3 <- W3 + sum(Q_j^2 * S_j / q_j) / p_i[[as.character(i)]]
  }
  expect_equal(
    vc$within_relvar[["within_relvar_1"]],
    W2 / t_U^2,
    tolerance = 1e-12
  )
  expect_equal(
    vc$within_relvar[["within_relvar_2"]],
    W3 / t_U^2,
    tolerance = 1e-12
  )
})

test_that("drawing SSUs by size removes the size effect from var_ratio_2", {
  fr <- .vc_unequal_frame()
  srs <- varcomp(
    y ~ psu / ssu,
    data = fr,
    prob = ~psu_share,
    estimator = "expansion"
  )
  pps <- varcomp(
    y ~ psu / ssu,
    data = fr,
    prob = list(~psu_share, ~ssu_share),
    estimator = "expansion"
  )
  derived <- pps$var_ratio[[1]] * (1 - pps$icc[[1]])
  expect_equal(pps$var_ratio[["var_ratio_2"]], derived, tolerance = 0.1)
  expect_gt(srs$var_ratio[["var_ratio_2"]], 2 * derived)
  expect_equal(srs$between_relvar, pps$between_relvar)
  expect_equal(srs$icc[[1]], pps$icc[[1]])
  expect_equal(srs$var_ratio[[1]], pps$var_ratio[[1]])
})

test_that("a stratified frame takes the second-stage prob per stratum", {
  fr <- .vc_unequal_frame()
  fr$region <- ifelse(fr$psu <= 6, "a", "b")
  fr$psu_share <- ave(fr$y, fr$psu, FUN = length) /
    ave(fr$y, fr$region, FUN = length)
  st <- varcomp(
    y ~ psu / ssu,
    data = fr,
    strata = ~region,
    prob = list(~psu_share, ~ssu_share)
  )
  one <- varcomp(
    y ~ psu / ssu,
    data = fr[fr$region == "a", ],
    prob = list(~psu_share, ~ssu_share)
  )
  expect_equal(
    st$strata$var_ratio_2[st$strata$stratum == "a"],
    one$var_ratio[["var_ratio_2"]]
  )
})

test_that("a second-stage prob is an error where it has no meaning", {
  fr <- .vc_unequal_frame()
  expect_error(
    varcomp(y ~ psu, data = fr, prob = list(~psu_share, ~ssu_share)),
    "1 to 1 entries"
  )
  expect_error(
    varcomp(
      y ~ psu / ssu,
      data = fr,
      prob = list(NULL, ~ssu_share),
      weights = rep(2, nrow(fr))
    ),
    "complete frame only"
  )
  bad <- fr
  bad$ssu_share[1] <- bad$ssu_share[1] / 2
  expect_error(
    varcomp(y ~ psu / ssu, data = bad, prob = list(NULL, ~ssu_share)),
    "constant within each SSU"
  )
  bad <- fr
  bad$ssu_share <- bad$ssu_share / 2
  expect_error(
    varcomp(y ~ psu / ssu, data = bad, prob = list(NULL, ~ssu_share)),
    "sum to 1 across the SSUs"
  )
})

## The element-stage fraction at three stages

test_that(
  "stage-2 and stage-3 weights read the element fraction alone",
  quiet_unidentified({
    A <- 120
    M <- 12
    Nij <- 12
    a <- 30
    m <- 3
    n <- 6
    set.seed(21)
    pop <- expand.grid(k = seq_len(Nij), ssu = seq_len(M), psu = seq_len(A))
    pop$y <- 50 +
      rnorm(A, 0, 3)[pop$psu] +
      rnorm(A * M, 0, 2)[(pop$psu - 1) * M + pop$ssu] +
      rnorm(nrow(pop), 0, 6)
    truth <- varcomp(y ~ psu / ssu, data = pop)$within_relvar[[
      "within_relvar_1"
    ]]
    draw <- function() {
      idx <- unlist(lapply(sample(A, a), function(i) {
        unlist(lapply(sample(M, m), function(j) {
          ((i - 1) * M + (j - 1)) * Nij + sample(Nij, n)
        }))
      }))
      s <- pop[idx, ]
      one <- rep((M / m) * (Nij / n), nrow(s))
      two <- list(rep(M / m, nrow(s)), rep(Nij / n, nrow(s)))
      c(
        one = varcomp(y ~ psu / ssu, data = s, weights = one)$within_relvar[[
          "within_relvar_1"
        ]],
        two = varcomp(y ~ psu / ssu, data = s, weights = two)$within_relvar[[
          "within_relvar_1"
        ]]
      )
    }
    bias <- rowMeans(replicate(200, draw())) / truth - 1
    # f3 = 0.5: one combined column reads f2 * f3 and removes too much noise.
    expect_lt(bias[["one"]], -0.10)
    expect_lt(abs(bias[["two"]]), 0.05)
  })
)

test_that(
  "subsampled SSUs leave the between-PSU numerator unbiased",
  quiet_unidentified({
    skip_on_cran()
    ## The oracle is the exact expectation over every SRS sample of 2 PSUs, 2 SSUs each.
    ## The unbiased quantity is between_relvar times the squared estimated total over a^2.
    M <- c(3, 4, 3)
    fr <- do.call(
      rbind,
      lapply(seq_along(M), function(i) {
        expand.grid(el = 1:3, ssu = seq_len(M[i]), psu = i)
      })
    )
    fr$y <- c(0, 30, 70)[fr$psu] +
      c(0, 6, 13, 21)[fr$ssu] +
      c(-0.5, 0.2, 0.4)[fr$el] * fr$ssu
    frame <- varcomp(
      fr$y,
      stage_id = list(fr$psu, fr$ssu),
      estimator = "expansion"
    )
    target <- frame$between_relvar * sum(fr$y)^2 / 3^2
    pick <- function(i, n) {
      units <- fr[fr$psu == i, ]
      out <- list()
      for (ssus in combn(M[i], 2, simplify = FALSE)) {
        sets <- combn(3, n, simplify = FALSE)
        for (a in sets) {
          for (b in sets) {
            rows <- rbind(
              units[units$ssu == ssus[1] & units$el %in% a, ],
              units[units$ssu == ssus[2] & units$el %in% b, ]
            )
            rows$w2 <- M[i] / 2
            rows$w3 <- 3 / n
            out[[length(out) + 1L]] <- rows
          }
        }
      }
      out
    }
    for (n in c(2, 3)) {
      per_psu <- lapply(seq_along(M), pick, n = n)
      ## Each PSU pair has probability 1/3, and within a pair every sample
      ## is equally likely, so pairs are averaged after their own samples.
      by_pair <- lapply(combn(3, 2, simplify = FALSE), function(pair) {
        grid <- expand.grid(
          seq_along(per_psu[[pair[1]]]),
          seq_along(per_psu[[pair[2]]])
        )
        mapply(
          function(j, k) {
            s <- rbind(per_psu[[pair[1]]][[j]], per_psu[[pair[2]]][[k]])
            v <- varcomp(
              s$y,
              stage_id = list(s$psu, s$ssu),
              weights = list(s$w2, s$w3),
              estimator = "expansion"
            )
            c(
              v$between_relvar,
              v$between_relvar * sum(s$w2 * s$w3 * s$y)^2 / 2^2
            )
          },
          grid[[1]],
          grid[[2]]
        )
      })
      expect_true(
        all(vapply(by_pair, function(x) all(x[1, ] > 0), NA)),
        label = paste("n =", n)
      )
      expect_equal(
        mean(vapply(by_pair, function(x) mean(x[2, ]), 0)),
        target,
        tolerance = 1e-10,
        label = paste("n =", n)
      )
    }
  })
)

test_that("every interface takes the stage-3 weight the same way", {
  skip_if_not_installed("survey")
  set.seed(5)
  s <- expand.grid(el = 1:4, ssu = 1:3, psu = 1:10)
  s$y <- rnorm(10, 0, 2)[s$psu] +
    rnorm(30)[(s$psu - 1) * 3 + s$ssu] +
    rnorm(nrow(s), 0, 3)
  s$w2 <- 4
  s$w3 <- 2.5
  s$p1 <- 0.2
  s$p2 <- 1 / 4
  s$p3 <- 1 / 2.5
  ref <- varcomp(
    s$y,
    stage_id = list(s$psu, s$ssu),
    weights = list(s$w2, s$w3)
  )
  fits <- list(
    varcomp(y ~ psu / ssu, data = s, weights = ~ w2 + w3),
    varcomp(y ~ psu / ssu, data = s, weights = list(s$w2, s$w3)),
    varcomp(
      survey::svydesign(ids = ~ psu + ssu, probs = ~ p1 + p2 + p3, data = s),
      ~y
    ),
    varcomp(
      survey::svydesign(ids = ~ psu + ssu, probs = ~ p1 + p2 + p3, data = s),
      ~y,
      weights = ~ w2 + w3
    )
  )
  for (fit in fits) {
    expect_equal(fit$within_relvar, ref$within_relvar, tolerance = 1e-12)
    expect_equal(fit$icc, ref$icc, tolerance = 1e-12)
  }
  # Two probability columns take every element of a sampled SSU, so the
  # SSU totals carry no element-stage noise.
  census <- varcomp(
    survey::svydesign(ids = ~ psu + ssu, probs = ~ p1 + p2, data = s),
    ~y
  )
  expect_equal(
    census$icc,
    varcomp(
      s$y,
      stage_id = list(s$psu, s$ssu),
      weights = list(s$w2, rep(1, nrow(s)))
    )$icc,
    tolerance = 1e-12
  )
})

test_that(
  "strata keep the stage-3 weight of each stratum",
  quiet_unidentified({
    set.seed(6)
    s <- expand.grid(el = 1:4, ssu = 1:3, psu = 1:16)
    s$region <- ifelse(s$psu <= 8, "North", "South")
    s$y <- rnorm(16, 0, 2)[s$psu] +
      rnorm(48)[(s$psu - 1) * 3 + s$ssu] +
      rnorm(nrow(s), 0, 3)
    s$w2 <- 4
    s$w3 <- 2.5
    fit <- varcomp(
      y ~ psu / ssu,
      data = s,
      strata = ~region,
      weights = ~ w2 + w3
    )
    for (r in c("North", "South")) {
      one <- varcomp(
        y ~ psu / ssu,
        data = s[s$region == r, ],
        weights = ~ w2 + w3
      )
      row <- fit$strata[fit$strata$stratum == r, ]
      expect_equal(
        c(row$icc_1, row$icc_2),
        unname(one$icc),
        tolerance = 1e-12,
        info = r
      )
    }
  })
)

## Nested IDs that hold the separator

test_that("nested IDs holding a dot do not merge different units", {
  y <- c(1, 2, 3, 4, 10, 11, 12, 13)
  psu <- c("1", "1", "1", "1", "1.2", "1.2", "1.2", "1.2")
  ssu <- c("2.x", "2.x", "y", "y", "x", "x", "z", "z")
  vc <- varcomp(y, stage_id = list(psu, ssu))
  unique_ids <- varcomp(y, stage_id = list(psu, paste0(psu, "#", ssu)))
  expect_equal(vc$icc, unique_ids$icc)
  expect_equal(unname(vc$icc[2]), 0.8)
})

test_that("two weight columns on a two-stage survey design are an error", {
  skip_if_not_installed("survey")
  fr <- data.frame(
    psu = rep(1:6, each = 4),
    y = c(1:24) %% 7,
    w2 = 2,
    w3 = 3,
    w = 6
  )
  dsgn <- survey::svydesign(ids = ~psu, weights = ~w, data = fr)
  expect_error(varcomp(dsgn, ~y, weights = ~ w2 + w3), "two 'weights' columns")
})

## The stage count of a survey design read from its probabilities

test_that(
  "a last ID column with one row per value is the element only without a draw below it",
  quiet_unidentified({
    skip_if_not_installed("survey")
    s <- data.frame(
      psu = rep(1:3, each = 3),
      id = 1:9,
      y = c(1, 3, 7, 2, 8, 9, 4, 5, 14),
      p1 = 0.5,
      p2 = 0.5,
      p3 = 0.25
    )
    d2 <- survey::svydesign(~ psu + id, probs = ~ p1 + p2, data = s)
    v2 <- varcomp(d2, ~y)
    ref2 <- varcomp(s$y, stage_id = list(s$psu), weights = 1 / s$p2)
    expect_equal(v2$stages, 2L)
    expect_equal(v2$between_relvar, ref2$between_relvar)
    expect_equal(v2$between_relvar, 0.03310787, tolerance = 1e-6)
    d3 <- survey::svydesign(~ psu + id, probs = ~ p1 + p2 + p3, data = s)
    v3 <- suppressWarnings(varcomp(d3, ~y))
    expect_equal(v3$stages, 3L)
    ## Each SSU is one element drawn at rate 0.5, so the SSU-stage noise
    ## is the element-stage noise of the two-stage reading: 3 (1 - 1/2)
    ## times the spread of the SSU totals, which leaves 661.33 * 9 / 424^2.
    expect_equal(v3$between_relvar, v2$between_relvar)
    expect_equal(
      v3$between_relvar,
      (2389 + 1 / 3 - 1728) * 9 / 424^2,
      tolerance = 1e-12
    )
    collapsed <- varcomp(
      s$y,
      stage_id = list(s$psu),
      weights = 1 / (s$p2 * s$p3)
    )
    expect_false(isTRUE(all.equal(v3$between_relvar, collapsed$between_relvar)))
    dw <- survey::svydesign(~ psu + id, weights = ~ I(rep(1, 9)), data = s)
    seen <- character()
    withCallingHandlers(varcomp(dw, ~y), warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    expect_true(any(grepl(
      "does not identify whether that ID is the element",
      seen
    )))
    set.seed(3)
    b <- data.frame(
      psu = rep(1:6, each = 8),
      ssu = rep(1:24, each = 2),
      hh = 1:48
    )
    b$y <- rnorm(6)[b$psu] + rnorm(24)[b$ssu] + rnorm(48)
    b$p1 <- 0.5
    b$p2 <- 0.5
    b$p3 <- 0.5
    many <- varcomp(
      survey::svydesign(~ psu + ssu, probs = ~ p1 + p2 + p3, data = b),
      ~y
    )
    expect_equal(many$stages, 3L)
    element <- varcomp(
      survey::svydesign(~ psu + ssu + hh, probs = ~ p1 + p2 + p3, data = b),
      ~y
    )
    expect_equal(element$stages, 3L)
    expect_equal(element$between_relvar, many$between_relvar)
  })
)

## A PPS sample of PSUs is read with the Hansen-Hurwitz estimator

test_that("PPS sample components have the frame components as expectation", {
  y_frame <- list(c(1, 4, 9), c(2, 2, 5), c(10, 12, 20), c(3, 7, 8))
  p <- c(0.1, 0.2, 0.3, 0.4)
  fr <- data.frame(psu = rep(1:4, each = 3), y = unlist(y_frame))
  vf <- varcomp(
    fr$y,
    stage_id = list(fr$psu),
    prob = p,
    estimator = "expansion"
  )
  big_t <- sum(fr$y)
  draw <- function(i, j, a, b, w) {
    ys <- list(y_frame[[i]][a], y_frame[[j]][b])
    pp <- c(p[i], p[j])
    n <- lengths(ys)
    d <- data.frame(
      draw = rep(1:2, n),
      y = unlist(ys),
      w = rep(3 / n, n),
      q = rep(pp / sum(pp), n)
    )
    v <- suppressWarnings(varcomp(
      d$y,
      stage_id = list(d$draw),
      prob = d$q,
      weights = if (w) d$w,
      estimator = "expansion"
    ))
    t_hat <- vapply(ys, function(x) 3 * mean(x), 1)
    list(v = v, z = t_hat / pp, ys = ys, pp = pp)
  }
  ## Every unit of a drawn PSU taken: both components exact.
  e_b <- 0
  e_w <- 0
  for (i in 1:4) {
    for (j in 1:4) {
      s <- draw(i, j, 1:3, 1:3, w = TRUE)
      e_b <- e_b + p[i] * p[j] * s$v$between_relvar * mean(s$z)^2
      e_w <- e_w + p[i] * p[j] * s$v$within_relvar * mean(s$z)^2
    }
  }
  expect_equal(e_b, vf$between_relvar * big_t^2, tolerance = 1e-12)
  expect_equal(e_w, vf$within_relvar * big_t^2, tolerance = 1e-12)
  ## Two of three units per draw: the unclamped between term is unbiased,
  ## and the package returns it clamped at zero.
  subs <- utils::combn(3, 2, simplify = FALSE)
  e_x <- 0
  e_w <- 0
  for (i in 1:4) {
    for (j in 1:4) {
      for (a in subs) {
        for (b in subs) {
          s <- draw(i, j, a, b, w = TRUE)
          noise <- vapply(s$ys, function(x) 9 * (1 - 2 / 3) * var(x) / 2, 1)
          x <- var(s$z) - mean(noise / s$pp^2)
          expect_equal(
            s$v$between_relvar * mean(s$z)^2,
            max(x, 0),
            tolerance = 1e-12
          )
          e_x <- e_x + p[i] * p[j] / 9 * x
          e_w <- e_w + p[i] * p[j] / 9 * s$v$within_relvar * mean(s$z)^2
        }
      }
    }
  }
  expect_equal(e_x, vf$between_relvar * big_t^2, tolerance = 1e-12)
  expect_equal(e_w, vf$within_relvar * big_t^2, tolerance = 1e-12)
})

test_that("a three-stage PPS sample keeps the frame components as expectation", {
  frame <- data.frame(
    psu = rep(1:3, each = 4),
    ssu = rep(1:6, each = 2),
    y = c(1, 3, 2, 8, 5, 5, 9, 14, 4, 6, 11, 2)
  )
  p <- c(0.2, 0.3, 0.5)
  vf <- varcomp(
    frame$y,
    stage_id = list(frame$psu, frame$ssu),
    prob = p,
    estimator = "expansion"
  )
  big_t <- sum(frame$y)
  e <- c(0, 0, 0)
  for (i in 1:3) {
    for (j in 1:3) {
      d <- rbind(
        transform(frame[frame$psu == i, ], draw = 1, q = p[i]),
        transform(frame[frame$psu == j, ], draw = 2, q = p[j])
      )
      d$q <- d$q / (p[i] + p[j])
      d$ssu <- paste(d$draw, d$ssu)
      v <- suppressWarnings(varcomp(
        d$y,
        stage_id = list(d$draw, d$ssu),
        prob = d$q,
        weights = rep(1, nrow(d)),
        estimator = "expansion"
      ))
      z <- c(
        sum(frame$y[frame$psu == i]) / p[i],
        sum(frame$y[frame$psu == j]) / p[j]
      )
      e <- e + p[i] * p[j] * c(v$between_relvar, v$within_relvar) * mean(z)^2
    }
  }
  expect_equal(
    e,
    c(vf$between_relvar, vf$within_relvar) * big_t^2,
    tolerance = 1e-12,
    ignore_attr = TRUE
  )
})

test_that("a PPS sample reading follows its formula and keeps SRS and frames", {
  set.seed(11)
  d <- data.frame(
    draw = rep(1:6, each = 4),
    y = rnorm(24, 10) + rep(1:6, each = 4),
    w = 5 / 4
  )
  q <- rep(c(0.05, 0.1, 0.15, 0.2, 0.2, 0.3), each = 4)
  a <- varcomp(
    d$y,
    stage_id = list(d$draw),
    prob = q,
    weights = d$w,
    estimator = "expansion"
  )
  t_hat <- tapply(d$w * d$y, d$draw, sum)
  q_psu <- tapply(q, d$draw, `[`, 1)
  s2 <- tapply(d$y, d$draw, var)
  z <- t_hat / q_psu
  noise <- 5^2 * (1 - 4 / 5) * s2 / 4
  expect_equal(
    a$between_relvar,
    max(var(z) - mean(noise / q_psu^2), 0) / mean(z)^2
  )
  expect_equal(a$within_relvar, mean(5^2 * s2 / q_psu^2) / mean(z)^2)
  unit <- varcomp(d$y, stage_id = list(d$draw), prob = q, weights = rep(1, 24))
  frame <- varcomp(d$y, stage_id = list(d$draw), prob = q)
  expect_identical(unit$input, "weighted")
  expect_identical(frame$input, "frame")
  expect_false(isTRUE(all.equal(unit$between_relvar, frame$between_relvar)))
  srs_w <- varcomp(d$y, stage_id = list(d$draw), weights = rep(1, 24))
  srs_f <- varcomp(d$y, stage_id = list(d$draw))
  expect_equal(srs_w$between_relvar, srs_f$between_relvar)
})

test_that(
  "two explicit conditional weight columns keep the SSU a stage",
  quiet_unidentified({
    skip_if_not_installed("survey")
    s <- data.frame(
      psu = rep(1:3, each = 3),
      id = 1:9,
      y = c(1, 3, 7, 2, 8, 9, 4, 5, 14),
      p1 = 0.5,
      p2 = 0.5,
      p3 = 0.25
    )
    wd <- transform(
      s,
      w2 = 1 / p2,
      w3 = 1 / p3,
      u2 = 1,
      u3 = 1,
      el = 1:9,
      comb = 1 / (p1 * p2 * p3)
    )
    fields <- function(v) {
      list(v$stages, v$between_relvar, v$within_relvar, v$icc)
    }
    ref_three <- suppressWarnings(
      varcomp(
        wd$y,
        stage_id = list(wd$psu, wd$id),
        weights = list(wd$w2, wd$w3)
      )
    )
    ref_two <- varcomp(wd$y, stage_id = list(wd$psu), weights = wd$w2)
    d <- survey::svydesign(~ psu + id, probs = ~ p1 + p2, data = wd)
    for (w in list(~ w2 + w3, list(wd$w2, wd$w3))) {
      expect_warning(v <- varcomp(d, ~y, weights = w), "singletons")
      expect_equal(fields(v), fields(ref_three))
    }
    for (w in list(as.matrix(wd[, c("w2", "w3")]), wd[, c("w2", "w3")])) {
      expect_error(varcomp(d, ~y, weights = w), "or a list of two vectors")
    }
    expect_equal(fields(varcomp(d, ~y)), fields(ref_two))
    expect_equal(fields(varcomp(d, ~y, weights = ~w2)), fields(ref_two))
    expect_warning(unit <- varcomp(d, ~y, weights = ~ u2 + u3), "singletons")
    expect_equal(unit$stages, 3L)
    dc <- survey::svydesign(~ psu + id, weights = ~comb, data = wd)
    expect_warning(v <- varcomp(dc, ~y, weights = ~ w2 + w3), "singletons")
    expect_equal(fields(v), fields(ref_three))
    expect_warning(
      expect_error(varcomp(dc, ~y), "one combined weight"),
      "does not identify whether that ID is the element"
    )
    d3 <- survey::svydesign(~ psu + id + el, probs = ~ p1 + p2 + p3, data = wd)
    expect_warning(v <- varcomp(d3, ~y, weights = ~ w2 + w3), "singletons")
    expect_equal(fields(v), fields(ref_three))
    dp <- survey::svydesign(~psu, probs = ~p1, data = wd)
    expect_error(
      varcomp(dp, ~y, weights = ~ w2 + w3),
      "this design has two stages"
    )
    bad <- transform(wd, w3 = c(0, w3[-1]))
    expect_error(
      varcomp(d, ~y, weights = list(bad$w2, bad$w3)),
      "must be positive and finite"
    )
  })
)

test_that("a standard error of a proportion identifies unit_relvar", {
  vc <- varcomp(se = 0.02, p = 0.3, n = 1000, take = 20)
  expect_equal(vc$unit_relvar, 0.7 / 0.3)
  out <- capture.output(print(vc))
  expect_match(out, "^  unit_relvar +2.333 \\(from p\\)$", all = FALSE)
  expect_match(
    out,
    "^  note +between_relvar and within_relvar are not identified",
    all = FALSE
  )
  # A mean comes without its own mean, so nothing identifies it there.
  expect_warning(
    mean_vc <- varcomp(se = 2, var = 100, n = 1000, take = 20),
    "'icc' is above 1"
  )
  expect_true(is.na(mean_vc$unit_relvar))
  expect_true(is.na(varcomp(deff = 1.8, take = 20)$unit_relvar))
})

## Singleton groups on a complete frame

# Rung 2. A one-unit PSU has no within spread, so the definition gives it 0.
test_that("a frame's singleton PSU adds no within variance", {
  set.seed(4)
  fr <- data.frame(
    psu = c(rep(1:5, each = 6), 6),
    y = c(rnorm(30, rep(c(10, 14, 9, 12, 15), each = 6), 2), 11)
  )
  t_i <- tapply(fr$y, fr$psu, sum)
  n_i <- tapply(fr$y, fr$psu, length)
  s2_i <- tapply(fr$y, fr$psu, function(v) if (length(v) < 2) 0 else var(v))
  b <- 36 * var(t_i)
  w <- 6 * sum(n_i^2 * s2_i)
  expect_equal(
    varcomp(y ~ psu, data = fr, estimator = "expansion")$icc,
    b / (b + w),
    tolerance = 1e-12
  )
  # Three stages, one PSU holding a single SSU and that SSU a single unit.
  fr3 <- rbind(
    transform(fr[1:30, ], ssu = rep(1:3, 10)),
    data.frame(psu = 6, y = 11, ssu = 1)
  )
  vc3 <- suppressWarnings(varcomp(
    y ~ psu / ssu,
    data = fr3,
    estimator = "expansion"
  ))
  e_psu <- 6 * sum(n_i^2 * s2_i)
  expect_equal(unname(vc3$icc[1]), b / (b + e_psu), tolerance = 1e-12)
})

## A back-out from a proportion carries its unit relvariance

## varcomp(se = , p = ) sets unit_relvar = (1 - p) / p from p, but the
## check assumed no back-out carries one. An explicit unit_relvar = 10 was
## then accepted and replaced by 2.333 without a word. It is now refused,
## and a profile value is dropped, as for an estimated varcomp. A back-out
## without p still takes an explicit unit_relvar.
test_that("a unit relvariance given with a derivation from p is an error", {
  vc <- varcomp(se = 0.021, p = 0.30, n = 1200, take = 20)
  expect_equal(vc$unit_relvar, 0.7 / 0.3)
  msg <- "'unit_relvar' is set by the varcomp\\(\\) result"
  expect_error(
    n_cluster(c(500, 50), icc = vc, unit_relvar = 10, cv = 0.05),
    msg
  )
  expect_error(prec_cluster(c(30, 20), icc = vc, unit_relvar = 10), msg)
  prof <- svyplan(stage_cost = c(500, 50), unit_relvar = 10)
  expect_equal(
    n_cluster(icc = vc, cv = 0.05, plan = prof)$continuous$n,
    n_cluster(c(500, 50), icc = vc, cv = 0.05)$continuous$n
  )
  vd <- varcomp(deff = 2.52, take = 20)
  expect_equal(
    n_cluster(
      c(500, 50),
      icc = vd,
      unit_relvar = 10,
      cv = 0.05
    )$params$unit_relvar,
    10
  )
})

## Weights of exactly 1 on a PPS sample of PSUs

## All-one weights collapse to no weights, and the ultimate-cluster
## correction of the unit relvariance keyed on the weights, so a PPS
## sample that takes every element of its sampled PSUs skipped it.
## unit_relvar jumped from 0.1446 at w = 1 to 0.1645 at w = 1.0001. With
## prob, unit weights mark a PPS sample, so the correction keys on that.
## The weight 1.0001 is above the 1e-8 at which weights collapse. The SRS
## check was added with the sample estimator of the unit relvariance.
test_that("unit_relvar of a PPS sample is continuous as the weights reach 1", {
  set.seed(1)
  df <- data.frame(
    psu = rep(1:10, each = 20),
    y = rep(100 + rnorm(10, 0, 50), each = 20) + rnorm(200, 0, 5),
    q = rep((1:10) / sum(1:10), each = 20)
  )
  at <- function(w, ...) {
    varcomp(y ~ psu, data = transform(df, ww = w), weights = ~ww, ...)
  }
  expect_equal(
    at(1, prob = ~q)$unit_relvar,
    at(1.0001, prob = ~q)$unit_relvar,
    tolerance = 1e-8
  )
  expect_equal(at(1)$unit_relvar, at(1.0001)$unit_relvar, tolerance = 1e-10)
  set.seed(2)
  d3 <- expand.grid(k = 1:4, ssu = 1:5, psu = 1:8)
  d3$y <- 50 +
    rnorm(8, 0, 10)[d3$psu] +
    rnorm(40, 0, 5)[(d3$psu - 1) * 5 + d3$ssu] +
    rnorm(160)
  d3$q <- (d3$psu + 2) / sum(unique(d3$psu) + 2)
  three <- function(w3) {
    suppressWarnings(varcomp(
      y ~ psu / ssu,
      data = transform(d3, w2 = 1, w3 = w3),
      weights = ~ w2 + w3,
      prob = ~q
    ))$unit_relvar
  }
  expect_equal(three(1), three(1.0001), tolerance = 1e-8)
})

## A PSU with one sampled SSU in a three-stage weighted sample

## The PSU's between-SSU variance is filled from the other PSUs, whose
## variances of weighted SSU totals scale as (M / m)^2 = 16, and it then
## enters at its own m^2 = 1 where its factor is (20 / 1)^2. Its share of
## within_relvar_1 fell by 1/25 (ratio 0.904). The fixture gives every PSU the same
## unit-scale spread of SSU totals, so a lone SSU must leave within_relvar_1 as it
## is with five (rung 1).
test_that("the PSU of a single SSU has the spread of the others on its scale", {
  mk <- function(m1) {
    do.call(
      rbind,
      lapply(1:10, function(i) {
        m <- if (i == 1) m1 else 5
        vals <- if (m == 1) 30 else seq(10, 50, length.out = m)
        do.call(
          rbind,
          lapply(seq_len(m), function(j) {
            data.frame(
              psu = i,
              ssu = j,
              y = rep(vals[j], 4),
              w2 = 20 / m,
              w3 = 2
            )
          })
        )
      })
    )
  }
  fit <- function(m1) {
    suppressWarnings(varcomp(y ~ psu / ssu, data = mk(m1), weights = ~ w2 + w3))
  }
  expect_equal(
    unname(fit(1)$within_relvar[1] / fit(5)$within_relvar[1]),
    1,
    tolerance = 1e-12
  )
})

## Unit relvariance from a sample of PSUs

## The unit relvariance of a sample is a ratio of sample moments. The
## weighted variance understates S^2 by the variance of the mean, and
## dividing by the squared sample mean adds a bias of the same order, large
## for a proportion. The frame formula was used at unit weights with an
## SRS first stage and the variance add-back otherwise, so the estimate
## jumped at w = 1 (0.1206 to 0.1332) and neither form corrected the mean.
## Any call with weights, or a survey design, is now a sample of PSUs.
## relvar_delta() restates the estimator of the help page independently of
## the package code. Its merit is checked by exact enumeration (rung 1).
relvar_delta <- function(y, w, psu, f1 = 0) {
  n <- length(y)
  w <- rep_len(w, n)
  yb <- sum(w * y) / sum(w)
  dev <- y - yb
  s2 <- sum(w * dev^2) / sum(w)
  tb <- tapply(w * dev, psu, sum)
  ta <- tapply(w * (dev^2 - s2), psu, sum)
  k <- (1 - f1) * length(tb) / sum(w)^2
  v <- k * var(tb)
  cv <- k * cov(ta, tb)
  a <- (s2 + v) * n / (n - f1)
  a / yb^2 / (1 + 3 * v / yb^2 - 2 * cv / (yb * a))
}

test_that("the unit relvariance of a sample follows the stated estimator", {
  set.seed(41)
  s <- data.frame(psu = rep(1:12, each = 8), w = rep(c(2, 3, 5), each = 32))
  s$y <- rbinom(96, 1, plogis(-0.8 + rep(rnorm(12, 0, 0.9), each = 8)))
  s$q <- rep(seq(1, 3, length.out = 12), each = 8)
  s$q <- s$q / sum(unique(s$q))
  s$st <- rep(c("a", "b"), each = 48)
  srs <- varcomp(y ~ psu, data = s, weights = ~w, estimator = "expansion")
  expect_equal(
    srs$unit_relvar,
    relvar_delta(s$y, s$w, s$psu),
    tolerance = 1e-12
  )
  pps <- varcomp(
    y ~ psu,
    data = s,
    weights = ~w,
    prob = ~q,
    estimator = "expansion"
  )
  expect_equal(
    pps$unit_relvar,
    relvar_delta(s$y, s$w / s$q, s$psu),
    tolerance = 1e-12
  )
  unit <- varcomp(y ~ psu, data = s, weights = rep(1, 96))
  expect_equal(unit$unit_relvar, relvar_delta(s$y, 1, s$psu), tolerance = 1e-12)
  by_st <- varcomp(
    y ~ psu,
    data = s,
    weights = ~w,
    strata = ~st,
    estimator = "expansion"
  )$strata
  for (h in c("a", "b")) {
    r <- s[s$st == h, ]
    i <- by_st$stratum == h
    expect_equal(
      by_st$sd[i]^2 / by_st$mean[i]^2,
      relvar_delta(r$y, r$w, r$psu),
      tolerance = 1e-12
    )
  }
  ## icc and var_ratio do not involve the mean, and keep the values they
  ## had before the estimator changed.
  expect_equal(srs$icc, 0.31737390454345299, tolerance = 1e-12)
  expect_equal(srs$var_ratio, 1.24794731601708730, tolerance = 1e-12)
  expect_equal(pps$icc, 0.29064773896348056, tolerance = 1e-12)
  expect_equal(pps$var_ratio, 1.10059251981085637, tolerance = 1e-12)
  expect_equal(
    by_st$icc_1,
    c(0.35604252549359944, 0.31807488998976008),
    tolerance = 1e-12
  )
  ## between_relvar and within_relvar keep the plain squared mean, so the identity holds for
  ## the uncorrected unit relvariance.
  plain <- with(s, sum(w * (y - weighted.mean(y, w))^2) / sum(w))
  tb <- with(s, tapply(w * (y - weighted.mean(y, w)), psu, sum))
  plain <- (plain + 12 * var(tb) / sum(s$w)^2) / weighted.mean(s$y, s$w)^2
  expect_equal(
    (srs$between_relvar + srs$within_relvar) / plain,
    srs$var_ratio,
    tolerance = 1e-12
  )
})

test_that("a survey design's first-stage fraction scales the correction", {
  skip_if_not_installed("survey")
  set.seed(42)
  d <- data.frame(psu = rep(1:10, each = 6), N = 40)
  d$y <- rexp(60) * rep(runif(10, 1, 3), each = 6)
  half <- varcomp(
    survey::svydesign(ids = ~psu, data = d, weights = rep(1, 60), fpc = ~N),
    ~y
  )
  expect_equal(
    half$unit_relvar,
    relvar_delta(d$y, 1, d$psu, f1 = 10 / 40),
    tolerance = 1e-12
  )
  d$st <- rep(1:2, each = 30)
  d$N <- rep(c(5, 50), each = 30)
  strat <- varcomp(
    survey::svydesign(
      ids = ~psu,
      strata = ~st,
      data = d,
      weights = rep(1, 60),
      fpc = ~N
    ),
    ~y
  )$strata
  expect_equal(
    strat$sd^2 / strat$mean^2,
    c(
      relvar_delta(d$y[1:30], 1, d$psu[1:30], f1 = 1),
      relvar_delta(d$y[31:60], 1, d$psu[31:60], f1 = 5 / 50)
    ),
    tolerance = 1e-12
  )
  expect_equal(
    strat$sd[1]^2 / strat$mean[1]^2,
    var(d$y[1:30]) / mean(d$y[1:30])^2,
    tolerance = 1e-12
  )
})

test_that("the sample estimator has less bias than the frame formula", {
  skip_on_cran()
  ## All 6^4 ordered with-replacement draws of 4 PSUs, every element taken.
  add_back <- function(y, psu) {
    tb <- tapply(y - mean(y), psu, sum)
    (mean((y - mean(y))^2) + length(tb) * var(tb) / length(y)^2) / mean(y)^2
  }
  frame <- function(y, psu) var(y) / mean(y)^2
  delta <- function(y, psu) relvar_delta(y, 1, psu)
  bias <- function(pop, f) {
    draws <- expand.grid(rep(list(seq_along(pop)), 4))
    est <- apply(draws, 1, function(i) {
      f(unlist(pop[i]), rep(1:4, lengths(pop[i])))
    })
    mean(est) / frame(unlist(pop)) - 1
  }
  sizes <- c(3, 5, 4, 7, 6, 4)
  set.seed(3)
  cont <- lapply(1:3, function(k) {
    lapply(sizes, function(s) 50 + rnorm(1, 0, 15) + rnorm(s, 0, 8))
  })
  prev <- list(
    c(.2, .5, .3, .6, .4, .3),
    c(.4, .3, .5, .2, .7, .4),
    c(.5, .3, .6, .4, .2, .5)
  )
  bin <- lapply(prev, function(p) {
    Map(function(s, q) as.numeric(seq_len(s) <= round(s * q)), sizes, p)
  })
  pops <- c(cont, bin)
  mean_abs <- function(f) mean(abs(vapply(pops, bias, numeric(1L), f = f)))
  ## A sampled PSU with no positive value leaves the ratio undefined.
  expect_true(all(vapply(
    bin,
    function(p) min(lengths(p) * vapply(p, mean, 0)) >= 1,
    TRUE
  )))
  expect_lt(mean_abs(delta), 0.5 * mean_abs(add_back))
  expect_lt(mean_abs(delta), 0.5 * mean_abs(frame))
  ## The package returns the stated estimator on one of these draws.
  y <- unlist(bin[[1]][c(1, 4, 4, 6)])
  psu <- rep(1:4, sizes[c(1, 4, 4, 6)])
  expect_equal(
    varcomp(y, stage_id = list(psu), weights = rep(1, length(y)))$unit_relvar,
    relvar_delta(y, 1, psu),
    tolerance = 1e-12
  )
})

test_that("a sample of four or more stages is an error, unit weights included", {
  d <- expand.grid(e = 1:2, c = 1:2, b = 1:2, a = 1:3)
  d$y <- seq_len(nrow(d))
  expect_error(
    varcomp(y ~ a / b / c, data = d, weights = rep(1, nrow(d))),
    "supports up to 3 stages"
  )
})

test_that("the two stage weights of a list have one value per row each", {
  set.seed(11)
  s <- data.frame(
    psu = rep(1:20, each = 10),
    ssu = rep(1:100, each = 2),
    y = rnorm(200),
    w2 = runif(200, 1, 2),
    w3 = runif(200, 1, 2)
  )
  for (bad in list(
    list(s$w2, s$w3[-1]),
    list(s$w2, s$w3[1:100]),
    list(s$w2, 2),
    list(cbind(s$w2, s$w2), s$w3)
  )) {
    expect_error(
      varcomp(y ~ psu / ssu, data = s, weights = bad),
      "the stage-2 and stage-3 weights in 'weights' must be two vectors of the same length",
      fixed = TRUE
    )
  }
  ## Rung 5: a one-column matrix gives the result of its vector.
  s$wm <- matrix(s$w2)
  for (f in list(y ~ psu, y ~ psu / ssu)) {
    w <- if (length(all.vars(f)) == 2L) ~wm else ~ wm + w3
    v <- if (length(all.vars(f)) == 2L) ~w2 else ~ w2 + w3
    expect_equal(
      suppressWarnings(varcomp(f, data = s, weights = w))$varcomp,
      suppressWarnings(varcomp(f, data = s, weights = v))$varcomp,
      tolerance = 0
    )
  }
})

## Plans larger than the frame of the components

test_that("a plan with more PSUs than the frame of its components warns", {
  set.seed(314)
  frame <- data.frame(
    y = rnorm(200, 50000, 1e4),
    d = rep(1:20, each = 10),
    s = rep(1:40, each = 5)
  )
  vc <- varcomp(y ~ d, data = frame)
  vc3 <- varcomp(y ~ d / s, data = frame)
  expect_identical(vc$n_psu, 20L)
  expect_identical(vc3$n_psu, 20L)
  msg <- "frame of 'icc' has 20\\. Give the stage sizes in 'N'"

  expect_warning(n_cluster(c(500, 50), icc = vc, budget = 1e5), msg)
  expect_warning(
    n_cluster(c(500, 50), budget = 1e5, plan = svyplan(icc = vc)),
    msg
  )
  expect_warning(n_cluster(c(500, 50, 10), icc = vc3, budget = 1e5), msg)
  expect_warning(prec_cluster(c(21, 5), icc = vc), "plan has 21 PSUs")
  expect_warning(prec_cluster(c(21, 2, 5), icc = vc3), msg)

  expect_silent(prec_cluster(c(20, 5), icc = vc))
  expect_silent(n_cluster(c(500, 50), icc = vc, cv = 0.05))
  expect_silent(
    fit <- n_cluster(
      c(500, 50),
      icc = vc,
      budget = 1e5,
      N = c(20, 200)
    )
  )
  expect_lte(fit$n[[1]], 20)
  expect_silent(prec_cluster(c(30, 5), icc = vc, N = c(60, 600)))
})

test_that("components of a sample or a design effect carry no frame size", {
  set.seed(11)
  frame <- data.frame(
    y = rnorm(200, 100, 20) + rep(rnorm(20, 0, 8), each = 10),
    d = rep(1:20, each = 10),
    h = rep(1:2, each = 100),
    w = 2
  )
  sampled <- varcomp(y ~ d, data = frame, weights = ~w)
  published <- varcomp(deff = 1.8, take = 20)
  expect_null(sampled$n_psu)
  expect_null(published$n_psu)
  expect_null(varcomp(y ~ d, data = frame, strata = ~h)$n_psu)
  expect_silent(prec_cluster(c(100, 5), icc = sampled))
  expect_silent(prec_cluster(c(100, 5), icc = published, unit_relvar = 1))
})
