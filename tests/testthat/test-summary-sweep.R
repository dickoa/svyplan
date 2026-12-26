## summary() on every result class and mode

sweep_cases <- function() {
  fr_el <- data.frame(
    stratum = c("A", "B"),
    N = c(5000, 8000),
    sd = c(10, 12),
    mean = 50
  )
  fr_cl <- data.frame(
    stratum = c("A", "B"),
    N = c(5000, 8000),
    N_1 = c(250, 400),
    cost_1 = 100,
    cost_2 = 10
  )
  m <- data.frame(
    stratum = c("A", "B"),
    name = "y",
    mean = 50,
    sd = c(10, 12),
    icc_1 = 0.1
  )
  tg <- data.frame(name = "y", cv = 0.05)
  ft <- .quiet_lonely_psu(n_alloc_joint(fr_cl, m, targets = tg))
  fb <- .quiet_lonely_psu(n_alloc_joint(
    fr_cl,
    m,
    objective = "y",
    budget = 20000
  ))
  fx <- .quiet_lonely_psu(n_alloc_joint(
    transform(fr_cl, take_2 = 10),
    m,
    targets = tg
  ))
  tp <- data.frame(
    stratum = c("A", "B"),
    share = c(0.6, 0.4),
    sd = c(12, 25),
    mean = c(40, 70),
    unit_cost = c(2, 5)
  )
  panel <- n_panel(
    n_prop(p = 0.5, moe = 0.03),
    retention = c(0.9, 0.9),
    resp_rate = 0.75,
    design = "rotating",
    start = "immediate"
  )
  ind <- data.frame(name = c("a", "b"), p = c(0.3, 0.2), moe = 0.05)
  cl <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.05,
    unit_relvar = 1
  )
  list(
    svyplan = svyplan(deff = 2),
    n_proportion = n_prop(p = 0.3, moe = 0.05),
    n_mean = n_mean(var = 100, mean = 50, cv = 0.05),
    n_ratio = n_ratio(
      r = 0.5,
      cv_num = 0.3,
      cv_den = 0.2,
      component_cor = 0.4,
      cv = 0.05
    ),
    n_multi = n_multi(ind),
    n_change = n_change(var = 100, moe = 2),
    n_change_two_frames = n_change(var = 100, moe = 2, N = c(5000, 8000)),
    n_pooled = n_pooled(var = 100, moe = 2, occasions = 3),
    prec_proportion = prec_prop(p = 0.3, n = 400),
    prec_mean = prec_mean(var = 100, mean = 50, n = 400),
    prec_change = prec_change(var = 100, n = 400),
    prec_pooled = prec_pooled(var = 100, n = 400, occasions = 3),
    prec_multi = prec_multi(transform(ind[, 1:2], n = 400)),
    prec_cluster = prec_cluster(cl),
    prec_alloc = prec_alloc(n_alloc(fr_el, cv = 0.05)),
    prec_joint_fixed = prec_alloc_joint(fx),
    prec_joint_free_cv = prec_alloc_joint(ft),
    prec_joint_free_budget = prec_alloc_joint(fb),
    prec_twophase = prec_twophase(n_twophase(tp, phase1_cost = 1, cv = 0.05)),
    power_mean = power_mean(effect = 2, var = 100),
    power_prop = power_prop(p1 = 0.3, p2 = 0.4),
    cluster_cv = cl,
    cluster_budget = n_cluster(
      stage_cost = c(500, 50),
      icc = 0.05,
      budget = 1e5,
      unit_relvar = 1
    ),
    cluster_table = n_cluster(
      data.frame(name = "y", p = 0.3, moe = 0.1, icc_1 = 0.05),
      stage_cost = c(50, 5)
    ),
    alloc = n_alloc(fr_el, cv = 0.05),
    alloc_n = n_alloc(fr_el, n = 300),
    joint_fixed = fx,
    joint_free_cv = ft,
    joint_free_budget = fb,
    deff = design_effect(icc = 0.05, take = 20),
    df = design_df(n_alloc(fr_el, cv = 0.05)),
    overlap = design_overlap(design_rotation("4-8-4")),
    rotation = design_rotation("4-8-4"),
    panel = panel,
    schedule = design_schedule(
      panel,
      horizon = 4,
      horizon_policy = "continuing",
      refreshment = "entrant_register",
      rounding = "ceiling"
    ),
    strata = strata_bound(
      stats::qlnorm(seq(0.01, 0.99, by = 0.01), 3),
      n_strata = 3,
      n = 30
    ),
    twophase = n_twophase(tp, phase1_cost = 1, cv = 0.05),
    varcomp = varcomp(
      y ~ psu,
      data = data.frame(
        psu = rep(1:6, each = 5),
        y = c(1:30) %% 7
      )
    )
  )
}

test_that("summary() prints for every result class and mode", {
  cases <- sweep_cases()
  seen <- character()
  for (nm in names(cases)) {
    out <- expect_no_error(
      capture.output(print(summary(cases[[nm]]))),
      message = nm
    )
    expect_gt(length(out), 0L)
    seen <- c(seen, class(cases[[nm]]))
  }
  methods <- sub(
    "^S3method\\(summary,(.*)\\)$",
    "\\1",
    grep(
      "^S3method\\(summary,",
      readLines(system.file("NAMESPACE", package = "svyplan")),
      value = TRUE
    )
  )
  expect_setequal(intersect(seen, methods), methods)
})
