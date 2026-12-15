## Where each profile default goes, function by function

# The arguments a profile fills, read from the formals. A new argument that
# takes a profile name changes this table, so the change is deliberate.
plan_applied <- list(
  n_alloc_joint.default = c(
    "alpha",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "df",
    "unit_cost",
    "min_n_stratum",
    "max_n_stratum",
    "min_n_domain"
  ),
  n_alloc.default = c(
    "alpha",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "df",
    "unit_cost",
    "alloc",
    "min_n_stratum",
    "max_n_stratum",
    "min_n_domain",
    "alloc_q"
  ),
  n_change.default = c(
    "alpha",
    "N",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "df",
    "ratio",
    "overlap",
    "overlap_cor",
    "overlap_draw"
  ),
  n_cluster.data.frame = c(
    "N",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "stage_cost",
    "stage_n",
    "fixed_cost",
    "min_n_domain"
  ),
  n_cluster.default = c(
    "N",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "stage_cost",
    "stage_n",
    "icc",
    "unit_relvar",
    "var_ratio",
    "fixed_cost"
  ),
  n_mean.default = c(
    "alpha",
    "N",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "df"
  ),
  n_multi.default = c(
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "prop_method",
    "min_n_domain"
  ),
  n_pooled.default = c(
    "alpha",
    "N",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "df",
    "overlap",
    "overlap_cor",
    "overlap_draw"
  ),
  n_prop.default = c(
    "alpha",
    "N",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "df",
    "method"
  ),
  n_ratio.default = c(
    "alpha",
    "N",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "df"
  ),
  ## The two bounds are arguments a profile could name, and n_twophase()
  ## refuses them from a profile (test-twophase-bounds.R).
  n_twophase.default = c(
    "N",
    "resp_rate",
    "eligibility_rate",
    "fixed_cost",
    "min_n_stratum",
    "max_n_stratum",
    "phase1_cost"
  ),
  power_did.default = c(
    "alpha",
    "N",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "alternative",
    "ratio",
    "overlap",
    "overlap_cor",
    "overlap_draw"
  ),
  power_mean.default = c(
    "alpha",
    "N",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "alternative",
    "ratio",
    "overlap",
    "overlap_cor",
    "overlap_draw"
  ),
  power_prop.default = c(
    "alpha",
    "N",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "alternative",
    "ratio",
    "overlap",
    "overlap_cor",
    "overlap_draw",
    "method"
  ),
  prec_alloc_joint.default = c(
    "alpha",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "df",
    "unit_cost",
    "min_n_stratum",
    "max_n_stratum",
    "min_n_domain"
  ),
  prec_alloc.default = c(
    "alpha",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "df",
    "unit_cost",
    "min_n_stratum",
    "max_n_stratum"
  ),
  prec_change.default = c(
    "alpha",
    "N",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "df",
    "overlap",
    "overlap_cor",
    "overlap_draw"
  ),
  prec_cluster.data.frame = c(
    "N",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "stage_cost"
  ),
  prec_cluster.default = c(
    "N",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "stage_cost",
    "icc",
    "unit_relvar",
    "var_ratio"
  ),
  prec_mean.default = c(
    "alpha",
    "N",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "df"
  ),
  prec_multi.default = c(
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "prop_method"
  ),
  prec_pooled.default = c(
    "alpha",
    "N",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "df",
    "overlap",
    "overlap_cor",
    "overlap_draw"
  ),
  prec_prop.default = c(
    "alpha",
    "N",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "df",
    "method"
  ),
  prec_ratio.default = c(
    "alpha",
    "N",
    "deff",
    "resp_rate",
    "eligibility_rate",
    "eligible_per_unit",
    "df"
  ),
  ## As for n_twophase(), the bounds are refused from a profile.
  prec_twophase.default = c(
    "alpha",
    "N",
    "resp_rate",
    "eligibility_rate",
    "fixed_cost",
    "min_n_stratum",
    "max_n_stratum",
    "phase1_cost"
  ),
  strata_bound.default = c(
    "deff",
    "resp_rate",
    "eligibility_rate",
    "unit_cost",
    "alloc",
    "alloc_q"
  )
)

test_that("the arguments a profile fills are the pinned ones", {
  ns <- asNamespace("svyplan")
  allowed <- .svyplan_allowed_defaults()
  takes_plan <- Filter(
    function(nm) {
      f <- get(nm, ns)
      is.function(f) && "plan" %in% names(formals(f)) && !startsWith(nm, ".")
    },
    ls(ns)
  )
  expect_setequal(takes_plan, names(plan_applied))
  for (nm in takes_plan) {
    f <- get(nm, ns)
    fm <- names(formals(f))
    got <- intersect(allowed, fm)
    choices <- tryCatch(eval(formals(f)$method), error = function(e) NULL)
    if (!"prop_method" %in% fm && any(c("wald", "logodds") %in% choices)) {
      got <- c(got, "method")
    }
    expect_setequal(got, plan_applied[[nm]])
  }
})

test_that("a profile fills the columns a table lacks, and a column takes precedence", {
  ind <- data.frame(name = c("a", "b"), p = c(0.3, 0.2), moe = 0.05)
  pl <- svyplan(alpha = 0.1, N = 5000, deff = 1.5, df = 20)
  cols <- transform(ind, alpha = 0.1, N = 5000, deff = 1.5, df = 20)
  expect_equal(n_multi(ind, plan = pl)$n, n_multi(cols)$n)
  expect_equal(
    n_multi(transform(ind, deff = 2), plan = pl)$n,
    n_multi(transform(cols, deff = 2))$n
  )
  given <- transform(ind[, 1:2], n = 400)
  expect_equal(
    prec_multi(given, plan = pl)$detail$.moe,
    prec_multi(transform(
      given,
      alpha = 0.1,
      N = 5000,
      deff = 1.5,
      df = 20
    ))$detail$.moe
  )
  ci <- data.frame(name = "y", p = 0.3, moe = 0.1, icc_1 = 0.05)
  cp <- svyplan(alpha = 0.1, df = 25, prop_method = "beta")
  fit <- n_cluster(ci, stage_cost = c(50, 5), plan = cp)
  want <- n_cluster(
    transform(ci, alpha = 0.1, df = 25, prop_method = "beta"),
    stage_cost = c(50, 5)
  )
  expect_identical(fit$integer$n, want$integer$n)
  expect_length(fit$integer$n, 2L)
  expect_identical(fit$params$prop_method, "beta")
  pc <- prec_cluster(
    transform(ci[, -3], n_1 = 9, take_2 = 12),
    stage_cost = c(50, 5),
    plan = cp
  )
  expect_equal(
    pc$detail$.moe,
    prec_cluster(
      transform(
        ci[, -3],
        n_1 = 9,
        take_2 = 12,
        alpha = 0.1,
        df = 25,
        prop_method = "beta"
      ),
      stage_cost = c(50, 5)
    )$detail$.moe
  )
  # A cluster table carries clustering through icc, so a deff is ignored.
  expect_identical(
    n_cluster(
      ci,
      stage_cost = c(50, 5),
      plan = svyplan(deff = 3)
    )$integer$n,
    n_cluster(ci, stage_cost = c(50, 5))$integer$n
  )
  expect_length(n_cluster(ci, stage_cost = c(50, 5))$integer$n, 2L)
})

test_that("a profile deff is an error in a two-phase design", {
  fr <- data.frame(
    stratum = c("A", "B"),
    share = c(0.6, 0.4),
    sd = c(12, 25),
    mean = c(40, 70),
    unit_cost = c(2, 5)
  )
  expect_error(
    n_twophase(fr, phase1_cost = 1, cv = 0.05, plan = svyplan(deff = 1.5)),
    "Set 'phase1_deff' and 'single_deff' instead"
  )
  fr$nu <- 0.5
  expect_error(
    prec_twophase(
      fr,
      n_phase1 = 500,
      phase1_cost = 1,
      plan = svyplan(deff = 1.5)
    ),
    "Set 'phase1_deff' instead"
  )
  expect_error(
    n_multi(data.frame(p = 0.3, moe = 0.05), plan = svyplan(N = c(100, 5000))),
    "one value per stage"
  )
})
