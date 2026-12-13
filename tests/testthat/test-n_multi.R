nm <- function(...) {
  args <- list(...)
  cluster_args <- c(
    "stage_cost",
    "budget",
    "stage_n",
    "joint",
    "fixed_cost"
  )
  first <- if (length(args) > 0L) args[[1L]] else NULL
  cluster_precision <- inherits(first, "svyplan_prec") &&
    identical(first$type, "cluster")
  if (!cluster_precision && !any(names(args) %in% cluster_args)) {
    return(suppressMessages(do.call(n_multi, args)))
  }
  suppressMessages(do.call(n_cluster, args))
}

test_that("n_multi errors on non-data-frame", {
  expect_error(nm(list(p = 0.3)), "non-empty data frame")
  expect_error(nm(data.frame()), "non-empty data frame")
})

test_that("2-stage operational budget design never exceeds the budget", {
  targets <- data.frame(name = "x", p = 0.5, cv = 0.1, icc_1 = 0.05)
  # a budget this small buys one PSU, which warns
  expect_warning(
    x <- n_cluster(targets, stage_cost = c(500, 50), budget = 1200),
    "single PSU"
  )

  expect_lte(x$operational$cost, 1200 + 1e-8)
  expect_true(all(x$operational$n == as.integer(x$operational$n)))
  expect_equal(
    x$operational$cost,
    unname(x$operational$n[1] * (500 + 50 * x$operational$n[2]))
  )
})

test_that("multi-indicator operational CV designs meet every target", {
  targets <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.5),
    cv = c(0.08, 0.06),
    icc_1 = c(0.03, 0.08)
  )
  x <- n_cluster(targets, stage_cost = c(500, 50))

  expect_true(all(x$operational$cv_by_target <= targets$cv + 1e-10))
})

test_that("3-stage operational designs preserve budget and precision constraints", {
  targets <- data.frame(
    p = c(0.3, 0.5),
    cv = c(0.10, 0.08),
    icc_1 = c(0.03, 0.08),
    icc_2 = c(0.05, 0.10)
  )
  costs <- c(500, 100, 20)

  budget <- n_cluster(targets, stage_cost = costs, budget = 5000)
  expect_lte(budget$operational$cost, 5000 + 1e-8)
  expect_true(all(budget$operational$n == as.integer(budget$operational$n)))

  precision <- n_cluster(targets, stage_cost = costs)
  expect_true(all(precision$operational$cv_by_target <= targets$cv + 1e-10))
})

test_that("n_multi requires an estimand column", {
  expect_error(
    nm(data.frame(moe = 0.05)),
    "must contain a 'p', 'var', or 'r' column"
  )
})

test_that("n_multi requires moe or cv column", {
  expect_error(
    nm(data.frame(p = 0.3)),
    "must contain a 'moe', 'rmoe', or 'cv' column"
  )
})

test_that("n_multi errors on p outside (0,1)", {
  expect_error(nm(data.frame(p = 0, moe = 0.05)), "must be in \\(0, 1\\)")
  expect_error(nm(data.frame(p = 1, moe = 0.05)), "must be in \\(0, 1\\)")
})

test_that("n_multi errors on rows with both p and var set", {
  df <- data.frame(p = 0.3, var = 10, moe = 0.05)
  expect_error(nm(df), "only one of")
})

test_that("the indicators cluster mode requires stage_cost with a budget", {
  df <- data.frame(p = 0.3, moe = 0.05)
  expect_error(nm(df, budget = 10000), "'stage_cost' is required")
})

test_that("the indicators cluster mode requires stage_cost with stage_n", {
  df <- data.frame(p = 0.3, moe = 0.05)
  expect_error(nm(df, stage_n = c(50, NA)), "'stage_cost' is required")
})

test_that("multistage requires a cv, moe, or rmoe column", {
  df <- data.frame(p = 0.3, icc_1 = 0.02)
  expect_error(
    nm(df, stage_cost = c(500, 50)),
    "must contain a 'moe', 'rmoe', or 'cv' column"
  )
})

test_that("multistage requires icc_1 column", {
  df <- data.frame(p = 0.3, cv = 0.10)
  expect_error(nm(df, stage_cost = c(500, 50)), "requires.*icc_1")
})

test_that("var + cv requires mean", {
  df <- data.frame(var = 100, cv = 0.05, icc_1 = 0.02)
  expect_error(nm(df, stage_cost = c(500, 50)), "'mean' is required")
})

test_that("n_multi errors on negative cv in multistage", {
  expect_error(
    nm(data.frame(p = 0.3, cv = -0.1, icc_1 = 0.05), stage_cost = c(500, 50)),
    "positive"
  )
})

test_that("n_multi errors on icc_1 outside [0, 1]", {
  expect_error(
    nm(data.frame(p = 0.3, cv = 0.1, icc_1 = 1.5), stage_cost = c(500, 50)),
    "\\[0, 1\\]"
  )
})

test_that("n_multi errors on near-boundary icc values in multistage mode", {
  expect_error(
    nm(data.frame(p = 0.3, cv = 0.1, icc_1 = 0), stage_cost = c(500, 50)),
    "stay away from 0 and 1"
  )
  expect_error(
    nm(data.frame(p = 0.3, cv = 0.1, icc_1 = 1e-12), stage_cost = c(500, 50)),
    "stay away from 0 and 1"
  )
  expect_error(
    nm(
      data.frame(
        p = 0.3,
        cv = 0.1,
        icc_1 = 0.05,
        icc_2 = 1 - 1e-12,
        unit_relvar = (1 - 0.3) / 0.3
      ),
      stage_cost = c(500, 100, 50)
    ),
    "stay away from 0 and 1"
  )
})

test_that("n_multi errors on negative moe", {
  expect_error(
    nm(data.frame(p = 0.3, moe = -0.05)),
    "positive"
  )
})

test_that("single proportion indicator matches n_prop", {
  df <- data.frame(p = 0.3, moe = 0.05)
  res <- nm(df)
  ref <- n_prop(p = 0.3, moe = 0.05)
  expect_equal(res$n, ref$n, tolerance = 1e-6)
  expect_s3_class(res, "svyplan_n")
  expect_equal(res$type, "multi")
})

test_that("single mean indicator matches n_mean", {
  df <- data.frame(var = 100, moe = 2)
  res <- nm(df)
  ref <- n_mean(var = 100, moe = 2)
  expect_equal(res$n, ref$n, tolerance = 1e-6)
})

test_that("single proportion CV mode matches n_prop", {
  df <- data.frame(p = 0.5, cv = 0.10)
  res <- nm(df)
  ref <- n_prop(p = 0.5, cv = 0.10)
  expect_equal(res$n, ref$n, tolerance = 1e-6)
})

test_that("simple proportion mode honors global prop_method", {
  df <- data.frame(p = 0.05, moe = 0.02)
  res_wilson <- nm(df, prop_method = "wilson")
  ref_wilson <- n_prop(p = 0.05, moe = 0.02, method = "wilson")
  expect_equal(res_wilson$n, ref_wilson$n, tolerance = 1e-6)

  res_logodds <- nm(df, prop_method = "logodds")
  ref_logodds <- n_prop(p = 0.05, moe = 0.02, method = "logodds")
  expect_equal(res_logodds$n, ref_logodds$n, tolerance = 1e-6)
})

test_that("targets prop_method overrides the global simple-mode default", {
  df <- data.frame(
    name = c("rare", "common"),
    p = c(0.05, 0.5),
    moe = c(0.02, 0.05),
    prop_method = c("wilson", NA)
  )
  res <- nm(df, prop_method = "wald")

  ref_rare <- n_prop(p = 0.05, moe = 0.02, method = "wilson")$n
  ref_common <- n_prop(p = 0.5, moe = 0.05, method = "wald")$n

  expect_equal(res$detail$.n[1], ref_rare, tolerance = 1e-6)
  expect_equal(res$detail$.n[2], ref_common, tolerance = 1e-6)
  expect_equal(res$n, max(ref_rare, ref_common), tolerance = 1e-6)
})

test_that("prop_method is ignored for mean rows in mixed targets", {
  df <- data.frame(
    name = c("prop_ind", "mean_ind"),
    p = c(0.05, NA),
    var = c(NA, 100),
    mean = c(NA, 50),
    moe = c(0.02, NA),
    cv = c(NA, 0.05),
    prop_method = c("wilson", "logodds")
  )
  res <- nm(df)

  ref_prop <- n_prop(p = 0.05, moe = 0.02, method = "wilson")$n
  ref_mean <- n_mean(var = 100, mu = 50, cv = 0.05)$n

  expect_equal(res$detail$.n[1], ref_prop, tolerance = 1e-6)
  expect_equal(res$detail$.n[2], ref_mean, tolerance = 1e-6)
})

test_that("simple mode validates prop_method values", {
  expect_error(
    nm(data.frame(p = 0.3, moe = 0.05), prop_method = "bad"),
    "'prop_method' must be one of"
  )
  expect_error(
    nm(data.frame(p = 0.3, moe = 0.05, prop_method = "bad")),
    "'prop_method' values must be one of"
  )
})

test_that("simple proportion mode keeps n_prop method restrictions", {
  expect_error(
    nm(data.frame(p = 0.05, cv = 0.2), prop_method = "wilson"),
    "method = \"wilson\" requires a 'moe' or 'rmoe' target"
  )
  expect_error(
    nm(data.frame(p = 0.05, cv = 0.2, prop_method = "logodds")),
    "method = \"logodds\" requires a 'moe' or 'rmoe' target"
  )
})

test_that("single mean CV mode matches n_mean", {
  df <- data.frame(var = 100, mean = 50, cv = 0.05)
  res <- nm(df)
  ref <- n_mean(var = 100, mu = 50, cv = 0.05)
  expect_equal(res$n, ref$n, tolerance = 1e-6)
})

test_that("multiple proportions: max is selected", {
  df <- data.frame(
    name = c("stunting", "vaccination", "anemia"),
    p = c(0.30, 0.70, 0.10),
    moe = c(0.05, 0.05, 0.03)
  )
  res <- nm(df)

  # Verify each individual n
  n1 <- n_prop(p = 0.30, moe = 0.05)$n
  n2 <- n_prop(p = 0.70, moe = 0.05)$n
  n3 <- n_prop(p = 0.10, moe = 0.03)$n

  expect_equal(res$n, max(n1, n2, n3), tolerance = 1e-6)
  expect_equal(res$binding, "anemia")
  expect_true(res$detail$.binding[3])
  expect_false(res$detail$.binding[1])
})

test_that("detail schema: simple and multistage share unified columns", {
  df_simple <- data.frame(
    p = c(0.30, 0.10),
    moe = c(0.05, 0.03)
  )
  df_multi <- data.frame(
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  res_s <- nm(df_simple)
  res_m <- nm(df_multi, stage_cost = c(500, 50))

  shared <- c(
    "name",
    ".n",
    ".cv_target",
    ".cv_achieved",
    ".binding",
    ".target_scale",
    ".target"
  )
  expect_setequal(names(res_s$detail), c(shared, ".cv_field", ".constraint"))
  expect_setequal(names(res_m$detail), shared)
})

test_that("detail simple: .cv_achieved equals target at binding, below elsewhere", {
  df <- data.frame(
    p = c(0.30, 0.10),
    moe = c(0.05, 0.03)
  )
  res <- nm(df)
  bind <- which(res$detail$.binding)
  expect_equal(
    res$detail$.cv_achieved[bind],
    res$detail$.cv_target[bind],
    tolerance = 1e-6
  )
  non_binding <- setdiff(seq_len(nrow(res$detail)), bind)
  expect_true(all(
    res$detail$.cv_achieved[non_binding] < res$detail$.cv_target[non_binding]
  ))
})

test_that("detail multistage: .n[binding] matches total_n, others lower", {
  df <- data.frame(
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  res <- nm(df, stage_cost = c(500, 50))
  bind <- which(res$detail$.binding)
  expect_equal(res$detail$.n[bind], res$total_n, tolerance = 1e-6)
  non_binding <- setdiff(seq_len(nrow(res$detail)), bind)
  expect_true(all(res$detail$.n[non_binding] <= res$detail$.n[bind]))
})

test_that("mixed proportion + mean indicators work", {
  df <- data.frame(
    name = c("prop_ind", "mean_ind"),
    p = c(0.5, NA),
    var = c(NA, 100),
    moe = c(0.05, 2)
  )
  res <- nm(df)

  n1 <- n_prop(p = 0.5, moe = 0.05)$n
  n2 <- n_mean(var = 100, moe = 2)$n

  expect_equal(res$n, max(n1, n2), tolerance = 1e-6)
})

test_that("deff is applied per indicator", {
  df <- data.frame(
    name = c("a", "b"),
    p = c(0.5, 0.3),
    moe = c(0.05, 0.05),
    deff = c(1, 2)
  )
  res <- nm(df)
  ref_a <- n_prop(p = 0.5, moe = 0.05, deff = 1)$n
  ref_b <- n_prop(p = 0.3, moe = 0.05, deff = 2)$n
  expect_equal(res$n, max(ref_a, ref_b), tolerance = 1e-6)
})

test_that("FPC is applied per indicator", {
  df <- data.frame(
    p = c(0.5, 0.5),
    moe = c(0.05, 0.05),
    N = c(Inf, 500)
  )
  res <- nm(df)
  n_inf <- n_prop(p = 0.5, moe = 0.05)$n
  n_500 <- n_prop(p = 0.5, moe = 0.05, N = 500)$n
  expect_equal(res$n, max(n_inf, n_500), tolerance = 1e-6)
})

test_that("alpha defaults to 0.05 when not specified", {
  df <- data.frame(p = 0.3, moe = 0.05)
  res <- nm(df)
  ref <- n_prop(p = 0.3, moe = 0.05, alpha = 0.05)
  expect_equal(res$n, ref$n, tolerance = 1e-6)
})

test_that("custom alpha is respected", {
  df <- data.frame(p = 0.3, moe = 0.05, alpha = 0.10)
  res <- nm(df)
  ref <- n_prop(p = 0.3, moe = 0.05, alpha = 0.10)
  expect_equal(res$n, ref$n, tolerance = 1e-6)
})

test_that("detail dataframe has correct structure", {
  df <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.5),
    moe = c(0.05, 0.05)
  )
  res <- nm(df)
  expect_true(is.data.frame(res$detail))
  expect_true(".n" %in% names(res$detail))
  expect_true(".binding" %in% names(res$detail))
  expect_equal(nrow(res$detail), 2L)
  expect_equal(sum(res$detail$.binding), 1L)
})

test_that("explicit domains parameter works", {
  df <- data.frame(
    p = c(0.3, 0.3),
    moe = c(0.05, 0.05),
    region = c("North", "South")
  )
  res <- nm(df, domains = "region")
  expect_s3_class(res, "svyplan_n")
  expect_true(!is.null(res$domains))
  expect_equal(nrow(res$domains), 2L)
  expect_true("region" %in% names(res$domains))
})

test_that("per-domain results differ when parameters differ", {
  df <- data.frame(
    name = c("anemia", "anemia"),
    p = c(0.10, 0.30),
    moe = c(0.03, 0.05),
    region = c("North", "South")
  )
  res <- nm(df, domains = "region")
  expect_true(res$domains$.n[1] != res$domains$.n[2])
})

test_that("multi-indicator multi-domain totals the domain quotas", {
  df <- data.frame(
    name = rep(c("a", "b"), each = 2),
    p = c(0.3, 0.4, 0.1, 0.2),
    moe = rep(0.05, 4),
    region = rep(c("R1", "R2"), 2)
  )
  res <- nm(df, domains = "region")

  # Disjoint domains sampled separately need every quota, so the overall size
  # is their sum. The largest single quota is a different number and is
  # reported under its own name rather than as $n.
  expect_equal(res$n, sum(res$domains$.n), tolerance = 1e-6)
  expect_equal(res$n_domain_max, max(res$domains$.n), tolerance = 1e-6)
  expect_gt(res$n, res$n_domain_max)
})

test_that("natural domain sampling sizes for expected yield", {
  df <- data.frame(
    name = rep("a", 2),
    p = c(0.3, 0.3),
    moe = rep(0.05, 2),
    region = c("R1", "R2"),
    share = c(0.25, 0.75)
  )
  res <- nm(df, domains = "region", domain_sampling = "natural")
  expect_equal(
    res$n,
    max(res$domains$.n / res$domains$.share),
    tolerance = 1e-9
  )
  expect_equal(res$domains$.share, c(0.25, 0.75))

  # The rare domain binds: it needs the same quota but turns up a third as
  # often, so it sets the overall size.
  expect_equal(res$n, res$domains$.n[1] / 0.25, tolerance = 1e-9)
})

test_that("natural domain sampling validates its shares", {
  base <- data.frame(
    name = rep("a", 2),
    p = c(0.3, 0.3),
    moe = rep(0.05, 2),
    region = c("R1", "R2")
  )
  expect_error(
    nm(base, domains = "region", domain_sampling = "natural"),
    "requires a 'share' column"
  )

  over <- base
  over$share <- c(0.7, 0.8)
  expect_error(
    nm(over, domains = "region", domain_sampling = "natural"),
    "cannot exceed 1"
  )

  bad <- base
  bad$share <- c(0, 0.5)
  expect_error(
    nm(bad, domains = "region", domain_sampling = "natural"),
    "must be in \\(0, 1\\]"
  )

  # Shares below 1 are allowed: the domains may cover part of a population.
  partial <- base
  partial$share <- c(0.2, 0.3)
  expect_s3_class(
    nm(partial, domains = "region", domain_sampling = "natural"),
    "svyplan_n"
  )
})

test_that("a share that varies inside one domain is an error", {
  df <- data.frame(
    name = rep(c("a", "b"), each = 2),
    p = rep(0.3, 4),
    moe = rep(0.05, 4),
    region = rep(c("R1", "R2"), 2),
    share = c(0.4, 0.6, 0.5, 0.6)
  )
  expect_error(
    nm(df, domains = "region", domain_sampling = "natural"),
    "constant within one"
  )
})

test_that("multistage domains report no aggregate stage vector", {
  df <- data.frame(
    name = rep("a", 2),
    p = c(0.3, 0.3),
    cv = c(0.1, 0.1),
    icc_1 = c(0.02, 0.05),
    region = c("N", "S")
  )
  res <- n_cluster(df, stage_cost = c(500, 50), domains = "region")

  # A componentwise maximum across domains is not a design anyone fields, and
  # its product disagreed with the reported total. The per-domain stage sizes
  # are the fieldable object.
  expect_true(all(is.na(res$n)))
  expect_equal(names(res$n), c("stage_1", "stage_2"))
  expect_equal(res$total_n, sum(res$domains$.total_n))
  expect_true(all(c("stage_1", "stage_2") %in% names(res$domains)))
  expect_true(all(is.na(res$operational$n)))
  expect_equal(res$operational$total_n, sum(res$operational$domains$.total_n))
})

test_that("natural domain sampling is an error for multistage designs", {
  df <- data.frame(
    name = rep("a", 2),
    p = c(0.3, 0.3),
    cv = c(0.1, 0.1),
    icc_1 = c(0.02, 0.05),
    region = c("N", "S"),
    share = c(0.4, 0.6)
  )
  expect_error(
    n_cluster(
      df,
      stage_cost = c(500, 50),
      domains = "region",
      domain_sampling = "natural"
    ),
    "not supported for multistage"
  )
})

test_that("domains with two grouping columns work", {
  df <- data.frame(
    p = rep(0.3, 4),
    moe = rep(0.05, 4),
    region = c("N", "N", "S", "S"),
    urban = c("U", "R", "U", "R")
  )
  res <- nm(df, domains = c("region", "urban"))
  expect_equal(nrow(res$domains), 4L)
})

test_that("multistage accepts moe for proportions", {
  df <- data.frame(
    p = c(0.30, 0.10),
    moe = c(0.05, 0.03),
    icc_1 = c(0.02, 0.05)
  )
  res <- nm(df, stage_cost = c(500, 50))
  expect_s3_class(res, "svyplan_cluster")
  expect_true(all(res$detail$.cv_achieved > 0))
})

test_that("multistage moe matches equivalent cv", {
  p <- c(0.30, 0.10)
  moe <- c(0.05, 0.03)
  z <- qnorm(0.975)

  df_moe <- data.frame(p = p, moe = moe, icc_1 = c(0.02, 0.05))
  df_cv <- data.frame(p = p, cv = moe / (z * p), icc_1 = c(0.02, 0.05))

  res_moe <- nm(df_moe, stage_cost = c(500, 50))
  res_cv <- nm(df_cv, stage_cost = c(500, 50))

  expect_equal(res_moe$n, res_cv$n)
  expect_equal(res_moe$cv, res_cv$cv)
  expect_equal(res_moe$cost, res_cv$cost)
})

test_that("multistage moe works for mean indicators with mu", {
  df <- data.frame(
    var = c(2500, 100),
    mean = c(300, 50),
    moe = c(10, 2),
    icc_1 = c(0.02, 0.03)
  )
  res <- nm(df, stage_cost = c(500, 50))
  expect_s3_class(res, "svyplan_cluster")
})

test_that("multistage moe errors for mean without mean", {
  df <- data.frame(var = 2500, moe = 10, icc_1 = 0.03)
  expect_error(
    nm(df, stage_cost = c(500, 50)),
    "'mean' is required to convert 'moe' to 'cv'"
  )
})

test_that("multistage moe works with mixed p and var", {
  df <- data.frame(
    p = c(0.30, NA),
    var = c(NA, 2500),
    mean = c(NA, 300),
    moe = c(0.05, 10),
    icc_1 = c(0.02, 0.03)
  )
  res <- nm(df, stage_cost = c(500, 50))
  expect_s3_class(res, "svyplan_cluster")
  expect_equal(nrow(res$detail), 2L)
})

test_that("multistage moe works with budget mode", {
  df <- data.frame(
    p = c(0.30, 0.10),
    moe = c(0.05, 0.03),
    icc_1 = c(0.02, 0.05)
  )
  res <- nm(df, stage_cost = c(500, 50), budget = 100000)
  expect_s3_class(res, "svyplan_cluster")
})

test_that("prec_multi exposes moe for multistage moe input", {
  df <- data.frame(
    p = c(0.30, 0.10),
    moe = c(0.05, 0.03),
    icc_1 = c(0.02, 0.05)
  )
  s <- nm(df, stage_cost = c(500, 50))
  p <- prec_cluster(s)

  expect_true(all(!is.na(p$moe)))
  expect_true(all(!is.na(p$se)))
  expect_true(".moe" %in% names(p$detail))
  expect_true(".se" %in% names(p$detail))

  z <- qnorm(0.975)
  expect_equal(p$detail$.moe, p$detail$.cv * z * c(0.30, 0.10))
  expect_equal(p$detail$.se, p$detail$.moe / z)
})

test_that("multistage moe round-trips through prec_multi", {
  df <- data.frame(
    p = c(0.30, 0.10),
    moe = c(0.05, 0.03),
    icc_1 = c(0.02, 0.05)
  )
  s1 <- nm(df, stage_cost = c(500, 50))
  p1 <- prec_cluster(s1)
  s2 <- n_cluster(p1)

  expect_s3_class(s2, "svyplan_cluster")
  expect_equal(s1$n, s2$n, tolerance = 1e-4)
  expect_equal(s1$cv, s2$cv, tolerance = 1e-4)
})

test_that("multistage cv mode prec_multi reports a margin of error too", {
  # The achieved margin does not depend on which target the design was sized
  # against, so a cv-mode fit reports the same four columns a moe-mode one does.
  df <- data.frame(
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  s <- nm(df, stage_cost = c(500, 50))
  p <- prec_cluster(s)

  expect_true(".moe" %in% names(p$detail))
  expect_true(all(is.finite(p$moe)))
  expect_true(all(is.finite(p$detail$.moe)))

  z <- qnorm(0.975)
  expect_equal(p$detail$.moe, p$detail$.cv * z * c(0.30, 0.10))
  expect_equal(p$detail$.se, p$detail$.moe / z)
})

test_that("single indicator 2-stage matches n_cluster", {
  df <- data.frame(
    p = 0.3,
    cv = 0.05,
    icc_1 = 0.05
  )
  res <- nm(df, stage_cost = c(500, 50))
  ref <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    unit_relvar = (1 - 0.3) / 0.3,
    cv = 0.05
  )
  expect_equal(res$n[["stage_2"]], ref$n[["stage_2"]], tolerance = 0.5)
  expect_equal(res$cv, ref$cv, tolerance = 0.01)
  expect_s3_class(res, "svyplan_cluster")
})

test_that("multi-indicator 2-stage has correct structure", {
  df <- data.frame(
    name = c("stunting", "anemia"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  res <- nm(df, stage_cost = c(500, 50))
  expect_s3_class(res, "svyplan_cluster")
  expect_equal(res$stages, 2L)
  expect_true(!is.null(res$detail))
  expect_true(!is.null(res$binding))
  expect_equal(nrow(res$detail), 2L)
  expect_true(".cv_achieved" %in% names(res$detail))
  expect_true(".cv_target" %in% names(res$detail))
})

test_that("multi-indicator 2-stage achieves CV for binding indicator", {
  df <- data.frame(
    name = c("a", "b"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  res <- nm(df, stage_cost = c(500, 50))
  # Binding indicator should approximately meet its target
  binding_row <- which(res$detail$.binding)
  expect_equal(
    res$detail$.cv_achieved[binding_row],
    res$detail$.cv_target[binding_row],
    tolerance = 0.01
  )
})

test_that("round-trip: prec_cluster confirms achieved CVs", {
  df <- data.frame(
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  res <- nm(df, stage_cost = c(500, 50))

  for (j in 1:2) {
    rv <- (1 - df$p[j]) / df$p[j]
    cv_check <- unname(
      prec_cluster(
        n = res$n,
        icc = df$icc_1[j],
        unit_relvar = rv
      )$cv
    )
    expect_equal(cv_check, res$detail$.cv_achieved[j], tolerance = 1e-4)
  }
})

test_that("2-stage budget mode respects budget", {
  df <- data.frame(
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  res <- nm(df, stage_cost = c(500, 50), budget = 100000)
  expect_equal(res$cost, 100000, tolerance = 1)
})

test_that("2-stage budget mode returns achieved CVs", {
  df <- data.frame(
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  res <- nm(df, stage_cost = c(500, 50), budget = 100000)
  expect_true(all(res$detail$.cv_achieved > 0))
})

test_that("2-stage budget + fixed stage_1 works", {
  df <- data.frame(
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  res <- nm(df, stage_cost = c(500, 50), budget = 100000, stage_n = c(80, NA))
  expect_equal(res$n[["stage_1"]], 80)
  expect_true(res$cost <= 100000 + 1)
})

test_that("2-stage budget too small raises error", {
  df <- data.frame(
    p = 0.3,
    cv = 0.10,
    icc_1 = 0.05
  )
  expect_error(
    nm(df, stage_cost = c(500, 50), budget = 100, stage_n = c(80, NA)),
    "budget.*too small"
  )
})

test_that("2-stage with domains produces domain results", {
  df <- data.frame(
    name = rep(c("a", "b"), each = 2),
    p = c(0.3, 0.4, 0.1, 0.2),
    cv = rep(0.10, 4),
    icc_1 = rep(0.02, 4),
    region = rep(c("North", "South"), 2)
  )
  res <- nm(df, stage_cost = c(500, 50), domains = "region")
  expect_s3_class(res, "svyplan_cluster")
  expect_true(!is.null(res$domains))
  expect_equal(nrow(res$domains), 2L)
  expect_true("stage_1" %in% names(res$domains))
  expect_true("stage_2" %in% names(res$domains))
  expect_true(".binding" %in% names(res$domains))
})

test_that("3-stage multi-indicator has correct structure", {
  df <- data.frame(
    name = c("a", "b"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.01, 0.02),
    icc_2 = c(0.05, 0.08)
  )
  res <- nm(df, stage_cost = c(500, 100, 50))
  expect_s3_class(res, "svyplan_cluster")
  expect_equal(res$stages, 3L)
  expect_equal(length(res$n), 3L)
  expect_true(!is.null(res$detail))
})

test_that("3-stage budget mode works", {
  df <- data.frame(
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.01, 0.02),
    icc_2 = c(0.05, 0.08)
  )
  res <- nm(df, stage_cost = c(500, 100, 50), budget = 200000)
  expect_equal(res$cost, 200000, tolerance = 1)
  expect_true(all(res$detail$.cv_achieved > 0))
})

test_that("3-stage budget + fixed stage_1 errors when infeasible", {
  df <- data.frame(
    p = 0.30,
    cv = 0.10,
    icc_1 = 0.05,
    icc_2 = 0.10
  )
  expect_error(
    nm(df, stage_cost = c(100, 10, 1), budget = 5000, stage_n = c(100, NA, NA)),
    "budget.*too small"
  )
})

test_that("3-stage budget + fixed stage_1 returns a feasible allocation", {
  df <- data.frame(
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.01, 0.02),
    icc_2 = c(0.05, 0.08)
  )
  stage_cost <- c(500, 100, 50)
  budget <- 200000
  n_psu <- 50
  res <- suppressWarnings(nm(
    df,
    stage_cost = stage_cost,
    budget = budget,
    stage_n = c(n_psu, NA, NA)
  ))

  actual_cost <- n_psu *
    (stage_cost[1] +
      stage_cost[2] * res$n[["stage_2"]] +
      stage_cost[3] * res$n[["stage_2"]] * res$n[["stage_3"]])
  tol <- max(1e-8, 1e-6 * max(1, budget))

  expect_lte(actual_cost, budget + tol)
  expect_lte(res$cost, budget + tol)
})

test_that("3-stage fixed stage_1 feasible case from stress repro no longer errors", {
  df <- data.frame(
    p = 0.6148084,
    cv = 0.1802057,
    icc_1 = 0.07598318,
    icc_2 = 0.1211543
  )
  stage_cost <- c(33.188273, 65.237988, 10.203139)
  n_psu <- 132
  budget <- 26095.09

  res <- nm(
    df,
    stage_cost = stage_cost,
    budget = budget,
    stage_n = c(n_psu, NA, NA)
  )

  actual_cost <- n_psu *
    (stage_cost[1] +
      stage_cost[2] * res$n[["stage_2"]] +
      stage_cost[3] * res$n[["stage_2"]] * res$n[["stage_3"]])
  tol <- max(1e-8, 1e-6 * max(1, budget))

  expect_lte(actual_cost, budget + tol)
  expect_lte(res$cost, budget + tol)
})

test_that("3-stage fixed stage_1 at minimum feasible budget returns size 1/1", {
  df <- data.frame(
    p = 0.30,
    cv = 0.20,
    icc_1 = 0.05,
    icc_2 = 0.10
  )
  stage_cost <- c(100, 10, 1)
  n_psu <- 100
  budget <- n_psu * sum(stage_cost)

  res <- nm(
    df,
    stage_cost = stage_cost,
    budget = budget,
    stage_n = c(n_psu, NA, NA)
  )

  expect_equal(res$n[["stage_2"]], 1, tolerance = 1e-8)
  expect_equal(res$n[["stage_3"]], 1, tolerance = 1e-8)
  expect_equal(res$cost, budget, tolerance = 1e-6)
})

test_that("3-stage fixed stage_1 feasible random cases stay within budget", {
  set.seed(20260301)
  for (i in seq_len(30)) {
    p <- runif(1, 0.1, 0.9)
    cv <- runif(1, 0.08, 0.2)
    icc_1 <- runif(1, 0, 0.2)
    icc_2 <- runif(1, 0, 0.3)
    stage_cost <- c(runif(1, 20, 500), runif(1, 5, 200), runif(1, 1, 100))
    n_psu <- sample(20:150, 1)
    min_cost <- n_psu * sum(stage_cost)
    budget <- runif(1, min_cost * 1.15, min_cost * 4)
    df <- data.frame(
      p = p,
      cv = cv,
      icc_1 = icc_1,
      icc_2 = icc_2
    )

    res <- nm(
      df,
      stage_cost = stage_cost,
      budget = budget,
      stage_n = c(n_psu, NA, NA)
    )
    actual_cost <- n_psu *
      (stage_cost[1] +
        stage_cost[2] * res$n[["stage_2"]] +
        stage_cost[3] * res$n[["stage_2"]] * res$n[["stage_3"]])
    tol <- max(1e-8, 1e-6 * max(1, budget))

    expect_lte(actual_cost, budget + tol)
    expect_lte(res$cost, budget + tol)
  }
})

test_that("3-stage fixed stage_1 budget mode respects fixed_cost feasibility", {
  df <- data.frame(
    p = 0.30,
    cv = 0.10,
    icc_1 = 0.05,
    icc_2 = 0.10
  )
  expect_error(
    nm(
      df,
      stage_cost = c(100, 10, 1),
      budget = 15000,
      stage_n = c(100, NA, NA),
      fixed_cost = 5000
    ),
    "budget.*too small"
  )
})

test_that("identical targets yield same per-indicator n", {
  df <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.3),
    moe = c(0.05, 0.05)
  )
  res <- nm(df)
  expect_equal(res$detail$.n[1], res$detail$.n[2], tolerance = 1e-6)
})

test_that("name column is optional", {
  df <- data.frame(p = c(0.3, 0.5), moe = c(0.05, 0.05))
  res <- nm(df)
  expect_s3_class(res, "svyplan_n")
  expect_equal(res$detail$name, c(1L, 2L))
})

test_that("unit_relvar can be supplied directly", {
  df <- data.frame(
    p = 0.3,
    cv = 0.10,
    icc_1 = 0.05,
    unit_relvar = 3.0
  )
  res <- nm(df, stage_cost = c(500, 50))
  # Should use supplied unit_relvar, not derived (1-0.3)/0.3 = 2.33
  ref <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    unit_relvar = 3.0,
    cv = 0.10
  )
  expect_equal(res$n[["stage_2"]], ref$n[["stage_2"]], tolerance = 0.5)
})

test_that("print.svyplan_n works for multi type", {
  df <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.5),
    moe = c(0.05, 0.05)
  )
  res <- nm(df)
  expect_output(print(res), "Multi-indicator sample size \\(2 indicators\\)")
  expect_output(print(res), "\nBinding\n")
})

test_that("print.svyplan_n works for multi type with domains", {
  df <- data.frame(
    p = c(0.3, 0.5),
    moe = c(0.05, 0.05),
    region = c("A", "B")
  )
  res <- nm(df, domains = "region")
  expect_output(print(res), "Multi-indicator sample size")
  expect_output(print(res), "domains")
})

test_that("print.svyplan_cluster works for multi type", {
  df <- data.frame(
    name = c("a", "b"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  res <- nm(df, stage_cost = c(500, 50))
  expect_output(
    print(res),
    "Optimal cluster allocation \\(2 stages, 2 indicators"
  )
  expect_output(print(res), "\nBinding\n")
})

test_that("print.svyplan_cluster works for multi type with domains", {
  df <- data.frame(
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    region = c("A", "B")
  )
  res <- nm(df, stage_cost = c(500, 50), domains = "region")
  expect_output(print(res), "Optimal cluster allocation \\(2 stages, 2 domains")
  expect_output(print(res), "\nDomains\n")
})


test_that("the indicators cluster mode errors on invalid allocation", {
  df <- data.frame(p = 0.3, moe = 0.05)
  expect_error(
    nm(df, stage_cost = c(500, 50), allocation = "yes"),
    "should be one of"
  )
  expect_error(
    nm(df, stage_cost = c(500, 50), allocation = NA),
    "separate.*joint"
  )
  expect_error(nm(df, stage_cost = c(500, 50), joint = TRUE), "unused")
})

test_that("joint budget: worst CV ratio <= equal-split (asymmetric domains)", {
  df_hard <- data.frame(
    name = c("a", "b"),
    p = c(0.05, 0.10),
    cv = c(0.20, 0.15),
    icc_1 = c(0.08, 0.05)
  )
  df_easy <- data.frame(
    name = c("a", "b"),
    p = c(0.40, 0.30),
    cv = c(0.10, 0.10),
    icc_1 = c(0.02, 0.02)
  )
  budget <- 100000
  stage_cost <- c(500, 50)

  res_h_eq <- nm(df_hard, stage_cost = stage_cost, budget = budget / 2)
  res_e_eq <- nm(df_easy, stage_cost = stage_cost, budget = budget / 2)
  worst_equal <- max(
    max(res_h_eq$detail$.cv_achieved / res_h_eq$detail$.cv_target),
    max(res_e_eq$detail$.cv_achieved / res_e_eq$detail$.cv_target)
  )

  df <- rbind(
    cbind(df_hard, region = "Hard"),
    cbind(df_easy, region = "Easy")
  )
  res_jnt <- nm(
    df,
    stage_cost = stage_cost,
    budget = budget,
    allocation = "joint",
    domains = "region"
  )
  hard_b <- res_jnt$domains$.cost[res_jnt$domains$region == "Hard"]
  easy_b <- res_jnt$domains$.cost[res_jnt$domains$region == "Easy"]

  res_h_jnt <- nm(df_hard, stage_cost = stage_cost, budget = hard_b)
  res_e_jnt <- nm(df_easy, stage_cost = stage_cost, budget = easy_b)
  worst_joint <- max(
    max(res_h_jnt$detail$.cv_achieved / res_h_jnt$detail$.cv_target),
    max(res_e_jnt$detail$.cv_achieved / res_e_jnt$detail$.cv_target)
  )

  expect_true(worst_joint <= worst_equal + 1e-4)
})

test_that("joint budget: single domain identical to non-joint", {
  df <- data.frame(
    name = c("a", "b"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    region = c("R1", "R1")
  )
  res_ind <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 80000,
    allocation = "separate",
    domains = "region"
  )
  res_jnt <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 80000,
    allocation = "joint",
    domains = "region"
  )
  expect_equal(res_ind$domains$.cv, res_jnt$domains$.cv, tolerance = 1e-4)
  expect_equal(res_ind$cost, res_jnt$cost, tolerance = 1)
})

test_that("joint budget: equal domains get approximately equal budgets", {
  df <- data.frame(
    p = c(0.3, 0.3),
    cv = c(0.10, 0.10),
    icc_1 = c(0.03, 0.03),
    region = c("A", "B")
  )
  res <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 100000,
    allocation = "joint",
    domains = "region"
  )
  budgets <- res$domains$.cost
  expect_equal(budgets[1], budgets[2], tolerance = budgets[1] * 0.05)
})

test_that("joint budget: doubling budget improves worst CV", {
  df <- data.frame(
    name = rep(c("a", "b"), each = 2),
    p = c(0.30, 0.10, 0.10, 0.30),
    cv = c(0.10, 0.15, 0.15, 0.10),
    icc_1 = c(0.02, 0.05, 0.05, 0.02),
    region = rep(c("R1", "R2"), 2)
  )
  res1 <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 50000,
    allocation = "joint",
    domains = "region"
  )
  res2 <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 100000,
    allocation = "joint",
    domains = "region"
  )
  expect_true(max(res2$domains$.cv) < max(res1$domains$.cv))
})

test_that("joint budget: total cost equals budget", {
  df <- data.frame(
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    region = c("A", "B")
  )
  res <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 100000,
    allocation = "joint",
    domains = "region"
  )
  expect_equal(sum(res$domains$.cost), 100000, tolerance = 1)
})

test_that("joint budget: budget shifts toward harder domain", {
  df <- data.frame(
    name = rep(c("a", "b"), each = 2),
    p = c(0.05, 0.40, 0.10, 0.30),
    cv = c(0.20, 0.10, 0.15, 0.10),
    icc_1 = c(0.08, 0.02, 0.05, 0.02),
    region = rep(c("Hard", "Easy"), 2)
  )
  res <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 100000,
    allocation = "joint",
    domains = "region"
  )
  hard_budget <- res$domains$.cost[res$domains$region == "Hard"]
  easy_budget <- res$domains$.cost[res$domains$region == "Easy"]
  expect_true(hard_budget > easy_budget)
})

test_that("joint budget: 2-domain grid search confirms optimizer", {
  df <- data.frame(
    name = rep(c("a", "b"), each = 2),
    p = c(0.10, 0.30, 0.20, 0.40),
    cv = c(0.12, 0.10, 0.10, 0.08),
    icc_1 = c(0.05, 0.03, 0.04, 0.02),
    region = rep(c("R1", "R2"), 2)
  )
  budget <- 80000
  stage_cost <- c(500, 50)

  res_jnt <- nm(
    df,
    stage_cost = stage_cost,
    budget = budget,
    allocation = "joint",
    domains = "region"
  )
  worst_jnt <- max(
    res_jnt$domains$.cv /
      c(
        max(df$cv[df$region == "R1"]),
        max(df$cv[df$region == "R2"])
      )
  )

  grid_fracs <- seq(0.05, 0.95, by = 0.01)
  grid_worst <- vapply(
    grid_fracs,
    function(w1) {
      r1 <- nm(
        df[df$region == "R1", names(df) != "region"],
        stage_cost = stage_cost,
        budget = w1 * budget
      )
      r2 <- nm(
        df[df$region == "R2", names(df) != "region"],
        stage_cost = stage_cost,
        budget = (1 - w1) * budget
      )
      max(
        max(r1$detail$.cv_achieved / r1$detail$.cv_target),
        max(r2$detail$.cv_achieved / r2$detail$.cv_target)
      )
    },
    numeric(1L)
  )
  grid_best <- min(grid_worst)

  expect_equal(worst_jnt, grid_best, tolerance = 0.01)
})

test_that("joint budget: output has correct structure", {
  df <- data.frame(
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    region = c("A", "B")
  )
  res <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 100000,
    allocation = "joint",
    domains = "region"
  )
  expect_s3_class(res, "svyplan_cluster")
  expect_true(!is.null(res$domains))
  expect_true("region" %in% names(res$domains))
  expect_true(".cost" %in% names(res$domains))
  expect_true(".cv" %in% names(res$domains))
  expect_true(isTRUE(res$params$joint))
})

test_that("joint allocation without budget is an error (CV mode)", {
  df <- data.frame(
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    region = c("A", "B")
  )
  expect_error(
    nm(df, stage_cost = c(500, 50), allocation = "joint", domains = "region"),
    "requires 'budget'"
  )
})

test_that("joint allocation without domains is an error", {
  df <- data.frame(
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  expect_error(
    nm(df, stage_cost = c(500, 50), budget = 80000, allocation = "joint"),
    "requires 'domains'"
  )
})

test_that("cluster arguments are an error in the simple API", {
  df <- data.frame(
    p = c(0.3, 0.5),
    moe = c(0.05, 0.05)
  )
  expect_error(n_multi(df, allocation = "separate"), "belongs to n_cluster")
  expect_error(n_multi(df, allocation = "joint"), "belongs to n_cluster")
})

test_that("joint budget: 3+ domains work", {
  df <- data.frame(
    p = c(0.3, 0.1, 0.2),
    cv = c(0.10, 0.15, 0.12),
    icc_1 = c(0.02, 0.05, 0.03),
    region = c("A", "B", "C")
  )
  res <- suppressWarnings(nm(
    df,
    stage_cost = c(500, 50),
    budget = 150000,
    allocation = "joint",
    domains = "region"
  ))
  expect_s3_class(res, "svyplan_cluster")
  expect_equal(nrow(res$domains), 3L)
  expect_equal(sum(res$domains$.cost), 150000, tolerance = 1)
  expect_true(isTRUE(res$params$joint))
})

test_that("joint budget: 3-stage design works", {
  df <- data.frame(
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.01, 0.02),
    icc_2 = c(0.05, 0.08),
    region = c("A", "B")
  )
  res <- nm(
    df,
    stage_cost = c(500, 100, 50),
    budget = 200000,
    allocation = "joint",
    domains = "region"
  )
  expect_s3_class(res, "svyplan_cluster")
  expect_equal(res$stages, 3L)
  expect_equal(sum(res$domains$.cost), 200000, tolerance = 1)
  expect_true(isTRUE(res$params$joint))
})

test_that("joint budget: multiple indicators per domain", {
  df <- data.frame(
    name = rep(c("stunting", "anemia", "vaccination"), each = 2),
    p = c(0.30, 0.25, 0.10, 0.15, 0.70, 0.60),
    cv = rep(c(0.10, 0.15, 0.08), each = 2),
    icc_1 = rep(c(0.02, 0.05, 0.03), each = 2),
    region = rep(c("Urban", "Rural"), 3)
  )
  res <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 120000,
    allocation = "joint",
    domains = "region"
  )
  expect_equal(nrow(res$domains), 2L)
  expect_equal(sum(res$domains$.cost), 120000, tolerance = 1)
})

test_that("joint budget: print shows joint label", {
  df <- data.frame(
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    region = c("A", "B")
  )
  res <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 100000,
    allocation = "joint",
    domains = "region"
  )
  expect_output(print(res), "joint")
})

test_that("resp_rate defaults to 1 when not specified", {
  df <- data.frame(p = 0.3, moe = 0.05)
  res <- nm(df)
  ref <- n_prop(p = 0.3, moe = 0.05)
  expect_equal(res$n, ref$n, tolerance = 1e-6)
})

test_that("simple mode resp_rate inflates n per indicator", {
  df <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.5),
    moe = c(0.05, 0.05),
    resp_rate = c(0.8, 0.9)
  )
  res <- nm(df)
  n_a <- n_prop(p = 0.3, moe = 0.05)$n / 0.8
  n_b <- n_prop(p = 0.5, moe = 0.05)$n / 0.9
  expect_equal(res$n, max(n_a, n_b), tolerance = 1e-6)
})

test_that("resp_rate is not misdetected as a domain column", {
  df <- data.frame(
    p = c(0.3, 0.5),
    moe = c(0.05, 0.05),
    resp_rate = c(0.8, 0.9)
  )
  res <- nm(df)
  expect_null(res$domains)
})

test_that("2-stage resp_rate_1: per-indicator inflation in optimization", {
  df_equal <- data.frame(
    name = c("a", "b"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    resp_rate_1 = c(1, 1)
  )
  df_diff <- data.frame(
    name = c("a", "b"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    resp_rate_1 = c(0.5, 0.9)
  )
  res_eq <- nm(df_equal, stage_cost = c(500, 50))
  res_diff <- nm(df_diff, stage_cost = c(500, 50))
  expect_true(res_diff$n[["stage_1"]] > res_eq$n[["stage_1"]])
})

test_that("2-stage resp_rate: per-indicator vs global min gives different results", {
  # Per-indicator inflation gives max(160, 111) = 160, not max(80, 100) / 0.5 = 200.

  df <- data.frame(
    name = c("easy", "hard"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.08),
    icc_1 = c(0.02, 0.05),
    resp_rate_1 = c(0.5, 0.9)
  )
  res <- nm(df, stage_cost = c(500, 50))
  # Verify the resp_rate-adjusted CV still meets target for binding indicator
  binding_row <- which(res$detail$.binding)
  expect_lte(
    res$detail$.cv_achieved[binding_row],
    res$detail$.cv_target[binding_row] * 1.01
  )
})

test_that("2-stage budget mode: resp_rate_1 affects CV achieved", {
  df_no_rr <- data.frame(
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  df_rr <- data.frame(
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    resp_rate_1 = c(0.8, 0.7)
  )
  res_no <- nm(df_no_rr, stage_cost = c(500, 50), budget = 100000)
  res_rr <- nm(df_rr, stage_cost = c(500, 50), budget = 100000)
  # Lower resp_rate means worse precision for same budget
  expect_true(max(res_rr$detail$.cv_achieved) > max(res_no$detail$.cv_achieved))
})

test_that("3-stage resp_rate_1: per-indicator inflation works", {
  df <- data.frame(
    name = c("a", "b"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.01, 0.02),
    icc_2 = c(0.05, 0.08),
    resp_rate_1 = c(0.8, 0.7)
  )
  res <- nm(df, stage_cost = c(500, 100, 50))
  expect_s3_class(res, "svyplan_cluster")
  expect_equal(res$stages, 3L)
  binding_row <- which(res$detail$.binding)
  expect_lte(
    res$detail$.cv_achieved[binding_row],
    res$detail$.cv_target[binding_row] * 1.01
  )
})

test_that("multistage params store budget and stage_n", {
  df <- data.frame(
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  res_cv <- nm(df, stage_cost = c(500, 50))
  expect_equal(unname(res_cv$params$stage_cost), c(500, 50))
  expect_null(res_cv$params$budget)
  expect_null(res_cv$params$stage_n)

  res_b <- nm(df, stage_cost = c(500, 50), budget = 100000)
  expect_equal(res_b$params$budget, 100000)

  res_bm <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 100000,
    stage_n = c(80, NA)
  )
  expect_equal(res_bm$params$budget, 100000)
  expect_equal(unname(res_bm$params$stage_n), c(80, NA))
})

test_that("domain multistage params store budget", {
  df <- data.frame(
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    region = c("A", "B")
  )
  res <- nm(df, stage_cost = c(500, 50), budget = 100000, domains = "region")
  expect_equal(res$params$budget, 100000)
})

test_that("uniform resp_rate matches no resp_rate", {
  df1 <- data.frame(
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  df2 <- data.frame(
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    resp_rate_1 = c(1, 1)
  )
  res1 <- nm(df1, stage_cost = c(500, 50))
  res2 <- nm(df2, stage_cost = c(500, 50))
  expect_equal(res1$n, res2$n, tolerance = 1e-6)
  expect_equal(res1$cv, res2$cv, tolerance = 1e-6)
})

test_that("min_n_domain validation: errors on non-numeric", {
  df <- data.frame(p = 0.3, moe = 0.05)
  expect_error(nm(df, min_n_domain = "100"), "positive numeric scalar")
})

test_that("min_n_domain validation: errors on negative", {
  df <- data.frame(p = 0.3, moe = 0.05)
  expect_error(nm(df, min_n_domain = -10), "positive numeric scalar")
})

test_that("min_n_domain validation: errors on NA", {
  df <- data.frame(p = 0.3, moe = 0.05)
  expect_error(nm(df, min_n_domain = NA_real_), "positive numeric scalar")
})

test_that("min_n_domain validation: errors on length > 1", {
  df <- data.frame(p = 0.3, moe = 0.05)
  expect_error(nm(df, min_n_domain = c(100, 200)), "positive numeric scalar")
})

test_that("min_n_domain without domains is an error", {
  df <- data.frame(p = 0.3, moe = 0.05)
  expect_error(nm(df, min_n_domain = 9999), "'min_n_domain' requires 'domains'")
})

test_that("min_n_domain: simple + domains floor applied", {
  df <- data.frame(
    name = rep("ind1", 2),
    p = c(0.50, 0.30),
    moe = c(0.05, 0.05),
    region = c("Easy", "Hard")
  )
  res_no <- nm(df, domains = "region")
  easy_n <- res_no$domains$.n[res_no$domains$region == "Easy"]
  hard_n <- res_no$domains$.n[res_no$domains$region == "Hard"]

  floor_val <- ceiling(max(easy_n, hard_n)) + 100
  res_mn <- nm(df, min_n_domain = floor_val, domains = "region")
  expect_true(all(res_mn$domains$.n >= floor_val))
})

test_that("min_n_domain: simple + domains .binding updated for floored domains", {
  df <- data.frame(
    p = c(0.50, 0.05),
    moe = c(0.05, 0.03),
    region = c("A", "B")
  )
  res_no <- nm(df, domains = "region")
  n_B <- res_no$domains$.n[res_no$domains$region == "B"]
  n_A <- res_no$domains$.n[res_no$domains$region == "A"]
  # Floor should be > A but < B so only A is floored
  floor_val <- ceiling(max(n_A, n_B)) + 50
  res_mn <- nm(df, min_n_domain = floor_val, domains = "region")
  expect_true(all(res_mn$domains$.binding == "(min_n_domain)"))
})

test_that("min_n_domain: simple + domains, floor below all domains -> no effect", {
  df <- data.frame(
    p = c(0.30, 0.10),
    moe = c(0.05, 0.03),
    region = c("A", "B")
  )
  res_no <- nm(df, domains = "region")
  res_mn <- nm(df, min_n_domain = 1, domains = "region")
  expect_equal(res_no$domains$.n, res_mn$domains$.n)
  expect_true(all(res_mn$domains$.binding != "(min_n_domain)"))
})

test_that("min_n_domain: simple + domains stores min_n_domain in params", {
  df <- data.frame(
    p = c(0.30, 0.10),
    moe = c(0.05, 0.03),
    region = c("A", "B")
  )
  res <- nm(df, min_n_domain = 500, domains = "region")
  expect_equal(res$params$min_n_domain, 500)
})

test_that("min_n_domain: joint budget ensures all domains >= min_n_domain", {
  df <- data.frame(
    name = rep(c("stunting", "anemia"), each = 2),
    p = c(0.30, 0.25, 0.10, 0.15),
    cv = c(0.10, 0.10, 0.15, 0.15),
    icc_1 = c(0.02, 0.03, 0.05, 0.04),
    region = rep(c("Urban", "Rural"), 2)
  )
  res_no <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 100000,
    allocation = "joint",
    domains = "region"
  )
  min_total <- min(res_no$domains$.total_n)
  floor_val <- ceiling(min_total * 0.5)

  res_mn <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 100000,
    allocation = "joint",
    min_n_domain = floor_val,
    domains = "region"
  )
  expect_true(all(res_mn$domains$.total_n >= floor_val - 1))
  expect_equal(res_mn$params$min_n_domain, floor_val)
})

test_that("min_n_domain: joint monotonicity -> larger min_n_domain -> worse overall CV", {
  df <- data.frame(
    name = rep(c("a", "b"), each = 2),
    p = c(0.05, 0.40, 0.10, 0.30),
    cv = c(0.20, 0.10, 0.15, 0.10),
    icc_1 = c(0.08, 0.02, 0.05, 0.02),
    region = rep(c("Hard", "Easy"), 2)
  )
  res1 <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 100000,
    allocation = "joint",
    min_n_domain = 50,
    domains = "region"
  )
  res2 <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 100000,
    allocation = "joint",
    min_n_domain = 500,
    domains = "region"
  )
  expect_true(max(res2$domains$.cv) >= max(res1$domains$.cv) - 1e-4)
})

test_that("min_n_domain: joint feasibility error when single domain impossible", {
  df <- data.frame(
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    region = c("A", "B")
  )
  expect_error(
    nm(
      df,
      stage_cost = c(500, 50),
      budget = 5000,
      allocation = "joint",
      min_n_domain = 999999,
      domains = "region"
    ),
    "not achievable for domain"
  )
})

test_that("min_n_domain: joint feasibility error when budget too small for all domains", {
  df <- data.frame(
    p = c(0.3, 0.1, 0.2),
    cv = c(0.10, 0.15, 0.12),
    icc_1 = c(0.02, 0.05, 0.03),
    region = c("A", "B", "C")
  )
  ## One PSU of 1500 units costs 500 + 50 * 1500 = 75500, so one domain
  ## reaches the floor within the budget and three together cannot.
  expect_error(
    nm(
      df,
      stage_cost = c(500, 50),
      budget = 150000,
      allocation = "joint",
      min_n_domain = 1500,
      domains = "region"
    ),
    "not achievable for all domains within budget: they require 2\\.265e\\+05 together"
  )
})

test_that("joint init_w: feasibility-respecting centroid start with >= 3 heterogeneous domains", {
  df <- data.frame(
    p = c(0.3, 0.1, 0.2),
    cv = c(0.12, 0.15, 0.10),
    icc_1 = c(0.02, 0.05, 0.03),
    region = c("A", "B", "C")
  )
  res_full <- suppressWarnings(nm(
    df,
    stage_cost = c(500, 50),
    budget = 200000,
    allocation = "joint",
    domains = "region"
  ))
  floor_val <- ceiling(max(res_full$domains$.total_n) * 0.7)
  res <- suppressWarnings(nm(
    df,
    stage_cost = c(500, 50),
    budget = 200000,
    allocation = "joint",
    min_n_domain = floor_val,
    domains = "region"
  ))
  expect_true(all(res$domains$.total_n >= floor_val - 1))
})

test_that("min_n_domain: non-joint multistage warns when total_n < min_n_domain", {
  df <- data.frame(
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    region = c("A", "B")
  )
  res <- nm(df, stage_cost = c(500, 50), domains = "region")
  big_floor <- ceiling(max(res$domains$.total_n)) + 1000
  expect_warning(
    nm(
      df,
      stage_cost = c(500, 50),
      min_n_domain = big_floor,
      domains = "region"
    ),
    "fell below min_n_domain"
  )
})

test_that("min_n_domain: non-joint multistage no warning when all above floor", {
  df <- data.frame(
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    region = c("A", "B")
  )
  expect_no_warning(suppressMessages(nm(
    df,
    stage_cost = c(500, 50),
    min_n_domain = 1,
    domains = "region"
  )))
})

test_that("min_n_domain: multistage stores min_n_domain in params", {
  df <- data.frame(
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    region = c("A", "B")
  )
  res <- suppressWarnings(nm(
    df,
    stage_cost = c(500, 50),
    min_n_domain = 500,
    domains = "region"
  ))
  expect_equal(res$params$min_n_domain, 500)
})

test_that("min_n_domain: print shows min_n_domain for simple domains", {
  df <- data.frame(
    p = c(0.3, 0.5),
    moe = c(0.05, 0.05),
    region = c("A", "B")
  )
  res <- nm(df, min_n_domain = 500, domains = "region")
  expect_output(print(res), "min_n_domain = 500")
})

test_that("min_n_domain: print shows min_n_domain for cluster domains", {
  df <- data.frame(
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05),
    region = c("A", "B")
  )
  res <- nm(
    df,
    stage_cost = c(500, 50),
    budget = 100000,
    allocation = "joint",
    min_n_domain = 50,
    domains = "region"
  )
  expect_output(print(res), "min_n_domain = 50")
})

test_that("n_multi errors on negative var", {
  df <- data.frame(var = -10, mean = 5, moe = 1)
  expect_error(nm(df), "var.*positive")
  df2 <- data.frame(var = 0, mean = 5, moe = 1)
  expect_error(nm(df2), "var.*positive")
})

test_that("n_multi errors on a zero mu and plans for a negative one", {
  # a CV has no scale at a mean of zero
  df <- data.frame(var = 10, mean = 0, cv = 0.1)
  expect_error(nm(df), "must be non-zero on a row with a 'cv' target")
  # but the sign of a mean is immaterial to a relative target
  negative <- nm(data.frame(var = 10, mean = -5, cv = 0.1))
  positive <- nm(data.frame(var = 10, mean = 5, cv = 0.1))
  expect_equal(negative$n, positive$n)
})

test_that("n_multi errors on N = 1 in simple mode", {
  df <- data.frame(p = 0.3, moe = 0.05, N = 1)
  expect_error(nm(df), "greater than 1")
})

test_that("n_multi 2-stage CV with fixed_cost adds to cost", {
  tgt <- data.frame(
    name = c("stunting", "anemia"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  base <- nm(tgt, stage_cost = c(500, 50))
  fc <- nm(tgt, stage_cost = c(500, 50), fixed_cost = 5000)
  expect_equal(fc$n, base$n, tolerance = 1e-6)
  expect_equal(fc$cost, base$cost + 5000, tolerance = 1e-4)
  expect_equal(fc$params$fixed_cost, 5000)
})

test_that("n_multi 2-stage budget with fixed_cost reduces allocations", {
  tgt <- data.frame(
    name = c("stunting", "anemia"),
    p = c(0.30, 0.10),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  base <- nm(tgt, stage_cost = c(500, 50), budget = 100000)
  fc <- nm(tgt, stage_cost = c(500, 50), budget = 100000, fixed_cost = 10000)
  expect_true(fc$n[["stage_1"]] < base$n[["stage_1"]])
  expect_equal(fc$cost, 100000)
})

test_that("n_multi joint domains with fixed_cost", {
  tgt <- data.frame(
    name = rep(c("stunting", "anemia"), each = 2),
    p = c(0.30, 0.25, 0.10, 0.15),
    cv = c(0.10, 0.10, 0.15, 0.15),
    icc_1 = c(0.02, 0.03, 0.05, 0.04),
    region = rep(c("Urban", "Rural"), 2)
  )
  base <- nm(
    tgt,
    stage_cost = c(500, 50),
    budget = 200000,
    allocation = "joint",
    domains = "region"
  )
  fc <- nm(
    tgt,
    stage_cost = c(500, 50),
    budget = 200000,
    allocation = "joint",
    fixed_cost = 10000,
    domains = "region"
  )
  expect_equal(fc$cost, 200000)
  expect_true(fc$total_n < base$total_n)
  expect_equal(fc$params$fixed_cost, 10000)
})

test_that("n_multi errors on negative unit_relvar", {
  tgt <- data.frame(p = 0.3, cv = 0.10, icc_1 = 0.02, unit_relvar = -1)
  expect_error(nm(tgt, stage_cost = c(500, 50)), "unit_relvar.*positive")
})

test_that("n_multi errors on zero unit_relvar", {
  tgt <- data.frame(p = 0.3, cv = 0.10, icc_1 = 0.02, unit_relvar = 0)
  expect_error(nm(tgt, stage_cost = c(500, 50)), "unit_relvar.*positive")
})

test_that("n_multi errors on negative var_ratio_1", {
  tgt <- data.frame(p = 0.3, cv = 0.10, icc_1 = 0.02, var_ratio_1 = -1)
  expect_error(nm(tgt, stage_cost = c(500, 50)), "var_ratio_1.*positive")
})

test_that("n_multi errors on negative var_ratio_2", {
  tgt <- data.frame(
    p = 0.3,
    cv = 0.10,
    icc_1 = 0.02,
    icc_2 = 0.05,
    var_ratio_2 = -1
  )
  expect_error(nm(tgt, stage_cost = c(500, 100, 50)), "var_ratio_2.*positive")
})

test_that("n_multi errors on wrong length stage_n for 2-stage", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05)
  expect_error(
    nm(df, stage_cost = c(500, 50), budget = 50000, stage_n = c(NA, NA, 5)),
    "'stage_n' must be a numeric vector of length 2"
  )
})

test_that("n_multi errors on fixing all stages 2-stage", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05)
  expect_error(
    nm(df, stage_cost = c(500, 50), budget = 50000, stage_n = c(100, 10)),
    "cannot fix all stages"
  )
})

test_that("n_multi errors on fixing all stages 3-stage", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05, icc_2 = 0.10)
  expect_error(
    nm(
      df,
      stage_cost = c(500, 50, 5),
      budget = 500000,
      stage_n = c(100, 10, 5)
    ),
    "cannot fix all stages"
  )
})

test_that("2-stage fixed stage_2 CV mode matches n_cluster", {
  rv <- 0.3 * 0.7 / 0.3^2
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05)
  res <- nm(df, stage_cost = c(500, 50), stage_n = c(NA, 15))
  ref <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    cv = 0.10,
    stage_n = c(NA, 15),
    unit_relvar = rv
  )
  expect_equal(res$n[["stage_1"]], ref$n[["stage_1"]], tolerance = 1e-4)
  expect_equal(res$n[["stage_2"]], 15)
})

test_that("2-stage fixed stage_2 budget mode matches n_cluster", {
  rv <- 0.3 * 0.7 / 0.3^2
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05)
  res <- nm(df, stage_cost = c(500, 50), budget = 50000, stage_n = c(NA, 12))
  ref <- n_cluster(
    stage_cost = c(500, 50),
    icc = 0.05,
    budget = 50000,
    stage_n = c(NA, 12),
    unit_relvar = rv
  )
  expect_equal(res$n[["stage_1"]], ref$n[["stage_1"]], tolerance = 1e-4)
  expect_equal(res$n[["stage_2"]], 12)
  expect_equal(res$cost, ref$cost, tolerance = 1e-4)
})

test_that("3-stage fixed stage_2 only CV mode", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05, icc_2 = 0.10)
  res <- nm(df, stage_cost = c(500, 50, 5), stage_n = c(NA, 10, NA))
  expect_equal(res$n[["stage_2"]], 10)
  expect_true(res$cv <= 0.10 + 1e-6)
  expect_equal(unname(res$params$stage_n), c(NA, 10, NA))
})

test_that("3-stage fixed stage_3 only CV mode", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05, icc_2 = 0.10)
  res <- nm(df, stage_cost = c(500, 50, 5), stage_n = c(NA, NA, 8))
  expect_equal(res$n[["stage_3"]], 8)
  expect_true(res$cv <= 0.10 + 1e-6)
  expect_equal(unname(res$params$stage_n), c(NA, NA, 8))
})

test_that("3-stage fixed stage_2 + stage_3 CV mode", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05, icc_2 = 0.10)
  res <- nm(df, stage_cost = c(500, 50, 5), stage_n = c(NA, 10, 5))
  expect_equal(res$n[["stage_2"]], 10)
  expect_equal(res$n[["stage_3"]], 5)
  expect_true(res$cv <= 0.10 + 1e-6)
})

test_that("3-stage fixed stage_1 + stage_3 CV mode", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05, icc_2 = 0.10)
  res <- nm(df, stage_cost = c(500, 50, 5), stage_n = c(80, NA, 5))
  expect_equal(res$n[["stage_1"]], 80)
  expect_equal(res$n[["stage_3"]], 5)
  expect_true(res$cv <= 0.10 + 1e-6)
})

test_that("3-stage fixed stage_1 + stage_2 CV mode", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05, icc_2 = 0.10)
  res <- nm(df, stage_cost = c(500, 50, 5), stage_n = c(80, 10, NA))
  expect_equal(res$n[["stage_1"]], 80)
  expect_equal(res$n[["stage_2"]], 10)
  expect_true(res$cv <= 0.10 + 1e-6)
})

test_that("3-stage fixed stage_2 only budget mode", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05, icc_2 = 0.10)
  budget <- 100000
  res <- nm(
    df,
    stage_cost = c(500, 50, 5),
    budget = budget,
    stage_n = c(NA, 10, NA)
  )
  expect_equal(res$n[["stage_2"]], 10)
  expect_true(res$cost <= budget + 1e-4)
})

test_that("3-stage fixed stage_3 only budget mode", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05, icc_2 = 0.10)
  budget <- 100000
  res <- nm(
    df,
    stage_cost = c(500, 50, 5),
    budget = budget,
    stage_n = c(NA, NA, 5)
  )
  expect_equal(res$n[["stage_3"]], 5)
  expect_true(res$cost <= budget + 1e-4)
})

test_that("3-stage fixed stage_2 + stage_3 budget mode", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05, icc_2 = 0.10)
  budget <- 100000
  res <- nm(
    df,
    stage_cost = c(500, 50, 5),
    budget = budget,
    stage_n = c(NA, 10, 5)
  )
  expect_equal(res$n[["stage_2"]], 10)
  expect_equal(res$n[["stage_3"]], 5)
  n1 <- budget / (500 + 50 * 10 + 5 * 10 * 5)
  expect_equal(res$n[["stage_1"]], n1, tolerance = 1e-6)
  expect_equal(res$cost, budget, tolerance = 1e-4)
})

test_that("3-stage fixed stage_1 + stage_3 budget mode", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05, icc_2 = 0.10)
  budget <- 100000
  res <- nm(
    df,
    stage_cost = c(500, 50, 5),
    budget = budget,
    stage_n = c(80, NA, 5)
  )
  expect_equal(res$n[["stage_1"]], 80)
  expect_equal(res$n[["stage_3"]], 5)
  n2 <- (budget / 80 - 500) / (50 + 5 * 5)
  expect_equal(res$n[["stage_2"]], n2, tolerance = 1e-6)
})

test_that("3-stage fixed stage_1 + stage_2 budget mode", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05, icc_2 = 0.10)
  budget <- 100000
  res <- nm(
    df,
    stage_cost = c(500, 50, 5),
    budget = budget,
    stage_n = c(80, 10, NA)
  )
  expect_equal(res$n[["stage_1"]], 80)
  expect_equal(res$n[["stage_2"]], 10)
  n3 <- (budget - 500 * 80 - 50 * 80 * 10) / (5 * 80 * 10)
  expect_equal(res$n[["stage_3"]], n3, tolerance = 1e-6)
})

test_that("n_multi stage_n round-trip via prec_cluster", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05, icc_2 = 0.10)
  res <- nm(df, stage_cost = c(500, 50, 5), stage_n = c(NA, 10, 5))
  prec <- prec_cluster(res)
  expect_equal(unname(prec$params$stage_n), c(NA, 10, 5))
  res2 <- nm(prec)
  expect_equal(res2$n[["stage_2"]], 10, tolerance = 1e-4)
  expect_equal(res2$n[["stage_3"]], 5, tolerance = 1e-4)
  expect_equal(res2$n[["stage_1"]], res$n[["stage_1"]], tolerance = 1e-4)
})

test_that("n_multi stage_n params stored correctly", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05)
  res <- nm(df, stage_cost = c(500, 50), stage_n = c(NA, 12))
  expect_equal(unname(res$params$stage_n), c(NA, 12))
})

test_that("n_multi 3-stage fixed stages with multiple indicators", {
  df <- data.frame(
    p = c(0.30, 0.50),
    cv = c(0.10, 0.08),
    icc_1 = c(0.05, 0.03),
    icc_2 = c(0.10, 0.05)
  )
  res <- nm(df, stage_cost = c(500, 50, 5), stage_n = c(NA, 10, 5))
  expect_equal(res$n[["stage_2"]], 10)
  expect_equal(res$n[["stage_3"]], 5)
  expect_true(all(res$detail$.cv_achieved <= res$detail$.cv_target + 1e-6))
})

test_that("n_multi 2-stage stage_n with domains", {
  df <- data.frame(
    domain = c("urban", "rural"),
    p = c(0.30, 0.50),
    cv = c(0.10, 0.08),
    icc_1 = c(0.05, 0.03)
  )
  res <- nm(
    df,
    stage_cost = c(500, 50),
    stage_n = c(NA, 15),
    domains = "domain"
  )
  expect_true(!is.null(res$domains))
  expect_true(all(res$domains$stage_2 == 15))
})

test_that("n_multi 3-stage CV infeasibility reports indicator and floor", {
  df <- data.frame(
    name = c("feasible", "infeasible"),
    p = c(0.30, 0.30),
    cv = c(0.10, 0.001),
    icc_1 = c(0.02, 0.05),
    icc_2 = c(0.02, 0.02)
  )
  expect_error(
    nm(df, stage_cost = c(500, 50, 5), stage_n = c(5, NA, NA)),
    "'infeasible'"
  )
  expect_error(
    nm(df, stage_cost = c(500, 50, 5), stage_n = c(5, NA, NA)),
    "below the achievable floor"
  )
  expect_error(
    nm(df, stage_cost = c(500, 50, 5), stage_n = c(5, NA, NA)),
    "raise stage_n\\[1\\] to at least"
  )
})

test_that("n_multi 3-stage CV infeasibility with multiple infeasible indicators", {
  df <- data.frame(
    name = c("bad1", "bad2", "bad3"),
    p = c(0.3, 0.3, 0.3),
    cv = c(0.001, 0.001, 0.001),
    icc_1 = c(0.05, 0.05, 0.05),
    icc_2 = c(0.02, 0.02, 0.02)
  )
  expect_error(
    nm(df, stage_cost = c(500, 50, 5), stage_n = c(5, NA, NA)),
    "2 other indicators also miss"
  )
})

test_that("n_multi 3-stage budget infeasibility with fixed stages", {
  df <- data.frame(p = 0.30, cv = 0.10, icc_1 = 0.05, icc_2 = 0.10)
  expect_error(
    nm(df, stage_cost = c(500, 50, 5), budget = 100, stage_n = c(80, 10, NA)),
    "budget.*too small.*cheapest design costs 84000 for total_n = 800"
  )
})

test_that("the errors name the indicator-table call forms", {
  df <- data.frame(p = 0.3, cv = 0.1)
  expect_error(
    n_multi(df, stage_cost = c(500, 50)),
    "belongs to n_cluster\\(<table>, \\.\\.\\.\\)"
  )
  pm <- data.frame(p = 0.3, n = 200)
  expect_error(
    prec_multi(pm, stage_cost = c(500, 50)),
    "belongs to prec_cluster\\(<table>, \\.\\.\\.\\)"
  )
})

test_that("n_multi: domains must be character", {
  df <- data.frame(p = 0.3, moe = 0.05, region = "A")
  expect_error(n_multi(df, domains = 1), "character")
})

test_that("n_multi: domains columns must exist in targets", {
  df <- data.frame(p = 0.3, moe = 0.05)
  expect_error(n_multi(df, domains = "region"), "not found")
})

test_that("extra columns ignored when domains is NULL", {
  df <- data.frame(
    p = c(0.3, 0.3),
    moe = c(0.05, 0.05),
    region = c("North", "South")
  )
  res <- n_multi(df)
  expect_null(res$domains)
})

test_that("2-stage single indicator matches n_cluster optimum at low icc", {
  nc <- n_cluster(
    cv = 0.05,
    icc = 0.005,
    unit_relvar = 1,
    stage_cost = c(500, 50)
  )
  ind <- data.frame(name = "x", p = 0.5, cv = 0.05, icc_1 = 0.005)
  nm <- n_cluster(ind, stage_cost = c(500, 50))
  expect_equal(nm$n[["stage_2"]], nc$n[["stage_2"]], tolerance = 1e-4)
  expect_equal(nm$n[["stage_1"]], nc$n[["stage_1"]], tolerance = 1e-4)
})

test_that("3-stage fixed stage_3 matches n_cluster optimum at low icc", {
  nc <- n_cluster(
    cv = 0.05,
    icc = c(0.005, 0.02),
    unit_relvar = 1,
    stage_cost = c(500, 100, 20),
    stage_n = c(NA, NA, 5)
  )
  ind <- data.frame(name = "x", p = 0.5, cv = 0.05, icc_1 = 0.005, icc_2 = 0.02)
  nm <- n_cluster(ind, stage_cost = c(500, 100, 20), stage_n = c(NA, NA, 5))
  expect_equal(nm$n[["stage_2"]], nc$n[["stage_2"]], tolerance = 1e-4)
})

test_that("3-stage mode requires icc_2", {
  expect_error(
    n_cluster(
      data.frame(p = 0.3, cv = 0.1, icc_1 = 0.02),
      stage_cost = c(500, 100, 50)
    ),
    "requires.*icc_2"
  )
})

test_that("missing domain values are an error in n_multi", {
  tg <- data.frame(
    region = c("N", NA),
    p = c(0.3, 0.4),
    cv = c(0.1, 0.1),
    icc_1 = c(0.02, 0.02)
  )
  expect_error(
    n_cluster(tg, stage_cost = c(500, 50), domains = "region"),
    "must not contain missing values"
  )
})

test_that("domain values containing the separator do not collide in n_multi", {
  tg <- data.frame(
    d1 = c("a:b", "a"),
    d2 = c("c", "b:c"),
    p = c(0.3, 0.1),
    cv = c(0.10, 0.15),
    icc_1 = c(0.02, 0.05)
  )
  x <- n_cluster(tg, stage_cost = c(500, 50), domains = c("d1", "d2"))
  expect_equal(nrow(x$domains), 2L)
})

test_that("achieved precision is method-consistent for nonbinding rows", {
  tg <- data.frame(
    name = c("rare", "common"),
    p = c(0.01, 0.5),
    moe = c(0.005, 0.01),
    prop_method = c("wilson", "wald")
  )
  x <- n_multi(tg)
  expect_equal(
    x$detail$.cv_achieved[1],
    prec_prop(p = 0.01, n = x$n, method = "wilson")$cv,
    tolerance = 1e-10
  )
})

test_that("n_multi cluster results report accurate operational metrics", {
  tg <- data.frame(p = c(0.3, 0.15), cv = c(0.1, 0.12), icc_1 = c(0.02, 0.05))
  x <- n_cluster(tg, stage_cost = c(500, 50))
  op <- x$operational
  expect_true(all(op$n == round(op$n)))
  expect_equal(op$total_n, prod(op$n))
  expect_equal(op$cost, op$n[[1]] * (500 + 50 * op$n[[2]]), tolerance = 1e-10)
  expect_lte(op$cv, max(tg$cv) + 1e-10)
  expect_identical(as.integer(x), setNames(as.integer(op$n), names(op$n)))
})

test_that("a near-miss indicator column is an error that gives the intended name", {
  expect_error(
    n_multi(data.frame(indicator = "a", p = 0.3, moe = 0.05)),
    "Did you mean .*name"
  )
  expect_error(
    n_multi(data.frame(name = "a", var = 400, mu = 50, cv = 0.05)),
    "Did you mean .*mean"
  )
  expect_error(
    n_multi(data.frame(name = "a", p = 0.3, moe = 0.05, method = "wilson")),
    "Did you mean .*prop_method"
  )
  # 'sd' is a supported spelling of the dispersion, not a near miss
  expect_equal(
    n_multi(data.frame(name = "a", sd = 20, mean = 50, cv = 0.05))$n,
    n_multi(data.frame(name = "a", var = 400, mean = 50, cv = 0.05))$n
  )
})

test_that("the dispersion may be given as sd or var, but not both", {
  by_sd <- n_multi(data.frame(name = "y", sd = 10, mean = 50, cv = 0.1))
  by_var <- n_multi(data.frame(name = "y", var = 100, mean = 50, cv = 0.1))
  expect_equal(by_sd$n, by_var$n)
  expect_error(
    n_multi(data.frame(name = "y", sd = 10, var = 100, mean = 50, cv = 0.1)),
    "not both"
  )
  expect_error(
    n_multi(data.frame(name = "y", sd = -1, mean = 50, cv = 0.1)),
    "'sd' values must be positive"
  )
  # and the same spelling works for the cluster and precision entry points
  clustered <- data.frame(
    name = "y",
    sd = 10,
    mean = 50,
    cv = 0.1,
    icc_1 = 0.02
  )
  expect_warning(
    expect_s3_class(
      n_cluster(clustered, stage_cost = c(cost_1 = 500, cost_2 = 50)),
      "svyplan_cluster"
    ),
    "single PSU"
  )
  expect_equal(
    prec_multi(data.frame(name = "y", sd = 10, mean = 50, n = 500))$cv,
    prec_multi(data.frame(name = "y", var = 100, mean = 50, n = 500))$cv
  )
})

test_that("a stage-specific indicator column without its stage number is an error", {
  expect_error(
    n_cluster(
      data.frame(name = "a", p = 0.3, cv = 0.05, icc = 0.05),
      stage_cost = c(500, 20),
      stage_n = c(50, NA)
    ),
    "Did you mean .*icc_1"
  )
  expect_error(
    n_cluster(
      data.frame(name = "a", p = 0.3, cv = 0.05, icc_1 = 0.05, var_ratio = 1),
      stage_cost = c(500, 20),
      stage_n = c(50, NA)
    ),
    "Did you mean .*var_ratio_1"
  )
})

test_that("extra indicator columns and domain names are still allowed", {
  expect_s3_class(
    n_multi(data.frame(name = "a", p = 0.3, moe = 0.05, module = "health")),
    "svyplan_n"
  )
  # a domain may legitimately be called 'label' or 'method'
  expect_s3_class(
    n_multi(
      data.frame(label = c("N", "S"), p = 0.3, moe = 0.05),
      domains = "label"
    ),
    "svyplan_n"
  )
  expect_s3_class(
    n_multi(
      data.frame(method = c("N", "S"), p = 0.3, moe = 0.05),
      domains = "method"
    ),
    "svyplan_n"
  )
  # an explicit 'mean' means a 'mu' column is the user's own bookkeeping
  expect_s3_class(
    n_multi(data.frame(name = "a", var = 400, mean = 50, mu = 99, cv = 0.05)),
    "svyplan_multi"
  )
})

test_that("prec_multi errors on near-miss columns too", {
  expect_error(
    prec_multi(data.frame(indicator = "a", p = 0.3, n = 500)),
    "Did you mean .*name"
  )
  expect_s3_class(
    prec_multi(data.frame(name = "a", p = 0.3, n = 500)),
    "svyplan_prec"
  )
})

test_that("the beta method is available in the multi family", {
  expect_equal(
    n_multi(
      data.frame(name = "a", p = 0.05, moe = 0.02),
      prop_method = "beta"
    )$n,
    n_prop(p = 0.05, moe = 0.02, method = "beta")$n
  )
  expect_equal(
    n_multi(
      data.frame(name = "a", p = 0.05, moe = 0.02, df = 25),
      prop_method = "beta"
    )$n,
    n_prop(p = 0.05, moe = 0.02, method = "beta", df = 25)$n
  )
  # the df adjustment must actually bite
  expect_gt(
    n_multi(
      data.frame(name = "a", p = 0.05, moe = 0.02, df = 25),
      prop_method = "beta"
    )$n,
    n_multi(
      data.frame(name = "a", p = 0.05, moe = 0.02),
      prop_method = "beta"
    )$n
  )
})

test_that("prec_multi beta matches prec_prop and round trips", {
  got <- prec_multi(
    data.frame(name = "a", p = 0.05, n = 600, df = 25),
    prop_method = "beta"
  )$detail
  want <- prec_prop(p = 0.05, n = 600, method = "beta", df = 25)
  expect_equal(got$.se, want$se)
  expect_equal(got$.moe, want$moe)
  expect_equal(got$.cv, want$cv)

  n <- n_multi(
    data.frame(name = "a", p = 0.05, moe = 0.02, df = 25),
    prop_method = "beta"
  )$n
  back <- prec_multi(
    data.frame(name = "a", p = 0.05, n = n, df = 25),
    prop_method = "beta"
  )$detail
  expect_equal(back$.moe, 0.02)
})

test_that("a per-row prop_method column may name beta", {
  targets <- data.frame(
    name = c("stunting", "cocaine_use"),
    p = c(0.30, 0.02),
    moe = c(0.05, 0.01),
    prop_method = c("wald", "beta"),
    df = c(NA, 25)
  )
  fit <- n_multi(targets)
  expect_s3_class(fit, "svyplan_n")
  expect_equal(
    fit$detail$.n[2],
    n_prop(p = 0.02, moe = 0.01, method = "beta", df = 25)$n
  )
  # the wald row carries NA df and must not pick up an adjustment
  expect_equal(fit$detail$.n[1], n_prop(p = 0.30, moe = 0.05)$n)
})

test_that("beta needs a MOE target and a valid df", {
  expect_error(
    n_multi(data.frame(name = "a", p = 0.05, cv = 0.15), prop_method = "beta"),
    "requires a 'moe' or 'rmoe' target"
  )
  expect_error(
    n_multi(
      data.frame(name = "a", p = 0.05, moe = 0.02, df = -1),
      prop_method = "beta"
    ),
    "'df' values must be numbers >= 1"
  )
  # df is the interval quantile for every method, not a beta-only knob, so
  # a Wald row reads it and widens
  wide <- n_multi(data.frame(name = "a", p = 0.3, moe = 0.05, df = 20))
  plain <- n_multi(data.frame(name = "a", p = 0.3, moe = 0.05))
  expect_gt(wide$n, plain$n)
})

## Per-indicator minimum expected cases

test_that("a per-row case floor raises only that row's size", {
  ind <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.02),
    moe = c(0.05, 0.01),
    min_cases = c(NA, 60)
  )
  res <- n_multi(ind)
  base <- n_multi(ind[, setdiff(names(ind), "min_cases")])

  expect_equal(res$detail$.n[1L], base$detail$.n[1L])
  expect_equal(res$detail$.n[2L], 60 / 0.02)
  expect_equal(res$n, 3000)
  expect_identical(res$binding, "b")
  # the floor lifts the row's size, so the achieved cv beats the target
  expect_lt(res$detail$.cv_achieved[2L], res$detail$.cv_target[2L])
})

test_that("a slack case floor does not change the multi-indicator size", {
  ind <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.02),
    moe = c(0.05, 0.01),
    min_cases = c(NA, 10)
  )
  base <- n_multi(ind[, setdiff(names(ind), "min_cases")])
  expect_equal(n_multi(ind)$n, base$n)
  expect_equal(n_multi(ind)$detail$.n, base$detail$.n)
})

test_that("a case floor can make a row binding that was not", {
  ind <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.02),
    moe = c(0.05, 0.05),
    min_cases = c(NA, 200)
  )
  expect_identical(n_multi(ind[, 1:3])$binding, "a")
  expect_identical(n_multi(ind)$binding, "b")
  expect_equal(n_multi(ind)$n, 200 / 0.02)
})

test_that("a case floor applies in domain mode", {
  ind <- data.frame(
    name = rep(c("a", "b"), 2),
    region = rep(c("N", "S"), each = 2),
    p = c(0.3, 0.02, 0.3, 0.02),
    moe = c(0.05, 0.01, 0.05, 0.01),
    min_cases = c(NA, 60, NA, NA)
  )
  res <- n_multi(ind, domains = "region")
  expect_equal(res$domains$.n[res$domains$region == "N"], 3000)
  expect_lt(res$domains$.n[res$domains$region == "S"], 3000)
})

test_that("a case floor is an error where there is no size to raise", {
  expect_error(
    n_multi(data.frame(
      name = "m",
      var = 4,
      mean = 10,
      cv = 0.05,
      min_cases = 30
    )),
    "applies to proportion rows only"
  )
  expect_error(
    n_cluster(
      data.frame(
        name = c("a", "b"),
        p = c(0.3, 0.02),
        cv = c(0.05, 0.10),
        icc_1 = c(0.05, 0.05),
        min_cases = c(NA, 60)
      ),
      stage_cost = c(500, 50),
      budget = 1e6
    ),
    "multistage design sizes stages against a cost"
  )
  expect_error(
    prec_multi(data.frame(name = "a", p = 0.3, n = 500, min_cases = 30)),
    "is a sizing constraint of n_multi"
  )
  expect_error(
    n_multi(data.frame(name = "a", p = 0.3, moe = 0.05, min_cases = -5)),
    "'min_cases' values must be positive and finite"
  )
})

test_that("an all-NA case floor column changes nothing", {
  ind <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.02),
    moe = c(0.05, 0.01),
    min_cases = c(NA_real_, NA_real_)
  )
  expect_equal(n_multi(ind)$n, n_multi(ind[, 1:3])$n)
  # and it stays inert where the column could not be honoured at all
  expect_equal(
    n_cluster(
      data.frame(
        name = "a",
        p = 0.3,
        cv = 0.05,
        icc_1 = 0.05,
        min_cases = NA_real_
      ),
      stage_cost = c(500, 50),
      budget = 1e6
    )$n,
    n_cluster(
      data.frame(name = "a", p = 0.3, cv = 0.05, icc_1 = 0.05),
      stage_cost = c(500, 50),
      budget = 1e6
    )$n
  )
})

## A floor cannot raise a size past the population

test_that("a case floor above a finite population stops as in n_prop()", {
  expect_error(
    n_prop(p = 0.02, moe = 0.05, N = 100, min_cases = 10),
    "exceeds the population"
  )
  expect_error(
    n_multi(data.frame(
      name = "a",
      p = 0.02,
      moe = 0.05,
      N = 100,
      min_cases = 10
    )),
    "exceeds the population of indicator 'a' \\(N = 100\\)"
  )
  expect_warning(
    census <- n_multi(data.frame(
      name = "a",
      p = 0.02,
      moe = 0.05,
      N = 500,
      min_cases = 10
    )),
    "census"
  )
  expect_equal(census$n, 500)
  expect_equal(census$detail$.cv_achieved, 0)
})

test_that("a common size above another row's population stops", {
  expect_error(
    n_multi(data.frame(
      name = c("a", "b"),
      p = 0.5,
      moe = c(0.01, 0.1),
      N = c(Inf, 50)
    )),
    "indicator 'b' \\(N = 50\\)"
  )
})

test_that("min_n_domain above a domain's population stops", {
  ind <- data.frame(
    name = "a",
    p = 0.3,
    moe = 0.05,
    N = c(100, 1000),
    region = c("A", "B")
  )
  expect_error(
    n_multi(ind, domains = "region", min_n_domain = 200),
    "drawn in domain 'A'\\) exceeds the population"
  )
  expect_equal(
    n_multi(ind, domains = "region", min_n_domain = 100)$domains$.n[1],
    100
  )
})

## Respondent floors

test_that("a floor row joins the precision rows of its domain", {
  lga <- data.frame(
    lga = c("Banjul", "Basse"),
    mcpr = c(0.217, 0.078),
    deft = c(1.016, 1.645),
    married = c(0.59, 2.30),
    women = c(1.13, 2.89),
    resp = c(0.84, 0.88)
  )
  long <- rbind(
    data.frame(
      lga = lga$lga,
      name = "mcpr",
      p = lga$mcpr,
      cv = 0.1,
      deff = lga$deft^2,
      resp_rate = lga$resp,
      eligible_per_unit = lga$married,
      min_respondents = NA
    ),
    data.frame(
      lga = lga$lga,
      name = "women",
      p = NA,
      cv = NA,
      deff = NA,
      resp_rate = lga$resp,
      eligible_per_unit = lga$women,
      min_respondents = 800
    )
  )
  fit <- n_multi(long, domains = "lga")
  by_hand <- pmax(
    mapply(
      function(p, d, r, e) {
        n_prop(p, cv = 0.1, deff = d^2, resp_rate = r, eligible_per_unit = e)$n
      },
      lga$mcpr,
      lga$deft,
      lga$resp,
      lga$married
    ),
    800 / (lga$resp * lga$women)
  )
  expect_equal(fit$domains$.n, by_hand)
  expect_identical(fit$domains$.binding, c("women", "mcpr"))

  one <- n_multi(long[long$lga == "Banjul", -1])
  expect_equal(one$n, 800 / (0.84 * 1.13))
  expect_true(is.na(one$detail$.cv_target[2]))
  expect_true(is.na(one$detail$.cv_achieved[2]))
  expect_lt(one$detail$.cv_achieved[1], 0.1)
})

test_that("a floor on a precision row counts that row's respondents", {
  ind <- data.frame(
    name = "a",
    p = 0.3,
    moe = 0.05,
    resp_rate = 0.8,
    eligible_per_unit = 2,
    min_respondents = 2000
  )
  expect_equal(n_multi(ind)$n, 2000 / (0.8 * 2))
  ind$min_respondents <- 10
  expect_equal(
    n_multi(ind)$n,
    n_prop(0.3, moe = 0.05, resp_rate = 0.8, eligible_per_unit = 2)$n
  )
})

test_that("respondent floors are validated and stay out of other paths", {
  base <- data.frame(
    name = c("a", "w"),
    p = c(0.3, NA),
    moe = c(0.05, NA),
    min_respondents = c(NA, 800)
  )
  expect_no_error(n_multi(base))
  expect_error(
    n_multi(base[2, ]),
    "at least one row with an estimate and a target"
  )
  expect_error(
    n_multi(transform(base, moe = c(0.05, 0.1))),
    "row\\(s\\) 2 have 'moe' but no 'p'"
  )
  expect_error(
    n_multi(transform(base, min_respondents = c(NA, -1))),
    "'min_respondents' values must be positive and finite"
  )
  expect_error(
    prec_multi(data.frame(name = "a", p = 0.3, n = 500, min_respondents = 800)),
    "'min_respondents' sizes a single-stage indicator table"
  )
  expect_error(
    n_cluster(
      data.frame(
        name = "a",
        p = 0.3,
        cv = 0.1,
        icc_1 = 0.05,
        min_respondents = 800
      ),
      stage_cost = c(500, 50)
    ),
    "'min_respondents' sizes a single-stage indicator table"
  )
  expect_equal(
    n_multi(transform(base[1, ], min_respondents = NA_real_))$n,
    n_multi(base[1, c("name", "p", "moe")])$n
  )
})

test_that("shuffling the rows of a floor table moves no size between domains", {
  long <- data.frame(
    lga = rep(c("A", "B", "C"), 3),
    name = rep(c("mcpr", "vacc", "women"), each = 3),
    p = c(0.2, 0.08, 0.15, 0.8, 0.85, 0.9, NA, NA, NA),
    cv = c(rep(0.1, 6), NA, NA, NA),
    resp_rate = c(0.84, 0.88, 0.9),
    eligible_per_unit = c(0.6, 2.3, 1.2, 0.1, 0.5, 0.3, 1.1, 2.9, 1.6),
    min_respondents = c(rep(NA, 6), 800, 800, 800)
  )
  ref <- n_multi(long, domains = "lga")$domains
  shuffled <- n_multi(
    long[c(5, 9, 1, 7, 3, 8, 2, 6, 4), ],
    domains = "lga"
  )$domains
  shuffled <- shuffled[match(ref$lga, shuffled$lga), ]
  expect_equal(shuffled$.n, ref$.n)
  expect_identical(shuffled$.binding, ref$.binding)
})

## Follow-up review of the floor rows

test_that("a floor row's rates are validated like any other row's", {
  base <- data.frame(
    name = c("p", "women"),
    p = c(0.5, NA),
    cv = c(0.1, NA),
    min_respondents = c(NA, 800)
  )
  for (rate in c(2, -1, 0, Inf)) {
    expect_error(
      n_multi(transform(base, resp_rate = c(1, rate))),
      "'resp_rate' values must be in \\(0, 1\\]"
    )
  }
  expect_error(
    n_multi(transform(base, deff = c(1, -2))),
    "'deff' values must be positive"
  )
})

test_that("every domain needs a row with an estimate and a target", {
  bare <- data.frame(
    region = c("A", "B"),
    name = c("p", "women"),
    p = c(0.5, NA),
    cv = c(0.1, NA),
    min_respondents = c(NA, 800)
  )
  expect_error(
    n_multi(bare, domains = "region"),
    "domain\\(s\\) 'B' have only 'min_respondents'"
  )
  both <- rbind(bare, transform(bare, region = rev(region)))
  fit <- n_multi(both, domains = "region")
  expect_equal(n_multi(prec_multi(fit))$n, fit$n)
})

test_that("natural sampling checks each domain's expected yield against N", {
  ind <- data.frame(
    name = "p",
    p = 0.5,
    cv = 0.1,
    N = c(1000, 100),
    region = c("A", "B"),
    share = c(0.01, 0.99)
  )
  expect_error(
    n_multi(ind, domains = "region", domain_sampling = "natural"),
    "expected in domain 'B'\\) exceeds the population"
  )
  ok <- transform(ind, N = c(1e6, 1e6), share = c(0.4, 0.6))
  expect_no_error(n_multi(ok, domains = "region", domain_sampling = "natural"))
})

test_that("a domain column cannot take a result column's name", {
  ind <- data.frame(name = "p", p = 0.3, cv = 0.1)[c(1, 1), ]
  for (bad in c(".cv", ".n", "name")) {
    tab <- ind
    if (bad == "name") {
      tab$label <- c("x", "y")
    }
    tab[[bad]] <- c("A", "B")
    expect_error(n_multi(tab, domains = bad), "named like a result column")
  }
  tab <- transform(ind, .cv = c("A", "B"), n = 100)
  expect_error(
    prec_multi(tab[, -3], domains = ".cv"),
    "named like a result column"
  )
  expect_no_error(n_multi(transform(ind, lga = c("A", "B")), domains = "lga"))
})

test_that("the floor-only domain check reads multi-column keys exactly", {
  ind <- data.frame(
    a = c("A/B", "A"),
    b = c("C", "B/C"),
    name = c("p", "women"),
    p = c(0.5, NA),
    cv = c(0.1, NA),
    min_respondents = c(NA, 800)
  )
  expect_error(
    n_multi(ind, domains = c("a", "b")),
    "'a = A, b = B/C' have only 'min_respondents'"
  )
})

## The search over two free takes

.kink_rows <- function() {
  data.frame(
    name = c("stunting", "anemia", "vacc"),
    p = c(0.3, 0.1, 0.7),
    moe = c(0.05, 0.03, 0.05),
    icc_1 = c(0.05, 0.02, 0.1),
    icc_2 = c(0.1, 0.2, 0.05),
    var_ratio_1 = c(1, 1.1, 0.9),
    resp_rate_1 = c(0.95, 0.9, 1),
    resp_rate_2 = c(0.9, 0.95, 1),
    resp_rate = c(0.9, 0.8, 0.85),
    alpha = c(0.05, 0.1, 0.05)
  )
}

## PSUs each row needs at takes m and q, as a + b / m + g / (m q).
.kink_coef <- function(rows) {
  cv <- rows$moe / (qnorm(1 - rows$alpha / 2) * rows$p)
  v <- (1 - rows$p) / rows$p / cv^2
  k2 <- rows$var_ratio_1 * (1 - rows$icc_1)
  r1 <- rows$resp_rate_1
  r2 <- rows$resp_rate_2
  list(
    a = v * rows$var_ratio_1 * rows$icc_1 / r1,
    b = v * k2 * rows$icc_2 / (r1 * r2),
    g = v * k2 * (1 - rows$icc_2) / (r1 * r2 * rows$resp_rate)
  )
}

test_that("free takes reach the optimum where two rows bind together", {
  rows <- .kink_rows()
  co <- .kink_coef(rows)
  cost <- c(500, 100, 20)
  need <- function(m, q) co$a + co$b / m + co$g / (m * q)
  ## On the curve where rows 2 and 3 need the same PSUs, q is closed form.
  q_on <- function(m) {
    -(co$g[2] - co$g[3]) / (m * (co$a[2] - co$a[3]) + (co$b[2] - co$b[3]))
  }
  along <- function(m) {
    q <- q_on(m)
    (cost[1] + cost[2] * m + cost[3] * m * q) * need(m, q)[2]
  }
  best <- optimize(along, c(2, 4), tol = 1e-12)
  fit <- n_cluster(rows, stage_cost = cost)
  expect_equal(fit$cost, best$objective, tolerance = 1e-8)
  m <- fit$n[["stage_2"]]
  q <- fit$n[["stage_3"]]
  ## The cost is flat in the takes near the optimum, so they agree less
  ## closely than the cost does.
  expect_equal(m, best$minimum, tolerance = 1e-4)
  expect_equal(q, q_on(best$minimum), tolerance = 1e-4)
  req <- need(m, q)
  expect_equal(req[2], req[3], tolerance = 1e-6)
  expect_lt(req[1], req[2])
  expect_equal(fit$n[["stage_1"]], req[2], tolerance = 1e-6)

  ## The budget that pays for this design reaches every target at once.
  under <- n_cluster(rows, stage_cost = cost, budget = best$objective)
  expect_equal(
    unname(under$n[c("stage_2", "stage_3")]),
    c(m, q),
    tolerance = 1e-4
  )
  expect_equal(
    max(under$detail$.cv_achieved / under$detail$.cv_target),
    1,
    tolerance = 1e-8
  )
})

test_that("a take whose optimum is below its response bound sits on it", {
  rows <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.2),
    cv = c(0.1, 0.12),
    icc_1 = c(0.05, 0.08),
    icc_2 = c(0.5, 0.6),
    resp_rate = 0.8
  )
  fit <- n_cluster(rows, stage_cost = c(500, 100, 200))
  expect_identical(fit$n[["stage_3"]], 1.25)
  under <- n_cluster(rows, stage_cost = c(500, 100, 200), budget = fit$cost)
  expect_identical(under$n[["stage_3"]], 1.25)
})

test_that("a high-take optimum is reached accurately in both modes", {
  rows <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.2),
    cv = c(0.01, 0.012),
    icc_1 = 0.001,
    icc_2 = c(0.5, 0.6),
    resp_rate = 0.8
  )
  r_cv <- n_cluster(rows, stage_cost = c(500, 0.001, 0.001))
  r_bg <- n_cluster(rows, stage_cost = c(500, 0.001, 0.001), budget = 1e5)
  exact_m <- sqrt(500 * (1 - 0.001) / (0.001 * (0.001 + 0.001 * 1.25)))
  expect_equal(r_cv$n[["stage_2"]], exact_m, tolerance = 1e-3)
  expect_equal(r_bg$n[["stage_2"]], exact_m, tolerance = 1e-3)
  expect_equal(r_cv$n[["stage_3"]], 1.25, tolerance = 1e-8)
  expect_equal(r_bg$n[["stage_3"]], 1.25, tolerance = 1e-8)
})

test_that("a joint split over three free stages returns for 3 and 4 domains", {
  base <- data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.1),
    moe = c(0.05, 0.03),
    icc_1 = c(0.05, 0.02),
    icc_2 = c(0.1, 0.2)
  )
  for (nd in 3:4) {
    rows <- do.call(
      rbind,
      lapply(seq_len(nd), function(d) {
        x <- base
        x$region <- LETTERS[d]
        x$name <- paste0(x$name, LETTERS[d])
        x$p <- x$p * seq(0.8, 1.2, length.out = nd)[d]
        x
      })
    )
    fit <- n_cluster(
      rows,
      stage_cost = c(500, 100, 20),
      domains = "region",
      budget = 3e5,
      allocation = "joint"
    )
    expect_identical(nrow(fit$domains), nd)
    expect_lte(sum(fit$domains$.cost), 3e5 * (1 + 1e-9))
    expect_true(all(is.finite(fit$domains$.cv)))
    expect_lte(sum(fit$operational$domains$.cost), 3e5)
  }
})

## Column types in an indicator table

test_that("an all-NA column counts as absent and a non-numeric one is an error", {
  ind <- data.frame(name = c("a", "b"), p = c(0.3, 0.5), cv = 0.05)
  expect_equal(n_multi(transform(ind, resp_rate = NA))$n, n_multi(ind)$n)
  expect_error(
    n_multi(transform(ind, deff = TRUE)),
    "'deff' must be a numeric column"
  )
  expect_error(n_multi(transform(ind, N = "x")), "'N' must be a numeric column")
  expect_error(
    n_multi(data.frame(name = "a", p = 0.3, moe = 0.05, df = 0.5)),
    "'df' values must be numbers >= 1"
  )
})

## min_n_domain on a refit without domains

## A prec_multi() result without domains stores domain_cols as
## character(0), which passed the is.null() test, so n_multi(<prec>,
## min_n_domain = 500) returned n = 300 and dropped the floor without a
## word. A zero-length domains is now absent, on both refit routes.
test_that("a refit without domains errors on min_n_domain", {
  pm <- prec_multi(data.frame(name = c("a", "b"), p = c(0.3, 0.4), n = 300))
  expect_error(
    n_multi(pm, min_n_domain = 500),
    "'min_n_domain' requires 'domains'"
  )
  pc <- prec_cluster(
    data.frame(
      name = c("a", "b"),
      p = c(0.3, 0.4),
      icc_1 = 0.05,
      var_ratio_1 = 1,
      n_1 = 30,
      take_2 = 10
    ),
    stage_cost = c(500, 50)
  )
  expect_error(
    n_cluster(pc, min_n_domain = 500),
    "'min_n_domain' requires 'domains'"
  )
  pmd <- prec_multi(
    data.frame(name = "a", region = c("N", "S"), p = c(0.3, 0.4), n = 300),
    domains = "region"
  )
  expect_equal(n_multi(pmd, min_n_domain = 500)$domains$.n, c(500, 500))
})
