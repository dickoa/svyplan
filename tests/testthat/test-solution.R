## The integer and continuous solutions of a result: storage, selection
## and the .solution column

solution_fits <- function() {
  list(
    prop = n_prop(p = 0.3, moe = 0.05, deff = 1.5),
    mean = n_mean(var = 100, moe = 2),
    ratio = n_ratio(
      r = 0.5,
      cv_num = 0.6,
      cv_den = 0.4,
      component_cor = 0.3,
      cv = 0.05
    ),
    change = n_change(var = 100, change = 2, moe = 1, ratio = 2),
    pooled = n_pooled(
      p = 0.3,
      moe = 0.03,
      occasions = 4,
      overlap = 0.5,
      overlap_cor = 0.6
    ),
    multi = n_multi(data.frame(
      name = c("a", "b"),
      p = c(0.3, 0.4),
      moe = 0.05
    )),
    multi_domains = n_multi(
      data.frame(
        region = rep(c("N", "S"), each = 2),
        name = rep(c("y1", "y2"), 2),
        p = c(0.3, 0.5, 0.35, 0.45),
        cv = 0.1
      ),
      domains = "region"
    ),
    power = power_prop(p1 = 0.3, p2 = 0.35, power = 0.8),
    power_pair = power_mean(effect = 2, var = 100, power = 0.8, ratio = 2),
    alloc = n_alloc(
      data.frame(stratum = c("a", "b"), N = c(1000, 2000), p = c(0.2, 0.4)),
      cv = 0.05
    ),
    joint = n_alloc_joint(
      data.frame(stratum = c("a", "b"), N = c(1000, 2000)),
      data.frame(stratum = c("a", "b"), name = "y", p = c(0.2, 0.4)),
      targets = data.frame(name = "y", cv = 0.05)
    ),
    cluster = n_cluster(c(500, 50), icc = 0.05, cv = 0.05, unit_relvar = 1),
    twophase = n_twophase(
      data.frame(
        stratum = c("A", "B"),
        share = c(0.6, 0.4),
        sd = c(12, 25),
        mean = c(40, 70),
        unit_cost = c(2, 5)
      ),
      cv = 0.02,
      phase1_cost = 1
    ),
    panel = n_panel(n_prop(p = 0.3, moe = 0.03), retention = c(0.9, 0.9))
  )
}

test_that("'solution' takes the exact values, once each", {
  for (bad in list(
    NA_character_,
    "",
    character(0),
    NULL,
    factor("integer"),
    "Integer",
    "int",
    rep("integer", 2),
    c("integer", "continuous", "integer"),
    1
  )) {
    expect_error(
      .match_solution(bad),
      "'solution' must be \"integer\", \"continuous\", or both",
      fixed = TRUE
    )
  }
  expect_identical(
    .match_solution(c("continuous", "integer")),
    c("continuous", "integer")
  )
  expect_error(
    .match_solution(c("integer", "continuous"), several = FALSE),
    "'solution' must be \"integer\" or \"continuous\"",
    fixed = TRUE
  )
})

## Storage: the plain fields hold the integer solution

test_that("a solved result stores two solutions under the same field names", {
  fits <- solution_fits()
  for (nm in names(fits)) {
    fit <- unclass(fits[[nm]])
    old <- c("integer", "operational", "continuous_status")
    expect_length(intersect(old, names(fit)), 0L)
    expect_type(fit$continuous, "list")
    expect_true(length(fit$continuous) > 0L, info = nm)
    expect_in(names(fit$continuous), names(fit))
    size <- intersect(c("n", "n_issued"), names(fit$continuous))
    expect_length(size, 1L)
    expect_equal(fit[[size]], round(fit[[size]]), tolerance = 0, info = nm)
    expect_false(
      isTRUE(all.equal(fit[[size]], fit$continuous[[size]])),
      info = nm
    )
  }
})

test_that("each solution has the sizes and precision of its own closed form", {
  fits <- solution_fits()
  z <- stats::qnorm(0.975)
  n <- 1.5 * 0.3 * 0.7 * (z / 0.05)^2
  se <- function(n) sqrt(1.5 * 0.3 * 0.7 / n)
  expect_equal(fits$prop$continuous$n, n)
  expect_equal(fits$prop$n, ceiling(n))
  expect_equal(fits$prop$continuous$se, se(n))
  expect_equal(fits$prop$se, se(ceiling(n)))

  cl <- fits$cluster
  for (v in list(cl, cl$continuous)) {
    m <- v$n[["stage_1"]]
    k <- v$n[["stage_2"]]
    expect_equal(v$cost, 500 * m + 50 * m * k)
    expect_equal(v$cv, sqrt((1 + 0.05 * (k - 1)) / (m * k)))
  }
  expect_equal(cl$continuous$n[["stage_2"]], sqrt(500 / 50 * 0.95 / 0.05))

  al <- fits$alloc
  p <- c(0.2, 0.4)
  N <- c(1000, 2000)
  for (v in list(al, al$continuous)) {
    n_h <- v$detail$.n
    var_h <- p * (1 - p) * N / (N - 1)
    expect_equal(v$n, sum(n_h))
    expect_equal(
      v$se,
      sqrt(sum((N / 3000)^2 * var_h * (1 / n_h - 1 / N))),
      tolerance = 1e-3
    )
    expect_equal(v$cv, v$se / sum(N * p / 3000))
  }
})

test_that("plain fields, coercions and accessors read the same solution", {
  fits <- solution_fits()
  for (nm in setdiff(names(fits), "panel")) {
    fit <- fits[[nm]]
    expect_identical(as.double(fit), fit$n, info = nm)
    expect_equal(unname(as.integer(fit)), unname(fit$n), info = nm)
  }
  expect_identical(as.double(fits$panel), fits$panel$n_issued)
  for (nm in c("prop", "mean", "ratio", "alloc", "cluster", "twophase")) {
    expect_identical(survey::cv(fits[[nm]]), fits[[nm]]$cv, info = nm)
  }
  expect_identical(fits$twophase$status, "optimal")
  expect_identical(fits$twophase$continuous$status, "optimal")
})

test_that("a result with one solution has no $continuous", {
  one <- list(
    power = power_prop(p1 = 0.3, p2 = 0.4, n = 250, power = NULL),
    effect = power_prop(p1 = 0.3, n = 250),
    prec = prec_prop(p = 0.3, n = 300),
    cluster = prec_cluster(n = c(50, 12), icc = 0.05, unit_relvar = 1),
    fit = prec_prop(n_prop(p = 0.3, moe = 0.05), solution = "continuous")
  )
  for (nm in names(one)) {
    expect_false("continuous" %in% names(one[[nm]]), info = nm)
    expect_false("integer" %in% names(one[[nm]]), info = nm)
  }
})

test_that("the integer solution is the whole design at its own precision", {
  fits <- solution_fits()
  ## Rung 1: the precision of each whole size from the default method
  prop <- fits$prop
  expect_identical(prop$n, 485)
  ref <- prec_prop(p = 0.3, n = 485, deff = 1.5)
  expect_equal(prop[c("se", "moe", "cv")], ref[c("se", "moe", "cv")])
  expect_equal(prop$expected_cases, 485 * 0.3)
  ## se of a mean at n = 97, sqrt(var / n)
  expect_equal(fits$mean$se, sqrt(100 / 97))
  expect_identical(fits$change$n, c(1153, 577))
  expect_identical(fits$multi$n, 369)
  ## cv of a proportion at n = 369, sqrt((1 - p) / (p n))
  expect_equal(
    fits$multi$detail$.cv,
    sqrt((1 - c(0.3, 0.4)) / (c(0.3, 0.4) * 369))
  )
  expect_identical(fits$multi_domains$domains$.n, c(234, 186))
  expect_identical(fits$multi_domains$n, 420)
  expect_identical(fits$power$n, 1374)
  expect_equal(
    fits$power$power,
    power_prop(p1 = 0.3, p2 = 0.35, n = 1374, power = NULL)$power
  )
  expect_identical(fits$power_pair$n, c(589, 295))
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    count <- if (inherits(fit, "svyplan_panel")) {
      fit$n_issued
    } else {
      fit$n
    }
    expect_identical(unname(as.integer(fit)), as.integer(unname(count)))
    expect_false("operational" %in% names(fit))
  }
})

test_that("every table reads the integer solution by default", {
  fits <- solution_fits()
  seen <- character(0)
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    tab <- as.data.frame(fit)
    expect_identical(tab, as.data.frame(fit, solution = "integer"))
    expect_identical(unique(tab$.solution), "integer")
    both <- as.data.frame(fit, solution = c("continuous", "integer"))
    expect_identical(
      both$.solution,
      rep(c("continuous", "integer"), each = nrow(tab))
    )
    ## Stacking turns a whole count stored as an integer into a double
    expect_equal(both[both$.solution == "integer", , drop = FALSE], {
      rownames(tab) <- seq_len(nrow(tab)) + nrow(tab)
      tab
    })
    seen <- c(seen, nm)
  }
  expect_setequal(seen, names(solution_fits()))
  expect_identical(
    names(as.data.frame(fits$prop)),
    c(".solution", "n", "se", "moe", "cv", "rmoe")
  )
  expect_identical(as.data.frame(fits$prop)$n, 485)
  expect_identical(
    as.data.frame(fits$prop, solution = "continuous")$n,
    fits$prop$continuous$n
  )
})

test_that("a prediction gives one row per scenario and solution", {
  fit <- n_prop(p = 0.3, moe = 0.05, deff = 1.5)
  grid <- data.frame(deff = c(1, 2))
  g <- predict(fit, grid)
  expect_identical(g, predict(fit, grid, solution = "integer"))
  expect_identical(
    names(g),
    c("deff", ".solution", ".n", ".se", ".moe", ".cv", ".rmoe")
  )
  expect_identical(
    g$.n,
    as.numeric(c(
      as.integer(n_prop(p = 0.3, moe = 0.05, deff = 1)),
      as.integer(n_prop(p = 0.3, moe = 0.05, deff = 2))
    ))
  )
  both <- predict(fit, grid, solution = c("integer", "continuous"))
  expect_identical(both$deff, c(1, 1, 2, 2))
  expect_identical(both$.solution, rep(c("integer", "continuous"), 2))
  expect_equal(both$.n[2], n_prop(p = 0.3, moe = 0.05, deff = 1)$continuous$n)
  ## A target in the grid is reached by the continuous solution
  t <- predict(fit, data.frame(moe = c(0.04, 0.05)), solution = "continuous")
  expect_equal(t$.moe, c(0.04, 0.05))
})

test_that("a failed scenario keeps its solution labels", {
  fit <- n_prop(p = 0.3, moe = 0.05)
  expect_warning(
    g <- predict(
      fit,
      data.frame(p = c(1.5, 0.3)),
      solution = c("continuous", "integer")
    ),
    "predict row 1 failed"
  )
  expect_identical(g$.solution, rep(c("continuous", "integer"), 2))
  expect_true(all(is.na(g$.n[1:2])))
  expect_identical(g$.n[4], 323)
})

test_that("power predictions take a solution only when the size is solved", {
  solved <- power_prop(p1 = 0.3, p2 = 0.35, power = 0.8)
  g <- predict(
    solved,
    data.frame(power = c(0.8, 0.9)),
    solution = c("integer", "continuous")
  )
  expect_identical(g$.solution, rep(c("integer", "continuous"), 2))
  expect_equal(g$.power[c(2, 4)], c(0.8, 0.9))
  given <- power_prop(p1 = 0.3, p2 = 0.35, n = 500, power = NULL)
  g <- predict(given, data.frame(n = c(400, 600)))
  expect_false(".solution" %in% names(g))
  expect_error(
    predict(given, data.frame(n = 400), solution = "integer"),
    "'solution' applies only to sizes solved by a fit",
    fixed = TRUE
  )
  expect_error(
    as.data.frame(given, solution = "integer"),
    "'solution' applies only to sizes solved by a fit",
    fixed = TRUE
  )
})

test_that("precision read from a fit names the solution it assessed", {
  fit <- n_prop(p = 0.3, moe = 0.05, deff = 1.5)
  int <- prec_prop(fit)
  expect_identical(int$params$solution, "integer")
  expect_identical(int$params$n, 485)
  cont <- prec_prop(fit, solution = "continuous")
  expect_identical(cont$params$solution, "continuous")
  expect_equal(cont$moe, 0.05)
  ## The continuous solution reads back the target
  expect_equal(n_prop(cont, moe = 0.05)$continuous$n, fit$continuous$n)
  expect_null(prec_prop(fit, n = 500)$params$solution)
  expect_error(
    prec_prop(fit, n = 500, solution = "integer"),
    "'solution' applies only to sizes solved by a fit",
    fixed = TRUE
  )
  expect_error(
    prec_prop(fit, solution = c("integer", "continuous")),
    "'solution' must be \"integer\" or \"continuous\"",
    fixed = TRUE
  )
  out <- capture.output(print(int))
  expect_match(out[2], "485 (integer solution)", fixed = TRUE)
  m <- n_multi(data.frame(name = c("a", "b"), p = c(0.3, 0.4), moe = 0.05))
  expect_equal(prec_multi(m)$detail$.cv, m$detail$.cv)
  expect_equal(
    prec_multi(m, solution = "continuous")$detail$.cv,
    m$continuous$detail$.cv
  )
})

test_that("a named or dimensioned selector is read by its value", {
  fit <- n_prop(p = .3, moe = .05, deff = 1.5)
  for (s in c("integer", "continuous")) {
    named <- c(choice = s)
    assessed <- prec_prop(fit, solution = named)
    expect_identical(assessed$params$solution, s)
    expect_equal(
      assessed$params$n,
      prec_prop(fit, solution = s)$params$n,
      tolerance = 0
    )
    expect_identical(
      as.data.frame(fit, solution = named),
      as.data.frame(fit, solution = s)
    )
  }
  expect_identical(
    .match_solution(c(a = "continuous", b = "integer")),
    c("continuous", "integer")
  )
  expect_error(
    .match_solution(matrix("integer")),
    "'solution' must be \"integer\", \"continuous\", or both",
    fixed = TRUE
  )
})

test_that("a prediction keeps the solved size that differs from the request", {
  ## Rung 1: takes of 10, so the integer total is a multiple of 10
  ## (601 -> 600, 608 -> 610) while the continuous total is the request.
  frame <- data.frame(
    stratum = LETTERS[1:3],
    N = c(4000, 3000, 3000),
    sd = c(10, 15, 8),
    mean = c(50, 60, 55),
    N_1 = c(200, 150, 150),
    take_2 = 10,
    icc_1 = .05
  )
  fit <- n_alloc(frame, n = 601)
  grid <- data.frame(n = c(601, 608))
  g <- predict(fit, grid, solution = c("integer", "continuous"))
  int <- g[g$.solution == "integer", ]
  cont <- g[g$.solution == "continuous", ]
  expect_identical(int$.n, c(600, 610))
  for (r in seq_len(nrow(grid))) {
    direct <- n_alloc(frame, n = grid$n[r])
    expect_equal(int$.n[r], sum(direct$detail$.n), tolerance = 0)
  }
  expect_equal(cont$.n, grid$n, tolerance = 0)
  pools <- data.frame(
    share = c(.36, .64),
    mean = c(22, 49),
    sd = c(10, 5),
    unit_cost = .5
  )
  two <- n_twophase(pools, phase1_cost = 1.5, n_phase1 = 500, cv = .05)
  tp <- predict(
    two,
    data.frame(n_phase1 = 500.5),
    solution = c("integer", "continuous")
  )
  direct <- n_twophase(pools, phase1_cost = 1.5, n_phase1 = 500.5, cv = .05)
  expect_identical(
    tp$.n_phase1,
    c(direct$n[["n_phase1"]], direct$continuous$n[["n_phase1"]])
  )
  expect_false(tp$.n_phase1[1] == 500.5)
})

test_that("a cluster assessment of several indicators names its solution", {
  tab <- data.frame(
    name = c("a", "b"),
    p = c(.3, .1),
    cv = c(.1, .15),
    icc_1 = c(.02, .05)
  )
  fit <- n_cluster(tab, stage_cost = c(500, 50))
  for (s in c("integer", "continuous")) {
    assessed <- prec_cluster(fit, solution = s)
    expect_identical(assessed$params$solution, s)
    expect_null(assessed$params$inputs_changed)
    expect_match(
      paste(capture.output(print(assessed)), collapse = "\n"),
      sprintf("design .*[(]%s solution[)]", s)
    )
  }
  changed <- prec_cluster(fit, resp_rate = .8)
  expect_identical(changed$params$solution, "integer")
  expect_true(changed$params$inputs_changed)
})

test_that("a failed integer stage keeps the continuous row of a joint prediction", {
  ## Rung 1: one stratum, unit sd, mean and cost, no fpc, so the CV target
  ## 1 / sqrt(100.25) needs n = 100.25 and a whole design needs 101.
  frame <- data.frame(stratum = "A", N = 1000)
  measures <- data.frame(stratum = "A", name = "y", mean = 1, sd = 1)
  targets <- data.frame(name = "y", cv = 1 / sqrt(100.25))
  fit <- n_alloc_joint(
    frame,
    measures,
    targets = targets,
    objective = "y",
    budget = 102,
    fpc = "none"
  )
  grid <- data.frame(budget = c(100, 100.5, 101))
  expect_warning(
    expect_warning(
      g <- predict(fit, grid, solution = c("integer", "continuous")),
      "budget = 100 is infeasible"
    ),
    "budget = 100.5 is infeasible in the integer solution: no integer allocation"
  )
  int <- g[g$.solution == "integer", ]
  cont <- g[g$.solution == "continuous", ]
  expect_identical(int$.feasible, c(FALSE, FALSE, TRUE))
  expect_identical(cont$.feasible, c(FALSE, TRUE, TRUE))
  expect_identical(cont$.status, c("infeasible", "optimal", "optimal"))
  expect_equal(cont$.n, c(NA, 100.5, 101), tolerance = 1e-9)
  expect_equal(cont$.cv[2], 1 / sqrt(100.5), tolerance = 1e-9)
  expect_equal(int$.n, c(NA, NA, 101))
  expect_warning(
    only <- predict(fit, grid, solution = "continuous"),
    "budget = 100 is infeasible"
  )
  expect_identical(only$.feasible, c(FALSE, TRUE, TRUE))
})

test_that("an invalid scenario of a joint prediction has unknown feasibility", {
  frame <- data.frame(stratum = "A", N = 1000)
  measures <- data.frame(stratum = "A", name = "y", mean = 1, sd = 1)
  fit <- n_alloc_joint(
    frame,
    measures,
    targets = data.frame(name = "y", cv = .1),
    objective = "y",
    budget = 102,
    fpc = "none"
  )
  expect_warning(
    g <- predict(
      fit,
      data.frame(deff = c(1, -1)),
      solution = c("integer", "continuous")
    ),
    "feasibility of deff = -1 is unknown: 'deff' must be positive",
    fixed = TRUE
  )
  expect_identical(g$.status[3:4], c("unknown", "unknown"))
  expect_identical(g$.feasible[3:4], c(NA, NA))
  expect_identical(g$.feasible[1:2], c(TRUE, TRUE))
})

test_that("a two-phase continuous solution infeasible under its bounds is absent", {
  ## At budget 36 the expected pools cost more than the budget while whole
  ## counts fit it; at budget 38 both solutions exist.
  pools <- data.frame(
    share = c(.36, .64),
    mean = c(22, 49),
    sd = c(10, 5),
    unit_cost = .5,
    take_all = c(TRUE, FALSE)
  )
  plan <- function(budget) {
    n_twophase(
      pools,
      phase1_cost = 1.5,
      n_phase1 = 21,
      budget = budget,
      min_n_stratum = c(3, 2),
      max_n_stratum = c(NA, 5)
    )
  }
  tight <- plan(36)
  funded <- plan(38)
  expect_identical(tight$continuous$status, "infeasible")
  expect_identical(funded$continuous$status, "optimal")
  both <- c("integer", "continuous")
  g <- predict(tight, data.frame(budget = c(36, 38)), solution = both)
  cont <- g[g$.solution == "continuous", ]
  expect_identical(cont$.status, c("infeasible", "optimal"))
  expect_true(all(is.na(cont[1, c(".n_phase1", ".n_phase2", ".cost", ".cv")])))
  expect_equal(
    cont$.n_phase2[2],
    funded$continuous$n[["n_phase2"]],
    tolerance = 1e-12
  )
  expect_equal(cont$.cv[2], funded$continuous$cv, tolerance = 1e-12)
  int <- g[g$.solution == "integer", ]
  expect_equal(
    int$.n_phase2,
    c(tight$n[["n_phase2"]], funded$n[["n_phase2"]])
  )
  tab <- as.data.frame(tight, solution = both)
  rows <- tab[tab$.solution == "continuous", ]
  expect_identical(rows$stratum, tab$stratum[tab$.solution == "integer"])
  expect_true(all(is.na(rows$.nu)) && all(is.na(rows$.n_issued)))
  expect_error(
    prec_twophase(tight, solution = "continuous"),
    class = "svyplan_error_no_solution"
  )
  expect_identical(prec_twophase(tight)$params$solution, "integer")
  expect_s3_class(prec_twophase(tight, n_phase1 = 30), "svyplan_prec")
})

test_that("a domain prediction reports the same row alone and in a mixed grid", {
  frame <- data.frame(
    stratum = letters[1:4],
    region = rep(c("a", "b"), each = 2),
    N = 1000 * (1:4),
    sd = c(12, 18, 8, 12),
    mean = c(55, 48, 50, 45)
  )
  fit <- n_alloc(frame, cv = .05, domains = "region")
  alone <- predict(fit, data.frame(cv = .05))
  mixed <- predict(fit, data.frame(cv = c(.05, NA), moe = c(NA, 4)))
  also <- predict(fit, data.frame(resp_rate = 1))
  shared <- setdiff(intersect(names(alone), names(mixed)), c("cv", "moe"))
  expect_identical(mixed[1, shared], alone[, shared])
  direct <- n_alloc(frame, cv = .05, domains = "region")
  for (g in list(alone, also)) {
    expect_equal(g$.cv, direct$cv, tolerance = 0)
    expect_equal(g$.moe, direct$moe, tolerance = 0)
    expect_equal(
      g$.max_domain_cv,
      max(direct$domains$.cv),
      tolerance = 0
    )
    expect_equal(
      g$.max_domain_moe,
      max(direct$domains$.moe),
      tolerance = 0
    )
    expect_equal(
      g$.max_domain_rmoe,
      max(direct$domains$.rmoe),
      tolerance = 0
    )
  }
  expect_lte(alone$.max_domain_cv, .05)
})

## B4. Readers, size-only effective sizes and precision predictions

test_that("plot() of a power fit marks its integer solution", {
  pw <- power_prop(p1 = 0.3, p2 = 0.4)
  pdf(NULL)
  on.exit(dev.off())
  dev.control("enable")
  plot(pw)
  calls <- recordPlot()[[1]]
  nm <- vapply(calls, function(e) e[[2]][[1]]$name %||% "", "")
  marked <- calls[[max(which(nm == "C_plotXY"))]][[2]][[2]]
  expect_identical(marked$x, pw$n)
  expect_equal(marked$y, pw$power, tolerance = 1e-12)
})

test_that("format() of a panel gives the integer recruitment", {
  plan <- n_panel(n_prop(p = 0.3, moe = 0.03), retention = c(0.9, 0.9))
  expect_identical(
    format(plan),
    sprintf("svyplan_panel [fixed, 3 waves, recruit %d]", as.integer(plan))
  )
  expect_gt(plan$n_issued, plan$continuous$n_issued)
})

test_that("a size-only allocation gives the effective size of the solution asked for", {
  ## Kish: deff = sum(m) sum(W^2 / m) over the responding takes m.
  sizes <- data.frame(
    stratum = c("a", "b"),
    N = c(1000, 3000),
    resp_rate = c(0.4, 0.9)
  )
  x <- n_alloc(sizes, n = 10.4, alloc = "proportional")
  kish <- function(n_h) {
    m <- n_h * c(0.4, 0.9)
    sum(m) / (sum(m) * sum(c(0.25, 0.75)^2 / m))
  }
  expect_equal(effective_n(x), kish(c(4, 6)), tolerance = 1e-12)
  expect_equal(
    effective_n(x, solution = "continuous"),
    kish(10.4 * c(0.25, 0.75)),
    tolerance = 1e-12
  )
})

test_that("predict() of a precision result dots its computed columns", {
  res <- predict(prec_prop(p = 0.3, n = 400), data.frame(n = c(300, 500)))
  expect_identical(names(res), c("n", ".se", ".moe", ".cv", ".rmoe"))
  expect_equal(res$.se, sqrt(0.3 * 0.7 / c(300, 500)), tolerance = 1e-12)
  solved <- predict(prec_prop(n = 400, cv = 0.1), data.frame(cv = 0.2))
  expect_identical(
    names(solved),
    c("cv", ".p", ".se", ".moe", ".cv_achieved", ".rmoe")
  )
  ## cv = sqrt((1 - p) / (n p)) solved for p
  expect_equal(solved$.p, 1 / (1 + 400 * 0.2^2), tolerance = 1e-12)
  fr <- data.frame(stratum = c("a", "b"), N = c(1000, 3000), sd = c(5, 9))
  a <- predict(prec_alloc(fr, n = c(50, 80)), data.frame(deff = c(1, 1.5)))
  expect_identical(
    names(a),
    c("deff", ".n", ".se", ".moe", ".cv", ".rmoe", ".cost")
  )
  W <- c(0.25, 0.75)
  se <- sqrt(sum(W^2 * (1 - c(50, 80) / c(1000, 3000)) * c(25, 81) / c(50, 80)))
  expect_equal(a$.se, se * sqrt(c(1, 1.5)), tolerance = 1e-12)
})

test_that("prec_multi() of a fit reports a given size before the solution", {
  m <- n_multi(data.frame(
    name = c("a", "b"),
    p = c(0.3, 0.2),
    moe = c(0.05, 0.04)
  ))
  expect_error(
    prec_multi(m, n = 500, solution = "continuous"),
    "unused argument: 'n'"
  )
})

## C1. Recheck of the solution API

test_that("predict() of a register assessment holds the assessed design", {
  skip_on_cran()
  psu <- data.frame(
    stratum = rep(c("A", "B"), each = 20),
    psu_id = sprintf("P%02d", 1:40),
    N = c(c(900, 880, 850, 820, rep(500, 16)), c(950, 900, rep(400, 18)))
  )
  frame <- data.frame(
    stratum = c("A", "B"),
    N = c(sum(psu$N[1:20]), sum(psu$N[21:40])),
    take_2 = 10,
    cost_1 = c(400, 500),
    cost_2 = 20
  )
  measures <- data.frame(
    stratum = rep(c("A", "B"), 2),
    name = rep(c("y1", "y2"), each = 2),
    p = c(0.4, 0.5, NA, NA),
    mean = c(NA, NA, 50, 40),
    sd = c(NA, NA, 15, 12),
    icc_1 = c(0.05, 0.06, 0.04, 0.08)
  )
  targets <- data.frame(name = c("y1", "y2"), cv = c(0.055, 0.045))
  for (zones in list(2, NULL)) {
    fit <- n_alloc_joint(
      frame,
      measures,
      targets = targets,
      psu = psu,
      n_psu_per_zone = zones
    )
    for (s in c("integer", "continuous")) {
      info <- paste(format(zones), s)
      g <- predict(
        prec_alloc_joint(fit, solution = s),
        data.frame(resp_rate = c(1, 0.97, 0.9))
      )
      ## The rate does not move the cost of the assessed design.
      v <- if (s == "integer") fit else fit$continuous
      expect_equal(g$.cost, rep(v$cost, 3), tolerance = 1e-9, info = info)
      ## At the fit's own rate the fit's worst ratio holds.
      expect_equal(
        g$.max_ratio[1],
        max(v$constraints$.ratio),
        tolerance = 1e-8,
        info = info
      )
      for (i in 2:3) {
        r <- c(1, 0.97, 0.9)[i]
        direct <- prec_alloc_joint(fit, solution = s, resp_rate = r)
        expect_equal(
          g$.max_ratio[i],
          max(direct$detail$.ratio),
          tolerance = 1e-10,
          info = info
        )
        expect_identical(g$.n_fail[i], sum(!direct$detail$.pass), info = info)
      }
      expect_false(g$.feasible[2], info = info)
    }
  }
})

test_that("a continuous-only prediction gives the rows of a combined one", {
  pools <- data.frame(
    share = c(.36, .64),
    mean = c(22, 49),
    sd = c(10, 5),
    unit_cost = .5,
    take_all = c(TRUE, FALSE)
  )
  two <- n_twophase(
    pools,
    phase1_cost = 1.5,
    n_phase1 = 21,
    budget = 36,
    min_n_stratum = c(3, 2),
    max_n_stratum = c(NA, 5)
  )
  expect_identical(two$continuous$status, "infeasible")
  for (budgets in list(36, c(36, 38))) {
    grid <- data.frame(budget = budgets)
    both <- predict(two, grid, solution = c("integer", "continuous"))
    expect_no_warning(only <- predict(two, grid, solution = "continuous"))
    kept <- both[both$.solution == "continuous", ]
    rownames(kept) <- NULL
    expect_identical(only, kept)
    expect_identical(only$.status[1], "infeasible")
  }
  ## The absent solution is missing and the coercions read the integer one.
  expect_true(all(is.na(two$continuous$n)))
  expect_identical(as.double(two), two$n)
  d <- summary(two)$detail
  expect_true(all(is.na(d$nu_continuous) & is.na(d$n_continuous)))
  expect_identical(d$n_integer, two$detail$.n_issued)
  funded <- n_twophase(
    pools,
    phase1_cost = 1.5,
    n_phase1 = 21,
    budget = 38,
    min_n_stratum = c(3, 2),
    max_n_stratum = c(NA, 5)
  )
  expect_identical(as.double(funded), funded$n)
  expect_identical(
    summary(funded)$detail$n_continuous,
    funded$continuous$detail$.n_issued
  )
})

test_that("a domain CV that cannot be computed is missing, an infinite one stays", {
  domains <- data.frame(
    stratum = letters[1:4],
    region = rep(c("a", "b"), each = 2),
    N = 1000 * (1:4),
    sd = c(12, 18, 8, 12)
  )
  d <- n_alloc(domains, moe = 4, domains = "region")
  expect_no_warning(
    g <- predict(prec_alloc(d), data.frame(resp_rate = 1))
  )
  expect_identical(g$.max_domain_cv, NA_real_)
  ## A zero mean in domain a gives an infinite CV.
  domains$mean <- c(0, 0, 10, 12)
  z <- n_alloc(domains, moe = 4, domains = "region")
  g <- predict(prec_alloc(z), data.frame(resp_rate = 1))
  expect_identical(g$.max_domain_cv, Inf)
})

test_that("prec_change() of a fit evaluates the integer solution by default", {
  fit <- n_change(var = 100, change = 2, moe = 1, ratio = 2)
  expect_identical(prec_change(fit)$params$n, as.numeric(as.integer(fit)))
  expect_equal(
    prec_change(fit, solution = "continuous")$params$n,
    fit$continuous$n,
    tolerance = 1e-12
  )
})

## C2. Follow-up of the recheck

test_that("the predict() warning states each solution's status in any order", {
  skip_on_cran()
  psu <- data.frame(
    stratum = rep(c("A", "B"), each = 20),
    psu_id = sprintf("P%02d", 1:40),
    N = c(c(900, 880, 850, 820, rep(500, 16)), c(950, 900, rep(400, 18)))
  )
  frame <- data.frame(
    stratum = c("A", "B"),
    N = c(sum(psu$N[1:20]), sum(psu$N[21:40])),
    take_2 = 10,
    cost_1 = c(400, 500),
    cost_2 = 20
  )
  measures <- data.frame(
    stratum = rep(c("A", "B"), 2),
    name = rep(c("y1", "y2"), each = 2),
    p = c(0.4, 0.5, NA, NA),
    mean = c(NA, NA, 50, 40),
    sd = c(NA, NA, 15, 12),
    icc_1 = c(0.05, 0.06, 0.04, 0.08)
  )
  targets <- data.frame(name = c("y1", "y2"), cv = c(0.055, 0.045))
  fit <- n_alloc_joint(
    frame,
    measures,
    targets = targets,
    psu = psu,
    objective = "y1",
    budget = 30000
  )
  ## A whole-unit failure leaves a register's continuous row unknown.
  local_mocked_bindings(n_alloc_joint.default = function(..., budget) {
    if (budget == 30000) {
      return(fit)
    }
    .stop_infeasible("no whole design within the budget", integer = TRUE)
  })
  grid <- data.frame(budget = c(30000, 29000))
  said <- "budget = 29000 is infeasible in the integer solution, and its feasibility in the continuous solution is unknown: no whole design"
  for (sol in list(c("integer", "continuous"), c("continuous", "integer"))) {
    expect_warning(g <- predict(fit, grid, solution = sol), said, fixed = TRUE)
    expect_identical(g$.status[g$.solution == "integer"][2], "infeasible")
    expect_identical(g$.status[g$.solution == "continuous"][2], "unknown")
  }
})

test_that("an absent two-phase solution keeps the stratum bounds", {
  pools <- data.frame(
    share = c(.36, .64),
    mean = c(22, 49),
    sd = c(10, 5),
    unit_cost = .5,
    take_all = c(TRUE, FALSE)
  )
  two <- n_twophase(
    pools,
    phase1_cost = 1.5,
    n_phase1 = 21,
    budget = 36,
    min_n_stratum = c(3, 2),
    max_n_stratum = c(NA, 5)
  )
  tab <- as.data.frame(two, solution = c("integer", "continuous"))
  cont <- tab[tab$.solution == "continuous", ]
  expect_identical(cont$.lower, c(3, 2))
  expect_identical(cont$.upper, c(NA, 5))
  expect_true(all(is.na(cont$.n_issued)))
})
