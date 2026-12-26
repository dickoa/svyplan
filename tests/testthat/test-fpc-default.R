## One set of corrections and one default in the cluster and allocation functions

quiet <- function(x) suppressWarnings(x)

fpc_frame <- function(...) {
  out <- data.frame(stratum = "a", N = 6000, sd = 1, mean = 1 / sqrt(2))
  out[c("icc_1", "take_2", "cost_1", "cost_2")] <- list(0.05, 10, 300, 20)
  out[names(list(...))] <- list(...)
  out
}

test_that("the default is by stage when the frame counts every stage", {
  used <- function(frame, ...) quiet(n_alloc(frame, cv = 0.05, ...))$params$fpc
  assessed <- function(frame) quiet(prec_alloc(frame, n = 400))$params$fpc
  counted <- fpc_frame(N_1 = 120)
  elements <- counted[c("stratum", "N", "sd", "mean")]
  expect_identical(used(counted), "stage")
  expect_identical(assessed(counted), "stage")
  expect_identical(used(fpc_frame()), "unit")
  expect_identical(assessed(fpc_frame()), "unit")
  expect_identical(used(elements), "unit")
  expect_identical(used(counted, fpc = "none"), "none")

  three <- fpc_frame(N_1 = 120, icc_2 = 0.1, take_3 = 2, cost_3 = 5)
  expect_identical(used(three), "unit")
  expect_identical(used(transform(three, N_2 = 1500)), "stage")
})

test_that("the default of a joint allocation reads the counts of its frame", {
  strata <- fpc_frame()[c("stratum", "N", "take_2", "cost_1", "cost_2")]
  measures <- data.frame(stratum = "a", name = "y", p = 0.3, icc_1 = 0.05)
  targets <- data.frame(name = "y", cv = 0.1)
  plan <- function(frame, ...) {
    quiet(n_alloc_joint(frame, measures = measures, targets = targets, ...))
  }
  counted <- transform(strata, N_1 = 120)
  expect_identical(plan(counted)$params$fpc, "stage")
  expect_equal(plan(counted)$n, plan(counted, fpc = "stage")$n)
  expect_identical(
    quiet(prec_alloc_joint(
      counted,
      n = 400,
      measures = measures,
      targets = targets
    ))$params$fpc,
    "stage"
  )
  register <- data.frame(stratum = "a", psu_id = 1:120, N = 50)
  units <- strata[c("stratum", "N", "take_2")]
  default <- plan(units, psu = register, unit_cost = 1)
  expect_equal(default$n, plan(units, psu = register, fpc = "unit")$n)
  expect_error(plan(units, psu = register, fpc = "stage"), "PSU register")
  expect_error(
    plan(transform(counted, take_2 = 60)),
    "use fpc = \"unit\" when the PSUs drawn are larger"
  )
})

# Rung 2. The variance of a two-stage mean, with the correction of each stage
# or with 1 - n / N, and every whole number of PSUs.
test_that("the cluster and allocation functions give the same plan", {
  cv2 <- function(a, fpc) {
    b <- 10
    if (fpc == "stage") {
      return(2 * (0.05 * (1 - a / 120) + 0.95 * (1 - b / 50) / b) / a)
    }
    f <- if (fpc == "unit") a * b / 6000 else 0
    2 * (0.05 + 0.95 / b) / a * (1 - f)
  }
  least <- function(fpc) which(cv2(1:120, fpc) <= 0.05^2 * (1 + 1e-9))[1]
  counts <- c(
    auto = least("stage"),
    stage = least("stage"),
    unit = least("unit")
  )
  expect_true(counts[["unit"]] > counts[["stage"]])
  for (fpc in names(counts)) {
    alloc <- quiet(n_alloc(fpc_frame(N_1 = 120), cv = 0.05, fpc = fpc))
    cluster <- n_cluster(
      stage_n = c(NA, 10),
      icc = 0.05,
      unit_relvar = 2,
      cv = 0.05,
      N = c(120, 6000),
      fpc = fpc
    )
    expect_equal(cluster$n[[1]], counts[[fpc]], info = fpc)
    expect_equal(alloc$detail$.n_1, counts[[fpc]], info = fpc)
    expect_equal(cluster$cv, alloc$cv, info = fpc)
    expect_equal(prec_cluster(cluster)$cv, cluster$cv)
    expect_equal(n_cluster(prec_cluster(cluster))$n, cluster$n)
  }
})

## The correction of the ultimate units in n_cluster()

test_that("n_cluster() finds the best design under the unit correction", {
  cost2 <- c(150, 12)
  N2 <- c(60, 60 * 25)
  two <- expand.grid(a = 1:60, b = 1:25)
  two$total <- two$a * two$b
  two$cost <- two$a * (cost2[1] + cost2[2] * two$b)
  two$cv2 <- 1.8 *
    (0.08 / two$a + 0.92 / two$total) *
    (1 - two$total / N2[2])

  cost3 <- c(200, 40, 6)
  N3 <- c(15, 15 * 6, 15 * 6 * 8)
  three <- expand.grid(a = 1:15, b = 1:6, c = 1:8)
  three$total <- three$a * three$b * three$c
  three$cost <- three$a * (cost3[1] + three$b * (cost3[2] + cost3[3] * three$c))
  three$cv2 <- 1.8 *
    (0.05 /
      three$a +
      0.8 * 0.2 / (three$a * three$b) +
      0.8 * 0.8 / three$total) *
    (1 - three$total / N3[3])

  designs <- list(
    list(all = two, cost = cost2, N = N2, icc = 0.08, ratio = 1),
    list(
      all = three,
      cost = cost3,
      N = N3,
      icc = c(0.05, 0.2),
      ratio = c(1, 0.8)
    )
  )
  for (x in designs) {
    plan <- function(...) {
      quiet(n_cluster(
        stage_cost = x$cost,
        icc = x$icc,
        var_ratio = x$ratio,
        unit_relvar = 1.8,
        N = x$N,
        fpc = "unit",
        ...
      ))
    }
    for (cv in c(0.06, 0.1, 0.2)) {
      fit <- plan(cv = cv)
      expect_equal(fit$cost, min(x$all$cost[x$all$cv2 <= cv^2 * (1 + 1e-9)]))
      expect_lte(fit$continuous$cost, fit$cost * (1 + 1e-9))
      expect_equal(fit$continuous$cv, cv)
    }
    for (budget in c(3000, 6000)) {
      fit <- plan(budget = budget)
      expect_equal(fit$cv^2, min(x$all$cv2[x$all$cost <= budget]))
      expect_lte(fit$continuous$cv, fit$cv * (1 + 1e-9))
    }
  }
})

test_that("an indicator table has the unit correction by row and by domain", {
  rows <- data.frame(name = c("x", "y"), p = c(0.3, 0.5), icc_1 = c(0.02, 0.1))
  rows$cv <- c(0.08, 0.07)
  N <- c(200, 10000)
  plan <- function(rows, ...) {
    quiet(n_cluster(rows, stage_cost = c(100, 10), fpc = "unit", ...))
  }
  grid <- expand.grid(a = 1:200, b = 1:50)
  cv2 <- function(p, icc) {
    total <- grid$a * grid$b
    (1 - p) / p * (icc / grid$a + (1 - icc) / total) * (1 - total / N[2])
  }
  cost <- grid$a * (100 + 10 * grid$b)
  meets <- cv2(0.3, 0.02) <= 0.08^2 * (1 + 1e-9) &
    cv2(0.5, 0.1) <= 0.07^2 * (1 + 1e-9)
  fit <- plan(rows, N = N)
  expect_equal(fit$cost, min(cost[meets]))
  expect_identical(fit$params$fpc, "unit")
  expect_equal(prec_cluster(fit)$detail$.cv, fit$detail$.cv)
  expect_equal(n_cluster(prec_cluster(fit))$n, fit$n)
  again <- predict(fit, data.frame(target_mult = 1))
  expect_equal(again$.stage_1, fit$n[[1]])

  by_domain <- rbind(
    cbind(rows, area = "A", N_1 = 200, N = 10000),
    cbind(rows, area = "B", N_1 = 40, N = 1600)
  )
  both <- plan(by_domain, domains = "area")
  alone <- plan(rows, N = c(40, 1600))
  expect_equal(both$domains$.cost, c(fit$cost, alone$cost))
  shared <- plan(
    by_domain,
    domains = "area",
    budget = 12000,
    allocation = "joint"
  )
  expect_identical(shared$params$fpc, "unit")
  expect_lte(shared$cost, 12000)
})

test_that("the unit correction requires counts and is printed", {
  sized <- function(...) {
    n_cluster(stage_n = c(NA, 10), icc = 0.05, unit_relvar = 2, cv = 0.05, ...)
  }
  expect_error(sized(fpc = "unit"), "fpc = \"unit\" requires stage population")
  fit <- sized(N = c(120, 6000), fpc = "unit")
  expect_match(capture.output(print(fit)), "fpc = unit", all = FALSE)
  expect_match(capture.output(print(summary(fit))), "fpc +unit", all = FALSE)
  counts <- data.frame(N_1 = c(120, 240), N = c(6000, 12000))
  expect_equal(
    predict(fit, counts)$.stage_1,
    c(fit$n[[1]], sized(N = c(240, 12000), fpc = "unit")$n[[1]])
  )
  forced <- quiet(n_alloc(fpc_frame(N_1 = 120), cv = 0.05, fpc = "unit"))
  expect_match(capture.output(print(forced)), "fpc = unit", all = FALSE)
  plain <- quiet(n_alloc(fpc_frame(), cv = 0.05))
  expect_no_match(capture.output(print(plain)), "fpc")
})
