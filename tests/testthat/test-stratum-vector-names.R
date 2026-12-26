## Stratum vectors given by name, and profile defaults beside frame columns

## N1. A named stratum vector matches frame$stratum
## Oracle: metamorphic. The same values named in any order, given in frame
## row order without names, or as a frame column give one allocation.

test_that("a named stratum vector matches frame$stratum in any order", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 30)
  )
  ref <- n_alloc(fr, n = 90, alloc = "optimal", unit_cost = c(1, 4, 16))
  swapped <- n_alloc(
    fr,
    n = 90,
    alloc = "optimal",
    unit_cost = c(C = 16, A = 1, B = 4)
  )
  expect_equal(swapped$continuous$detail$.n, ref$continuous$detail$.n)
  expect_equal(
    n_alloc(fr, n = 90, deff = c(C = 3, A = 1, B = 2))$continuous$detail$.n,
    n_alloc(fr, n = 90, deff = c(1, 2, 3))$continuous$detail$.n
  )
  expect_equal(
    n_alloc(
      fr,
      n = 90,
      resp_rate = c(B = 0.7, C = 0.6, A = 0.8)
    )$continuous$detail$.n,
    n_alloc(
      transform(fr, resp_rate = c(0.8, 0.7, 0.6)),
      n = 90
    )$continuous$detail$.n
  )
  expect_equal(
    prec_alloc(fr, n = c(30, 30, 30), deff = c(B = 2, C = 3, A = 1))$cv,
    prec_alloc(fr, n = c(30, 30, 30), deff = c(1, 2, 3))$cv
  )
})

test_that("a joint unit_cost and free-take bound match frame$stratum", {
  fr <- data.frame(stratum = c("A", "B"), N = c(500, 800))
  ms <- data.frame(
    stratum = c("A", "B"),
    name = "y",
    mean = c(10, 12),
    sd = c(2, 3)
  )
  tg <- data.frame(name = "y", cv = 0.05)
  expect_equal(
    n_alloc_joint(
      fr,
      ms,
      targets = tg,
      unit_cost = c(B = 3, A = 1)
    )$continuous$detail$.n,
    n_alloc_joint(
      fr,
      ms,
      targets = tg,
      unit_cost = c(1, 3)
    )$continuous$detail$.n
  )
  cl <- data.frame(
    stratum = c("A", "B"),
    N = c(18, 24),
    N_1 = c(6, 6),
    cost_1 = c(12, 8),
    cost_2 = c(2, 3)
  )
  cm <- data.frame(
    stratum = c("A", "B"),
    name = "inc",
    mean = c(100, 120),
    sd = c(25, 30),
    icc_1 = c(0.04, 0.42)
  )
  free <- function(take_2_max) {
    .quiet_lonely_psu(n_alloc_joint(
      cl,
      cm,
      targets = data.frame(name = "inc", cv = 0.1),
      take_2_min = 1,
      take_2_max = take_2_max
    ))$continuous$detail
  }
  expect_equal(free(c(B = 4, A = 3)), free(c(3, 4)))
})

## N2. A name the frame lacks, a partial set or a named scalar is refused
## Oracle: specification (decision of a named length-1 value).

test_that("a named stratum vector must name every stratum once", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 30)
  )
  hint <- "must match every frame stratum exactly.*unname"
  expect_error(n_alloc(fr, n = 90, deff = c(A = 1, B = 1, Z = 3)), hint)
  expect_error(n_alloc(fr, n = 90, deff = c(A = 2)), hint)
  expect_error(n_alloc(fr, n = 90, resp_rate = c(A = 0.8, B = 0.7)), hint)
  expect_error(
    n_alloc(fr, n = 90, alloc = "optimal", unit_cost = c(A = 1)),
    hint
  )
  one <- fr[1, ]
  expect_equal(
    n_alloc(one, n = 10, deff = c(A = 2))$continuous$detail$.n,
    n_alloc(one, n = 10, deff = 2)$continuous$detail$.n
  )
})

test_that("a domain floor takes no names", {
  tg <- data.frame(
    name = "y",
    p = 0.3,
    moe = 0.05,
    region = c("North", "South")
  )
  expect_error(
    n_multi(tg, min_n_domain = c(North = 1000)),
    "one floor for every domain and takes no names"
  )
})

## N3. A profile default yields to a frame column
## Oracle: metamorphic. A column the frame carries wins, so the profile
## leaves the call unchanged, and a rate default fills only the NA rows as
## the same scalar given in the call does.

test_that("a frame column takes precedence over a profile default", {
  fr <- data.frame(
    stratum = c("A", "B", "C"),
    N = c(1000, 2000, 3000),
    sd = c(10, 20, 30)
  )
  floor_col <- transform(fr, min_n_stratum = c(100, NA, NA))
  expect_equal(
    n_alloc(
      floor_col,
      n = 300,
      plan = svyplan(min_n_stratum = 5)
    )$continuous$detail$.n,
    n_alloc(floor_col, n = 300)$continuous$detail$.n
  )
  cost_col <- transform(fr, unit_cost = c(1, 4, 16))
  expect_equal(
    n_alloc(
      cost_col,
      n = 300,
      alloc = "optimal",
      plan = svyplan(unit_cost = 2)
    )$continuous$detail$.n,
    n_alloc(cost_col, n = 300, alloc = "optimal")$continuous$detail$.n
  )
  cols <- list(
    deff = c(1.5, 2, 2.5),
    resp_rate = c(0.8, 0.7, 0.6),
    eligibility_rate = c(0.9, 0.8, 0.7)
  )
  for (k in names(cols)) {
    full <- fr
    full[[k]] <- cols[[k]]
    pl <- do.call(svyplan, stats::setNames(list(0.5), k))
    expect_equal(
      n_alloc(full, n = 300, plan = pl)$continuous$detail$.n,
      n_alloc(full, n = 300)$continuous$detail$.n
    )
    expect_equal(
      prec_alloc(full, n = c(100, 100, 100), plan = pl)$cv,
      prec_alloc(full, n = c(100, 100, 100))$cv
    )
    gaps <- full
    gaps[[k]][2] <- NA
    expect_equal(
      n_alloc(gaps, n = 300, plan = pl)$continuous$detail$.n,
      do.call(
        n_alloc,
        c(list(gaps, n = 300), stats::setNames(list(0.5), k))
      )$continuous$detail$.n
    )
  }
})

test_that("a joint measures column takes precedence over a profile default", {
  fr <- data.frame(stratum = c("A", "B"), N = c(500, 800))
  ms <- data.frame(
    stratum = c("A", "B"),
    name = "y",
    mean = c(10, 12),
    sd = c(2, 3),
    deff = c(1.5, 2)
  )
  tg <- data.frame(name = "y", cv = 0.05)
  expect_equal(
    n_alloc_joint(
      fr,
      ms,
      targets = tg,
      plan = svyplan(deff = 3)
    )$continuous$detail$.n,
    n_alloc_joint(fr, ms, targets = tg)$continuous$detail$.n
  )
})

## N4. A profile default is unused beside its alternative in the call
## Oracle: metamorphic, the call without the profile.

test_that("a profile default yields to its alternative in the call", {
  expect_equal(
    n_pooled(
      var = 4,
      occasions = 3,
      cv = 0.05,
      mean = 10,
      overlap = 0.5,
      cor_decay = 0.8,
      plan = svyplan(overlap_cor = 0.9)
    )$continuous$n,
    n_pooled(
      var = 4,
      occasions = 3,
      cv = 0.05,
      mean = 10,
      overlap = 0.5,
      cor_decay = 0.8
    )$continuous$n
  )
  pl <- svyplan(ratio = 2)
  expect_equal(
    power_prop(
      p1 = 0.3,
      p2 = 0.4,
      n = c(100, 200),
      power = NULL,
      plan = pl
    )$power,
    power_prop(p1 = 0.3, p2 = 0.4, n = c(100, 200), power = NULL)$power
  )
  expect_equal(
    power_mean(
      effect = 1,
      var = 4,
      n = c(100, 200),
      power = NULL,
      plan = pl
    )$power,
    power_mean(effect = 1, var = 4, n = c(100, 200), power = NULL)$power
  )
})
