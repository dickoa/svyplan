test_that("joint constrained allocation has stable public result semantics", {
  z <- .bethel_fixture()
  fit <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    min_n_stratum = 2
  )

  expect_s3_class(fit, "svyplan_alloc_joint")
  expect_s3_class(fit, "svyplan_alloc")
  expect_identical(fit$type, "alloc_joint")
  expect_identical(fit$method, "bethel")
  expect_true(all(is.na(c(fit$se, fit$moe, fit$cv))))
  expect_true(all(
    c(".n", ".lower", ".upper") %in% names(fit$continuous$detail)
  ))
  expect_true(all(c(".n", ".lower", ".upper") %in% names(fit$detail)))
  expect_true(all(fit$continuous$constraints$.pass))
  expect_true(all(fit$constraints$.pass))
  expect_true(all(fit$detail$.n == floor(fit$detail$.n)))
  expect_true(all(
    fit$detail$.n >= ceiling(fit$continuous$detail$.lower - 1e-9)
  ))
  expect_true(all(fit$detail$.n <= floor(fit$continuous$detail$.upper + 1e-9)))
  expect_identical(fit$optimization$classification, "optimal")
  expect_equal(as.integer(fit), fit$n)
  expect_equal(as.double(fit), fit$n)
  tab <- as.data.frame(fit, solution = "continuous")
  expect_identical(unique(tab$.solution), "continuous")
  expect_equal(tab[names(fit$continuous$detail)], fit$continuous$detail)
  tab <- as.data.frame(fit)
  expect_identical(unique(tab$.solution), "integer")
  expect_equal(tab[names(fit$detail)], fit$detail)
})

test_that("joint constrained allocation dispatch is strict", {
  z <- .bethel_fixture()
  expect_error(
    n_alloc_joint(z$frame, measures = z$measures),
    "supplied together"
  )
  expect_error(
    n_alloc_joint(z$frame, measures = z$measures, targets = z$targets, n = 100),
    "belongs to n_alloc\\(\\)"
  )
  expect_error(
    n_alloc_joint(
      z$frame,
      measures = z$measures,
      targets = z$targets,
      domains = "region"
    ),
    "belongs to n_alloc\\(\\)"
  )
  expect_error(
    n_alloc_joint(
      z$frame,
      measures = z$measures,
      targets = z$targets,
      alloc = "neyman"
    ),
    "belongs to n_alloc\\(\\)"
  )
  expect_error(
    n_alloc_joint(
      z$frame,
      measures = z$measures,
      targets = z$targets,
      alloc_q = 0.3
    ),
    "belongs to n_alloc\\(\\)"
  )
})

test_that("joint allocation honors plan defaults without exposing a method", {
  z <- .bethel_fixture()
  direct <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    deff = 1.5,
    resp_rate = 0.8,
    min_n_stratum = 3
  )
  planned <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    plan = svyplan(deff = 1.5, resp_rate = 0.8, min_n_stratum = 3)
  )
  expect_equal(planned$continuous$detail$.n, direct$continuous$detail$.n)
})

test_that("joint allocation print and predict methods are deliberate", {
  z <- .bethel_fixture()
  fit <- n_alloc_joint(z$frame, measures = z$measures, targets = z$targets)
  output <- capture.output(print(fit))
  expect_match(output[1L], "^Joint allocation \\(Bethel, ")
  expect_identical(
    grep("continuous", output, value = TRUE),
    "Binding in the continuous solve"
  )
  expect_true(any(grepl("^  n +[0-9]+$", output)))
  expect_error(
    predict(fit, data.frame(cv = 0.1)),
    "unknown parameter"
  )
})

test_that("incomplete generalized multistage contracts are an error", {
  z <- .bethel_fixture()
  z$frame$take_2 <- 10
  expect_error(
    n_alloc_joint(z$frame, measures = z$measures, targets = z$targets),
    "fixed-take 2-stage.*must contain"
  )
})

test_that("adopted allocations report planning-bound violations", {
  z <- .bethel_fixture()
  fit <- n_alloc_joint(
    z$frame,
    measures = z$measures,
    targets = z$targets,
    min_n_stratum = 20
  )
  assessed <- prec_alloc_joint(
    fit,
    n = stats::setNames(rep(5, nrow(z$frame)), z$frame$stratum)
  )

  expect_true(any(!assessed$bounds$.pass))
  expect_true(all(assessed$bounds$.lower_violation))
  expect_true(any(grepl(
    "  bounds   4 violated",
    capture.output(print(assessed)),
    fixed = TRUE
  )))
})

## Degrees of freedom in the joint allocation

test_that("an all-cv Bethel problem is bit-identical with and without df", {
  frame <- data.frame(
    stratum = c("a", "b", "c"),
    N = c(4000, 9000, 2500),
    unit_cost = c(12, 9, 15)
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 2),
    name = rep(c("y1", "y2"), each = 3),
    mean = c(0.30, 0.22, 0.41, 55, 62, 48),
    sd = c(0.46, 0.41, 0.49, 20, 24, 18)
  )
  targets <- data.frame(
    name = c("y1", "y2"),
    domain = ".overall",
    level = NA_character_,
    cv = c(0.05, 0.04)
  )

  plain <- n_alloc_joint(frame, measures = measures, targets = targets)
  with_df <- n_alloc_joint(
    frame,
    measures = measures,
    targets = targets,
    df = 30
  )

  # a cv-metric constraint sets its variance ceiling with no quantile in it,
  # so nothing the solver sees can move
  expect_identical(with_df$continuous$detail$.n, plain$continuous$detail$.n)
  expect_identical(with_df$detail$.n, plain$detail$.n)
  expect_identical(with_df$continuous$n, plain$continuous$n)
  expect_identical(
    with_df$continuous$constraints$.se,
    plain$continuous$constraints$.se
  )
  expect_identical(
    with_df$continuous$constraints$.cv,
    plain$continuous$constraints$.cv
  )
  expect_identical(
    with_df$continuous$constraints$.achieved,
    plain$continuous$constraints$.achieved
  )
  expect_identical(
    with_df$continuous$constraints$.multiplier,
    plain$continuous$constraints$.multiplier
  )
  expect_identical(
    with_df$continuous$constraints$.sensitivity,
    plain$continuous$constraints$.sensitivity
  )

  # only the reported margin of error widens, by exactly the quantile ratio
  ratio <- qt(0.975, 30) / qnorm(0.975)
  expect_equal(
    with_df$continuous$constraints$.moe,
    plain$continuous$constraints$.moe * ratio
  )
  expect_false(identical(
    with_df$continuous$constraints$.moe,
    plain$continuous$constraints$.moe
  ))
})

test_that("a moe-metric constraint reads df in its ceiling and its sensitivity", {
  frame <- data.frame(
    stratum = c("a", "b"),
    N = c(6000, 9000),
    unit_cost = c(10, 10)
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 1),
    name = rep("y1", 2),
    mean = c(0.30, 0.22),
    sd = c(0.46, 0.41)
  )
  targets <- data.frame(
    name = "y1",
    domain = ".overall",
    level = NA_character_,
    moe = 0.03
  )

  plain <- n_alloc_joint(frame, measures = measures, targets = targets)
  with_df <- n_alloc_joint(
    frame,
    measures = measures,
    targets = targets,
    df = 12
  )

  # a t quantile widens the interval, so holding the same moe costs sample
  expect_gt(with_df$continuous$n, plain$continuous$n)
  expect_equal(with_df$continuous$constraints$.achieved, 0.03, tolerance = 1e-6)

  # the ceiling and the sensitivity reported for it read one quantile: the
  # multiplier must still predict the variance the ceiling admits
  q <- qt(0.975, 12)
  expect_equal(
    with_df$continuous$constraints$.sensitivity,
    -2 *
      with_df$continuous$constraints$.multiplier *
      sum(frame$N)^2 *
      0.03 /
      q^2
  )
  expect_false(isTRUE(all.equal(
    with_df$continuous$constraints$.sensitivity,
    plain$continuous$constraints$.sensitivity
  )))
})

test_that("a per-target df column takes precedence over the scalar argument", {
  frame <- data.frame(
    stratum = c("a", "b"),
    N = c(6000, 9000),
    unit_cost = c(10, 10)
  )
  measures <- data.frame(
    stratum = rep(frame$stratum, 2),
    name = rep(c("y1", "y2"), each = 2),
    mean = c(0.30, 0.22, 0.5, 0.4),
    sd = c(0.46, 0.41, 0.5, 0.49)
  )
  targets <- data.frame(
    name = c("y1", "y2"),
    domain = ".overall",
    level = NA_character_,
    moe = c(0.03, 0.04),
    df = c(12, NA)
  )
  res <- n_alloc_joint(frame, measures = measures, targets = targets, df = 40)
  # row 1 keeps its own 12, row 2 takes the scalar 40
  per_row <- n_alloc_joint(
    frame,
    measures = measures,
    targets = transform(targets, df = c(12, 40))
  )
  expect_equal(res$continuous$detail$.n, per_row$continuous$detail$.n)
  expect_equal(
    res$continuous$constraints$.moe,
    per_row$continuous$constraints$.moe
  )
})

## Frame columns in joint allocation

test_that("frame deff and resp_rate are stratum defaults under the measure rows", {
  frame <- data.frame(stratum = c("A", "B"), N = c(5000, 8000))
  measures <- data.frame(stratum = c("A", "B"), name = "y", p = c(0.3, 0.4))
  targets <- data.frame(name = "y", cv = 0.05)
  for (col in c("deff", "resp_rate")) {
    value <- if (col == "deff") 2 else 0.5
    per_frame <- frame
    per_frame[[col]] <- c(value, NA)
    per_row <- measures
    per_row[[col]] <- c(value, NA)
    by_frame <- n_alloc_joint(per_frame, measures = measures, targets = targets)
    by_row <- n_alloc_joint(frame, measures = per_row, targets = targets)
    expect_equal(
      by_frame$continuous$detail$.n,
      by_row$continuous$detail$.n,
      label = col
    )

    # The measure row wins where it is set, the frame fills the rest.
    fill <- if (col == "deff") 3 else 0.9
    other <- frame
    other[[col]] <- fill
    both <- measures
    both[[col]] <- c(value, fill)
    expect_equal(
      n_alloc_joint(
        other,
        measures = per_row,
        targets = targets
      )$continuous$detail$.n,
      n_alloc_joint(
        frame,
        measures = both,
        targets = targets
      )$continuous$detail$.n,
      label = col
    )

    assessed <- prec_alloc_joint(
      per_frame,
      n = c(300, 400),
      measures = measures,
      targets = targets
    )
    expect_equal(
      assessed$cv,
      prec_alloc_joint(
        frame,
        n = c(300, 400),
        measures = per_row,
        targets = targets
      )$cv,
      label = col
    )
  }
})

test_that("a stage design and a register read the frame response rate", {
  frame <- data.frame(
    stratum = "A",
    N = 100000,
    take_2 = 10,
    cost_1 = 100,
    cost_2 = 10
  )
  measures <- data.frame(stratum = "A", name = "y", p = 0.5, icc_1 = 0.05)
  targets <- data.frame(name = "y", cv = 0.08)
  psu <- data.frame(stratum = "A", N = rep(1000, 100))
  scalar <- n_alloc_joint(
    transform(frame, N_1 = 100),
    measures = measures,
    targets = targets,
    resp_rate = 0.5
  )
  column <- n_alloc_joint(
    transform(frame, N_1 = 100, resp_rate = 0.5),
    measures = measures,
    targets = targets
  )
  expect_equal(column$continuous$n, scalar$continuous$n)
  register <- n_alloc_joint(
    transform(frame, resp_rate = 0.5),
    measures = measures,
    targets = targets,
    psu = psu
  )
  argument <- n_alloc_joint(
    frame,
    measures = measures,
    targets = targets,
    psu = psu,
    resp_rate = 0.5
  )
  expect_equal(register$continuous$n, argument$continuous$n, tolerance = 1e-12)
  expect_identical(register$psu, argument$psu)
  register_deff <- n_alloc_joint(
    transform(frame, deff = 1.5),
    measures = measures,
    targets = targets,
    psu = psu
  )
  expect_equal(
    register_deff$continuous$n,
    n_alloc_joint(
      frame,
      measures = measures,
      targets = targets,
      psu = psu,
      deff = 1.5
    )$continuous$n
  )
})

test_that("frame deff and resp_rate are validated where they are read", {
  frame <- data.frame(stratum = c("A", "B"), N = c(5000, 8000))
  measures <- data.frame(stratum = c("A", "B"), name = "y", p = c(0.3, 0.4))
  targets <- data.frame(name = "y", cv = 0.05)
  expect_error(
    n_alloc_joint(
      transform(frame, resp_rate = c(1.5, 1)),
      measures = measures,
      targets = targets
    ),
    "'frame\\$resp_rate' must contain values in \\(0, 1\\] or NA"
  )
  expect_error(
    n_alloc_joint(
      transform(frame, deff = c(0, 1)),
      measures = measures,
      targets = targets
    ),
    "'frame\\$deff' must contain positive finite values or NA"
  )
  # A measure row covering the stratum leaves its frame value unread.
  expect_no_error(
    n_alloc_joint(
      transform(frame, deff = c(0, 1)),
      measures = transform(measures, deff = 1),
      targets = targets
    )
  )
})

test_that("indicator values in frame are an error in joint allocation", {
  frame <- data.frame(stratum = c("A", "B"), N = c(5000, 8000))
  measures <- data.frame(stratum = c("A", "B"), name = "y", p = c(0.3, 0.4))
  targets <- data.frame(name = "y", cv = 0.05)
  for (col in c("p", "mean", "sd", "var")) {
    bad <- frame
    bad[[col]] <- 0.5
    expect_error(
      n_alloc_joint(bad, measures = measures, targets = targets),
      sprintf("Move .%s. from 'frame' to 'measures'", col)
    )
    expect_error(
      prec_alloc_joint(
        bad,
        n = c(300, 400),
        measures = measures,
        targets = targets
      ),
      "reads indicator values from 'measures'"
    )
  }
})

test_that("a lower allocation is optimal only when it passes the public rule", {
  fit <- n_alloc_joint(
    data.frame(stratum = "S1", N = 1e6),
    measures = data.frame(stratum = "S1", name = "y", p = 0.5),
    targets = data.frame(name = "y", cv = 0.0003),
    min_n_stratum = 917431
  )
  expect_identical(fit$optimization$classification, "optimal")
  expect_true(all(fit$continuous$constraints$.pass))
  expect_gt(fit$continuous$detail$.n, 917431)
})

## A frame that is not a data frame

test_that("a joint call with a vector frame names the frame", {
  expect_error(
    n_alloc_joint(
      c(a = 1, b = 2),
      data.frame(
        stratum = c("a", "b"),
        name = "y",
        mean = 1,
        sd = 1,
        resp_rate = 0.8
      ),
      targets = data.frame(name = "y", cv = 0.1),
      resp_rate = 0.5
    ),
    "'frame' must be a non-empty data frame"
  )
})
