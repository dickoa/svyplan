## One precision target per domain in n_alloc(cv = c(level = target))
##
## Contract: each domain is allocated as a separate call on its strata with
## its own target. The two routes share code, so the first tests compute the
## sizes by hand and by enumeration (rungs 1 and 2).

targets_frame <- function(...) {
  data.frame(
    province = rep(c("North", "South"), each = 2),
    stratum = rep(c("Urban", "Rural"), 2),
    N = c(2000, 3000, 1800, 3200),
    sd = c(12, 18, 10, 16),
    mean = c(55, 48, 58, 50),
    ...
  )
}

## Neyman sizes of one domain for a variance V of its mean
hand_sizes <- function(fr, V) {
  W <- fr$N / sum(fr$N)
  n <- sum(W * fr$sd)^2 / (V + sum(W * fr$sd^2) / sum(fr$N))
  n * W * fr$sd / sum(W * fr$sd)
}

hand_se <- function(fr, n) {
  W <- fr$N / sum(fr$N)
  sqrt(sum(W^2 * fr$sd^2 * (1 / n - 1 / fr$N)))
}

test_that("each domain has the sizes of its own target", {
  fr <- targets_frame()
  rows <- list(North = 1:2, South = 3:4)
  mu <- vapply(rows, function(i) weighted.mean(fr$mean[i], fr$N[i]), 1)
  q <- qt(0.975, 30)
  cases <- list(
    cv = list(target = c(South = 0.05, North = 0.03), se = mu * c(0.03, 0.05)),
    moe = list(target = c(South = 4, North = 2.5), se = c(2.5, 4) / q),
    rmoe = list(
      target = c(South = 0.1, North = 0.06),
      se = mu * c(0.06, 0.1) / q
    )
  )
  for (metric in names(cases)) {
    case <- cases[[metric]]
    fit <- do.call(
      n_alloc,
      c(
        list(fr, domains = "province", df = 30),
        stats::setNames(list(case$target), metric)
      )
    )
    for (d in 1:2) {
      i <- rows[[d]]
      expect_equal(
        fit$continuous$detail$.n[i],
        hand_sizes(fr[i, ], case$se[[d]]^2),
        tolerance = 1e-6,
        label = metric
      )
      ## The smallest whole total that meets the target, by enumeration
      total <- sum(fit$detail$.n[i])
      best <- function(total) {
        min(vapply(
          seq_len(total - 1),
          function(k) hand_se(fr[i, ], c(k, total - k)),
          1
        ))
      }
      expect_lte(hand_se(fr[i, ], fit$detail$.n[i]), case$se[[d]])
      expect_gt(best(total - 1), case$se[[d]])
    }
    expect_identical(fit$params[[metric]], case$target[c("North", "South")])
    for (x in list(fit, fit$continuous)) {
      expect_identical(x$domains$.target, unname(case$target[2:1]))
      ratio <- x$domains[[paste0(".", metric)]] / x$domains$.target
      expect_true(all(ratio <= 1 + 1e-6), label = metric)
    }
  }
})

test_that("a single target is reported for every domain", {
  fr <- targets_frame()
  fit <- n_alloc(fr, domains = "province", cv = 0.05)
  same <- n_alloc(fr, domains = "province", cv = c(North = 0.05, South = 0.05))
  expect_identical(fit$detail, same$detail)
  expect_identical(fit$domains, same$domains)
  expect_identical(fit$continuous$domains$.target, c(0.05, 0.05))
  expect_false(
    ".target" %in% names(n_alloc(fr, domains = "province", n = 100)$domains)
  )
})

test_that("a domain with NA keeps its lower bounds", {
  fr <- targets_frame()
  target <- c(North = 0.04, South = NA)
  south <- function(...) {
    fit <- n_alloc(fr, domains = "province", cv = target, ...)
    north <- n_alloc(fr[1:2, ], cv = 0.04, ...)
    expect_equal(fit$detail$.n[1:2], north$detail$.n)
    expect_identical(fit$domains$.target, c(0.04, NA))
    fit$detail$.n[3:4]
  }
  expect_equal(south(), c(1, 1))
  expect_equal(south(min_n_stratum = 5), c(5, 5))
  expect_equal(south(alloc = "proportional"), c(1, 1))
  fit <- n_alloc(
    fr,
    domains = "province",
    cv = target,
    min_n_domain = data.frame(domain = "province", level = "South", min_n = 40)
  )
  ## A floored domain keeps the Neyman sizes of its floor, rounded up
  share <- 40 * c(1800 * 10, 3200 * 16) / (1800 * 10 + 3200 * 16)
  expect_equal(fit$continuous$detail$.n[3:4], share)
  expect_equal(fit$detail$.n[3:4], ceiling(share))
  fr$take_all <- c(FALSE, FALSE, TRUE, FALSE)
  fit <- n_alloc(fr, domains = "province", cv = target)
  expect_equal(fit$detail$.n[3:4], c(1800, 1))

  ## A mean of 0 has no cv, and the domain needs none
  fr <- targets_frame()
  fr$N[3:4] <- 2500
  fr$mean[3:4] <- c(-5, 5)
  expect_equal(south(), c(1, 1))
})

test_that("a cluster domain with NA has the cheapest whole design", {
  fr <- targets_frame(N_1 = c(80, 120, 75, 130), icc_1 = 0.05)
  target <- c(North = 0.05, South = NA)
  for (alloc in c("optimal", "neyman", "proportional")) {
    fixed <- suppressWarnings(n_alloc(
      transform(fr, take_2 = 10),
      domains = "province",
      cv = target,
      alloc = alloc
    ))
    expect_equal(fixed$detail$.n_1[3:4], c(1, 1), label = alloc)
    expect_equal(fixed$detail$.n[3:4], c(10, 10), label = alloc)
    expect_lte(fixed$domains$.cv[1], 0.05)
  }
  floored <- suppressWarnings(n_alloc(
    transform(fr, take_2 = 10),
    domains = "province",
    cv = target,
    min_n_stratum = 25
  ))
  expect_equal(floored$detail$.n[3:4], c(30, 30))
})

test_that("the levels and values of the targets are checked", {
  fr <- targets_frame()
  run <- function(cv, ...) n_alloc(fr, cv = cv, domains = "province", ...)
  missing_level <- "'cv' must give a target for every level of 'province'. Missing: .South.\\. NA sets no target"
  ## One value named after a level does not apply to the other domains
  expect_error(run(c(North = 0.03)), missing_level)
  expect_error(run(c(North = 0.03, West = 0.05)), "not in 'province': .West.")
  expect_error(
    run(c(North = 0.03, North = 0.04, South = 0.05)),
    "must name each level of 'province' once. Repeated: .North."
  )
  expect_error(run(c(0.03, 0.05)), "one target per domain named by the levels")
  expect_error(run(c(North = NA, South = NA)), "at least one domain")
  for (bad in c(0, -1, Inf, NaN)) {
    expect_error(
      run(c(North = 0.03, South = bad)),
      "must be positive and finite, or NA"
    )
  }
  expect_error(n_alloc(fr, cv = c(0.03, 0.05)), "one number without 'domains'")
  expect_error(
    n_alloc(
      fr,
      moe = c(North = 2, South = 3),
      domains = c("province", "stratum")
    ),
    "one target per domain in 'moe' requires a single 'domains' column"
  )
  ## Any other name on one value is not read
  expect_equal(run(c(cv = 0.05))$n, run(0.05)$n)
  north <- fr[1:2, ]
  expect_equal(
    n_alloc(north, cv = c(North = 0.03), domains = "province")$n,
    n_alloc(north, cv = 0.03)$n
  )
})

test_that("a target that a census misses names its domain", {
  fr <- targets_frame()
  fr$N <- 100
  expect_error(
    n_alloc(
      fr,
      domains = "province",
      cv = c(North = 0.05, South = 0.001),
      fpc = "none"
    ),
    "unattainable in domain 'South'"
  )
})

## Oracle: a separate call for each domain (rung 5, beside the tests above).

test_that("each domain equals a separate call, errors included", {
  skip_on_cran()
  set.seed(20261230)
  kinds <- c("element", "step", "two", "three", "free")
  rules <- c("neyman", "optimal", "proportional", "power")
  metrics <- c("cv", "moe", "rmoe")
  solved <- failed <- character()
  for (k in 1:120) {
    kind <- kinds[(k - 1) %% 5 + 1]
    rule <- rules[(k - 1) %% 4 + 1]
    metric <- metrics[(k - 1) %% 3 + 1]
    fr <- data.frame(
      dom = c("y", "x", "y", "x", "x"),
      stratum = c("a", "a", "b", "b", "c"),
      N = sample(600:4000, 5),
      sd = sample(5:20, 5),
      mean = sample(40:60, 5)
    )
    if (kind %in% c("element", "step")) {
      fr$unit_cost <- sample(1:4, 5, TRUE)
    } else {
      fr$icc_1 <- 0.05
      fr$N_1 <- round(fr$N / 40)
    }
    if (kind == "step") {
      fr$n_step <- 4
    }
    if (kind %in% c("two", "three")) {
      fr$take_2 <- 10
    }
    if (kind == "three") {
      fr$take_3 <- 2
      fr$icc_2 <- 0.1
    }
    if (kind == "free") {
      fr$cost_1 <- 100
      fr$cost_2 <- 10
    }
    size <- runif(2, 0.02, 0.09) * if (k %% 9 == 0) 0.1 else 1
    if (metric == "moe") {
      size <- size * 100
    }
    target <- c(x = size[1], y = size[2])
    solve <- function(rows, value, ...) {
      args <- list(fr[rows, ], alloc = rule, ...)
      if (kind != "free" && k %% 2 == 0) {
        args$min_n_stratum <- 20
      }
      args[[metric]] <- value
      tryCatch(suppressWarnings(do.call(n_alloc, args)), error = function(e) e)
    }
    all <- solve(1:5, target, domains = "dom")
    each <- lapply(c("x", "y"), function(d) {
      solve(which(fr$dom == d), target[[d]])
    })
    label <- paste(k, kind, rule, metric)
    wrong <- vapply(each, inherits, NA, "error")
    expect_identical(inherits(all, "error"), any(wrong), label = label)
    if (any(wrong)) {
      failed <- c(failed, metric)
      next
    }
    for (d in 1:2) {
      i <- which(fr$dom == c("x", "y")[d])
      one <- each[[d]]
      expect_equal(all$detail$.n[i], one$detail$.n, label = label)
      expect_equal(
        all$continuous$detail$.n[i],
        one$continuous$detail$.n,
        tolerance = 1e-6,
        label = label
      )
      row <- match(c("x", "y")[d], all$domains$dom)
      expect_equal(
        all$domains[[paste0(".", metric)]][row],
        one[[metric]],
        label = label
      )
    }
    solved <- c(solved, paste(kind, rule))
  }
  expect_setequal(solved, outer(kinds, rules, paste))
  expect_gt(length(failed), 0)
})

test_that("a joint allocation has the same total in each domain", {
  fr <- targets_frame()
  target <- c(North = 0.03, South = 0.05)
  fit <- n_alloc(fr, domains = "province", cv = target)
  key <- paste(fr$province, fr$stratum)
  joint <- n_alloc_joint(
    data.frame(stratum = key, province = fr$province, N = fr$N),
    measures = data.frame(stratum = key, name = "y", fr[c("mean", "sd")]),
    targets = data.frame(
      name = "y",
      domain = "province",
      level = names(target),
      cv = target
    )
  )
  expect_equal(
    as.numeric(tapply(joint$detail$.n, fr$province, sum)),
    as.numeric(fit$domains$.n)
  )
})

test_that("predictions keep the targets and report the largest ratio", {
  fr <- targets_frame()
  target <- c(North = 0.03, South = 0.05)
  fit <- n_alloc(fr, domains = "province", cv = target)
  grid <- predict(
    fit,
    data.frame(resp_rate = c(1, 0.7)),
    solution = c("integer", "continuous")
  )
  refits <- lapply(c(1, 0.7), function(r) {
    n_alloc(fr, domains = "province", cv = target, resp_rate = r)
  })
  whole <- grid[grid$.solution == "integer", ]
  for (i in 1:2) {
    x <- refits[[i]]
    expect_equal(whole$.n[i], x$n)
    expect_equal(whole$.cv[i], x$cv)
    expect_equal(whole$.max_domain_cv[i], max(x$domains$.cv))
    expect_equal(whole$.max_ratio[i], max(x$domains$.cv / target))
  }
  expect_equal(
    grid$.max_ratio[grid$.solution == "continuous"],
    c(1, 1),
    tolerance = 1e-6
  )

  ## One target in the grid replaces the targets of the fit
  one <- predict(fit, data.frame(cv = 0.04))
  expect_equal(one$.n, n_alloc(fr, domains = "province", cv = 0.04)$n)
  expect_equal(one$.max_ratio, one$.max_domain_cv / 0.04)
  other <- predict(fit, data.frame(moe = 3))
  expect_equal(other$.max_ratio, other$.max_domain_moe / 3)
  expect_false(".max_ratio" %in% names(predict(fit, data.frame(n = 100))))

  absent <- n_alloc(fr, domains = "province", cv = c(North = 0.03, South = NA))
  expect_equal(
    predict(absent, data.frame(resp_rate = 1))$.max_ratio,
    absent$domains$.cv[1] / 0.03
  )
})

test_that("an assessment accepts one target per domain when it is solved again", {
  fr <- targets_frame()
  target <- c(North = 0.03, South = 0.05)
  fit <- n_alloc(fr, domains = "province", cv = target)
  back <- prec_alloc(fit)
  expect_equal(back$domains$.cv, fit$domains$.cv)
  expect_identical(n_alloc(back, cv = target)$detail$.n, fit$detail$.n)
  expect_equal(n_alloc(back)$n, fit$n)
})

test_that("the print shows the limiting domain and every target", {
  old <- options(width = 80)
  on.exit(options(old))
  fr <- targets_frame()
  fit <- n_alloc(fr, domains = "province", cv = c(South = 0.05, North = 0.03))
  out <- capture.output(print(fit))
  expect_true(all(nchar(out) <= 80))
  ## South has the larger cv, and North is closer to its target
  expect_true(any(grepl(
    "worst domain cv +0.02993 \\(target 0.03 in North\\)",
    out
  )))
  expect_true(any(grepl("^North +103 +0.02993 +0.03$", out)))
  expect_true(any(grepl("^South +28 +0.04933 +0.05$", out)))
  expect_match(
    summary(fit)$question,
    "attaining one cv target per domain",
    fixed = TRUE
  )
  one <- capture.output(print(n_alloc(fr, domains = "province", cv = 0.03)))
  expect_true(any(grepl("(target 0.03)", one, fixed = TRUE)))
  none <- n_alloc(fr, domains = "province", cv = c(South = NA, North = 0.03))
  expect_true(any(grepl("^South +2 +0.2052 *$", capture.output(print(none)))))
})
