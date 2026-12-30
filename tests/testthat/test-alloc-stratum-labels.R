## Stratum names in the errors and warnings of n_alloc() and prec_alloc()
##
## Contract: when a stratum name repeats across domains, a message gives
## "domain/stratum". A message that already names the domain, and a frame
## whose names are unique, give the stratum name alone.

labels_frame <- function(...) {
  x <- data.frame(
    province = rep(c("North", "South"), each = 2),
    stratum = rep(c("Urban", "Rural"), 2),
    N = c(2000, 3000, 1800, 3200),
    sd = c(12, 18, 10, 16),
    mean = 50
  )
  new <- list(...)
  x[names(new)] <- new
  x
}

labels_cluster <- function(...) {
  labels_frame(N_1 = c(80, 120, 75, 130), take_2 = 20, icc_1 = 0.05, ...)
}

message_of <- function(expr) {
  tryCatch(
    {
      expr
      "no condition"
    },
    condition = conditionMessage
  )
}

test_that("a repeated stratum name is given with its domain", {
  third <- c(FALSE, FALSE, TRUE, FALSE)
  run <- function(frame, n = 100, ...) {
    message_of(n_alloc(frame, domains = "province", n = n, ...))
  }
  cases <- list(
    "lower bounds exceed stratum population" = run(
      labels_frame(N = c(2000, 3000, 10, 3200)),
      min_n_stratum = rep(20, 4)
    ),
    "'max_n_stratum' caps 'take_all'" = run(
      labels_frame(take_all = third),
      n = 3000,
      max_n_stratum = 1000
    ),
    "'min_n_stratum' exceeds population" = run(
      labels_frame(take_all = third),
      n = 3000,
      min_n_stratum = rep(1900, 4)
    ),
    "'min_weight' caps 'take_all'" = run(
      labels_frame(take_all = third, min_weight = 5),
      n = 2200
    ),
    "'min_weight' exceeds 'max_weight'" = run(
      labels_frame(max_weight = c(50, 50, 5, 50), min_weight = 10)
    ),
    "no whole number of steps" = run(
      labels_frame(n_step = c(1, 1, 50, 1)),
      min_n_stratum = 5,
      max_n_stratum = 40
    ),
    "units per parent unit" = run(
      labels_frame(
        N_1 = c(80, 120, 75, 130),
        take_2 = c(20, 20, 30, 20),
        icc_1 = 0.05
      )
    ),
    "'n' exceeds the population bound" = message_of(
      prec_alloc(labels_frame(), n = c(10, 10, 1900, 10), domains = "province")
    ),
    "requires more PSUs than 'N_1'" = message_of(
      prec_alloc(
        labels_cluster(),
        n = c(100, 100, 1700, 100),
        domains = "province"
      )
    )
  )
  for (about in names(cases)) {
    expect_match(cases[[about]], about, fixed = TRUE)
    expect_match(cases[[about]], "South/Urban", fixed = TRUE, info = about)
    expect_no_match(cases[[about]], "North|Rural", info = about)
  }
})

test_that("no integer size in the bounds names the domain", {
  expect_error(
    n_alloc(
      labels_frame(),
      domains = "province",
      n = 100,
      min_n_stratum = c(NA, NA, NA, 20.2),
      max_n_stratum = c(NA, NA, NA, 20.8)
    ),
    "bounds for stratum: South/Rural$"
  )
})

test_that("the single-PSU warning names the domain of each stratum", {
  expect_warning(
    n_alloc(labels_cluster(), domains = "province", n = 100),
    "^strata 'North/Urban', 'South/Urban', 'South/Rural' each have",
    class = "svyplan_warning_lonely_psu"
  )
})

test_that("several domain columns are joined in the order of 'domains'", {
  fr <- labels_frame(N = c(2000, 3000, 10, 3200), zone = c("a", "a", "b", "b"))
  expect_error(
    n_alloc(
      fr,
      domains = c("zone", "province"),
      n = 100,
      min_n_stratum = rep(20, 4)
    ),
    "for stratum: b/South/Urban$"
  )
})

test_that("a message that names the domain gives the stratum name alone", {
  fr <- labels_cluster()
  fr$N_1 <- c(3, 4, 3, 4)
  text <- message_of(n_alloc(
    fr,
    domains = "province",
    cv = 0.001,
    fpc = "unit"
  ))
  expect_match(text, "unattainable in domain 'North'", fixed = TRUE)
  ## Only the strata of that domain can raise its ceiling.
  listed <- sub(" rather than.*", "", sub(".*PSU universe in ", "", text))
  expect_identical(gsub("[^A-Za-z,]", "", listed), "Urban,Rural")
})

test_that("unique stratum names stay as they are", {
  fr <- labels_frame(
    N = c(2000, 3000, 10, 3200),
    stratum = c("A", "B", "C", "D")
  )
  expect_error(
    n_alloc(fr, domains = "province", n = 100, min_n_stratum = rep(20, 4)),
    "for stratum: C$"
  )
  fr$stratum <- NULL
  expect_error(
    n_alloc(fr, domains = "province", n = 100, min_n_stratum = rep(20, 4)),
    "for stratum: 3$"
  )
})
