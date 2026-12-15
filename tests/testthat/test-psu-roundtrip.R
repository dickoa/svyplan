test_that("the integer sizes as n reproduce the integer solution on every route", {
  z <- .psu_fixture(4)
  fits <- list(
    register = suppressWarnings(n_alloc_joint(
      z$frame,
      z$measures,
      targets = z$targets,
      psu = z$psu
    )),
    element = n_alloc_joint(
      data.frame(stratum = c("A", "B"), N = c(5000, 8000)),
      data.frame(stratum = c("A", "B"), name = "y", mean = 50, sd = c(10, 12)),
      targets = data.frame(name = "y", cv = 0.05)
    ),
    cluster = .quiet_lonely_psu(n_alloc_joint(
      data.frame(
        stratum = c("A", "B"),
        N = c(5000, 8000),
        N_1 = c(250, 400),
        cost_1 = 100,
        cost_2 = 10,
        take_2 = 10
      ),
      data.frame(
        stratum = c("A", "B"),
        name = "y",
        mean = 50,
        sd = c(10, 12),
        icc_1 = 0.1
      ),
      targets = data.frame(name = "y", cv = 0.05)
    ))
  )
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    got <- suppressWarnings(prec_alloc_joint(fit, n = fit$integer$detail$.n))
    expect_equal(
      got$detail$.achieved,
      fit$integer$constraints$.achieved,
      tolerance = 1e-12,
      info = nm
    )
    expect_equal(got$params$achieved$cost, fit$integer$cost, info = nm)
  }
  reg <- fits$register
  moved <- suppressWarnings(prec_alloc_joint(
    reg,
    n = reg$integer$detail$.n + 1
  ))
  expect_false(isTRUE(all.equal(
    moved$detail$.achieved,
    reg$integer$constraints$.achieved
  )))
})
