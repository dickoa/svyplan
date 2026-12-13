test_that("n = n_int reproduces the stored field design on every route", {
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
    got <- suppressWarnings(prec_alloc_joint(fit, n = fit$detail$n_int))
    expect_equal(
      got$detail$.achieved,
      fit$operational$constraints$.achieved,
      tolerance = 1e-12,
      info = nm
    )
    expect_equal(got$params$achieved$cost, fit$operational$cost, info = nm)
  }
  reg <- fits$register
  moved <- suppressWarnings(prec_alloc_joint(reg, n = reg$detail$n_int + 1))
  expect_false(isTRUE(all.equal(
    moved$detail$.achieved,
    reg$operational$constraints$.achieved
  )))
})
