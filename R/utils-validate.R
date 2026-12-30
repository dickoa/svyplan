#' Reject arguments that were not consumed from dots
#'
#' Uses the dots metadata primitives so argument promises are not evaluated
#' merely to construct an error message.
#' @keywords internal
#' @noRd
.check_unused_dots <- function(...) {
  n <- ...length()
  if (n == 0L) {
    return(invisible(NULL))
  }
  nms <- ...names() %||% rep("", n)
  if (!all(nzchar(nms))) {
    .stop_unnamed_dots(formals(sys.function(sys.parent())), sum(!nzchar(nms)))
  }
  .stop_unused_dots(nms, seq_len(n))
}

#' Report arguments given by position after the ones matched by position
#' @param fm The formals of the function that received them.
#' @param k The number of unnamed arguments.
#' @keywords internal
#' @noRd
.stop_unnamed_dots <- function(fm, k) {
  position <- match("...", names(fm))
  before <- names(fm)[seq_len(position - 1L)]
  after <- names(fm)[-seq_len(position)]
  shown <- c(moe = "moe = 0.05", cv = "cv = 0.05", power = "power = 0.8")
  shown <- shown[names(shown) %in% after]
  stop(
    sprintf(
      "%d argument%s no name. Give the arguments after '%s' by name%s",
      k,
      if (k == 1L) " has" else "s have",
      before[length(before)],
      if (length(shown) > 0L) paste0(", such as ", shown[[1L]]) else ""
    ),
    call. = FALSE
  )
}

#' `base::match.arg()` with the argument named in its errors
#'
#' It has the name of the base function because the calls are the same and
#' the choices are read from the formals of the caller in the same way.
#' @keywords internal
#' @noRd
match.arg <- function(arg, choices) {
  name <- deparse(substitute(arg))
  if (missing(choices)) {
    frame <- sys.parent()
    choices <- eval(formals(sys.function(frame))[[name]], sys.frame(frame))
  }
  if (is.null(arg)) {
    return(choices[1L])
  }
  if (identical(arg, choices)) {
    return(arg[1L])
  }
  at <- if (is.character(arg) && length(arg) == 1L) {
    pmatch(arg, choices, nomatch = 0L, duplicates.ok = TRUE)
  } else {
    0L
  }
  if (at == 0L) {
    stop(
      sprintf(
        "'%s' must be one of %s",
        name,
        paste0("\"", choices, "\"", collapse = ", ")
      ),
      call. = FALSE
    )
  }
  choices[at]
}

#' Require arguments that have no default
#' @param ... Names of arguments of the calling function.
#' @keywords internal
#' @noRd
.require_args <- function(...) {
  for (nm in c(...)) {
    if (eval.parent(call("missing", as.name(nm)))) {
      stop(sprintf("'%s' is required", nm), call. = FALSE)
    }
  }
}

#' Validate one sample size per stratum
#' @keywords internal
#' @noRd
.check_stratum_sizes <- function(n, H, fn) {
  if (inherits(n, "svyplan_n") || inherits(n, "svyplan_alloc")) {
    stop(
      sprintf(
        "'n' must be the stratum sizes and is a svyplan result. To assess an allocation, give it as the first argument of %s()",
        fn
      ),
      call. = FALSE
    )
  }
  if (!is.numeric(n) || anyNA(n) || any(!is.finite(n)) || length(n) != H) {
    stop(
      sprintf(
        "'n' must have one finite size per stratum, so length %d%s",
        H,
        if (length(n) != H) sprintf(" (it has %d)", length(n)) else ""
      ),
      call. = FALSE
    )
  }
  if (any(n <= 0)) {
    stop("all 'n' elements must be positive", call. = FALSE)
  }
}

#' Report selected unused dots
#' @keywords internal
#' @noRd
.stop_unused_dots <- function(names, positions) {
  if (length(positions) == 0L) {
    return(invisible(NULL))
  }
  if (is.null(names)) {
    names <- rep("", max(positions))
  }
  labels <- ifelse(
    nzchar(names[positions]),
    paste0("'", names[positions], "'"),
    paste0("..", positions)
  )
  stop(
    sprintf(
      "unused argument%s: %s",
      if (length(positions) == 1L) "" else "s",
      paste(labels, collapse = ", ")
    ),
    call. = FALSE
  )
}

#' Validate and return a whole-number count
#' @keywords internal
#' @noRd
check_count <- function(x, name, minimum = 1L) {
  valid <- is.numeric(x) &&
    length(x) == 1L &&
    !is.na(x) &&
    is.finite(x) &&
    x == floor(x) &&
    x >= minimum &&
    x <= .Machine$integer.max
  if (!valid) {
    stop(
      sprintf("'%s' must be an integer >= %d", name, minimum),
      call. = FALSE
    )
  }
  as.integer(x)
}

#' Check that a value is a positive scalar
#' @keywords internal
#' @noRd
check_scalar <- function(x, name, positive = TRUE) {
  if (!is.numeric(x) || length(x) != 1L) {
    stop(sprintf("'%s' must be a numeric scalar", name), call. = FALSE)
  }
  if (anyNA(x)) {
    stop(sprintf("'%s' must not be NA", name), call. = FALSE)
  }
  if (is.infinite(x)) {
    stop(sprintf("'%s' must be finite", name), call. = FALSE)
  }
  if (positive && x <= 0) {
    stop(sprintf("'%s' must be positive", name), call. = FALSE)
  }
  invisible(TRUE)
}

#' Aggregate mean of a stratified frame, with a zero that survives rounding
#'
#' A total below the scale of the terms that formed it is returned as an exact
#' zero, as cancellation leaves platform-dependent noise.
#' @keywords internal
#' @noRd
.aggregate_mean <- function(share, mean) {
  ybar <- sum(share * mean)
  if (abs(ybar) <= sqrt(.Machine$double.eps) * sum(share * abs(mean))) {
    return(0)
  }
  ybar
}

#' Check a population mean used as the denominator of a CV
#'
#' A negative mean is accepted, since a CV is `SE / abs(mu)`, and only zero is
#' rejected.
#' @keywords internal
#' @noRd
check_mu <- function(mu, name = "mean", zero_ok = FALSE) {
  if (!is.numeric(mu) || length(mu) != 1L) {
    stop(sprintf("'%s' must be a numeric scalar", name), call. = FALSE)
  }
  if (anyNA(mu)) {
    stop(sprintf("'%s' must not be NA", name), call. = FALSE)
  }
  if (!is.finite(mu)) {
    stop(sprintf("'%s' must be finite", name), call. = FALSE)
  }
  if (mu == 0 && !zero_ok) {
    stop(
      sprintf(
        "'%s' must not be zero: a coefficient of variation has no scale there",
        name
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Check that a value is in (0, 1)
#' @keywords internal
#' @noRd
check_proportion <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L) {
    stop(sprintf("'%s' must be a numeric scalar", name), call. = FALSE)
  }
  if (anyNA(x) || x <= 0 || x >= 1) {
    stop(sprintf("'%s' must be in (0, 1)", name), call. = FALSE)
  }
  invisible(TRUE)
}

#' Default `var_ratio_2` implied by the three-stage variance decomposition
#'
#' Defaulting `var_ratio_2` to 1 asserts that the within-PSU variance is the
#' whole variance, contradicting any positive `icc_1`.
#' @keywords internal
#' @noRd
.var_ratio_ssu_default <- function(var_ratio_psu, icc_psu) {
  value <- var_ratio_psu * (1 - icc_psu)
  if (any(!is.finite(value)) || any(value <= 0)) {
    stop(
      "'icc_1' of 1 leaves no within-PSU variance, so a three-stage design is not identified. Supply 'var_ratio_2' explicitly or plan two stages",
      call. = FALSE
    )
  }
  value
}

#' Expand a three-stage `var_ratio` to the (var_ratio_1, var_ratio_2) pair
#'
#' A scalar `var_ratio` supplies `var_ratio_1` only, and `var_ratio_2`
#' then follows from the decomposition. A length-2 `var_ratio` is taken as
#' supplied and checked for consistency.
#' @keywords internal
#' @noRd
.stage_k_pair <- function(var_ratio, icc) {
  if (length(var_ratio) == 1L) {
    return(c(var_ratio, .var_ratio_ssu_default(var_ratio, icc[1L])))
  }
  rep_len(var_ratio, 2L)
}

#' Check that exactly one of moe/cv/rmoe is specified
#'
#' `rmoe` is the margin of error relative to the estimand, so it competes
#' with both of the others: it fixes the same interval half-width `moe`
#' does, and it states it in the relative units `cv` uses.
#' @keywords internal
#' @noRd
check_precision <- function(moe, cv, rmoe = NULL) {
  has_moe <- !is.null(moe)
  has_cv <- !is.null(cv)
  has_rmoe <- !is.null(rmoe)
  if (has_moe + has_cv + has_rmoe != 1L) {
    stop("specify exactly one of 'moe', 'cv', or 'rmoe'", call. = FALSE)
  }
  if (has_moe) {
    check_scalar(moe, "moe")
  }
  if (has_cv) {
    check_scalar(cv, "cv")
  }
  if (has_rmoe) {
    check_scalar(rmoe, "rmoe")
  }
  invisible(TRUE)
}

#' Whether a function of the package is among the callers of a frame
#'
#' A stored target that the package passes back to a sizing function is not
#' an input of the user. The callers are the frames where the calls were
#' written, so `n_prop()` written as an argument of `n_panel()` is a user call.
#' @keywords internal
#' @noRd
.called_internally <- function(env) {
  frames <- sys.frames()
  ns <- topenv()
  index <- function(e) {
    Position(function(f) identical(f, e), frames, right = TRUE, nomatch = 0L)
  }
  last <- length(frames) + 1L
  repeat {
    ## A closure made by a package function counts as that function.
    e <- env
    while (!identical(e, emptyenv()) && !identical(e, globalenv())) {
      i <- index(e)
      if (i > 0L && identical(environment(sys.function(i)), ns)) {
        return(TRUE)
      }
      e <- parent.env(e)
    }
    at <- index(env)
    if (at == 0L || at >= last) {
      return(FALSE)
    }
    last <- at
    env <- evalq(parent.frame(), env)
  }
}

#' Report a target that is probably in percent
#'
#' A margin of 1 or more says nothing about a proportion or its change, so it
#' is an error. A cv or a relative margin of 1 or more is possible for a rare
#' characteristic, so it is a warning.
#' @param prop Whether each `moe` is that of a proportion.
#' @param internal Whether the targets are stored ones.
#' @keywords internal
#' @noRd
.check_target_range <- function(
  moe = NULL,
  cv = NULL,
  rmoe = NULL,
  prop = FALSE,
  internal = .called_internally(parent.frame(2L))
) {
  if (internal) {
    return(invisible(NULL))
  }
  largest <- function(v, keep = TRUE) {
    if (!is.numeric(v)) {
      return(0)
    }
    max(0, v[keep & is.finite(v)])
  }
  worst <- largest(moe, prop)
  if (worst >= 1) {
    stop(
      sprintf(
        "'moe' is %s, and the margin of error of a proportion must be below 1",
        .fmt_input(worst)
      ),
      if (worst < 100) {
        sprintf(
          ". Give %s for %s percentage point%s",
          .fmt_input(worst / 100),
          .fmt_input(worst),
          if (worst == 1) "" else "s"
        )
      },
      call. = FALSE
    )
  }
  for (nm in c("cv", "rmoe")) {
    worst <- largest(if (nm == "cv") cv else rmoe)
    if (worst >= 1) {
      warning(
        sprintf("'%s' is %s, or ", nm, .fmt_input(worst)),
        .fmt_input(100 * worst),
        "%",
        if (worst < 100) {
          sprintf(
            ". Give %s for %s%%",
            .fmt_input(worst / 100),
            .fmt_input(worst)
          )
        },
        call. = FALSE
      )
    }
  }
}

#' `.check_target_range()` for the target columns of a table
#' @param measures The table of a joint allocation that has the `p` column.
#' @keywords internal
#' @noRd
.check_table_target_range <- function(
  tab,
  measures = NULL,
  internal = .called_internally(parent.frame(2L))
) {
  if (!is.data.frame(tab)) {
    return(invisible(NULL))
  }
  given <- function(d, nm) !is.na(.plain_column(d, nm) %||% rep(NA, nrow(d)))
  prop <- if (is.null(measures)) {
    given(tab, "p")
  } else if (is.data.frame(measures)) {
    shares <- .plain_column(measures, "name")[given(measures, "p")]
    .plain_column(tab, "name") %in% shares
  }
  if (length(prop) != nrow(tab)) {
    prop <- FALSE
  }
  .check_target_range(
    .plain_column(tab, "moe"),
    .plain_column(tab, "cv"),
    .plain_column(tab, "rmoe"),
    prop = prop,
    internal = internal
  )
}

#' A column with one value per row, or `NULL`
#'
#' The check of the targets runs before the columns are validated.
#' @keywords internal
#' @noRd
.plain_column <- function(d, nm) {
  v <- as.vector(unlist(d[[nm]]))
  if (length(v) == nrow(d)) v
}

#' Whether a frame describes a proportion in every stratum
#' @keywords internal
#' @noRd
.is_prop_frame <- function(frame) {
  p <- if (is.data.frame(frame)) .plain_column(frame, "p")
  !is.null(p) && !anyNA(p)
}

#' Turn a relative margin of error into an absolute one
#'
#' `abs()` stays although no current caller sees the sign, so a caller that
#' reads `moe` unsquared stays right.
#' @keywords internal
#' @noRd
.moe_from_rmoe <- function(rmoe, estimand, estimand_name) {
  if (is.null(estimand) || anyNA(estimand)) {
    stop(
      sprintf("'%s' is required when 'rmoe' is specified", estimand_name),
      call. = FALSE
    )
  }
  if (any(estimand == 0)) {
    stop(
      sprintf("'rmoe' is undefined at '%s' = 0", estimand_name),
      call. = FALSE
    )
  }
  rmoe * abs(estimand)
}

#' Express a margin of error relative to the estimand it bounds
#'
#' `NA` for an unknown estimand and `Inf` at zero both fall out of the division,
#' so neither is special-cased.
#' @keywords internal
#' @noRd
.rmoe_from_moe <- function(moe, estimand, at_zero = Inf) {
  if (is.null(estimand) || length(estimand) == 0L) {
    return(rep(NA_real_, length(moe)))
  }
  out <- moe / abs(estimand)
  # Allocations keep Inf at a zero stratum mean, as their .cv does. The
  # single-estimand families report NA there, a level with no scale.
  out[!is.na(estimand) & estimand == 0] <- at_zero
  out
}

#' Standard error relative to a level, NA where there is no level
#'
#' Absent or zero, the level gives a relative error no scale, so the answer
#' is `NA` rather than `Inf`, the state `.rmoe_from_moe()` returns for the
#' same families.
#' @keywords internal
#' @noRd
.cv_of <- function(se, level) {
  if (is.null(level) || is.na(level) || level == 0) {
    return(NA_real_)
  }
  se / abs(level)
}

#' Refuse an expected take the planning approximation cannot carry
#'
#' The design is valid, so the message says the approximation is unsupported,
#' not that the design is impossible.
#' @keywords internal
#' @noRd
.check_expected_take <- function(take, rate, take_name, rate_name, where = "") {
  if (!is.finite(take) || !is.finite(rate)) {
    return(invisible(TRUE))
  }
  if (take * rate >= 1 - 1e-9) {
    return(invisible(TRUE))
  }
  stop(
    sprintf(
      "'%s' = %.4g at '%s' = %.4g%s expects %.4g responses per unit, and this package's expected-take planning approximation is unsupported below one. Raise '%s', raise '%s', or plan the stage with a design that does not rely on it",
      take_name,
      take,
      rate_name,
      rate,
      where,
      take * rate,
      take_name,
      rate_name
    ),
    call. = FALSE
  )
}

#' The name of the rate product a last-stage take is netted by
#' @keywords internal
#' @noRd
.rate_product_name <- function(
  resp,
  elig = 1,
  epu = 1,
  resp_name = "resp_rate"
) {
  set <- c(resp != 1, elig != 1, epu != 1)
  if (!any(set)) {
    set[1L] <- TRUE
  }
  paste(
    c(resp_name, "eligibility_rate", "eligible_per_unit")[set],
    collapse = " * "
  )
}

#' The smallest whole gross take with at least one expected respondent
#'
#' The whole-unit counterpart of `.check_expected_take()`. Rows sharing a
#' take need it for the lowest rate among them. A rate above one, which
#' `eligible_per_unit` allows, gives one.
#' @keywords internal
#' @noRd
.take_floor <- function(rate) {
  max(1L, as.integer(ceiling(.take_bound(rate) - 1e-9)))
}

#' The whole PSU count a fixed `n_psu` fields
#' @keywords internal
#' @noRd
.whole_psu <- function(n_psu) {
  max(1, round(n_psu))
}

#' The whole take a fixed take fields
#'
#' Capped at the whole population cap first, then rounded, and never below
#' the take floor of the response rates.
#' @keywords internal
#' @noRd
.whole_take <- function(fixed, floor, cap = Inf) {
  max(floor, round(min(fixed, cap)))
}

#' The smallest continuous gross take with one expected respondent
#' @keywords internal
#' @noRd
.take_bound <- function(rate) {
  max(1, 1 / min(rate))
}

#' `optimize()` over a take from its supported bound
#'
#' `optimize()` never evaluates the ends of its interval, so the bound itself is
#' scored and kept when it is no worse.
#' @keywords internal
#' @noRd
.optimize_from <- function(f, lower, upper, ...) {
  if (upper > 1) {
    opt <- optimize(f, interval = c(1, upper), ...)
    if (opt$minimum >= lower) {
      return(opt)
    }
  }
  at_lower <- list(minimum = lower, objective = f(lower))
  if (upper <= lower) {
    return(at_lower)
  }
  opt <- optimize(f, interval = c(lower, upper), ...)
  if (is.finite(at_lower$objective) && at_lower$objective <= opt$objective) {
    at_lower
  } else {
    opt
  }
}

#' Smallest accepted significance level, below which the normal, t and beta
#' quantiles at 1 - alpha / 2 lose accuracy in double precision
#' @keywords internal
#' @noRd
.alpha_min <- 1e-10

#' Check alpha in [1e-10, 1)
#' @keywords internal
#' @noRd
check_alpha <- function(alpha) {
  if (!is.numeric(alpha) || length(alpha) != 1L) {
    stop("'alpha' must be a numeric scalar", call. = FALSE)
  }
  if (anyNA(alpha) || alpha < .alpha_min || alpha >= 1) {
    stop("'alpha' must be in [1e-10, 1)", call. = FALSE)
  }
  invisible(TRUE)
}

#' Check deff > 0
#' @keywords internal
#' @noRd
check_deff <- function(deff) {
  check_scalar(deff, "deff")
  invisible(TRUE)
}

#' Refuse a design effect that holds the clustering 'icc' already counts
#'
#' A [design_effect()] result records its components. The clustering of a
#' plain number cannot be read. The arguments are the `deff` inputs of one
#' call, the argument and the table columns.
#' @keywords internal
#' @noRd
.refuse_deff_cluster <- function(...) {
  has_cluster <- vapply(
    list(...),
    function(d) "cluster" %in% names(attr(d, "components", exact = TRUE)),
    logical(1L)
  )
  if (any(has_cluster)) {
    stop(
      "the design effect given as 'deff' has a 'cluster' component, and 'icc' already counts the clustering. Build it without 'icc' and 'take'",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Check the design effect of a model that has an 'icc'
#' @keywords internal
#' @noRd
.check_deff_beside_icc <- function(deff) {
  .refuse_deff_cluster(deff)
  check_deff(deff)
  as.double(deff)
}

#' Resolve a design parameter that may vary by stratum
#'
#' The scalar default is not `NULL`, so a supplied value cannot be detected by
#' missingness.
#' @keywords internal
#' @noRd
.alloc_resolve_h <- function(arg, frame, name, H, validate) {
  if (!is.null(names(arg))) {
    arg <- .align_stratum_vector(arg, .frame_stratum_ids(frame), name)
  }
  if (length(arg) > 1L) {
    if (length(arg) != H) {
      stop(
        sprintf("'%s' must have length 1 or nrow(frame)", name),
        call. = FALSE
      )
    }
    out <- arg
  } else {
    check_scalar(arg, name, positive = FALSE)
    out <- if (name %in% names(frame)) {
      col <- frame[[name]]
      if (!is.numeric(col)) {
        stop(sprintf("'frame$%s' must be numeric", name), call. = FALSE)
      }
      ifelse(is.na(col), arg, col)
    } else {
      rep(arg, H)
    }
  }
  validate(out, name)
  as.numeric(out)
}

#' Refuse a scalar argument that the joint columns override on every row
#'
#' A joint fit reads a measure row's value first, then its stratum's frame
#' column, then the scalar, so the scalar is ignored when every measure row
#' that a target or the objective uses finds a value in one of the two
#' columns.
#' @keywords internal
#' @noRd
.refuse_joint_argument_beside_columns <- function(
  frame,
  measures,
  targets,
  objective,
  alpha,
  df,
  ...
) {
  .refuse_argument_beside_column(frame, ...)
  hit <- .joint_args_beside_columns(
    frame,
    measures,
    targets,
    objective,
    alpha,
    df,
    list(...)
  )
  if (length(hit) > 0L) {
    stop(
      sprintf(
        "every row of 'measures' that a target or the objective uses takes '%s' from its own column or the frame column, so the scalar argument would be ignored. Give it as a column or as the argument, not both",
        hit[1L]
      ),
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Scalar arguments that the joint measure and frame columns override
#'
#' Names the arguments whose every used measure row finds a value in its own
#' column or its stratum's frame column. A complete frame column alone is
#' named by `.args_beside_full_column()`.
#' @keywords internal
#' @noRd
.joint_args_beside_columns <- function(
  frame,
  measures,
  targets,
  objective,
  alpha,
  df,
  vals
) {
  ## A malformed frame is named by the frame check that follows.
  if (!is.data.frame(frame)) {
    return(character(0))
  }
  check <- names(vals)[vapply(
    vals,
    function(v) {
      length(v) == 1L && !isTRUE(v == 1)
    },
    logical(1)
  )]
  check <- intersect(check, names(measures))
  if (
    length(check) == 0L ||
      !is.data.frame(measures) ||
      nrow(measures) == 0L ||
      is.null(measures[["stratum"]]) ||
      is.null(frame[["stratum"]]) ||
      (is.null(targets) && is.null(objective))
  ) {
    return(character(0))
  }
  used <- .bethel_required_measures(
    frame,
    measures,
    targets,
    objective,
    alpha,
    df
  )$measures
  f_stratum <- as.character(frame[["stratum"]])
  covered <- vapply(
    check,
    function(nm) {
      value <- used[[nm]]
      if (nm %in% names(frame)) {
        fallback <- frame[[nm]][match(
          as.character(used[["stratum"]]),
          f_stratum
        )]
        value[is.na(value)] <- fallback[is.na(value)]
      }
      !anyNA(value)
    },
    logical(1)
  )
  check[covered]
}

#' Subset a design parameter that may be scalar or per stratum
#' @keywords internal
#' @noRd
.subset_h <- function(x, idx) {
  if (length(x) == 1L) x else x[idx]
}

#' @keywords internal
#' @noRd
.check_deff_h <- function(x, name = "deff") {
  if (!is.numeric(x) || anyNA(x) || any(!is.finite(x)) || any(x <= 0)) {
    stop(
      sprintf("'%s' must contain positive finite values", name),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' @keywords internal
#' @noRd
.check_resp_rate_h <- function(x, name = "resp_rate") {
  if (!is.numeric(x) || anyNA(x) || any(x <= 0) || any(x > 1)) {
    stop(sprintf("'%s' must contain values in (0, 1]", name), call. = FALSE)
  }
  invisible(TRUE)
}

#' Check population size N > 1 or Inf
#' @keywords internal
#' @noRd
check_population_size <- function(N) {
  if (!is.numeric(N) || length(N) != 1L || anyNA(N) || N <= 1) {
    stop("'N' must be greater than 1 (or Inf)", call. = FALSE)
  }
  invisible(TRUE)
}

#' Check weights vector: numeric, positive, non-empty
#' @keywords internal
#' @noRd
check_weights <- function(w, name = "x") {
  if (!is.numeric(w) || length(w) == 0L) {
    stop(
      sprintf("'%s' must be a non-empty numeric vector", name),
      call. = FALSE
    )
  }
  if (anyNA(w)) {
    stop(sprintf("'%s' must not contain NA values", name), call. = FALSE)
  }
  if (any(!is.finite(w))) {
    stop(sprintf("'%s' must contain only finite values", name), call. = FALSE)
  }
  if (any(w <= 0)) {
    stop(sprintf("'%s' must contain only positive values", name), call. = FALSE)
  }
  invisible(TRUE)
}

#' Check stage cost vector
#' @keywords internal
#' @noRd
check_stage_cost <- function(stage_cost) {
  if (!is.numeric(stage_cost) || length(stage_cost) < 2L) {
    stop("'stage_cost' must be a numeric vector of length >= 2", call. = FALSE)
  }
  if (anyNA(stage_cost) || any(stage_cost <= 0)) {
    stop("'stage_cost' must contain positive values only", call. = FALSE)
  }
  if (any(is.infinite(stage_cost))) {
    stop("'stage_cost' must contain finite values only", call. = FALSE)
  }
  invisible(TRUE)
}

#' Check fixed cost (C0)
#' @keywords internal
#' @noRd
check_fixed_cost <- function(fixed_cost, budget = NULL) {
  if (
    !is.numeric(fixed_cost) ||
      length(fixed_cost) != 1L ||
      is.na(fixed_cost) ||
      !is.finite(fixed_cost) ||
      fixed_cost < 0
  ) {
    stop("'fixed_cost' must be a non-negative numeric scalar", call. = FALSE)
  }
  if (!is.null(budget) && fixed_cost >= budget) {
    stop("'fixed_cost' must be less than 'budget'", call. = FALSE)
  }
  invisible(TRUE)
}

#' Check icc vector
#' @keywords internal
#' @noRd
check_icc <- function(icc, expected_length = NULL) {
  if (!is.numeric(icc) || length(icc) == 0L) {
    stop("'icc' must be a non-empty numeric vector", call. = FALSE)
  }
  if (anyNA(icc) || any(icc < 0) || any(icc > 1)) {
    stop("'icc' values must be in [0, 1]", call. = FALSE)
  }
  if (!is.null(expected_length) && length(icc) != expected_length) {
    stop(
      sprintf("'icc' must have length %d (stages - 1)", expected_length),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Whether a cluster call knows the outcome's unit relvariance
#' @keywords internal
#' @noRd
.relvar_given <- function(unit_relvar, icc) {
  !is.null(unit_relvar) ||
    (inherits(icc, "svyplan_varcomp") && isTRUE(!is.na(icc$unit_relvar)))
}

#' Refuse a cv target the unit relvariance would have to be assumed for
#' @keywords internal
#' @noRd
.stop_cv_needs_relvar <- function(context) {
  stop(
    sprintf(
      "a 'cv' target requires 'unit_relvar', the unit relvariance of the outcome: (1 - p) / p for a proportion p, sd^2 / mean^2 for a mean. Supply it to %s, or a varcomp() result that provides it, or plan to a 'budget'",
      context
    ),
    call. = FALSE
  )
}

#' Refuse a component a `varcomp()` passed as `icc` already sets
#'
#' Runs before the profile merge, the only point at which an explicit
#' argument is distinguishable from a profile default. An explicit value is
#' refused, and a profile value is dropped, since an explicit `icc` overrides
#' the profile. A back-out without `p` sets no `unit_relvar`, so that one
#' stays.
#' @keywords internal
#' @noRd
.check_varcomp_components <- function(
  icc,
  unit_relvar,
  var_ratio,
  plan,
  context,
  relvar_arg = "unit_relvar"
) {
  vc <- icc %||% if (inherits(plan, "svyplan_profile")) plan$defaults$icc
  if (!inherits(vc, "svyplan_varcomp")) {
    return(plan)
  }
  backout <- identical(vc$source, "deff")
  carries_relvar <- any(is.finite(vc$unit_relvar))
  if (!is.null(var_ratio)) {
    stop(
      sprintf(
        "'var_ratio' is set by the varcomp() result passed as 'icc'. Leave it unset in %s, %s",
        context,
        if (backout) {
          "and give it to varcomp(deff = , var_ratio = ) instead"
        } else {
          "or pass 'icc' as numbers to use another value"
        }
      ),
      call. = FALSE
    )
  }
  if (carries_relvar && !is.null(unit_relvar)) {
    stop(
      sprintf(
        "%s is set by the varcomp() result passed as 'icc'. Leave %s unset in %s, or pass 'icc' as numbers to use another value",
        if (relvar_arg == "p") "the unit relvariance" else "'unit_relvar'",
        if (relvar_arg == "p") "'p'" else "it",
        context
      ),
      call. = FALSE
    )
  }
  if (inherits(plan, "svyplan_profile")) {
    drop <- c("var_ratio", if (carries_relvar) "unit_relvar")
    plan$defaults <- plan$defaults[!names(plan$defaults) %in% drop]
  }
  plan
}

#' Restrict a profile to the defaults the chosen cluster entry mode accepts
#'
#' Dropping the inapplicable defaults keeps one profile usable from every mode.
#' @keywords internal
#' @noRd
.plan_for_cluster_mode <- function(
  plan,
  has_indicators,
  fpc = "auto",
  stages = NULL
) {
  if (!inherits(plan, "svyplan_profile") || length(plan$defaults) == 0L) {
    return(plan)
  }
  drop <- if (has_indicators) {
    c("icc", "unit_relvar", "var_ratio")
  } else {
    "min_n_domain"
  }
  # Drop scalar N from a shared 1-stage profile unless fpc = "stage" explicitly;
  # drop any N when fpc = "none".
  if (identical(fpc, "none")) {
    drop <- c(drop, "N")
  } else if (identical(fpc, "auto") && "N" %in% names(plan$defaults)) {
    n_len <- length(plan$defaults[["N"]])
    if (n_len < 2L || (!is.null(stages) && n_len != stages)) {
      drop <- c(drop, "N")
    }
  }
  plan$defaults <- plan$defaults[!names(plan$defaults) %in% drop]
  plan
}

#' Refuse an argument the indicator frame carries per row
#' @keywords internal
#' @noRd
.stop_carried_by_column <- function(given, cols) {
  stop(
    sprintf(
      "%s %s supplied in the 'indicators' column%s %s, one value per row",
      .quote_names(given),
      if (length(given) > 1L) "are" else "is",
      if (length(given) > 1L) "s" else "",
      .quote_names(unname(cols[given]))
    ),
    call. = FALSE
  )
}

#' Refuse a table of indicators handed to the numeric first argument
#'
#' The two entry modes take their first argument from different vocabularies,
#' and `indicators` is never positional, so a frame arriving here is a
#' misplaced table rather than a malformed vector.
#' @keywords internal
#' @noRd
.stop_frame_in_first_slot <- function(arg, what) {
  stop(
    sprintf(
      "'%s' is a numeric vector of %s. A table of indicators goes to 'indicators'",
      arg,
      what
    ),
    call. = FALSE
  )
}

#' Refuse an argument that belongs to the several-indicators mode
#' @keywords internal
#' @noRd
.stop_applies_to_indicators <- function(given) {
  stop(
    sprintf(
      "%s appl%s to 'indicators', a data frame with one row per indicator",
      .quote_names(given),
      if (length(given) > 1L) "y" else "ies"
    ),
    call. = FALSE
  )
}

#' @keywords internal
#' @noRd
.quote_names <- function(x) paste(sprintf("'%s'", x), collapse = ", ")

#' Tolerance for detecting numerically degenerate cluster homogeneity
#' @keywords internal
#' @noRd
.cluster_icc_tol <- function() {
  1e-8
}

#' Require a homogeneity strictly between 0 and 1 where a take is optimized
#'
#' The cost-optimal take is infinite at 0 and zero at 1. A design whose takes
#' are all fixed accepts both values.
#' @keywords internal
#' @noRd
.check_cluster_icc_open <- function(
  icc,
  context = "n_cluster()",
  fix = "'stage_n'"
) {
  tol <- .cluster_icc_tol()
  bad <- icc <= tol | icc >= 1 - tol
  if (any(bad)) {
    stop(
      sprintf(
        "'icc' must be above %.0e and below 1 - %.0e for %s to optimize a take. Fix every take after the first stage with %s, or give an 'icc' within that range",
        tol,
        tol,
        context,
        fix
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Validate and preserve or reorder a named stage cost vector
#'
#' Accepts numbered names (`cost_1..cost_S`) in any order, or arbitrary unique
#' user stage names (e.g. `c(district = 500, ea = 100, hh = 50)`), keeping the
#' caller's stage names when provided.
#' @keywords internal
#' @noRd
.reorder_stage_cost <- function(stage_cost) {
  nms <- names(stage_cost)
  if (is.null(nms)) {
    return(unname(stage_cost))
  }
  if (anyNA(nms) || any(!nzchar(nms))) {
    stop("'stage_cost' names must be non-empty", call. = FALSE)
  }
  if (anyDuplicated(nms)) {
    stop("duplicate names in 'stage_cost'", call. = FALSE)
  }
  stages <- length(stage_cost)
  numbered <- paste0("cost_", seq_len(stages))
  if (all(nms %in% numbered)) {
    out <- unname(stage_cost[match(numbered, nms)])
    names(out) <- paste0("stage_", seq_len(stages))
    return(out)
  }
  stage_numbered <- paste0("stage_", seq_len(stages))
  if (all(nms %in% stage_numbered)) {
    out <- unname(stage_cost[match(stage_numbered, nms)])
    names(out) <- stage_numbered
    return(out)
  }
  stage_cost
}

#' Validate and name a stage sample-size vector of length S >= 2
#' @keywords internal
#' @noRd
.reorder_n_vec <- function(n) {
  stages <- length(n)
  nms <- names(n)
  default_nms <- paste0("stage_", seq_len(stages))
  if (is.null(nms)) {
    names(n) <- default_nms
    return(n)
  }
  if (anyNA(nms) || any(!nzchar(nms))) {
    stop("'n' names must be non-empty", call. = FALSE)
  }
  if (anyDuplicated(nms)) {
    stop("duplicate names in 'n'", call. = FALSE)
  }
  if (all(nms %in% default_nms)) {
    out <- unname(n[match(default_nms, nms)])
    names(out) <- default_nms
    return(out)
  }
  n
}

#' Map stage cost columns in predict(newdata) for arbitrary S >= 2
#' @keywords internal
#' @noRd
.cluster_cost_col_map <- function(cols, stages, stage_names = NULL) {
  canonical <- paste0("cost_", seq_len(stages))
  allowed <- canonical
  dict <- setNames(canonical, canonical)
  used <- intersect(cols, allowed)
  if (length(used) == 0L) {
    return(list(
      allowed = allowed,
      map = setNames(character(0), character(0)),
      canonical = canonical
    ))
  }
  mapped <- unname(dict[used])
  list(allowed = allowed, map = setNames(mapped, used), canonical = canonical)
}

#' Map numbered stage parameter columns in predict(newdata) for arbitrary S >= 2
#' @keywords internal
#' @noRd
.cluster_stage_col_map <- function(
  cols,
  name,
  stage_count,
  allow_scalar_alias = FALSE
) {
  canonical <- paste0(name, "_", seq_len(stage_count))
  allowed <- canonical
  dict <- setNames(canonical, canonical)
  if (allow_scalar_alias && stage_count == 1L) {
    allowed <- c(allowed, name)
    dict <- c(dict, setNames(canonical[1L], name))
  }
  used <- intersect(cols, allowed)
  if (length(used) == 0L) {
    return(list(
      allowed = allowed,
      map = setNames(character(0), character(0)),
      canonical = canonical
    ))
  }
  mapped <- unname(dict[used])
  if (anyDuplicated(mapped)) {
    dup_stage <- mapped[duplicated(mapped)][1L]
    offenders <- used[mapped == dup_stage]
    stop(
      sprintf(
        "newdata cannot contain multiple columns for %s: %s",
        dup_stage,
        paste(sQuote(offenders), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  list(allowed = allowed, map = setNames(mapped, used), canonical = canonical)
}

#' Apply mapped cost columns from predict row params to base cost
#' @keywords internal
#' @noRd
.apply_cluster_cost_cols <- function(base_cost, params, cost_col_map) {
  if (length(cost_col_map) == 0L) {
    return(base_cost)
  }
  out <- base_cost
  canonical <- paste0("cost_", seq_along(base_cost))
  for (col in names(cost_col_map)) {
    idx <- match(cost_col_map[[col]], canonical)
    out[idx] <- params[[col]]
  }
  out
}

#' Apply mapped stage columns from predict row params to a base stage vector
#' @keywords internal
#' @noRd
.apply_cluster_stage_cols <- function(
  base_stage,
  params,
  stage_col_map,
  canonical
) {
  out <- unname(base_stage)
  if (length(stage_col_map) == 0L) {
    return(out)
  }
  for (col in names(stage_col_map)) {
    idx <- match(stage_col_map[[col]], canonical)
    out[idx] <- params[[col]]
  }
  out
}

#' Reorder a named stage-indexed vector (numbered `name_1..name_k`)
#' @keywords internal
#' @noRd
.reorder_stage_vec <- function(x, name) {
  nms <- names(x)
  if (is.null(nms)) {
    return(x)
  }
  if (anyNA(nms) || any(!nzchar(nms))) {
    stop(sprintf("'%s' names must be non-empty", name), call. = FALSE)
  }
  if (anyDuplicated(nms)) {
    stop(sprintf("duplicate names in '%s'", name), call. = FALSE)
  }
  k <- length(x)
  canonical <- paste0(name, "_", seq_len(k))
  unknown <- setdiff(nms, canonical)
  if (length(unknown) > 0L) {
    stop(
      sprintf(
        "unrecognized names in '%s': %s. Expected %s",
        name,
        paste(sQuote(unknown), collapse = ", "),
        paste(sQuote(canonical), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  unname(x[match(canonical, nms)])
}

#' Check overlap fraction in \eqn{[0, 1]}
#' @keywords internal
#' @noRd
check_overlap <- function(overlap) {
  # The lag is named where it is extracted, never defaulted here.
  if (inherits(overlap, "svyplan_overlap")) {
    stop(
      "'overlap' is one lag, and a rotation overlap covers every lag its schedule reaches; name the one this change spans, as in design_overlap(\"4-8-4\")[1] between consecutive occasions or [12] a year apart on monthly ones",
      call. = FALSE
    )
  }
  if (
    !is.numeric(overlap) ||
      length(overlap) != 1L ||
      anyNA(overlap) ||
      overlap < 0 ||
      overlap > 1
  ) {
    stop("'overlap' must be a number in [0, 1]", call. = FALSE)
  }
  invisible(TRUE)
}

#' Check correlation coefficient in \eqn{[0, 1]}
#' @keywords internal
#' @noRd
check_overlap_cor <- function(overlap_cor) {
  if (
    !is.numeric(overlap_cor) ||
      length(overlap_cor) != 1L ||
      anyNA(overlap_cor) ||
      overlap_cor < 0 ||
      overlap_cor > 1
  ) {
    stop("'overlap_cor' must be a number in [0, 1]", call. = FALSE)
  }
  invisible(TRUE)
}

#' Check response rate in (0, 1]
#' @keywords internal
#' @noRd
check_eligible_per_unit <- function(
  eligible_per_unit,
  name = "eligible_per_unit"
) {
  if (
    !is.numeric(eligible_per_unit) ||
      length(eligible_per_unit) != 1L ||
      anyNA(eligible_per_unit) ||
      !is.finite(eligible_per_unit) ||
      eligible_per_unit <= 0
  ) {
    stop(sprintf("'%s' must be a positive finite number", name), call. = FALSE)
  }
  invisible(TRUE)
}

#' Check the eligible population a proportion's FPC reads
#'
#' The Bernoulli correction divides by `N * eligible_per_unit - 1`, so a finite
#' eligible population must exceed one unit.
#' @keywords internal
#' @noRd
check_eligible_population <- function(
  N,
  eligible_per_unit,
  eligibility_rate = 1,
  label = NULL
) {
  N_elig <- N * (eligibility_rate * eligible_per_unit)
  if (any(is.finite(N_elig) & N_elig <= 1)) {
    stop(
      sprintf(
        "'%s', the eligible population, must be greater than 1",
        label %||%
          if (all(eligibility_rate == 1)) {
            "N * eligible_per_unit"
          } else {
            "N * eligibility_rate * eligible_per_unit"
          }
      ),
      call. = FALSE
    )
  }
  invisible(N_elig)
}

#' Eligible units per issued unit stored in a result's parameters
#' @keywords internal
#' @noRd
.params_yield <- function(params) {
  (params[["eligibility_rate"]] %||% 1) * (params[["eligible_per_unit"]] %||% 1)
}

#' Refuse an eligible-units rate where the allocation cannot carry it
#' @keywords internal
#' @noRd
.check_eligible_scope <- function(eligible_per_unit, frame, measures, psu) {
  given <- !identical(eligible_per_unit, 1) ||
    "eligible_per_unit" %in% c(names(frame), names(measures))
  if (!given) {
    return(invisible(TRUE))
  }
  if (!is.null(psu)) {
    stop(
      "'eligible_per_unit' is not available with a PSU register. Fold a rate at most 1 into 'resp_rate', or drop 'psu' and give 'N_1'",
      call. = FALSE
    )
  }
  if (is.null(measures)) {
    stop(
      "'eligible_per_unit' applies to joint allocation. Give 'measures' and 'targets', one row each for a single indicator",
      call. = FALSE
    )
  }
  check_eligible_per_unit(eligible_per_unit)
  invisible(TRUE)
}

#' Stratum bounds from an argument or the frame column of the same name
#'
#' One value applies to every stratum, an unnamed vector or `frame` column sets
#' each bound in frame row order, and a named vector aligns entries to
#' `frame$stratum` (with omitted strata left `NA`). The argument overrides the
#' column. `NA` sets no bound for that stratum.
#' @keywords internal
#' @noRd
.resolve_stratum_bound <- function(arg, frame, name, label) {
  from_arg <- !is.null(arg)
  value <- if (from_arg) {
    arg
  } else if (is.data.frame(frame)) {
    frame[[name]]
  }
  if (is.null(value)) {
    return(NULL)
  }
  .refuse_multiway(value, name)
  nms <- if (from_arg) names(value) else NULL
  if (!is.null(nms)) {
    unnamed_hint <- sprintf(
      "Remove the names with unname() to give '%s' in frame row order",
      name
    )
    if (!is.data.frame(frame)) {
      stop(
        sprintf("named '%s' requires a data frame 'frame'", name),
        call. = FALSE
      )
    }
    if (length(value) == 0L) {
      stop(sprintf("named '%s' must not be empty", name), call. = FALSE)
    }
    if (!is.numeric(value) && !all(is.na(value))) {
      stop(sprintf("'%s' must be numeric", name), call. = FALSE)
    }
    if (anyNA(nms) || any(!nzchar(nms))) {
      stop(
        sprintf(
          "every entry of a named '%s' must have a non-empty stratum name. %s",
          name,
          unnamed_hint
        ),
        call. = FALSE
      )
    }
    if (anyDuplicated(nms)) {
      dup <- unique(nms[duplicated(nms)])
      stop(
        sprintf(
          "duplicate stratum names in '%s': %s",
          name,
          paste(sQuote(dup), collapse = ", ")
        ),
        call. = FALSE
      )
    }
    stratum <- .frame_stratum_ids(frame)
    if (anyDuplicated(stratum)) {
      stop(
        sprintf(
          "cannot match named '%s' because 'frame$stratum' contains duplicate values",
          name
        ),
        call. = FALSE
      )
    }
    unknown <- setdiff(nms, stratum)
    if (length(unknown) > 0L) {
      stop(
        sprintf(
          "unknown stratum names in '%s': %s. %s",
          name,
          paste(sQuote(unknown), collapse = ", "),
          unnamed_hint
        ),
        call. = FALSE
      )
    }
    aligned <- rep(NA_real_, nrow(frame))
    aligned[match(nms, stratum)] <- as.numeric(value)
    value <- aligned
  } else {
    if (length(value) == 1L && is.na(value) && is.data.frame(frame)) {
      value <- rep(NA_real_, nrow(frame))
    }
    if (length(value) == 1L && !is.na(value) && from_arg) {
      check_scalar(value, name)
      return(value)
    }
    if (!is.numeric(value) && !all(is.na(value))) {
      stop(sprintf("'%s' must be numeric", name), call. = FALSE)
    }
    if (!is.data.frame(frame) || length(value) != nrow(frame)) {
      stop(
        sprintf("'%s' must be one number, or one per 'frame' row", name),
        call. = FALSE
      )
    }
    value <- as.numeric(value)
  }
  if (any(!is.na(value) & (!is.finite(value) | value <= 0))) {
    stop(
      sprintf(
        "'%s' values must be positive and finite, or NA for no %s",
        name,
        label
      ),
      call. = FALSE
    )
  }
  value
}

#' Stratum floors, with the origin of a single value
#'
#' One unnamed value is common to every stratum. In a frame of one row, a
#' `frame` column or a named value has length one too, and the attribute
#' `by_stratum` marks it.
#' @keywords internal
#' @noRd
.resolve_min_n_stratum <- function(min_n_stratum, frame) {
  value <- .resolve_stratum_bound(
    min_n_stratum,
    frame,
    "min_n_stratum",
    "floor"
  )
  if (
    length(value) == 1L &&
      (is.null(min_n_stratum) || !is.null(names(min_n_stratum)))
  ) {
    attr(value, "by_stratum") <- TRUE
  }
  value
}

#' Whether stratum floors are one value common to every stratum
#' @keywords internal
#' @noRd
.is_common_floor <- function(min_n_stratum) {
  length(min_n_stratum) == 1L && is.null(attr(min_n_stratum, "by_stratum"))
}

#' @keywords internal
#' @noRd
.resolve_max_n_stratum <- function(max_n_stratum, frame) {
  .resolve_stratum_bound(max_n_stratum, frame, "max_n_stratum", "ceiling")
}

#' A frame's bounds on the stratum base weight
#'
#' Reads the `max_weight` and `min_weight` columns, `NA` where a column is
#' absent, and refuses a stratum whose minimum weight exceeds its maximum.
#' @keywords internal
#' @noRd
.check_weight_bounds <- function(
  frame,
  H = nrow(frame),
  label = .frame_stratum_ids(frame)
) {
  read <- function(name) {
    if (!name %in% names(frame)) {
      return(rep(NA_real_, H))
    }
    w <- frame[[name]]
    if (is.logical(w) && all(is.na(w))) {
      w <- as.numeric(w)
    }
    if (!is.numeric(w)) {
      stop(sprintf("'%s' must be numeric", name), call. = FALSE)
    }
    if (any(!is.na(w) & (!is.finite(w) | w < 1))) {
      stop(
        sprintf("'%s' must be >= 1 and finite when provided", name),
        call. = FALSE
      )
    }
    as.numeric(w)
  }
  max_weight <- read("max_weight")
  min_weight <- read("min_weight")
  cross <- !is.na(min_weight) & !is.na(max_weight) & min_weight > max_weight
  if (any(cross)) {
    stop(
      sprintf(
        "constraints are infeasible: 'min_weight' exceeds 'max_weight' in stratum %s, so no sample size meets both. Lower 'min_weight' or raise 'max_weight'",
        paste(sQuote(label[cross]), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  list(max_weight = max_weight, min_weight = min_weight)
}

#' Refuse a minimum weight where the sample is not counted in elements
#' @keywords internal
#' @noRd
.refuse_min_weight <- function(frame) {
  w <- frame[["min_weight"]]
  if (!is.null(w) && any(!is.na(w))) {
    stop("'min_weight' applies to element frames only", call. = FALSE)
  }
  invisible(NULL)
}

#' Refuse a matrix or a multiway table given as one value per stratum
#' @keywords internal
#' @noRd
.refuse_multiway <- function(x, name) {
  if (length(dim(x)) > 1L) {
    stop(
      sprintf(
        "'%s' must be a vector or a one-way table, with one value per stratum",
        name
      ),
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Align a named per-stratum vector to the frame strata
#'
#' An unnamed vector is in frame row order. A named one must name every
#' stratum exactly once, by `frame$stratum` or by row number without it.
#' @keywords internal
#' @noRd
.align_stratum_vector <- function(x, stratum, name) {
  .refuse_multiway(x, name)
  nm <- names(x)
  if (is.null(nm)) {
    return(x)
  }
  stratum <- as.character(stratum)
  if (
    anyNA(nm) ||
      any(!nzchar(nm)) ||
      anyDuplicated(nm) ||
      anyDuplicated(stratum) ||
      !setequal(nm, stratum)
  ) {
    stop(
      sprintf(
        "named '%s' must match every frame stratum exactly. Remove the names with unname() to give '%s' in frame row order",
        name,
        name
      ),
      call. = FALSE
    )
  }
  as.vector(x[match(stratum, nm)])
}

check_resp_rate <- function(resp_rate, name = "resp_rate") {
  if (
    !is.numeric(resp_rate) ||
      length(resp_rate) != 1L ||
      anyNA(resp_rate) ||
      resp_rate <= 0 ||
      resp_rate > 1
  ) {
    stop(sprintf("'%s' must be a number in (0, 1]", name), call. = FALSE)
  }
  invisible(TRUE)
}

#' Apply finite population correction
#' @keywords internal
#' @noRd
.apply_fpc <- function(n0, N) {
  if (is.infinite(N)) n0 else n0 / (1 + n0 / N)
}

#' Apply response rate adjustment (inflate n)
#' @keywords internal
#' @noRd
.apply_resp_rate <- function(n, resp_rate) {
  n / resp_rate
}

#' Stage column names before stages were numbered, and their numbered forms
#' @keywords internal
#' @noRd
.unnumbered_stage_columns <- c(
  icc_psu = "icc_1",
  icc_ssu = "icc_2",
  var_ratio_psu = "var_ratio_1",
  var_ratio_ssu = "var_ratio_2",
  cost_psu = "cost_1",
  cost_ssu = "cost_2",
  cost_tsu = "cost_3",
  N_psu = "N_1",
  N_ssu = "N_2",
  n_per_psu = "take_2",
  n_per_ssu = "take_3",
  n_psu = "n_1",
  resp_rate_psu = "resp_rate_1",
  resp_rate_ssu = "resp_rate_2"
)

#' Refuse stage columns named by unit rather than numbered by stage
#' @keywords internal
#' @noRd
.refuse_unnumbered_stage_columns <- function(df, arg) {
  if (!is.data.frame(df)) {
    return(invisible(NULL))
  }
  hit <- intersect(names(df), names(.unnumbered_stage_columns))
  if (length(hit) == 0L) {
    return(invisible(NULL))
  }
  stop(
    sprintf(
      "'%s' has %s. Stage columns are numbered by stage: %s",
      arg,
      paste(sQuote(hit), collapse = ", "),
      paste(
        sprintf(
          "%s for %s",
          sQuote(.unnumbered_stage_columns[hit]),
          sQuote(hit)
        ),
        collapse = ", "
      )
    ),
    call. = FALSE
  )
}

#' Refuse a scalar argument that a complete frame column overrides
#' @keywords internal
#' @noRd
.refuse_argument_beside_column <- function(frame, ...) {
  hit <- .args_beside_full_column(frame, list(...))
  if (length(hit) > 0L) {
    stop(
      sprintf(
        "the frame column '%s' has a value on every row, so the scalar argument would be ignored. Give it as the column or as the argument, not both",
        hit[1L]
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Scalar arguments, other than 1, that a complete frame column overrides
#' @keywords internal
#' @noRd
.args_beside_full_column <- function(frame, vals) {
  if (!is.data.frame(frame)) {
    return(character(0))
  }
  hit <- vapply(
    names(vals),
    function(nm) {
      v <- vals[[nm]]
      nm %in%
        names(frame) &&
        length(v) == 1L &&
        !isTRUE(v == 1) &&
        !anyNA(frame[[nm]])
    },
    logical(1)
  )
  names(vals)[hit]
}

#' Stratum identifiers of a frame, its row numbers when it has no `stratum`
#' @keywords internal
#' @noRd
.frame_stratum_ids <- function(frame) {
  if ("stratum" %in% names(frame)) {
    as.character(frame$stratum)
  } else {
    as.character(seq_len(nrow(frame)))
  }
}

#' Stratum names for messages, with the domain when a name repeats
#' @keywords internal
#' @noRd
.frame_stratum_labels <- function(frame, domains = NULL) {
  stratum <- .frame_stratum_ids(frame)
  cols <- setdiff(intersect(domains, names(frame)), "stratum")
  if (length(cols) == 0L || anyDuplicated(stratum) == 0L) {
    return(stratum)
  }
  keys <- lapply(cols, function(col) as.character(frame[[col]]))
  do.call(paste, c(keys, list(stratum), sep = "/"))
}

#' Up to five stratum names for a message
#' @keywords internal
#' @noRd
.first_strata <- function(label) {
  label <- unique(as.character(label))
  shown <- paste(sQuote(utils::head(label, 5L)), collapse = ", ")
  if (length(label) > 5L) {
    shown <- sprintf("%s and %d more", shown, length(label) - 5L)
  }
  shown
}

#' Strata of one eligible unit, whose finite-population variance is 0
#'
#' `fpc = "none"` describes an infinite population, where one unit in the
#' frame does not make the variance 0.
#' @keywords internal
#' @noRd
.one_eligible_unit <- function(N, eligible_per_unit, fpc) {
  !identical(fpc, "none") & N <= 1 & eligible_per_unit <= 1
}

.missing_spread_hint <- "NA is read as 0 only in a stratum of one eligible unit, with a finite population correction"

#' The 'sd' or 'var' column of an allocation frame
#' @keywords internal
#' @noRd
.check_spread <- function(x, name, one_unit, label) {
  if (is.logical(x) && all(is.na(x))) {
    x <- as.numeric(x)
  }
  if (!is.numeric(x)) {
    stop(sprintf("'%s' must be numeric", name), call. = FALSE)
  }
  absent <- is.na(x) & !is.nan(x)
  x[absent & one_unit] <- 0
  bad <- !is.finite(x) | x < 0
  if (any(bad)) {
    stop(
      sprintf(
        "'%s' must contain non-negative finite values. Check stratum %s%s",
        name,
        .first_strata(label[bad]),
        if (any(absent & bad)) paste0(". ", .missing_spread_hint) else ""
      ),
      call. = FALSE
    )
  }
  x
}

#' Refuse names on a domain floor that applies to every domain
#' @keywords internal
#' @noRd
.refuse_named_min_n_domain <- function(min_n_domain) {
  if (is.numeric(min_n_domain) && !is.null(names(min_n_domain))) {
    stop(
      "'min_n_domain' is one floor for every domain and takes no names. Remove them with unname()",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Require one value per row in each column of an input table
#'
#' A one-column matrix or data frame column becomes its vector. A column
#' with several columns is an error that names it. `reads` names the reader
#' in `.table_columns()`, and `exempt` the columns the user has named.
#' @keywords internal
#' @noRd
.check_table_columns <- function(x, arg, reads = NULL, exempt = NULL) {
  if (!is.data.frame(x)) {
    return(x)
  }
  if (!is.null(reads)) {
    x <- .check_column_names(x, arg, reads, exempt)
  }
  ncols <- vapply(x, NCOL, integer(1))
  wide <- names(x)[ncols > 1L]
  if (length(wide) > 0L) {
    stop(
      sprintf(
        "each column of %s must hold one value per row. %s %s several columns",
        arg,
        paste(sQuote(wide), collapse = ", "),
        if (length(wide) == 1L) "has" else "have"
      ),
      call. = FALSE
    )
  }
  for (j in which(vapply(x, function(v) !is.null(dim(v)), logical(1)))) {
    x[[j]] <- if (is.data.frame(x[[j]])) x[[j]][[1L]] else as.vector(x[[j]])
  }
  x
}

#' Columns that each input table reads
#' @keywords internal
#' @noRd
.table_columns <- function(reads) {
  rates <- c("deff", "resp_rate", "eligibility_rate", "eligible_per_unit")
  spread <- c("p", "mean", "sd", "var")
  bounds <- c("min_n_stratum", "max_n_stratum", "take_all")
  target <- c("cv", "moe", "rmoe")
  stage <- function(...) {
    outer(c(...), 1:4, paste, sep = "_")
  }
  switch(
    reads,
    frame = c(
      c("stratum", "N", "alloc_measure", "unit_cost", "n_step"),
      c("max_weight", "min_weight"),
      c(bounds, spread, rates),
      stage("icc", "var_ratio", "N", "resp_rate", "take", "cost")
    ),
    measures = c(
      c("stratum", "name", spread, rates),
      stage("icc", "var_ratio", "resp_rate")
    ),
    targets = c("name", target, "domain", "level", "alpha", "df", "constraint"),
    objective = c("name", "domain", "level", "priority", "component"),
    twophase = c("stratum", "share", "unit_cost", "nu", bounds, spread, rates),
    indicators = c(
      c("name", spread, "r", "cv_num", "cv_den", "component_cor"),
      c(target, "alpha", "df", "prop_method", "unit_relvar", "n", "N"),
      c("n_1", "min_cases", "min_respondents", rates),
      stage("icc", "var_ratio", "N", "resp_rate", "take", "cost")
    )
  )
}

#' The known column that a name is close to, or `NA`
#'
#' Names are compared without case, dots and underscores, then by edit
#' distance: 1 from 5 letters, 2 from 8 letters.
#' @keywords internal
#' @noRd
.near_column <- function(name, known) {
  if (name %in% known || startsWith(name, ".") || nchar(name) < 2L) {
    return(NA_character_)
  }
  ## A single letter keeps its case, because `n` and `N` are two quantities.
  plain <- function(v) {
    v <- gsub("[._]", "", v)
    ifelse(grepl("^[A-Za-z][0-9]*$", v), v, tolower(v))
  }
  same <- known[plain(known) == plain(name)]
  if (length(same) > 0L) {
    return(same[[1L]])
  }
  known <- known[nchar(known) >= 5L & !grepl("[0-9]$", known)]
  if (nchar(name) < 5L || grepl("[0-9]$", name) || length(known) == 0L) {
    return(NA_character_)
  }
  d <- utils::adist(name, known)[1L, ]
  if (min(d) > (if (nchar(name) >= 8L) 2 else 1)) {
    return(NA_character_)
  }
  known[[which.min(d)]]
}

#' Warn for a column that looks like a mistyped one
#'
#' The table keeps a mark after a warning, so a refit does not repeat it.
#' @keywords internal
#' @noRd
.check_column_names <- function(x, arg, reads, exempt = NULL) {
  nms <- setdiff(names(x), exempt)
  if (reads != "indicators") {
    for (col in intersect(c("min_cases", "min_respondents"), nms)) {
      if (!all(is.na(x[[col]]))) {
        stop(
          sprintf(
            "'%s' in %s is not applied. n_multi() applies it, and %s sets a floor on a sample size here",
            col,
            arg,
            if (reads == "twophase") {
              "'min_n_stratum'"
            } else {
              "'min_n_stratum' or 'min_n_domain'"
            }
          ),
          call. = FALSE
        )
      }
    }
  }
  if (isTRUE(attr(x, "svyplan_names_checked"))) {
    return(x)
  }
  known <- .table_columns(reads)
  near <- vapply(nms, .near_column, "", known = known)
  near <- near[!is.na(near) & !near %in% nms]
  if (length(near) > 0L) {
    warning(
      sprintf(
        "column%s of %s not used: %s",
        if (length(near) > 1L) "s" else "",
        arg,
        paste(
          sprintf("%s (did you mean %s?)", sQuote(names(near)), sQuote(near)),
          collapse = ", "
        )
      ),
      call. = FALSE
    )
    attr(x, "svyplan_names_checked") <- TRUE
  }
  x
}

#' Columns of a joint frame that targets, objectives and floors name
#' @keywords internal
#' @noRd
.joint_domain_columns <- function(...) {
  tables <- Filter(is.data.frame, list(...))
  named <- lapply(tables, function(tab) as.character(tab[["domain"]]))
  unique(stats::na.omit(unlist(named)))
}

#' Unit relvariance of a proportion
#' @keywords internal
#' @noRd
.relvar_from_p <- function(p, unit_relvar) {
  if (!is.null(unit_relvar)) {
    stop("give 'p' or 'unit_relvar', not both", call. = FALSE)
  }
  check_proportion(p, "p")
  (1 - unname(p)) / unname(p)
}

#' Remove the unit relvariance of a profile, for a call that gives `p`
#' @keywords internal
#' @noRd
.drop_plan_relvar <- function(plan) {
  if (inherits(plan, "svyplan_profile")) {
    plan$defaults$unit_relvar <- NULL
  }
  plan
}

#' Refuse a margin of error in the single-indicator form
#' @keywords internal
#' @noRd
.stop_cluster_margin <- function(dots, fn) {
  hit <- intersect(c("moe", "rmoe"), names(dots))
  if (length(hit) > 0L) {
    stop(
      sprintf(
        "'%s' is a column of an indicator table, as in %s(data.frame(p = 0.3, %s = %s, icc_1 = 0.05), stage_cost = c(500, 50))",
        hit[1L],
        fn,
        hit[1L],
        if (hit[1L] == "moe") "0.05" else "0.15"
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Read the `icc` column of a two-stage indicator table as `icc_1`
#' @keywords internal
#' @noRd
.two_stage_icc <- function(x, stages, domains = NULL) {
  nms <- setdiff(names(x), domains)
  if (stages == 2L && "icc" %in% nms && !any(grepl("^icc_[0-9]+$", nms))) {
    names(x)[names(x) == "icc"] <- "icc_1"
  }
  x
}
