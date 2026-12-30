#' Design degrees of freedom
#'
#' Counts the nominal degrees of freedom of a planned design from its issued
#' units, as the planning counterpart of `survey::degf()`. The realized
#' degrees of freedom depend on the responding sample and on the variance
#' estimator of the analysis.
#'
#' @param x A `svyplan` result: a [n_cluster()] or
#'   [prec_cluster()] allocation, a [n_alloc()] or [prec_alloc()]
#'   allocation, a [strata_bound()] stratification, a [n_twophase()]
#'   allocation, or a single-indicator [n_prop()], [n_mean()] or
#'   [n_ratio()] size. `NULL` (default)
#'   counts from the components below.
#' @param ... Arguments passed to methods. An unused argument is an error.
#'
#' @return A `svyplan_df` object, a numeric scalar with the counts it was
#'   formed from. A `df` argument accepts it, [as.double()] returns the
#'   number alone, and `$strata` and `$domains` give the tables by stratum
#'   and by domain.
#'
#' @details
#' The degrees of freedom of a design-based variance estimator are the
#' number of independent units in it minus the number of constraints of the
#' design, for a stratified design the sampled units minus the strata. In a clustered design the units are the PSUs, not the
#' ultimate units, which is why a survey of 12,000 households in 300
#' clusters across 20 strata has 280 degrees of freedom rather than 11,999.
#'
#' The count given as `df` replaces the normal quantile by a `t` quantile,
#' and sets the Korn-Graubard interval, which widens as the count decreases.
#' It is the nominal first-stage count. The degrees of freedom of a particular
#' estimator, such as a Satterthwaite approximation combining several
#' variance components, differ from it. For an allocation, `method =
#' "satterthwaite"` gives that approximation (see "Satterthwaite degrees of
#' freedom").
#'
#' ## What is counted, by design
#'
#' | Design | Counted | df |
#' | --- | --- | --- |
#' | Unstratified element | units | \eqn{n - 1} |
#' | Unstratified cluster | PSUs | \eqn{m - 1} |
#' | Stratified element | units per stratum | \eqn{\sum_h n_h - H} |
#' | Stratified cluster | PSUs per stratum | \eqn{\sum_h m_h - H} |
#' | Zoned PSU register | PSUs per variance stratum | \eqn{\sum_h m_h - G} |
#' | Two-phase | phase-2 units per stratum | \eqn{\sum_h n_{2h} - H}{sum_h n_2h - H} |
#'
#' The counts are read from the integer solution a plan reports, never
#' from the continuous solution, since a degree of freedom is a unit that
#' will be fielded. They
#' are issued counts and are not adjusted for nonresponse. For an element
#' design, fewer respondents generally mean fewer degrees of freedom. For
#' a cluster design, element nonresponse need not change the PSU count,
#' but lost PSUs or PSUs with no responding domain members can reduce it.
#' The two-phase count is a phase-2 planning convention, not a derivation of
#' the degrees of freedom of the combined two-phase variance estimator.
#'
#' A stratum without sampling variance is left out of both terms. In
#' element mode a `take_all` stratum is a census and contributes nothing.
#' A cluster stratum that draws all of its `N_1` PSUs has no first-stage
#' sampling, so it is a census at that stage and contributes nothing. A
#' phase-2 `take_all` stratum still contributes, since the follow-up of
#' every phase-1 unit of a stratum does not remove the phase-1 sampling
#' variance.
#'
#' ## Per-domain degrees of freedom
#'
#' `$domains` applies the same nominal rule by domain. An allocation
#' defines a domain as a set of whole strata, so the df of a domain is the
#' contribution of those strata,
#' \eqn{\sum_{h \in d} m_h - H_d}{sum_(h in d) m_h - H_d}, and the values by
#' domain sum to the overall df when the domains partition the frame.
#'
#' An analytic domain across strata, such as an age group or sex, is not
#' counted. Its df is at most the design df, and the Korn-Graubard rule for
#' it (PSUs with domain members, minus the strata that contain them)
#' requires frame information that a plan does not contain.
#'
#' ## Satterthwaite degrees of freedom
#'
#' A stratified variance is a sum of stratum variances \eqn{v_h}, each
#' estimated on \eqn{\nu_h} degrees of freedom (units or PSUs, less one).
#' The Satterthwaite approximation to the degrees of freedom of the sum is
#' \deqn{\nu = \frac{(\sum_h v_h)^2}{\sum_h v_h^2/\nu_h}.}{nu = (sum_h v_h)^2 / sum_h (v_h^2 / nu_h).}
#' It lies between the smallest \eqn{\nu_h} and their sum, which is the
#' nominal count. It approaches the smallest when one stratum with few
#' units has most of the variance, which the nominal count does not reflect.
#' With `method = "satterthwaite"` the \eqn{v_h} are the shares of the
#' strata in the planned variance (`.share` in the allocation), so the value
#' is a planning figure and changes with the allocation. It is not rounded,
#' and `$strata` has the `.share` column it was formed from. The counts in
#' `$domains` stay nominal. A zoned register and a several-measure
#' allocation are an error, since neither has one share per stratum.
#'
#' ## Certainty PSUs, zones and single PSUs
#'
#' Certainty, or self-representing, PSUs contribute no between-PSU variance
#' and do not count toward the first-stage df. For a PSU register given to
#' [n_alloc_joint()] without certainty PSUs, `design_df()` counts the
#' remainder PSUs drawn (`.n_psu_draw`) minus the variance strata of the design.
#' These are the strata without zones, the zones at `n_psu_per_zone = 2`,
#' and the collapsed zones in `$psu$.variance_stratum` at
#' `n_psu_per_zone = 1`. Collapsed zones can combine strata, so a stratum
#' whose only zone is collapsed with a zone of another stratum has no df
#' and is marked `"collapsed"` in `$strata`. The df of each stratum is then
#' the count on that stratum alone, and the values by stratum need not sum
#' to the overall df. An allocation with certainty PSUs is an error,
#' because the combination of their within-PSU variance with the other
#' strata requires a degrees-of-freedom convention that `design_df()` does
#' not define. In other inputs, certainty PSUs that are not recorded can
#' make the nominal first-stage count too large.
#'
#' A sampled stratum with a single PSU, a lonely PSU in the sense of the
#' \pkg{survey} package, gives no within-stratum variance estimate. Its
#' contribution is zero, `$strata` marks it `"singleton"`, and a warning
#' of class `svyplan_warning_lonely_psu` names the stratum. In an element
#' design, a stratum whose population is one unit is marked `"census"`
#' instead, without a warning, when its planned variance is zero. A stratum
#' without units, such as a two-phase stratum without a phase-2 sample, is
#' marked `"unsampled"` and is not counted among the strata. A small
#' positive df is reported without a warning.
#'
#' @references
#' Valliant, R., Dever, J. A., and Kreuter, F. (2018). *Practical Tools for
#' Designing and Weighting Survey Samples*, 2nd ed. Springer. Chapter 3.
#'
#' Korn, E. L. and Graubard, B. I. (1998). Confidence intervals for
#' proportions with small expected number of positive counts estimated from
#' survey data. *Survey Methodology*, 24(2), 193--201.
#'
#' @family design input functions
#' @seealso [design_effect()] for the design effect of a plan, [n_prop()]
#'   and [n_mean()], which accept the result as `df`, and [varcomp()] for
#'   the components of a clustered plan.
#'
#' @examples
#' # A stratified cluster allocation: PSUs minus strata
#' frame <- data.frame(
#'   stratum = c("a", "b", "c"),
#'   N       = c(12000, 30000, 8000),
#'   sd      = c(5, 8, 3),
#'   mean    = c(10, 20, 5),
#'   icc_1 = 0.05,
#'   take_2 = 12
#' )
#' alloc <- n_alloc(frame, n = 3000)
#' design_df(alloc)
#' design_df(alloc)$strata
#'
#' # As the df of a sizing function
#' n_prop(p = 0.02, moe = 0.01, method = "beta", df = design_df(alloc))
#'
#' # A small stratum with most of the variance brings the Satterthwaite
#' # value close to its count
#' skewed <- data.frame(
#'   stratum = c("a", "b"),
#'   N = c(500, 50000),
#'   sd = c(200, 5),
#'   mean = c(1000, 20)
#' )
#' fit <- n_alloc(skewed, n = 400, alloc = "proportional")
#' design_df(fit)
#' design_df(fit, method = "satterthwaite")
#'
#' # From counts, without a plan
#' design_df(n_psu = 300, n_strata = 20)
#'
#' # A PSU register cut into zones: PSUs minus zones
#' register <- data.frame(stratum = "A", N = rep(1000, 100))
#' zoned <- n_alloc_joint(
#'   data.frame(stratum = "A", N = 100000, take_2 = 10),
#'   measures = data.frame(stratum = "A", name = "y", p = 0.5, icc_1 = 0.05),
#'   targets = data.frame(name = "y", cv = 0.08),
#'   psu = register, n_psu_per_zone = 2
#' )
#' design_df(zoned)
#'
#' @export
design_df <- function(x = NULL, ...) {
  # With no object to dispatch on, UseMethod() would dispatch on the first
  # element of ..., which here is a count, not an object.
  if (missing(x) || is.null(x)) {
    return(design_df.default(NULL, ...))
  }
  UseMethod("design_df")
}

#' @describeIn design_df Counts from the numbers of the design, `n_psu`
#'   for a clustered design or `n` for an element design, with `n_strata`
#'   for a stratified design.
#'
#' @param n_psu Number of PSUs that the design selects, over all strata.
#' @param n_strata Number of strata, default 1 (unstratified).
#' @param n Number of ultimate units, for an element design. Exactly one of
#'   `n` and `n_psu` is given.
#'
#' @export
design_df.default <- function(
  x = NULL,
  ...,
  n_psu = NULL,
  n_strata = 1,
  n = NULL
) {
  .check_unused_dots(...)
  if (!is.null(x)) {
    stop(
      "'x' must be a svyplan result or NULL. Pass the counts by name (n_psu or n, with n_strata)",
      call. = FALSE
    )
  }
  if (is.null(n_psu) == is.null(n)) {
    stop(
      "supply exactly one of 'n_psu' (a clustered design) or 'n' (an element design)",
      call. = FALSE
    )
  }
  stage <- if (is.null(n_psu)) "element" else "psu"
  units <- n_psu %||% n
  check_count(units, if (stage == "psu") "n_psu" else "n")
  check_count(n_strata, "n_strata")
  if (n_strata > units) {
    stop(
      sprintf(
        "'n_strata' (%g) cannot exceed the %d units counted",
        n_strata,
        as.integer(units)
      ),
      call. = FALSE
    )
  }
  .df_result(units - n_strata, units, n_strata, stage)
}

#' @describeIn design_df Counts the PSUs that a [n_cluster()] allocation
#'   selects, as one unstratified design. With `domains`, each domain is a
#'   separate sample and counts as a stratum,
#'   \eqn{\sum_d m_d - D}{sum_d m_d - D}, and `$domains` gives the counts by
#'   domain.
#' @export
design_df.svyplan_cluster <- function(x, ...) {
  .check_unused_dots(...)
  if (is.data.frame(x$domains)) {
    return(.df_cluster_domains(x))
  }
  n_psu <- x$n[[1L]]
  .df_result(n_psu - 1, n_psu, 1L, "psu")
}

#' @describeIn design_df Counts the PSUs of a [prec_cluster()] result, or
#'   the stratum counts of a [prec_alloc()] result as for an allocation. A
#'   precision result contains the counts given to it, not the integer
#'   solution of a plan, so counts that are not whole are an error, stratum
#'   sizes on an element frame and PSU counts on a cluster frame. A
#'   [prec_alloc_joint()] result is also an error.
#' @export
design_df.svyplan_prec <- function(x, ...) {
  if (x$type %in% c("alloc", "alloc_joint")) {
    .df_prec_alloc_counts(x)
    return(design_df.svyplan_alloc(x, ...))
  }
  .check_unused_dots(...)
  if (!identical(x$type, "cluster")) {
    stop(
      sprintf(
        "design_df() counts the units of a cluster or allocation precision result; this is a '%s' result. Pass its size by name with design_df(n = ...)",
        x$type
      ),
      call. = FALSE
    )
  }
  if (!is.null(x$params$indicators)) {
    stop(
      "design_df() counts the units of a single-indicator cluster precision result; call design_df() on the n_cluster() plan instead",
      call. = FALSE
    )
  }
  n_psu <- x$params$n[[1L]]
  if (abs(n_psu - round(n_psu)) > 1e-9) {
    stop(
      sprintf(
        paste(
          "this precision result has n_psu = %s, a continuous count,",
          "and degrees of freedom count PSUs that will be fielded; pass",
          "whole stage sizes to prec_cluster(), or call design_df() on",
          "the plan, which has its integer solution"
        ),
        format(signif(n_psu, 6))
      ),
      call. = FALSE
    )
  }
  n_psu <- round(n_psu)
  .df_result(n_psu - 1, n_psu, 1L, "psu")
}

#' Refuse a precision allocation whose counts are not a fielded design
#'
#' A joint result's `$detail` holds its constraints, not stratum
#' counts. A classic result with fractional counts holds the whole columns
#' of its own rounding, which need not be the plan's integer solution.
#' @keywords internal
#' @noRd
.df_prec_alloc_counts <- function(x) {
  if (identical(x$type, "alloc_joint") || !is.null(x$params[["measures"]])) {
    stop(
      paste(
        "a joint prec_alloc_joint() result reports its constraints, not",
        "a count per stratum; call design_df() on the allocation, or",
        "pass the counts by name with design_df(n = ..., n_strata = ...)",
        "or design_df(n_psu = ..., n_strata = ...)"
      ),
      call. = FALSE
    )
  }
  cluster <- !is.null(x$detail[[".n_1"]])
  units <- if (cluster) x$detail$.n_1 else x$detail$n
  if (any(abs(units - round(units)) > 1e-9)) {
    stop(
      sprintf(
        paste(
          "this precision result has %s counts that are not whole, and",
          "degrees of freedom count units that will be fielded; pass",
          "whole counts to prec_alloc(), or call design_df() on the",
          "allocation, which has its integer solution"
        ),
        if (cluster) "PSU" else "stratum"
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Degrees of freedom of a cluster plan whose domains are separate samples
#' @keywords internal
#' @noRd
.df_cluster_domains <- function(x) {
  dom <- x$domains
  cols <- x$params$domain_cols
  stage1_col <- names(x$n)[1L]
  units <- as.numeric(dom[[stage1_col]])
  N_1 <- unname(attr(x, "psu_population"))
  census <- if (length(N_1) == length(units)) {
    !is.na(N_1) & units >= N_1
  } else {
    rep(FALSE, length(units))
  }
  per <- ifelse(census, 0, pmax(units - 1, 0))
  status <- ifelse(census, "census", ifelse(units <= 1, "singleton", "ok"))
  label <- do.call(paste, c(unname(as.list(dom[cols])), sep = "/"))
  .warn_singleton_strata(label[status == "singleton"], "psu")
  domains_tab <- dom[cols]
  domains_tab$.n_units <- units
  domains_tab$.df <- per
  domains_tab$.status <- status
  rownames(domains_tab) <- NULL
  strata_tab <- data.frame(
    stratum = label,
    n_units = units,
    df = per,
    .status = status,
    stringsAsFactors = FALSE
  )
  .df_result(
    sum(per),
    sum(units[!census]),
    sum(!census),
    "psu",
    strata = strata_tab,
    domains = domains_tab
  )
}

#' @param method For an allocation, `"nominal"` (default) counts the units
#'   minus the strata, and `"satterthwaite"` weights each stratum by its
#'   share of the planned variance. See "Satterthwaite degrees of freedom".
#' @describeIn design_df Counts the units or PSUs of an [n_alloc()] or
#'   [n_alloc_joint()] allocation, by stratum and by domain.
#' @export
design_df.svyplan_alloc <- function(
  x,
  ...,
  method = c("nominal", "satterthwaite")
) {
  .check_unused_dots(...)
  method <- match.arg(method)
  if (!is.null(x$params$psu) && any(x$psu$.certainty)) {
    stop(
      paste(
        "design_df() does not accept allocations containing certainty PSUs,",
        "whose within-PSU variance contributions require a",
        "degrees-of-freedom convention that is not defined"
      ),
      call. = FALSE
    )
  }
  if (!is.null(x$psu[[".zone"]])) {
    if (identical(method, "satterthwaite")) {
      stop(
        "method = \"satterthwaite\" weights strata by their variance shares, and a zoned register's variance strata cut across the design strata. Use the nominal count",
        call. = FALSE
      )
    }
    return(.df_zoned(x))
  }
  detail <- x$detail
  parts <- .df_alloc_parts(detail)
  if (identical(parts$stage, "element")) {
    parts$census <- parts$census |
      (.df_whole_unit(parts$units, detail$N, x$params[["fpc"]]) &
        .df_no_variance(x))
  }
  out <- .df_stratified(parts, x, .df_domain_idx(x))
  if (identical(method, "satterthwaite")) {
    out <- .df_satterthwaite(out, detail[[".share"]], parts$census)
  }
  out
}

#' @describeIn design_df Counts the units of a single-indicator [n_prop()],
#'   [n_mean()] or [n_ratio()] size. A multi-indicator, change or pooled
#'   result is an error.
#' @export
design_df.svyplan_n <- function(
  x,
  ...,
  method = c("nominal", "satterthwaite")
) {
  .check_unused_dots(...)
  method <- match.arg(method)
  if (identical(x$type, "multi")) {
    stop(
      "a multi-indicator result sizes several indicators against one design; count that design with design_df() on the allocation or pass the counts by name",
      call. = FALSE
    )
  }
  if (x$type %in% c("change", "pooled")) {
    stop(
      sprintf(
        paste(
          "a '%s' size counts units on more than one occasion, which",
          "design_df() cannot read as one sample; pass each occasion's",
          "count by name with design_df(n = ...)"
        ),
        x$type
      ),
      call. = FALSE
    )
  }
  if (identical(method, "satterthwaite")) {
    stop(
      "method = \"satterthwaite\" weights strata by their variance shares, and a single size has one stratum, where it equals the nominal count. Use the default",
      call. = FALSE
    )
  }
  units <- x$n
  .df_result(units - 1, units, 1L, "element")
}

#' Satterthwaite degrees of freedom from the strata's variance shares
#'
#' `nu = (sum v_h)^2 / sum(v_h^2 / nu_h)` needs the stratum variances only up
#' to a common scale, so the shares of the planned variance serve. A stratum
#' carrying variance on one unit has no degrees of freedom and takes the
#' whole count to zero, as the nominal count warns.
#' @keywords internal
#' @noRd
.df_satterthwaite <- function(nominal, share, census) {
  if (is.null(share)) {
    stop(
      "method = \"satterthwaite\" weights strata by their shares of one variance, which a several-measure allocation does not have. Use the nominal count",
      call. = FALSE
    )
  }
  tab <- attr(nominal, "strata", exact = TRUE)
  keep <- !census & !is.na(share) & share > 0
  if (!any(keep)) {
    stop(
      "the allocation has no sampling variance, so there are no variance shares to weight",
      call. = FALSE
    )
  }
  nu_h <- pmax(tab$n_units[keep] - 1, 0)
  df <- sum(share[keep])^2 / sum(share[keep]^2 / nu_h)
  tab$.share <- share
  .new_svyplan_df(
    df,
    attr(nominal, "n_units", exact = TRUE),
    attr(nominal, "n_strata", exact = TRUE),
    attr(nominal, "stage", exact = TRUE),
    strata = tab,
    domains = attr(nominal, "domains", exact = TRUE),
    method = "satterthwaite",
    nominal = as.double(nominal)
  )
}

#' @describeIn design_df Counts a [strata_bound()] stratification, whose
#'   strata are element strata and whose take-all strata are censuses.
#' @export
design_df.svyplan_strata <- function(x, ...) {
  .check_unused_dots(...)
  tab <- x$strata
  if (is.null(tab) || is.null(tab[["n"]])) {
    stop(
      "this stratification has no allocation to count; supply 'n' or 'cv' to strata_bound()",
      call. = FALSE
    )
  }
  units <- as.numeric(tab[["n_int"]] %||% tab$n)
  parts <- list(
    stratum = as.character(tab$stratum),
    units = units,
    census = .df_take_all(tab) |
      .df_whole_unit(units, tab$N, fpc = "unit"),
    stage = "element"
  )
  .df_stratified(parts, x, NULL)
}

#' @describeIn design_df Counts the phase-2 units of a [n_twophase()]
#'   allocation. A take-all phase-2 stratum still has the phase-1 sampling
#'   variance, so it contributes as any other stratum.
#' @export
design_df.svyplan_twophase <- function(x, ...) {
  .check_unused_dots(...)
  detail <- x$detail
  parts <- list(
    stratum = as.character(detail$stratum),
    units = as.numeric(detail$.n_issued),
    census = rep(FALSE, nrow(detail)),
    stage = "element"
  )
  .df_stratified(parts, x, NULL)
}

#' Stratum labels, whole-unit counts, and censuses of an allocation
#'
#' An element census is a `take_all` stratum, and a cluster census a stratum
#' that draws every PSU.
#' @keywords internal
#' @noRd
.df_alloc_parts <- function(detail) {
  register <- !is.null(detail[[".n_psu_draw"]])
  cluster <- register || !is.null(detail[[".n_1"]])
  if (cluster) {
    units <- as.numeric(
      if (register) detail$.n_psu_draw else .whole_count(detail$.n_1)
    )
    # Only a stratum that draws every PSU loses its first-stage df.
    census <- if (register) {
      rep(FALSE, nrow(detail))
    } else {
      .psu_census(units, detail$N_1)
    }
  } else {
    units <- as.numeric(.whole_count(detail[[".n"]] %||% detail$n))
    census <- .df_take_all(detail)
  }
  list(
    stratum = as.character(detail$stratum),
    units = units,
    census = census,
    stage = if (cluster) "psu" else "element"
  )
}

#' Count a zoned register plan by its variance strata
#'
#' A stratum whose zone is collapsed with another stratum's can show no degree of
#' freedom of its own, as `survey::degf()` counts it.
#' @keywords internal
#' @noRd
.df_zoned <- function(x) {
  stratum <- as.character(x$detail$stratum)
  units <- as.numeric(x$detail$.n_psu_draw)
  tab <- x$psu[!is.na(x$psu$.zone), , drop = FALSE]
  if (
    is.null(tab[[".variance_stratum"]]) && isTRUE(x$params$n_psu_per_zone == 1)
  ) {
    stop(
      "design_df() requires the column '.variance_stratum' in '$psu' of a plan with n_psu_per_zone = 1. Rebuild the plan with n_alloc_joint()",
      call. = FALSE
    )
  }
  vstratum <- if (is.null(tab[[".variance_stratum"]])) {
    .collision_free_key(tab$stratum, tab$.zone)
  } else {
    as.character(tab[[".variance_stratum"]])
  }
  vstrata_of <- function(h) unique(vstratum[tab$stratum %in% h])
  n_variance_strata <- vapply(
    stratum,
    function(h) length(vstrata_of(h)),
    numeric(1)
  )
  per_stratum <- pmax(units - n_variance_strata, 0)
  shared <- vapply(
    stratum,
    function(h) {
      any(tab$stratum[vstratum %in% vstrata_of(h)] != h)
    },
    logical(1)
  )
  status <- ifelse(
    per_stratum > 0,
    "ok",
    ifelse(shared, "collapsed", "singleton")
  )
  .warn_singleton_strata(stratum[status == "singleton"], "psu")

  strata_tab <- data.frame(
    stratum = stratum,
    n_units = units,
    n_variance_strata = n_variance_strata,
    df = per_stratum,
    .status = status,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
  n_vstrata <- length(unique(vstratum))
  .df_result(
    sum(units) - n_vstrata,
    sum(units),
    n_vstrata,
    "psu",
    strata = strata_tab
  )
}

#' Take-all flags of a stratum table, absent meaning none
#' @keywords internal
#' @noRd
.df_take_all <- function(tab) {
  flag <- tab[["take_all"]]
  if (is.null(flag)) rep(FALSE, nrow(tab)) else as.logical(flag)
}

#' Strata whose population is one unit, selected
#' @keywords internal
#' @noRd
.df_whole_unit <- function(units, N, fpc) {
  units >= 1 & N <= 1 & !identical(fpc, "none")
}

#' Strata without variance when all their units are selected
#'
#' With one indicator, the planned share of the variance is zero. With several,
#' each measure of the stratum has a zero variance or a full response.
#' @keywords internal
#' @noRd
.df_no_variance <- function(x) {
  p <- x$params
  if (is.null(p$measures)) {
    share <- x$detail[[".share"]]
    return(is.na(share) | share == 0)
  }
  measures <- p$measures
  frame <- p$frame
  stratum <- as.character(x$detail$stratum)
  m_stratum <- as.character(measures$stratum)
  row_value <- function(name) {
    .joint_row_value(name, measures, frame, p[[name]] %||% 1)
  }
  N <- x$detail$N[match(m_stratum, stratum)]
  per_unit <- row_value("eligible_per_unit")
  values <- .joint_measure_values(measures, N, per_unit, p$fpc)
  one_unit <- .one_eligible_unit(N, per_unit, p$fpc)
  varies <- values$var > 0 & !(values$has_p & one_unit)
  !stratum %in% m_stratum[varies & row_value("resp_rate") < 1]
}

#' The domain-to-stratum mapping an allocation carries, if any
#'
#' Stored by [n_alloc()] as row indices into its own detail table, which is
#' the only exact statement of which strata a domain is made of. The domain
#' identifier columns do not survive into the detail table on their own.
#' @keywords internal
#' @noRd
.df_domain_idx <- function(x) {
  idx <- x$params$domain_idx
  if (is.null(idx) || length(idx) == 0L) NULL else idx
}

#' Assemble a stratified count into its result
#' @keywords internal
#' @noRd
.df_stratified <- function(parts, x, domain_idx) {
  units <- parts$units
  census <- parts$census
  contrib <- !census & units > 0
  status <- ifelse(
    census,
    "census",
    ifelse(units == 0, "unsampled", ifelse(units <= 1, "singleton", "ok"))
  )
  per_stratum <- ifelse(contrib, pmax(units - 1, 0), 0)

  strata_tab <- data.frame(
    stratum = parts$stratum,
    n_units = units,
    df = per_stratum,
    .status = status,
    stringsAsFactors = FALSE
  )
  if (!is.null(domain_idx)) {
    strata_tab <- .add_domain_keys(strata_tab, x)
  }
  .warn_singleton_strata(
    .stratum_labels(strata_tab)[status == "singleton"],
    parts$stage
  )

  domains_tab <- NULL
  if (!is.null(domain_idx)) {
    rows <- lapply(seq_along(domain_idx), function(i) {
      idx <- domain_idx[[i]]
      keep <- idx[contrib[idx]]
      row <- .df_domain_values(x, i)
      row$.n_units <- sum(units[keep])
      row$.df <- max(sum(units[keep]) - length(keep), 0)
      row$.status <- if (length(keep) == 0L) {
        "census"
      } else if (row$.df == 0) {
        "singleton"
      } else {
        "ok"
      }
      row
    })
    domains_tab <- do.call(rbind, rows)
    rownames(domains_tab) <- NULL
  }

  .df_result(
    sum(per_stratum),
    sum(units[contrib]),
    sum(contrib),
    parts$stage,
    strata = strata_tab,
    domains = domains_tab
  )
}

#' Identifier columns of one domain, as a one-row frame
#' @keywords internal
#' @noRd
.df_domain_values <- function(x, i) {
  dom <- x$domains
  cols <- x$params$domain_cols
  if (is.null(dom) || length(cols) == 0L || !all(cols %in% names(dom))) {
    return(data.frame(row.names = 1L)[, 0L, drop = FALSE])
  }
  dom[i, cols, drop = FALSE]
}

#' Warn once, naming the strata that hold a single primary unit
#'
#' A stratum with one PSU supports no within-stratum variance estimate at
#' all, which is a defect in the design rather than a small number to weigh
#' up, and it is the only case here that warrants a condition.
#' @keywords internal
#' @noRd
.warn_singleton_strata <- function(labels, stage = "psu") {
  if (length(labels) == 0L) {
    return(invisible(NULL))
  }
  many <- length(labels) > 1L
  warning(warningCondition(
    sprintf(
      "%s %s %s a single %s, so no within-stratum variance can be estimated there. Draw at least two %ss there, or collapse %s with a neighboring stratum",
      if (many) "strata" else "stratum",
      paste0("'", labels, "'", collapse = ", "),
      if (many) "each have" else "has",
      if (identical(stage, "psu")) "PSU" else "unit",
      if (identical(stage, "psu")) "PSU" else "unit",
      if (many) "each" else "it"
    ),
    class = "svyplan_warning_lonely_psu"
  ))
  invisible(NULL)
}

#' Strata that draw every PSU of the frame, none when the frame gives no
#' PSU count
#' @keywords internal
#' @noRd
.psu_census <- function(units, N_1) {
  if (is.null(N_1)) rep(FALSE, length(units)) else units >= N_1
}

#' Warn when a whole design rests on a single primary unit
#'
#' The unstratified counterpart of a singleton stratum: one PSU leaves no
#' between-PSU variance to estimate anywhere in the design, so the plan is
#' not one a variance estimator can be run on. A design that takes every
#' PSU of the population is a first-stage census and gives no warning.
#' @keywords internal
#' @noRd
.warn_single_psu <- function(n_psu, N_1 = NULL) {
  if (length(n_psu) != 1L || !is.finite(n_psu) || n_psu > 1) {
    return(invisible(NULL))
  }
  if (is.numeric(N_1) && length(N_1) == 1L && isTRUE(n_psu >= N_1)) {
    return(invisible(NULL))
  }
  warning(warningCondition(
    "the design selects a single PSU, so no between-PSU variance can be estimated. Raise the budget, the PSU count, or the number of stages",
    class = "svyplan_warning_lonely_psu"
  ))
  invisible(NULL)
}

#' Evaluate an expression without its lonely-PSU warnings
#' @keywords internal
#' @noRd
.muffle_lonely_psu <- function(expr) {
  withCallingHandlers(
    expr,
    svyplan_warning_lonely_psu = function(w) invokeRestart("muffleWarning")
  )
}

#' Finish a count into a svyplan_df, refusing an exhausted design
#' @keywords internal
#' @noRd
.df_result <- function(
  df,
  n_units,
  n_strata,
  stage,
  strata = NULL,
  domains = NULL
) {
  if (df < 0) {
    stop(
      "the design has fewer sampled units than strata, so its variance estimator has no degrees of freedom",
      call. = FALSE
    )
  }
  .new_svyplan_df(
    df,
    n_units,
    n_strata,
    stage,
    strata = strata,
    domains = domains,
    method = "nominal"
  )
}
