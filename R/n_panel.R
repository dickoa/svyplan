#' Recruitment size for a panel that loses units between waves
#'
#' Computes the number of units to recruit so that a panel still has a
#' required responding sample after several waves of attrition, for a fixed
#' panel followed to a given wave or for a rotating panel at equilibrium. The
#' requirement and the estimand come from an existing sizing or precision
#' result.
#'
#' @param target A `svyplan_n` or `svyplan_prec` result for a mean, a
#'   proportion or a ratio of totals, from [n_mean()], [n_prop()],
#'   [n_ratio()], [prec_mean()], [prec_prop()] or [prec_ratio()]. It gives
#'   the responding sample the panel must have and the estimand whose
#'   precision is reported at every wave. Its own `resp_rate` is removed
#'   first, so the requirement is a count of respondents and no response is
#'   counted twice. Only the `resp_rate` of the panel applies at
#'   recruitment. When the two differ, the rate of the target is reported as
#'   unused, at the call and in `summary()`. Clustered, allocation,
#'   multi-indicator, multidomain, change and two-phase results are an
#'   error, because their stage or occasion sizes are not one responding
#'   count.
#' @param retention Conditional retention, one value per wave transition,
#'   each in (0, 1\]. `retention[j]` is the share of wave `j` respondents who
#'   respond again at wave `j + 1`. Its length plus one is the number of
#'   waves in a unit's life, so a five-wave panel takes four values.
#' @param ... An unused argument is an error.
#' @param resp_rate Response rate among eligible units at recruitment, wave 1,
#'   in (0, 1\], `1` by default. It is separate from `retention` because the
#'   first wave has most of the loss of a panel, and an average rate over
#'   the waves would give too small an issue. The nonresponse section of
#'   [svyplan-package] defines the rate and what the adjustment assumes.
#' @param eligibility_rate Share of issued units in scope at recruitment, such
#'   as dwellings found occupied, in (0, 1\], 1 by default. Units leaving
#'   scope after wave 1 enter `retention`. It converts respondents to issued
#'   units only. With a finite `N`, the precision of each wave is computed
#'   on the population of the target, `N` times the eligibility rate of the
#'   target, against which its respondent requirement was solved.
#' @param design `"fixed"` for one cohort followed across its waves, or
#'   `"rotating"` for equal cohorts entering every period and leaving at
#'   the end of their life. The two return different quantities, described
#'   under Value. It names the panel type, and a `survey.design` or a
#'   [svyplan()] object is an error.
#' @param target_wave The wave at which the target must be met, defaulting
#'   to the last. A precision can be reached at wave 3 of a five-wave panel,
#'   and waves 4 and 5 are still reported. It must be absent for a rotating
#'   design, whose target is a period rather than a wave.
#' @param assurance Probability in (0, 1), or `NULL` (default). The
#'   recruitment above is an expected-value calculation, which does not
#'   guarantee that the target will be reached. The shortfall probability
#'   depends on the response distribution and on integer rounding. With a
#'   level, the result also gives the recruitment for which the required
#'   respondents arrive with at least that probability. It is an error for a
#'   target with `eligible_per_unit` other than 1, as Details explains.
#'
#' @param start How the cohorts of a rotating design are introduced, or
#'   `NULL` (default). `"gradual"` recruits one cohort a period, so the
#'   design fills over a life (Lynn, 2012, gradual start). `"immediate"`
#'   selects one cohort for every place in the life at the first period,
#'   each at its own wave and at its first visit, so the sample is full at
#'   once. Either value adds the respondents and the precision of each
#'   period of the start-up until equilibrium. The default reports no
#'   start-up, and the recruitment is the same with either value. An error
#'   for a fixed panel, which recruits one cohort.
#' @param rotation The rotation of the cohorts of a rotating design, a
#'   [design_rotation()] result or any input it accepts, such as `"2-2-2"`.
#'   `NULL` (default) is a life without a break, one period per wave. A
#'   unit is interviewed at every in-sample period, so the rotation has one
#'   more in-sample period than `retention` has values, and its in-sample
#'   entries are all 1, as the section on a life with a gap describes. An
#'   error for a fixed panel.
#'
#' @return A `svyplan_panel` object, with `$solved` naming the direction it
#'   was solved in. [prec_panel()] returns the same class with `$solved`
#'   absent, since it solves for nothing. Fields:
#' \describe{
#'   \item{`n_issued`}{Fixed panels only. Units to issue to the one cohort.}
#'   \item{`n_entrants`, `n_in_sample`, `n_cohorts`}{Rotating panels only.
#'     Entrants per period at equilibrium, the units in sample across every
#'     live cohort, and the number of those cohorts. The first two are
#'     different budget lines, hence the two fields. For a life without a
#'     gap, `n_in_sample` is also the cumulative recruitment that reaches the
#'     full sample, whether the cohorts start at once or over the first
#'     `n_cohorts` periods. With a gap, cohorts out of sample are also held,
#'     so that recruitment is `n_held`, reached after `length(rotation)`
#'     periods.}
#'   \item{`n_held`, `rotation`}{Rotating panels only. The units selected
#'     and not yet past their last interview, those out of sample in a gap
#'     included, and the rotation they follow. `n_held` equals
#'     `n_in_sample` for a life without a break, and a finite population
#'     must contain it.}
#'   \item{`n_target`}{The responding sample the target requires. Counts
#'     sampled units, as `n_resp` and the `n_resp` of each wave do. A target
#'     with `eligible_per_unit` has that many eligible units per responding
#'     unit on average, and its precision is computed on that product.}
#'   \item{`n_resp`}{The responding sample the design delivers where the
#'     target is stated, at `target_wave` for a fixed panel and over all the
#'     live cohorts for a rotating one. `se`, `moe`, `cv` and `rmoe` are
#'     computed on it.}
#'   \item{`n_assured`, `assured_feasible`}{Recruitment meeting the target
#'     with probability at least `assurance`, when a level was given, and
#'     whether a finite population contains it, as Details describes.}
#'   \item{`se`, `moe`, `cv`, `rmoe`}{Precision of the embedded estimand at
#'     `n_resp`. For a fixed panel sized in the usual direction these
#'     reproduce the target's own precision exactly.}
#'   \item{`waves`}{One row per wave of the life of a unit, with the
#'     conditional `retention` into the wave, `resp_prob`, the probability
#'     that an issued unit is in scope and responds at that wave (\eqn{q_w}
#'     in Details), `loss_share`, the share of the loss over the whole life
#'     that occurs at the wave, the expected respondents `n_resp`, and the
#'     precision of an estimate from those respondents only. For a rotating
#'     design, the rows are the cohorts alive at one period, and `n_resp`
#'     sums to the sample of the period.}
#'   \item{`start`, `periods`, `period_visits`}{Present when `start` was
#'     given. `periods` has one row per period of the start-up and one past
#'     equilibrium, with the entrants, the units in sample, the expected
#'     respondents, their precision, and `equilibrium`, which marks the
#'     period from which the design has one cohort at every wave. That is
#'     the composition rather than the count. When no wave loses a unit, the
#'     counts are equal from the first period, but the composition is not.
#'     `period_visits` has one row per period and `visit`, the interview
#'     count of a cohort, on which its retention depends. It shows the
#'     composition behind the precision of each period.}
#'   \item{`target`}{The embedded object, unchanged.}
#'   \item{`continuous`}{The plan at the recruitment before rounding,
#'     without assurance, under the names above (`n_issued` or `n_entrants`,
#'     `n_in_sample`, `n_held`, `n_resp`, `se`, `moe`, `cv`, `rmoe`,
#'     `waves`, `periods`, `period_visits`). When the whole recruitment
#'     exceeds a finite population, only this solution exists and the
#'     fields above are `NA`.}
#' }
#'
#' @details
#' Writing \eqn{e} for `eligibility_rate`, \eqn{r} for `resp_rate` and
#' \eqn{c_j} for `retention[j]`, the probability that a unit approached at
#' recruitment is in scope and still responding at wave \eqn{w} is
#'
#' \deqn{q_w = e\,r \prod_{j < w} c_j,}{q_w = e * r * prod_(j < w) c_j,}
#'
#' and the two designs invert it differently:
#'
#' \deqn{\text{fixed: } n_{\text{issued}} = n_{\text{target}} / q_w,
#'       \qquad
#'       \text{rotating: } n_{\text{entrants}} =
#'       n_{\text{target}} / \sum_{s} q_s.}{fixed: n_issued = n_target / q_w,
#'       and rotating: n_entrants = n_target / sum_s q_s.}
#'
#' Both are exact expected values under the stated rates. They are
#' different quantities, kept in separate fields. The fixed figure is the
#' whole issue to one cohort, and the rotating figure is the number that
#' enters at each period, with `n_in_sample` the separate line for the
#' units of every live cohort at one period.
#'
#' A rotating panel combines every live cohort at one period, so with
#' \eqn{m} entrants per period its responding sample is
#' \eqn{m \sum_s q_s}{m * sum_s q_s} rather than the count of one cohort at
#' its last wave. In the example below, the two differ by a factor above
#' five.
#'
#' ## Where a panel loses its sample
#'
#' `waves$loss_share` divides the loss over the whole life among the waves.
#' It is usually concentrated at recruitment, 61 percent of it in the
#' example below, the reason for `resp_rate` and `retention` being separate
#' arguments rather than one average rate.
#'
#' ## Bringing a rotating design up to equilibrium
#'
#' The recruitment of a rotating design describes it at equilibrium (Lynn,
#' 2012), reached once one cohort is at every wave of the life. The way to
#' reach it is a design decision, and `start` reports the result of each
#' choice in the start-up periods before it (Kalton, 2009).
#'
#' A **gradual** start recruits one cohort a period, so the sample grows
#' over a full life before it reaches equilibrium. An **immediate** start
#' selects one cohort for every place in the life at the first period. Each
#' is at its own wave of the pattern and at its first visit, and together
#' they form the whole sample from the first period.
#' [design_overlap()] gives the same mature membership-overlap profile under
#' either start. During a gradual start, realized overlap is higher until
#' every life stage is represented because no full set of cohorts has yet
#' rotated through. The tables `periods` and `period_visits` therefore
#' describe both the early membership mix and its response and precision
#' path.
#'
#' An immediate start is **not** at equilibrium at its first period,
#' although it has the full sample in the field. Every unit there is at its
#' first visit, so that period has
#'
#' \deqn{R_1 - m \sum_s q_s = m \sum_s (q_1 - q_s) \ge 0,}{
#'       R_1 - m sum_s q_s = m sum_s (q_1 - q_s) >= 0,}
#'
#' at least as many respondents as the design has at any later period, and
#' strictly more as soon as a wave retains less than all of the one before.
#' The two are equal when every `retention` is 1, for any `resp_rate`,
#' since it cancels from both sides. Otherwise the early precision is
#' temporarily better. In the example below, the first period has 1,172
#' respondents against 1,001 at equilibrium, `moe` 0.0286 against 0.0310,
#' and the count decreases as the interview mix matures. A gradual start
#' approaches the same figure from below. With either start, the early
#' periods have a different response composition from the rest of the
#' series, which `period_visits` shows and which nonresponse weighting must
#' take into account.
#'
#' ## A life with a gap
#'
#' `waves` counts interviews, not periods. Under `rotation = "2-2-2"` a
#' unit is interviewed at periods 1, 2, 5 and 6 of a six-period life, so
#' `retention` takes three values. The equilibrium is that of an unbroken
#' four-wave life, with the same entrants, the same four cohorts in sample
#' and the same precision. The loss across the gap belongs in the retention
#' value that crosses it, `retention[2]` here.
#'
#' The rotation changes two things. Six cohorts are held at a period,
#' two of them out of sample, which is `n_held`. The start-up follows the
#' rotation. An immediate start covers every stage of the life at the first
#' period, and a cohort covering a stage out of sample is selected then and
#' first interviewed when the rest of its life returns to sample. Its
#' visits count from its own first interview, so a start-up cohort that
#' crosses the gap at another visit takes that visit's retention. That
#' difference is confined to the start-up.
#'
#' ## Assurance
#'
#' For a fixed panel the assured recruitment is the smallest \eqn{g} with
#' \eqn{P(\mathrm{Binomial}(g, q_w) \ge n_{\text{target}}) \ge}{P(Binomial(g,
#' q_w) >= n_target) >=} `assurance`.
#' For a rotating panel the respondents at one period are a sum of
#' binomials at **different** cumulative probabilities, one per live cohort,
#' so the distribution is Poisson-binomial rather than binomial. It is
#' assembled exactly, by convolving one distribution per cohort, rather than
#' approximated by a binomial on their mean rate.
#'
#' The level counts responding sampled units. It is an error for a target
#' with `eligible_per_unit` other than 1, since a mean yield per unit does
#' not give the distribution of eligible respondents. When each sampled unit
#' has one eligible unit or none, independently, the target can be sized in
#' eligible units, with that share as `eligibility_rate`, which enters the
#' binomial.
#'
#' The level is marginal. For a rotating design, it applies at one period,
#' and consecutive periods share cohorts, so the probability that every
#' period of a run reaches its target is lower and is not computed.
#'
#' A requested level can be out of reach. When the assured recruitment
#' exceeds a finite `N`, even a census of the frame does not reach the
#' target with that probability. The recruitment is still reported, as the
#' figure that justifies a larger frame or a smaller target, and
#' `assured_feasible` is `FALSE`, with a warning. Neither the expected
#' design nor its precision changes, so this is not an error, and the flag
#' records in the object what the warning reports at the call.
#'
#' ## What the rates are, and what they are not
#'
#' The computation uses the rates as given. Attrition modeling, attrition
#' weighting and adjustments for informative dropout are outside the
#' package.
#'
#' Two assumptions act in opposite directions. A unit lost at wave \eqn{j}
#' is treated as lost for good, so a panel whose nonrespondents return at a
#' later wave has more respondents than planned, and the issue is larger
#' than needed. The rates are also one set for the whole sample. When
#' response differs by domain, recruitment is solved separately within
#' groups of similar attrition, which over-represents the groups with low
#' retention at wave 1, with one call to `n_panel()` per group.
#'
#' The constraints of a target apply at the wave where it is stated. Sizing
#' to a `min_cases` floor at wave 3 of a five-wave panel gives waves 4 and 5
#' fewer expected cases than the floor, which is a consequence of
#' `target_wave` and not a failure of the constraint.
#'
#' The `deff` of the embedded target is applied unchanged at every wave. A
#' panel adds a within-unit correlation over time that a cross-sectional
#' design effect does not describe. That correlation reduces the variance of
#' a change and increases the variance of a pooled average, so a design for
#' either estimate uses a design effect chosen for it.
#'
#' ## One class for both directions
#'
#' `n_panel()` and [prec_panel()] both return `svyplan_panel`, unlike the
#' rest of the package where the two directions return `svyplan_n` and
#' `svyplan_prec`. The recruitment and the precision of a panel change
#' together across the waves and are read together, so the object contains
#' both in either direction. [n_panel()] records its direction in
#' `$solved`, and [prec_panel()] does not set it. The
#' class is a sibling of `svyplan_n`, not a subtype: `$n_issued` is a count
#' of units to release, and each method registered for an analysis sample
#' would compute a different quantity from it.
#'
#' @references
#' Kalton, G. (2009). Designs for surveys over time. In D. Pfeffermann and
#' C. R. Rao (eds.), *Handbook of Statistics 29A, Sample Surveys: Design,
#' Methods and Applications*, 89--108. Elsevier.
#'
#' Lynn, P. (2012). *Longitudinal Survey Methods for the Household Finances
#' and Consumption Survey*. Report prepared for the European Central Bank.
#'
#' Smith, P., Lynn, P., and Elliot, D. (2009). Sample design for
#' longitudinal surveys. In P. Lynn (ed.), *Methodology of Longitudinal
#' Surveys*, 21--33. Wiley.
#'
#' @family repeated survey functions
#' @seealso [prec_panel()] for the same design at a given recruitment, [design_overlap()] for the overlap a rotation produces,
#'   [design_schedule()] for turning a rotating plan into an operational
#'   schedule, [n_change()] for sizing the change between two occasions.
#'
#' @examples
#' # UK LFS: five quarterly waves, 73 percent at recruitment then high
#' # conditional retention. Issue 1815 addresses to hold 1000 at wave 5.
#' target <- n_prop(p = 0.5, moe = 0.031)
#' lfs <- n_panel(
#'   target,
#'   retention = c(0.878, 0.963, 0.936, 0.956),
#'   resp_rate = 0.728
#' )
#' lfs
#'
#' # Precision at every wave, and where the loss happens
#' lfs$waves
#'
#' # The same rates run as a rotating panel: entrants per period, and the
#' # larger number the five live cohorts hold between them
#' rot <- n_panel(
#'   target,
#'   retention = c(0.878, 0.963, 0.936, 0.956),
#'   resp_rate = 0.728,
#'   design = "rotating"
#' )
#' c(entrants = rot$n_entrants, in_sample = rot$n_in_sample)
#'
#' # Sizing to reach the target earlier, with fewer respondents at later waves
#' n_panel(target, retention = c(0.878, 0.963, 0.936, 0.956),
#'         resp_rate = 0.728, target_wave = 3)$waves$n_resp
#'
#' # What the design delivers while it is being brought up
#' n_panel(target, retention = c(0.878, 0.963, 0.936, 0.956),
#'         resp_rate = 0.728, design = "rotating",
#'         start = "immediate")$periods
#'
#' # The same recruitment phased in one cohort a period instead
#' n_panel(target, retention = c(0.878, 0.963, 0.936, 0.956),
#'         resp_rate = 0.728, design = "rotating",
#'         start = "gradual")$periods$n_resp
#'
#' # Why the first period of an immediate start is the most precise one:
#' # every unit in it is at its first visit
#' imm <- n_panel(target, retention = c(0.878, 0.963, 0.936, 0.956),
#'                resp_rate = 0.728, design = "rotating", start = "immediate")
#' subset(imm$period_visits, period <= 2)
#'
#' # A 2-2-2 rotation, in for two periods, out for two, in for two. Its
#' # equilibrium is the four-wave one, and six cohorts are held
#' gap <- n_panel(target, retention = c(0.9, 0.85, 0.9), resp_rate = 0.75,
#'                design = "rotating", start = "immediate",
#'                rotation = "2-2-2")
#' c(in_sample = gap$n_in_sample, held = gap$n_held)
#' gap$periods[c("period", "n_entrants", "n_in_sample", "equilibrium")]
#'
#' # Recruitment with a probability of at least 0.95 of reaching the target
#' n_panel(target, retention = c(0.9, 0.9), resp_rate = 0.8,
#'         assurance = 0.95)$n_assured
#'
#' # An unemployment rate, unemployed over the labor force, as a ratio of
#' # two totals over all persons: 4 percent unemployed, 65 percent in the
#' # labor force. The requirement counts persons responding, not labor
#' # force members, since the unit coefficients are over everyone in scope.
#' pu <- 0.04
#' pl <- 0.65
#' rate <- n_ratio(r = pu / pl, cv_num = sqrt((1 - pu) / pu),
#'                 cv_den = sqrt((1 - pl) / pl),
#'                 component_cor = sqrt(pu * (1 - pl) / (pl * (1 - pu))),
#'                 cv = 0.05, deff = 1.5)
#' n_panel(rate, retention = c(0.9, 0.92, 0.94, 0.95), resp_rate = 0.6,
#'         design = "rotating")
#'
#' @export
n_panel <- function(
  target,
  retention,
  ...,
  resp_rate = 1,
  eligibility_rate = 1,
  design = c("fixed", "rotating"),
  target_wave = NULL,
  assurance = NULL,
  start = NULL,
  rotation = NULL
) {
  .check_unused_dots(...)
  .require_args("target", "retention")
  design <- .check_panel_design(design)
  tgt <- .panel_target(target)
  q <- .panel_q(resp_rate, retention, eligibility_rate)
  target_wave <- .check_target_wave(target_wave, length(q), design)
  assurance <- .check_assurance(assurance)
  start <- .check_panel_start(start, design)
  rot <- .check_panel_rotation(rotation, design, length(q))

  n_recruit <- if (design == "fixed") {
    tgt$n_target / q[[target_wave]]
  } else {
    tgt$n_target / sum(q)
  }

  .panel_store_integer(.panel_result(
    tgt,
    n_recruit,
    resp_rate,
    retention,
    q,
    design,
    target_wave,
    assurance,
    start,
    solved = "n_recruit",
    rotation = rotation,
    rot = rot,
    eligibility_rate = eligibility_rate
  ))
}

#' The integer solution of a panel plan
#'
#' The plan at the whole recruitment, without assurance. Its results are
#' missing when the whole recruitment exceeds a finite population.
#' @keywords internal
#' @noRd
.panel_store_integer <- function(x) {
  recruit <- .panel_recruit(x)
  whole <- .whole_count(recruit)
  at <- if (whole == recruit) {
    x
  } else {
    tryCatch(.panel_at(x, whole, assurance = NULL), error = function(e) NULL)
  }
  fields <- c(
    "n_issued",
    "n_entrants",
    "n_in_sample",
    "n_held",
    "n_resp",
    "se",
    "moe",
    "cv",
    "rmoe",
    "waves",
    "periods",
    "period_visits"
  )
  integer <- unclass(at %||% x)[intersect(fields, names(x))]
  if (is.null(at)) {
    integer <- lapply(integer, .panel_without_results)
  }
  .store_solutions(x, integer)
}

#' A panel field with its computed values missing, its design kept
#' @keywords internal
#' @noRd
.panel_without_results <- function(v) {
  if (!is.data.frame(v)) {
    return(NA_real_)
  }
  computed <- c(
    "n_entrants",
    "n_in_sample",
    "n_resp",
    "se",
    "moe",
    "cv",
    "expected_cases"
  )
  v[intersect(computed, names(v))] <- NA_real_
  v
}

#' The responding requirement and the estimand a panel target carries
#'
#' `resp_rate` is removed here, which is exact because the `n_*` functions apply
#' it last, after the FPC and any `min_cases` floor.
#' @keywords internal
#' @noRd
.panel_target <- function(target) {
  if (!inherits(target, c("svyplan_n", "svyplan_prec"))) {
    stop(
      "'target' must be a result from n_mean(), n_prop(), n_ratio(), prec_mean(), prec_prop() or prec_ratio()",
      call. = FALSE
    )
  }
  if (!target$type %in% c("mean", "proportion", "ratio")) {
    hint <- if (identical(target$type, "change")) {
      "; a change is measured across two occasions whose sizes the retention chain already fixes, so it is not one responding count"
    } else {
      ""
    }
    stop(
      sprintf(
        "a panel target must estimate a mean, a proportion or a ratio, not '%s'%s",
        target$type,
        hint
      ),
      call. = FALSE
    )
  }
  if (
    !is.null(target$domains) ||
      !is.null(target$indicators) ||
      !is.null(target$operational)
  ) {
    stop(
      "a panel target must be a single indicator over one population; size the domains or the indicators separately and call n_panel() on each",
      call. = FALSE
    )
  }
  n <- if (inherits(target, "svyplan_n")) {
    .continuous(target)$n
  } else {
    target$params$n
  }
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n <= 0) {
    stop("'target' must have a single positive sample size", call. = FALSE)
  }
  list(
    object = target,
    type = target$type,
    method = target$method,
    params = target$params,
    N = target$params$N %||% Inf,
    n_target = n * .panel_target_rate(target$params)
  )
}

#' Share of a target's issued units that respond, as it was sized
#' @keywords internal
#' @noRd
.panel_target_rate <- function(params) {
  (params$resp_rate %||% 1) * (params[["eligibility_rate"]] %||% 1)
}

#' The target's rates as a message names them
#'
#' A target sized with an eligibility rate below 1 carries the product of
#' two rates, and calling that product a response rate misnames half of it.
#' `lead` is the noun the message puts before a lone response rate.
#' @keywords internal
#' @noRd
.panel_target_rate_label <- function(params, lead = "response rate") {
  e <- params[["eligibility_rate"]] %||% 1
  if (isTRUE(all.equal(e, 1))) {
    return(sprintf("%s %.3g", lead, .panel_target_rate(params)))
  }
  sprintf(
    "response %.3g times eligibility %.3g (%.3g)",
    params$resp_rate %||% 1,
    e,
    .panel_target_rate(params)
  )
}

#' A recruitment response the panel names twice
#'
#' The condition lives here rather than at each of its two call sites so that
#' the warning and the line `summary()` prints cannot drift apart.
#' @keywords internal
#' @noRd
.panel_rate_conflict <- function(target_rr, resp_rate) {
  if (is.null(target_rr) || isTRUE(all.equal(target_rr, 1))) {
    return(NULL)
  }
  if (isTRUE(all.equal(target_rr, resp_rate))) {
    return(NULL)
  }
  target_rr
}

#' @keywords internal
#' @noRd
.warn_panel_target_rate <- function(tgt, resp_rate, eligibility_rate = 1) {
  rr <- .panel_rate_conflict(
    .panel_target_rate(tgt$params),
    resp_rate * eligibility_rate
  )
  population <- .panel_population_conflict(tgt, eligibility_rate)
  if (is.null(rr) && is.null(population)) {
    return(invisible(NULL))
  }
  own <- if (eligibility_rate == 1) {
    "'resp_rate'"
  } else {
    "'resp_rate' times 'eligibility_rate'"
  }
  msg <- if (!is.null(rr)) {
    sprintf(
      "the target's own %s is not used: a panel applies its own %s (%.3g) at wave 1, and the target is read as %s responding",
      .panel_target_rate_label(tgt$params),
      own,
      resp_rate * eligibility_rate,
      .fmt_count_n(round(tgt$n_target))
    )
  }
  if (!is.null(population)) {
    msg <- paste(
      c(
        msg,
        sprintf(
          "the target was sized against %s units in scope, N times its eligibility %.3g, and the panel keeps that population: its own 'eligibility_rate' (%.3g) only converts respondents to issued units",
          .fmt_count_n(population),
          tgt$params[["eligibility_rate"]] %||% 1,
          eligibility_rate
        )
      ),
      collapse = ". Also, "
    )
  }
  warning(msg, call. = FALSE)
  invisible(NULL)
}

#' The target's population in scope, when the panel's eligibility differs
#'
#' The respondent requirement was solved against `N` times the target's
#' eligibility, so that is the population its precision is evaluated on.
#' Infinite `N` has no population to disagree about.
#' @keywords internal
#' @noRd
.panel_population_conflict <- function(tgt, eligibility_rate) {
  e <- tgt$params[["eligibility_rate"]] %||% 1
  if (!is.finite(tgt$N) || isTRUE(all.equal(e, eligibility_rate))) {
    return(NULL)
  }
  tgt$N * e
}

#' A stored panel plan evaluated at another recruitment
#'
#' The plan's own rates, design, start and rotation, at `recruit`. Used for
#' the whole-unit display path and for scheduling an assured count. Its
#' warnings were raised when the plan was made, so they are not repeated.
#' @keywords internal
#' @noRd
.panel_at <- function(x, recruit, assurance = x$params$assurance) {
  p <- x$params
  suppressWarnings(prec_panel.default(
    recruit,
    target = x$target,
    retention = p$retention,
    resp_rate = p$resp_rate,
    eligibility_rate = p[["eligibility_rate"]] %||% 1,
    design = p$design,
    target_wave = p$target_wave,
    assurance = assurance,
    start = x$start,
    rotation = p$rotation
  ))
}

#' Cumulative probability of still responding, by wave
#' @keywords internal
#' @noRd
.panel_q <- function(resp_rate, retention, eligibility_rate = 1) {
  check_resp_rate(resp_rate)
  check_resp_rate(eligibility_rate, "eligibility_rate")
  if (
    !is.numeric(retention) ||
      length(retention) < 1L ||
      anyNA(retention) ||
      !all(is.finite(retention)) ||
      any(retention <= 0) ||
      any(retention > 1)
  ) {
    stop(
      "'retention' must give one conditional retention per wave transition, each in (0, 1]",
      call. = FALSE
    )
  }
  resp_rate * eligibility_rate * cumprod(c(1, as.numeric(retention)))
}

#' Refuse a survey design where the panel type belongs
#'
#' `design` reads like the argument that takes a design object elsewhere in
#' the ecosystem, so the wrong thing arriving here is named rather than
#' being reported as an unmatched string.
#' @keywords internal
#' @noRd
.check_panel_design <- function(design) {
  if (
    inherits(design, c("survey.design", "survey.design2", "svyplan_profile"))
  ) {
    stop(
      "'design' names the panel type, \"fixed\" or \"rotating\"; it does not take a design object",
      call. = FALSE
    )
  }
  match.arg(design, c("fixed", "rotating"))
}

#' @keywords internal
#' @noRd
.check_target_wave <- function(target_wave, k, design) {
  if (identical(design, "rotating")) {
    if (!is.null(target_wave)) {
      stop(
        "'target_wave' does not apply to a rotating panel: the target is the responding sample at one period, pooled over every cohort alive, so there is no wave to select",
        call. = FALSE
      )
    }
    return(NULL)
  }
  if (is.null(target_wave)) {
    return(k)
  }
  if (
    !is.numeric(target_wave) ||
      length(target_wave) != 1L ||
      is.na(target_wave) ||
      target_wave != trunc(target_wave) ||
      target_wave < 1 ||
      target_wave > k
  ) {
    stop(
      sprintf("'target_wave' must be a whole number in 1:%d", k),
      call. = FALSE
    )
  }
  as.integer(target_wave)
}

#' The start a rotating design is brought up on
#'
#' `NULL` means the start-up is not planned here, not that the design has none.
#' @keywords internal
#' @noRd
.check_panel_start <- function(start, design) {
  if (is.null(start)) {
    return(NULL)
  }
  if (
    !is.character(start) ||
      length(start) != 1L ||
      is.na(start) ||
      !start %in% c("gradual", "immediate")
  ) {
    stop(
      "'start' must be \"gradual\", \"immediate\" or NULL",
      call. = FALSE
    )
  }
  if (identical(design, "fixed")) {
    stop(
      "'start' describes how a rotating design's cohorts are brought in; a fixed panel recruits one cohort, which is its whole design from wave 1",
      call. = FALSE
    )
  }
  start
}

#' The rotation a rotating design's cohorts follow
#'
#' `NULL` is the unbroken life of one period per visit.
#' @keywords internal
#' @noRd
.check_panel_rotation <- function(rotation, design, k) {
  if (identical(design, "fixed")) {
    if (!is.null(rotation)) {
      stop(
        "'rotation' describes how a rotating design's cohorts enter and leave the sample; a fixed panel follows one cohort over its waves, which has no rotation",
        call. = FALSE
      )
    }
    return(NULL)
  }
  if (is.null(rotation)) {
    return(design_rotation(rep(1, k)))
  }
  rot <- design_rotation(rotation)
  w <- as.double(rot)
  if (!all(w[w > 0] == 1)) {
    stop(
      "'rotation' takes part of a cohort at some period; n_panel() interviews every unit of a cohort at each of its in-sample periods, so a life that subsamples a later wave is not a design it describes",
      call. = FALSE
    )
  }
  visits <- sum(w > 0)
  if (visits != k) {
    stop(
      sprintf(
        "the rotation interviews a unit %d times over its %d-period life, so 'retention' takes %d values, one per interview transition; it has %d",
        visits,
        length(w),
        visits - 1L,
        k - 1L
      ),
      call. = FALSE
    )
  }
  rot
}

#' @keywords internal
#' @noRd
.check_assurance <- function(assurance) {
  if (is.null(assurance)) {
    return(NULL)
  }
  if (
    !is.numeric(assurance) ||
      length(assurance) != 1L ||
      is.na(assurance) ||
      assurance <= 0 ||
      assurance >= 1
  ) {
    stop("'assurance' must be a probability in (0, 1)", call. = FALSE)
  }
  assurance
}

#' Refuse a panel the population cannot supply
#'
#' A fixed panel issues its whole cohort at once. A rotating one holds every
#' live cohort in sample at once. Either can outgrow a finite frame, and the
#' remedy differs from the one an oversized cross-section has, so the two
#' cases are named.
#' @keywords internal
#' @noRd
.check_panel_frame <- function(n_units, N, design, k, visits = k) {
  if (!is.finite(N) || n_units <= N * (1 + 1e-9)) {
    return(invisible(TRUE))
  }
  msg <- if (identical(design, "fixed")) {
    sprintf(
      "the cohort would have to issue %s units, more than the population of %s; the target is out of reach at that wave under this retention",
      round(n_units, 1),
      N
    )
  } else if (visits == k) {
    sprintf(
      "the %d cohorts alive at one period would hold %s units, more than the population of %s",
      k,
      round(n_units, 1),
      N
    )
  } else {
    sprintf(
      "the %d cohorts held at one period, %d of them in sample, would hold %s units, more than the population of %s",
      k,
      visits,
      round(n_units, 1),
      N
    )
  }
  stop(msg, call. = FALSE)
}

#' Units the whole-unit design puts in sample, and whether the frame holds them
#'
#' A fixed panel issues its one cohort. A rotating one holds every live cohort
#' at once, so rounding up costs a unit per cohort there.
#' @keywords internal
#' @noRd
.panel_units <- function(n_recruit, design, k) {
  if (identical(design, "fixed")) {
    .whole_count(n_recruit)
  } else {
    k * .whole_count(n_recruit)
  }
}

#' Report a whole-unit design a continuous one fits inside
#'
#' This is a warning, not an error, because the stored continuous plan is
#' feasible.
#' @keywords internal
#' @noRd
.warn_panel_whole_units <- function(n_recruit, N, design, k, gapped = FALSE) {
  if (!is.finite(N)) {
    return(invisible(TRUE))
  }
  units <- .panel_units(n_recruit, design, k)
  if (units <= N) {
    return(invisible(TRUE))
  }
  warning(
    sprintf(
      "the integer solution %s against a population of %s, though the continuous solution of %s fits; equal cohorts cannot be fielded at this size",
      sprintf(
        if (gapped) "holds %s units" else "puts %s units in sample",
        .fmt_count_n(units)
      ),
      .fmt_count_n(N),
      format(round(n_recruit, 1))
    ),
    call. = FALSE
  )
  invisible(FALSE)
}

#' Report an assurance level a finite population cannot deliver
#'
#' This message stays apart from the whole-unit one, since here no design inside
#' the frame reaches the target that often.
#' @keywords internal
#' @noRd
.warn_panel_assurance <- function(n_assured, N, design, k, gapped = FALSE) {
  if (!is.finite(N)) {
    return(invisible(TRUE))
  }
  units <- .panel_units(n_assured, design, k)
  if (units <= N) {
    return(invisible(TRUE))
  }
  .warn_assurance_beyond(units, N, if (gapped) "held" else "in sample")
}

#' Warn that an assurance level asks for more units than the frame holds
#'
#' Returns `FALSE` invisibly, the value of `assured_feasible`.
#' @keywords internal
#' @noRd
.warn_assurance_beyond <- function(units, N, where) {
  warning(warningCondition(
    sprintf(
      "the requested assurance would take %s units %s, more than the population of %s; the level is unattainable, and no size inside the frame reaches the target that often",
      .fmt_count_n(units),
      where,
      .fmt_count_n(N)
    ),
    class = "svyplan_warning_assurance_unattainable"
  ))
  invisible(FALSE)
}

#' Name the waves that expect less than one respondent
#'
#' Their standard errors are computed on the same continuous scale as every
#' other wave and look no different, so a design whose later waves field
#' nobody reads as a design. The calculation is left alone, planning being
#' continuous throughout the package, and the waves are named.
#' @keywords internal
#' @noRd
.warn_panel_empty_waves <- function(n_wave) {
  thin <- which(n_wave < 1)
  if (length(thin) == 0L) {
    return(invisible(TRUE))
  }
  warning(
    sprintf(
      "wave%s %s expect%s less than one respondent (%s); the precision reported there describes a sample the design does not field",
      if (length(thin) > 1L) "s" else "",
      paste(thin, collapse = ", "),
      if (length(thin) > 1L) "" else "s",
      paste(sprintf("%.3g", n_wave[thin]), collapse = ", ")
    ),
    call. = FALSE
  )
  invisible(FALSE)
}

#' Refuse an assurance the target's yield leaves undetermined
#'
#' A mean count of eligible units per sampled unit gives no distribution of
#' eligible respondents, so no assurance follows from it.
#' @keywords internal
#' @noRd
.check_panel_assurance_yield <- function(assurance, params) {
  epu <- params[["eligible_per_unit"]] %||% 1
  if (is.null(assurance) || isTRUE(all.equal(epu, 1))) {
    return(invisible(NULL))
  }
  stop(
    sprintf(
      "'assurance' is not available for a target with eligible_per_unit = %.3g. The assured recruitment counts responding sampled units, and a mean yield per unit does not give the distribution of eligible respondents. If each sampled unit holds one eligible unit or none, independently, size the target in eligible units and pass that share to the panel as 'eligibility_rate'",
      epu
    ),
    call. = FALSE
  )
}

#' Assemble a panel from a recruitment size
#'
#' Shared by both directions: `n_panel()` solves the size from the target
#' and `prec_panel()` is handed one, and everything after that point is the
#' same arithmetic on the same rates.
#' @keywords internal
#' @noRd
.panel_result <- function(
  tgt,
  n_recruit,
  resp_rate,
  retention,
  q,
  design,
  target_wave,
  assurance,
  start = NULL,
  solved = NULL,
  rotation = NULL,
  rot = NULL,
  eligibility_rate = 1
) {
  k <- length(q)
  tgt$eligibility_rate <- eligibility_rate
  .check_panel_assurance_yield(assurance, tgt$params)
  if (
    !is.numeric(n_recruit) ||
      length(n_recruit) != 1L ||
      !is.finite(n_recruit) ||
      n_recruit <= 0
  ) {
    stop("'n_recruit' must be a single positive size", call. = FALSE)
  }
  life <- if (identical(design, "fixed")) k else length(rot)
  gapped <- life > k
  held <- if (identical(design, "fixed")) n_recruit else life * n_recruit
  .check_panel_frame(held, tgt$N, design, life, k)
  .warn_panel_target_rate(tgt, resp_rate, eligibility_rate)
  .warn_panel_whole_units(n_recruit, tgt$N, design, life, gapped)

  n_wave <- n_recruit * q
  .warn_panel_empty_waves(n_wave)
  counts <- setNames(n_wave, sprintf("wave %d", seq_along(n_wave)))
  if (!identical(design, "fixed")) {
    counts <- c(counts, `rotating equilibrium` = sum(n_wave))
  }
  .check_panel_eligible_frame(counts, tgt, eligibility_rate)
  prec <- lapply(n_wave, function(m) .panel_prec_at(tgt, m))
  loss <- c(1, q[-k]) - q
  total_loss <- 1 - q[[k]]

  waves <- data.frame(
    wave = seq_len(k),
    retention = c(NA_real_, as.numeric(retention)),
    resp_prob = q,
    loss_share = if (total_loss > 0) loss / total_loss else rep(NA_real_, k),
    n_resp = n_wave,
    se = vapply(prec, function(z) z$se, numeric(1L)),
    moe = vapply(prec, function(z) z$moe, numeric(1L)),
    cv = vapply(prec, function(z) z$cv, numeric(1L))
  )
  if (identical(tgt$type, "proportion")) {
    waves$expected_cases <- vapply(
      prec,
      function(z) z$expected_cases %||% NA_real_,
      numeric(1L)
    )
  }

  if (identical(design, "fixed")) {
    n_resp <- n_wave[[target_wave]]
    head <- prec[[target_wave]]
  } else {
    n_resp <- sum(n_wave)
    head <- .panel_prec_at(tgt, n_resp)
  }

  assured_feasible <- NULL
  n_assured <- if (!is.null(assurance)) {
    assured <- if (identical(design, "fixed")) {
      .assure_size(tgt$n_target, q[[target_wave]], assurance)
    } else {
      .panel_assure_rotating(tgt$n_target, q, assurance)
    }
    # Recorded, not warned: a warning does not survive into the object.
    assured_feasible <- .warn_panel_assurance(
      assured,
      tgt$N,
      design,
      life,
      gapped
    )
    assured
  }

  startup <- if (!is.null(start)) {
    .panel_startup(tgt, n_recruit, q, start, as.double(rot))
  }

  params <- list(
    resp_rate = resp_rate,
    retention = as.numeric(retention),
    design = design,
    target_wave = target_wave,
    assurance = assurance
  )
  if (eligibility_rate != 1) {
    params$eligibility_rate <- eligibility_rate
  }
  # Assigning NULL removes the element, so these lines are both branches.
  params$start <- start
  params$rotation <- rotation

  .new_svyplan_panel(
    design = design,
    n_recruit = n_recruit,
    n_target = tgt$n_target,
    n_resp = n_resp,
    n_assured = n_assured,
    assured_feasible = assured_feasible,
    target_wave = target_wave,
    waves = waves,
    prec = head,
    target = tgt$object,
    solved = solved,
    start = start,
    periods = startup$periods,
    period_visits = startup$period_visits,
    rotation = rot,
    params = params
  )
}

#' Cohorts in sample at a period, by the visit each is at
#' @keywords internal
#' @noRd
.period_visit_counts <- function(cohorts, t, k) {
  m <- numeric(k)
  for (co in cohorts) {
    stage <- t - co$entry + 1L
    if (stage < 1L || stage > length(co$w) || co$w[[stage]] <= 0) {
      next
    }
    v <- sum(co$w[seq_len(stage)] > 0)
    m[[v]] <- m[[v]] + 1
  }
  m
}

#' What a rotating design delivers at each period of its start-up
#'
#' Reported through the period after equilibrium is reached, so the
#' table shows it holding rather than leaving the reader to infer it. Counts
#' are continuous, from the continuous entrant size, whole units belonging on
#' the display path, which is where `print()` puts them.
#' @keywords internal
#' @noRd
.panel_startup <- function(tgt, n_recruit, q, start, w) {
  k <- length(q)
  life <- length(w)
  periods <- seq_len(life + 1L)
  pool <- .rotation_cohorts(w, start, life + 1L)
  cohorts <- lapply(periods, function(t) .period_visit_counts(pool, t, k))

  n_in_sample <- vapply(cohorts, function(m) n_recruit * sum(m), numeric(1L))
  n_resp <- vapply(cohorts, function(m) n_recruit * sum(m * q), numeric(1L))
  .check_panel_eligible_frame(
    setNames(n_resp, sprintf("start-up period %d", periods)),
    tgt,
    tgt$eligibility_rate %||% 1
  )
  prec <- lapply(n_resp, function(m) .panel_prec_at(tgt, m))
  # an immediate start selects the whole design at its first period, and
  # one cohort a period after that
  entering <- rep(1, life + 1L)
  if (identical(start, "immediate")) {
    entering[[1L]] <- life
  }

  by_period <- data.frame(
    period = periods,
    n_entrants = n_recruit * entering,
    n_in_sample = n_in_sample,
    n_resp = n_resp,
    se = vapply(prec, function(z) z$se, numeric(1L)),
    moe = vapply(prec, function(z) z$moe, numeric(1L)),
    cv = vapply(prec, function(z) z$cv, numeric(1L)),
    rmoe = vapply(prec, function(z) z$rmoe %||% NA_real_, numeric(1L)),
    equilibrium = vapply(cohorts, function(m) all(m == 1), logical(1L))
  )
  if (identical(tgt$type, "proportion")) {
    by_period$expected_cases <- vapply(
      prec,
      function(z) z$expected_cases %||% NA_real_,
      numeric(1L)
    )
  }

  # Long, not one column per visit: the visits present vary by period, so
  # columns would be mostly empty and their count would follow the life.
  visits <- do.call(
    rbind,
    lapply(periods, function(t) {
      m <- cohorts[[t]]
      v <- which(m > 0)
      data.frame(
        period = t,
        visit = v,
        n_issued = n_recruit * m[v],
        n_resp = n_recruit * m[v] * q[v]
      )
    })
  )
  rownames(visits) <- NULL

  list(periods = by_period, period_visits = visits)
}

#' Precision of the embedded estimand at a responding count
#'
#' A stored `cv` or `rmoe` is dropped, since in [prec_mean()] and [prec_prop()]
#' they solve for the estimand and would reverse the direction.
#' @keywords internal
#' @noRd
.panel_prec_at <- function(tgt, n_resp) {
  fn <- switch(
    tgt$type,
    mean = prec_mean.default,
    ratio = prec_ratio.default,
    prec_prop.default
  )
  keep <- setdiff(
    intersect(names(tgt$params), names(formals(fn))),
    c("n", "resp_rate", "eligibility_rate", "moe", "cv", "rmoe")
  )
  args <- tgt$params[keep]
  args$n <- n_resp
  args$resp_rate <- 1
  if (!is.null(args$N)) {
    args$N <- args$N * (tgt$params[["eligibility_rate"]] %||% 1)
  }
  if (identical(tgt$type, "proportion")) {
    args$method <- tgt$method %||% "wald"
  }
  do.call(fn, args)
}

#' Entrants per period whose pooled respondents clear a target
#'
#' The respondents over the live cohorts are Poisson-binomial, not `Binomial(k
#' m, qbar)`, as the cohorts' response probabilities differ.
#' @keywords internal
#' @noRd
.panel_assure_rotating <- function(need, q, level) {
  need <- .whole_count(need)
  if (need <= 0) {
    return(0)
  }
  clears <- function(e) {
    pmf <- 1
    for (qi in q) {
      pmf <- .conv_pmf(pmf, stats::dbinom(0:e, e, qi))
    }
    if (length(pmf) <= need) {
      return(FALSE)
    }
    sum(pmf[(need + 1L):length(pmf)]) >= level
  }
  lo <- 0L
  hi <- 1L
  while (!clears(hi)) {
    lo <- hi
    hi <- hi * 2L
    if (hi > 1e8) {
      stop("the rotating assurance search did not converge", call. = FALSE)
    }
  }
  while (hi - lo > 1L) {
    mid <- lo + (hi - lo) %/% 2L
    if (clears(mid)) hi <- mid else lo <- mid
  }
  as.double(hi)
}

#' Distribution of a sum of two independent counts
#' @keywords internal
#' @noRd
.conv_pmf <- function(a, b) {
  if (length(a) == 1L) {
    return(a * b)
  }
  pmax(stats::convolve(a, rev(b), type = "open"), 0)
}

#' Refuse waves larger than the eligible population the target describes
#'
#' The precision at each wave reads the target's eligible population,
#' `N * eligibility_rate`, which a panel with a higher eligibility rate of
#' its own can exceed.
#' @keywords internal
#' @noRd
.check_panel_eligible_frame <- function(counts, tgt, eligibility_rate) {
  N <- tgt$N
  if (is.null(N) || !is.finite(N)) {
    return(invisible(TRUE))
  }
  target_elig <- tgt$params[["eligibility_rate"]] %||% 1
  room <- N * target_elig
  over <- which(counts > room * (1 + 1e-9))
  if (length(over)) {
    i <- over[which.max(counts[over])]
    stop(
      sprintf(
        "the panel's %s has %.1f respondents, more than the %g eligible units the target describes (N = %g at its eligibility_rate = %g). The panel's eligibility_rate is %g. Give both the same rate, or raise 'N'",
        names(counts)[i],
        counts[[i]],
        room,
        N,
        target_elig,
        eligibility_rate
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' The response probability by wave of a panel plan
#'
#' Stops on a plan whose `$waves` lacks `resp_prob`, the layout of an
#' earlier version, rather than reading it as missing.
#' @keywords internal
#' @noRd
.panel_resp_prob <- function(x) {
  out <- x$waves[["resp_prob"]]
  if (is.null(out)) {
    stop(
      "'$waves' has no column 'resp_prob', the layout of an earlier version of svyplan. Rebuild the panel plan with n_panel() or prec_panel()",
      call. = FALSE
    )
  }
  out
}
