#' Two-phase sample allocation
#'
#' Allocates a two-phase (double) sample. Phase 1 draws a large sample and
#' measures a variable that the frame does not contain. Phase 2 subsamples
#' those units and measures the variable of interest on them. The function
#' solves for the phase sizes and the subsampling fraction of each stratum,
#' either to reach a target coefficient of variation or to minimize it
#' under a fixed budget.
#'
#' The variable phase 1 measures defines the design. A stratification
#' variable observed on the phase-1 sample allows phase 2 to be stratified
#' on a variable absent from the frame. Response status observed in phase 1
#' makes the follow-up of nonrespondents a second phase. One allocator
#' covers both. Double sampling for stratification subsamples every
#' phase-2 stratum. Nonresponse follow-up keeps every phase-1 respondent
#' and subsamples only the nonrespondents. The two differ only in the
#' strata marked `take_all`.
#'
#' @param frame For the default method, a data frame with one row per
#'   phase-2 stratum, with the column names of [n_alloc()] (`share`,
#'   `sd`, `var`, `mean`, `p`, `unit_cost`, `take_all`):
#'   \describe{
#'     \item{`share`}{Expected share of the population in the stratum
#'       (**required**), positive and summing to 1. The population size
#'       for the finite population correction is the `N` argument, so an
#'       `N` column in `frame` is an error.}
#'     \item{`sd` or `var`}{Within-stratum dispersion of the variable of
#'       interest, given as `sd`, `var` or `p` (a proportion in `[0, 1]`),
#'       never both `sd` and `var`. With `p` and neither `sd` nor `var`, the
#'       within-stratum standard deviation is `sqrt(p * (1 - p))`. A stratum
#'       with `sd = 0` still takes one phase-2 unit, because the estimator
#'       requires its mean.}
#'     \item{`mean` or `p`}{Stratum mean or proportion (in `[0, 1]`), never
#'       both. Either one gives the between-stratum variance component and
#'       the overall `mean`. Without them, or with `between = 0`, the strata
#'       are assumed to have one level.}
#'     \item{`unit_cost`}{Incremental phase-2 cost per unit. Default 1.
#'       Zero means the stratum is already measured, which with
#'       `take_all = TRUE` is exactly a phase-1 respondent group.}
#'     \item{`deff`}{Design effect of the phase-2 subsample in this
#'       stratum, default 1. This one applies to the *residual* variation
#'       that phase 2 has to measure, under the phase-2 field design. See
#'       Details for why it is not the same design effect as
#'       `phase1_deff`.}
#'     \item{`resp_rate`}{Expected phase-2 completion rate in this
#'       stratum, in (0, 1], default 1. It divides the contribution of the
#'       stratum to the variance, so a stratum with a low rate provides less
#'       information per issued unit.}
#'     \item{`take_all`}{Logical. `TRUE` takes into phase 2 every unit that
#'       phase 1 classified in the stratum. On the issued-unit scale
#'       `nu` is measured on, that is `nu = r_1`, the phase-1
#'       classification yield from the `resp_rate` and `eligibility_rate`
#'       arguments, and not 1. Among classified units the fraction is
#'       one. The two coincide only when phase 1 classifies every issued
#'       unit. Default `FALSE`.}
#'     \item{`min_n_stratum`, `max_n_stratum`}{Optional floor and ceiling
#'       on the phase-2 issue per stratum, `NA` for none. The arguments of
#'       the same names override them.}
#'     \item{`stratum`}{Optional label.}
#'   }
#'   For a `svyplan_prec` object, a precision result from [prec_twophase()].
#' @param ... Arguments passed to methods. An unused argument is an error.
#' @param phase1_cost Cost per phase-1 unit (> 0). This is paid on every
#'   unit screened, whether or not it reaches phase 2.
#' @param cv Target coefficient of variation. Specify exactly one of `cv`
#'   or `budget`. For a [prec_twophase()] result, leaving both `NULL`
#'   targets the cv that result achieved, also when it came from a budget
#'   fit. With `budget`, the refit plans under that budget.
#' @param budget Total budget. Specify exactly one of `cv` or `budget`.
#' @param between Between-stratum variance component. `NULL` (default)
#'   derives it from the `mean` column as `sum(W * (mean - ybar)^2)`, or
#'   uses 0 when no `mean` is given. A value given directly applies when
#'   the stratification gain is known but the stratum means are not. On a
#'   small finite
#'   population whose unit variance `S2` (divisor `N - 1`) is known,
#'   `S2 - sum(W * sd^2)` makes the variance exact, since the default
#'   mixes divisors and differs from it by a term of order `1 / N`.
#' @param mean Population mean, used to turn the variance into a coefficient
#'   of variation. `NULL` (default) derives it from the `mean` column when present.
#'   Required in `cv` mode when no `mean` column is supplied.
#' @param N Population size for the phase-1 finite population correction.
#'   `Inf` (default) applies none.
#' @param phase1_deff Design effect of the phase-1 sample, default 1. It
#'   multiplies the between-stratum component, the part of the variance
#'   that phase 1 determines. It exceeds 1 when phase 1 is clustered, as in
#'   an area screener.
#' @param resp_rate Expected phase-1 response, screening or successful
#'   classification rate among eligible units, in (0, 1], default 1. It is
#'   a different rate from the `resp_rate` column of `frame`, the phase-2
#'   completion rate.
#' @param eligibility_rate Share of issued phase-1 units in scope, in (0, 1],
#'   default 1. Its product with `resp_rate`,
#'   `r_1 = resp_rate * eligibility_rate`, is the expected share of issued
#'   phase-1 units that phase 1 classifies. It divides the between-stratum
#'   component and caps every `nu`, since phase 2 can only draw from the
#'   units phase 1 classified. The eligible population in the finite
#'   population correction is `N * eligibility_rate`.
#' @param n_phase1 Fixed phase-1 sample size, or `NULL` (default) to solve
#'   for it. A fixed size applies when phase 1 has already run, when it is
#'   an existing survey or panel, or when field capacity sets its size. The
#'   relative allocation across the strata without a binding bound is
#'   `S_h sqrt(d_2h / c_h)` in every mode and does not change. Only the
#'   overall scale changes, set by the budget left after phase 1 or by the
#'   size `cv` requires, so a fixed `n_phase1` gives a design no better than
#'   a free one. The fixed size is infeasible in two cases. The budget may
#'   not cover phase 2 once phase 1 and the `take_all` strata are paid. Or
#'   the target `cv` may be below the floor reached when phase 2 keeps every
#'   classified unit, the between-stratum component `d_1 A / r_1` plus the
#'   phase-2 residual at `nu_h = r_1`, which no subsampling fraction
#'   lowers.
#' @param min_n_stratum Optional minimum phase-2 issue per stratum, given as
#'   one number for every stratum, one per `frame` row, or a vector named by
#'   `frame$stratum` where an omitted stratum has no floor. Overrides
#'   `frame$min_n_stratum`. Both the continuous and the integer solution
#'   meet it. With `n_phase1` free, a floor can raise phase 1 until the expected
#'   classified pool reaches it. A [svyplan()] profile that sets it is an
#'   error unless the call gives `min_n_stratum` itself, because the floors
#'   of a profile apply to single-phase strata.
#' @param max_n_stratum Optional maximum phase-2 issue per stratum, in the
#'   same forms as `min_n_stratum`, overriding `frame$max_n_stratum`. Each
#'   stratum takes at most the smaller of its classified pool and its
#'   ceiling. A ceiling on a `take_all` stratum is an error, as is one set
#'   by a profile unless the call gives `max_n_stratum` itself.
#' @param n_classified Optional units phase 1 classified in each stratum,
#'   as a vector in frame order, a vector or one-way [table()] named by
#'   stratum, or a `frame$n_classified` column. It requires a fixed whole
#'   `n_phase1`, caps the phase-2 issue of each stratum and sets the realized
#'   phase-1 shares. With `N` finite, `N` is below `2^53` and the counts sum
#'   to at most `N * eligibility_rate`.
#' @param screening_assurance Optional probability in (0, 1) that phase 1
#'   classifies enough units for every floor set by `min_n_stratum`. The
#'   allowed shortfall is split equally across those strata (Bonferroni).
#'   With `n_phase1` free it raises phase 1 to the least size that meets
#'   the level. With `n_phase1` fixed, a size that does not meet it is an
#'   error.
#' @param screening_model Distribution of the classified counts for
#'   `screening_assurance`. `"binomial"` (default) classifies each phase-1
#'   unit independently into a stratum with probability
#'   `share * resp_rate * eligibility_rate`. `"hypergeometric"` draws
#'   without replacement from a finite whole `N` of at most `2^40` (about
#'   1.1e12) with whole stratum counts `N * share`, and requires complete
#'   classification.
#' @param assurance Probability in (0, 1), or `NULL` (default). Planning at
#'   the expected respondent count does not guarantee that the target will
#'   be reached. The shortfall probability depends on the response
#'   distribution and on integer rounding. With a level, the result also
#'   gives the issued sizes for which the required respondents arrive with
#'   at least that probability, from the binomial distribution of
#'   respondents.
#'
#'   The level is marginal, stratum by stratum. When units respond
#'   independently, the probability that every stratum reaches its target
#'   is the product of the levels, which is lower: three strata at 0.95
#'   give about 0.86 together. A familywise guarantee requires a higher
#'   level. The level is also conditional on the phase-1 pool. The assured
#'   phase-2 issue is compared with the pool, and a stratum that requires
#'   more than its pool is reported in a warning, because a larger phase 1,
#'   not a larger phase-2 issue, resolves it. The phase-1 composition is
#'   random unless phase 1 is a census, so the expected stratum shares
#'   behind the pool are not simultaneous lower bounds either.
#' @param single_deff Design effect of the single-phase comparator,
#'   default 1. It is a separate number from the stratum `deff` column
#'   because the comparator need not be fielded the same way as phase 2.
#' @param single_resp_rate Expected response rate of the single-phase
#'   comparator, in (0, 1], default 1.
#' @param single_cost Cost per unit of the single-phase design that skips
#'   phase 1 and measures the variable of interest directly. `NULL` (default)
#'   uses `sum(share * unit_cost)`, the baseline when `unit_cost` is the
#'   cost of measuring one unit. In a nonresponse follow-up design, a
#'   `unit_cost` of 0 means "already measured", not "free", and the
#'   baseline is the cost of one completed interview without follow-up,
#'   `phase1_cost / resp_rate`, given in `single_cost`.
#' @param fixed_cost Fixed overhead, not depending on sample size.
#'   Default 0. In budget mode only `budget - fixed_cost` is allocatable.
#' @param plan Optional [svyplan()] object providing design defaults.
#'
#' @return A `svyplan_twophase` object with components:
#' \describe{
#'   \item{`n`}{Named numeric vector `c(n_phase1 = , n_phase2 = )`, both
#'     whole, counting units **issued**.}
#'   \item{`responding`}{The same two quantities in expected
#'     **respondents**, `r_1 n_a` and `sum(r_{2h} W_h nu_h) n_a`. Issued
#'     and responding are different quantities and neither is an
#'     effective sample size. There is no single effective size for a
#'     two-phase design, because the two variance components have
#'     different design effects.}
#'   \item{`cv`}{Coefficient of variation achieved.}
#'   \item{`cost`}{Total cost, including `fixed_cost`.}
#'   \item{`detail`}{Per-stratum table: `stratum`, `share`, `sd`,
#'     `unit_cost`, `deff`, `resp_rate`, `.nu` (the subsampling fraction,
#'     as a share of the stratum's expected issued phase-1 units
#'     `W_h * n_phase1`. With `r_1` below 1 it is capped there, since
#'     phase 2 can only draw from the units phase 1 classified, and the
#'     fraction taken among those classified units is `.nu / r_1`),
#'     `.n_issued`, `.n_resp` (the expected responding part of
#'     `.n_issued`), and `take_all`, which is `TRUE`
#'     for strata given as `take_all` **and** for those the allocator
#'     truncated at `r_1`. Only a stratum given as `take_all` is kept at its
#'     whole pool, and a truncated one can be fielded
#'     below it. When a stratum bound is set, `.lower` and `.upper` give
#'     each stratum's whole floor and ceiling, `NA` where it has none. With
#'     `n_classified`, the columns `n_classified` and `.share_phase1` give
#'     each stratum's observed pool and its share of the classified units.
#'     The character, factor and logical columns of `frame` are kept after
#'     `stratum`.}
#'   \item{`single_phase`}{The design that skips phase 1 and measures the
#'     variable of interest directly, as `n`, `cv` and `cost` in whole
#'     units (the units the budget buys, or the next unit up to the
#'     target), its continuous form in `continuous` with the same names, plus
#'     `reaches_target`, and `better`, `TRUE` when that whole design is
#'     better than the two-phase integer solution. Two-phase
#'     sampling is not always an improvement, and this comparison shows
#'     when it is not. In `cv` mode, a comparator that cannot reach the
#'     target in a population of size `N` is capped at `N`, reports the
#'     coefficient of variation of a census, and is never better on cost
#'     alone.}
#'   \item{`status`, `search`}{The design is the cheapest whole design that
#'     meets the target in cv mode, and the most precise one the budget buys
#'     in budget mode, over every whole phase-1 size (or the one `n_phase1` fixes) and every
#'     whole phase-2 size its pool allows. A stratum supplied as `take_all`
#'     takes its whole pool at every phase-1 size. `status` is `"optimal"`
#'     when the search proved this, `"limit"` when a search limit stopped it
#'     first, and `"infeasible"` when a stratum is left unsampled, and
#'     `search` records the search, as Details describes. Cv mode
#'     stops with an error when no unit can be added. In budget mode a
#'     stratum whose expected phase-1 yield rounds below one unit, or that
#'     the budget cannot pay a unit for, is left unsampled with a warning,
#'     and the `cv` is then `Inf`. With `assurance`, the result also
#'     contains `assured`, the phase-2 issue per stratum at which the planned
#'     respondents arrive with that probability, `assured_phase1`, the
#'     phase-1 size at which the planned classified count `r_1 n_phase1`
#'     arrives with that probability, `pool`, the expected classified units
#'     per stratum at that size, `assured_capacity`, the pool capped at
#'     `max_n_stratum`, and `assured_cost`. `assured_feasible` is `FALSE`,
#'     with a warning, when `assured_phase1` exceeds a finite `N` or a fixed
#'     `n_phase1`, or when a stratum's `assured` issue exceeds its capacity.
#'     `assured_in_budget` states whether `assured_cost` fits the budget, `NA`
#'     in cv mode. With `screening_assurance`, it contains `screening`,
#'     with the least phase-1 size that meets the level, the probability
#'     per floored stratum, their familywise lower bound, and whether the
#'     design meets the level. With `n_classified`, it contains `variance`,
#'     the phase-1 and phase-2 terms of the variance.}
#'   \item{`params`}{Validated inputs, read back by [prec_twophase()]. They
#'     include the design decisions a stratum table cannot express, so that
#'     `n_twophase(prec_twophase(fit))` rebuilds this problem at the cv it
#'     achieved, not a new unconstrained one. They are the `take_all` set as
#'     given, a fixed `n_phase1`, the stratum bounds, observed counts, both assurance
#'     settings, the stratum means, and the comparator settings.
#'     [predict()] refits the design over a grid of scenarios.}
#'   \item{`continuous`}{The continuous solution: `n`, with the expected
#'     issue `sum(W_h * nu_h) * n_phase1` as `n_phase2`, `responding`,
#'     `cost`, `cv`, `detail` and its own `status`, `"optimal"` when it
#'     exists. In budget mode under stratum bounds, the expected pools can
#'     cost more than the budget while whole counts fit it. The status is
#'     then `"infeasible"`, and the sizes, `cost` and `cv` are `NA`.}
#' }
#'
#' @details
#' Write \eqn{W_h} for the stratum weight, \eqn{S_h} for the within-stratum
#' standard deviation, \eqn{c_h} for the incremental phase-2 unit cost,
#' \eqn{c_a} for the phase-1 unit cost, and \eqn{\nu_h} for the fraction of
#' the phase-1 stratum taken into phase 2. Ignoring the finite population
#' correction,
#'
#' \deqn{V = \frac{1}{n_a}\left[A + \sum_h \frac{W_h S_h^2}{\nu_h}\right],
#'       \qquad C = n_a\left[c_a + \sum_h c_h W_h \nu_h\right],}{V = 1/n_a [A + sum_h (W_h S_h^2)/nu_h ], C = n_a [c_a + sum_h c_h W_h nu_h ],}
#'
#' where \eqn{A} is the between-stratum component. Minimizing \eqn{VC},
#' which is free of \eqn{n_a}, gives
#'
#' \deqn{\nu_h = \frac{S_h}{\sqrt{c_h}}
#'       \sqrt{\frac{\tilde c_a}{\tilde A}},}{nu_h = S_h/sqrt(c_h) sqrt(ctilde_a/Atilde),}
#' \deqn{\tilde A = A + \sum_{h \in P} W_h S_h^2, \qquad
#'       \tilde c_a = c_a + \sum_{h \in P} c_h W_h,}{Atilde = A + sum_(h in P) W_h S_h^2, ctilde_a = c_a + sum_(h in P) c_h W_h,}
#'
#' where \eqn{P} is the set of pinned strata. The shape is Neyman-like,
#' \eqn{\nu_h \propto S_h/\sqrt{c_h}}{nu_h proportional to S_h/sqrt(c_h)}, but the overall scale is set by the
#' *between*-stratum variance, so a weak stratification raises every
#' \eqn{\nu_h} toward its cap, where phase 2 keeps every classified unit.
#'
#' Any \eqn{\nu_h} above the cap is truncated there and the stratum joins
#' \eqn{P}, which changes \eqn{\tilde A}{Atilde} and \eqn{\tilde c_a}{ctilde_a} and so the
#' remaining strata are re-solved. The cap is `r_1` rather than 1.
#' Phase 2 can only subsample the units that phase 1 classified, so a
#' stratum is "take-all" once it keeps all of them, not all of \eqn{N_h}.
#' Strata are pinned one at a time in decreasing \eqn{S_h/\sqrt{c_h}}{S_h/sqrt(c_h)},
#' because pinning lowers the multiplier and can bring others back below
#' the cap.
#'
#' ## After screening
#'
#' Once phase 1 has run, `n_classified` gives the units classified in each
#' stratum and `n_phase1` the phase-1 size. Phase 2 then draws from those
#' pools, and a stratum with no classified unit has no weight. A floor
#' still requires enough classified units. The variance adds the phase-1 term, at the
#' population shares and the classified total, to the phase-2 term at the
#' realized shares with a correction within each pool, and
#' `integer$variance` reports both.
#'
#' ## A stratum without variance
#'
#' The optimum sends \eqn{\nu_h}{nu_h} to zero as \eqn{S_h}{S_h} does, but
#' the estimator \eqn{\sum_h w_h \bar y_h}{sum_h w_h ybar_h} requires a
#' phase-2 mean in every stratum with classified units, so a zero fraction is outside the
#' model rather than its limit (Cochran, 1977, Sect. 12.2). A stratum with
#' `sd = 0` therefore takes one phase-2 unit, which costs \eqn{c_h}{c_h} and
#' adds no variance, and the optimum over the other strata is unchanged. In
#' the whole-unit design it requires a pool of at least one unit, as every
#' subsampled stratum does. When every stratum has `sd = 0` and the strata
#' share one mean, no trade-off remains, and the result is the smallest design
#' that observes every stratum, with cv 0 and a warning.
#'
#' ## The finite population correction
#'
#' With `N` set, the correction applies component by component and not to
#' the variance as a whole:
#'
#' \deqn{V = A\left(\frac{1}{n_a}-\frac{1}{N}\right)
#'       + \sum_h W_h S_h^2
#'         \left\{\frac{1}{\nu_h n_a}-\frac{1}{N}\right\}.}{V = A (1/n_a-1/N ) + sum_h W_h S_h^2 \{1/(nu_h n_a)-1/N \}.}
#'
#' Phase 1 estimates the stratum weights, so a phase-1 census makes the
#' between-stratum term vanish. The phase-2 terms vanish only when phase 2
#' also measures every unit it found. Scaling the whole variance by
#' \eqn{1 - n_a/N} would subtract \eqn{1/(\nu_h N)} in place of
#' \eqn{1/N} and so report a phase-1 census as a zero-variance design.
#' With `resp_rate` below 1, a phase-1 census does not classify every unit
#' of the frame, so both terms of the variance remain.
#'
#' ## Two design effects, not one
#'
#' The variance has two components, each with its own design effect,
#'
#' \deqn{V \approx \frac{1}{n_a}\left[d_1 A
#'       + \sum_h \frac{d_{2h} W_h S_h^2}{\nu_h}\right],}{V approx 1/n_a [d_1 A + sum_h (d_2h W_h S_h^2)/nu_h ],}
#'
#' so the optimum becomes \eqn{\nu_h \propto S_h\sqrt{d_{2h}/c_h}}{nu_h proportional to S_h sqrt(d_2h/c_h)} and
#' \eqn{\tilde A}{Atilde} is built from \eqn{d_1 A} and the pinned strata's
#' \eqn{d_{2h} W_h S_h^2}{d_2h W_h S_h^2}. Inflating the combined variance by a single
#' design effect is a different model, and an incorrect one for this
#' design.
#'
#' The two are design effects **for different variables**. `phase1_deff`
#' applies to what phase 1 explains, the between-stratum contrast.
#' The `deff` column applies to what is left for phase 2 to measure, the
#' within-stratum residual. A clustered phase 1 raises the first. A
#' stratifier that absorbs geographic variation lowers the second.
#'
#' The two are not independent. A stratifier built only from
#' between-cluster structure reduces the residual and so lowers `deff`, but
#' it makes the stratum nearly constant within a cluster and so raises
#' `phase1_deff` toward the cluster size. Under a clustered phase 1, the
#' first term can then dominate, and the design is worse than a
#' single-phase sample although the residual design effect is small. When
#' the stratification explains little, the phase-2 residual is close to the
#' whole variance, and the stratum `deff` is close to `single_deff`. A
#' value well below it with a weak stratifier understates the variance.
#'
#' In a clustered design each design effect is evaluated at a take the plan
#' itself sets. Divided by the number of clusters, `n_phase1` is the take
#' phase 1 screens in each cluster and `single_phase[["n"]]` the take of
#' the single-phase comparator. A phase-2 stratum is spread over the same
#' clusters, so its `deff` belongs at its own take, its `.n_issued` in
#' `$detail` divided by the number of clusters, and at the responding take
#' when the stratum has nonresponse. The aggregate `n_phase2` is not the
#' take of any stratum. A design effect measured in an earlier survey at
#' another take is converted, for instance as `1 + (m - 1) * rho` at the
#' new take `m` with intraclass correlation `rho`. The takes then change
#' with the plan, so the plan is recomputed until they are stable, which
#' takes a few iterations, as in the examples. The intraclass correlation
#' in the `deff` column is the correlation within a phase-2 stratum, lower
#' than the overall correlation but not zero.
#'
#' ## Response rates
#'
#' All costs and sample sizes count units issued. A cost quoted per
#' completed interview is converted to the issued basis, which is
#' `c_contact + resp_rate * c_complete` for a contact cost and a completion
#' cost.
#'
#' Response enters each component separately, `d_1` becoming `d_1/r_1`
#' and `d_{2h}` becoming `d_{2h}/r_{2h}`, so a phase-2 stratum with a low
#' response rate is subsampled differently, instead of one factor
#' inflating the whole design. A response rate common to everything
#' scales the sample needed for a precision target but cancels from the
#' relative allocation. Phase- or stratum-specific rates change it.
#'
#' This is an expected-information calculation and **not** a bias
#' adjustment. Dividing by a response rate assumes response is ignorable
#' within the strata of `frame`, an assumption about the strata and not a
#' property of the computation. No sample size removes nonresponse bias.
#' When the assumption is doubtful, a follow-up phase for the
#' nonrespondents, described below, is the design alternative.
#'
#' Nonresponse follow-up is the two-stratum case. Respondents take
#' `unit_cost = 0` and `take_all = TRUE`, the nonrespondent stratum is left
#' free to be subsampled, and there is no between-stratum component. The
#' optimum reduces to the standard result
#' \eqn{\nu = \sqrt{c_1/(c_2\theta)}}{nu = sqrt(c_1/(c_2 theta))}, for a
#' phase-1 unit cost \eqn{c_1}, a follow-up unit cost \eqn{c_2} and a
#' respondent share \eqn{\theta}.
#'
#' ## The whole-unit search
#'
#' The integer solution in `integer` comes from a search over phase-1 sizes
#' that is exact unless a limit stops it. The search stops after 2,000 exact
#' solves, and each solve after 5,000 nodes. `status` is then `"limit"`, the
#' design is the best one found, and `search` records the solves used, which
#' limit stopped it, and `gap` when a bound is known. The gap is the relative
#' distance between the design returned and a bound on the best whole design,
#' in cost for cv mode and in variance for budget mode. The print shows a
#' search line only when `status` is not `"optimal"`. With `N = Inf` and a
#' phase-1 cost far below the phase-2 costs, the range of phase-1 sizes is
#' wide, and the search can be long and stop at a limit. A finite `N` or a
#' fixed `n_phase1` narrows it.
#'
#' @references
#' Cochran, W. G. (1977). *Sampling Techniques*, 3rd ed. Wiley. Sections
#' 12.2 to 12.4.
#'
#' Fuller, W. A. (2009). \emph{Sampling Statistics}. Wiley. Section 3.3.
#'
#' Neyman, J. (1938). Contribution to the theory of sampling human
#' populations. \emph{Journal of the American Statistical Association},
#' 33(201), 101--116.
#'
#' S\enc{ä}{ae}rndal, C.-E., Swensson, B., and Wretman, J. (1992).
#' \emph{Model Assisted Survey Sampling}. Springer. Section 15.4.
#'
#' Valliant, R., Dever, J. A., and Kreuter, F. (2018). \emph{Practical Tools
#' for Designing and Weighting Survey Samples}, 2nd ed. Springer. Section
#' 17.5.2.
#'
#' @family two-phase design functions
#' @seealso [prec_twophase()] for the inverse, [n_alloc()] for
#'   single-phase stratified allocation, [n_cluster()] for the multistage
#'   analogue.
#'
#' @examples
#' # Double sampling for stratification. A screener splits the frame into
#' # four groups, and the variable of interest is measured on a subsample.
#' frame <- data.frame(
#'   stratum   = c("A", "B", "C", "D"),
#'   share     = c(0.35, 0.25, 0.25, 0.15),
#'   sd        = c(12, 25, 8, 40),
#'   mean      = c(40, 70, 35, 90),
#'   unit_cost = c(20, 50, 10, 90)
#' )
#' n_twophase(frame, phase1_cost = 1, budget = 50000)
#'
#' # A floor of 300 in stratum D and a ceiling of 200 in stratum A
#' n_twophase(frame, phase1_cost = 1, budget = 50000,
#'            min_n_stratum = c(D = 300), max_n_stratum = c(A = 200))
#'
#' # A weak stratification raises the fractions, a stratum that reaches 1
#' # is reported as take-all, and the single-phase design is better.
#' flat <- transform(frame, mean = c(55, 56, 55, 56))
#' n_twophase(flat, phase1_cost = 1, budget = 50000)
#'
#' # A clustered design over 1,000 clusters, with an intraclass correlation
#' # of 0.1 and of 0.03 within a phase-2 stratum. Each design effect is
#' # evaluated at the take the plan returns, each stratum at its own, so the
#' # plan is recomputed until the takes are stable.
#' clustered <- transform(frame, unit_cost = c(2, 5, 1, 9))
#' m1 <- m <- 10
#' m2 <- rep(10, nrow(clustered))
#' for (i in 1:6) {
#'   fit <- n_twophase(transform(clustered, deff = 1 + (m2 - 1) * 0.03),
#'                     phase1_cost = 1, budget = 50000,
#'                     phase1_deff = 1 + (m1 - 1) * 0.1,
#'                     single_deff = 1 + (m - 1) * 0.1)
#'   m1 <- fit$n[["n_phase1"]] / 1000
#'   m2 <- fit$detail$.n_issued / 1000
#'   m <- fit$single_phase[["n"]] / 1000
#' }
#' rbind(stratum_take = m2, deff = fit$detail$deff)
#' fit
#'
#' # Nonresponse follow-up. Respondents are already measured, so they have
#' # no further cost and are all kept. Only the nonrespondents are
#' # subsampled.
#' theta <- 0.5
#' nrfu <- data.frame(
#'   stratum   = c("respondents", "nonrespondents"),
#'   share     = c(theta, 1 - theta),
#'   sd        = c(1, 1),
#'   unit_cost = c(0, 200),
#'   take_all  = c(TRUE, FALSE)
#' )
#' # A unit_cost of 0 means "already measured", not "free", so the
#' # single-phase baseline is given, the cost of one completed interview
#' n_twophase(nrfu, phase1_cost = 50, budget = 100000, mean = 1,
#'            single_cost = 50 / theta)
#'
#' @export
n_twophase <- function(frame, ...) {
  if (!missing(frame)) {
    .refuse_result_as_input(frame, "frame", "n_twophase")
    .res <- .dispatch_plan(frame, "frame", n_twophase.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("n_twophase")
}

#' @rdname n_twophase
#' @export
n_twophase.default <- function(
  frame,
  ...,
  phase1_cost,
  cv = NULL,
  budget = NULL,
  between = NULL,
  mean = NULL,
  N = Inf,
  n_phase1 = NULL,
  min_n_stratum = NULL,
  max_n_stratum = NULL,
  n_classified = NULL,
  assurance = NULL,
  screening_assurance = NULL,
  screening_model = c("binomial", "hypergeometric"),
  phase1_deff = 1,
  resp_rate = 1,
  eligibility_rate = 1,
  single_deff = 1,
  single_resp_rate = 1,
  single_cost = NULL,
  fixed_cost = 0,
  plan = NULL
) {
  .check_target_range(cv = cv)
  .plan_refuse_default(
    plan,
    "deff",
    "n_twophase",
    "'phase1_deff' and 'single_deff'"
  )
  .twophase_refuse_profile_bounds(plan, "n_twophase", names(match.call()))
  merged <- .merge_plan_args(
    plan,
    n_twophase.default,
    match.call(),
    environment()
  )
  if (!is.null(merged)) {
    return(do.call(n_twophase.default, c(merged, list(...))))
  }
  frame <- .check_table_columns(frame, "'frame'", "twophase")
  .check_unused_dots(...)

  spec <- .twophase_frame(frame, between, mean)
  screening_model <- match.arg(screening_model)
  n_classified <- .twophase_classified(
    n_classified,
    frame,
    spec$stratum,
    n_phase1
  )
  # an evaluation can price a fully pinned design; an allocation has nothing
  # left to choose
  if (all(spec$pinned) && is.null(n_classified)) {
    stop(
      "every stratum is 'take_all'; nothing is left to subsample",
      call. = FALSE
    )
  }
  if (missing(phase1_cost)) {
    stop("'phase1_cost' is required", call. = FALSE)
  }
  check_scalar(phase1_cost, "phase1_cost")
  .check_twophase_deff(phase1_deff, "phase1_deff")
  .check_twophase_deff(single_deff, "single_deff")
  check_resp_rate(resp_rate)
  check_resp_rate(eligibility_rate, "eligibility_rate")
  check_resp_rate(single_resp_rate, "single_resp_rate")
  check_population_size(N)
  check_fixed_cost(fixed_cost, budget)
  if (is.null(cv) == is.null(budget)) {
    stop("supply exactly one of 'cv' or 'budget'", call. = FALSE)
  }
  if (!is.null(n_phase1)) {
    check_scalar(n_phase1, "n_phase1")
    if (n_phase1 > N) {
      stop("'n_phase1' exceeds the population size 'N'", call. = FALSE)
    }
  }
  .twophase_check_classified(n_classified, spec, N, eligibility_rate)
  if (!is.null(assurance)) {
    if (
      !is.numeric(assurance) ||
        length(assurance) != 1L ||
        is.na(assurance) ||
        assurance <= 0 ||
        assurance >= 1
    ) {
      stop("'assurance' must be a probability in (0, 1)", call. = FALSE)
    }
  }

  min_n_stratum <- .resolve_min_n_stratum(min_n_stratum, frame)
  max_n_stratum <- .resolve_max_n_stratum(max_n_stratum, frame)
  H <- length(spec$W)
  min_raw <- if (is.null(min_n_stratum)) {
    rep(NA_real_, H)
  } else {
    rep_len(min_n_stratum, H)
  }
  max_raw <- if (is.null(max_n_stratum)) {
    rep(NA_real_, H)
  } else {
    rep_len(max_n_stratum, H)
  }
  has_min <- !is.na(min_raw)
  has_max <- !is.na(max_raw)
  has_bounds <- any(has_min) || any(has_max)
  min_h <- ifelse(has_min, min_raw, 0)
  max_h <- ifelse(has_max, max_raw, Inf)
  if (any(has_min & has_max & min_h > max_h + 1e-8)) {
    bad <- spec$stratum[has_min & has_max & min_h > max_h + 1e-8]
    stop(
      sprintf(
        "constraints are infeasible: 'min_n_stratum' exceeds 'max_n_stratum' in %s",
        paste(sQuote(bad), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  if (any(spec$pinned & has_max)) {
    bad <- spec$stratum[spec$pinned & has_max]
    stop(
      sprintf(
        "constraints are infeasible: 'max_n_stratum' cannot be set on 'take_all' stratum %s. Set 'max_n_stratum' to NA on 'take_all' strata or drop 'take_all'",
        paste(sQuote(bad), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  lo_i <- pmax(1, ceiling(min_h - 1e-9))
  hi_i <- ifelse(has_max, floor(max_h + 1e-9), Inf)
  if (any(lo_i > hi_i)) {
    bad <- spec$stratum[lo_i > hi_i]
    stop(
      sprintf(
        "no integer phase-2 sample size satisfies 'min_n_stratum' and 'max_n_stratum' in %s",
        paste(sQuote(bad), collapse = ", ")
      ),
      call. = FALSE
    )
  }

  spec_input <- spec
  r1_eff <- resp_rate * eligibility_rate
  if (!is.null(n_classified)) {
    r1_eff <- sum(n_classified) / n_phase1
    spec$W <- n_classified / sum(n_classified)
    spec$pinned <- spec$pinned | n_classified == 0
    spec$S[n_classified == 0] <- 0
    spec$classified <- n_classified
  }
  screening <- .twophase_screening(
    screening_assurance,
    screening_model,
    lo_i,
    has_min,
    spec_input$W,
    r1_eff,
    N,
    n_phase1,
    n_classified
  )
  screening_min <- screening$n_min %||% 1
  n1_min_int <- 1
  if (any(has_min)) {
    yield_min <- r1_eff * spec$W[has_min]
    n1_min_cont <- max(min_h[has_min] / yield_min)
    n1_min_int <- .twophase_phase1_min(lo_i[has_min], yield_min)
    if (!is.null(n_phase1)) {
      short <- has_min &
        r1_eff * spec$W * n_phase1 <
          min_h - pmin(1e-3, 8 * .Machine$double.eps * min_h)
      if (any(short)) {
        bad <- spec$stratum[short]
        stop(
          sprintf(
            "'min_n_stratum' exceeds the phase-1 classified pool at this 'n_phase1' in %s",
            paste(sQuote(bad), collapse = ", ")
          ),
          call. = FALSE
        )
      }
      n1_w <- min(
        floor(N),
        if (is.null(budget)) ceiling(n_phase1) else floor(n_phase1)
      )
      pool <- n_classified %||% .twophase_pool(n1_w, r1_eff * spec$W)
      if (any(has_min & pool < lo_i)) {
        bad <- spec$stratum[has_min & pool < lo_i]
        stop(
          sprintf(
            "'min_n_stratum' exceeds the whole phase-1 classified pool at this 'n_phase1' in %s",
            paste(sQuote(bad), collapse = ", ")
          ),
          call. = FALSE
        )
      }
    } else if (is.finite(N)) {
      if (n1_min_cont > N + pmin(1e-3, 8 * .Machine$double.eps * N)) {
        stop(
          "'min_n_stratum' exceeds what a phase-1 census of 'N' units can classify",
          call. = FALSE
        )
      }
      if (n1_min_int > floor(N)) {
        stop(
          "'min_n_stratum' exceeds what a phase-1 census of 'N' units can classify in whole units",
          call. = FALSE
        )
      }
    }
  }
  d2_eff <- spec$d2 / spec$r2
  a_eff <- phase1_deff * spec_input$A / r1_eff
  if (!is.null(budget)) {
    check_scalar(budget, "budget")
  }
  if (!is.null(cv)) {
    check_scalar(cv, "cv")
    if (!is.finite(spec$mu)) {
      stop(
        "'mean' is required in cv mode, as the argument or as a 'mean' or 'p' column of 'frame'",
        call. = FALSE
      )
    }
    if (spec$mu == 0) {
      stop("'cv' is undefined at 'mean' = 0", call. = FALSE)
    }
  }

  # Deff-inflated, response-unadjusted; divided by eligibility_rate so
  # var_pop / N equals the eligible-population census term over N * eligibility_rate.
  var_pop <- (phase1_deff *
    spec_input$A +
    sum(spec_input$d2 * spec_input$W * spec_input$S^2)) /
    eligibility_rate
  observed_variance <- NULL
  if (!is.null(n_classified)) {
    observed_variance <- .twophase_observed_variance(
      spec,
      n_classified,
      N,
      eligibility_rate,
      var_pop
    )
    a_eff <- n_phase1 *
      (observed_variance$phase1 - observed_variance$fpc_phase2 + var_pop / N)
  }
  # at nu_max rather than 1, the floor no amount of subsampling can beat
  var_floor <- a_eff + sum(d2_eff * spec$W * spec$S^2 / r1_eff)

  # A zero-variance stratum still needs its mean observed, so it takes one
  # phase-2 unit, or what its pool holds below that.
  zero <- spec$S == 0 & !spec$pinned
  floor_count <- function(n1) pmin(1, r1_eff * spec$W[zero] * n1)
  floor_cost <- function(n1) sum(spec$cost[zero] * floor_count(n1))

  # take-all strata must be measured whatever is left, so their cost is
  # as mandatory as the screening itself
  mandatory <- phase1_cost +
    sum(spec$cost[spec$pinned] * spec$W[spec$pinned] * r1_eff)

  # The multiplier at a fixed phase-1 size, which the caller's 'n_phase1'
  # sets, or the census a free phase 1 is capped at.
  fixed_lambda <- function(n1, census = FALSE) {
    if (!is.null(budget)) {
      allocatable <- (budget - fixed_cost - floor_cost(n1)) / n1
      if (allocatable <= mandatory) {
        stop(
          sprintf(
            paste(
              "the budget does not reach phase 2 at this 'n_phase1':",
              "screening %s units%s costs %s of the %s available"
            ),
            format(n1),
            if (any(spec$pinned)) {
              " and measuring the take-all strata"
            } else {
              " alone"
            },
            format(round(mandatory * n1)),
            format(round(budget - fixed_cost))
          ),
          call. = FALSE
        )
      }
      return(.twophase_fixed_lambda(
        spec$W,
        spec$S,
        spec$cost,
        d2_eff,
        allocatable,
        "budget"
      ))
    }
    target_var <- n1 * ((cv * spec$mu)^2 + var_pop / N)
    if (target_var <= var_floor) {
      if (census) {
        stop(
          sprintf(
            paste(
              "the target 'cv' is not reachable from a frame of size 'N':",
              "a phase-1 census that sends every classified unit to phase 2",
              "still gives cv = %s"
            ),
            formatC(
              .twophase_cv(n1, var_floor, spec$mu, N, var_pop),
              format = "f",
              digits = 5
            )
          ),
          call. = FALSE
        )
      }
      stop(
        sprintf(
          paste(
            "the target 'cv' is out of reach at this 'n_phase1':",
            "carrying every classified unit into phase 2 still leaves",
            "cv = %s, because the between-stratum component and the",
            "phase-2 residual are both fixed by 'n_phase1'"
          ),
          formatC(
            .twophase_cv(n1, var_floor, spec$mu, N, var_pop),
            format = "f",
            digits = 5
          )
        ),
        call. = FALSE
      )
    }
    .twophase_fixed_lambda(spec$W, spec$S, spec$cost, d2_eff, target_var, "cv")
  }
  solve_nu <- function(lambda_fn) {
    .twophase_nu(
      spec$W,
      spec$S,
      spec$cost,
      d2_eff,
      phase1_cost,
      a_eff,
      spec$pinned,
      nu_max = r1_eff,
      lambda_fn = lambda_fn,
      skip = zero
    )
  }
  unit_terms <- function(nu) {
    list(
      var = a_eff + sum(ifelse(spec$S > 0, d2_eff * spec$W * spec$S^2 / nu, 0)),
      cost = phase1_cost + sum(spec$cost * spec$W * nu)
    )
  }

  if (var_pop == 0) {
    warning(
      paste(
        "every stratum has 'sd' = 0 and the strata share one",
        "mean, so the outcome has no variability to plan for. The",
        "smallest design that observes it in every stratum is",
        "returned"
      ),
      call. = FALSE
    )
  }
  degenerate <- var_pop == 0 && is.null(n_classified)
  continuous_status <- "optimal"
  # Whole take-all pools can fit a budget their expected sizes exceed.
  whole_only <- FALSE
  if (!is.null(budget) && !is.null(n_phase1) && !degenerate) {
    n1_w <- floor(min(n_phase1, N))
    pool_w <- .twophase_pool(n1_w, r1_eff * spec$W)
    least_w <- fixed_cost +
      phase1_cost * n1_w +
      sum(spec$cost * ifelse(spec$pinned, pool_w, 1))
    whole_only <- (budget - fixed_cost - floor_cost(n_phase1)) / n_phase1 <=
      mandatory &&
      all(pool_w[!spec$pinned] >= 1) &&
      least_w <= .budget_room(budget)
  }
  if (degenerate) {
    n1_floor <- if (any(has_min)) {
      max(min_h[has_min] / (r1_eff * spec$W[has_min]))
    } else {
      0
    }
    n1 <- n_phase1 %||%
      min(
        N,
        max(
          1,
          screening_min,
          n1_floor,
          if (any(zero)) ceiling(1 / (r1_eff * min(spec$W[zero])) - 1e-9) else 1
        )
      )
    nu <- ifelse(spec$pinned, r1_eff, 0)
    if (any(zero)) {
      z_cnt <- pmax(
        min_h[zero],
        pmin(1, max_h[zero], r1_eff * spec$W[zero] * n1)
      )
      nu[zero] <- z_cnt / (spec$W[zero] * n1)
    }
    fit <- list(nu = nu, pinned = spec$pinned)
  } else if (has_bounds || !is.null(n_classified) || whole_only) {
    solved <- .twophase_solve_bounded(
      spec = spec,
      phase1_cost = phase1_cost,
      a_eff = a_eff,
      d2_eff = d2_eff,
      r1_eff = r1_eff,
      var_pop = var_pop,
      cv = cv,
      budget = budget,
      fixed_cost = fixed_cost,
      N = N,
      n_phase1 = n_phase1,
      min_h = min_h,
      max_h = max_h,
      has_min = has_min,
      screening_min = screening$n_min %||% 0
    )
    if (is.null(solved)) {
      continuous_status <- "infeasible"
      n1 <- n_phase1 %||% max(screening_min, n1_min_int)
      nu <- numeric(H)
      fit <- list(pinned = spec$pinned)
    } else {
      n1 <- solved$n1
      nu <- solved$nu
      fit <- list(pinned = solved$pinned)
    }
  } else {
    fit <- solve_nu(if (!is.null(n_phase1)) fixed_lambda(n_phase1))
    n1 <- n_phase1
    if (is.null(n1)) {
      u <- unit_terms(fit$nu)
      n1 <- if (!is.null(budget)) {
        room <- budget - fixed_cost
        if (
          any(zero) && room > 0 && u$cost > 0 && floor_cost(room / u$cost) > 0
        ) {
          # Spend equals room where n1 * u$cost + floor_cost(n1) does, an
          # increasing function of n1.
          stats::uniroot(
            function(m) m * u$cost + floor_cost(m) - room,
            c(0, room / u$cost),
            tol = 1e-10
          )$root
        } else {
          room / u$cost
        }
      } else {
        u$var / ((cv * spec$mu)^2 + var_pop / N)
      }
      if (!is.null(budget) && (!is.finite(n1) || n1 <= 0)) {
        stop("'budget' does not cover a single phase-1 unit", call. = FALSE)
      }
      if (n1 > N) {
        n1 <- N
        fit <- solve_nu(fixed_lambda(N, census = TRUE))
      }
    }
    nu <- fit$nu
    nu[zero] <- floor_count(n1) / (spec$W[zero] * n1)
  }
  # any non-positive fraction means the constraints could not be met
  if (
    identical(continuous_status, "optimal") &&
      (any(!is.finite(nu)) || any(nu <= 0 & spec$W > 0))
  ) {
    stop(
      paste(
        "the constraints imply a non-positive subsampling fraction, so",
        "there is no feasible allocation; check 'budget' or 'n_phase1'",
        "against the cost of the take-all strata"
      ),
      call. = FALSE
    )
  }
  u <- unit_terms(nu)
  var_unit <- u$var
  cost_unit <- u$cost
  cost <- fixed_cost + n1 * cost_unit
  if (
    identical(continuous_status, "optimal") &&
      !is.null(budget) &&
      cost > budget * (1 + 1e-9)
  ) {
    stop(
      sprintf(
        paste(
          "the budget does not cover the smallest design that observes",
          "every stratum, which costs %s"
        ),
        format(signif(cost, 6))
      ),
      call. = FALSE
    )
  }

  cv_out <- .twophase_cv(n1, var_unit, spec$mu, N, var_pop)
  if (!is.null(cv) && is.finite(cv_out) && cv_out > cv * (1 + 1e-6)) {
    stop(
      sprintf(
        "the allocation reaches cv = %s, short of the target %s",
        formatC(cv_out, format = "f", digits = 5),
        format(cv)
      ),
      call. = FALSE
    )
  }
  single <- .twophase_single(
    spec_input,
    cv,
    budget,
    N,
    fixed_cost,
    single_cost,
    single_deff,
    single_resp_rate,
    eligibility_rate = eligibility_rate
  )

  mode <- if (is.null(budget)) "cv" else "budget"
  operational <- .twophase_integerize(
    n1,
    nu,
    spec,
    phase1_cost,
    a_eff,
    d2_eff,
    r1_eff,
    mode,
    budget %||% Inf,
    fixed_cost,
    N,
    spec$mu,
    var_pop,
    target_cv = cv,
    n1_fixed = !is.null(n_phase1),
    lo_i = lo_i,
    hi_i = hi_i,
    has_min = has_min,
    screening_min = screening_min
  )
  if (identical(continuous_status, "infeasible")) {
    if (operational$status == "infeasible") {
      stop(
        if (is.null(n_phase1)) {
          "the budget cannot fund 'min_n_stratum' and the phase-1 screening it requires"
        } else {
          "the budget cannot fund phase 1, 'take_all' strata, and 'min_n_stratum' at this 'n_phase1'"
        },
        call. = FALSE
      )
    }
    if (any(spec$W > 0 & operational$n_int == 0)) {
      stop(
        "the search limit was reached before finding a feasible whole design",
        call. = FALSE
      )
    }
    n1 <- NA_real_
    nu <- rep(NA_real_, H)
    cost <- NA_real_
    cv_out <- NA_real_
  }
  # Compare the whole designs. In cv mode a cheaper comparator that misses the
  # target is not an alternative, so it does not win on cost alone.
  single$better <- if (!is.null(budget)) {
    # Two designs at the same precision, a census on both sides included,
    # are told apart by what they cost.
    tied <- isTRUE(
      is.finite(operational$cv) &&
        abs(single$cv - operational$cv) <=
          1e-9 * max(single$cv, operational$cv, 1)
    )
    isTRUE(
      is.finite(single$cv) &&
        !is.na(operational$cv) &&
        if (tied) {
          single$cost < operational$cost
        } else {
          single$cv < operational$cv
        }
    )
  } else {
    isTRUE(
      single$reaches_target &&
        is.finite(single$cost) &&
        single$cost < operational$cost
    )
  }
  if (!is.null(assurance)) {
    operational <- .twophase_response_assurance(
      operational,
      spec,
      r1_eff,
      hi_i,
      n_phase1,
      N,
      assurance,
      phase1_cost,
      fixed_cost,
      budget
    )
  }
  if (!is.null(screening)) {
    probability <- screening$probability(operational$n[["n_phase1"]])
    operational$screening <- list(
      model = screening_model,
      level = screening_assurance,
      n_phase1_min = screening_min,
      probability = stats::setNames(probability, spec$stratum[has_min]),
      familywise_lower = max(0, 1 - sum(1 - probability)),
      meets_level = operational$n[["n_phase1"]] >= screening_min
    )
  }

  detail <- data.frame(
    stratum = spec$stratum,
    share = spec_input$W,
    sd = spec_input$S,
    unit_cost = spec$cost,
    deff = spec$d2,
    resp_rate = spec$r2,
    .nu = nu,
    .n_issued = nu * spec$W * n1,
    .n_resp = spec$r2 * nu * spec$W * n1,
    take_all = fit$pinned & spec$W > 0,
    stringsAsFactors = FALSE
  )
  if (has_bounds) {
    detail$.lower <- ifelse(has_min, lo_i, NA_real_)
    detail$.upper <- ifelse(has_max, hi_i, NA_real_)
  }
  if (!is.null(n_classified)) {
    detail$n_classified <- n_classified
    detail$.share_phase1 <- spec$W
    operational$variance <- c(
      phase1 = observed_variance$phase1,
      phase2 = .twophase_conditional_variance(
        spec,
        d2_eff,
        operational$n_int,
        observed_variance$fpc_phase2
      )
    )
  }

  detail <- .alloc_carry_labels(detail, frame)$detail
  out <- .new_svyplan_twophase(
    n = c(n_phase1 = n1, n_phase2 = sum(spec$W * nu) * n1),
    responding = c(
      n_phase1 = r1_eff * n1,
      n_phase2 = sum(spec$r2 * spec$W * nu) * n1
    ),
    cv = cv_out,
    cost = cost,
    detail = detail,
    single_phase = single,
    params = c(
      list(
        phase1_cost = phase1_cost,
        between = spec$A,
        mean = spec$mu,
        N = N,
        phase1_deff = phase1_deff,
        single_deff = single_deff,
        resp_rate = resp_rate,
        single_resp_rate = single_resp_rate,
        n_phase1_fixed = n_phase1,
        min_n_stratum = min_n_stratum,
        max_n_stratum = max_n_stratum,
        n_classified = n_classified,
        assurance = assurance,
        screening_assurance = screening_assurance,
        screening_model = screening_model,
        population_inputs = list(
          mean_h = spec_input$mean_h,
          between = between,
          mean = mean
        ),
        fixed_cost = fixed_cost,
        mode = mode,
        cv_target = cv,
        budget = budget,
        single_cost = single_cost,
        # the strata the caller pinned, which is not the same set as the
        # `take_all` column: that also flags the ones the allocator truncated
        take_all = spec_input$pinned
      ),
      if (eligibility_rate != 1) list(eligibility_rate = eligibility_rate)
    )
  )
  out <- .store_solutions(
    out,
    .twophase_integer(operational, detail, spec, r1_eff)
  )
  out$continuous$status <- continuous_status
  out
}

#' Refuse stratum bounds from a profile
#'
#' A profile's floors and ceilings bound single-phase strata, so they would
#' bound the phase-2 issue by accident.
#' @keywords internal
#' @noRd
.twophase_refuse_profile_bounds <- function(plan, fn, explicit) {
  inherited <- setdiff(c("min_n_stratum", "max_n_stratum"), explicit)
  for (bound in inherited) {
    if (inherits(plan, "svyplan_profile") && !is.null(plan$defaults[[bound]])) {
      stop(
        sprintf(
          "the profile sets '%s', a bound on single-phase strata. Give '%s' to %s() itself to bound the phase-2 issue, or '%s = NULL' for none",
          bound,
          bound,
          fn,
          bound
        ),
        call. = FALSE
      )
    }
  }
  invisible(NULL)
}

#' Whole part of a nonnegative count computed in floating point
#'
#' A value a few rounding steps below a whole number is that number, so a
#' count rebuilt from rates, such as `N * (k / N)`, gives `k` back. The
#' window is capped at 1e-3 units, which covers counts up to about 1e12.
#' @keywords internal
#' @noRd
.twophase_whole <- function(x) {
  out <- floor(x)
  near <- is.finite(x) &
    out + 1 - x <= pmin(1e-3, 8 * .Machine$double.eps * x)
  out[near] <- out[near] + 1
  out
}

#' The integer solution of a two-phase design
#'
#' The search result, with the per-stratum issue moved to a stratum table
#' read at the whole sizes.
#' @keywords internal
#' @noRd
.twophase_integer <- function(operational, detail, spec, r1) {
  take <- operational$n_int
  n1 <- operational$n[["n_phase1"]]
  out <- operational
  out$n_int <- NULL
  out <- c(
    out["n"],
    list(responding = c(n_phase1 = r1 * n1, n_phase2 = sum(spec$r2 * take))),
    out[setdiff(names(out), "n")]
  )
  d <- detail
  d$.nu <- ifelse(spec$W > 0 & n1 > 0, take / (spec$W * n1), 0)
  d$.n_issued <- take
  d$.n_resp <- spec$r2 * take
  out$detail <- d
  out
}

#' Whole classified pools under the expected-share model
#' @keywords internal
#' @noRd
.twophase_pool <- function(n1, yield) {
  expected <- n1 * yield
  expected[yield == 0 & is.nan(expected)] <- 0
  .twophase_whole(expected)
}

#' Smallest whole phase-1 size whose pool can hold the requested takes
#' @keywords internal
#' @noRd
.twophase_phase1_min <- function(lo, yield) {
  if (length(lo) == 0L) {
    return(1)
  }
  if (any(yield <= 0)) {
    return(Inf)
  }
  n <- max(1, ceiling(lo / yield))
  if (n > 2^53) {
    return(Inf)
  }
  while (n > 1 && all(.twophase_pool(n - 1, yield) >= lo)) {
    n <- n - 1
  }
  while (n < 2^53 && any(.twophase_pool(n, yield) < lo)) {
    n <- n + 1
  }
  if (any(.twophase_pool(n, yield) < lo)) Inf else n
}

#' Size phase 1 to meet phase-2 issue floors with a probability guarantee
#' @keywords internal
#' @noRd
.twophase_screening <- function(
  level,
  model,
  lo,
  has_min,
  W,
  yield,
  N,
  n1,
  observed
) {
  if (is.null(level)) {
    if (model != "binomial") {
      stop("'screening_model' requires 'screening_assurance'", call. = FALSE)
    }
    return(NULL)
  }
  if (
    !is.numeric(level) ||
      length(level) != 1L ||
      is.na(level) ||
      level <= 0 ||
      level >= 1
  ) {
    stop("'screening_assurance' must be a probability in (0, 1)", call. = FALSE)
  }
  if (!any(has_min) || !is.null(observed)) {
    stop(
      "'screening_assurance' requires phase-2 floors and a phase-1 sample yet to be screened",
      call. = FALSE
    )
  }
  target <- lo[has_min]
  tail_limit <- (1 - level) / length(target)
  if (model == "hypergeometric") {
    if (is.finite(N) && N > 2^40) {
      stop(
        "hypergeometric screening requires 'N' at most 2^40 (about 1.1e12), where stratum counts rebuilt from shares are whole. The binomial model approximates it when 'n_phase1' is a small fraction of 'N'",
        call. = FALSE
      )
    }
    counts <- N * W
    whole <- round(counts)
    if (
      !is.finite(N) ||
        N != floor(N) ||
        yield != 1 ||
        any(
          abs(counts - whole) > pmin(1e-3, 8 * .Machine$double.eps * counts)
        ) ||
        sum(whole) != N
    ) {
      stop(
        "hypergeometric screening requires a finite whole 'N', whole stratum counts, and complete classification",
        call. = FALSE
      )
    }
    counts <- whole[has_min]
    shortfall <- function(n) stats::phyper(target - 1, counts, N - counts, n)
  } else {
    probability <- yield * W[has_min]
    shortfall <- function(n) stats::pbinom(target - 1, n, probability)
  }
  passes <- function(n) all(shortfall(n) <= tail_limit)
  cap <- min(floor(N), 2^53)
  if (!is.null(n1)) {
    cap <- min(cap, floor(n1))
  }
  a <- 0
  b <- min(cap, max(target))
  while (b < cap && !passes(b)) {
    b <- min(cap, 2 * b)
  }
  if (!passes(b)) {
    stop(
      "the phase-1 capacity cannot meet 'screening_assurance'",
      call. = FALSE
    )
  }
  while (b - a > 1) {
    m <- a + floor((b - a) / 2)
    if (passes(m)) b <- m else a <- m
  }
  list(n_min = b, probability = function(n) 1 - shortfall(n))
}

#' Response assurance conditional on phase-1 capacity
#' @keywords internal
#' @noRd
.twophase_response_assurance <- function(
  operational,
  spec,
  yield,
  hi,
  n_phase1,
  N,
  assurance,
  phase1_cost,
  fixed_cost,
  budget
) {
  o <- operational
  n1 <- o$n[["n_phase1"]]
  need <- .assure_size(o$n_int * spec$r2, spec$r2, assurance)
  proposed <- if (is.null(spec$classified)) {
    .assure_size(n1 * yield, yield, assurance)
  } else {
    n1
  }
  available <- if (is.null(n_phase1)) min(N, proposed) else n1
  pool <- spec$classified %||% .twophase_pool(available, yield * spec$W)
  ceiling_pool <- spec$classified %||% .twophase_pool(N, yield * spec$W)
  o$assured_phase1 <- proposed
  o$pool <- pool
  o$assured_capacity <- pmin(pool, hi)
  o$assured <- ifelse(spec$pinned, pmax(pool, need), need)
  o$assured_cost <- fixed_cost +
    phase1_cost * proposed +
    sum(spec$cost * o$assured)
  o$assured_in_budget <- if (is.null(budget)) {
    NA
  } else {
    o$assured_cost <= .budget_room(budget)
  }

  labels <- function(x) paste(sQuote(spec$stratum[x]), collapse = ", ")
  beyond <- need > ceiling_pool
  capped <- need > hi
  short <- need > pool & !beyond & !capped
  fixed_short <- !is.null(n_phase1) && proposed > n1
  o$assured_feasible <- proposed <= N &&
    !fixed_short &&
    all(need <= o$assured_capacity)
  if (proposed > N) {
    .warn_assurance_beyond(proposed, N, "in phase 1")
  } else if (any(beyond)) {
    warning(
      sprintf(
        "the assured phase-2 issue exceeds what the stratum frame can classify in %s",
        labels(beyond)
      ),
      call. = FALSE
    )
  } else if (any(capped)) {
    warning(
      sprintf(
        "the assured phase-2 issue exceeds 'max_n_stratum' in %s",
        labels(capped)
      ),
      call. = FALSE
    )
  } else if (any(short)) {
    warning(
      sprintf(
        "the assured phase-2 issue exceeds the pool phase 1 supplies in %s, so the assurance level does not hold there unless phase 1 is enlarged",
        labels(short)
      ),
      call. = FALSE
    )
  } else if (fixed_short) {
    warning(
      "the assured phase-1 issue exceeds the fixed 'n_phase1'",
      call. = FALSE
    )
  }
  o
}

#' Validate realized phase-1 stratum counts
#' @keywords internal
#' @noRd
.twophase_classified <- function(n_classified, frame, stratum, n_phase1) {
  x <- n_classified %||% frame[["n_classified"]]
  if (is.null(x)) {
    return(NULL)
  }
  if (
    !is.numeric(x) ||
      length(x) != length(stratum) ||
      anyNA(x) ||
      any(!is.finite(x) | x < 0 | x != floor(x))
  ) {
    stop(
      "'n_classified' must give one nonnegative whole count per stratum",
      call. = FALSE
    )
  }
  x <- as.numeric(.align_stratum_vector(x, stratum, "n_classified"))
  if (
    is.null(n_phase1) ||
      !is.numeric(n_phase1) ||
      length(n_phase1) != 1L ||
      !is.finite(n_phase1) ||
      n_phase1 != floor(n_phase1) ||
      n_phase1 < 1
  ) {
    stop("'n_classified' requires a fixed whole 'n_phase1'", call. = FALSE)
  }
  if (n_phase1 >= 2^53 || any(x >= 2^53)) {
    stop(
      "'n_classified' and 'n_phase1' must be below 2^53, where whole counts are exact",
      call. = FALSE
    )
  }
  total <- sum(x)
  if (total <= 0 || total > n_phase1) {
    stop(
      "'n_classified' must sum to a positive count at most 'n_phase1'",
      call. = FALSE
    )
  }
  unname(x)
}

#' Refuse observed counts a finite population cannot hold
#'
#' With `N` finite, the counts sum to at most the eligible population
#' `N * eligibility_rate`. A stratum may exceed `N * eligibility_rate *
#' share`, since `share` is an expected share that phase 1 measures. The
#' check compares rates, so a rate given as `k / N` holds exactly `k` units.
#' @keywords internal
#' @noRd
.twophase_check_classified <- function(
  n_classified,
  spec,
  N,
  eligibility_rate
) {
  if (is.null(n_classified) || !is.finite(N)) {
    return(invisible(NULL))
  }
  if (N >= 2^53) {
    stop(
      "a finite 'N' with 'n_classified' must be below 2^53, where whole counts are exact",
      call. = FALSE
    )
  }
  if (sum(n_classified) / N > eligibility_rate) {
    stop(
      "'n_classified' total exceeds the eligible population size ('N * eligibility_rate')",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Variance terms when the classified phase-1 counts are known
#' @keywords internal
#' @noRd
.twophase_observed_variance <- function(
  spec,
  n_classified,
  N,
  eligibility_rate,
  var_pop
) {
  n_class <- sum(n_classified)
  list(
    phase1 = var_pop * max(eligibility_rate / n_class - 1 / N, 0),
    fpc_phase2 = sum(spec$d2 * spec$W * spec$S^2) / n_class
  )
}

#' @keywords internal
#' @noRd
.twophase_conditional_variance <- function(spec, d2_eff, n, fpc) {
  on <- spec$W > 0 & spec$S > 0
  max(0, sum(d2_eff[on] * (spec$W[on] * spec$S[on])^2 / n[on]) - fpc)
}

#' Validate and normalize the phase-2 stratum frame
#' @keywords internal
#' @noRd
.twophase_frame <- function(frame, between, mu) {
  if (!is.data.frame(frame) || nrow(frame) == 0L) {
    stop("'frame' must be a non-empty data frame", call. = FALSE)
  }
  if (!is.null(mu)) {
    check_scalar(mu, "mean", positive = FALSE)
  }
  if ("cost" %in% names(frame)) {
    stop(
      "the per-stratum cost column is 'unit_cost'; 'cost' is the total field cost",
      call. = FALSE
    )
  }
  if ("N" %in% names(frame)) {
    stop(
      if ("share" %in% names(frame)) {
        "'frame' must not have an 'N' column with 'share'. Give the population size in the 'N' argument"
      } else {
        "'frame' must contain a 'share' column summing to 1, not 'N'. Give the population size in the 'N' argument"
      },
      call. = FALSE
    )
  }
  if (!"share" %in% names(frame)) {
    stop("'frame' must contain a 'share' column", call. = FALSE)
  }
  W <- frame$share
  if (!is.numeric(W) || anyNA(W) || any(!is.finite(W)) || any(W <= 0)) {
    stop("'share' must contain positive finite values", call. = FALSE)
  }
  if (abs(sum(W) - 1) > 1e-6) {
    stop(
      sprintf("'share' values must sum to 1, not %s", format(sum(W))),
      call. = FALSE
    )
  }
  W <- W / sum(W)
  has_sd <- "sd" %in% names(frame)
  has_var <- "var" %in% names(frame)
  has_p <- "p" %in% names(frame)
  has_mean <- "mean" %in% names(frame)
  if (has_sd && has_var) {
    stop("supply stratum spread as 'sd' or 'var', not both", call. = FALSE)
  }
  if (has_mean && has_p) {
    stop("supply stratum level as 'mean' or 'p', not both", call. = FALSE)
  }
  if (has_p) {
    p_vals <- frame$p
    if (
      !is.numeric(p_vals) ||
        anyNA(p_vals) ||
        any(!is.finite(p_vals)) ||
        any(p_vals < 0) ||
        any(p_vals > 1)
    ) {
      stop("'p' must contain finite values in [0, 1]", call. = FALSE)
    }
  }
  if (has_sd) {
    S <- frame$sd
    if (!is.numeric(S) || anyNA(S) || any(!is.finite(S)) || any(S < 0)) {
      stop("'sd' must contain non-negative finite values", call. = FALSE)
    }
  } else if (has_var) {
    v <- frame$var
    if (!is.numeric(v) || anyNA(v) || any(!is.finite(v)) || any(v < 0)) {
      stop("'var' must contain non-negative finite values", call. = FALSE)
    }
    S <- sqrt(v)
  } else if (has_p) {
    S <- sqrt(p_vals * (1 - p_vals))
  } else {
    stop("'frame' must contain a 'sd', 'var', or 'p' column", call. = FALSE)
  }
  cost <- if ("unit_cost" %in% names(frame)) {
    frame$unit_cost
  } else {
    rep(1, nrow(frame))
  }
  if (
    !is.numeric(cost) || anyNA(cost) || any(!is.finite(cost)) || any(cost < 0)
  ) {
    stop("'unit_cost' must contain non-negative finite values", call. = FALSE)
  }
  d2 <- if ("deff" %in% names(frame)) frame$deff else rep(1, nrow(frame))
  if (!is.numeric(d2) || anyNA(d2) || any(!is.finite(d2)) || any(d2 <= 0)) {
    stop("the 'deff' column must contain positive finite values", call. = FALSE)
  }
  r2 <- if ("resp_rate" %in% names(frame)) {
    frame$resp_rate
  } else {
    rep(1, nrow(frame))
  }
  if (
    !is.numeric(r2) ||
      anyNA(r2) ||
      any(!is.finite(r2)) ||
      any(r2 <= 0) ||
      any(r2 > 1)
  ) {
    stop("the 'resp_rate' column must contain values in (0, 1]", call. = FALSE)
  }
  pinned <- .check_take_all(frame[["take_all"]], nrow(frame))

  level_col <- if (has_mean) {
    m <- frame$mean
    if (!is.numeric(m) || anyNA(m) || any(!is.finite(m))) {
      stop("'mean' must contain finite values", call. = FALSE)
    }
    m
  } else if (has_p) {
    p_vals
  } else {
    NULL
  }

  if (!is.null(between)) {
    check_scalar(between, "between", positive = FALSE)
    if (between < 0) {
      stop("'between' must be non-negative", call. = FALSE)
    }
    A <- between
  } else if (!is.null(level_col)) {
    A <- sum(W * (level_col - sum(W * level_col))^2)
  } else {
    A <- 0
  }
  if (is.null(mu) && !is.null(level_col)) {
    # The cv paths test mu against zero, so means that cancel must reach them as
    # an exact zero, not as summation residue.
    mu <- .aggregate_mean(W, level_col)
  }
  list(
    stratum = .twophase_labels(frame),
    W = W,
    S = S,
    cost = cost,
    d2 = d2,
    r2 = r2,
    pinned = pinned,
    A = A,
    mean_h = level_col,
    mu = if (is.null(mu)) NA_real_ else mu
  )
}

#' Stratum labels for a two-phase frame
#'
#' Labels identify strata in warnings, assurance diagnostics and the round
#' trip, so a duplicated or missing one silently attaches a message to the
#' wrong row. Generated row numbers are used when the column is absent, and
#' those are unambiguous by construction.
#' @keywords internal
#' @noRd
.twophase_labels <- function(frame) {
  if (!"stratum" %in% names(frame)) {
    return(as.character(seq_len(nrow(frame))))
  }
  labels <- as.character(frame$stratum)
  if (anyNA(labels) || any(!nzchar(trimws(labels)))) {
    stop("'stratum' must not contain missing or empty labels", call. = FALSE)
  }
  if (anyDuplicated(labels) > 0L) {
    stop(
      sprintf(
        "'stratum' must be unique; duplicated: %s",
        paste(sQuote(unique(labels[duplicated(labels)])), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  labels
}

#' Optimal subsampling fractions with truncation at 1
#'
#' Strata are pinned one at a time, since each pin can bring other strata back
#' under one. The order reads `S / sqrt(cost)`, defined even where `nu` is not.
#' @keywords internal
#' @noRd
.twophase_nu <- function(
  W,
  S,
  cost,
  d2,
  phase1_cost,
  A,
  pinned,
  nu_max = 1,
  lambda_fn = NULL,
  skip = rep(FALSE, length(W))
) {
  key <- ifelse(cost > 0, S * sqrt(d2 / cost), Inf)
  ## A free phase-2 unit sits at the cap, and pinning it first keeps its
  ## infinite key out of the multiplier, where 0 * Inf is NaN.
  pinned <- pinned | (!skip & !(cost > 0))
  if (is.null(lambda_fn)) {
    lambda_fn <- function(a_eff, c_eff, free) {
      if (a_eff > 0) sqrt(c_eff / a_eff) else Inf
    }
  }
  repeat {
    a_eff <- A + sum(d2[pinned] * W[pinned] * S[pinned]^2 / nu_max)
    c_eff <- phase1_cost + sum(cost[pinned] * W[pinned] * nu_max)
    free <- !pinned & !skip
    lambda <- lambda_fn(a_eff, c_eff, free)
    nu <- rep(nu_max, length(W))
    # `skip` strata are set by the caller, so they neither take a share of
    # the multiplier nor get pinned when it is infinite.
    nu[skip] <- 0
    nu[free] <- if (is.finite(lambda)) key[free] * lambda else Inf
    over <- free & nu > nu_max
    if (!any(over)) {
      return(list(nu = nu, pinned = pinned))
    }
    pinned[which.max(ifelse(over, key, -Inf))] <- TRUE
  }
}

#' Scale rule when the phase-1 size is fixed
#' @keywords internal
#' @noRd
.twophase_fixed_lambda <- function(W, S, cost, d2, target, what) {
  key <- ifelse(cost > 0, S * sqrt(d2 / cost), Inf)
  function(a_eff, c_eff, free) {
    if (identical(what, "budget")) {
      denom <- sum(cost[free] * W[free] * key[free])
      if (denom <= 0) {
        return(Inf)
      }
      (target - c_eff) / denom
    } else {
      denom <- target - a_eff
      if (denom <= 0) {
        return(Inf)
      }
      sum(W[free] * S[free] * sqrt(d2[free] * cost[free])) / denom
    }
  }
}

#' Continuous two-phase allocation with per-stratum phase-2 bounds
#'
#' Minimizes variance in budget mode or total cost in cv mode over the
#' jointly convex set of `(n_phase1, n_2)` satisfying `min_h <= n_2h <= min(max_h, r1 W_h n_1)`.
#' @keywords internal
#' @noRd
.twophase_solve_bounded <- function(
  spec,
  phase1_cost,
  a_eff,
  d2_eff,
  r1_eff,
  var_pop,
  cv,
  budget,
  fixed_cost,
  N,
  n_phase1,
  min_h,
  max_h,
  has_min,
  screening_min = 1
) {
  W <- spec$W
  cost <- spec$cost
  term <- d2_eff * W^2 * spec$S^2
  pinned <- spec$pinned
  zero <- spec$S == 0 & !pinned
  under <- if (any(has_min) || any(is.finite(max_h))) {
    " under the current stratum bounds"
  } else if (!is.null(spec$classified)) {
    " at the classified counts"
  } else {
    ""
  }
  free_cost <- spec$S > 0 & !pinned & cost == 0
  free <- spec$S > 0 & !pinned & cost > 0
  H <- length(W)

  zero_count <- function(n1) {
    pmax(min_h[zero], pmin(1, max_h[zero], r1_eff * W[zero] * n1))
  }

  inner_budget <- function(n1) {
    if (!is.finite(n1) || n1 <= 0) {
      return(list(feasible = FALSE, obj = Inf))
    }
    pool <- spec$classified %||% (r1_eff * W * n1)
    if (any(has_min & pool < min_h - 1e-8)) {
      return(list(feasible = FALSE, obj = Inf))
    }
    L <- min_h
    U <- pmax(L, pmin(max_h, pool))
    n2 <- numeric(H)
    n2[pinned] <- pool[pinned]
    if (any(zero)) {
      n2[zero] <- zero_count(n1)
    }
    n2[free_cost] <- U[free_cost]
    c_fix <- fixed_cost +
      phase1_cost * n1 +
      sum(cost[pinned] * n2[pinned]) +
      sum(cost[zero] * n2[zero])
    B_free <- budget - c_fix
    min_free <- sum(cost[free] * L[free])
    if (
      B_free < min_free - 1e-9 * budget ||
        (any(free & L == 0) && B_free <= min_free)
    ) {
      return(list(feasible = FALSE, obj = Inf))
    }
    if (any(free)) {
      c_f <- cost[free]
      t_f <- term[free]
      max_free <- sum(c_f * U[free])
      z_tot <- min(max(B_free, min_free), max_free)
      # The allocator's tolerance is in units of its total, so spend goes in
      # as shares of the amount to allocate.
      z <- if (z_tot > 0) {
        z_tot *
          .rna_alloc(
            sqrt(t_f * c_f),
            1,
            c_f * L[free] / z_tot,
            c_f * U[free] / z_tot
          )
      } else {
        numeric(length(c_f))
      }
      n2[free] <- z / c_f
    }
    var_tot <- a_eff / n1 + sum(ifelse(term > 0, term / n2, 0))
    list(
      feasible = TRUE,
      obj = var_tot,
      n2 = n2,
      cost = fixed_cost + phase1_cost * n1 + sum(cost * n2)
    )
  }

  inner_cv <- function(n1, V_req) {
    if (!is.finite(n1) || n1 <= 0) {
      return(list(feasible = FALSE, obj = Inf))
    }
    pool <- spec$classified %||% (r1_eff * W * n1)
    if (any(has_min & pool < min_h - 1e-8)) {
      return(list(feasible = FALSE, obj = Inf))
    }
    L <- min_h
    U <- pmax(L, pmin(max_h, pool))
    n2 <- numeric(H)
    n2[pinned] <- pool[pinned]
    if (any(zero)) {
      n2[zero] <- zero_count(n1)
    }
    n2[free_cost] <- U[free_cost]
    V_fix <- a_eff /
      n1 +
      sum(ifelse(term[pinned] > 0, term[pinned] / n2[pinned], 0)) +
      sum(term[free_cost] / n2[free_cost])
    V_free <- V_req - V_fix
    if (!any(free)) {
      if (V_free < -1e-12 * max(1, V_req)) {
        return(list(feasible = FALSE, obj = Inf))
      }
      return(list(
        feasible = TRUE,
        obj = fixed_cost + phase1_cost * n1 + sum(cost * n2),
        n2 = n2
      ))
    }
    t_f <- term[free]
    c_f <- cost[free]
    L_f <- L[free]
    U_f <- U[free]
    V_min_f <- sum(t_f / U_f)
    if (V_free < V_min_f - 1e-12 * max(1, V_req)) {
      return(list(feasible = FALSE, obj = Inf))
    }
    if (all(L_f > 0) && sum(t_f / L_f) <= V_free) {
      n2[free] <- L_f
    } else if (V_free <= V_min_f) {
      n2[free] <- U_f
    } else {
      n2_at <- function(l) pmin(pmax(sqrt(exp(l) * t_f / c_f), L_f), U_f)
      lam0 <- (sum(sqrt(t_f * c_f)) / V_free)^2
      l_hi <- max(log(U_f^2 * c_f / t_f), log(lam0)) + 1
      l_lo <- min(log(pmax(L_f, 1e-15)^2 * c_f / t_f), log(lam0)) - 1
      while (sum(t_f / n2_at(l_lo)) < V_free && l_lo > -700) {
        l_lo <- l_lo - 10
      }
      for (it in seq_len(100L)) {
        mid <- 0.5 * (l_lo + l_hi)
        if (sum(t_f / n2_at(mid)) > V_free) l_lo <- mid else l_hi <- mid
      }
      n2[free] <- n2_at(l_hi)
    }
    list(
      feasible = TRUE,
      obj = fixed_cost + phase1_cost * n1 + sum(cost * n2),
      n2 = n2
    )
  }

  opt_1d <- function(fn, lo, hi) {
    best_n1 <- lo
    best_val <- fn(lo)$obj
    v_hi <- fn(hi)$obj
    if (v_hi < best_val) {
      best_n1 <- hi
      best_val <- v_hi
    }
    if (hi - lo > 1e-10 * max(1, hi)) {
      if (lo > 0 && hi / lo > 10) {
        o1 <- stats::optimize(
          function(u) fn(exp(u))$obj,
          c(log(lo), log(hi)),
          tol = 1e-10
        )
        c1 <- exp(o1$minimum)
        if (o1$objective < best_val) {
          best_n1 <- c1
          best_val <- o1$objective
        }
        o2 <- stats::optimize(
          function(m) fn(m)$obj,
          c(max(lo, c1 * 0.5), min(hi, c1 * 2)),
          tol = 1e-11 * max(1, c1)
        )
        if (o2$objective < best_val) {
          best_n1 <- o2$minimum
          best_val <- o2$objective
        }
      } else {
        o <- stats::optimize(
          function(m) fn(m)$obj,
          c(lo, hi),
          tol = 1e-11 * max(1, hi)
        )
        if (o$objective < best_val) {
          best_n1 <- o$minimum
          best_val <- o$objective
        }
      }
    }
    list(n1 = best_n1, res = fn(best_n1))
  }

  opt_pieces <- function(fn, lo, hi) {
    cut <- 1 / (r1_eff * W[zero & min_h < 1])
    cut <- sort(unique(c(lo, hi, cut[cut > lo & cut < hi])))
    if (length(cut) == 1L) {
      return(list(n1 = lo, res = fn(lo)))
    }
    fits <- lapply(seq_len(length(cut) - 1L), function(i) {
      opt_1d(fn, cut[i], cut[i + 1L])
    })
    fits[[which.min(vapply(fits, function(x) x$res$obj, numeric(1)))]]
  }

  n1_floor <- max(screening_min, min_h[has_min] / (r1_eff * W[has_min]))

  if (!is.null(budget)) {
    if (!is.null(n_phase1)) {
      res <- inner_budget(n_phase1)
      if (!res$feasible) {
        return(NULL)
      }
      n1 <- n_phase1
      n2 <- res$n2
    } else {
      mand <- function(m) {
        fixed_cost +
          phase1_cost * m +
          sum(cost[pinned] * r1_eff * W[pinned] * m) +
          sum(cost[zero] * zero_count(m)) +
          sum(cost[free] * min_h[free])
      }
      need_strict <- any(free & min_h == 0)
      if (
        (n1_floor > 0 && mand(n1_floor) > budget * (1 + 1e-9)) ||
          (need_strict && mand(n1_floor) >= budget) ||
          (n1_floor == 0 && mand(0) >= budget)
      ) {
        return(NULL)
      }
      hi_cap <- min(
        N,
        (budget - fixed_cost - sum(cost[free] * min_h[free])) / phase1_cost
      )
      if (!is.finite(hi_cap) || hi_cap <= 0 || hi_cap < n1_floor - 1e-9) {
        return(NULL)
      }
      n1_hi <- if (mand(hi_cap) <= budget) {
        hi_cap
      } else if (mand(n1_floor) >= budget) {
        n1_floor
      } else {
        stats::uniroot(
          function(m) mand(m) - budget,
          c(n1_floor, hi_cap),
          tol = 1e-10
        )$root
      }
      if (need_strict && mand(n1_hi) >= budget) {
        n1_hi <- n1_hi * (1 - 1e-9)
      }
      n1_lo <- if (n1_floor > 0) n1_floor else max(1e-12, 1e-9 * n1_hi)
      if (n1_hi <= n1_lo) {
        n1 <- n1_lo
        res <- inner_budget(n1)
      } else {
        out <- opt_pieces(inner_budget, n1_lo, n1_hi)
        n1 <- out$n1
        res <- out$res
      }
      if (!res$feasible) {
        return(NULL)
      }
      n2 <- res$n2
    }
  } else {
    V_req <- (cv * spec$mu)^2 + if (is.finite(N)) var_pop / N else 0
    if (!is.null(n_phase1)) {
      res <- inner_cv(n_phase1, V_req)
      if (!res$feasible) {
        stop(
          paste0("the target 'cv' is out of reach at this 'n_phase1'", under),
          call. = FALSE
        )
      }
      n1 <- n_phase1
      n2 <- res$n2
    } else {
      V_min <- function(m) {
        pool <- r1_eff * W * m
        U <- pmin(max_h, pool)
        a_eff /
          m +
          sum(ifelse(term[pinned] > 0, term[pinned] / pool[pinned], 0)) +
          sum(ifelse(term[!pinned] > 0, term[!pinned] / U[!pinned], 0))
      }
      if (is.infinite(N)) {
        V_inf <- sum(ifelse(
          term[!pinned] > 0 & is.finite(max_h[!pinned]),
          term[!pinned] / max_h[!pinned],
          0
        ))
        has_free_unbounded <- a_eff > 0 ||
          any(term[pinned] > 0) ||
          any(term[!pinned] > 0 & is.infinite(max_h[!pinned]))
        if (
          V_inf > V_req * (1 + 1e-12) ||
            (has_free_unbounded && V_inf >= V_req * (1 - 1e-12))
        ) {
          stop(
            "the target 'cv' is unattainable under 'max_n_stratum'",
            call. = FALSE
          )
        }
        ## A target accepted within tolerance of the floor is solved at it.
        V_req <- max(V_req, V_inf)
      } else if (V_min(N) > V_req * (1 + 1e-12)) {
        stop(
          "the target 'cv' is unattainable under 'max_n_stratum' and population size 'N'",
          call. = FALSE
        )
      }
      lo_start <- max(n1_floor, 1e-12)
      if (V_min(lo_start) <= V_req) {
        n1_lo <- lo_start
      } else {
        hi_try <- max(lo_start * 2, 1)
        while (V_min(hi_try) > V_req) {
          if (is.finite(N) && hi_try >= N) {
            hi_try <- N
            break
          }
          hi_try <- if (is.finite(N)) min(N, hi_try * 2) else hi_try * 2
          if (!is.finite(hi_try)) {
            stop(
              "internal error: the phase-1 search found no size that meets the target",
              call. = FALSE
            )
          }
        }
        if (V_min(hi_try) > V_req) {
          n1_lo <- hi_try
        } else {
          ## The least size that meets the target, also where V_min is flat
          ## at the target, which a root finder may end anywhere on.
          lo <- lo_start
          hi <- hi_try
          for (iter in seq_len(200L)) {
            if (hi - lo <= 1e-12 * max(1, hi)) {
              break
            }
            mid <- (lo + hi) / 2
            if (V_min(mid) <= V_req) hi <- mid else lo <- mid
          }
          n1_lo <- hi
        }
      }
      probe <- if (is.finite(N)) {
        min(N, max(n1_lo * 2, n1_lo + 1))
      } else {
        max(n1_lo * 2, n1_lo + 1)
      }
      probe_res <- inner_cv(probe, V_req)
      n1_hi <- if (probe_res$feasible && is.finite(probe_res$obj)) {
        min(N, (probe_res$obj - fixed_cost) / phase1_cost)
      } else {
        probe
      }
      n1_hi <- max(n1_lo, n1_hi)
      if (n1_hi - n1_lo <= 1e-10 * max(1, n1_hi)) {
        n1 <- n1_hi
        res <- inner_cv(n1, V_req)
      } else {
        out <- opt_pieces(function(m) inner_cv(m, V_req), n1_lo, n1_hi)
        n1 <- out$n1
        res <- out$res
      }
      if (!res$feasible) {
        stop(
          paste0("the target 'cv' is unattainable", under),
          call. = FALSE
        )
      }
      n2 <- res$n2
    }
  }

  nu <- ifelse(W > 0, n2 / (W * n1), 0)
  pinned_out <- pinned | (abs(nu - r1_eff) <= 1e-9 * r1_eff)
  list(n1 = n1, nu = nu, pinned = pinned_out)
}

#' Integer solution
#'
#' Both respect the phase-2 pool, which is what stops either from reaching a
#' stratum whose expected phase-1 yield rounds to zero.
#' @keywords internal
#' @noRd
.twophase_integerize <- function(
  n1,
  nu,
  spec,
  phase1_cost,
  a_eff,
  d2_eff,
  nu_max,
  mode,
  budget,
  fixed_cost,
  N,
  mu,
  var_pop,
  target_cv = NULL,
  n1_fixed = FALSE,
  lo_i = rep(1, length(spec$W)),
  hi_i = rep(Inf, length(spec$W)),
  has_min = rep(FALSE, length(spec$W)),
  screening_min = 1
) {
  W <- spec$W
  measured <- spec$S > 0
  # the strata the caller pinned take their whole pool at any phase-1 size
  pinned <- spec$pinned
  # a stratum without variance takes one unit (or its floor), its mean still to observe
  zero <- !measured & !pinned
  needs <- W > 0
  lo_req <- ifelse(needs | (pinned & has_min), lo_i, 0)
  yield <- nu_max * W
  n1_min_bounds <- max(
    screening_min,
    .twophase_phase1_min(lo_i[has_min], yield[has_min])
  )
  pool_cap <- function(n1_int) {
    pool <- spec$classified %||% .twophase_pool(n1_int, yield)
    cap <- pmin(pool, hi_i)
    cap[pinned] <- pool[pinned]
    list(pool = pool, cap = cap)
  }
  search <- NULL
  if (identical(mode, "budget")) {
    n1_int <- floor(min(n1, N))
    if (!n1_fixed && n1_int < n1_min_bounds) {
      n1_int <- min(floor(N), n1_min_bounds)
    }
    pc <- pool_cap(n1_int)
    cap <- pc$cap
    n_int <- pmin(pmax(floor(nu * W * n1_int), ifelse(has_min, lo_i, 0)), cap)
    n_int[pinned] <- pc$pool[pinned]
    n_int[zero] <- pmin(pmax(lo_i[zero], 1), cap[zero])
    spent <- fixed_cost + phase1_cost * n1_int + sum(spec$cost * n_int)
    b_room <- .budget_room(budget)
    # Trim excess above lower bounds if raising to floors overshot the budget.
    while (spent > b_room) {
      trim <- measured & !pinned & spec$cost > 0 & n_int > lo_i
      if (!any(trim)) {
        break
      }
      loss <- ifelse(
        trim,
        d2_eff * W^2 * spec$S^2 * (1 / (n_int - 1) - 1 / n_int) / spec$cost,
        Inf
      )
      h <- which.min(loss)
      n_int[h] <- n_int[h] - 1
      spent <- spent - spec$cost[h]
    }
    repeat {
      room <- n_int < cap &
        spec$cost > 0 &
        measured &
        !pinned &
        spent + spec$cost <= budget
      if (!any(room)) {
        break
      }
      # a stratum left at zero contributes an infinite term, so its first
      # unit is worth more than any finite marginal gain elsewhere
      first <- room & n_int == 0
      score <- if (any(first)) {
        ifelse(first, d2_eff * W^2 * spec$S^2 / spec$cost, -Inf)
      } else {
        ifelse(
          room,
          d2_eff * W^2 * spec$S^2 * (1 / n_int - 1 / (n_int + 1)) / spec$cost,
          -Inf
        )
      }
      h <- which.max(score)
      n_int[h] <- n_int[h] + 1
      spent <- spent + spec$cost[h]
    }
    term <- d2_eff * W^2 * spec$S^2
    held <- (needs & n_int == 0) | (has_min & n_int < lo_i)
    incumbent <- if (any(held) || spent > b_room) {
      Inf
    } else {
      a_eff / n1_int + sum(term[measured] / n_int[measured])
    }
    room <- budget - fixed_cost
    # The slack keeps a phase-1 size whose design meets the budget exactly.
    n1_hi_b <- floor(min(
      N,
      (room + .budget_slack(budget) - sum(spec$cost[needs] * lo_i[needs])) /
        phase1_cost
    ))
    found <- .twophase_search(
      "budget",
      term,
      spec$cost,
      W,
      nu_max,
      phase1_cost,
      a_eff,
      budget = room,
      slack = .budget_slack(budget),
      incumbent = incumbent,
      pinned = pinned,
      lo = lo_i,
      hi = hi_i,
      lo_req = lo_req,
      classified = spec$classified,
      n1_range = if (n1_fixed) {
        c(n1_int, n1_int)
      } else {
        c(n1_min_bounds, n1_hi_b)
      }
    )
    search <- found$search
    found <- found$found
    if (!is.null(found)) {
      n1_int <- found$n1
      n_int <- found$n_int
      pc <- pool_cap(n1_int)
      cap <- pc$cap
      spent <- fixed_cost + phase1_cost * n1_int + sum(spec$cost * n_int)
    } else if (
      any(has_min) &&
        (spent > b_room || any(has_min & n_int < lo_i))
    ) {
      stop(
        "the budget cannot fund 'min_n_stratum' in a whole-unit two-phase design",
        call. = FALSE
      )
    }
  } else {
    n1_int <- min(ceiling(n1), floor(N))
    if (!n1_fixed && n1_int < n1_min_bounds) {
      n1_int <- min(floor(N), n1_min_bounds)
    }
    pc <- pool_cap(n1_int)
    cap <- pc$cap
    n_int <- pmin(pmax(ceiling(nu * W * n1_int), ifelse(has_min, lo_i, 0)), cap)
    n_int[pinned] <- pc$pool[pinned]
    # Exactly one (or the stratum floor): the ceiling of an expected count of one can round past it.
    n_int[zero] <- pmin(pmax(lo_i[zero], 1), cap[zero])
    if (!is.null(target_cv)) {
      if (!n1_fixed) {
        required <- lo_req > 0
        first <- .twophase_phase1_min(lo_req[required], yield[required])
        if (first > floor(N) || !is.finite(first)) {
          stop(
            "the whole-unit design is short of the target: phase 1 cannot supply every required stratum",
            call. = FALSE
          )
        }
        if (n1_int < first) {
          n1_int <- first
          pc <- pool_cap(n1_int)
          cap <- pc$cap
          n_int <- pmin(pmax(ceiling(nu * W * n1_int), lo_req), cap)
          n_int[pinned] <- pc$pool[pinned]
          n_int[zero] <- lo_i[zero]
        }
      }
      term <- d2_eff * W^2 * spec$S^2
      cv_at <- function(n1_int, n_int) {
        contrib <- ifelse(
          n_int > 0,
          term * n1_int / n_int,
          ifelse(needs, Inf, 0)
        )
        .twophase_cv(n1_int, a_eff + sum(contrib), mu, N, var_pop)
      }
      if (!n1_fixed && cv_at(n1_int, cap) > target_cv * (1 + 1e-12)) {
        low <- n1_int
        high <- min(floor(N), 2^53)
        if (cv_at(high, pool_cap(high)$cap) > target_cv * (1 + 1e-12)) {
          stop(
            "the whole-unit design is short of the target under the phase-2 bounds",
            call. = FALSE
          )
        }
        while (high - low > 1) {
          middle <- low + floor((high - low) / 2)
          if (cv_at(middle, pool_cap(middle)$cap) > target_cv * (1 + 1e-12)) {
            low <- middle
          } else {
            high <- middle
          }
        }
        n1_int <- high
        pc <- pool_cap(n1_int)
        cap <- pc$cap
        n_int <- pmin(pmax(n_int, lo_req), cap)
        n_int[pinned] <- pc$pool[pinned]
      }
      repeat {
        now <- cv_at(n1_int, n_int)
        floors_ok <- all(!has_min | n_int >= lo_i)
        if (floors_ok && is.finite(now) && now <= target_cv * (1 + 1e-12)) {
          break
        }
        room <- measured & !pinned & n_int < cap
        gain <- ifelse(
          room,
          ifelse(n_int > 0, term * (1 / n_int - 1 / (n_int + 1)), Inf),
          -Inf
        )
        score <- gain / pmax(spec$cost, .Machine$double.eps)
        grow_n1 <- !n1_fixed && n1_int < min(floor(N), 2^53)
        n1_score <- if (grow_n1) {
          a_eff *
            (1 / n1_int - 1 / (n1_int + 1)) /
            max(phase1_cost, .Machine$double.eps)
        } else {
          -Inf
        }
        if (!any(room) && !grow_n1) {
          stop(
            sprintf(
              "the whole-unit design reaches cv = %s at most, short of the target %s",
              trimws(formatC(now, format = "f", digits = 5)),
              format(target_cv)
            ),
            call. = FALSE
          )
        }
        if (floors_ok && any(room) && max(score) >= n1_score) {
          h <- which.max(score)
          n_int[h] <- n_int[h] + 1
        } else {
          n1_int <- n1_int + 1
          pc <- pool_cap(n1_int)
          cap <- pc$cap
          n_int[pinned] <- pc$pool[pinned]
          n_int[zero] <- pmin(pmax(lo_i[zero], 1), cap[zero])
          bump <- has_min & !pinned & n_int < lo_i & cap >= lo_i
          n_int[bump] <- lo_i[bump]
        }
      }
      target <- (target_cv * mu)^2 + if (is.finite(N)) var_pop / N else 0
      incumbent <- phase1_cost * n1_int + sum(spec$cost * n_int)
      # However large phase 1 is, phase 2 costs at least its continuous
      # least cost at the full target, so phase 1 is bounded above.
      on <- term > 0 & !pinned
      tail <- if (any(on)) {
        .twophase_cost_bound(
          term[on],
          spec$cost[on],
          target,
          matrix(
            pmin(hi_i[on], .Machine$double.xmax),
            1L,
            sum(on)
          ),
          lo = lo_i[on]
        )
      } else {
        0
      }
      tail <- tail + sum(spec$cost[zero] * lo_i[zero])
      found <- .twophase_search(
        "cv",
        term,
        spec$cost,
        W,
        nu_max,
        phase1_cost,
        a_eff,
        target = target,
        incumbent = incumbent,
        pinned = pinned,
        lo = lo_i,
        hi = hi_i,
        lo_req = lo_req,
        classified = spec$classified,
        n1_range = if (n1_fixed) {
          c(n1_int, n1_int)
        } else {
          c(n1_min_bounds, floor(min(N, (incumbent - tail) / phase1_cost)))
        }
      )
      search <- found$search
      found <- found$found
      if (!is.null(found)) {
        n1_int <- found$n1
        n_int <- found$n_int
      }
    }
    spent <- fixed_cost + phase1_cost * n1_int + sum(spec$cost * n_int)
  }
  starved <- needs & n_int == 0
  if (any(starved)) {
    empty <- starved & pool_cap(n1_int)$pool == 0
    unpaid <- starved & !empty
    named <- function(k) {
      paste(sprintf("'%s'", spec$stratum[k]), collapse = ", ")
    }
    those <- function(k) if (sum(k) > 1L) "those strata" else "that stratum"
    if (any(empty)) {
      warning(
        sprintf(
          paste(
            "the phase-1 pool rounds to zero units in %s, so the integer",
            "solution cannot estimate %s and its 'cv' is Inf; enlarge phase 1,",
            "or collapse the stratum into a neighbor"
          ),
          named(empty),
          those(empty)
        ),
        call. = FALSE
      )
    }
    if (any(unpaid)) {
      warning(
        sprintf(
          paste(
            "the budget leaves no phase-2 unit for %s, so the integer",
            "solution cannot estimate %s and its 'cv' is Inf; raise the budget,",
            "or screen fewer units"
          ),
          named(unpaid),
          those(unpaid)
        ),
        call. = FALSE
      )
    }
  }
  # a stratum left without its phase-2 unit leaves its mean unestimable,
  # with or without variance; a pinned one with an empty pool holds no units
  contrib <- ifelse(
    n_int > 0,
    d2_eff * W^2 * spec$S^2 * n1_int / n_int,
    ifelse(needs, Inf, 0)
  )
  var_unit <- a_eff + sum(contrib)
  status <- if (
    any(starved) || (mode == "budget" && spent > .budget_room(budget))
  ) {
    if (identical(search$status, "limit")) "limit" else "infeasible"
  } else {
    search$status %||% "optimal"
  }
  list(
    n = c(n_phase1 = n1_int, n_phase2 = sum(n_int)),
    n_int = n_int,
    cost = spent,
    cv = .twophase_cv(n1_int, var_unit, mu, N, var_pop),
    status = status,
    search = search
  )
}

#' The whole-unit two-phase design by search
#'
#' A stratum without variance takes one unit, its mean still having to be
#' observed.
#' @keywords internal
#' @noRd
.twophase_search <- function(
  mode,
  term,
  cost,
  W,
  nu_max,
  phase1_cost,
  a_eff,
  target = NULL,
  budget = NULL,
  incumbent,
  n1_range,
  slack = .budget_slack(budget %||% 0),
  max_solves = 2000L,
  pinned = rep(FALSE, length(term)),
  lo = rep(1, length(term)),
  hi = rep(Inf, length(term)),
  lo_req = ifelse(term > 0 | !pinned, 1, 0),
  classified = NULL
) {
  on <- term > 0 & !pinned
  t_on <- term[on]
  c_on <- cost[on]
  lo_on <- lo[on]
  hi_on <- hi[on]
  H <- length(term)
  # A stratum without variance takes one unit (or its floor) at any phase-1
  # size that gives it a pool, so its cost is a constant of every candidate.
  zero <- term == 0 & !pinned
  z_cost <- sum(cost[zero] * lo[zero])
  # Over an interval, cost is read at its left end and variance and capacity
  # at its right end, a relaxation every design in it satisfies.
  pool_at <- function(n1, on) {
    if (is.null(classified)) {
      return(.twophase_pool(outer(n1, nu_max * W[on]), 1))
    }
    matrix(classified[on], length(n1), sum(on), byrow = TRUE)
  }
  pin_pool <- function(n1) pool_at(n1, pinned)
  pin_cost <- function(n1) as.vector(pin_pool(n1) %*% cost[pinned]) + z_cost
  pin_var <- function(n1) {
    pool <- pin_pool(n1)
    tp <- matrix(term[pinned], nrow(pool), ncol(pool), byrow = TRUE)
    rowSums(ifelse(tp == 0, 0, tp / pool))
  }
  cap_at <- function(n1) {
    pool <- pool_at(n1, on)
    pmin(pool, matrix(hi_on, nrow(pool), ncol(pool), byrow = TRUE))
  }
  required <- lo_req > 0
  n1_lo <- n1_range[1L]
  if (is.null(classified)) {
    n1_lo <- max(
      n1_lo,
      .twophase_phase1_min(lo_req[required], nu_max * W[required])
    )
  } else if (any(classified < lo_req)) {
    n1_lo <- Inf
  }
  n1_hi <- min(n1_range[2L], 2^53)
  best <- incumbent
  out <- NULL
  solves <- 0L
  open_bound <- Inf
  node_bound <- Inf

  bound_at <- function(left, right) {
    if (a_eff > 0) {
      # Relax only the link between phase-1 size and phase-2 capacity.
      # Keeping phase 1 in the box problem couples its cost and variance.
      cap <- cbind(right, cap_at(right))
      lower <- cbind(
        left,
        matrix(lo_on, length(left), length(lo_on), byrow = TRUE)
      )
      if (mode == "cv") {
        return(
          pin_cost(left) +
            .twophase_cost_bound(
              c(a_eff, t_on),
              c(phase1_cost, c_on),
              target - pin_var(right),
              cap,
              lower
            )
        )
      }
      return(
        pin_var(right) +
          .twophase_var_bound(
            c(a_eff, t_on),
            c(phase1_cost, c_on),
            budget - pin_cost(left),
            cap,
            lower
          )
      )
    }
    fixed_cost <- phase1_cost * left + pin_cost(left)
    fixed_var <- a_eff / right + pin_var(right)
    if (mode == "cv") {
      room <- target - fixed_var
      rest <- if (any(on)) {
        .twophase_cost_bound(t_on, c_on, room, cap_at(right), lo = lo_on)
      } else {
        ifelse(room >= 0, 0, Inf)
      }
      fixed_cost + rest
    } else {
      room <- budget - fixed_cost
      rest <- if (any(on)) {
        .twophase_var_bound(t_on, c_on, room, cap_at(right), lo = lo_on)
      } else {
        ifelse(room >= -slack, 0, Inf)
      }
      fixed_var + rest
    }
  }
  improves <- function(value) {
    is.finite(value) && (!is.finite(best) || value < best - 1e-9 * abs(best))
  }
  solve_at <- function(n1, lower) {
    solves <<- solves + 1L
    cap <- as.numeric(cap_at(n1))
    fixed_cost <- phase1_cost * n1 + pin_cost(n1)
    fixed_var <- a_eff / n1 + pin_var(n1)
    r <- if (mode == "cv") {
      .twophase_inner(t_on, c_on, cap, room = target - fixed_var, lo = lo_on)
    } else {
      .twophase_inner(
        t_on,
        c_on,
        cap,
        budget = budget - fixed_cost,
        lo = lo_on,
        slack = slack
      )
    }
    if (identical(r$status, "limit")) {
      node_bound <<- min(node_bound, lower)
    }
    if (is.null(r$x)) {
      return(invisible(NULL))
    }
    cost_at <- fixed_cost + sum(c_on * r$x)
    var_at <- fixed_var + sum(t_on / r$x)
    valid <- if (mode == "cv") {
      var_at <= target * (1 + 1e-12)
    } else {
      cost_at <= budget + slack
    }
    value <- if (mode == "cv") cost_at else var_at
    if (valid && improves(value)) {
      n_int <- numeric(H)
      n_int[on] <- r$x
      n_int[pinned] <- pin_pool(n1)
      n_int[zero] <- lo[zero]
      best <<- value
      out <<- list(n1 = n1, n_int = n_int)
    }
    invisible(NULL)
  }

  if (is.finite(n1_lo) && is.finite(n1_hi) && n1_lo <= n1_hi) {
    # Explore the better bound first, keeping the other interval on the stack.
    # An interval can leave the stack only by pruning, splitting, or solving.
    left <- n1_lo
    right <- n1_hi
    bounds <- bound_at(left, right)
    while (length(bounds) > 0L) {
      i <- length(bounds)
      lower <- bounds[i]
      l <- left[i]
      r <- right[i]
      left <- left[-i]
      right <- right[-i]
      bounds <- bounds[-i]
      if (!improves(lower)) {
        next
      }
      if (solves >= max_solves) {
        open_bound <- min(lower, bounds)
        break
      }
      if (l == r) {
        solve_at(l, lower)
      } else {
        mid <- l + floor((r - l) / 2)
        child_left <- c(l, mid + 1)
        child_right <- c(mid, r)
        child_bound <- pmax(lower, bound_at(child_left, child_right))
        order <- order(child_bound, decreasing = TRUE)
        left <- c(left, child_left[order])
        right <- c(right, child_right[order])
        bounds <- c(bounds, child_bound[order])
      }
    }
  }
  bound <- min(open_bound, node_bound)
  limited <- is.finite(bound)
  search <- list(
    status = if (limited) {
      "limit"
    } else if (is.finite(best)) {
      "optimal"
    } else {
      "infeasible"
    },
    solves = solves,
    max_solves = max_solves,
    limit = c(
      if (is.finite(open_bound)) "solves",
      if (is.finite(node_bound)) "nodes"
    ),
    bound = if (limited) bound else NA_real_,
    gap = if (limited && is.finite(best)) {
      max(0, (best - bound) / max(abs(best), .Machine$double.eps))
    } else {
      NA_real_
    }
  )
  list(found = out, search = search)
}

#' Lower bounds for phase-2 cost or variance over a box
#'
#' Evaluate the Lagrangian at a nonnegative multiplier. The minimizer over
#' the box is a clipped square root, so a valid lower bound does not depend
#' on solving for the multiplier exactly.
#' @keywords internal
#' @noRd
.twophase_bound <- function(term, cost, room, cap, lo, mode) {
  out <- rep(Inf, nrow(cap))
  lower <- if (is.matrix(lo)) {
    lo
  } else {
    matrix(lo, nrow(cap), ncol(cap), byrow = TRUE)
  }
  ok <- which(rowSums(cap < lower) == 0L)
  if (length(ok) == 0L) {
    return(out)
  }
  paid <- cost > 0
  free_var <- rowSums(sweep(
    1 / cap[ok, !paid, drop = FALSE],
    2L,
    term[!paid],
    "*"
  ))
  cap <- cap[ok, paid, drop = FALSE]
  lmat <- lower[ok, paid, drop = FALSE]
  term <- term[paid]
  cost <- cost[paid]
  cv_mode <- mode == "cv"
  room <- room[ok] - if (cv_mode) free_var else 0
  fixed_obj <- if (cv_mode) rep(0, length(ok)) else free_var
  if (length(cost) == 0L) {
    out[ok] <- ifelse(room >= 0, fixed_obj, Inf)
    return(out)
  }
  rows <- length(ok)
  tmat <- matrix(term, rows, length(term), byrow = TRUE)
  cmat <- matrix(cost, rows, length(cost), byrow = TRUE)
  objective <- if (cv_mode) {
    function(x) rowSums(cmat * x)
  } else {
    function(x) rowSums(tmat / x)
  }
  constraint <- if (cv_mode) {
    function(x) rowSums(tmat / x)
  } else {
    function(x) rowSums(cmat * x)
  }
  least <- constraint(if (cv_mode) cap else lmat)
  feasible <- least <= room + 1e-12 * abs(least)
  easy <- feasible & constraint(if (cv_mode) lmat else cap) <= room
  out[ok[easy]] <- fixed_obj[easy] + objective(if (cv_mode) lmat else cap)[easy]
  work <- feasible & !easy
  if (any(work)) {
    ratio <- log(tmat) - log(cmat)
    base <- if (cv_mode) 2 * log(lmat) - ratio else ratio - 2 * log(cap)
    top <- if (cv_mode) 2 * log(cap) - ratio else ratio - 2 * log(lmat)
    lower <- apply(base, 1L, min) - 1
    upper <- apply(top, 1L, max) + 1
    size <- function(log_multiplier) {
      exponent <- ratio + if (cv_mode) log_multiplier else -log_multiplier
      pmin(pmax(exp(exponent / 2), lmat), cap)
    }
    for (i in seq_len(32L)) {
      mid <- (lower + upper) / 2
      over <- constraint(size(mid)) > room
      lower <- ifelse(over, mid, lower)
      upper <- ifelse(over, upper, mid)
    }
    x <- size(lower)
    obj <- objective(x) + fixed_obj
    load <- constraint(x)
    multiplier <- exp(lower)
    dual <- obj + multiplier * (load - room)
    slack <- 1e-12 * (abs(obj) + multiplier * (abs(load) + abs(room)))
    value <- dual - slack
    # Zero is also a lower bound when the multiplier exceeds numeric range.
    value[!is.finite(value)] <- 0
    out[ok[work]] <- pmax(0, value[work])
  }
  out
}

#' @keywords internal
#' @noRd
.twophase_cost_bound <- function(
  term,
  cost,
  room,
  cap,
  lo = rep(1, length(term))
) {
  .twophase_bound(term, cost, room, cap, lo, "cv")
}

#' @keywords internal
#' @noRd
.twophase_var_bound <- function(
  term,
  cost,
  left,
  cap,
  lo = rep(1, length(term))
) {
  .twophase_bound(term, cost, left, cap, lo, "budget")
}

#' Exact whole phase-2 sizes at one phase-1 size, or `NULL`
#'
#' With `room`, the least cost whose variance fits it. With `budget`, the
#' least variance its cost fits. A stratum that costs nothing takes its cap.
#' Returns the sizes as `x`, `NULL` when none fits, and the status of the
#' exact search, `"limit"` when its node limit stopped it.
#' @keywords internal
#' @noRd
.twophase_inner <- function(
  term,
  cost,
  cap,
  room = NULL,
  budget = NULL,
  lo = rep(1, length(term)),
  slack = 0
) {
  none <- list(x = NULL, status = "infeasible")
  if (any(cap < lo)) {
    return(none)
  }
  free <- cost <= 0
  x <- numeric(length(term))
  x[free] <- cap[free]
  t <- term[!free]
  c <- cost[!free]
  lo_c <- lo[!free]
  hi <- cap[!free]
  if (length(t) == 0L) {
    feasible <- if (is.null(room)) budget >= -slack else sum(term / x) <= room
    return(if (feasible) list(x = x, status = "optimal") else none)
  }
  if (!is.null(room)) {
    room <- room - sum(term[free] / cap[free])
    if (room <= 0 || sum(t / hi) > room * (1 + 1e-12)) {
      return(none)
    }
    q <- .whole_problem(
      c,
      0,
      0,
      t / room * .whole_target_scale(),
      lo_c,
      hi
    )
    r <- .whole_search(q, grain = .menu_grain(c), max_nodes = 5000L)
  } else {
    min_cost <- sum(c * lo_c)
    if (budget < min_cost * (1 - 1e-9)) {
      return(none)
    }
    # The slack is that of the whole budget, which the leftover is cut from.
    room <- max(.budget_room(budget, min_cost), budget + slack)
    q <- .whole_problem(
      0,
      t,
      .whole_budget_load(c, room),
      0,
      lo_c,
      hi
    )
    r <- .whole_search(q, start = lo_c, max_nodes = 5000L)
  }
  if (is.null(r$x)) {
    none$status <- r$status
    return(none)
  }
  y <- numeric(length(t))
  y[r$branch] <- r$x
  x[!free] <- y
  list(x = x, status = r$status)
}

#' Two-phase variance of the mean, with a component-wise correction
#'
#' `var_pop` holds the design effects but not the response divisors. Scaling the
#' whole variance by `1 - n_a/N` instead understates it at every fraction.
#' @keywords internal
#' @noRd
.twophase_var <- function(n1, var_unit, N, var_pop = var_unit) {
  if (is.infinite(N)) {
    return(var_unit / n1)
  }
  max(var_unit / n1 - var_pop / N, 0)
}

#' Coefficient of variation from the per-phase-1-unit variance
#' @keywords internal
#' @noRd
.twophase_cv <- function(n1, var_unit, mu, N, var_pop = var_unit) {
  if (!is.finite(mu) || mu == 0) {
    return(NA_real_)
  }
  sqrt(.twophase_var(n1, var_unit, N, var_pop)) / abs(mu)
}

#' The single-phase design the two-phase one has to beat
#'
#' Phase 1 is skipped, so the variable of interest is measured directly and
#' no screening cost is paid. Fuller (2009, Sect. 3.3.1) requires this
#' comparison because the interior optimum is not always an improvement.
#' @keywords internal
#' @noRd
.twophase_single <- function(
  spec,
  cv,
  budget,
  N,
  fixed_cost,
  single_cost,
  single_deff,
  single_resp_rate,
  eligibility_rate = 1
) {
  # As in the two-phase design, response divides the sampling term only.
  total <- spec$A + sum(spec$W * spec$S^2)
  var_unit <- single_deff * total / (single_resp_rate * eligibility_rate)
  var_pop <- single_deff * total / eligibility_rate
  unit <- single_cost %||% sum(spec$W * spec$cost)
  if (!is.numeric(unit) || length(unit) != 1L || !is.finite(unit) || unit < 0) {
    stop("'single_cost' must be a non-negative finite scalar", call. = FALSE)
  }
  none <- list(
    n = NA_real_,
    cv = NA_real_,
    cost = NA_real_,
    reaches_target = FALSE,
    better = FALSE,
    continuous = list(n = NA_real_, cv = NA_real_, cost = NA_real_)
  )
  if (unit <= 0) {
    return(none)
  }
  reaches <- TRUE
  if (!is.null(budget)) {
    n <- min((budget - fixed_cost) / unit, N)
  } else {
    if (!is.finite(spec$mu) || spec$mu == 0) {
      return(none)
    }
    n <- var_unit / ((cv * spec$mu)^2 + var_pop / N)
    # a target under the comparator's own census floor asks for more units
    # than the frame holds; report what a census of it would achieve
    if (n > N) {
      n <- N
      reaches <- FALSE
    }
  }
  # the whole size: what the budget buys, or the next unit up to the target,
  # and never fewer than the one unit per stratum the two-phase design keeps
  n_int <- if (!is.null(budget)) {
    floor(n + 1e-9)
  } else {
    max(ceiling(n - 1e-9), length(spec$W))
  }
  n_int <- min(n_int, N)
  list(
    n = n_int,
    cv = if (n_int > 0) {
      .twophase_cv(n_int, var_unit, spec$mu, N, var_pop)
    } else {
      Inf
    },
    cost = fixed_cost + n_int * unit,
    reaches_target = reaches,
    better = FALSE,
    continuous = list(
      n = n,
      cv = .twophase_cv(n, var_unit, spec$mu, N, var_pop),
      cost = fixed_cost + n * unit
    )
  )
}

#' Precision of a two-phase allocation
#'
#' Computes the precision of a given two-phase design, the inverse of
#' [n_twophase()].
#'
#' @param frame For the default method, the phase-2 stratum frame described
#'   in [n_twophase()], with a `nu` column that gives the subsampling
#'   fraction of each stratum, unless `n` gives the issue. For a
#'   `svyplan_twophase` object, a result of [n_twophase()].
#' @param ... For a [n_twophase()] result, named arguments of the default
#'   method that replace those of the fit, such as `n_phase1` to assess the
#'   design at its whole phase-1 size. An unused argument is an error.
#' @param n_phase1 Phase-1 sample size, counted as units issued. `nu` is a
#'   share of that same base, so with phase-1 nonresponse the largest
#'   usable `nu` is `r_1 = resp_rate * eligibility_rate` rather than 1.
#' @param n Optional phase-2 issue per stratum, in frame order or named by
#'   `frame$stratum` (every stratum once), used in place of the `nu`
#'   column. Zero is allowed for a stratum with no classified unit.
#' @param min_n_stratum,max_n_stratum,n_classified As in [n_twophase()].
#'   The issue is assessed whether or not it meets the bounds.
#'   `detail$.within_bounds` reports whether each stratum meets them, and a
#'   `take_all` stratum its whole pool. `.bound_source` names the bound a
#'   stratum misses. An issue above an observed pool is an error.
#' @param phase1_cost,between,mean,N,phase1_deff,resp_rate,eligibility_rate,fixed_cost,plan As
#'   in [n_twophase()]. The phase-2 design effect and response rate of each
#'   stratum are the `deff` and `resp_rate` columns of `frame`, as there.
#'
#' @param alpha Significance level for the reported margin of error. The
#'   default is 0.05. A two-phase design is sized against a cv, but the
#'   half-width it achieves follows from the standard error either way, so
#'   `$moe` is reported alongside `$cv`.
#' @param solution For a fit, the solution assessed, `"integer"` (default),
#'   the design in whole units, or `"continuous"`, the sizes before the
#'   whole-unit requirement. Not with `n_phase1` given in `...`.
#'
#' @return A `svyplan_prec` object with `type = "twophase"`, with
#'   `$se`, `$moe`, `$rmoe`, `$cv`, and the per-stratum table in `$detail`.
#'   `$moe` is the `alpha`-level half-width `z * $se`, and `$rmoe` states it
#'   as a fraction of the population mean the design estimates. With
#'   `n_classified`, `$variance` gives the phase-1 and phase-2 terms.
#'
#'   The print shows both phase sizes as evaluated, and for a fit the
#'   solution assessed. The integer solution is assessed with `nu` set to
#'   its whole issue over the expected issued units `n_phase1 * share`, so
#'   `$cv` equals the `cv` of the fit. A whole `n_phase1` given alone keeps
#'   the continuous rates `nu`, so the phase-2 sizes need not be whole.
#'
#' @family two-phase design functions
#' @seealso [n_twophase()] for the inverse.
#'
#' @examples
#' frame <- data.frame(
#'   stratum   = c("A", "B"),
#'   share     = c(0.6, 0.4),
#'   sd        = c(12, 25),
#'   mean      = c(40, 70),
#'   unit_cost = c(2, 5),
#'   nu        = c(0.4, 0.6)
#' )
#' prec_twophase(frame, n_phase1 = 2000, phase1_cost = 1)
#'
#' # The integer solution of a fit, then its continuous solution
#' res <- n_twophase(frame[names(frame) != "nu"], cv = 0.02, phase1_cost = 1)
#' prec_twophase(res)
#' prec_twophase(res, solution = "continuous")$cv
#'
#' # Ten units in two strata of five, all of the phase-1 sample measured:
#' # an SRS of 4, whose variance S2 * (1/4 - 1/10) requires the exact 'between'
#' small <- data.frame(share = c(0.5, 0.5), sd = c(2, 2), mean = c(10, 20),
#'                     nu = c(1, 1))
#' S2 <- (sum(4 * small$sd^2) + sum(5 * (small$mean - 15)^2)) / 9
#' prec_twophase(small, n_phase1 = 4, N = 10)$se^2
#' prec_twophase(small, n_phase1 = 4, N = 10,
#'               between = S2 - sum(0.5 * small$sd^2))$se^2
#' S2 * (1 / 4 - 1 / 10)
#'
#' @export
prec_twophase <- function(frame, ...) {
  if (!missing(frame)) {
    .res <- .dispatch_plan(frame, "frame", prec_twophase.default, ...)
    if (!is.null(.res)) return(.res)
  }
  UseMethod("prec_twophase")
}

#' @rdname prec_twophase
#' @export
prec_twophase.default <- function(
  frame,
  ...,
  n_phase1,
  n = NULL,
  phase1_cost = 1,
  between = NULL,
  mean = NULL,
  N = Inf,
  alpha = 0.05,
  phase1_deff = 1,
  resp_rate = 1,
  eligibility_rate = 1,
  fixed_cost = 0,
  min_n_stratum = NULL,
  max_n_stratum = NULL,
  n_classified = NULL,
  plan = NULL
) {
  .plan_refuse_default(plan, "deff", "prec_twophase", "'phase1_deff'")
  .twophase_refuse_profile_bounds(
    plan,
    "prec_twophase",
    names(match.call())
  )
  merged <- .merge_plan_args(
    plan,
    prec_twophase.default,
    match.call(),
    environment()
  )
  if (!is.null(merged)) {
    return(do.call(prec_twophase.default, c(merged, list(...))))
  }
  frame <- .check_table_columns(frame, "'frame'", "twophase")
  .check_unused_dots(...)
  check_scalar(phase1_cost, "phase1_cost")
  check_fixed_cost(fixed_cost)
  if (missing(n_phase1)) {
    stop("'n_phase1' is required", call. = FALSE)
  }
  check_scalar(n_phase1, "n_phase1")
  spec <- .twophase_frame(frame, between, mean)
  classified <- .twophase_classified(
    n_classified,
    frame,
    spec$stratum,
    n_phase1
  )
  W <- if (is.null(classified)) spec$W else classified / sum(classified)
  if (is.null(n) && !"nu" %in% names(frame)) {
    stop(
      "'frame' must contain a 'nu' column giving the subsampling fraction, or supply 'n'",
      call. = FALSE
    )
  }
  if (!is.null(n)) {
    n <- .align_stratum_vector(n, spec$stratum, "n")
    if (
      !is.numeric(n) ||
        length(n) != length(W) ||
        anyNA(n) ||
        any(!is.finite(n) | n < 0) ||
        any(W == 0 & n != 0)
    ) {
      stop("'n' must give one issued count per stratum", call. = FALSE)
    }
    if (!is.null(classified) && any(n > classified)) {
      stop(
        "phase-2 issue exceeds the observed 'n_classified' pool",
        call. = FALSE
      )
    }
    empty <- W > 0 & n == 0
    if (any(empty)) {
      stop(
        sprintf(
          "'n' is 0 for %s, whose phase-1 share is positive. A stratum reached by phase 1 requires a positive phase-2 issue",
          paste0("'", spec$stratum[empty], "'", collapse = ", ")
        ),
        call. = FALSE
      )
    }
    nu <- ifelse(W > 0, n / (W * n_phase1), 0)
    over <- nu > 1 + 8 * .Machine$double.eps
    if (any(over)) {
      stop(
        sprintf(
          "'n' exceeds the phase-1 count of %s",
          paste0("'", spec$stratum[over], "'", collapse = ", ")
        ),
        call. = FALSE
      )
    }
  } else {
    nu <- frame$nu
  }
  if (
    !is.numeric(nu) ||
      anyNA(nu) ||
      any(!is.finite(nu)) ||
      any(nu <= 0 & W > 0) ||
      any(nu != 0 & W == 0) ||
      any(nu > 1 + 8 * .Machine$double.eps)
  ) {
    stop(
      "'nu' must contain values in (0, 1], and zero for a stratum phase 1 left empty",
      call. = FALSE
    )
  }
  check_alpha(alpha)
  .check_twophase_deff(phase1_deff, "phase1_deff")
  check_resp_rate(resp_rate)
  check_resp_rate(eligibility_rate, "eligibility_rate")
  r1_eff <- if (is.null(classified)) {
    resp_rate * eligibility_rate
  } else {
    sum(classified) / n_phase1
  }
  ## Issue from the pool itself, so a rate at the observed yield issues it whole.
  pool_issue <- if (is.null(n) && !is.null(classified)) {
    issue <- classified * (nu / r1_eff)
    near <- abs(issue - classified) <=
      pmin(1e-3, 8 * .Machine$double.eps * classified)
    issue[near] <- classified[near]
    issue
  }
  over_pool <- if (is.null(classified)) {
    any(nu > r1_eff + sqrt(.Machine$double.eps))
  } else {
    any(pool_issue > classified)
  }
  if (over_pool) {
    if (!is.null(classified)) {
      stop(
        "phase-2 issue exceeds the observed 'n_classified' pool",
        call. = FALSE
      )
    }
    stop(
      sprintf(
        paste(
          "'nu' is a share of the phase-1 units issued, so it cannot exceed",
          "the classified fraction %s, since phase 2 has no one else",
          "to draw from"
        ),
        if (eligibility_rate == 1) {
          sprintf("'resp_rate' (%s)", format(r1_eff))
        } else {
          sprintf("'resp_rate * eligibility_rate' (%s)", format(r1_eff))
        }
      ),
      call. = FALSE
    )
  }
  check_population_size(N)
  if (n_phase1 > N) {
    stop("'n_phase1' exceeds the population size 'N'", call. = FALSE)
  }
  .twophase_check_classified(classified, spec, N, eligibility_rate)

  a_eff <- phase1_deff * spec$A / r1_eff
  d2_eff <- spec$d2 / spec$r2
  issued <- n %||% pool_issue %||% (nu * W * n_phase1)
  on <- W > 0
  var_unit <- a_eff + sum(d2_eff[on] * W[on] * spec$S[on]^2 / nu[on])
  # design effects, but not the response divisors: see .twophase_var()
  var_pop <- (phase1_deff * spec$A + sum(spec$d2 * spec$W * spec$S^2)) /
    eligibility_rate
  variance <- NULL
  V <- .twophase_var(n_phase1, var_unit, N, var_pop)
  if (!is.null(classified)) {
    observed <- spec
    observed$W <- W
    obs <- .twophase_observed_variance(
      observed,
      classified,
      N,
      eligibility_rate,
      var_pop
    )
    variance <- c(
      phase1 = obs$phase1,
      phase2 = .twophase_conditional_variance(
        observed,
        d2_eff,
        issued,
        obs$fpc_phase2
      )
    )
    V <- sum(variance)
  }
  se <- sqrt(V)
  detail <- data.frame(
    stratum = spec$stratum,
    share = spec$W,
    sd = spec$S,
    unit_cost = spec$cost,
    deff = spec$d2,
    resp_rate = spec$r2,
    nu = nu,
    .n_issued = issued,
    .n_resp = spec$r2 * issued,
    take_all = spec$pinned,
    stringsAsFactors = FALSE
  )
  min_n_stratum <- .resolve_min_n_stratum(min_n_stratum, frame)
  max_n_stratum <- .resolve_max_n_stratum(max_n_stratum, frame)
  if (!is.null(classified)) {
    detail$n_classified <- classified
    detail$.share_phase1 <- W
  }
  if (
    !is.null(classified) ||
      !is.null(min_n_stratum) ||
      !is.null(max_n_stratum) ||
      any(spec$pinned)
  ) {
    lower <- rep_len(min_n_stratum %||% NA_real_, length(W))
    upper <- rep_len(max_n_stratum %||% NA_real_, length(W))
    pool <- classified %||% (r1_eff * W * n_phase1)
    whole_pool <- if (
      is.null(classified) && abs(n_phase1 - round(n_phase1)) <= 1e-8
    ) {
      .twophase_pool(n_phase1, r1_eff * W)
    } else {
      pool
    }
    detail$.lower <- lower
    detail$.upper <- upper
    misses_pool <- spec$pinned &
      abs(issued - pool) > 1e-8 &
      abs(issued - whole_pool) > 1e-8
    detail$.within_bounds <- issued >= ifelse(is.na(lower), 0, lower) - 1e-8 &
      issued <= pmin(ifelse(is.na(upper), Inf, upper), pool) + 1e-8 &
      !misses_pool
    detail$.bound_source <- NA_character_
    detail$.bound_source[!detail$.within_bounds] <- ifelse(
      misses_pool,
      "take_all",
      ifelse(
        issued < ifelse(is.na(lower), 0, lower) - 1e-8,
        "min_n_stratum",
        ifelse(
          issued > ifelse(is.na(upper), Inf, upper) + 1e-8,
          "max_n_stratum",
          "phase-1 pool"
        )
      )
    )[!detail$.within_bounds]
  }
  detail <- .alloc_carry_labels(detail, frame)$detail
  out <- .new_svyplan_prec(
    se = se,
    moe = .q_alpha(alpha) * se,
    cv = if (is.finite(spec$mu) && spec$mu != 0) {
      se / abs(spec$mu)
    } else {
      NA_real_
    },
    type = "twophase",
    params = c(
      list(
        n_phase1 = n_phase1,
        phase1_cost = phase1_cost,
        between = spec$A,
        mean = spec$mu,
        N = N,
        alpha = alpha,
        phase1_deff = phase1_deff,
        resp_rate = resp_rate,
        take_all = spec$pinned,
        min_n_stratum = min_n_stratum,
        max_n_stratum = max_n_stratum,
        n_classified = classified,
        n_phase1_fixed = if (!is.null(classified)) n_phase1,
        population_inputs = list(
          mean_h = spec$mean_h,
          between = between,
          mean = mean
        ),
        fixed_cost = fixed_cost,
        cost = fixed_cost + phase1_cost * n_phase1 + sum(spec$cost * issued)
      ),
      if (eligibility_rate != 1) list(eligibility_rate = eligibility_rate)
    ),
    detail = detail
  )
  if (!is.null(variance)) {
    out$variance <- variance
  }
  out
}

#' @rdname n_twophase
#' @export
n_twophase.svyplan_prec <- function(frame, ..., cv = NULL, budget = NULL) {
  .check_target_range(cv = cv)
  p <- frame$params
  if (!identical(frame$type, "twophase")) {
    stop(
      "this is a '",
      frame$type,
      "' precision result, not a two-phase one",
      call. = FALSE
    )
  }
  # the achieved precision is the default target, but only when the caller
  # has not asked for the other mode
  if (is.null(budget)) {
    cv <- cv %||% frame$cv
  }
  args <- .twophase_refit_args(p, frame$detail, cv, budget)
  args <- .twophase_unset_screening(args, list(...))
  do.call(
    n_twophase.default,
    .roundtrip_args(args, list(...), n_twophase.default)
  )
}

#' Drop the stored screening model when a refit unsets its assurance
#'
#' The model applies only with `screening_assurance`, so a refit that sets
#' the assurance to `NULL` without naming a model returns to the default.
#' @keywords internal
#' @noRd
.twophase_unset_screening <- function(args, dots) {
  if (
    "screening_assurance" %in%
      names(dots) &&
      is.null(dots[["screening_assurance"]]) &&
      !"screening_model" %in% names(dots) &&
      "screening_model" %in% names(args)
  ) {
    args[["screening_model"]] <- "binomial"
  }
  args
}

#' The stratum inputs and design settings of a two-phase refit
#'
#' Stratum means are kept so that a refit at other shares recomputes the
#' population mean and the between-stratum term. A `between` or `mean` the
#' caller gave is carried as given.
#' @keywords internal
#' @noRd
.twophase_refit_args <- function(p, detail, cv, budget) {
  base <- detail[c(
    "stratum",
    "share",
    "sd",
    "unit_cost",
    "deff",
    "resp_rate",
    "take_all"
  )]
  labels <- setdiff(names(detail), c(names(base), "n_classified"))
  base <- cbind(base, detail[labels[!startsWith(labels, ".")]])
  # the pinned set the design was built under, not the strata the allocator
  # ended up truncating: feeding the latter back would over-constrain
  base$take_all <- p$take_all %||% base$take_all
  inputs <- p[["population_inputs"]] %||%
    list(between = p$between, mean = p[["mean"]])
  base$mean <- inputs$mean_h
  list(
    frame = base,
    phase1_cost = p$phase1_cost,
    cv = cv,
    budget = budget,
    between = inputs$between,
    mean = inputs[["mean"]],
    N = p$N,
    phase1_deff = p$phase1_deff,
    resp_rate = p$resp_rate,
    eligibility_rate = p[["eligibility_rate"]] %||% 1,
    fixed_cost = p$fixed_cost,
    n_phase1 = p$n_phase1_fixed,
    min_n_stratum = p[["min_n_stratum"]],
    max_n_stratum = p[["max_n_stratum"]],
    n_classified = p[["n_classified"]],
    assurance = p$assurance,
    screening_assurance = p[["screening_assurance"]],
    screening_model = p[["screening_model"]] %||% "binomial",
    single_deff = p$single_deff %||% 1,
    single_resp_rate = p$single_resp_rate %||% 1,
    single_cost = p$single_cost
  )
}

#' @rdname prec_twophase
#' @export
prec_twophase.svyplan_twophase <- function(frame, ..., solution = "integer") {
  p <- frame$params
  dots <- list(...)
  .refuse_solution(!missing(solution) && "n_phase1" %in% names(dots))
  solution <- .match_solution(solution, several = FALSE)
  args <- .twophase_refit_args(p, frame$detail, cv = NULL, budget = NULL)
  args <- args[intersect(names(args), names(formals(prec_twophase.default)))]
  given <- "n_phase1" %in% names(dots)
  view <- if (given) frame else .solution_view(frame, solution)
  ## A given n_phase1 keeps the continuous rates when they exist.
  exact <- given && !identical(frame$continuous$status, "infeasible")
  args$frame$nu <- (if (exact) frame$continuous else view)$detail$.nu
  args$n_phase1 <- view$n[["n_phase1"]]
  args$alpha <- p$alpha %||% 0.05
  out <- do.call(
    prec_twophase.default,
    .roundtrip_args(args, dots, prec_twophase.default)
  )
  # the design decisions a stratum table cannot express, so that
  # n_twophase() rebuilds this problem rather than an unconstrained one
  out$params$n_phase1_fixed <- if (!is.null(out$params[["n_classified"]])) {
    out$params$n_phase1
  } else {
    p$n_phase1_fixed
  }
  out$params$assurance <- p$assurance
  out$params$screening_assurance <- p[["screening_assurance"]]
  out$params$screening_model <- p[["screening_model"]]
  out$params$single_deff <- p$single_deff
  out$params$single_resp_rate <- p$single_resp_rate
  out$params$single_cost <- p$single_cost
  .mark_solution(out, dots, solution, "n_phase1")
}

#' Validate a scalar two-phase design effect
#'
#' Mirrors `check_deff()`, which the rest of the package uses for the scalar
#' `deff` argument. Per-stratum variation travels in the frame instead, as
#' it does for `unit_cost`.
#' @keywords internal
#' @noRd
.check_twophase_deff <- function(deff, name) {
  if (
    !is.numeric(deff) ||
      length(deff) != 1L ||
      is.na(deff) ||
      !is.finite(deff) ||
      deff <= 0
  ) {
    stop(sprintf("'%s' must be a positive finite scalar", name), call. = FALSE)
  }
  invisible(TRUE)
}
