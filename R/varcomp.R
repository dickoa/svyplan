#' Estimate variance components
#'
#' Estimate variance components for multistage sampling from frame or
#' sample data, or infer a measure of homogeneity from a previous round's
#' published design effect. Supports SRS and PPS selection of PSUs and,
#' at three stages, of SSUs.
#'
#' @param x A formula, numeric vector, or survey design object
#'   (see Details). Leave unset to back an `icc` out of a published design
#'   effect.
#' @param ... Additional arguments passed to methods. Unused arguments are rejected.
#'
#' @return A `svyplan_varcomp` object with components:
#' \describe{
#'   \item{`varb`}{Between-stage-1 (PSU) variance (scalar).}
#'   \item{`varw`}{Within-stage-1 variance. Scalar for 2-stage, length `stages - 1`
#'     vector (`varw_1`, ..., `varw_{S-1}`) for 3+ stages.}
#'   \item{`icc`}{Measure of homogeneity. Scalar for 2-stage, length `stages - 1`
#'     vector (`icc_1`, ..., `icc_{S-1}`) for 3+ stages.}
#'   \item{`var_ratio`}{Ratio parameter(s), same length as `icc`
#'     (`var_ratio_1`, ..., `var_ratio_{S-1}` for 3+ stages).}
#'   \item{`unit_relvar`}{Unit relvariance (scalar).}
#'   \item{`stages`}{Number of stages (2 or more).}
#'   \item{`strata`}{Per-stratum component table when `strata` is
#'     supplied, otherwise `NULL` (see Details).}
#'   \item{`source`}{`"data"` when the components were estimated, `"deff"`
#'     when `icc` was backed out of a design effect.}
#'   \item{`params`}{The take that identifies a backed-out `icc`,
#'     `take` alongside the nominal `take_nominal`. Empty on the
#'     estimated path, where the take is a later design choice.}
#'   \item{`selection`}{How each sampled stage above the units is drawn,
#'     `"srs"` or `"pps"`, named `stage_1`, ..., `stage_{S-1}`. `NA`
#'     for a backed-out `icc`, where the design effect does not say.}
#'   \item{`input`}{What the components were computed from: `"frame"`,
#'     `"weighted"` (a sample with within-cluster weights), `"deff"` or
#'     `"se"` (a published design effect or standard error).}
#'   \item{`estimator`}{The estimator the components describe,
#'     `"expansion"` or `"ratio"`. `NA` for a backed-out `icc`.}
#'   \item{`diagnostics`}{For a weighted sample of two or three stages, a
#'     data frame with one row per between stage (`stage`, `"psu"` or
#'     `"ssu"`, after a `stratum` column when `strata` is supplied). It
#'     holds the relvariance before the floor at zero (`unfloored`), the
#'     share of the spread of the totals that is subsampling noise
#'     (`noise_share`), the share above which the sample does not identify
#'     the stage (`threshold`), and `identified`. Absent for a frame and a
#'     backed-out `icc`. See Details.}
#' }
#' The result can be exported with [as.data.frame()]. Unstratified results
#' become a one-row component table. Stratified results return the table stored
#' in `$strata`. A backed-out result adds `take` and `source` to that row, and
#' carries `NA` in the three fields a design effect does not identify.
#'
#' @details
#' The interface is determined by the class of `x`:
#'
#' - **Formula**: `varcomp(income ~ district/village, data = frame)`. The
#'   LHS is the analysis variable, RHS terms express nesting using
#'   `/` or `%in%` (see [formula]): `y ~ psu/ssu` or equivalently
#'   `y ~ ssu %in% psu` (SSUs nested within PSUs). With `/` the
#'   outermost stage comes first, whereas with `%in%` the innermost comes
#'   first. Be careful not to reverse the order.
#' - **Numeric vector**: `varcomp(y, stage_id = list(cluster_ids))`.
#' - **survey.design**: `varcomp(design, ~y)`. Cluster structure,
#'   first-stage strata, and within-cluster weights are extracted from the
#'   design object, and `strata` and `weights` override what is extracted.
#'   Requires the survey package. For a PPS first stage, also pass the PSU
#'   selection probabilities via `prob`. Which designs can supply their own
#'   weights is set out below.
#'
#' ## Component estimands
#'
#' For two-stage SRS, let \eqn{M} be the number of PSUs, \eqn{N_i} the
#' ultimate-unit count in PSU \eqn{i}, \eqn{t_i} its outcome total, and
#' \eqn{S_i^2} its within-PSU variance. With
#' \eqn{t_U=M\bar t}{t_U=M tbar}, the complete-frame components returned are
#' \deqn{V_b=s^2(t_i)/\bar t^2, \qquad
#'       V_w=M\sum_iN_i^2S_i^2/t_U^2.}{V_b=s^2(t_i)/tbar^2, V_w=M sum_iN_i^2S_i^2/t_U^2.}
#' For PPS with one-draw probabilities \eqn{p_i}, they are
#' \deqn{V_b=\sum_i p_i(t_i/p_i-t_U)^2/t_U^2, \qquad
#'       V_w=\sum_iN_i^2S_i^2/(p_it_U^2).}{V_b=sum_i p_i(t_i/p_i-t_U)^2/t_U^2, V_w=sum_iN_i^2S_i^2/(p_it_U^2).}
#' In both cases `unit_relvar` is the ultimate-unit variance divided by the
#' squared ultimate-unit mean, `icc = varb / (varb + varw)`, and
#' `var_ratio = (varb + varw) / unit_relvar`.
#'
#' When `prob` is `NULL`, SRS first-stage is assumed. When provided, PPS
#' variance estimation is used. `prob` must sum to 1 across the PSUs
#' present in the data. On a complete frame these are the one-draw
#' selection probabilities themselves, and the frame formulas apply. A
#' sample, marked by `weights` or by the survey.design method, is read as
#' \eqn{m} draws with replacement. With \eqn{z_i = \hat t_i / q_i}{z_i =
#' t_i / q_i}, the between component is estimated by the variance of the
#' \eqn{z_i} less the mean of their estimation variances over
#' \eqn{q_i^2}{q_i^2}, the within component by the mean of
#' \eqn{\hat N_i^2 s_i^2 / q_i^2}{N_i^2 s_i^2 / q_i^2}, and the total by
#' the mean of the \eqn{z_i}. Renormalize over the draws,
#' `prob = pp[drawn] / sum(pp[drawn])`, and give each draw its own PSU
#' label, so that a PSU drawn twice enters twice. The common factor cancels
#' from every component. A PPS design without replacement is read as one
#' with replacement, which is close when few PSUs are taken from many. In a
#' three-stage sample `prob` describes the first stage only. For a fixed-size PPS design
#' the stage-1 inclusion probabilities are proportional to the one-draw
#' probabilities, so shares derived from inverse stage-1 weights,
#' `pi1 / sum(pi1)`, are identical and can be used when the frame is
#' not at hand. Certainty (take-all) PSUs have no place in the PPS
#' path, contributing no between-PSU variance and needing to be treated
#' as separate strata, with `prob` renormalized over the remaining
#' PSUs.
#'
#' Planning from a complete PSU register, as [n_alloc_joint()] does with `psu`, is
#' the exception. The certainty PSUs are not known until the allocation is,
#' so use every PSU of the stratum, with `prob` equal to each PSU's share of
#' the stratum's units. The `icc` returned is then the size-weighted
#' homogeneity that the allocation's remainder model assumes. The SRS value
#' measures the spread of PSU totals, which carries the spread of PSU sizes,
#' so with unequal sizes it is not the homogeneity that model needs.
#'
#' From a sample of PSUs, `unit_relvar` is a ratio of two estimates, and
#' both bias it by terms of the order of the relvariance of the sample mean
#' \eqn{v}. The weighted variance \eqn{s^2} drops \eqn{v \bar y^2}{v ybar^2},
#' and dividing by \eqn{\bar y^2}{ybar^2} adds a second bias. The estimate
#' corrects both to first order,
#' \deqn{\frac{s^2 + v \bar y^2}{\bar y^2 (1 + 3 v - 2 c)},}{(s^2 + v ybar^2)
#' / (ybar^2 (1 + 3 v - 2 c)),}
#' with \eqn{v} and \eqn{c}, the covariance of \eqn{s^2} and \eqn{\bar y}{ybar}
#' over \eqn{\bar y (s^2 + v \bar y^2)}{ybar (s^2 + v ybar^2)}, estimated from
#' the spread of the PSU totals. A proportion gains most, since its variance
#' moves with its mean. The other components keep \eqn{\bar y^2}{ybar^2},
#' so the last identity holds for the uncorrected `unit_relvar`, and `icc`
#' and `var_ratio`, which do not involve the mean, are not affected. The
#' PSUs are taken as drawn with replacement. A survey design that holds the
#' first-stage `fpc` scales \eqn{v} and \eqn{c} by one minus the sampling
#' fraction, and a census of PSUs then gives the frame formula.
#'
#' These are the components of the expansion estimator, which divides an
#' estimated total by a known population size. A mean or a proportion is
#' usually estimated as a ratio instead, the estimated total over the
#' estimated number of units, and with PSUs of unequal size drawn by SRS
#' its variance can be much smaller. The PSU totals of the expansion
#' estimator vary with the PSU sizes as well as with their content, and the
#' ratio estimator removes the part due to size. `estimator = "ratio"`
#' returns its components, the same expressions with each total \eqn{t_i}
#' replaced by \eqn{t_i - N_i\bar y}{t_i - N_i ybar} for the overall mean
#' \eqn{\bar y}{ybar}, at every stage. The within-PSU variances and
#' `unit_relvar` are unchanged. A stage gives the same components under
#' both estimators when its units are of equal size, or when they are drawn
#' with probability proportional to their true size. Each stage is judged
#' on its own, so households of unequal size drawn with equal probability
#' inside PPS-drawn PSUs still differ at the household stage. A stale
#' measure of size leaves part of the size effect in the PSU totals. The
#' within components assume that units are subsampled. A stage that takes
#' every unit adds no variance under `fpc = "stage"` in [n_cluster()] and
#' [prec_cluster()]. Use `"ratio"` when planning a mean or a proportion from
#' PSUs of unequal size drawn with equal probability, and the default when
#' planning a total.
#'
#' For three stages, `varb` uses the between-PSU expression above that
#' matches the first stage, the SRS one without `prob` and the PPS one with
#' it. `varw_1` scales the variance of SSU totals within each PSU by the
#' inverse draw probability \eqn{1/p_i}, which is \eqn{M} without `prob`, and `varw_2` aggregates the within-SSU ultimate-unit
#' variances. The returned PSU homogeneity compares the between-PSU component
#' with the element-level variance aggregated within PSUs. The SSU
#' homogeneity is `varw_1 / (varw_1 + varw_2)`. This distinction is why
#' the first `icc` is not generally `varb / sum(c(varb, varw))` for a
#' three-stage result.
#'
#' The two `var_ratio` values are estimated from their own stage
#' decompositions, and `var_ratio_2` depends on how SSUs are drawn. By
#' default SSUs are taken by simple random sampling within each PSU and
#' their totals are expanded by the number of SSUs. When SSU sizes vary,
#' those totals vary with size as well as with content, so `var_ratio_2`
#' rises above the `var_ratio_1 * (1 - icc_1)` that planning functions
#' derive when it is not supplied, and the more so the smaller the unit
#' relvariance. A second-stage `prob`
#' (one-draw probabilities of the SSUs within their PSU, usually their size
#' share) describes selection proportional to size instead. The size effect
#' then cancels, and `var_ratio_2` comes close to the derived value.
#' Use the `prob` that matches the design being planned. Passing a
#' `svyplan_varcomp` to a planning function uses the estimated pair as
#' given.
#'
#' When weights are supplied, \eqn{N_i}, totals, means, and variances in these
#' expressions are their weighted estimates. The code subtracts the stated
#' SRS-without-replacement estimation variance of estimated cluster totals and
#' truncates negative corrected components to zero. These corrections are
#' planning approximations, not exact variance estimators for arbitrary
#' informative multistage samples.
#'
#' On a complete frame a cluster holding a single unit has no
#' within-cluster spread, so its variance is 0. In a weighted sample the
#' same holds for a cluster whose weights sum to 1, which the sample
#' observes in full. Any other cluster with one sampled observation says
#' nothing about that spread, so it takes the mean variance of the clusters
#' that have one.
#'
#' With `strata`, components are estimated separately within each
#' stratum and returned as a per-stratum table in `$strata` (also via
#' `as.data.frame()`). The pooled fields (`varb`, `icc`, ...) are not
#' filled. The table's columns (`sd`, `mean`, `icc_1`, `var_ratio_1`)
#' match the [n_alloc()] frame contract, so after adding stratum `N`
#' it feeds a stratified two-stage allocation directly. On a sample, `mean`
#' is the weighted stratum mean and `sd` is set so that `sd^2 / mean^2`
#' equals the stratum's `unit_relvar`. When `prob` is
#' combined with `strata`, supply one value per observation, summing
#' to 1 within each stratum.
#'
#' ## Components from a sample
#'
#' The formula and vector interfaces compute frame components: `data`
#' is treated as a complete population. To estimate components from a
#' sample instead, supply `weights` (formula and vector interfaces) or
#' use the survey.design method. Weights are treated as inverse
#' inclusion probabilities. Cluster sizes and totals are estimated by
#' summed weights, and the estimation variance of the weighted cluster
#' totals is subtracted from the between-stage variance terms, so
#' unequal-probability samples from a previous round give approximately
#' design-unbiased components. Supplied weights, unit ones included, mark
#' the PSUs as a sample. With `prob` the components are then the
#' Hansen-Hurwitz estimates described with `prob` above. The weight
#' *scale* matters. Within each cluster the summed
#' weights should estimate the cluster population size, since the
#' implied sampling fraction drives the correction. For a multistage
#' sample this means the *within-cluster* weights (the product of the
#' stage-2 and later weights), not the full design weight, whose
#' stage-1 factor would overstate every cluster size. The correction
#' assumes noninformative (SRS-like) subsampling within clusters.
#' Informative within-cluster sampling remains approximate. In the
#' 3-stage weighted case the between-PSU correction removes the
#' element-stage noise of the PSU totals, and the SSU-stage noise too when
#' the stage-2 and stage-3 weights come as two columns. The SSU-stage term
#' is \eqn{M_i^2 (1 - m_i / M_i) S_{T,i}^2 / m_i}{M_i^2 (1 - m_i/M_i)
#' S2_T,i / m_i}, with \eqn{M_i}{M_i} the summed stage-2 weight. One
#' within-cluster column cannot separate the two stages, so that term stays
#' in the between-PSU component, and when few SSUs are sampled per PSU the
#' component (and `icc_1`) is conservative: biased upward, never downward.
#'
#' The element-stage noise in a 3-stage sample depends on the share of
#' each SSU's elements that was sampled, \eqn{f_3 = n_{ij} / N_{ij}}{f3 =
#' n_ij / N_ij}. Only the stage-3 weight sums to \eqn{N_{ij}}{N_ij}, so a
#' single within-cluster weight column reads the fraction as
#' \eqn{f_2 f_3}{f2 * f3} and removes too much noise from the SSU totals,
#' which understates `varw_1` and `icc_2`. The difference is small when
#' \eqn{f_3}{f3} is small, the usual case of a few households listed from
#' many. When it is not, or when few SSUs are taken per PSU, pass the
#' stage-2 and stage-3 weights as two columns. At \eqn{f_2 = 0.2}{f2 =
#' 0.2} and \eqn{f_3 = 0.5}{f3 = 0.5} one column understates `varw_1` by
#' about a fifth.
#'
#' A sample passed without `weights` is read as the frame, and that
#' overstates `icc`. Each sampled PSU's mean carries the noise of its own
#' subsample, about \eqn{(1 - f_2) S_w^2 / m}{(1 - f2) S_w^2 / m} for a take of
#' \eqn{m} from a PSU with within-PSU variance \eqn{S_w^2}, and the
#' between-PSU component absorbs it, so planning with it counts the
#' within-PSU variance twice. The `weights` correction is what removes that
#' term. Neither path estimates the sampling variance of the sample's own
#' estimate, whose estimator combines the two components differently.
#'
#' From a sample each component's moment estimate is unbiased, but `icc`
#' and the relvariances are ratios of such estimates and carry a bias that
#' falls quickly with the number of PSUs.
#'
#' ## When a sample does not identify a between component
#'
#' A between component from a sample is the spread of the totals, less the
#' part that subsampling inside them contributes, and it is floored at
#' zero so that `icc` stays in \eqn{[0, 1]}. No nonnegative estimator is
#' unbiased for a component that can be zero. The floor therefore biases
#' the component upward on average, and a single sample whose noise
#' exceeds the spread gets an `icc` of 0, which a plan then reads as no
#' clustering. The noise dominates when few units are drawn per cluster and
#' most of the variance lies below the stage.
#'
#' `$diagnostics` keeps, for each between stage, the unfloored relvariance
#' and the noise share of the spread. The stage is identified when the
#' spread exceeds the noise at the 5% level, read as an F ratio with one
#' degree of freedom fewer than the clusters for the spread and the
#' within-cluster degrees of freedom of the noise. The share at that limit
#' is `threshold`, and a share above it warns. The F reading holds when the
#' clusters have similar within-cluster variances and counts. When a few
#' clusters carry most of the within variance, the noise is not F
#' distributed, a zero component passes the test more often than 5% of the
#' time, and the diagnostic is a screening rule. More units per cluster, a
#' frame, or the `icc` backed out of a published design effect through
#' `varcomp(deff = , take = )` identify the stage.
#'
#' ## What a survey.design can supply on its own
#'
#' The `survey.design` method needs those same within-cluster weights, and
#' whether it can recover them depends on how the design was built rather
#' than on how deep its `ids` goes. A design built with per-stage
#' probabilities, `svydesign(ids = ~psu, probs = ~p1 + p2)`, keeps the
#' stages apart, and the columns after the first multiply to exactly the
#' weight required. At three stages, `ids = ~psu + ssu`, a third
#' probability column is the element stage and supplies the stage-3 weight
#' on its own. Without one, every element of a sampled SSU is taken, so the
#' SSU totals carry no element-stage noise. A design built with `weights=` stores one combined
#' weight per element however many stages `ids` names, and the stage-1
#' factor cannot be divided back out of it.
#'
#' The stage count comes from the same information. When the last `ids`
#' column has one row per value and the design stores as many probability
#' columns as `ids` columns, no draw sits below that ID, so it names the
#' elements and the design has one stage fewer than its `ids`. A further
#' probability column records a draw inside that unit and keeps it a stage.
#' Two `weights` columns, the stage-2 and stage-3 conditional weights,
#' declare the second of two `ids` columns an SSU in the same way, unit
#' columns included. One combined design weight says neither, so the last
#' ID is then read as a stage and a warning names the ambiguity.
#'
#' Unit weights pass straight through, since they hold no within-PSU factor
#' to divide out. The PSUs are still read as a sample, and only a census
#' `fpc` gives the frame formula. Any other
#' single-column weight is refused rather than guessed at, because a design
#' declared as `ids = ~psu` carrying a full design weight is equally
#' consistent with a census inside each selected cluster and with a
#' two-stage design that folded its second stage into the weight, and those
#' give materially different components. Supply the conditional weights
#' through `weights=` in that case, as a one-sided formula naming a design
#' variable or as a numeric vector.
#'
#' ## From a published design effect
#'
#' The most widely available source of an `icc` is a previous round's
#' report, which publishes a design effect and an average cluster take
#' rather than the microdata the other interfaces need. Leaving `x` unset
#' inverts the two-stage clustering identity used by [design_effect()],
#' \deqn{D = k(1 + \delta(b - 1)) \quad\Longrightarrow\quad
#'       \delta = (D/k - 1)/(b - 1),}{D = k(1 + delta(b - 1)) => delta = (D/k - 1)/(b - 1),}
#' and returns the `icc` in a `svyplan_varcomp` the cluster functions
#' accept:
#'
#' ```r
#' vc <- varcomp(deff = 1.8, take = 20)
#' n_cluster(stage_cost = c(500, 50), icc = vc, budget = 1e5)
#' ```
#'
#' A scalar design effect fixes one product and nothing more, so `varb`,
#' `varw` and `unit_relvar` come back `NA_real_`, not being identified.
#' Functions that need the unit relvariance, such as [n_cluster()] with a
#' `cv` target, say so and ask for it directly.
#' Inverting a published design effect can return an `icc` outside
#' \eqn{[0, 1]}. The value is retained with a warning, but the cluster-planning
#' functions do not accept it.
#'
#' Where the report gives a standard error instead of a design effect,
#' `se` with the quantity it refers to forms the design effect against the
#' simple random sample of the same size, \eqn{D = s^2 / (pq/n)} for a
#' proportion and \eqn{D = s^2 / (S^2/n)} for a mean. For a proportion
#' `unit_relvar` is then \eqn{(1 - p) / p}{(1 - p) / p}.
#'
#' ## Which take identifies the icc
#'
#' The \eqn{b} in the identity is the **size-weighted** average number of
#' sampled units per PSU,
#' \deqn{b^* = \sum_i b_i^2 / \sum_i b_i = \bar b (1 + cv_b^2),}{b^* = sum_i b_i^2 / sum_i b_i = bbar (1 + cv_b^2),}
#' with \eqn{cv_b} the population coefficient of variation of the realized
#' takes. A *planned* take is a constant, so \eqn{cv_b = 0} and
#' \eqn{b^* = b}, so the forward direction in [design_effect()] never meets
#' the distinction. A *published* design effect was achieved with takes
#' that varied, and since \eqn{\delta} moves inversely with \eqn{b - 1},
#' using the nominal take overstates a positive \eqn{\delta} by roughly
#' the same relative amount that \eqn{b^*} exceeds the nominal figure,
#' about 9 percent at a 30 percent coefficient of variation (0.0421 against
#' 0.0385 at a design effect of 1.8 and a take of 20). Report tables carry the nominal
#' figure, which is the one a reader reaches for, so supply the realized
#' takes or their coefficient of variation where they are known:
#'
#' ```r
#' varcomp(deff = 1.8, take = 20)                  # constant take
#' varcomp(deff = 1.8, take = takes)               # realized takes
#' varcomp(deff = 1.8, take = 20, cv_take = 0.3)   # summary form
#' ```
#'
#' The take is stored in `$params` as provenance, since the same `icc`
#' means different things at a take of 12 and of 30, and
#' [design_effect()] does not read it back. The reason to back an `icc`
#' out at all is to re-plan at a different take, and defaulting to the old
#' one would return the old design's number.
#'
#' ## A published DEFT and its weighting loss
#'
#' `deff` is a ratio of variances. Some survey programs publish DEFT, the
#' ratio of standard errors, which is its square root. The DHS
#' sampling-error appendix lists it under the heading "Design effect
#' (DEFT)", so square the published value before passing it. MICS tables
#' give both columns.
#'
#' A published design effect also carries the weighting loss of the survey
#' that produced it, which the identity above attributes to \eqn{\delta}.
#' With that survey's final weights `w`, Kish's factor from
#' [design_effect()] divides it out:
#'
#' ```r
#' kish <- design_effect(weights = w)
#' vc <- varcomp(deff = deft^2 / kish, take = b)
#' ```
#'
#' This is the decomposition Kalton, Brick and L\enc{ê}{e} (2005) use to
#' carry a design effect from one survey to the planning of another, with
#' the new design's weighting factor multiplied back in. Gabler, Haeder and
#' Lahiri (1999) justify the product of the two factors under a model, as a
#' conservative value for the design effect. The division assumes the
#' weights are unrelated to the outcome, as Kish's decomposition does.
#' Passing the factor as `var_ratio` returns the same `icc`, but the factor
#' then stays in the result and multiplies every design effect formed from
#' it.
#'
#' Whether to divide depends on how the new plan is built. [n_alloc()] over
#' the strata forms the variance of a disproportionate allocation from the
#' allocation itself, so the old factor is divided out, or it would count
#' twice. A scalar `deff` in [n_prop()] or [n_mean()] carries no allocation.
#' For a new design as disproportionate as the old one, multiply its
#' expected weighting factor back in,
#' `deff = design_effect(vc, take = b_new) * kish_new`, or the sample
#' comes out too small. Weight variation within strata, from nonresponse
#' adjustment for instance, recurs in the new survey and [n_alloc()] does
#' not model it. A `deff` column in its `frame` can carry it.
#'
#' A published standard error carries the same loss. To remove it, form the
#' design effect and divide, `deff = se^2 / (p * (1 - p) / n) / kish`,
#' rather than passing `se`.
#'
#' ## icc and the intraclass correlation
#'
#' For two-stage designs, `icc` is the measure of homogeneity
#' \eqn{\delta = V_b / (V_b + V_w)}{icc = Vb / (Vb + Vw)}, written
#' \eqn{\delta} in Valliant, Dever, and Kreuter (2018, Ch. 9). It is related
#' to conventional intraclass correlation measures, including Kish's rate of
#' homogeneity (\emph{roh}), but is not generally numerically identical to
#' them. When using an ICC from another source, check its definition and the
#' associated design-effect formula. Here the two-stage approximation is
#' \eqn{k[1 + (b - 1)\delta]}, with `var_ratio` supplying \eqn{k}.
#'
#' `icc` is the between-PSU share of the two components, so it is never
#' negative. The intraclass correlation of single-stage cluster sampling,
#' the average correlation between units of the same cluster, can be
#' negative, and a cluster sample is then more efficient than a simple
#' random sample of the same size. In this parameterization that case shows
#' as a small positive `icc`, not a negative one. Under the stage-by-stage
#' correction (`fpc = "stage"` in [n_cluster()]), a design whose
#' `icc <= 1 / (M + 1)`, for `M` units per PSU, is most efficient taking
#' whole PSUs. For PSUs of equal size drawn by simple random sampling, and
#' frame components, whole PSUs beat a simple random sample of the same size
#' exactly when `icc < 1 / (M + 1)`. A negative correlation
#' published elsewhere therefore cannot be passed as `icc`. Estimate the
#' components from the frame instead.
#'
#' @references
#' Valliant, R., Dever, J. A., and Kreuter, F. (2018). *Practical Tools for
#' Designing and Weighting Survey Samples*, 2nd ed. Springer. Chapter 9.
#'
#' Hansen, M. H., Hurwitz, W. N., and Madow, W. G. (1953). *Sample Survey
#' Methods and Theory, Volume I, Methods and Applications*. Wiley.
#'
#' Kalton, G., Brick, J. M., and L\enc{ê}{e}, T. (2005). Estimating
#' components of design effects for use in sample design. In *Household
#' Sample Surveys in Developing and Transition Countries*, Studies in
#' Methods, Series F No. 96, Chapter VI. United Nations.
#'
#' Gabler, S., Haeder, S., and Lahiri, P. (1999). A model based
#' justification of Kish's formula for design effects for weighting and
#' clustering. *Survey Methodology*, 25(1), 105--106.
#'
#' @family cluster design functions
#' @seealso [n_cluster()] which accepts a `svyplan_varcomp` as `icc`,
#'   [design_effect()] for the forward identity the back-out inverts.
#'
#' @examples
#' # 2-stage SRS using formula (PSU = district)
#' set.seed(314)
#' frame2 <- data.frame(
#'   income = rnorm(200, 50000, 10000),
#'   district = rep(1:20, each = 10)
#' )
#' vc2 <- varcomp(income ~ district, data = frame2)
#' vc2
#' as.data.frame(vc2)
#'
#' # Feed into n_cluster
#' n_cluster(stage_cost = c(500, 50), icc = vc2, budget = 100000)
#'
#' # Estimate components from a two-stage PPS sample: 8 districts drawn
#' # with replacement in proportion to a size measure, 4 of 10 units taken
#' # in each draw. Each draw is its own PSU, so a district drawn twice
#' # enters twice. The weights sum to each district's population, and the
#' # one-draw probabilities are renormalized over the draws
#' pp_all <- (1:20) / sum(1:20)
#' draws <- sample(20, 8, replace = TRUE, prob = pp_all)
#' samp <- do.call(rbind, lapply(seq_along(draws), function(j) {
#'   rows <- sample(which(frame2$district == draws[j]), 4)
#'   data.frame(frame2[rows, ], draw = j, w = 10 / 4)
#' }))
#' samp$q <- pp_all[draws[samp$draw]] / sum(pp_all[draws])
#' varcomp(income ~ draw, data = samp, weights = ~w, prob = ~q)
#'
#' # Per-stratum components for a stratified two-stage plan
#' set.seed(2718)
#' frame_s <- data.frame(
#'   income = rnorm(400, 50000, 10000),
#'   district = rep(1:40, each = 10),
#'   region = rep(c("North", "South"), each = 200)
#' )
#' varcomp(income ~ district, data = frame_s, strata = ~region)
#'
#' # 3-stage SRS using formula: villages nested within districts
#' # "/" expresses nesting (outermost stage first, see ?formula)
#' set.seed(1618)
#' frame3 <- data.frame(
#'   income = rnorm(400, 50000, 10000),
#'   district = rep(1:20, each = 20),
#'   village = rep(1:100, each = 4)
#' )
#' vc3 <- varcomp(income ~ district/village, data = frame3)
#' vc3
#'
#' # A 3-stage sample: 2 of 5 villages per district, 2 of 4 units per
#' # village. Half of each village is sampled, so the stage-2 and stage-3
#' # weights go in as two columns. Six districts of two villages do not
#' # identify the district component, and the warning says so
#' villages <- unlist(lapply(split(unique(frame3$village),
#'                                 rep(1:20, each = 5))[1:6],
#'                           sample, size = 2))
#' units <- unlist(lapply(split(seq_len(400), frame3$village)[villages],
#'                        sample, size = 2))
#' samp3 <- frame3[units, ]
#' samp3$w2 <- 5 / 2
#' samp3$w3 <- 4 / 2
#' varcomp(income ~ district/village, data = samp3, weights = ~ w2 + w3)
#'
#' # 3-stage PPS (explicit first-stage probabilities)
#' frame3$pp <- rep(1 / 20, 400)
#' vc3_pps <- varcomp(income ~ district/village, data = frame3, prob = ~pp)
#'
#' # Villages of unequal size. Drawn by SRS, their totals vary with size
#' # and var_ratio_2 is large. Drawn proportional to size (each
#' # village's share of its district), it is close to the derived value.
#' set.seed(42)
#' sizes <- rpois(100, 8) + 2
#' frame4 <- data.frame(
#'   district = rep(rep(1:20, each = 5), sizes),
#'   village = rep(1:100, sizes),
#'   income = rnorm(sum(sizes), 50000, 10000)
#' )
#' n_district <- ave(frame4$income, frame4$district, FUN = length)
#' frame4$district_share <- n_district / nrow(frame4)
#' frame4$village_share <- ave(frame4$income, frame4$village, FUN = length) /
#'   n_district
#' varcomp(income ~ district/village, data = frame4,
#'         prob = ~district_share)$var_ratio
#' vc4 <- varcomp(income ~ district/village, data = frame4,
#'                prob = list(~district_share, ~village_share))
#' vc4$var_ratio
#' vc4$var_ratio[[1]] * (1 - vc4$icc[[1]])
#'
#' # Vector (list) interface
#' varcomp(frame3$income,
#'         stage_id = list(frame3$district, frame3$village))
#'
#' # Back an icc out of a previous round's published design effect
#' vc <- varcomp(deff = 1.8, take = 20)
#' vc
#'
#' # Re-plan at a different take: the reason to back the icc out
#' design_effect(vc, take = 12)
#'
#' # Realized takes varied around a nominal 20
#' varcomp(deff = 1.8, take = 20, cv_take = 0.3)
#'
#' # From a published standard error instead
#' varcomp(se = 0.021, p = 0.30, n = 1200, take = 20)
#'
#' # A DHS appendix publishes DEFT, the ratio of standard errors
#' deft <- 1.582
#' varcomp(deff = deft^2, take = 12.3)
#'
#' # Divide out the weighting loss of the survey that published it
#' w_old <- rep(c(1, 4), c(300, 100))
#' kish <- design_effect(weights = w_old)
#' vc_dhs <- varcomp(deff = deft^2 / kish, take = 12.3)
#' vc_dhs
#'
#' # A scalar deff for an equally disproportionate design puts it back
#' n_prop(p = 0.28, cv = 0.05,
#'        deff = design_effect(vc_dhs, take = 15) * kish)
#'
#' @export
varcomp <- function(x, ...) {
  # UseMethod() would dispatch on the first element of ..., which on the
  # back-out route is a published summary.
  if (missing(x) || is.null(x)) {
    return(varcomp.default(NULL, ...))
  }
  UseMethod("varcomp")
}

#' @describeIn varcomp Method for formula interface.
#'
#' @param data A data frame (required for formula interface).
#' @param prob First-stage selection probabilities (PPS). A one-sided
#'   formula (e.g., `~pp`) read from `data` or from the variables of a
#'   `survey.design`, or a numeric
#'   vector: either one value per observation (constant within each PSU)
#'   or one value per PSU. A one-per-PSU vector is matched by name when
#'   named. Unnamed values are taken in sorted order of the unique PSU
#'   identifiers. Values must be strictly between 0 and 1 and sum to 1
#'   across PSUs (tolerance 1e-3). `NULL` (default) assumes SRS.
#'   For three stages, a list of two such entries gives the PSU and the SSU
#'   stage, each `NULL` for SRS (e.g., `list(~psu_share, ~ssu_share)`). The
#'   SSU entry has one value per observation, constant within each SSU, and
#'   sums to 1 across the SSUs of each PSU. It is supported on a complete
#'   frame only, not with `weights`.
#' @param strata Optional stratification: a one-sided formula (formula
#'   and survey.design interfaces) or a vector (default interface).
#'   Components are then estimated per stratum. See Details.
#' @param weights Optional sampling weights for estimating components
#'   from a sample rather than a frame: a one-sided formula (e.g.,
#'   `~w`) when using the formula interface, or a numeric vector with
#'   one value per observation. Each weight is an expansion factor, so it
#'   is at least 1, and normalized weights are refused. Within each cluster
#'   the summed weights must estimate the cluster population size. For a
#'   multistage sample use the within-cluster weights, not the full
#'   design weight (see Details). For a three-stage sample, two columns
#'   (`~w2 + w3`, or a two-column matrix or data frame) give the stage-2
#'   and stage-3 conditional weights separately, which the element-stage
#'   correction needs when many of each SSU's elements are sampled.
#'   `NULL` (default) computes frame components.
#' @param estimator The estimator the components describe, `"expansion"`
#'   (default) for an estimated total over a known population size, or
#'   `"ratio"` for an estimated total over an estimated number of units,
#'   the usual estimator of a mean or a proportion. The two differ only when
#'   PSU sizes vary and PSUs are not drawn proportional to size. See
#'   Details. Not used on the back-out.
#'
#' @export
varcomp.formula <- function(
  x,
  ...,
  data = NULL,
  prob = NULL,
  strata = NULL,
  weights = NULL,
  estimator = c("expansion", "ratio")
) {
  .check_unused_dots(...)
  estimator <- match.arg(estimator)
  if (inherits(strata, "formula")) {
    strata_name <- all.vars(strata)
    if (length(strata_name) != 1L) {
      stop(
        "'strata' formula must reference exactly one variable",
        call. = FALSE
      )
    }
    strata <- data[[strata_name]]
    if (is.null(strata)) {
      stop(
        sprintf("variable '%s' not found in 'data'", strata_name),
        call. = FALSE
      )
    }
  }
  if (inherits(weights, "formula")) {
    w_name <- all.vars(weights)
    if (!length(w_name) %in% 1:2) {
      stop(
        "'weights' formula must reference one variable, or two for the stage-2 and stage-3 weights",
        call. = FALSE
      )
    }
    missing_w <- setdiff(w_name, names(data))
    if (length(missing_w) > 0L) {
      stop(
        sprintf("variable '%s' not found in 'data'", missing_w[1L]),
        call. = FALSE
      )
    }
    weights <- if (length(w_name) == 1L) {
      data[[w_name]]
    } else {
      as.data.frame(data)[w_name]
    }
  }
  if (is.null(weights) && inherits(data, "tbl_sample")) {
    warning(
      "'data' is a samplyr sample but the formula interface treats it as a complete population frame. Pass within-cluster 'weights' (and 'prob' for a PPS first stage) for design-based components",
      call. = FALSE
    )
  }
  .varcomp_formula(
    x,
    data = data,
    prob = prob,
    strata = strata,
    w = weights,
    estimator = estimator
  )
}

#' @describeIn varcomp Default method for numeric vectors, and for the
#'   back-out from a published design effect (leave `x` unset).
#'
#' @param stage_id A list of stage-ID vectors (required for vector interface).
#'   Length determines the number of stage boundaries (stages - 1).
#' @param deff A published design effect to back an `icc` out of, with `x`
#'   unset. Requires `take`. A published DEFT is squared first, and
#'   the published survey's weighting loss may need dividing out. See
#'   Details.
#' @param se A published standard error, an alternative to `deff` for the
#'   same back-out. Requires `n` and one of `p` or `var`.
#' @param p Proportion the published `se` refers to.
#' @param var Unit variance the published `se` refers to, for a mean.
#' @param n Sample size the published `se` was computed on.
#' @param take Take per PSU the published design effect refers to,
#'   counted in the units the estimate was computed on. For a person-level
#'   estimate it is the responding eligible persons per cluster, not the
#'   households per cluster. Give the size-weighted average take, a vector
#'   of realized takes, or a nominal take with `cv_take`. See Details.
#' @param cv_take Coefficient of variation of the realized takes, when
#'   `take` is their nominal mean.
#' @param var_ratio Ratio of the clustered component's unit variance to the
#'   analysis variable's, 1 when unset. See [design_effect()].
#'
#' @export
varcomp.default <- function(
  x,
  ...,
  stage_id = NULL,
  prob = NULL,
  strata = NULL,
  weights = NULL,
  estimator = c("expansion", "ratio"),
  deff = NULL,
  se = NULL,
  p = NULL,
  var = NULL,
  n = NULL,
  take = NULL,
  cv_take = NULL,
  var_ratio = NULL
) {
  if (is.data.frame(x)) {
    stop(
      "a data frame goes to varcomp() through the formula interface, as in varcomp(y ~ psu, data = frame)",
      call. = FALSE
    )
  }
  .check_unused_dots(...)
  estimator <- match.arg(estimator)
  back_out <- !is.null(deff) || !is.null(se)
  if (back_out) {
    data_args <- names(Filter(
      Negate(is.null),
      list(
        x = x,
        stage_id = stage_id,
        prob = prob,
        strata = strata,
        weights = weights,
        estimator = if (identical(estimator, "ratio")) estimator
      )
    ))
    if (length(data_args) > 0L) {
      stop(
        sprintf(
          "'deff' backs an 'icc' out of a published design effect and takes no data; call varcomp(deff = , take = ) without %s",
          paste0("'", data_args, "'", collapse = ", ")
        ),
        call. = FALSE
      )
    }
    return(.varcomp_from_deff(
      deff = deff,
      se = se,
      p = p,
      var = var,
      n = n,
      take = take,
      cv_take = cv_take,
      var_ratio = var_ratio
    ))
  }
  .stop_deff_only_args(
    take = take,
    cv_take = cv_take,
    p = p,
    var = var,
    n = n,
    var_ratio = var_ratio
  )
  if (is.numeric(x)) {
    .varcomp_vector(
      x,
      stage_id = stage_id,
      prob = prob,
      strata = strata,
      w = weights,
      estimator = estimator
    )
  } else {
    stop(
      "'x' must be a formula, numeric vector, or survey design object, or unset with 'deff' to back an icc out of a published design effect",
      call. = FALSE
    )
  }
}

#' Reject back-out arguments supplied without a design effect
#'
#' These name a published design rather than the data in hand, so they have
#' nothing to act on once components are being estimated.
#' @keywords internal
#' @noRd
.stop_deff_only_args <- function(...) {
  supplied <- names(Filter(Negate(is.null), list(...)))
  if (length(supplied) > 0L) {
    stop(
      sprintf(
        "%s %s the design effect back-out. Supply 'deff' (or 'se'), or drop %s",
        paste0("'", supplied, "'", collapse = ", "),
        if (length(supplied) == 1L) "belongs to" else "belong to",
        if (length(supplied) == 1L) "it" else "them"
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' @describeIn varcomp Method for survey design objects. Pass a one-sided
#'   formula (e.g., `~y`) to specify the outcome variable. Cluster
#'   structure, first-stage strata, and within-cluster weights are
#'   extracted from the design. `strata` and `weights` override what is
#'   extracted.
#'
#' @export
varcomp.survey.design <- function(
  x,
  ...,
  prob = NULL,
  strata = NULL,
  weights = NULL,
  estimator = c("expansion", "ratio")
) {
  estimator <- match.arg(estimator)
  dots <- list(...)
  is_formula <- vapply(dots, inherits, logical(1L), "formula")
  formula_idx <- which(is_formula)
  if (length(formula_idx) == 0L) {
    stop(
      "a one-sided formula specifying the outcome is required (e.g., ~y)",
      call. = FALSE
    )
  }
  if (length(formula_idx) > 1L) {
    stop("supply exactly one outcome formula (e.g., ~y)", call. = FALSE)
  }
  .stop_unused_dots(names(dots), setdiff(seq_along(dots), formula_idx))

  strata <- .varcomp_design_var(strata, x, "strata")
  weights <- .varcomp_design_var(weights, x, "weights", max_vars = 2L)
  prob <- if (is.list(prob) && !inherits(prob, "formula")) {
    lapply(prob, .varcomp_design_var, x = x, what = "prob")
  } else {
    .varcomp_design_var(prob, x, "prob")
  }
  formula <- dots[[formula_idx]]

  # The design's own strata are the ones it was built with, so an explicit
  # 'strata' is an override rather than the only way to supply them.
  if (is.null(strata) && isTRUE(x$has.strata)) {
    strata <- x$strata[[1L]]
  }

  x <- .varcomp_survey_element_ids(
    x,
    has_stage3_weights = identical(ncol(weights), 2L)
  )
  sw <- if (is.null(weights)) {
    w <- .varcomp_survey_within_w(x)
    list(w = w, w3 = if (!is.null(w)) .varcomp_survey_stage3_w(x))
  } else if (is.matrix(weights) || is.data.frame(weights)) {
    .varcomp_split_w(weights)
  } else {
    .varcomp_split_w(as.numeric(weights))
  }

  y_name <- all.vars(formula)
  if (length(y_name) != 1L) {
    stop("formula must reference exactly one variable", call. = FALSE)
  }

  y <- x$variables[[y_name]]
  if (is.null(y)) {
    stop(
      sprintf("variable '%s' not found in design variables", y_name),
      call. = FALSE
    )
  }

  cl <- x$cluster
  n_stages <- ncol(cl)

  if (n_stages == 1L && length(unique(cl[[1L]])) == nrow(cl)) {
    stop(
      "design has no clusters (ids = ~1). varcomp requires a clustered design",
      call. = FALSE
    )
  }

  stage_id <- lapply(seq_len(n_stages), function(j) cl[[j]])
  pop <- x$fpc$popsize
  .varcomp_dispatch(
    y,
    stage_id,
    prob,
    sw$w,
    strata,
    estimator,
    sw$w3,
    sample = TRUE,
    psu_fraction = if (is.null(pop)) 0 else x$fpc$sampsize[, 1L] / pop[, 1L]
  )
}

#' Read a last ID column with one row per value as the element ID
#'
#' One combined weight does not say which holds, so the reading is kept and the
#' gap is named.
#' @keywords internal
#' @noRd
.varcomp_survey_element_ids <- function(x, has_stage3_weights = FALSE) {
  cl <- x$cluster
  k <- ncol(cl)
  if (
    k < 2L ||
      (k == 2L && has_stage3_weights) ||
      length(unique(cl[[k]])) != nrow(cl)
  ) {
    return(x)
  }
  n_prob <- ncol(x$allprob)
  if (n_prob == k) {
    x$cluster <- cl[, -k, drop = FALSE]
  } else if (n_prob < k) {
    warning(
      sprintf(
        "the last of the design's %d ID columns has one row per value, and its single weight column does not say whether that ID is the element or a stage with one element drawn. It is read as a stage. Rebuild the design with per-stage 'probs=' to settle it",
        k
      ),
      call. = FALSE
    )
  }
  x
}

#' Resolve a formula or vector argument against a design's variables
#' @keywords internal
#' @noRd
.varcomp_design_var <- function(value, x, what, max_vars = 1L) {
  if (!inherits(value, "formula")) {
    return(value)
  }
  nm <- all.vars(value)
  if (!length(nm) %in% seq_len(max_vars)) {
    stop(
      if (max_vars == 1L) {
        sprintf("'%s' formula must reference exactly one variable", what)
      } else {
        sprintf(
          "'%s' formula must reference one variable, or two for the stage-2 and stage-3 weights",
          what
        )
      },
      call. = FALSE
    )
  }
  missing_nm <- setdiff(nm, names(x$variables))
  if (length(missing_nm) > 0L) {
    stop(
      sprintf("variable '%s' not found in design variables", missing_nm[1L]),
      call. = FALSE
    )
  }
  if (length(nm) == 1L) x$variables[[nm]] else as.data.frame(x$variables)[nm]
}

#' Within-cluster weights implied by a survey design
#'
#' A single full weight column is refused, as it fits both a census inside each
#' cluster and a folded second stage.
#' @keywords internal
#' @noRd
.varcomp_survey_within_w <- function(x) {
  allprob <- x$allprob

  # Column 1 is the first-stage probability whatever depth 'ids' declares, so
  # the later columns are the conditional ones whenever any are stored.
  if (ncol(allprob) >= 2L) {
    within <- 1 / apply(allprob[, -1L, drop = FALSE], 1L, prod)
    return(.varcomp_check_w(as.numeric(within), "within-cluster weights"))
  }

  if (
    is.null(.varcomp_check_w(as.numeric(stats::weights(x)), "design weights"))
  ) {
    return(NULL)
  }

  stop(
    "this design stores one combined weight per element, so the within-cluster weights the component estimator needs cannot be recovered from it: the stage-1 factor cannot be separated out. Supply them through 'weights=', rebuild the design with per-stage 'probs=' so the stages stay apart, or use the formula or vector interface",
    call. = FALSE
  )
}

#' The stage-3 weight a design's per-stage probabilities give
#'
#' At three stages the third and later probability columns are the
#' element stage. A design that stores only two columns takes every element
#' of each sampled SSU, so the weight is 1 and the SSU totals are known.
#' @keywords internal
#' @noRd
.varcomp_survey_stage3_w <- function(x) {
  allprob <- x$allprob
  if (ncol(x$cluster) != 2L || ncol(allprob) < 2L) {
    return(NULL)
  }
  if (ncol(allprob) == 2L) {
    return(rep(1, nrow(allprob)))
  }
  1 / apply(allprob[, -(1:2), drop = FALSE], 1L, prod)
}

#' Back an icc out of a published design effect
#'
#' A scalar design effect fixes only `icc` and `var_ratio`, so the components
#' and unit relvariance come back unidentified.
#' @keywords internal
#' @noRd
.varcomp_from_deff <- function(deff, se, p, var, n, take, cv_take, var_ratio) {
  if (!is.null(deff) && !is.null(se)) {
    stop("supply either 'deff' or 'se', not both", call. = FALSE)
  }
  if (is.null(take)) {
    stop(
      "'take' is required: the design effect identifies an 'icc' only at the take it was achieved with",
      call. = FALSE
    )
  }
  var_ratio <- var_ratio %||% 1
  check_scalar(var_ratio, "var_ratio")

  input <- if (is.null(deff)) "se" else "deff"
  if (is.null(deff)) {
    deff <- .deff_from_published_se(se, p, var, n)
  } else {
    .stop_se_only_args(p = p, var = var, n = n)
    check_scalar(deff, "deff")
  }

  take_info <- .varcomp_take(take, cv_take)
  if (take_info$value <= 1) {
    stop(
      "'take' must exceed 1: at one unit per PSU the design effect carries no clustering and no 'icc' is identified",
      call. = FALSE
    )
  }

  icc <- (deff / var_ratio - 1) / (take_info$value - 1)
  if (icc < 0) {
    warning(
      sprintf(
        "'deff' is below 'var_ratio', so 'icc' is negative (%.4g): the published design beat simple random sampling at this take. design_effect(), n_cluster() and prec_cluster() require 'icc' in [0, 1] and will reject it",
        icc
      ),
      call. = FALSE
    )
  } else if (icc > 1) {
    warning(
      sprintf(
        "'icc' is above 1 (%.4g): the identity charges the whole design effect to clustering, so a published figure that also carries unequal weighting needs 'var_ratio' or a weighting-free design effect. design_effect(), n_cluster() and prec_cluster() require 'icc' in [0, 1] and will reject it",
        icc
      ),
      call. = FALSE
    )
  }

  .new_svyplan_varcomp(
    varb = NA_real_,
    varw = NA_real_,
    icc = icc,
    var_ratio = var_ratio,
    unit_relvar = if (!is.null(p)) (1 - p) / p else NA_real_,
    stages = 2L,
    source = "deff",
    params = list(take = take_info$value, take_nominal = take_info$nominal),
    input = input,
    estimator = NA_character_
  )
}

#' Reduce the realized takes to the one that identifies the icc
#'
#' The take is the size-weighted average, since the arithmetic mean of varying
#' takes overstates a positive `icc`.
#' @keywords internal
#' @noRd
.varcomp_take <- function(take, cv_take) {
  if (
    !is.numeric(take) ||
      length(take) == 0L ||
      anyNA(take) ||
      any(!is.finite(take)) ||
      any(take <= 0)
  ) {
    stop("'take' must be positive and finite", call. = FALSE)
  }
  if (length(take) > 1L) {
    if (!is.null(cv_take)) {
      stop(
        "'cv_take' summarizes takes that were not supplied; drop it when 'take' holds the realized takes",
        call. = FALSE
      )
    }
    nominal <- mean(take)
    return(list(value = sum(take^2) / sum(take), nominal = nominal))
  }
  if (is.null(cv_take)) {
    return(list(value = take, nominal = take))
  }
  if (
    !is.numeric(cv_take) ||
      length(cv_take) != 1L ||
      is.na(cv_take) ||
      !is.finite(cv_take) ||
      cv_take < 0
  ) {
    stop("'cv_take' must be a non-negative finite scalar", call. = FALSE)
  }
  list(value = take * (1 + cv_take^2), nominal = take)
}

#' Design effect implied by a published standard error
#' @keywords internal
#' @noRd
.deff_from_published_se <- function(se, p, var, n) {
  check_scalar(se, "se")
  check_scalar(n, "n")
  if (is.null(p) == is.null(var)) {
    stop(
      "'se' needs the quantity it refers to: 'p' for a proportion or 'var' for a mean, and exactly one of them",
      call. = FALSE
    )
  }
  srs_var <- if (is.null(var)) {
    check_proportion(p, "p")
    p * (1 - p) / n
  } else {
    check_scalar(var, "var")
    var / n
  }
  se^2 / srs_var
}

#' Reject standard-error arguments supplied alongside a design effect
#' @keywords internal
#' @noRd
.stop_se_only_args <- function(...) {
  supplied <- names(Filter(Negate(is.null), list(...)))
  if (length(supplied) > 0L) {
    stop(
      sprintf(
        "%s describe%s a published standard error; 'deff' is already the design effect they would form",
        paste0("'", supplied, "'", collapse = ", "),
        if (length(supplied) == 1L) "s" else ""
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Validate sampling weights. Unit weights collapse to NULL so the
#' exact frame formulas apply
#' @keywords internal
#' @noRd
.varcomp_check_w <- function(w, what = "'weights'") {
  if (is.null(w)) {
    return(NULL)
  }
  .varcomp_positive_w(w, what)
  rng <- range(w)
  if ((rng[2L] - rng[1L]) / rng[2L] <= 1e-8 && abs(rng[1L] - 1) <= 1e-8) {
    return(NULL)
  }
  w
}

#' @keywords internal
#' @noRd
.varcomp_positive_w <- function(w, what) {
  if (
    !is.numeric(w) ||
      length(w) == 0L ||
      anyNA(w) ||
      any(!is.finite(w)) ||
      any(w <= 0)
  ) {
    stop(sprintf("%s must be positive and finite", what), call. = FALSE)
  }
  if (any(w < 1 - 1e-8)) {
    stop(
      sprintf(
        "%s must be at least 1, since they are read as expansion factors, the population units each sampled unit stands for. Rescale normalized weights to expansion weights first",
        what
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Within-cluster weights, with the stage-3 weight when it is given
#'
#' One column is the within-cluster weight. Two columns are the stage-2 and
#' stage-3 conditional weights of a three-stage sample, whose product is
#' the within-cluster weight and whose second column alone sums to each
#' SSU's population count. Weights whose product is 1 describe a frame.
#' @keywords internal
#' @noRd
.varcomp_split_w <- function(w, what = "'weights'") {
  if (!is.matrix(w) && !is.data.frame(w)) {
    return(list(w = .varcomp_check_w(w, what), w3 = NULL))
  }
  if (ncol(w) != 2L) {
    stop(
      sprintf(
        "%s takes one column of within-cluster weights, or two giving the stage-2 and stage-3 weights of a three-stage design",
        what
      ),
      call. = FALSE
    )
  }
  w2 <- as.numeric(w[, 1L, drop = TRUE])
  w3 <- as.numeric(w[, 2L, drop = TRUE])
  .varcomp_positive_w(w2, what)
  .varcomp_positive_w(w3, what)
  within <- .varcomp_check_w(w2 * w3, what)
  list(w = within, w3 = if (!is.null(within)) w3)
}

#' Parse formula interface and dispatch
#' @keywords internal
#' @noRd
.varcomp_formula <- function(
  formula,
  data,
  prob,
  strata = NULL,
  w = NULL,
  estimator = "expansion"
) {
  if (is.null(data)) {
    stop("'data' is required for the formula interface", call. = FALSE)
  }

  vars <- all.vars(formula)
  if (length(vars) < 2L) {
    stop(
      "formula must have a response and at least one stage ID (e.g., y ~ cluster)",
      call. = FALSE
    )
  }

  y_name <- vars[1L]
  stage_names <- vars[-1L]

  if (length(stage_names) > 1L) {
    tl <- attr(terms(formula), "term.labels")
    n_stg <- length(stage_names)
    slash_ok <- length(tl) == n_stg && !grepl(":", tl[1L], fixed = TRUE)
    if (slash_ok) {
      for (i in seq_along(tl)[-1L]) {
        if (!startsWith(tl[i], paste0(tl[i - 1L], ":"))) {
          slash_ok <- FALSE
          break
        }
      }
    }
    in_ok <- !slash_ok &&
      length(tl) == 1L &&
      length(strsplit(tl, ":")[[1L]]) == n_stg
    if (slash_ok) {
      stage_names <- tl[1L]
      for (i in seq_along(tl)[-1L]) {
        stage_names <- c(
          stage_names,
          sub(paste0(tl[i - 1L], ":"), "", tl[i], fixed = TRUE)
        )
      }
    } else if (in_ok) {
      stage_names <- rev(strsplit(tl, ":")[[1L]])
    } else {
      stop(
        "multi-stage formula must express nesting ",
        "(e.g., y ~ psu/ssu or y ~ ssu %in% psu). See ?formula",
        call. = FALSE
      )
    }
  }

  y <- data[[y_name]]
  if (is.null(y)) {
    stop(sprintf("variable '%s' not found in 'data'", y_name), call. = FALSE)
  }

  stage_id <- lapply(stage_names, function(nm) {
    col <- data[[nm]]
    if (is.null(col)) {
      stop(sprintf("variable '%s' not found in 'data'", nm), call. = FALSE)
    }
    col
  })

  pp <- if (is.list(prob) && !is.data.frame(prob)) {
    lapply(prob, .varcomp_prob_column, data = data)
  } else {
    .varcomp_prob_column(prob, data)
  }

  sw <- .varcomp_split_w(w)
  .varcomp_dispatch(
    y,
    stage_id,
    pp,
    sw$w,
    strata,
    estimator,
    sw$w3,
    sample = !is.null(w)
  )
}

#' One stage's draw probabilities from a formula or a vector
#' @keywords internal
#' @noRd
.varcomp_prob_column <- function(prob, data) {
  if (!inherits(prob, "formula")) {
    return(prob)
  }
  prob_name <- all.vars(prob)
  if (length(prob_name) != 1L) {
    stop("'prob' formula must reference exactly one variable", call. = FALSE)
  }
  pp <- data[[prob_name]]
  if (is.null(pp)) {
    stop(sprintf("variable '%s' not found in 'data'", prob_name), call. = FALSE)
  }
  pp
}

#' Per-stage draw probabilities from `prob` for arbitrary S >= 2
#'
#' A list gives one entry per sampled stage above the units (`1 .. stages - 1`),
#' with `NULL` meaning simple random sampling at that stage. A non-list value
#' supplies stage 1 only.
#' @keywords internal
#' @noRd
.varcomp_split_prob <- function(prob, stages) {
  n_b <- stages - 1L
  out <- vector("list", n_b)
  names(out) <- paste0("stage_", seq_len(n_b))
  if (is.null(prob)) {
    return(out)
  }
  if (!is.list(prob) || is.data.frame(prob)) {
    out[[1L]] <- prob
    return(out)
  }
  if (length(prob) == 0L || length(prob) > n_b) {
    stop(
      sprintf(
        "a 'prob' list takes 1 to %d entries (one per sampled stage above the units, NULL for SRS)",
        n_b
      ),
      call. = FALSE
    )
  }
  for (i in seq_along(prob)) {
    out[i] <- list(prob[[i]])
  }
  out
}

#' Vector interface
#' @keywords internal
#' @noRd
.varcomp_vector <- function(
  x,
  stage_id,
  prob,
  strata = NULL,
  w = NULL,
  estimator = "expansion"
) {
  if (is.null(stage_id) || !is.list(stage_id)) {
    stop("'stage_id' must be a list of ID vectors", call. = FALSE)
  }
  sw <- .varcomp_split_w(w)
  .varcomp_dispatch(
    x,
    stage_id,
    prob,
    sw$w,
    strata,
    estimator,
    sw$w3,
    sample = !is.null(w)
  )
}

#' Dispatch to correct variance component estimator
#' @keywords internal
#' @noRd
.varcomp_dispatch <- function(
  y,
  stage_id,
  prob,
  w = NULL,
  strata = NULL,
  estimator = "expansion",
  w3 = NULL,
  sample = !is.null(w),
  moments = FALSE,
  warn = TRUE,
  psu_fraction = 0
) {
  if (!is.numeric(y) || length(y) == 0L) {
    stop("'y' must be a non-empty numeric vector", call. = FALSE)
  }
  if (anyNA(y)) {
    stop("outcome vector must not contain NA values", call. = FALSE)
  }
  if (any(!is.finite(y))) {
    stop("outcome vector must contain only finite values", call. = FALSE)
  }
  if (length(stage_id) == 0L) {
    stop("'stage_id' must not be empty", call. = FALSE)
  }
  if (!is.null(w) && length(w) != length(y)) {
    stop(
      "'weights' must have the same length as the outcome vector",
      call. = FALSE
    )
  }
  if (!is.null(w3) && length(stage_id) != 2L) {
    stop(
      "two 'weights' columns give the stage-2 and stage-3 weights of a three-stage design; this design has two stages, so supply one column",
      call. = FALSE
    )
  }
  for (i in seq_along(stage_id)) {
    if (length(stage_id[[i]]) != length(y)) {
      stop(
        sprintf(
          "'stage_id[[%d]]' must have length %d (same as outcome vector)",
          i,
          length(y)
        ),
        call. = FALSE
      )
    }
    if (anyNA(stage_id[[i]])) {
      stop(
        sprintf("'stage_id[[%d]]' must not contain NA values", i),
        call. = FALSE
      )
    }
  }

  n_boundaries <- length(stage_id)
  stages <- n_boundaries + 1L

  if (stages > 3L && sample) {
    stop(
      "sample varcomp() supports up to 3 stages, with weights or a survey design; drop 'weights' to compute frame-level components for 4+ stages",
      call. = FALSE
    )
  }

  prob <- .varcomp_split_prob(prob, stages)
  if (sample && stages >= 3L && any(!vapply(prob[-1L], is.null, logical(1L)))) {
    stop(
      "deeper-stage 'prob' entries are supported on a complete frame only. Drop 'weights', or drop the deeper-stage entries of 'prob'",
      call. = FALSE
    )
  }

  center <- identical(estimator, "ratio")
  if (is.null(strata) && length(psu_fraction) > 1L) {
    psu_fraction <- mean(psu_fraction[!duplicated(stage_id[[1L]])])
  }
  vc <- if (!is.null(strata)) {
    .varcomp_strata(
      y,
      stage_id,
      prob,
      w,
      strata,
      estimator,
      w3,
      sample,
      psu_fraction
    )
  } else if (stages > 3L) {
    .varcomp_multistage_frame(y, stage_id, prob, center = center)
  } else if (stages == 2L && is.null(prob[[1L]])) {
    .varcomp_2stage_srs(y, stage_id[[1L]], w, center, sample, psu_fraction)
  } else if (stages == 2L) {
    .varcomp_2stage_pps(
      y,
      stage_id[[1L]],
      prob[[1L]],
      w,
      center,
      sample,
      psu_fraction
    )
  } else {
    psu_pp <- prob[[1L]]
    if (is.null(psu_pp)) {
      M <- length(unique(stage_id[[1L]]))
      psu_pp <- rep(1 / M, M)
    }
    .varcomp_3stage_pps(
      y,
      stage_id[[1L]],
      stage_id[[2L]],
      psu_pp,
      w,
      ssu_pp = prob[[2L]],
      psu_srs = is.null(prob[[1L]]),
      center = center,
      w3 = w3,
      sample = sample,
      psu_fraction = psu_fraction
    )
  }
  sel <- vapply(
    prob,
    function(p) if (is.null(p)) "srs" else "pps",
    character(1L)
  )
  names(sel) <- paste0("stage_", seq_len(n_boundaries))
  vc$selection <- sel
  vc$input <- if (sample) "weighted" else "frame"
  if (!moments) {
    attr(vc, "moments") <- NULL
  }
  if (warn) {
    .vc_warn_unidentified(vc$diagnostics, stages)
  }
  vc
}

#' Warn when a sample does not identify a between component
#'
#' One warning per stage. A stratified result names its strata and leaves
#' the figures to `$diagnostics`.
#' @keywords internal
#' @noRd
.vc_warn_unidentified <- function(diagnostics, stages) {
  if (is.null(diagnostics)) {
    return(invisible(NULL))
  }
  failed <- diagnostics[!diagnostics$identified, , drop = FALSE]
  for (stage in unique(failed$stage)) {
    rows <- failed[failed$stage == stage, , drop = FALSE]
    level <- if (stage == "psu") "PSU" else "SSU"
    below <- if (stage == "ssu") {
      "units per SSU"
    } else if (stages == 3L) {
      "SSUs per PSU"
    } else {
      "units per PSU"
    }
    icc <- if (stages == 2L) {
      "icc"
    } else if (stage == "psu") {
      "icc_1"
    } else {
      "icc_2"
    }
    where <- if (is.null(rows$stratum)) {
      "from this sample"
    } else {
      sprintf(
        "in %s %s",
        if (nrow(rows) == 1L) "stratum" else "strata",
        paste0("'", rows$stratum, "'", collapse = ", ")
      )
    }
    figures <- if (is.null(rows$stratum)) {
      sprintf(
        " (noise share %.3g, threshold %.3g)",
        rows$noise_share,
        rows$threshold
      )
    } else {
      ""
    }
    floored <- if (any(rows$noise_share > 1)) {
      sprintf(
        " Where the share passes 1 the estimate is floored, and '%s' is 0.",
        icc
      )
    } else {
      ""
    }
    warning(warningCondition(
      sprintf(
        paste0(
          "the between-%s component is not identified %s. The spread of the %s ",
          "totals does not exceed their subsampling noise at the 5%% level%s, ",
          "so '%s' is not distinguishable from 0.%s Draw more %s, compute the ",
          "components from a frame, or back '%s' out of a published design ",
          "effect with varcomp(deff = , take = ). See '$diagnostics'"
        ),
        level,
        where,
        level,
        figures,
        icc,
        floored,
        below,
        icc
      ),
      class = "svyplan_component_unidentified"
    ))
  }
  invisible(NULL)
}

#' Per-stratum variance components
#'
#' Splits the data by stratum and runs the requested estimator within
#' each. Column names of the result (`sd`, `mean`, `icc_1`, `var_ratio_1`,
#' ...) deliberately match the n_alloc() frame contract so the table can
#' be merged into an allocation frame directly.
#' @keywords internal
#' @noRd
.varcomp_strata <- function(
  y,
  stage_id,
  prob,
  w,
  strata,
  estimator = "expansion",
  w3 = NULL,
  sample = !is.null(w),
  psu_fraction = 0
) {
  if (length(strata) != length(y)) {
    stop("'strata' must have the same length as the outcome", call. = FALSE)
  }
  if (anyNA(strata)) {
    stop("'strata' must not contain NA values", call. = FALSE)
  }
  for (pp in Filter(Negate(is.null), prob)) {
    if (length(pp) != length(y)) {
      stop(
        "with 'strata', 'prob' must have one value per observation (summing to 1 within each stratum)",
        call. = FALSE
      )
    }
  }

  strata <- as.character(strata)
  lev <- unique(strata)
  rows <- lapply(lev, function(s) {
    idx <- which(strata == s)
    vc <- tryCatch(
      .varcomp_dispatch(
        y[idx],
        lapply(stage_id, function(id) id[idx]),
        lapply(prob, function(pp) if (!is.null(pp)) pp[idx])[
          seq_along(stage_id)
        ],
        if (!is.null(w)) w[idx],
        estimator = estimator,
        w3 = if (!is.null(w3)) w3[idx],
        sample = sample,
        moments = TRUE,
        warn = FALSE,
        psu_fraction = if (length(psu_fraction) > 1L) {
          psu_fraction[idx]
        } else {
          psu_fraction
        }
      ),
      error = function(e) {
        # A register plan needs no estimate here, and collapsing would merge
        # a stratum the allocation keeps apart.
        hint <- if (inherits(e, "svyplan_single_psu")) {
          ". To plan from a PSU register with n_alloc_joint(psu =), leave its icc_1 NA instead, since a single PSU has no between-PSU variance"
        } else {
          ""
        }
        e$message <- sprintf("stratum '%s': %s%s", s, conditionMessage(e), hint)
        e$call <- NULL
        stop(e)
      }
    )
    mom <- attr(vc, "moments")
    row <- data.frame(
      stratum = s,
      sd = sqrt(mom[["var"]]),
      mean = mom[["mean"]]
    )
    n_b <- vc$stages - 1L
    for (k in seq_len(n_b)) {
      row[[paste0("icc_", k)]] <- unname(vc$icc[k])
    }
    for (k in seq_len(n_b)) {
      row[[paste0("var_ratio_", k)]] <- unname(vc$var_ratio[k])
    }
    row$varb <- vc$varb
    if (vc$stages == 2L) {
      row$varw <- unname(vc$varw[1L])
    } else {
      for (k in seq_len(n_b)) {
        row[[paste0("varw_", k)]] <- unname(vc$varw[k])
      }
    }
    row$unit_relvar <- vc$unit_relvar
    if (!is.null(vc$diagnostics)) {
      attr(row, "diagnostics") <- cbind(
        stratum = s,
        vc$diagnostics,
        stringsAsFactors = FALSE
      )
    }
    row
  })

  diagnostics <- do.call(rbind, lapply(rows, attr, "diagnostics"))
  rows <- lapply(rows, function(row) {
    attr(row, "diagnostics") <- NULL
    row
  })
  tab <- do.call(rbind, rows)
  rownames(tab) <- NULL
  out <- .new_svyplan_varcomp(
    varb = NULL,
    varw = NULL,
    icc = NULL,
    var_ratio = NULL,
    unit_relvar = NULL,
    stages = length(stage_id) + 1L,
    strata = tab,
    estimator = estimator
  )
  if (!is.null(diagnostics)) {
    rownames(diagnostics) <- NULL
    out$diagnostics <- diagnostics
  }
  out
}

#' Map and validate PPS probabilities to per-PSU values
#'
#' Accepts one value per observation (must be constant within PSU) or one
#' per PSU. A one-per-PSU vector is matched by name when named. Unnamed
#' values are taken in sorted order of the unique PSU identifiers.
#' @keywords internal
#' @noRd
.varcomp_map_pp <- function(pp, y, psu_id, unique_psu) {
  M <- length(unique_psu)
  if (
    !is.numeric(pp) ||
      anyNA(pp) ||
      any(!is.finite(pp)) ||
      any(pp <= 0) ||
      any(pp >= 1)
  ) {
    stop("'prob' values must be strictly between 0 and 1", call. = FALSE)
  }
  if (length(pp) == length(y)) {
    grp_pp <- split(pp, match(psu_id, unique_psu))
    spread <- vapply(grp_pp, function(v) max(v) - min(v), numeric(1L))
    if (any(spread > 1e-12)) {
      stop(
        "'prob' must be constant within each PSU when given per observation",
        call. = FALSE
      )
    }
    pp_psu <- pp[match(unique_psu, psu_id)]
  } else if (length(pp) == M) {
    if (!is.null(names(pp))) {
      if (anyDuplicated(names(pp))) {
        stop("names of 'prob' must be unique", call. = FALSE)
      }
      m <- match(as.character(unique_psu), names(pp))
      if (anyNA(m)) {
        stop("names of 'prob' must match the PSU identifiers", call. = FALSE)
      }
      pp_psu <- as.numeric(pp[m])
    } else {
      pp_psu <- pp
    }
  } else {
    stop(
      "'prob' must have length equal to number of observations or number of PSUs",
      call. = FALSE
    )
  }
  if (abs(sum(pp_psu) - 1) >= 1e-3) {
    stop("'prob' values must sum to 1", call. = FALSE)
  }
  pp_psu
}

#' Map and validate second-stage draw probabilities to per-SSU values
#'
#' One value per observation, constant within each SSU, giving the SSU's
#' one-draw probability within its PSU, so they sum to 1 within each PSU.
#' A PSU holding a single SSU draws it with probability 1.
#' @keywords internal
#' @noRd
.varcomp_map_ssu_pp <- function(ssu_pp, nested, ssu_levels, psu_of_ssu) {
  if (
    !is.numeric(ssu_pp) ||
      anyNA(ssu_pp) ||
      any(!is.finite(ssu_pp)) ||
      any(ssu_pp <= 0) ||
      any(ssu_pp > 1)
  ) {
    stop("second-stage 'prob' values must lie in (0, 1]", call. = FALSE)
  }
  if (length(ssu_pp) != length(nested)) {
    stop(
      "second-stage 'prob' must have one value per observation",
      call. = FALSE
    )
  }
  grouped <- split(ssu_pp, match(nested, ssu_levels))
  if (any(vapply(grouped, function(v) max(v) - min(v), numeric(1L)) > 1e-12)) {
    stop(
      "second-stage 'prob' must be constant within each SSU",
      call. = FALSE
    )
  }
  ssu_draw <- vapply(grouped, `[`, numeric(1L), 1L, USE.NAMES = FALSE)
  sums <- vapply(split(ssu_draw, psu_of_ssu), sum, numeric(1L))
  if (any(abs(sums - 1) >= 1e-3)) {
    stop(
      "second-stage 'prob' values must sum to 1 across the SSUs of each PSU",
      call. = FALSE
    )
  }
  ssu_draw
}

#' Require at least two PSUs for a between-PSU variance
#' @keywords internal
#' @noRd
.check_min_psu <- function(psu_count) {
  if (psu_count < 2L) {
    stop(errorCondition(
      "at least two PSUs are required to estimate between-PSU variance. Collapse single-PSU strata with a neighbor",
      class = "svyplan_single_psu"
    ))
  }
  invisible(TRUE)
}

#' Tolerance below which a variance counts as zero
#' @keywords internal
#' @noRd
.vc_eps <- function() {
  sqrt(.Machine$double.eps)
}

#' Split observations into groups, preserving the caller's level order
#'
#' Returns the per-observation group index and the number of groups, so
#' every downstream summary can be built with a single split.
#' @keywords internal
#' @noRd
.vc_group <- function(id, levels) {
  list(index = match(id, levels), count = length(levels))
}

#' Per-group size, total, and unit variance
#'
#' Size is the count of observations without weights and the summed weight
#' with them, so it estimates the group's population count either way.
#' Totals and variances follow the same substitution. Groups with a single
#' observation have no variance estimate and are filled in by the caller.
#' @keywords internal
#' @noRd
.vc_summarise <- function(y, w, group) {
  parts <- split(y, group$index)
  observed <- tabulate(group$index, nbins = group$count)
  if (is.null(w)) {
    list(
      size = as.numeric(observed),
      total = vapply(parts, sum, numeric(1L), USE.NAMES = FALSE),
      var = vapply(parts, var, numeric(1L), USE.NAMES = FALSE),
      observed = observed
    )
  } else {
    weight_parts <- split(w, group$index)
    list(
      size = vapply(weight_parts, sum, numeric(1L), USE.NAMES = FALSE),
      total = vapply(
        seq_len(group$count),
        function(g) sum(weight_parts[[g]] * parts[[g]]),
        numeric(1L)
      ),
      var = vapply(
        seq_len(group$count),
        function(g) .vc_group_var(parts[[g]], weight_parts[[g]]),
        numeric(1L)
      ),
      observed = observed
    )
  }
}

#' Weighted variance of one group, NA when it holds a single observation
#' @keywords internal
#' @noRd
.vc_group_var <- function(y, w) {
  if (length(y) < 2L) {
    return(NA_real_)
  }
  .wtdvar(y, w)
}

#' Fill in the variance of groups holding a single observation
#'
#' 0 on a frame or where the estimated group `size` is at most 1, the mean
#' of the other groups otherwise.
#' @keywords internal
#' @noRd
.vc_fill_singletons <- function(group_var, frame = FALSE, size = NULL) {
  alone <- is.na(group_var)
  single <- alone & (if (is.null(size)) FALSE else size <= 1 + 1e-8)
  fill <- alone & !single
  if (all(alone)) {
    warning(
      "all clusters are singletons. Within-cluster variance set to 0",
      call. = FALSE
    )
    group_var[] <- 0
    return(group_var)
  }
  if (any(fill)) {
    group_var[fill] <- if (frame) 0 else mean(group_var[!alone])
  }
  group_var[single] <- 0
  group_var
}

#' Sampling variance of an estimated group total under SRSWOR in the group
#'
#' The usual N^2 (1 - f) S^2 / n, with the group's population size
#' estimated by its summed weights. Zero when the weights are all 1,
#' because the group is then fully enumerated.
#' @keywords internal
#' @noRd
.vc_total_var <- function(observed, size, group_var, scope = size) {
  size^2 * pmax(1 - observed / scope, 0) * group_var / observed
}

#' The variable whose stage totals the components are built from
#'
#' Only the totals move. The spread inside each group and the unit relvariance
#' are those of `y`.
#' @keywords internal
#' @noRd
.vc_linearize <- function(y, w, center) {
  if (!center) {
    return(y)
  }
  y - if (is.null(w)) mean(y) else sum(w * y) / sum(w)
}

#' One variance component, as a relvariance and as a bare numerator
#'
#' The numerator lets `icc` and `var_ratio` be formed when the mean is zero and
#' each relvariance is infinite.
#' @keywords internal
#' @noRd
.vc_component <- function(num, den) {
  list(
    num = num,
    rel = if (den > 0) {
      num / den
    } else if (num > 0) {
      Inf
    } else {
      0
    }
  )
}

#' A between component floored at zero, with what the floor hid
#'
#' `spread` is the dispersion of the totals and `noise` the part of it that
#' subsampling inside them contributes, both on the scale of `num`. The
#' moment estimate is their difference, floored at zero.
#' @keywords internal
#' @noRd
.vc_floored <- function(spread, noise, den) {
  out <- .vc_component(max(spread - noise, 0), den)
  out$spread <- spread
  out$noise <- noise
  out$den <- den
  out
}

#' A relvariance that keeps the sign of a numerator, infinite at a zero mean
#' @keywords internal
#' @noRd
.vc_signed_rel <- function(num, den) {
  if (den > 0) {
    num / den
  } else if (num == 0) {
    0
  } else {
    sign(num) * Inf
  }
}

#' Whether a sample identifies a between component
#'
#' The between term is identified when the spread of the totals exceeds
#' their subsampling noise at the 5% level, read as an F ratio on `df1`
#' and `df2` degrees of freedom. `noise_share` above `threshold` fails that
#' test, and above 1 the estimate is floored at zero.
#' @keywords internal
#' @noRd
.vc_identification <- function(stage, component, df1, df2) {
  share <- if (component$spread > 0) {
    component$noise / component$spread
  } else if (component$noise > 0) {
    Inf
  } else {
    0
  }
  threshold <- if (df1 > 0) {
    1 / stats::qf(0.95, df1, if (df2 > 0) df2 else Inf)
  } else {
    NA_real_
  }
  data.frame(
    stage = stage,
    unfloored = .vc_signed_rel(
      component$spread - component$noise,
      component$den
    ),
    noise_share = share,
    threshold = threshold,
    identified = share == 0 || (!is.na(threshold) && share <= threshold),
    stringsAsFactors = FALSE
  )
}

#' Relvariance of the between-PSU term, SRS first stage
#'
#' The frame variance of the PSU totals relative to their mean.
#' @keywords internal
#' @noRd
.vc_between_srs <- function(psu_total, den, adjustment = 0) {
  n <- length(psu_total)
  .vc_floored(var(psu_total) * n^2, adjustment * n^2, den)
}

#' Relvariance of the between-PSU term, PPS first stage
#'
#' The with-replacement (Hansen-Hurwitz) dispersion of the inflated PSU
#' totals about the grand total, relative to its square.
#' @keywords internal
#' @noRd
.vc_between_pps <- function(psu_total, draw_prob, den, adjustment = 0) {
  grand_total <- sum(psu_total)
  spread <- sum(draw_prob * (psu_total / draw_prob - grand_total)^2)
  .vc_floored(spread, adjustment, den)
}

#' Relvariance of the between-PSU term from a PPS sample of the PSUs
#' @keywords internal
#' @noRd
.vc_between_hh <- function(psu_total, draw_prob, den, noise = 0) {
  m <- length(psu_total)
  z <- psu_total / draw_prob
  .vc_floored(m^2 * var(z), m^2 * mean(noise / draw_prob^2), den)
}

#' Element weights of a PPS sample, the within weight over the draw share
#' @keywords internal
#' @noRd
.vc_draw_weights <- function(w, draw_prob, index) {
  (w %||% 1) / draw_prob[index]
}

#' Relvariance contributed by the spread inside each group
#'
#' Aggregates group-level variances up to the estimator scale by weighting
#' each group by the square of its size and the inverse of its first-stage
#' draw probability.
#' @keywords internal
#' @noRd
.vc_within <- function(size, group_var, draw_prob, den) {
  .vc_component(sum(size^2 * group_var / draw_prob), den)
}

#' Unit relvariance and the denominator every component shares
#'
#' The square is set to zero when the total is negligible next to the
#' dispersion, so the relvariances are infinite on every platform.
#'
#' From a sample of PSUs (`psu_index` given) the unit relvariance, a ratio of
#' sample moments, is corrected to first order in the variance of the mean
#' `v`. The weighted variance gains `v`, and its ratio to `ybar^2` is divided
#' by `1 + 3 v / ybar^2 - 2 c / (ybar s2)`, with `c` the covariance of the
#' variance and the mean, both ultimate-cluster estimates scaled by `1 - f1`.
#' The other components keep the plain denominator `den`, and `icc` and
#' `var_ratio` are formed from numerators. `n / (n - f1)` estimates
#' `N / (N - 1)`, which makes a census (`f1 = 1`) give the frame formula.
#' @keywords internal
#' @noRd
.vc_unit_relvar <- function(y, w, psu_index = NULL, psu_fraction = 0) {
  center <- if (is.null(w)) mean(y) else sum(w * y) / sum(w)
  total_w <- if (is.null(w)) length(y) else sum(w)
  drift <- c(var = 0, cov = 0)
  spread <- if (!is.null(psu_index)) {
    wu <- w %||% rep(1, length(y))
    dev <- y - center
    s2 <- sum(wu * dev^2) / total_w
    t_mean <- vapply(split(wu * dev, psu_index), sum, numeric(1L))
    t_var <- vapply(split(wu * (dev^2 - s2), psu_index), sum, numeric(1L))
    scale <- (1 - psu_fraction) * length(t_mean) / total_w^2
    drift <- c(
      var = scale * var(t_mean),
      cov = scale * stats::cov(t_var, t_mean)
    )
    (s2 + drift[["var"]]) * length(y) / (length(y) - psu_fraction)
  } else if (is.null(w)) {
    var(y)
  } else {
    .wtdvar(y, w)
  }
  eps <- .vc_eps()
  scale <- max(abs(y))
  # A weighted variance bottoms out at rounding noise rather than at zero.
  if (spread <= (eps * scale)^2) {
    spread <- 0
  }
  bias <- 1
  den <- if (abs(center) <= eps * sqrt(spread)) {
    0
  } else {
    if (spread > 0) {
      bias <- 1 +
        3 * drift[["var"]] / center^2 -
        2 * drift[["cov"]] / (center * spread)
    }
    # A factor at or below zero lies outside the first-order expansion.
    if (!is.finite(bias) || bias <= 0) {
      bias <- 1
    }
    (center * total_w)^2
  }
  list(
    den = den,
    unit = .vc_component(spread * total_w^2, den * bias),
    moments = c(mean = center, var = spread / bias)
  )
}

#' Homogeneity and ratio parameter for one pair of components
#'
#' Both are formed from the numerators, so they stay defined at a mean of zero.
#' @keywords internal
#' @noRd
.vc_ratios <- function(first, second, unit) {
  pair <- first$num + second$num
  if (pair <= 0 || unit$num <= 0) {
    return(list(icc = 0, var_ratio = 1, degenerate = TRUE))
  }
  list(icc = first$num / pair, var_ratio = pair / unit$num, degenerate = FALSE)
}

#' Warn once when a component pair could not be identified
#' @keywords internal
#' @noRd
.vc_warn_degenerate <- function(degenerate) {
  if (any(degenerate)) {
    warning(
      "the outcome has no variance to split. 'icc' set to 0 by convention",
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Warn when the relvariances are undefined but the ratios are not
#'
#' Relvariance is variance over the square of the mean, so an outcome
#' centered on zero has none, however variable it is. That is a different
#' condition from a constant outcome and it leaves `icc` and `var_ratio`
#' perfectly well defined, since neither depends on the mean.
#' @keywords internal
#' @noRd
.vc_warn_zero_mean <- function(unit) {
  if (unit$num > 0 && !is.finite(unit$rel)) {
    warning(
      paste(
        "the outcome mean is approximately zero, so the relvariances",
        "'varb', 'varw' and 'unit_relvar' are infinite; 'icc' and",
        "'var_ratio' do not depend on the mean and are reported"
      ),
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Two-stage variance components
#'
#' Shared by the SRS and PPS first-stage paths, which differ only in how
#' the between-PSU dispersion of the PSU totals is measured and in the
#' first-stage draw probabilities used to scale the within-PSU term.
#' @keywords internal
#' @noRd
.varcomp_2stage <- function(
  y,
  psu_id,
  draw_prob,
  w,
  levels,
  center = FALSE,
  sample = !is.null(w),
  psu_fraction = 0
) {
  psu <- .vc_group(psu_id, levels)
  .check_min_psu(psu$count)
  hh <- sample && !is.null(draw_prob)
  w_unit <- if (hh) .vc_draw_weights(w, draw_prob, psu$index) else w
  summary <- .vc_summarise(.vc_linearize(y, w_unit, center), w, psu)
  summary$var <- .vc_fill_singletons(
    summary$var,
    frame = is.null(w),
    size = summary$size
  )

  correction <- 0
  if (!is.null(w)) {
    correction <- .vc_total_var(summary$observed, summary$size, summary$var)
  }

  relvar <- .vc_unit_relvar(y, w_unit, if (sample) psu$index, psu_fraction)
  unit <- relvar$unit

  if (hh) {
    between <- .vc_between_hh(
      summary$total,
      draw_prob,
      relvar$den,
      noise = if (is.null(w)) 0 else correction
    )
    scale <- draw_prob^2 / psu$count
  } else if (is.null(draw_prob)) {
    between <- .vc_between_srs(
      summary$total,
      relvar$den,
      adjustment = if (is.null(w)) 0 else mean(correction)
    )
    scale <- rep(1 / psu$count, psu$count)
  } else {
    between <- .vc_between_pps(
      summary$total,
      draw_prob,
      relvar$den,
      adjustment = if (is.null(w)) {
        0
      } else {
        sum(correction * (1 - draw_prob) / draw_prob)
      }
    )
    scale <- draw_prob
  }

  within <- .vc_within(summary$size, summary$var, scale, relvar$den)
  ratios <- .vc_ratios(between, within, unit)
  .vc_warn_degenerate(ratios$degenerate)
  .vc_warn_zero_mean(unit)

  out <- .new_svyplan_varcomp(
    varb = between$rel,
    varw = within$rel,
    icc = ratios$icc,
    var_ratio = ratios$var_ratio,
    unit_relvar = unit$rel,
    stages = 2L,
    estimator = if (center) "ratio" else "expansion"
  )
  if (!is.null(w)) {
    out$diagnostics <- .vc_identification(
      "psu",
      between,
      psu$count - 1L,
      sum(pmax(summary$observed - 1L, 0L))
    )
  }
  attr(out, "moments") <- relvar$moments
  out
}

#' 2-stage SRS variance components
#' @keywords internal
#' @noRd
.varcomp_2stage_srs <- function(
  y,
  psu_id,
  w = NULL,
  center = FALSE,
  sample = !is.null(w),
  psu_fraction = 0
) {
  .varcomp_2stage(
    y,
    psu_id,
    NULL,
    w,
    unique(psu_id),
    center,
    sample,
    psu_fraction
  )
}

#' 2-stage PPS variance components
#' @keywords internal
#' @noRd
.varcomp_2stage_pps <- function(
  y,
  psu_id,
  pp,
  w = NULL,
  center = FALSE,
  sample = !is.null(w),
  psu_fraction = 0
) {
  levels <- sort(unique(psu_id))
  # A lone PSU has prob 1, which the range check would report first and
  # hide the single-PSU condition the stratum hint keys on.
  .check_min_psu(length(levels))
  draw_prob <- .varcomp_map_pp(pp, y, psu_id, levels)
  .varcomp_2stage(y, psu_id, draw_prob, w, levels, center, sample, psu_fraction)
}

#' 3-stage PPS variance components
#'
#' With `psu_srs`, `varb` uses the divisor `A - 1`, which the correction `1 -
#' a/A` needs to be exact.
#' @keywords internal
#' @noRd
.varcomp_3stage_pps <- function(
  y,
  psu_id,
  ssu_id,
  pp,
  w = NULL,
  ssu_pp = NULL,
  psu_srs = FALSE,
  center = FALSE,
  w3 = NULL,
  sample = !is.null(w),
  psu_fraction = 0
) {
  psu_levels <- sort(unique(psu_id))
  psu <- .vc_group(psu_id, psu_levels)
  .check_min_psu(psu$count)
  draw_prob <- .varcomp_map_pp(pp, y, psu_id, psu_levels)

  # SSU labels need only be unique inside a PSU, so nest before grouping.
  nested <- factor(.collision_free_key(psu_id, ssu_id))
  ssu_levels <- unique(nested)
  ssu <- .vc_group(nested, ssu_levels)
  psu_of_ssu <- match(psu_id[match(ssu_levels, nested)], psu_levels)
  ssu_per_psu <- tabulate(psu_of_ssu, nbins = psu$count)

  hh <- sample && !psu_srs
  w_unit <- if (hh) .vc_draw_weights(w, draw_prob, psu$index) else w
  z <- .vc_linearize(y, w_unit, center)
  by_psu <- .vc_summarise(z, w, psu)
  by_ssu <- .vc_summarise(z, w, ssu)
  # The element-stage fraction n_ij / N_ij needs the stage-3 weight. The
  # summed within-PSU weight would read f2 * f3.
  scope <- if (is.null(w3)) {
    by_ssu$size
  } else {
    vapply(split(w3, ssu$index), sum, numeric(1L), USE.NAMES = FALSE)
  }
  ssu_count <- NULL
  if (!is.null(w3)) {
    w2_ssu <- vapply(
      split(w / w3, ssu$index),
      mean,
      numeric(1L),
      USE.NAMES = FALSE
    )
    ssu_count <- vapply(
      split(w2_ssu, psu_of_ssu),
      sum,
      numeric(1L),
      USE.NAMES = FALSE
    )
  }
  by_psu$var <- .vc_fill_singletons(
    by_psu$var,
    frame = is.null(w),
    size = by_psu$size
  )
  by_ssu$var <- .vc_fill_singletons(
    by_ssu$var,
    frame = is.null(w),
    size = scope
  )

  ## Weighted SSU totals spread as (M_i / m_i)^2, so a lone SSU's PSU takes
  ## the others' spread on the unit scale, rescaled by its own factor.
  ssu_scale <- if (is.null(ssu_count)) 1 else (ssu_count / ssu_per_psu)^2
  ssu_raw <- vapply(
    split(by_ssu$total, psu_of_ssu),
    var,
    numeric(1L),
    USE.NAMES = FALSE
  ) /
    ssu_scale
  ssu_total_var <- ssu_scale *
    .vc_fill_singletons(ssu_raw, frame = is.null(w), size = ssu_count)

  psu_adjustment <- 0
  psu_noise <- 0
  if (!is.null(w)) {
    ssu_noise <- .vc_total_var(by_ssu$observed, by_ssu$size, by_ssu$var, scope)
    grouped_noise <- split(ssu_noise, psu_of_ssu)
    ssu_spread <- ssu_total_var
    ssu_noise_mean <- vapply(
      grouped_noise,
      mean,
      numeric(1L),
      USE.NAMES = FALSE
    )
    ## A PSU with one drawn SSU takes its noise from where its spread came.
    ssu_noise_mean <- if (all(is.na(ssu_raw))) {
      0 * ssu_noise_mean
    } else {
      ssu_scale *
        .vc_fill_singletons(
          ifelse(is.na(ssu_raw), NA_real_, ssu_noise_mean / ssu_scale),
          size = ssu_count
        )
    }
    ssu_total_var <- pmax(ssu_total_var - ssu_noise_mean, 0)
    psu_noise <- vapply(grouped_noise, sum, numeric(1L), USE.NAMES = FALSE)
    # PSU totals carry SSU-stage noise, m_i (1 - m_i / M_i) times the spread of
    # the weighted SSU totals. M_i needs the stage-3 weight given apart.
    if (!is.null(w3)) {
      psu_noise <- psu_noise +
        ssu_per_psu *
          pmax(1 - ssu_per_psu / ssu_count, 0) *
          ssu_total_var
    }
    psu_adjustment <- sum(psu_noise * (1 - draw_prob) / draw_prob)
    # From the totals, since the pooled sample variance misweights the
    # between-SSU part when few SSUs are drawn.
    sq <- vapply(split(w * z^2, psu$index), sum, numeric(1L), USE.NAMES = FALSE)
    N_hat <- by_psu$size
    many <- N_hat > 1
    by_psu$var <- 0
    by_psu$var[many] <- pmax(
      (sq[many] - (by_psu$total[many]^2 - psu_noise[many]) / N_hat[many]) /
        (N_hat[many] - 1),
      0
    )
  }

  relvar <- .vc_unit_relvar(y, w_unit, if (sample) psu$index, psu_fraction)
  unit <- relvar$unit
  den <- relvar$den
  ## A within term sums over the frame's PSUs. From a sample of them it is
  ## estimated by the Hansen-Hurwitz mean, so each draw enters at q^2 / m.
  per_psu <- if (hh) draw_prob^2 / psu$count else draw_prob

  between_psu <- if (hh) {
    .vc_between_hh(by_psu$total, draw_prob, den, noise = psu_noise)
  } else if (psu_srs) {
    # The PPS adjustment at p = 1/A is (A - 1) times the summed noise, and
    # the SRS term subtracts its mean before scaling by A^2.
    .vc_between_srs(
      by_psu$total,
      den,
      adjustment = psu_adjustment / ((psu$count - 1) * psu$count)
    )
  } else {
    .vc_between_pps(by_psu$total, draw_prob, den, adjustment = psu_adjustment)
  }
  element_in_psu <- .vc_within(by_psu$size, by_psu$var, per_psu, den)
  if (is.null(ssu_pp)) {
    between_ssu <- if (is.null(w)) {
      .vc_within(ssu_per_psu, ssu_total_var, per_psu, den)
    } else {
      ssu_weight <- ssu_per_psu^2 / per_psu
      .vc_floored(
        sum(ssu_weight * ssu_spread),
        sum(ssu_weight * ssu_noise_mean),
        den
      )
    }
    element_in_ssu <- .vc_component(
      sum(
        ssu_per_psu[psu_of_ssu] *
          by_ssu$size^2 *
          by_ssu$var /
          per_psu[psu_of_ssu]
      ),
      den
    )
  } else {
    ssu_draw <- .varcomp_map_ssu_pp(ssu_pp, nested, ssu_levels, psu_of_ssu)
    inflated <- by_ssu$total / ssu_draw - by_psu$total[psu_of_ssu]
    between_ssu <- .vc_component(
      sum(ssu_draw * inflated^2 / draw_prob[psu_of_ssu]),
      den
    )
    element_in_ssu <- .vc_component(
      sum(by_ssu$size^2 * by_ssu$var / (ssu_draw * draw_prob[psu_of_ssu])),
      den
    )
  }

  psu_ratios <- .vc_ratios(between_psu, element_in_psu, unit)
  ssu_ratios <- .vc_ratios(between_ssu, element_in_ssu, unit)
  .vc_warn_degenerate(c(psu_ratios$degenerate, ssu_ratios$degenerate))
  .vc_warn_zero_mean(unit)

  out <- .new_svyplan_varcomp(
    varb = between_psu$rel,
    varw = c(varw_1 = between_ssu$rel, varw_2 = element_in_ssu$rel),
    icc = c(icc_1 = psu_ratios$icc, icc_2 = ssu_ratios$icc),
    var_ratio = c(
      var_ratio_1 = psu_ratios$var_ratio,
      var_ratio_2 = ssu_ratios$var_ratio
    ),
    unit_relvar = unit$rel,
    stages = 3L,
    estimator = if (center) "ratio" else "expansion"
  )
  if (!is.null(w)) {
    ssu_df <- sum(pmax(ssu_per_psu - 1L, 0L))
    element_df <- sum(pmax(by_ssu$observed - 1L, 0L))
    ## The PSU totals carry the SSU-stage noise only when the stage-3 weight
    ## is given apart, and that noise then has the SSU degrees of freedom.
    psu_df <- if (!is.null(w3) && any(ssu_per_psu < ssu_count)) {
      ssu_df
    } else {
      element_df
    }
    out$diagnostics <- rbind(
      .vc_identification("psu", between_psu, psu$count - 1L, psu_df),
      .vc_identification("ssu", between_ssu, ssu_df, element_df)
    )
  }
  attr(out, "moments") <- relvar$moments
  out
}

#' Map and validate stage-s (s >= 2) draw probabilities within each parent
#' @keywords internal
#' @noRd
.varcomp_map_stage_pp <- function(
  stage_pp,
  nested,
  stage_levels,
  parent_of,
  stage_idx
) {
  if (
    !is.numeric(stage_pp) ||
      anyNA(stage_pp) ||
      any(!is.finite(stage_pp)) ||
      any(stage_pp <= 0) ||
      any(stage_pp > 1)
  ) {
    stop(
      sprintf("stage-%d 'prob' values must lie in (0, 1]", stage_idx),
      call. = FALSE
    )
  }
  if (length(stage_pp) != length(nested)) {
    stop(
      sprintf("stage-%d 'prob' must have one value per observation", stage_idx),
      call. = FALSE
    )
  }
  grouped <- split(stage_pp, match(nested, stage_levels))
  if (any(vapply(grouped, function(v) max(v) - min(v), numeric(1L)) > 1e-12)) {
    stop(
      sprintf(
        "stage-%d 'prob' must be constant within each stage-%d unit",
        stage_idx,
        stage_idx
      ),
      call. = FALSE
    )
  }
  draw <- vapply(grouped, `[`, numeric(1L), 1L, USE.NAMES = FALSE)
  sums <- vapply(split(draw, parent_of), sum, numeric(1L))
  if (any(abs(sums - 1) >= 1e-3)) {
    stop(
      sprintf(
        "stage-%d 'prob' values must sum to 1 within each stage-%d parent",
        stage_idx,
        stage_idx - 1L
      ),
      call. = FALSE
    )
  }
  draw
}

#' Recursive frame-level variance components for arbitrary S >= 2 stages
#'
#' Generalizes the 2- and 3-stage SRS/PPS decompositions to any stage depth S:
#' at each stage s = 1..(S - 1), computes the between-stage-s relvariance B_s
#' (within stage-(s - 1) parents) and the element-within-stage-s relvariance
#' E_s, yielding delta_s = B_s / (B_s + E_s) and k_s = (B_s + E_s) / V.
#' @keywords internal
#' @noRd
.varcomp_multistage_frame <- function(y, stage_id, prob, center = FALSE) {
  n_b <- length(stage_id)
  stages <- n_b + 1L
  z <- .vc_linearize(y, NULL, center)
  relvar <- .vc_unit_relvar(y, NULL)
  unit <- relvar$unit
  den <- relvar$den

  B_list <- vector("list", n_b)
  E_list <- vector("list", n_b)
  icc_vec <- numeric(n_b)
  vr_vec <- numeric(n_b)
  degen <- logical(n_b)

  nest_prev <- NULL
  lev_prev <- NULL
  count_prev <- 1L
  parent_P <- 1
  parent_total <- sum(z)

  for (s in seq_len(n_b)) {
    nest_s <- if (s == 1L) {
      stage_id[[1L]]
    } else {
      factor(.collision_free_key(nest_prev, stage_id[[s]]))
    }
    lev_s <- if (s == 1L) sort(unique(nest_s)) else unique(nest_s)
    grp_s <- .vc_group(nest_s, lev_s)
    if (s == 1L) {
      .check_min_psu(grp_s$count)
    }

    parent_of_s <- if (s == 1L) {
      rep(1L, grp_s$count)
    } else {
      match(nest_prev[match(lev_s, nest_s)], lev_prev)
    }
    children_per_parent <- tabulate(parent_of_s, nbins = count_prev)
    sum_s <- .vc_summarise(z, NULL, grp_s)
    sum_s$var <- .vc_fill_singletons(sum_s$var, frame = TRUE)

    if (is.null(prob[[s]])) {
      p_s <- 1 / children_per_parent[parent_of_s]
      P_s <- parent_P[parent_of_s] * p_s
      B_s <- if (s == 1L) {
        .vc_between_srs(sum_s$total, den)
      } else {
        child_var <- .vc_fill_singletons(
          vapply(
            split(sum_s$total, parent_of_s),
            var,
            numeric(1L),
            USE.NAMES = FALSE
          ),
          frame = TRUE
        )
        .vc_within(children_per_parent, child_var, parent_P, den)
      }
    } else {
      p_s <- if (s == 1L) {
        .varcomp_map_pp(prob[[1L]], y, stage_id[[1L]], lev_s)
      } else {
        .varcomp_map_stage_pp(prob[[s]], nest_s, lev_s, parent_of_s, s)
      }
      P_s <- parent_P[parent_of_s] * p_s
      B_s <- if (s == 1L) {
        .vc_between_pps(sum_s$total, p_s, den)
      } else {
        inflated <- sum_s$total / p_s - parent_total[parent_of_s]
        .vc_component(sum(p_s * inflated^2 / parent_P[parent_of_s]), den)
      }
    }

    E_s <- .vc_within(sum_s$size, sum_s$var, P_s, den)
    rat_s <- .vc_ratios(B_s, E_s, unit)

    B_list[[s]] <- B_s
    E_list[[s]] <- E_s
    icc_vec[s] <- rat_s$icc
    vr_vec[s] <- rat_s$var_ratio
    degen[s] <- rat_s$degenerate

    nest_prev <- nest_s
    lev_prev <- lev_s
    count_prev <- grp_s$count
    parent_P <- P_s
    parent_total <- sum_s$total
  }

  .vc_warn_degenerate(degen)
  .vc_warn_zero_mean(unit)

  names(icc_vec) <- paste0("icc_", seq_len(n_b))
  names(vr_vec) <- paste0("var_ratio_", seq_len(n_b))
  varw_vec <- c(
    vapply(B_list[-1L], `[[`, numeric(1L), "rel"),
    E_list[[n_b]]$rel
  )
  names(varw_vec) <- paste0("varw_", seq_len(n_b))

  out <- .new_svyplan_varcomp(
    varb = B_list[[1L]]$rel,
    varw = varw_vec,
    icc = icc_vec,
    var_ratio = vr_vec,
    unit_relvar = unit$rel,
    stages = stages,
    estimator = if (center) "ratio" else "expansion"
  )
  attr(out, "moments") <- relvar$moments
  out
}
