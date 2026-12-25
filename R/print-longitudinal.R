## Console display of rotations, overlaps, panels and schedules

#' The life rows of a rotation, shared by the rotation and its overlap
#' @keywords internal
#' @noRd
.rotation_rows <- function(rot) {
  list(
    life = sprintf("%s periods", .fmt_count_n(attr(rot, "life", exact = TRUE))),
    `in sample` = sprintf(
      "%s each period",
      .fmt_count_n(attr(rot, "in_sample", exact = TRUE))
    ),
    rotation = .fmt_rotation(as.double(rot))
  )
}

#' Display lines of a rotation pattern
#' @keywords internal
#' @noRd
.lines_rotation <- function(x) {
  c("Rotation pattern (planning)", .block_lines(.rotation_rows(x)))
}

#' Display lines of a rotation or respondent overlap
#' @keywords internal
#' @noRd
.lines_overlap <- function(x) {
  respondent <- identical(.overlap_basis(x), "respondent")
  visits <- attr(x, "visits", exact = TRUE)
  rows <- c(
    .rotation_rows(.overlap_rotation(x)),
    list(
      respondents = if (respondent) {
        sprintf(
          "%s per entrant in sample each period",
          .fmt_sig(.overlap_in_sample(x))
        )
      },
      visits = if (!is.null(visits) && !is.na(visits)) {
        sprintf(
          "%s per unit over a window of %d periods",
          .fmt_sig(visits),
          attr(x, "window", exact = TRUE)
        )
      }
    )
  )
  tab <- as.data.frame(x)[c("lag", "shared", "overlap")]
  tab$lag <- format(tab$lag, trim = TRUE)
  tab$shared <- .fmt_sig(tab$shared)
  tab$overlap <- .fmt_sig(tab$overlap)
  c(
    if (respondent) {
      "Respondent overlap (planning, permanent attrition)"
    } else {
      "Rotation overlap (planning)"
    },
    .block_lines(rows),
    .joint_table("Overlap by lag", tab, 16L, "as.data.frame()")
  )
}

#' The title of a panel, a recruitment when solved, else a precision
#' @keywords internal
#' @noRd
.panel_title <- function(x, lead = "") {
  sprintf(
    "%s%s (%s, %d-wave life)",
    if (is.null(x$solved)) "Panel precision" else "Panel recruitment",
    lead,
    x$design,
    nrow(x$waves)
  )
}

#' The release of a panel: units issued, or entrants per period
#' @keywords internal
#' @noRd
.panel_release_row <- function(x) {
  shown <- .panel_shown(x)
  count <- if (isTRUE(shown$whole)) {
    .fmt_count_n(shown$recruit)
  } else {
    .fmt_sig(shown$recruit, if (is.na(shown$whole)) 7L else 4L)
  }
  note <- .solution_note(x$params)
  if (!is.null(note)) {
    count <- sprintf("%s (%s)", count, note)
  }
  if (identical(x$design, "fixed")) {
    list(issued = count)
  } else {
    list(entrants = paste(count, "per period"))
  }
}

#' Expected respondents, where they are counted and any shortfall
#' @keywords internal
#' @noRd
.panel_yield_row <- function(x) {
  shown <- .panel_shown(x)
  short <- shown$head < x$n_target * (1 - 1e-9)
  have <- round(shown$head)
  need <- .whole_count(x$n_target)
  if (short && have >= need) {
    d <- 1L
    while (d < 6L && round(shown$head, d) >= round(x$n_target, d)) {
      d <- d + 1L
    }
    have <- format(round(shown$head, d), nsmall = d)
    need <- format(round(x$n_target, d), nsmall = d)
  } else {
    have <- .fmt_count_n(have)
    need <- .fmt_count_n(need)
  }
  epu <- x$target$params[["eligible_per_unit"]] %||% 1
  list(
    `expected respondents` = c(
      paste0(
        have,
        if (!isTRUE(all.equal(epu, 1))) {
          sprintf(" (%s eligible)", .fmt_count_n(round(shown$head * epu)))
        },
        if (identical(x$design, "fixed")) {
          sprintf(" at wave %d", x$target_wave)
        } else {
          sprintf(" pooled over %d cohorts", x$n_cohorts)
        }
      ),
      if (short) sprintf("short of the %s the target needs", need)
    )
  )
}

#' The row saying why a panel shows the continuous requirement
#' @keywords internal
#' @noRd
.panel_whole_row <- function(x) {
  if (!isFALSE(.panel_shown(x)$whole)) {
    return(NULL)
  }
  whole <- .whole_count(.panel_recruit(.solution_view(x, "continuous")))
  fixed <- identical(x$design, "fixed")
  held <- if (fixed) whole else whole * length(x$rotation)
  list(
    `whole units` = c(
      sprintf(
        "%s %s hold %s",
        .fmt_count_n(whole),
        if (fixed) "issued" else "per period",
        .fmt_count_n(held)
      ),
      sprintf(
        "above N = %s, so these are continuous",
        .fmt_count_n(x$target$params$N)
      )
    )
  )
}

#' Precision rows of a panel, the targeted measure beside its target
#' @keywords internal
#' @noRd
.panel_precision_rows <- function(x) {
  op <- .panel_operational(x)
  tp <- x$target$params
  rows <- .precision_rows(op, tp$alpha)
  for (m in c("moe", "cv", "rmoe")) {
    target <- tp[[m]]
    if (!is.null(target) && !is.null(rows[[m]]) && !is.na(op[[m]])) {
      shown <- .fmt_versus(op[[m]], target)
      rows[[m]] <- sprintf(
        "%s%s (target %s)",
        shown,
        if (m %in% c("moe", "rmoe")) {
          paste0(" ", .fmt_level(tp$alpha %||% 0.05))
        } else {
          ""
        },
        .fmt_input(target)
      )
    }
  }
  rows
}

#' The assurance row of a panel, only when one was asked for
#' @keywords internal
#' @noRd
.panel_assurance_row <- function(x) {
  if (is.null(x$n_assured)) {
    return(NULL)
  }
  list(
    assurance = c(
      sprintf(
        "%s: %s %s",
        .fmt_input(x$params$assurance),
        .fmt_count_n(.whole_count(x$n_assured)),
        if (identical(x$design, "fixed")) "issued" else "entrants per period"
      ),
      if (isFALSE(x$assured_feasible)) {
        sprintf("beyond the population of %s", .fmt_count_n(x$target$params$N))
      }
    )
  )
}

#' The inputs a panel rests on, as `arg = value` pairs
#' @keywords internal
#' @noRd
.panel_assumptions <- function(x) {
  p <- x$params
  c(
    paste("estimand =", x$type),
    if (!is.null(x$method)) paste("method =", x$method),
    sprintf("resp_rate = %s", .fmt_input(p$resp_rate)),
    if (!is.null(p[["eligibility_rate"]])) {
      sprintf("eligibility_rate = %s", .fmt_input(p[["eligibility_rate"]]))
    }
  )
}

#' The life of a rotating panel whose rotation has a gap
#' @keywords internal
#' @noRd
.panel_life_row <- function(x) {
  w <- as.double(x$rotation)
  if (length(w) == 0L || all(w > 0)) {
    return(NULL)
  }
  list(life = sprintf("%d periods (%s)", length(w), .fmt_rotation(w)))
}

#' A numeric panel table as display columns
#' @keywords internal
#' @noRd
.panel_display_columns <- function(d) {
  counts <- c("n_resp", "entrants", "in_sample", "cases")
  for (nm in names(d)) {
    v <- d[[nm]]
    d[[nm]] <- if (nm %in% counts) {
      format(round(v), trim = TRUE)
    } else if (identical(nm, "retention")) {
      ifelse(is.na(v), "", .fmt_input(v))
    } else if (identical(nm, "equilibrium")) {
      ifelse(v, "yes", "")
    } else if (
      is.numeric(v) && !identical(nm, "wave") && !identical(nm, "period")
    ) {
      ifelse(is.na(v), "", .fmt_sig(v))
    } else {
      as.character(v)
    }
  }
  names(d)[names(d) == "in_sample"] <- "in sample"
  d
}

#' Display lines of a panel recruitment or its precision
#' @keywords internal
#' @noRd
.lines_panel <- function(x) {
  rows <- c(
    .panel_life_row(x),
    .panel_release_row(x),
    .panel_yield_row(x),
    .panel_whole_row(x),
    .panel_precision_rows(x),
    .panel_assurance_row(x),
    list(assumptions = .panel_assumptions(x))
  )
  c(
    .panel_title(x),
    .block_lines(rows),
    .split_table(
      if (identical(x$design, "fixed")) {
        "Waves of the life"
      } else {
        "Waves alive at one period"
      },
      .panel_display_columns(.panel_waves_table(x, brief = TRUE)),
      "wave",
      20L,
      "$waves"
    )
  )
}

#' Display lines of the summary of a panel
#' @keywords internal
#' @noRd
.lines_summary_panel <- function(x) {
  plan <- x$plan
  rotating <- identical(plan$design, "rotating")
  shown <- .panel_shown(plan)
  k <- nrow(plan$waves)
  life <- length(plan$rotation)
  ret <- plan$params$retention
  share <- plan$waves$loss_share[1L]
  conflict <- .panel_rate_conflict(
    .panel_target_rate(plan$target$params),
    plan$params$resp_rate * (plan$params[["eligibility_rate"]] %||% 1)
  )
  rows <- c(
    .panel_life_row(plan),
    .panel_release_row(plan),
    .panel_yield_row(plan),
    list(
      `units in sample` = if (rotating) {
        sprintf(
          "%s across %d live cohorts",
          .fmt_count_n(round(shown$in_sample)),
          plan$n_cohorts
        )
      },
      held = if (rotating && life > plan$n_cohorts) {
        sprintf(
          "%s across %d cohorts, %d of them out of sample",
          .fmt_count_n(round(shown$recruit * life)),
          life,
          life - plan$n_cohorts
        )
      },
      `complete histories` = if (rotating) {
        sprintf(
          "%s per period, the cohort at wave %d with all %d responses",
          .fmt_count_n(round(shown$wave[[k]])),
          k,
          k
        )
      }
    ),
    .panel_whole_row(plan),
    .panel_precision_rows(plan),
    .panel_assurance_row(plan),
    list(
      retention = if (length(unique(signif(ret, 10))) == 1L) {
        .fmt_input(ret[1L])
      } else {
        sprintf("%s to %s", .fmt_input(min(ret)), .fmt_input(max(ret)))
      },
      `loss at wave 1` = if (is.na(share)) {
        "no loss over the life"
      } else {
        sprintf("%.0f%% of the loss over the life", 100 * share)
      },
      target = if (!is.null(conflict)) {
        sprintf(
          "%s removed, requirement %s responding",
          .panel_target_rate_label(plan$target$params, lead = "response"),
          .fmt_count_n(round(plan$n_target))
        )
      },
      assumptions = .panel_assumptions(plan)
    )
  )
  c(
    .panel_title(plan, " summary"),
    .block_lines(rows),
    .split_table(
      if (rotating) "Waves alive at one period" else "Waves of the life",
      .panel_display_columns(x$waves),
      "wave",
      20L,
      "summary()$waves"
    ),
    if (!is.null(x$periods)) {
      .split_table(
        sprintf("By period, %s start", plan$start),
        .panel_display_columns(x$periods),
        "period",
        20L,
        "summary()$periods"
      )
    }
  )
}

#' The issue profile as the runs it is made of
#'
#' A run of zeros is a period with no new cohort, not a gap in the schedule.
#' @keywords internal
#' @noRd
.schedule_issue_pieces <- function(x) {
  v <- as.vector(tapply(x$issue$integer_issue, x$issue$period, sum))
  psu <- if (is.na(x$take)) "" else " PSUs"
  closed <- if (x$retain_psus) "no new PSUs from" else "no new cohort from"
  parts <- sprintf("%s%s at start-up", format(v[[1L]]), psu)
  if (length(v) > 1L) {
    runs <- rle(v[-1L])
    at <- 2L
    for (j in seq_along(runs$lengths)) {
      lo <- at
      hi <- at + runs$lengths[[j]] - 1L
      at <- hi + 1L
      parts <- c(
        parts,
        if (runs$values[[j]] == 0) {
          sprintf("%s period %d", closed, lo)
        } else {
          sprintf(
            "%s%s per period (%s)",
            format(runs$values[[j]]),
            psu,
            if (lo == hi) {
              sprintf("period %d", lo)
            } else {
              sprintf("periods %d to %d", lo, hi)
            }
          )
        }
      )
    }
  }
  parts
}

#' The rows a schedule print and its summary share
#' @keywords internal
#' @noRd
.schedule_block_rows <- function(x) {
  list(
    life = sprintf("%d periods", x$life_length),
    `in sample` = sprintf("%s each period", format(sum(x$life_spec))),
    rotation = if (!all(x$life_spec > 0)) .fmt_rotation(x$life_spec),
    horizon = sprintf("%d periods", x$horizon),
    equilibrium = if (is.na(x$equilibrium_from)) {
      "not reached in the window"
    } else {
      sprintf("from period %d", x$equilibrium_from)
    },
    subrounds = if (x$subrounds > 1L) sprintf("%d per period", x$subrounds),
    take = if (!is.na(x$take)) {
      sprintf("%s units per PSU per cohort", format(x$take))
    },
    PSUs = if (x$retain_psus) {
      "retained through the horizon, a new cohort at each return"
    },
    rounding = sprintf(
      "%s at %s level",
      x$rounding$rule,
      gsub("_", " ", x$rounding$level, fixed = TRUE)
    )
  )
}

#' The tail commitments row of a schedule
#' @keywords internal
#' @noRd
.schedule_tail_row <- function(x) {
  n <- nrow(x$tail_commitments)
  list(
    `tail commitments` = if (n == 0L) {
      "none"
    } else {
      sprintf("%d panel-interviews after period %d", n, x$horizon)
    }
  )
}

#' Display lines of a longitudinal design schedule
#' @keywords internal
#' @noRd
.lines_schedule <- function(x) {
  c(
    sprintf(
      "Longitudinal design schedule (%s start, %s)",
      x$start,
      x$horizon_policy
    ),
    .block_lines(c(
      .schedule_block_rows(x),
      list(issue = .schedule_issue_pieces(x)),
      .schedule_tail_row(x)
    ))
  )
}

#' A continuous issue at two decimals, a whole one without
#' @keywords internal
#' @noRd
.fmt_planned <- function(v) {
  format(round(v, 2), trim = TRUE, scientific = FALSE)
}

#' Display lines of the summary of a longitudinal design schedule
#' @keywords internal
#' @noRd
.lines_summary_schedule <- function(x) {
  s <- x$schedule
  entrants <- s$selections$panel_issue[[1L]] *
    .schedule_unit(s$take) *
    s$subrounds
  rows <- c(
    .schedule_block_rows(s),
    list(
      entrants = sprintf(
        "%s per period%s (plan %s, %+.1f%%)",
        format(entrants),
        if (identical(s$entrant_basis, "assured")) ", assured count" else "",
        format(signif(s$n_entrants, 4)),
        100 * (entrants / s$n_entrants - 1)
      ),
      `units in sample` = sprintf(
        "%s across %d cohorts",
        format(entrants * s$n_cohorts),
        s$n_cohorts
      ),
      held = if (s$life_length > s$n_cohorts) {
        sprintf(
          "%s across %d cohorts, %d of them out of sample",
          format(entrants * s$life_length),
          s$life_length,
          s$life_length - s$n_cohorts
        )
      },
      refreshment = s$refreshment
    ),
    .schedule_tail_row(s)
  )
  issue <- x$issue
  profile <- data.frame(period = format(issue$period, trim = TRUE))
  if (s$subrounds > 1L) {
    profile$sub <- format(issue$subround, trim = TRUE)
  }
  profile$selection <- ifelse(is.na(issue$selection), "", issue$selection)
  profile$continuous <- .fmt_planned(issue$continuous_issue)
  profile$issue <- format(issue$integer_issue, trim = TRUE)
  profile$cohort <- format(issue$cohort_issue, trim = TRUE)
  profile$equil <- ifelse(issue$equilibrium, "yes", "")
  sel <- .fmt_schedule_selections(x$selections)
  selections <- data.frame(
    selection = sel$selection,
    entry = format(sel$entry_period, trim = TRUE),
    role = sel$frame_role,
    continuous = .fmt_planned(sel$continuous_issue),
    issue = format(sel$integer_issue, trim = TRUE),
    panels = format(sel$panels, trim = TRUE),
    `per panel` = format(sel$panel_issue, trim = TRUE),
    check.names = FALSE
  )
  if (!is.null(sel$frame_vintage)) {
    selections$vintage <- ifelse(
      is.na(sel$frame_vintage),
      "",
      as.character(sel$frame_vintage)
    )
  }
  if (!is.null(sel$status)) {
    selections$status <- sel$status
  }
  ov <- as.data.frame(x$overlap)[c("lag", "shared", "overlap")]
  ov[] <- lapply(ov, function(v) .fmt_sig(v))
  c(
    sprintf(
      "Design schedule summary (%s start, %s)",
      s$start,
      s$horizon_policy
    ),
    .block_lines(rows),
    .split_table(
      "Issue profile",
      profile,
      intersect(c("period", "sub"), names(profile)),
      20L,
      "summary()$issue"
    ),
    .split_table(
      "Selections",
      selections,
      "selection",
      20L,
      "summary()$selections"
    ),
    .joint_table("Overlap the rotation produces", ov, 16L, "summary()$overlap")
  )
}
