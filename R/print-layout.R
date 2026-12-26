## Shared layout of the console displays

#' A titled block after a blank line, or nothing when no row applies
#' @keywords internal
#' @noRd
.titled_block <- function(title, rows) {
  lines <- .block_lines(rows)
  if (length(lines) == 0L) character(0) else c("", title, lines)
}

#' Aligned label-value block
#'
#' `rows` is a named list. Each element is one value, or a character vector
#' of pieces joined by ", " and wrapped between pieces under the value
#' column at `width`. `NULL` elements are dropped, so a row that does not
#' apply is left out by the caller passing `NULL`. When fewer than 20
#' columns remain for the values, each value goes under its label,
#' indented 4.
#' @keywords internal
#' @noRd
.block_lines <- function(rows, width = getOption("width", 80L), indent = 2L) {
  rows <- rows[!vapply(rows, is.null, logical(1L))]
  if (length(rows) == 0L) {
    return(character(0))
  }
  labels <- names(rows)
  pad <- max(nchar(labels, type = "width"))
  out <- character(0)
  for (i in seq_along(rows)) {
    lead <- paste0(
      strrep(" ", indent),
      labels[i],
      strrep(" ", pad - nchar(labels[i], type = "width") + 2L)
    )
    room <- width - nchar(lead, type = "width")
    if (room < 20L) {
      hang <- strrep(" ", indent + 4L)
      lines <- .wrap_pieces(
        .summary_label(rows[[i]]),
        max(width - indent - 4L, 20L)
      )
      out <- c(out, paste0(strrep(" ", indent), labels[i]), paste0(hang, lines))
      next
    }
    lines <- .wrap_pieces(.summary_label(rows[[i]]), room)
    out <- c(
      out,
      paste0(lead, lines[1L]),
      if (length(lines) > 1L) paste0(strrep(" ", nchar(lead)), lines[-1L])
    )
  }
  out
}

#' Join pieces with ", " and break between pieces to fit `room`
#'
#' A piece longer than `room` breaks between words.
#' @keywords internal
#' @noRd
.wrap_pieces <- function(pieces, room) {
  if (length(pieces) == 1L) {
    if (nchar(pieces, type = "width") <= room) {
      return(pieces)
    }
    return(strwrap(pieces, width = room))
  }
  lines <- character(0)
  current <- ""
  for (j in seq_along(pieces)) {
    piece <- if (j < length(pieces)) paste0(pieces[j], ",") else pieces[j]
    joined <- if (current == "") piece else paste(current, piece)
    if (nchar(joined, type = "width") <= room) {
      current <- joined
      next
    }
    if (current != "") {
      lines <- c(lines, current)
    }
    parts <- strwrap(piece, width = room)
    lines <- c(lines, parts[-length(parts)])
    current <- parts[length(parts)]
  }
  c(lines, current)
}

#' An assessed total: a whole count, or seven significant digits
#' @keywords internal
#' @noRd
.fmt_assessed_n <- function(n) {
  if (n == floor(n)) .fmt_count_n(n) else .fmt_sig(n, 7L)
}

#' The heading of the block an allocation summary computed its precision on
#' @keywords internal
#' @noRd
.basis_heading <- function(basis) {
  paste0(toupper(substr(basis, 1L, 1L)), substring(basis, 2L))
}

#' Whether every cell of a column reads as a number
#' @keywords internal
#' @noRd
.is_figure <- function(v) {
  v <- v[!is.na(v) & !v %in% c("NA", "Inf", "-Inf")]
  all(grepl("^-?[0-9.]*(e[-+]?[0-9]+)?%?$", v))
}

#' A label over `size` columns as its start, "..." and its end
#' @keywords internal
#' @noRd
.middle_cut <- function(v, size = 24L, head = 12L, tail = 9L) {
  long <- !is.na(v) & nchar(v) > size
  v[long] <- paste0(
    substr(v[long], 1L, head),
    "...",
    substring(v[long], nchar(v[long]) - tail + 1L)
  )
  v
}

#' Shorten long text cells of a table that would pass `width`
#'
#' Text columns are shortened in the middle to 24 columns. A column whose
#' shortened labels would no longer tell its rows apart is left whole.
#' @keywords internal
#' @noRd
.fit_labels <- function(df, width = max(60L, getOption("width", 80L))) {
  cells <- lapply(df, .summary_label)
  used <- vapply(
    names(cells),
    function(nm) max(nchar(c(nm, cells[[nm]]), type = "width"), na.rm = TRUE),
    numeric(1L)
  )
  if (sum(used) + 2 * (length(used) - 1L) <= width) {
    return(df)
  }
  for (nm in names(df)) {
    v <- cells[[nm]]
    if (.is_figure(v)) {
      next
    }
    cut <- .middle_cut(v)
    if (length(unique(cut)) == length(unique(v))) {
      df[[nm]] <- cut
    }
  }
  df
}

#' Row-nameless table, text flush left and figures flush right
#'
#' Every column is character, formatted by the caller. A column whose
#' entries all read as numbers is aligned right.
#' @keywords internal
#' @noRd
.table_lines <- function(df) {
  cols <- lapply(names(df), function(nm) {
    v <- .summary_label(df[[nm]])
    v[is.na(v)] <- ""
    figure <- .is_figure(v)
    cells <- c(nm, v)
    pad <- max(nchar(cells, type = "width")) - nchar(cells, type = "width")
    if (figure) {
      paste0(strrep(" ", pad), cells)
    } else {
      paste0(cells, strrep(" ", pad))
    }
  })
  sub(" +$", "", do.call(paste, c(cols, sep = "  ")))
}

#' A value as the user gave it, with up to six significant digits
#' @keywords internal
#' @noRd
.fmt_input <- function(v) {
  .off_bounds(v, trimws(formatC(v, digits = 6L, format = "fg")))
}

#' Keep a value inside (0, 1) from printing as 0 or 1
#'
#' A formatted value that reads as a bound takes the fewest digits, up to
#' 17, that tell it from the bound.
#' @keywords internal
#' @noRd
.off_bounds <- function(v, out) {
  edge <- !is.na(v) &
    v > 0 &
    v < 1 &
    suppressWarnings(as.numeric(out)) %in% c(0, 1)
  out[edge] <- vapply(
    v[edge],
    function(x) {
      for (d in 7:17) {
        s <- trimws(formatC(x, digits = d, format = "fg"))
        if (!as.numeric(s) %in% c(0, 1)) {
          return(s)
        }
      }
      sprintf("%.17g", x)
    },
    character(1L)
  )
  out
}

#' A derived value with four significant digits, never in scientific form
#' @keywords internal
#' @noRd
.fmt_sig <- function(v, digits = 4L) {
  out <- trimws(formatC(signif(v, digits), digits = digits, format = "fg"))
  out[is.na(v)] <- "NA"
  out
}

#' An achieved value printed beside its target
#'
#' At least as many significant digits as the target shows, and at least 4.
#' More digits, up to 7, are added while the value would print as the
#' target without being equal to it, so a value just short of the target
#' never reads as equal.
#' @keywords internal
#' @noRd
.fmt_versus <- function(value, target) {
  if (!is.finite(value) || !is.finite(target)) {
    return(.fmt_sig(value))
  }
  digits <- max(4L, .sig_digits(.fmt_input(target)))
  while (digits < 7L && value != target && signif(value, digits) == target) {
    digits <- digits + 1L
  }
  .fmt_sig(value, digits)
}

#' Significant digits a printed number shows
#' @keywords internal
#' @noRd
.sig_digits <- function(shown) {
  d <- sub("^0+", "", gsub("[^0-9]", "", shown))
  if (!grepl(".", shown, fixed = TRUE)) {
    d <- sub("0+$", "", d)
  }
  max(nchar(d), 1L)
}

#' A confidence level written beside a margin
#' @keywords internal
#' @noRd
.fmt_level <- function(alpha) {
  sprintf("at %s%%", format(100 * (1 - alpha)))
}

#' Add the domain columns to a per-stratum table whose stratum names repeat
#'
#' A name is unique within its domain only, so the domain columns come first.
#' @keywords internal
#' @noRd
.add_domain_keys <- function(tab, x) {
  cols <- setdiff(x$params$domain_cols, names(tab))
  if (length(cols) == 0L || anyDuplicated(tab$stratum) == 0L) {
    return(tab)
  }
  keys <- as.data.frame(x$params$frame)[cols]
  rownames(keys) <- NULL
  cbind(keys, tab)
}

#' The columns that identify a stratum, up to `stratum`, as text
#' @keywords internal
#' @noRd
.stratum_keys <- function(tab) {
  keys <- tab[seq_len(match("stratum", names(tab)))]
  keys[] <- lapply(keys, as.character)
  keys
}

#' The sizes by stratum in the print of an allocation
#' @keywords internal
#' @noRd
.strata_table <- function(detail) {
  out <- .stratum_keys(detail)
  takes <- grep("^[.]take_[0-9]+$", names(detail), value = TRUE)
  for (nm in intersect(c("N", ".n_1", takes, ".n"), names(detail))) {
    out[[sub("^[.]", "", nm)]] <- vapply(detail[[nm]], .fmt_count_n, "")
  }
  .joint_table("Strata", out, 12L, "as.data.frame()")
}

#' One label per stratum, the identifying columns joined with a slash
#' @keywords internal
#' @noRd
.stratum_labels <- function(tab) {
  do.call(paste, c(unname(as.list(.stratum_keys(tab))), sep = "/"))
}

#' Rows of the stage decisions of a multi-stage allocation summary
#' @keywords internal
#' @noRd
.stage_rows <- function(a) {
  cols <- grep(
    "^(N_[0-9]+|n_1(_continuous|_integer|_supplied)?|take_[0-9]+(_continuous|_integer)?)$",
    names(a),
    value = TRUE
  )
  if (length(cols) == 0L) {
    return(NULL)
  }
  out <- .stratum_keys(a)
  for (nm in cols) {
    label <- sub(
      "_(integer|supplied)$",
      "",
      sub("_continuous$", " continuous", nm)
    )
    out[[label]] <- if (grepl("continuous", nm)) {
      .fmt_sig(a[[nm]])
    } else {
      .fmt_input(a[[nm]])
    }
  }
  out
}

#' The stage decisions table, in two parts past two stages
#' @keywords internal
#' @noRd
.stage_lines <- function(a, max_rows, where) {
  rows <- .stage_rows(a)
  continuous <- grepl(" continuous$", names(rows))
  if (is.null(rows) || sum(grepl("^take_", names(rows))) <= 2L) {
    return(.joint_table("Stage decisions", rows, max_rows, where))
  }
  key <- seq_along(rows) <= match("stratum", names(rows))
  relaxed <- rows[key | continuous]
  names(relaxed) <- sub(" continuous$", "", names(relaxed))
  c(
    .joint_table("Stage decisions", rows[!continuous], max_rows, where),
    .joint_table("Stage decisions, continuous", relaxed, max_rows, where)
  )
}

#' A table whose value columns run past `width`, in blocks that repeat its keys
#'
#' Keys too wide to leave 20 columns for values give one wide table.
#' @keywords internal
#' @noRd
.split_table <- function(title, df, keys, max_rows, where, width = 60L) {
  if (is.null(df)) {
    return(NULL)
  }
  df <- .fit_labels(df, width)
  col_width <- vapply(
    names(df),
    function(nm) {
      max(nchar(.summary_label(c(nm, df[[nm]])), type = "width"))
    },
    numeric(1L)
  )
  values <- setdiff(names(df), keys)
  used <- sum(col_width[keys]) + 2 * length(keys)
  if (used > width - 20L) {
    return(.joint_table(title, df, max_rows, where))
  }
  blocks <- list()
  current <- character(0)
  for (nm in values) {
    room <- used + sum(col_width[c(current, nm)]) + 2 * length(current)
    if (length(current) && room > width) {
      blocks <- c(blocks, list(current))
      current <- nm
    } else {
      current <- c(current, nm)
    }
  }
  blocks <- c(blocks, list(current))
  unlist(lapply(seq_along(blocks), function(b) {
    .joint_table(
      if (b == 1L) title else sprintf("%s, continued", title),
      df[c(keys, blocks[[b]])],
      max_rows,
      where
    )
  }))
}
