## figure_drawing.R -- draws the main figure and the per-slice figure.
## Not a step of its own: 02_figures.R and 06_publication_figure.R load it after
## 00_setup.R and hand over the numbers. Nothing is calculated here.
##
## Each figure is saved as PNG (600 dots per inch, for Word and slides) and as
## PDF (lines and letters, sharp at any size, for journals).

## Letters are in points, everything else is in inches from the top left corner.
PAGE_W    <- 7.2                # full page width of most journals
PT_TITLE  <- 9                  # axis titles and headings
PT_SMALL  <- 8                  # numbers on the axes, keys, notes
PT_LETTER <- 12                 # A, B, C, D
INK       <- "grey15"
AXIS_INK  <- "grey25"
NOTE_INK  <- "grey35"
MARK      <- 0.085              # width of a point that stands for one slice

## Letters such as the Greek delta need a UTF-8 setting that is switched off on
## some Linux computers. It is switched on for the drawing only.
in_utf8 <- function(expr) {
  if (!isTRUE(l10n_info()[["UTF-8"]])) {
    old <- Sys.getlocale("LC_CTYPE"); on.exit(Sys.setlocale("LC_CTYPE", old))
    for (l in c("C.UTF-8", "en_US.UTF-8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", l)))) break
  }
  force(expr)
}

## Arial comes with Windows and macOS. Liberation Sans has the same letter widths.
.fonts <- if (.Platform$OS.type == "windows" || Sys.info()[["sysname"]] == "Darwin") "Arial" else
  suppressWarnings(tryCatch(system("fc-list : family", intern = TRUE), error = function(e) ""))
.CAIRO <- isTRUE(unname(capabilities("cairo")))
FONT <- if (!.CAIRO) "sans" else if (any(grepl("Arial", .fonts, fixed = TRUE))) "Arial" else "Liberation Sans"

## ---- 1. THE GROUPS IN THE FIGURES -------------------------------------------
## "Mut aSyn DMSO" is the line "Mut aSyn" with the treatment "DMSO". When every
## line has two or more treatments, each line gets a small panel of its own and
## all lines show their treatments in the same order.
## In a Background x Control/HSPB1 design the line is the background, and
## colour follows the construct as in 07_factorial_figure.R.
first_part <- function(g) sub(" [^ ]+$", "", g)
last_part  <- function(g) sub("^.* ", "", g)

figure_design <- function() {
  crossed  <- FACTORIAL && all(table(GROUP_BG) == 2)
  line     <- unname(if (crossed) GROUP_BG else first_part(GROUPS))
  split_up <- N_GROUP > 2 && length(unique(line)) > 1 && all(table(line) > 1)
  kind     <- unname(if (crossed) GROUP_CONS else last_part(GROUPS))
  by_kind  <- order(match(kind, unique(kind)))
  sets     <- if (split_up) unname(split(GROUPS[by_kind], factor(line[by_kind], unique(line)))) else list(GROUPS)
  n        <- table(unique(as.data.frame(dendra)[c("Group", "SliceID")])$Group)
  by_group <- function(x) setNames(unname(x), GROUPS)
  list(groups = unlist(sets), sets = sets, titles = if (split_up) unique(line),
       n      = setNames(as.integer(n), names(n)),
       label  = by_group(if (!split_up) GROUPS else if (crossed) GROUP_CONS else last_part(GROUPS)),
       colour = by_group(if (crossed) CONS_PAL[GROUP_CONS] else PAL),
       shape  = by_group(if (crossed) c(Control = 21, HSPB1 = 22)[GROUP_CONS] else SHAPES),
       line   = by_group(if (crossed) rep("solid", N_GROUP) else LINES),
       day0   = BASELINE_RFP)
}

## ---- 2. SMALL TOOLS ---------------------------------------------------------
## R may put the letters of a PDF on whole points, which gives uneven gaps
## between them. So a PDF is drawn 20 times larger (ZOOM) and its page is made
## smaller at the end. Everything below is written for the final size.
ZOOM  <- 1
thick <- function(lwd) lwd * ZOOM

page_h   <- function() par("din")[2] / ZOOM
to_page  <- function(x = NULL, y = NULL)
  if (is.null(y)) grconvertX(x, "user", "inches") / ZOOM else page_h() - grconvertY(y, "user", "inches") / ZOOM
.ux <- function(x) grconvertX(x * ZOOM, "inches", "user")
.uy <- function(y) grconvertY((page_h() - y) * ZOOM, "inches", "user")

write_at <- function(x, y, label, pt = PT_SMALL, adj = c(0.5, 0.5), col = INK, font = 1, srt = 0)
  text(.ux(x), .uy(y), label, cex = pt / PT_TITLE, adj = adj, col = col, font = font, srt = srt)
line_at <- function(x0, y0, x1, y1, lwd = 0.7, col = AXIS_INK, lty = "solid", lend = "square")
  segments(.ux(x0), .uy(y0), .ux(x1), .uy(y1), lwd = thick(lwd), col = col, lty = lty, lend = lend)
width_of <- function(label, pt = PT_SMALL, font = 1) strwidth(label, units = "inches", cex = pt / PT_TITLE, font = font) / ZOOM
panel_letter <- function(x, y, letter) write_at(x, y, letter, PT_LETTER, c(0, 0.5), "black", 2)

## The size at which the longest of these names fits in the room there is.
fit_pt <- function(label, room, pt = PT_SMALL) min(pt, pt * room / max(width_of(label, pt)))
## A name in as few lines as fit, with the last word on a line of its own.
name_lines <- function(name, room) {
  out <- character()
  for (part in unique(c(first_part(name), last_part(name)))) {
    now <- ""
    for (word in strsplit(part, " ", fixed = TRUE)[[1]]) {
      longer <- trimws(paste(now, word))
      if (nzchar(now) && width_of(longer) > room) { out <- c(out, now); now <- word } else now <- longer
    }
    out <- c(out, now)
  }
  out
}
name_rows <- function(names, room) max(lengths(lapply(names, name_lines, room = room)))
## Widths can also be needed before the page is opened, to know how high it is.
before_page <- function(expr) {
  pdf(NULL); on.exit(dev.off())
  plot.new(); par(ps = PT_TITLE)
  suppressWarnings(in_utf8(expr))
}

## Opens the data area of one panel.
open_panel <- function(x, y, w, h, xlim, ylim) {
  par(fig = c(x, x + w, page_h() - y - h, page_h() - y) / rep(c(par("din")[1] / ZOOM, page_h()), each = 2),
      mai = rep(0, 4), new = TRUE)
  plot.new()
  plot.window(xlim, ylim, xaxs = "i", yaxs = "i")
}
## Axis limits come from the data, with a fixed distance (inches) to the frame,
## so no point can fall outside the axis.
limits <- function(values, length_in, before, after) {
  r <- range(values, na.rm = TRUE)
  per_inch <- diff(r) / (length_in - before - after)
  c(r[1] - before * per_inch, r[2] + after * per_inch)
}
inside <- function(at, lim) at[at >= lim[1] - 1e-9 & at <= lim[2] + 1e-9]
number <- function(x) gsub("-", "\u2212", format(x, trim = TRUE, drop0trailing = FALSE), fixed = TRUE)
## Days as in day_labels() of 00_setup.R: the scan just after conversion carries
## the calendar day, and the axis title says which day that is.
day_text  <- function(x) vapply(ifelse(abs(x - BASELINE_RFP) < 1e-8, floor(x), x), format, "")
DAY_TITLE <- paste0("Day (", BASELINE_RFP_DISPLAY, " = just after conversion)")

left_axis <- function(at, labels = number(at), title = NULL, title_gap = 0.42) {
  u <- par("usr"); x <- to_page(x = u[1])
  line_at(x, to_page(y = u[3]), x, to_page(y = u[4]))
  for (i in seq_along(at)) line_at(x - 0.05, to_page(y = at[i]), x, to_page(y = at[i]), lend = "butt")
  if (length(labels)) write_at(x - 0.08, to_page(y = at), labels, PT_SMALL, c(1, 0.5))
  mid <- mean(to_page(y = u[3:4]))
  for (i in seq_along(title))
    write_at(x - title_gap - 0.155 * (length(title) - i), mid, title[i], PT_TITLE, c(0.5, 0.5), "black", srt = 90)
}
## Numbers under the axis; two numbers that would touch are moved apart a little.
bottom_axis <- function(at, labels = number(at), title = NULL, title_gap = 0.33) {
  u <- par("usr"); y <- to_page(y = u[3])
  line_at(to_page(x = u[1]), y, to_page(x = u[2]), y)
  x <- to_page(x = at)
  for (i in seq_along(x)) line_at(x[i], y, x[i], y + 0.05, lend = "butt")
  w <- width_of(labels)
  for (i in seq_along(x)[-1]) {
    short <- 0.045 - ((x[i] - w[i] / 2) - (x[i - 1] + w[i - 1] / 2))
    if (short > 0) { x[i - 1] <- x[i - 1] - short / 2; x[i] <- x[i] + short / 2 }
  }
  write_at(x, y + 0.13, labels, PT_SMALL)
  if (!is.null(title)) write_at(mean(to_page(x = u[1:2])), y + title_gap, title, PT_TITLE, col = "black")
}

pale <- function(col, strength) rgb(colorRamp(c("white", col))(strength), maxColorValue = 255)

## P with two digits that count. The P is slanted, so the line is written in parts.
p_digits <- function(p) if (p < 1e-4) "< 0.0001" else
  paste("=", sprintf("%.*f", max(2, 1 - floor(log10(p) + 1e-9)), p))
write_p <- function(x, y, before, p, mark = "", adj = 0, col = INK) {
  if (is.na(p)) return(invisible())
  write_slanted_p(x, y, before, paste0(" ", p_digits(p), if (mark == "n.s.") " (n.s.)" else if (nzchar(mark)) paste0(" ", mark)), adj, col)
}
write_slanted_p <- function(x, y, before, after, adj = 0, col = INK) {
  part <- c(before, "P", after); slant <- c(1, 3, 1)
  w <- vapply(1:3, function(i) width_of(part[i], font = slant[i]), 0)
  start <- x - adj * sum(w) + c(0, cumsum(w))[1:3]
  for (i in 1:3) if (nzchar(part[i])) write_at(start[i], y, part[i], PT_SMALL, c(0, 0.5), col, slant[i])
}

## Moves the points of one group sideways where they would cover each other.
## y: height of each point, room: greatest width of the cloud, both in inches.
## Where the room is too small for all of them the points overlap a little.
sideways <- function(y, size, room) {
  if (!length(y)) return(numeric())
  for (tight in seq(1, 0.3, by = -0.05)) {
    d <- size * tight; shift <- numeric(length(y)); done <- integer()
    for (i in order(y)) {
      for (s in c(0, rep(seq_len(60), each = 2) * c(1, -1) * d / 4))
        if (all((shift[done] - s)^2 + (y[done] - y[i])^2 >= d^2 * 0.98)) { shift[i] <- s; break }
      done <- c(done, i)
    }
    if (diff(range(shift)) <= room) break
  }
  shift - mean(range(shift))
}
## Points in the colour and shape of their group. With clear = TRUE one can see
## through them, so points that lie on top of each other can all be seen.
group_points <- function(x, y, group, d, size = MARK, clear = FALSE)
  points(x, y, pch = d$shape[group], cex = size / (0.75 * PT_TITLE / 72),
         bg = if (clear) adjustcolor(d$colour[group], 0.35) else d$colour[group],
         col = if (clear) d$colour[group] else "white", lwd = thick(if (clear) 0.8 else 0.6))

## "dF/F0" with a Greek delta and a small 0, and the words around it. Without
## cairo the delta has to come from the symbol letters.
dff <- function(before, after)
  if (.CAIRO) bquote(.(paste0(before, "\u0394F/F"))[0] * .(after)) else
    bquote(.(before) * Delta * "F/F"[0] * .(after))

## Length of the short line in a key: about 0.36 inches, but only whole dashes.
key_length <- function(lty, lwd) {
  if (lty == "solid") return(0.34)
  ends <- cumsum(rep(strtoi(strsplit(lty, "")[[1]], 16), 20)) * max(1, lwd) / 96
  dash <- ends[seq(1, length(ends), 2)]
  dash[which.min(abs(dash - 0.40))]
}
## One line of a key: the line of the group with its point, then the name.
key_line <- function(middle, left, y, g, label, long, lwd, d) {
  line_at(middle - long / 2, y, middle + long / 2, y, lwd, if (is.na(g)) "grey40" else d$colour[g],
          if (is.na(g)) "22" else d$line[g], "butt")
  if (!is.na(g)) group_points(.ux(middle), .uy(y), g, d)
  write_at(left, y, label, PT_SMALL, c(0, 0.5))
}

## ---- 3. THE PANELS ----------------------------------------------------------
## The red signal that is left. Lines stand side by side with one shared axis.
draw_curves <- function(x, y, w, h, d, gap = 0.16) {
  k <- length(d$sets)
  days <- sort(unique(c(d$day0, d$red$Day)))
  key <- lapply(seq_len(k), function(j) {
    gs <- d$sets[[j]]
    lab <- c(paste0(d$label[gs], " (n = ", d$n[gs], ")"), if (j == 1) sprintf("Shared plateau, %.2f", d$plateau))
    lwd <- c(rep(2.3, length(gs)), if (j == 1) 1)
    long <- mapply(key_length, c(d$line[gs], if (j == 1) "22"), lwd)
    list(g = c(gs, if (j == 1) NA), lab = lab, lwd = lwd, long = long, width = max(long) + 0.07 + max(width_of(lab)))
  })
  ## The key stands in the empty corner at the top right. With many groups in
  ## one panel it stands beside the panel.
  beside <- k == 1 && length(d$groups) > 3
  if (beside) w <- w - key[[1]]$width - 0.12
  wi <- (w - gap * (k - 1)) / k
  xlim <- limits(days, wi, 0.10, 0.10)
  ## Where a curve or a point would lie under the key, the axis is made longer.
  top <- 0.12
  if (!beside && any(vapply(seq_len(k), function(j) {
    r <- d$red[d$red$Group %in% d$sets[[j]], ]; b <- d$band[d$band$Group %in% d$sets[[j]], ]
    p <- lapply(split(r, r$SliceID), function(s) {
      if (nrow(s) < 2) s[c("Day", "frac")] else setNames(data.frame(approx(s$Day, s$frac, n = 60)), c("Day", "frac"))
    })
    p <- rbind(do.call(rbind, p), data.frame(Day = b$Day, frac = b$hi))
    lim <- limits(c(0, 1, d$red$frac), h, 0, top)
    any((p$Day - xlim[1]) / diff(xlim) * wi > wi - key[[j]]$width - 0.05 &
          (lim[2] - p$frac) / diff(lim) * h < 0.12 + 0.165 * (length(key[[j]]$lab) - 1))
  }, NA))) top <- 0.08 + 0.165 * max(vapply(key, function(e) length(e$lab), 0L))
  ylim <- limits(c(0, 1, d$red$frac), h, 0, top)
  at <- inside(pretty(c(0, 1, d$red$frac), 5), ylim)
  if (max(at) <= 2) at <- inside(seq(0, 2, 0.25), ylim)
  for (j in seq_len(k)) {
    gs <- d$sets[[j]]; xj <- x + (j - 1) * (wi + gap)
    open_panel(xj, y, wi, h, xlim, ylim)
    for (g in gs) {
      b <- d$band[d$band$Group == g, ]
      polygon(c(b$Day, rev(b$Day)), c(b$lo, rev(b$hi)), border = NA, col = adjustcolor(d$colour[g], 0.16))
    }
    segments(d$day0, d$plateau, max(days), d$plateau, lty = "22", lwd = thick(1), col = "grey40")
    r <- d$red[d$red$Group %in% gs, ]
    for (s in unique(r$SliceID)) {
      one <- r[r$SliceID == s, ]; one <- one[order(one$Day), ]
      lines(one$Day, one$frac, lwd = thick(0.6), col = pale(d$colour[as.character(one$Group[1])], 0.38))
    }
    for (g in gs) {
      b <- d$band[d$band$Group == g, ]
      lines(b$Day, b$fit, lwd = thick(2.3), col = d$colour[g], lty = d$line[g])
    }
    group_points(r$Day, r$frac, as.character(r$Group), d, 0.055, clear = TRUE)
    points(d$day0, 1, pch = 21, bg = "white", col = INK, lwd = thick(1), cex = 0.075 / (0.75 * PT_TITLE / 72))
    ## "Photoconverted SIGNAL", not "protein": without a photobleaching control
    ## bleaching and turnover cannot be told apart
    left_axis(at, if (j == 1) sprintf("%.2f", at) else character(),
              if (j == 1) expression("Photoconverted signal", "retained (F/F"[0] * ")"))
    bottom_axis(days, day_text(days))
    if (k > 1) write_at(xj, y - 0.13, d$titles[j], fit_pt(d$titles[j], wi, PT_TITLE), c(0, 0.5), "black")
    e <- key[[j]]
    left <- xj + wi - max(width_of(e$lab)) - 0.02 + if (beside) e$width + 0.12 else 0
    for (i in seq_along(e$lab))
      key_line(left - 0.07 - max(e$long) / 2, left, y + 0.07 + 0.165 * (i - 1), e$g[i], e$lab[i], e$long[i], e$lwd[i], d)
  }
  write_at(x + w / 2, y + h + 0.33, DAY_TITLE, PT_TITLE, col = "black")
}

## The green signal, mean and s.e.m. with_key: names of the groups under the
## panel, for when it is used without panel A.
draw_green <- function(x, y, w, h, d, gap = 0.12, with_key = FALSE) {
  k <- length(d$sets); wi <- (w - gap * (k - 1)) / k
  days <- sort(unique(d$green$Day))
  ylim <- limits(c(0, d$green$GFP_dFF0, d$green_mean$mean - d$green_mean$sem,
                   d$green_mean$mean + d$green_mean$sem), h, 0.08, 0.08)
  at <- inside(pretty(ylim, 5), ylim)
  for (j in seq_len(k)) {
    gs <- d$sets[[j]]; xj <- x + (j - 1) * (wi + gap)
    open_panel(xj, y, wi, h, limits(days, wi, 0.10, 0.10), ylim)
    abline(h = 0, lwd = thick(0.7), col = "grey75", xpd = FALSE)
    r <- d$green[d$green$Group %in% gs, ]
    for (s in unique(r$SliceID)) {
      one <- r[r$SliceID == s, ]; one <- one[order(one$Day), ]
      lines(one$Day, one$GFP_dFF0, lwd = thick(0.6), col = pale(d$colour[as.character(one$Group[1])], 0.38))
    }
    m <- d$green_mean[d$green_mean$Group %in% gs, ]; m <- m[order(m$Group, m$Day), ]
    m$Group <- as.character(m$Group)
    for (g in gs) lines(m$Day[m$Group == g], m$mean[m$Group == g], lwd = thick(2), col = d$colour[g], lty = d$line[g])
    cap <- 0.028 * diff(par("usr")[1:2]) / wi
    segments(m$Day, m$mean - m$sem, m$Day, m$mean + m$sem, lwd = thick(1.2), col = d$colour[m$Group])
    segments(rep(m$Day - cap, 2), c(m$mean - m$sem, m$mean + m$sem), rep(m$Day + cap, 2), c(m$mean - m$sem, m$mean + m$sem),
             lwd = thick(1.2), col = rep(d$colour[m$Group], 2))
    group_points(m$Day, m$mean, m$Group, d)
    ## not "new synthesis": part of the green signal survives photoconversion
    left_axis(at, if (j == 1) number(at) else character(),
              if (j == 1) as.expression(list("Unconverted signal", dff("(", " vs pre-conversion)"))))
    bottom_axis(days, day_text(days))
    if (k > 1) write_at(xj, y - 0.13, d$titles[j], fit_pt(d$titles[j], wi, PT_TITLE), c(0, 0.5), "black")
    if (with_key) {
      lab <- paste0(d$label[gs], " (n = ", d$n[gs], ")"); long <- vapply(d$line[gs], key_length, 0, lwd = 2)
      left <- xj + (wi - max(long) - 0.07 - max(width_of(lab))) / 2 + max(long) + 0.07
      for (i in seq_along(gs))
        key_line(left - 0.07 - max(long) / 2, left, y + h + 0.55 + 0.165 * (i - 1), gs[i], lab[i], long[i], 2, d)
    }
  }
  write_at(x + w / 2, y + h + 0.33, DAY_TITLE, PT_TITLE, col = "black")
  write_p(x, y - if (k > 1) 0.32 else 0.13, "Group \u00d7 day: ", d$green_p, d$green_mark, col = NOTE_INK)
}

## Are these two groups the same line with two treatments? Then the line is named
## once, under both columns.
one_line <- function(pair) length(pair) == 2 && first_part(pair[1]) == first_part(pair[2])
name_pair <- function(mid, pair, y0) {
  for (m in mid) line_at(m, y0, m, y0 + 0.05, lend = "butt")
  write_at(mid, y0 + 0.13, last_part(pair), fit_pt(last_part(pair), diff(mid) - 0.05))
  line_at(mid[1] - 0.24, y0 + 0.235, mid[2] + 0.24, y0 + 0.235, 0.6, "grey55", lend = "butt")
  write_at(mean(mid), y0 + 0.33, first_part(pair[1]), fit_pt(first_part(pair[1]), 1.40))
}

## One column for each group: the slices, and beside them the estimate (bar)
## with its 95% confidence interval.
draw_columns <- function(x, y, w, h, d, slices, est, title, title_gap, brackets = NULL, from_zero = TRUE, show_n = FALSE) {
  k <- length(d$groups); nested <- length(d$sets) > 1
  if (!is.null(brackets)) brackets <- brackets[!is.na(brackets$p), ]
  with_p <- !is.null(brackets) && nrow(brackets) > 0
  slices <- slices[!is.na(slices$value), ]
  v <- c(slices$value, est$lo, est$hi, if (from_zero) 0); v <- v[is.finite(v)]
  ylim <- limits(v, h, if (min(v) == 0) 0 else 0.08, if (with_p) 0.05 + 0.25 * nrow(brackets) else 0.08)
  at <- pretty(range(v), 5)
  if (with_p) at <- inside(at, c(ylim[1], max(v) + diff(ylim) * 0.04)) else {
    ## the axis ends with a number when there is one just above
    end <- at[at >= ylim[2]]
    if (length(end) && end[1] - ylim[2] < 0.06 * diff(ylim)) ylim[2] <- end[1]
    at <- inside(at, ylim)
  }
  open_panel(x, y, w, h, c(0, w), ylim)
  if (min(v) < 0 && max(v) > 0) segments(0, 0, w, 0, lwd = thick(0.7), col = "grey75")
  ## middle of each column, with a little extra space between two lines
  extra <- if (nested) 0.10 else 0
  col_w <- (w - extra * (length(d$sets) - 1)) / k
  set_no <- rep(seq_along(d$sets), lengths(d$sets))
  mid <- (seq_len(k) - 0.5) * col_w + extra * (set_no - 1)
  narrow <- nested || k > 3
  bar <- if (narrow) 0.055 else 0.09
  space <- if (narrow) 0.04 else 0.08
  size <- if (max(table(slices$Group)) > 8 && narrow) MARK * 0.85 else MARK
  shift <- lapply(d$groups, function(g) sideways(slices$value[slices$Group == g] / diff(ylim) * h, size,
                                                 col_w - 2 * bar - 2 * space - size - 0.03))
  cloud <- max(vapply(shift, function(s) if (length(s)) max(abs(s)) else 0, 0)) + size / 2
  all_w <- 2 * cloud + space + 2 * bar
  for (i in seq_len(k)) {
    s <- slices$value[slices$Group == d$groups[i]]; e <- est[est$Group == d$groups[i], ]
    xe <- mid[i] + all_w / 2 - bar
    segments(xe, e$lo, xe, e$hi, lwd = thick(1), col = "grey30")
    segments(xe - bar / 2, c(e$lo, e$hi), xe + bar / 2, c(e$lo, e$hi), lwd = thick(1), col = "grey30")
    segments(xe - bar, e$value, xe + bar, e$value, lwd = thick(2.2), col = "black")
    group_points(mid[i] - all_w / 2 + cloud + shift[[i]], s, rep(d$groups[i], length(s)), d, size)
  }
  left_axis(at, title = title, title_gap = title_gap)
  u <- par("usr"); y0 <- to_page(y = u[3]); line_at(x, y0, x + w, y0)
  if (nested) {
    write_at(x + mid, y0 + 0.13, d$label[d$groups], fit_pt(d$label, col_w - 0.03))
    for (j in seq_along(d$sets)) {
      m <- mid[set_no == j]
      line_at(x + min(m) - col_w * 0.40, y0 + 0.235, x + max(m) + col_w * 0.40, y0 + 0.235, 0.6, "grey55", lend = "butt")
      write_at(x + mean(m), y0 + 0.33, d$titles[j], fit_pt(d$titles[j], col_w * length(m) + 0.05))
    }
  } else if (one_line(d$groups) && !show_n) name_pair(x + mid, d$groups, y0) else {
    name <- lapply(d$groups, name_lines, room = col_w - 0.05)
    pt <- fit_pt(unlist(name), col_w - 0.05)
    for (i in seq_len(k)) {
      line_at(x + mid[i], y0, x + mid[i], y0 + 0.05, lend = "butt")
      lab <- c(name[[i]], if (show_n) sprintf("(n = %d)", sum(slices$Group == d$groups[i])))
      write_at(x + mid[i], y0 + 0.13 + 0.135 * (seq_along(lab) - 1), lab, pt)
    }
  }
  ## bracket with the P value above the two groups that are compared
  if (with_p) for (i in seq_len(nrow(brackets))) {
    a <- x + mid[match(brackets$group1[i], d$groups)]; b <- x + mid[match(brackets$group2[i], d$groups)]
    yb <- to_page(y = max(v)) - 0.11 - 0.25 * (i - 1)
    line_at(a, yb, b, yb, 0.8, INK); line_at(a, yb, a, yb + 0.04, 0.8, INK); line_at(b, yb, b, yb + 0.04, 0.8, INK)
    write_p((a + b) / 2, yb - 0.09, "", brackets$p[i], brackets$mark[i], adj = 0.5)
  }
}

## The rate ratio of one comparison: the reference group at 1, the other group with
## its interval, and the numbers beside it.
draw_ratio <- function(x, y, w, h, d) {
  f <- d$ratio
  ylim <- c(0, max(1.25, f$hi * 1.06))
  open_panel(x, y, w, h, c(0, w), ylim)
  segments(0, 1, w, 1, lty = "22", lwd = thick(1), col = "grey40")
  xr <- 0.42; xp <- 1.02
  group_points(xr, 1, f$group1, d, size = 0.13)
  segments(xp, f$lo, xp, f$hi, lwd = thick(1.4), col = "grey20")
  segments(xp - 0.05, c(f$lo, f$hi), xp + 0.05, c(f$lo, f$hi), lwd = thick(1.4), col = "grey20")
  group_points(xp, f$ratio, f$group2, d, size = 0.13)
  left_axis(inside(pretty(ylim, 5), ylim), title = "Turnover rate ratio", title_gap = 0.38)
  y0 <- to_page(y = ylim[1]); line_at(x, y0, x + w, y0)
  mid <- x + c(xr, xp); pair <- c(f$group1, f$group2)
  if (one_line(pair)) name_pair(mid, pair, y0) else for (i in 1:2) {
    line_at(mid[i], y0, mid[i], y0 + 0.05, lend = "butt")
    lab <- name_lines(pair[i], xp - xr - 0.05)
    write_at(mid[i], y0 + 0.13 + 0.135 * (seq_along(lab) - 1), lab, fit_pt(lab, xp - xr - 0.05))
  }
  ## the numbers go where the dashed line is not
  one <- to_page(y = 1); yt <- to_page(y = f$ratio)
  write_at(mid[1], one - 0.16, "reference", PT_SMALL, col = NOTE_INK)
  if (abs(yt - one) < 0.36) yt <- one + if (f$ratio < 1) 0.36 else -0.36
  xt <- x + xp + 0.15
  write_at(xt, yt - 0.165, sprintf("%.2f", f$ratio), PT_TITLE, c(0, 0.5), "black", 2)
  write_at(xt, yt, sprintf("95%% CI %.2f\u2013%.2f", f$lo, f$hi), PT_SMALL, c(0, 0.5))
  write_p(xt, yt + 0.155, "", f$p_adj, f$mark)
}

## The rate ratios of several comparisons: one row each, the numbers on the right.
## The first row is the group that all others are compared with. Its ratio is 1.
RATIO_ROW <- 0.215
draw_ratios <- function(x, y, w, d) {
  f <- d$ratio[order(match(d$ratio$group2, d$groups)), ]
  k <- nrow(f); h <- RATIO_ROW * (k + 1) + 0.05; row <- 1 + 1:k; name <- c(f$group1[1], f$group2)
  xlim <- c(0, max(1.25, max(f$hi) * 1.04))
  plot_w <- w - 1.95
  open_panel(x, y, plot_w, h, xlim, c(k + 1.5, 0.5))
  segments(1, k + 1.5, 1, 0.5, lty = "22", lwd = thick(1), col = "grey40")
  segments(f$lo, row, f$hi, row, lwd = thick(1.4), col = "grey20")
  tick <- 0.045 / h * (k + 1)
  segments(c(f$lo, f$hi), rep(row, 2) - tick, c(f$lo, f$hi), rep(row, 2) + tick, lwd = thick(1.4), col = "grey20")
  group_points(c(1, f$ratio), c(1, row), name, d, size = 0.115)
  yr <- to_page(y = c(1, row))
  line_at(x, y, x, y + h)
  write_at(x - 0.08, yr, name, fit_pt(name, x - 0.10), c(1, 0.5))
  title <- paste0("Turnover rate ratio, compared with ", f$group1[1])
  bottom_axis(inside(pretty(xlim, 6), xlim))
  write_at(x + plot_w / 2, y + h + 0.33, title, fit_pt(title, plot_w + 1.5, PT_TITLE), col = "black")
  x1 <- x + plot_w + 0.20; x2 <- x + w - 0.62
  write_at(x1, y - 0.09, "Ratio (95% CI)", PT_SMALL, c(0, 0.5), NOTE_INK)
  write_slanted_p(x2, y - 0.09, "", " (Holm)", col = NOTE_INK)
  write_at(x1, yr, c("1.00 (reference)", sprintf("%.2f (%.2f\u2013%.2f)", f$ratio, f$lo, f$hi)), PT_SMALL, c(0, 0.5))
  write_at(x2, yr[-1], ifelse(is.na(f$p_adj), "", paste(sub("^= ", "", vapply(pmax(f$p_adj, 0, na.rm = TRUE), p_digits, "")),
                                                        sub("n.s.", "(n.s.)", f$mark, fixed = TRUE))), PT_SMALL, c(0, 0.5))
}

## Per-slice measure with one row for each group.
draw_rows <- function(x, y, w, h, d, slices, est, title, names = FALSE, zero = FALSE) {
  k <- length(d$groups); slices <- slices[!is.na(slices$value), ]
  v <- c(slices$value, est$lo, est$hi, if (zero) 0); v <- v[is.finite(v)]
  xlim <- limits(v, w, if (min(v) == 0) 0 else 0.09, 0.09)
  open_panel(x, y, w, h, xlim, c(h, 0))
  row_h <- h / k; mid <- (seq_len(k) - 0.5) * row_h
  if (names) for (i in seq(1, k, 2)) rect(.ux(0), .uy(y + mid[i] - row_h / 2), .ux(PAGE_W), .uy(y + mid[i] + row_h / 2), col = "grey96", border = NA)
  size <- MARK * if (max(table(slices$Group)) > 8) 0.85 else 0.92
  shift <- lapply(d$groups, function(g) sideways(slices$value[slices$Group == g] / diff(xlim) * w, size, row_h - 0.24))
  if (xlim[1] < 0 && xlim[2] > 0) segments(0, 0, 0, h, lwd = thick(0.7), col = "grey75")
  for (i in seq_len(k)) {
    s <- slices$value[slices$Group == d$groups[i]]; e <- est[est$Group == d$groups[i], ]
    ye <- mid[i] + row_h / 2 - 0.075
    segments(e$lo, ye, e$hi, ye, lwd = thick(1), col = "grey30")
    segments(c(e$lo, e$hi), ye - 0.028, c(e$lo, e$hi), ye + 0.028, lwd = thick(1), col = "grey30")
    segments(e$value, ye - 0.055, e$value, ye + 0.055, lwd = thick(2.2), col = "black")
    group_points(s, mid[i] - 0.065 + shift[[i]], rep(d$groups[i], length(s)), d, size)
  }
  line_at(x, y, x, y + h)
  for (m in mid) line_at(x - 0.05, y + m, x, y + m, lend = "butt")
  if (names) {
    lab <- sprintf("%s (n = %d)", d$groups, d$n[d$groups])
    write_at(x - 0.08, y + mid, lab, fit_pt(lab, x - 0.10), c(1, 0.5))
  }
  ## as many numbers on the axis as fit without crowding
  for (how_many in 5:2) {
    at <- inside(pretty(range(v), how_many), xlim)
    if (length(at) < 3 || min(diff(at)) / diff(xlim) * w > max(width_of(number(at))) + 0.09) break
  }
  bottom_axis(at, title = title)
}

## ---- 4. THE PAGES -----------------------------------------------------------
## Two groups: two rows of two panels. More groups: A across the page, B and C
## below it, and the ratios in rows.
.ratio_left <- function(d) max(1.32, min(2.4, max(width_of(c(d$ratio$group1[1], d$ratio$group2))) + 0.12))
.half_life_w <- function(d) {
  k <- length(d$groups); col_w <- if (k > 4) 0.40 else 0.55
  ## a whole name under each column needs room for its longest word
  if (length(d$sets) == 1)
    col_w <- max(col_w, min(3.3 / k, max(width_of(unlist(strsplit(d$groups, " ", fixed = TRUE)))) + 0.08))
  k * col_w + 0.10 * (length(d$sets) - 1)
}

draw_main_figure <- function(d) {
  half_life <- function(x, y, w, h) draw_columns(x, y, w, h, d, d$halflife, d$halflife_est, "Half-life (days)", 0.33, d$brackets)
  if (nrow(d$ratio) == 1) {
    draw_curves(0.68, 0.22, 3.60, 2.05, d); half_life(4.98, 0.22, 2.14, 2.05)
    draw_green(0.68, 3.06, 3.60, 2.05, d);  draw_ratio(4.98, 3.06, 2.14, 2.05, d)
    panel_letter(0.02, 0.11, "A"); panel_letter(4.46, 0.11, "B")
    panel_letter(0.02, 2.90, "C"); panel_letter(4.46, 2.90, "D")
  } else {
    wb <- .half_life_w(d); xc <- 0.68 + wb + 0.82; xd <- .ratio_left(d)
    draw_curves(0.68, 0.30, PAGE_W - 0.06 - 0.68, 1.90, d); half_life(0.68, 2.98, wb, 2.06)
    draw_green(xc, 3.14, PAGE_W - 0.06 - xc, 1.90, d)
    draw_ratios(xd, 5.88, PAGE_W - xd, d)
    panel_letter(0.02, 0.11, "A"); panel_letter(0.02, 2.82, "B")
    panel_letter(0.68 + wb + 0.16, 2.82, "C"); panel_letter(0.02, 5.78, "D")
  }
}

save_main_figure <- function(d, name) {
  k <- nrow(d$ratio)
  save_page(name, PAGE_W, if (k == 1) 5.54 else 5.88 + RATIO_ROW * (k + 1) + 0.05 + 0.45, function() draw_main_figure(d))
}

## Each panel on its own page, without a letter. Panel C gets its own key here.
save_main_panels <- function(d, names) {
  one <- nrow(d$ratio) == 1; several <- length(d$sets) > 1
  w <- if (one) 3.60 else PAGE_W - 0.06 - 0.68
  y <- if (several) 0.30 else 0.12
  save_page(names[1], 0.68 + w + 0.06, y + 2.05 + 0.44, function() draw_curves(0.68, y, w, 2.05, d))
  wb <- if (one) 2.14 else before_page(.half_life_w(d))
  below <- if (several || one_line(d$groups)) 0.43 else 0.09 + 0.135 * before_page(name_rows(d$groups, wb / length(d$groups) - 0.05))
  save_page(names[2], 0.54 + wb + 0.06, 0.10 + 2.05 + below, function()
    draw_columns(0.54, 0.10, wb, 2.05, d, d$halflife, d$halflife_est, "Half-life (days)", 0.33, d$brackets))
  yc <- if (several) 0.44 else 0.24
  save_page(names[3], 0.68 + w + 0.06, yc + 2.05 + 0.50 + 0.165 * max(lengths(d$sets)),
            function() draw_green(0.68, yc, w, 2.05, d, with_key = TRUE))
  if (one) save_page(names[4], 0.54 + 2.14 + 0.06, 2.60, function() draw_ratio(0.54, 0.10, 2.14, 2.05, d)) else {
    xd <- before_page(.ratio_left(d))
    save_page(names[4], PAGE_W, 0.20 + RATIO_ROW * (nrow(d$ratio) + 1) + 0.05 + 0.44, function() draw_ratios(xd, 0.20, PAGE_W - xd, d))
  }
}

## Half-life and AUC of every slice. d$measures: for each measure the slices,
## the mean of every group with its 95% interval, and P. When no half-life could
## be fitted for a slice, a line under the figure says so.
save_slice_figure <- function(d, name) {
  titles <- as.expression(list("RFP half-life (days)", dff("RFP AUC (", " \u00d7 days)"), dff("GFP AUC (", " \u00d7 days)")))
  two <- length(d$groups) == 2
  rows <- if (two) before_page(name_rows(d$groups, 1.66 / 2 - 0.05))
  h <- if (two) 2.05 else (0.37 + 0.02 * max(d$n)) * length(d$groups)
  top <- if (two) 0.24 + h + 0.60 + 0.135 * max(0, rows - 2) else 0.34 + h + 0.52
  left_out <- d$n[d$groups] - table(factor(d$measures[[1]]$slices$Group, d$groups))
  left_out <- left_out[left_out > 0]
  save_page(name, PAGE_W, top + if (length(left_out)) 0.465 else 0.32, function() {
    if (two) {
      x <- c(0.55, 3.02, 5.49)
      for (i in 1:3) {
        m <- d$measures[[i]]
        draw_columns(x[i], 0.24, 1.66, h, d, m$slices, m$est, titles[i], 0.40,
                     data.frame(group1 = d$groups[1], group2 = d$groups[2], p = m$p, mark = ""), from_zero = i == 1, show_n = TRUE)
        panel_letter(x[i] - 0.53, 0.11, LETTERS[i])
      }
    } else {
      left <- max(1.54, min(2.6, max(width_of(sprintf("%s (n = %d)", d$groups, d$n))) + 0.12))
      w <- (PAGE_W - left - 2 * 0.29 - 0.10) / 3
      x <- left + (0:2) * (w + 0.29)
      for (i in 1:3) {
        m <- d$measures[[i]]
        draw_rows(x[i], 0.34, w, h, d, m$slices, m$est, titles[i], names = i == 1, zero = i == 1)
        panel_letter(if (i == 1) 0.02 else x[i] - 0.17, 0.11, LETTERS[i])
        write_p(x[i] + if (i == 1) 0 else 0.03, 0.13, "Kruskal\u2013Wallis ", m$p, col = NOTE_INK)
      }
    }
    write_at(0.02, top + 0.08, "Points, individual slices; bar, mean; whiskers, 95% CI of the mean. AUC, area under the curve.",
             PT_SMALL, c(0, 0.5), NOTE_INK)
    write_slanted_p(0.02, top + 0.225, "RFP, photoconverted signal; GFP, unconverted signal. ",
                    if (two) ", rank-based test with Holm adjustment across the three measures." else
                      ", one test across all groups together.", col = NOTE_INK)
    if (length(left_out)) {
      note <- paste0("No half-life could be fitted for ", paste(left_out, names(left_out), collapse = " and "),
                     if (sum(left_out) == 1) " slice." else " slices.")
      write_at(0.02, top + 0.37, note, fit_pt(note, PAGE_W - 0.04), c(0, 0.5), NOTE_INK)
    }
  })
}

## ---- 5. SAVING --------------------------------------------------------------
## Draws one page on the device that was just opened, and closes it.
draw_page <- function(draw) {
  on.exit(dev.off())
  par(mar = rep(0, 4), oma = rep(0, 4), family = FONT, lend = "butt", ljoin = "round", xpd = NA)
  plot.new(); par(ps = PT_TITLE * ZOOM)
  ## R keeps the letter height that it measured last, sometimes even from the
  ## file before this one, and would then put the first text at a wrong height.
  ## Measuring another size first makes it measure again.
  strheight("M", "inches", cex = 0.5)
  in_utf8(draw())
}

## Makes the page of a PDF smaller; the drawing itself is not changed. Newer
## versions of the parts of a PDF may stand at its end. Added here are the page
## with its new size, and one line before the drawing that sets the scale.
shrink_pdf <- function(file, times) {
  bytes <- readBin(file, "raw", file.size(file))
  text  <- bytes; text[bytes == 0 | bytes > 126] <- charToRaw("."); text <- rawToChar(text)
  find  <- function(pattern, x) regmatches(x, regexpr(pattern, x))
  ## the description of the page is in one of the packed parts
  for (at in gregexpr("/Type /ObjStm", text, fixed = TRUE)[[1]]) {
    from  <- at + regexpr("stream\n", substring(text, at), fixed = TRUE) + 6
    to    <- from + regexpr("\nendstream", substring(text, from), fixed = TRUE) - 2
    part  <- rawToChar(memDecompress(bytes[from:to], "gzip"))
    first <- as.integer(sub("/First ", "", find("/First [0-9]+", substring(text, at))))
    index <- matrix(scan(text = substr(part, 1, first), quiet = TRUE), 2)
    piece <- substring(part, first + index[2, ] + 1, c(first + index[2, -1], nchar(part)))
    if (any(is_page <- grepl("/Type /Page[^s]", piece))) { page <- piece[is_page]; page_no <- index[1, is_page] }
  }
  end  <- substring(text, max(gregexpr("/Type /XRef", text, fixed = TRUE)[[1]]))
  new  <- as.integer(sub("/Size ", "", find("/Size [0-9]+", end)))
  box  <- scan(text = gsub("[^0-9. ]", "", find("/MediaBox \\[[^]]*\\]", page)), quiet = TRUE) / times
  page <- sub("/MediaBox \\[[^]]*\\]", paste("/MediaBox [", paste(box, collapse = " "), "]"), page)
  page <- sub("/Contents ([0-9]+ 0 R)", sprintf("/Contents [ %d 0 R \\1 %d 0 R ]", new, new + 1), page)
  scale <- sprintf("q %s 0 0 %s 0 0 cm", 1 / times, 1 / times)
  parts <- c(sprintf("%d 0 obj\n%s\nendobj\n", page_no, trimws(page)),
             sprintf("%d 0 obj\n<< /Length %d >>\nstream\n%s\nendstream\nendobj\n", new + 0:1, nchar(c(scale, "Q")), c(scale, "Q")))
  ## the list of where the new parts begin
  place <- length(bytes) + cumsum(c(0, nchar(parts)))
  list_of <- as.raw(rbind(1, place %/% 256^3 %% 256, place %/% 256^2 %% 256, place %/% 256 %% 256, place %% 256, 0))
  stopifnot(length(page) == 1, length(box) == 4, length(list_of) == 24)
  writeBin(c(bytes, charToRaw(paste(parts, collapse = "")),
             charToRaw(sprintf("%d 0 obj\n<< /Type /XRef /Size %d /Index [ %d 1 %d 3 ] /W [ 1 4 1 ] %s %s /Prev %s /Length 24 >>\nstream\n",
                               new + 2, new + 3, page_no, new, find("/Root [0-9]+ 0 R", end), find("/Info [0-9]+ 0 R", end),
                               sub("startxref\n", "", find("startxref\n[0-9]+", end)))),
             list_of, charToRaw(sprintf("\nendstream\nendobj\nstartxref\n%d\n%%%%EOF\n", place[4]))), file)
  TRUE
}

## The files are made in R's temporary folder and then copied, because the
## graphics devices read a "%" in the name of a folder as a page number.
save_page <- function(name, width, height, draw) {
  tmp <- tempfile("figure_", fileext = c(".png", ".pdf")); on.exit(unlink(tmp))
  if (.CAIRO) {
    png(tmp[1], width, height, units = "in", res = 600, type = "cairo", bg = "white", family = FONT, pointsize = PT_TITLE)
    draw_page(draw)
    ## if the large page cannot be made smaller, the PDF is drawn at its real size
    for (z in c(20, 1)) {
      ZOOM <<- z
      cairo_pdf(tmp[2], width * z, height * z, bg = "white", family = FONT, pointsize = PT_TITLE * z)
      tryCatch(draw_page(draw), finally = ZOOM <<- 1)
      if (z == 1 || tryCatch(shrink_pdf(tmp[2], z), error = function(e) FALSE)) break
    }
  } else {
    png(tmp[1], width, height, units = "in", res = 600, bg = "white", pointsize = PT_TITLE); draw_page(draw)
    pdf(tmp[2], width, height, pointsize = PT_TITLE); draw_page(draw)
  }
  for (i in 1:2) {
    to <- file.path(FIGURES, paste0(name, c(".png", ".pdf")[i]))
    if (!file.copy(tmp[i], to, overwrite = TRUE)) stop("Could not write the figure: ", to)
  }
  message("  figure: ", name, ".pdf / .png")
}
