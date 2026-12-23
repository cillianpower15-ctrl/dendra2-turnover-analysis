## Build a concise, readable HTML and text report from the analysis outputs.

source("00_setup.R")

read_if <- function(path) {
  if (file.exists(path)) read.csv(path, check.names = FALSE, stringsAsFactors = FALSE) else NULL
}
table_path <- function(name) file.path(TABLES, name)
qc <- read_if(table_path("00_input_QC.csv"))
readiness <- read_if(table_path("00_publication_readiness.csv"))
exclusions <- read_if(table_path("00_excluded_records.csv"))
manifest <- read_if(table_path("00_statistics_performed.csv"))
headline <- read_if(table_path("09_headline_summary.csv"))
per_slice_tests <- read_if(table_path("08_group_comparisons.csv"))
nonlinear_cmp <- read_if(table_path("14_nonlinear_model_comparisons.csv"))
nonlinear_rates <- read_if(table_path("12_nonlinear_group_rates.csv"))

fmt_p <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", formatC(p, digits = 3, format = "f")))
}
## The threshold is stated once in the plan; repeating it after every p-value
## made the report read like a compliance printout.
sig_text <- function(p) {
  ifelse(is.na(p), "not available",
         ifelse(p < 0.05, "significant", "not significant"))
}
esc <- function(x) {
  x <- gsub("&", "&amp;", as.character(x), fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x <- gsub('"', "&quot;", x, fixed = TRUE)
  x
}

## ---- numbers and tables on the page ----------------------------------------
## Rounded for reading only; the CSV files in tables/ keep every digit.
fixed <- function(x, digits)
  ifelse(is.na(x), "", sub("^-(0[.]?0*)$", "\\1", formatC(x, digits = digits, format = "f")))
interval <- function(lo, hi) ifelse(nzchar(lo) & nzchar(hi), paste(lo, "to", hi), "")
channel <- function(x) sub("^GFP", "Green (GFP)", sub("^RFP", "Red (RFP)", x))
first_up <- function(x) paste0(toupper(substring(x, 1, 1)), substring(x, 2))
slices <- function(n) paste(n, ifelse(n == 1, "slice", "slices"))

## `numbers` are the columns that hold numbers: they are right-aligned, so the
## decimals stand under each other. Each table sits in its own box, which
## scrolls when a narrow window cannot show the whole table. A dash marks a
## value that is missing.
html_table <- function(d, numbers = integer(), class = "") {
  if (is.null(d) || !nrow(d)) return("")
  side <- ifelse(seq_along(d) %in% numbers, " class='num'", "")
  cells <- vapply(d, function(x) {
    blank <- is.na(x) | trimws(x) %in% c("", "NA")
    x <- sub("^-", "&minus;", gsub(" -([0-9])", " &minus;\\1", esc(x)))
    ifelse(blank, "&ndash;", x)
  }, character(nrow(d)))
  cells <- matrix(cells, nrow = nrow(d))
  rows <- apply(cells, 1, function(r) paste0("<tr>", paste0("<td", side, ">", r, "</td>", collapse = ""), "</tr>"))
  paste0("<div class='box", if (nrow(d) <= 9) " whole" else "", "'><table class='", class, "'><thead><tr>",
         paste0("<th", side, ">", esc(names(d)), "</th>", collapse = ""),
         "</tr></thead><tbody>\n", paste(rows, collapse = "\n"), "\n</tbody></table></div>\n")
}
columns <- function(...) data.frame(..., check.names = FALSE, stringsAsFactors = FALSE)
note <- function(...) paste0("<p class='small'>", ..., "</p>\n")
section <- function(id, title, ...) {
  body <- paste0(..., collapse = "")
  if (nzchar(body)) paste0("<h2 id='", id, "'>", title, "</h2>\n", body) else ""
}

n_tbl <- dendra %>% distinct(Group, Slice) %>% count(Group, name = "n_slices")
n_all <- sum(n_tbl$n_slices)

## ---- the checklist, with what was found next to each question --------------
## The table says whether an item is recorded. The page also says what is in the
## workbook, so that nobody has to look it up in the long table further down.
if (!is.null(readiness) && !is.null(qc)) {
  item_is <- function(text) grepl(text, readiness$item, ignore.case = TRUE)
  readiness$detail <- sub("^1 excluded slices", "1 excluded slice", readiness$detail)
  planes <- range(dendra$RetainedZPlanes)
  i <- item_is("planes") & readiness$status == "Recorded"
  if (any(i)) readiness$detail[i] <- if (planes[1] == planes[2]) paste(planes[1], "planes in every slice") else
    paste(planes[1], "to", planes[2], "planes, depending on the slice")

  ## Slices that are recorded but not a plain Pass are something to look at,
  ## not something "Not recorded", so give the counts.
  reg <- table(qc$registration_qc)
  i <- item_is("registration") & readiness$status != "Passed"
  if (any(i) && length(reg)) {
    no_entry <- tolower(names(reg)) == "not recorded"
    if (!any(no_entry)) readiness$status[i] <- "Check"
    reg <- reg[order(no_entry, tolower(names(reg)) != "pass")]
    readiness$detail[i] <- sub("marked Not recorded", "not recorded",
      paste0(slices(as.integer(reg)), " marked ", names(reg), collapse = ", "), ignore.case = TRUE)
  }

  sbr <- qc$minimum_SBR[!is.na(qc$minimum_SBR)]
  low <- sum(sbr < MIN_SBR)
  i <- item_is("background")
  if (any(i)) {
    if (low) readiness$status[i] <- "Check"
    readiness$detail[i] <- paste0("Minimum set in advance: ", MIN_SBR, ". ",
      if (!length(sbr)) "No values in the workbook" else paste("Lowest value:", fixed(min(sbr), 2)),
      if (low) paste0(", ", slices(low), " below the minimum") else "",
      if (length(sbr) && anyNA(dendra$SignalBackgroundRatio)) ", some images have no value" else "")
  }

  outside <- qc[qc$photoconversion_status != "PASS", ]
  i <- item_is("photoconversion")
  if (any(i)) readiness$detail[i] <- paste0(
    "Limits set in advance: green down by at least ", round(100 * MIN_GFP_LOSS),
    "%, red up at least ", MIN_RFP_FOLD, "-fold",
    if (nrow(outside)) paste0(". Outside them: ", paste(outside$Group, outside$Slice, collapse = "; ")) else "")
}

ok_status <- c("Recorded", "Yes", "Passed")
open_items <- if (is.null(readiness)) NULL else readiness[!readiness$status %in% ok_status, ]
warning_html <- if (is.null(readiness)) {
  "<div class='warn'>The pre-submission checklist table was not produced.</div>\n"
} else if (!nrow(open_items)) {
  "<div class='good'><strong>Input QC:</strong> all slices passed the automated checks.</div>\n"
} else {
  paste0("<div class='warn'><strong>Still to record or check before submission</strong><ul>",
         paste0("<li><strong>", esc(sub("([^?])$", "\\1:", open_items$item)), "</strong> ",
                esc(open_items$detail), "</li>", collapse = ""),
         "</ul></div>\n")
}

headline_text <- character()
if (!is.null(nonlinear_cmp) && nrow(nonlinear_cmp)) {
  headline_text <- c(headline_text,
    paste0("- ", nonlinear_cmp$comparison, ": p = ", fmt_p(nonlinear_cmp$p),
           " (", sig_text(nonlinear_cmp$p), ")"))
}

stats_text <- c(
  "DENDRA2 ANALYSIS: STATISTICS PERFORMED",
  "=======================================",
  paste("Workbook:", WORKBOOK),
  paste("Reference group:", GROUPS[1]),
  paste("Primary analysis:", PRIMARY_ANALYSIS),
  paste("Preparation handling:", PREP_STATUS),
  paste("Biological replicates:", paste(paste0(n_tbl$Group, " n=", n_tbl$n_slices), collapse = "; ")),
  "",
  if (!is.null(manifest)) paste0(manifest$order, ". ", manifest$analysis, " -- ", manifest$method) else
    "See analysis_log.txt for the full model specification.")
## stats_text is summarised in the HTML report; no separate file needed.

summary_text <- c(
  "DENDRA2 ANALYSIS SUMMARY",
  "=========================",
  paste("Workbook:", WORKBOOK),
  paste("Analysed:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste("Groups:", paste(paste0(n_tbl$Group, " n=", n_tbl$n_slices), collapse = "; ")),
  paste("Reference group:", GROUPS[1]),
  paste("Primary analysis:", PRIMARY_ANALYSIS),
  paste("Preparation handling:", PREP_STATUS),
  paste0("Baselines: GFP day ", BASELINE_GFP,
         "; RFP day ", BASELINE_RFP_DISPLAY, " post-conversion"),
  "",
  "HEADLINE TESTS",
  if (length(headline_text)) headline_text else "No headline table was produced.",
  "",
  ## Two facts about how the model was fitted, which a reader needs. The
  ## general warnings about not over-reading a p-value that used to sit here
  ## applied to any analysis ever run and told nobody anything about this one.
  "MODEL NOTES",
  paste0("The day-", BASELINE_RFP_DISPLAY,
         " post-conversion RFP anchor is excluded from the nonlinear likelihood."),
  "K is constrained above zero through log(K); plateau P is constrained to 0-1 through logit(P).")
writeLines(summary_text, file.path(RESULTS, "ANALYSIS_SUMMARY.txt"))

methods_text <- c(
  "METHODS REPORTING TEMPLATE — EDIT BRACKETED DETAILS BEFORE USE",
  "=============================================================",
  "",
  paste0("Longitudinal Dendra2 measurements were analysed in R (", R.version.string,
         "). The prespecified primary endpoint was the between-group difference in ",
         "the post-photoconversion RFP turnover-rate constant. Fraction retained was modelled as ",
         "(1-P)exp(-Kt)+P using nonlinear mixed effects, with log(K) and logit(P) parameterisations ",
         "to constrain K>0 and 0<P<1, and a slice-level random effect on log(K). ",
         "The normalised post-conversion baseline defined fraction(0)=1 structurally but was excluded ",
         "from the likelihood. Nested fixed-effect models were fitted by maximum likelihood and compared ",
         "with a likelihood-ratio test; pairwise rate ratios were Holm adjusted. ",
         if (ADJUST_FOR_PREP) "Preparation ID was included as a fixed blocking factor. "
         else "[Preparation/animal blocking was unavailable or non-identifiable; explain this limitation.] ",
         "Secondary linear mixed models used repeated measurements within slice and retained a random ",
         "Day slope whenever estimable, with random-intercept fallback only for singular/non-convergent fits. ",
         "All exclusions were recorded before analysis. [Add microscope, registration, retained-Z-plane, ",
         "signal/background and photoconversion QC details from the QC tables.]"),
  "",
  "Report the primary likelihood-ratio statistic, degrees of freedom and exact p-value,",
  "adjusted group K estimates with 95% confidence intervals, Holm-adjusted rate ratios,",
  "slice counts, preparation/animal counts, exclusions and leave-one-slice-out results.")
writeLines(methods_text, file.path(RESULTS, "METHODS_REPORTING_TEMPLATE.txt"))

## ---- main result -----------------------------------------------------------
main_html <- ""
if (!is.null(nonlinear_cmp) && nrow(nonlinear_cmp))
  main_html <- paste0(
    "<p>The curve (1 &minus; P) exp(&minus;K&thinsp;t) + P is fitted to the red signal of all slices together. ",
    "K is the rate of loss per day and P is the plateau, the share that is not lost. ",
    "The primary test (M1 vs M2) asks whether K differs between the groups. ",
    "The secondary test (M2 vs M3) asks the same about P.</p>\n",
    html_table(columns("Test" = first_up(tolower(nonlinear_cmp$role)), "Question" = nonlinear_cmp$comparison,
                       "Likelihood ratio" = fixed(nonlinear_cmp$likelihood_ratio, 2), "df" = nonlinear_cmp$df,
                       "p" = fmt_p(nonlinear_cmp$p), "Result" = sig_text(nonlinear_cmp$p)), numbers = 3:5))
if (!is.null(nonlinear_rates) && nrow(nonlinear_rates))
  main_html <- paste0(main_html,
    html_table(columns("Group" = nonlinear_rates$Group,
                       "Slices" = n_tbl$n_slices[match(nonlinear_rates$Group, as.character(n_tbl$Group))],
                       "Rate K (per day)" = fixed(nonlinear_rates$K_per_day, 3),
                       "95% CI" = interval(fixed(nonlinear_rates$K_CI_low, 3), fixed(nonlinear_rates$K_CI_high, 3)),
                       "Half-life (days)" = fixed(nonlinear_rates$half_life_days, 2),
                       "95% CI" = interval(fixed(nonlinear_rates$half_life_CI_low, 2), fixed(nonlinear_rates$half_life_CI_high, 2))),
               numbers = 2:6),
    note("Models use maximum likelihood. K is kept above 0 through log(K) and P between 0 and 1 through logit(P). ",
         "The image taken just after conversion sets the starting level to 1 and is not fitted as a data point. ",
         "Unrounded numbers: <code>tables/12_nonlinear_group_rates.csv</code> and ",
         "<code>tables/14_nonlinear_model_comparisons.csv</code>."))

## ---- figures ---------------------------------------------------------------
figure_file <- function(name) file.exists(file.path(FIGURES, paste0(name, ".png")))
figure <- function(name, title, caption) if (figure_file(name))
  paste0("<figure><h3>", title, "</h3>\n<img src='figures/", name, ".png' alt='", title, "'>\n<figcaption>",
         caption, "</figcaption></figure>\n") else ""

## The legend is written with the figure, so the page shows the same text.
## run_analysis.R moves it from the results folder to figures/ at the end.
legend_file <- Filter(file.exists, file.path(c(RESULTS, FIGURES), "Figure1_MAIN_LEGEND.txt"))
legend_html <- function() {
  if (!length(legend_file)) return("")
  txt <- readLines(legend_file[1], warn = FALSE, encoding = "UTF-8")
  para <- vapply(split(txt, cumsum(!nzchar(trimws(txt)))), function(p) paste(p[nzchar(trimws(p))], collapse = " "), "")
  para <- esc(para[nzchar(para)])
  para <- sub("^FIGURE [0-9]+[.] *(.*)$", "<strong>\\1</strong>", para)
  para <- sub("^(\\([A-H]\\))", "<strong>\\1</strong>", para)
  para <- gsub("+/-", "&plusmn;", para, fixed = TRUE)
  para <- gsub("(95% CI [0-9.]+)-([0-9.]+)", "\\1&ndash;\\2", para)
  paste0("<p>", para, "</p>", collapse = "\n")
}
panels <- list.files(FIGURES, "^Figure1_MAIN_panel.*[.]pdf$")
figures_html <- paste0(
  figure("Figure1_MAIN", "Figure 1 (main)",
         paste0(legend_html(),
                note("This is the figure intended for the manuscript. For the journal, use the vector version, ",
                     "<code>figures/Figure1_MAIN.pdf</code>. ",
                     if (length(panels)) paste0("The panels are also saved one by one (<code>", panels[1],
                                                "</code> etc.) for building a custom layout. ") else "",
                     if (length(legend_file))
                       "The legend above, ready to paste, is in <code>figures/Figure1_MAIN_LEGEND.txt</code>." else ""))),
  figure("FigureS1_per_replicate_metrics", "Figure S1: half-life and AUC of every slice",
         "<p>The half-life comes from a curve fitted to each slice on its own. The AUC, area under the curve, needs no model.</p>"),
  figure("FigureS2_GFP_synthesis", "Figure S2: unconverted (green) channel",
         "<p>Residual unconverted signal plus new synthesis; see the axis label for what this is and is not.</p>"),
  figure("FigureS3_model_diagnostics", "Figure S3: model diagnostics", ""),
  figure("FigureS4_decay_model_sensitivity", "Figure S4: sensitivity to the decay model", ""))

## ---- supporting tests ------------------------------------------------------
support_html <- ""
lmm <- if (is.null(headline)) NULL else headline[grepl("^(RFP|GFP): Group", headline$test), ]
if (!is.null(lmm) && nrow(lmm))
  support_html <- paste0(
    "<h3>Mixed models of the signal over all days</h3>\n",
    html_table(columns("Signal" = channel(sub(":.*$", "", lmm$test)),
                       "Question" = ifelse(grepl("x Day", lmm$test, fixed = TRUE),
                                           "Do the groups change at different rates? (group x day)",
                                           "Do the groups differ in level? (group)"),
                       "p" = fmt_p(lmm$p), "Result" = sig_text(lmm$p)), numbers = 3))

main_metrics <- c("RFP half-life (days)", "RFP AUC", "GFP AUC")
per_slice <- if (is.null(per_slice_tests)) NULL else per_slice_tests[per_slice_tests$metric %in% main_metrics, ]
if (!is.null(per_slice) && nrow(per_slice)) {
  per_slice$metric <- channel(per_slice$metric)
  one_table <- if (TWO_GROUP) {
    html_table(columns("Measure" = per_slice$metric, "Difference" = fixed(per_slice$difference, 2),
                       "95% CI" = interval(fixed(per_slice$ci_low, 2), fixed(per_slice$ci_high, 2)),
                       "p, Welch test" = fmt_p(per_slice$welch_p), "p, rank test" = fmt_p(per_slice$rank_p),
                       "Hedges' g" = fixed(per_slice$hedges_g, 2), "Cliff's delta" = fixed(per_slice$cliffs_delta, 2)),
               numbers = 2:7)
  } else {
    ## one row for each pair of groups, one column for each measure
    by_metric <- split(per_slice, factor(per_slice$metric, levels = channel(main_metrics)))
    d <- columns("Groups compared" = c("All groups at once (Kruskal-Wallis)", sub(" - ", " vs ", by_metric[[1]]$contrast, fixed = TRUE)))
    for (m in names(by_metric)) d[[m]] <- fmt_p(c(by_metric[[m]]$omnibus_kruskal_p[1], by_metric[[m]]$rank_p))
    html_table(d, numbers = 2:ncol(d))
  }
  support_html <- paste0(support_html,
    "<h3>One value for each slice</h3>\n",
    if (TWO_GROUP) paste0("<p>Difference: ", sub(" - ", " minus ", esc(per_slice$contrast[1]), fixed = TRUE),
                          ". The p-values are Holm-adjusted for the three measures.</p>\n") else
      "<p>The numbers are p-values of rank tests between two groups, Holm-adjusted within each measure.</p>\n",
    one_table,
    note("Every estimate is in <code>tables/08_group_comparisons.csv</code>. AUC, area under the curve of dF/F0 over the days."))
}
if (nzchar(support_html))
  support_html <- paste0("<p>These tests look at the same data in other ways. They support the main result and do not replace it.</p>\n",
                         support_html)

manifest_html <- if (is.null(manifest)) "" else
  html_table(columns("Analysis" = manifest$analysis, "Question" = manifest$question,
                     "Method" = manifest$method, "Role" = manifest$role), class = "full")

## ---- input quality control -------------------------------------------------
qc_html <- ""
if (!is.null(qc) && nrow(qc)) {
  ## "REVIEW: RFP fold increase below threshold" reads "Red fold increase below threshold"
  verdict <- function(x) {
    x <- tolower(sub("^(WARNING|REVIEW|NOT ASSESSABLE): *", "", x))
    x <- sub("timepoint(s)", "day", sub("measurement(s)", "value", x, fixed = TRUE), fixed = TRUE)
    first_up(sub("rfp", "red", sub("gfp", "green", sub("df/f0", "dF/F0", sub("qc", "check", x)))))
  }
  missing_days <- ifelse(is.na(qc$missing_days) | !nzchar(qc$missing_days), "none",
                         paste(ifelse(grepl(",", qc$missing_days), "days", "day"), qc$missing_days))
  measured <- columns("Group" = qc$Group, "Slice" = qc$Slice, "Days measured" = qc$days_present,
                      "Missing days" = missing_days,
                      "Missing values" = qc$missing_measurements,
                      "Planes kept" = qc$retained_z_planes, "Registration" = qc$registration_qc,
                      "Signal to background" = fixed(qc$minimum_SBR, 2), "Check" = verdict(qc$status))
  if (all(is.na(qc$minimum_SBR))) measured$`Signal to background` <- NULL
  numbers <- which(names(measured) %in% c("Missing values", "Planes kept", "Signal to background"))
  converted <- columns("Group" = qc$Group, "Slice" = qc$Slice,
                       "Green before" = fixed(qc$GFP_pre, 0), "Green after" = fixed(qc$GFP_post, 0),
                       "Green lost" = ifelse(is.na(qc$GFP_loss_fraction), "", paste0(fixed(100 * qc$GFP_loss_fraction, 0), "%")),
                       "Red before" = fixed(qc$RFP_pre, 0), "Red after" = fixed(qc$RFP_post, 0),
                       "Red, after / before" = fixed(qc$RFP_fold_increase, 2),
                       "Check" = verdict(qc$photoconversion_status))
  qc_html <- paste0(
    "<h3>Images of each slice</h3>\n",
    "<p>Day ", BASELINE_GFP, " is the image before conversion and day ", BASELINE_RFP, " is the one taken just after it. ",
    "Every column, unrounded, is in <code>tables/00_input_QC.csv</code>.</p>\n",
    html_table(measured, numbers = numbers),
    "<h3>Photoconversion of each slice</h3>\n",
    "<p>Mean brightness just before and just after conversion. Limits set in advance: green down by at least ",
    round(100 * MIN_GFP_LOSS), "%, red up at least ", MIN_RFP_FOLD, "-fold.</p>\n",
    html_table(converted, numbers = 3:8))
}
left_out <- if (is.null(exclusions) || !nrow(exclusions)) NULL else
  unique(exclusions[c("Group", "Slice", "ExclusionReason")])
qc_html <- paste0(qc_html, "<h3>Slices left out</h3>\n",
  if (is.null(left_out)) "<p>None. Every slice in the workbook was analysed.</p>\n" else
    html_table(setNames(left_out, c("Group", "Slice", "Reason"))))

checklist_html <- if (is.null(readiness)) "" else
  html_table(columns("Question" = readiness$item, "Status" = readiness$status, "Detail" = readiness$detail),
             class = "full checks")

parts <- list(
  c("main", "Main result: rate of red signal loss", main_html),
  c("figures", "Figures", figures_html),
  c("support", "Supporting tests", support_html),
  c("statistics", "What statistics were performed?", manifest_html),
  c("quality", "Input quality control", qc_html),
  c("before", "Before reporting these results", checklist_html))
parts <- parts[vapply(parts, function(p) nzchar(p[3]), logical(1))]

fact <- function(name, value) paste0("<dt>", name, "</dt><dd>", value, "</dd>")
html <- paste0("<!doctype html>\n<html lang='en'><head><meta charset='utf-8'>",
"<meta name='viewport' content='width=device-width, initial-scale=1'><title>Dendra2 Analysis Report</title>\n",
"<style>body{font-family:Arial,sans-serif;font-size:15px;max-width:1040px;margin:32px auto;color:#17202a;line-height:1.5;padding:0 24px}",
"h1{color:#1f4e78;font-size:30px;margin:0 0 14px}h2{color:#b34f0d;font-size:22px;border-bottom:2px solid #f4d7c6;padding-bottom:5px;margin:44px 0 14px}",
"h3{color:#1f4e78;font-size:17px;margin:28px 0 8px}p{margin:8px 0 12px}",
"dl{background:#f2f6f9;padding:14px 18px;border-left:5px solid #1f4e78;margin:0;display:grid;grid-template-columns:190px 1fr;gap:5px 14px}",
"dt{font-weight:bold}dd{margin:0}nav{margin:18px 0 0}nav a{color:#1f4e78;margin-right:18px;white-space:nowrap}",
".good,.warn{padding:12px 18px;margin:14px 0}.good{background:#eaf5e4;border-left:5px solid #4f8a3b}",
".warn{background:#fff4dd;border-left:5px solid #d88b00}.warn ul{margin:8px 0 0;padding-left:20px}.warn li{margin:3px 0}",
".box{overflow-x:auto;margin:12px 0 20px}table{border-collapse:collapse;font-size:14px}table.full{width:100%}",
"th{background:#1f4e78;color:white;text-align:left;padding:8px 14px;vertical-align:bottom}td{border-bottom:1px solid #d9e1e7;padding:7px 14px;vertical-align:top}",
"table:not(.full) td,.checks td:nth-child(-n+2){white-space:nowrap}.num{text-align:right;font-variant-numeric:tabular-nums}",
"tbody tr:nth-child(even){background:#f7f9fa}figure{margin:0 0 34px}img{display:block;max-width:100%;max-height:1000px;margin:10px 0 14px}",
"figcaption{font-size:14px;max-width:920px}code{background:#eef2f4;padding:1px 4px;font-size:92%}.small{font-size:13px;color:#59636d}",
## Paper: A4, dark letters on white in the table heads, no short table, row or
## figure cut in two, at least three rows of a long table on each page, and the
## table head again on every page.
"@page{size:A4;margin:16mm 14mm}@media print{body{font-size:10pt;max-width:none;margin:0;padding:0}nav{display:none}",
"h1{font-size:20pt}h2{font-size:14pt;margin-top:18pt}h3{font-size:11.5pt;margin-top:14pt}h2,h3,p:has(+.box){break-after:avoid}",
"dl,.good,.warn,tbody tr{-webkit-print-color-adjust:exact;print-color-adjust:exact}dl,.good,.warn,.whole,ul,tr{break-inside:avoid}p{orphans:3;widows:3}",
".box{overflow:visible}table{font-size:8.5pt}th{background:white;color:#1f4e78;border-bottom:1.2pt solid #1f4e78;padding:4pt 5pt}td{padding:3.5pt 5pt}",
"table:not(.full) td:last-child{white-space:normal}tbody tr:nth-child(-n+2){break-after:avoid}tbody tr:nth-last-child(-n+2){break-before:avoid}",
"thead{display:table-header-group}img{max-height:165mm;break-inside:avoid;break-after:avoid}figcaption{font-size:9pt;max-width:none}.small{font-size:8.5pt}}",
"</style></head><body>\n",
## The old subtitle announced the report as machine-generated, which is the
## first thing any reader saw. The run date and workbook below already say
## everything that line was there to say.
"<h1>Dendra2 turnover analysis</h1>\n<dl>",
fact("Workbook", esc(basename(WORKBOOK))),
fact("Analysed", esc(format(Sys.time(), "%Y-%m-%d %H:%M"))),
fact("Groups", esc(paste0(n_tbl$Group, " (", slices(n_tbl$n_slices), ")", collapse = ", "))),
fact("Reference group", esc(GROUPS[1])),
fact("Primary analysis", esc(PRIMARY_ANALYSIS)),
fact("Animals or preparations", esc(PREP_STATUS)),
fact("Baselines", paste0("Green (GFP): day ", BASELINE_GFP, ", before conversion. Red (RFP): day ",
                         BASELINE_RFP_DISPLAY, ", just after conversion.")),
"</dl>\n", warning_html,
"<nav>", paste0("<a href='#", vapply(parts, `[`, "", 1), "'>", sub(":.*$", "", vapply(parts, `[`, "", 2)), "</a>", collapse = " "), "</nav>\n",
paste0(vapply(parts, function(p) section(p[1], p[2], p[3]), ""), collapse = ""),
"<h2>How to report this responsibly</h2><ul><li>Treat each slice as the repeated-measures unit; document whether slices are nested within the same animal/preparation.</li>",
"<li>Report estimates, confidence intervals and exact adjusted p-values alongside individual-slice data.</li>",
"<li>Check model diagnostics and leave-one-slice-out results before making a strong claim.</li>",
"<li>The nonlinear M1 vs M2 likelihood-ratio test is the prespecified primary test of a group difference in RFP turnover rate.</li>",
"<li>Resolve or explicitly justify every open item in the checklist above.</li></ul>",
"<p class='small'>The full numbers are in <code>tables/</code>. The detailed logs of every step are in <code>run details/</code>.</p></body></html>")
writeLines(html, file.path(RESULTS, "Dendra2_Analysis_Report.html"), useBytes = TRUE)
message("Report written to ", file.path(RESULTS, "Dendra2_Analysis_Report.html"))

## 08 left these two tables only for the page above.
unlink(table_path(c("00_statistics_performed.csv", "09_headline_summary.csv")))
