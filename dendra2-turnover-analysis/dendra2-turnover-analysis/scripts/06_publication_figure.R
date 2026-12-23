## 06_publication_figure.R -- the composite main-text figure.

source("00_setup.R")
source("figure_drawing.R")
suppressPackageStartupMessages(library(nlme))

message("Building the composite publication figure...")

## ---- refit the primary model (nlme objects are not carried in the RDS) -----
dn <- decay_fit %>% as.data.frame()
grp <- groupedData(frac ~ t | SliceID, data = dn)
ctrl <- nlmeControl(maxIter = 300, msMaxIter = 300, pnlsMaxIter = 30,
                    pnlsTol = 0.05, returnObject = TRUE)
fixed_m2 <- list(logK = reformulate("Group", response = "logK"),
                 logitP = reformulate("1", response = "logitP"))
m2 <- nlme(frac ~ (1 - plogis(logitP)) * exp(-exp(logK) * t) + plogis(logitP),
           data = grp, fixed = fixed_m2, random = logK ~ 1 | SliceID,
           start = c(log(0.15), rep(0, N_GROUP - 1), qlogis(0.25)),
           method = "ML", na.action = na.fail, control = ctrl)

beta <- fixef(m2); V <- vcov(m2)
k_names <- grep("^logK", names(beta), value = TRUE)
p_name <- if ("logitP" %in% names(beta)) "logitP" else "logitP.(Intercept)"
df_fix <- summary(m2)$fixDF$X[[1]]
tcrit <- qt(0.975, df_fix)

Xg <- model.matrix(~ Group, data = data.frame(Group = factor(GROUPS, levels = GROUPS)))
rownames(Xg) <- GROUPS

## ---- fitted curve + 95% band by the delta method ---------------------------
curve_for <- function(g, tt) {
  xk <- Xg[g, ]
  K <- exp(sum(xk * beta[k_names])); P <- plogis(unname(beta[p_name]))
  fit <- (1 - P) * exp(-K * tt) + P
  d_logK <- -(1 - P) * tt * K * exp(-K * tt)
  d_logitP <- P * (1 - P) * (1 - exp(-K * tt))
  se <- vapply(seq_along(tt), function(i) {
    gv <- setNames(rep(0, length(beta)), names(beta))
    gv[k_names] <- d_logK[i] * xk; gv[p_name] <- d_logitP[i]
    sqrt(as.numeric(t(gv) %*% V %*% gv))
  }, numeric(1))
  data.frame(Group = g, Day = tt + BASELINE_RFP, fit = fit,
             lo = pmax(0, fit - 1.96 * se), hi = pmin(1, fit + 1.96 * se))
}
band <- bind_rows(lapply(GROUPS, curve_for, tt = seq(0, max(dn$t), length.out = 200)))
band$Group <- factor(band$Group, levels = GROUPS)

## ---- per-group rate, half-life, and pairwise ratios ------------------------
rates <- bind_rows(lapply(GROUPS, function(g) {
  gv <- setNames(rep(0, length(beta)), names(beta)); gv[k_names] <- Xg[g, ]
  est <- sum(Xg[g, ] * beta[k_names]); se <- sqrt(as.numeric(t(gv) %*% V %*% gv))
  data.frame(Group = g, half_life = log(2) / exp(est),
             hl_lo = log(2) / exp(est + tcrit * se),
             hl_hi = log(2) / exp(est - tcrit * se))
}))
rates$Group <- factor(rates$Group, levels = GROUPS)

pair_list <- combn(GROUPS, 2, simplify = FALSE)
pairs_df <- bind_rows(lapply(pair_list, function(p) {
  gv <- setNames(rep(0, length(beta)), names(beta))
  gv[k_names] <- Xg[p[2], ] - Xg[p[1], ]
  est <- sum(gv * beta); se <- sqrt(as.numeric(t(gv) %*% V %*% gv))
  data.frame(group1 = p[1], group2 = p[2], ratio = exp(est),
             lo = exp(est - tcrit * se), hi = exp(est + tcrit * se),
             p_raw = 2 * pt(-abs(est / se), df_fix))
}))
pairs_df$p_adj <- p.adjust(pairs_df$p_raw, "holm")

## ---- per-slice half-life ---------------------------------------------------
per_slice <- coef(m2)
slice_map <- dn %>% distinct(SliceID, Group)
slice_map <- slice_map[match(rownames(per_slice), slice_map$SliceID), ]
logK_cols <- grep("^logK", names(per_slice), value = TRUE)
per_slice_K <- data.frame(
  SliceID = rownames(per_slice), Group = slice_map$Group,
  logK = vapply(seq_len(nrow(per_slice)), function(i)
    sum(as.numeric(per_slice[i, logK_cols]) * Xg[as.character(slice_map$Group[i]), ]),
    numeric(1)))
per_slice_K$half_life <- log(2) / exp(per_slice_K$logK)

## ---- significance annotation ------------------------------------------------
## Conventional asterisk coding. Exact p-values also go in the legend text,
## because asterisks alone are not an acceptable substitute in most journals.
stars <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else "n.s."
}

## Brackets are drawn only for comparisons that are significant after
sig_pairs <- if (TWO_GROUP) {
  pairs_df
} else if (N_GROUP <= 3) {
  pairs_df[pairs_df$p_adj < 0.05, , drop = FALSE]
} else {
  pairs_df[0, , drop = FALSE]
}

## ---- green signal: group means and the group x day interaction -------------
fitted_obj <- readRDS(file.path(RESULTS, "fitted_objects.rds"))
gfp_av <- anova(fitted_obj$m_gfp)
gfp_p <- if ("Day:Group" %in% rownames(gfp_av)) gfp_av["Day:Group", "Pr(>F)"] else NA
gfp_s <- gfp_model %>% group_by(Group, Day) %>%
  summarise(n = sum(!is.na(GFP_dFF0)), mean = mean(GFP_dFF0, na.rm = TRUE),
            sem = sd(GFP_dFF0, na.rm = TRUE) / sqrt(n), .groups = "drop")

## ---- rate ratios against the reference group --------------------------------
ref <- GROUPS[1]
fp <- pairs_df[pairs_df$group1 == ref, , drop = FALSE]
if (!nrow(fp)) fp <- pairs_df
fp$mark <- vapply(fp$p_adj, stars, character(1))

## ---- draw the composite, then each panel on its own ------------------------
## The drawing itself is in figure_drawing.R.
fig <- c(figure_design(), list(
  red = dn, band = band, plateau = plogis(unname(beta[p_name])),
  halflife = data.frame(Group = per_slice_K$Group, value = per_slice_K$half_life),
  halflife_est = data.frame(Group = rates$Group, value = rates$half_life,
                            lo = rates$hl_lo, hi = rates$hl_hi),
  brackets = data.frame(group1 = sig_pairs$group1, group2 = sig_pairs$group2, p = sig_pairs$p_adj,
                        mark = vapply(sig_pairs$p_adj, stars, character(1))),
  green = as.data.frame(gfp_model), green_mean = as.data.frame(gfp_s),
  green_p = gfp_p, green_mark = stars(gfp_p), ratio = fp))

save_main_figure(fig, "Figure4_MAIN_publication")
save_main_panels(fig, c("Figure4A_turnover_curves", "Figure4B_halflife",
                        "Figure4C_new_synthesis", "Figure4D_effect_size"))

## ---- the figure legend, as manuscript text ---------------------------------
n_by <- dendra %>% distinct(Group, Slice) %>% count(Group)
n_txt <- paste(sprintf("%s, n = %d slices", n_by$Group, n_by$n), collapse = "; ")
plateau_val <- plogis(unname(beta[p_name]))
hl_txt <- paste(sprintf("%s %.1f days (95%% CI %.1f-%.1f)",
                        rates$Group, rates$half_life, rates$hl_lo, rates$hl_hi),
                collapse = "; ")
ratio_txt <- paste(sprintf("%s versus %s, rate ratio %.2f (95%% CI %.2f-%.2f, P = %s)",
                           fp$group2, fp$group1, fp$ratio, fp$lo, fp$hi,
                           format.pval(fp$p_adj, digits = 2, eps = 1e-4)),
                   collapse = "; ")

legend_txt <- c(
  "FIGURE 1. Turnover of the photoconverted Dendra2 pool.",
  "",
  paste0("(A) Fraction of photoconverted (red) signal retained over the chase. ",
         if (length(fig$sets) > 1) paste0("One panel each for ", paste(fig$titles, collapse = ", "), ". "),
         "Thin lines and small points, individual slices; the open circle at day ",
         BASELINE_RFP_DISPLAY, " post-conversion denotes the structural normalisation ",
         "anchor, which defines ",
         "fraction = 1 and was excluded from the likelihood; thick lines, population ",
         "fit of the constrained nonlinear mixed-effects model; shaded bands, 95% ",
         "confidence intervals of the fit; dashed grey line, shared plateau (",
         sprintf("%.2f", plateau_val), ")."),
  "",
  paste0("(B) Half-life of the decaying component per slice. Points, individual ",
         "slices; bar and whiskers beside them, model-based group estimate and its 95% CI. ",
         if (nrow(sig_pairs)) "P above a bracket, Holm-adjusted comparison of the rate constants. ",
         "Half-lives: ", hl_txt, "."),
  "",
  paste0("(C) Recovery of the unconverted (green) signal, expressed as dF/F0. ",
         "Thin lines, individual slices; symbols, group mean +/- s.e.m. ",
         "The P value above the panel is the group x day interaction from the linear mixed model ",
         "(P = ", format.pval(gfp_p, digits = 2, eps = 1e-4), ")."),
  "",
  paste0("(D) Turnover rate of each group divided by that of ", fp$group1[1], " (rate ratio), with ",
         "95% CI. ", fp$group1[1], " is the reference, so its own ratio is 1 (dashed line). ",
         ratio_txt, "."),
  "",
  paste0(n_txt, ". Rate constants were compared by a prespecified maximum-likelihood ",
         "likelihood-ratio test on the group effect on log(K); pairwise contrasts are ",
         "Holm-adjusted. Asterisks: *P < 0.05, **P < 0.01, ***P < 0.001; n.s., not ",
         "significant. Exact P values are given above and in the accompanying tables."),
  "",
  "NOTE: the slice is the repeated-measures unit. Report the number of animals or",
  "preparations separately; slices sharing a preparation are not independent.")

writeLines(legend_txt, file.path(RESULTS, "Figure4_LEGEND.txt"))
message("  legend: Figure4_LEGEND.txt")

save_table(rates, "16_main_figure_group_rates")
save_table(pairs_df, "16_main_figure_rate_ratios")
message("\nComposite publication figure written to ", normalizePath(FIGURES))
