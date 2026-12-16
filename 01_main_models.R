# ==============================================================================
# 01_main_models.R -- Who supports CBAM, why, and how costs matter
#
# Models (partial proportional odds probit, extended sample, N = 9,163):
#   Model 1     socio-demographic characteristics
#   Model 1+w1  + wave-1 support
#   Model 2     + the three motivations
#   Model 3     + cost concern (1-5) and expected cost (one indicator per answer)
#
# Outputs
#   Table 3   tab:ame_extended   AMEs on P(support or strong support), fit, Shapley
#   Table 4   tab:cbam_ame_cat   Model 2, motivations, each response category
#   Table 6   tab:cost_ame_cat   Model 3, cost perceptions, each response category
#   Table D1  tab:coef_ppo       Model 2 coefficients at each threshold
#   Table E2  tab:shapley        fit by model and Shapley decomposition
#   Table E3  tab:cbam_ols       OLS versions of Models 1, 1+w1 and 2
#   out/01_main.rds              estimates used by later scripts and Figure 1
#
# AMEs of Models 1, 1+w1 and 2 are averaged over the fixed 2,500-respondent
# evaluation subsample (DS_E), those of Model 3 over all 9,163 respondents, as
# in the paper. Robust (sandwich) delta-method standard errors throughout.
# ==============================================================================

if (!exists("fit_ppo")) source("R/00_setup.R")
hr("01. Main models")
t0 <- Sys.time()
RES <- list()

AME_VARS <- c("CBAM_w1", SOCIO, MOT_Z3, COSTS)
EV <- list(M1 = DS_E, M1w = DS_E, M2 = DS_E, M3 = datE)

# ------------------------------------------------------------------------------
# 1. The four models
# ------------------------------------------------------------------------------
for (k in names(SPEC)) {
  r <- run_ppo(SPEC[[k]], datE, intersect(AME_VARS, SPEC[[k]]), k, ev = EV[[k]])
  r$mcf <- mcf(r$m, datE)
  r$par <- par_test(r$m, datE)
  r$Vmod <- vcov(r$m)[colnames(r$S), colnames(r$S)]
  r$ame_mod <- list(est = r$ame$est, V = ame_V(r, r$Vmod))
  r$G <- NULL
  RES[[k]] <- r
  cat(sprintf("%-4s McFadden = %.3f | parallel lines chi2 = %.0f | %s\n", k, r$mcf, r$par["LR"],
              format(Sys.time() - t0, digits = 3)))
}

# ------------------------------------------------------------------------------
# 2. Fit: pseudo-R2 of the partial probit and R2 of OLS
# ------------------------------------------------------------------------------
PROG <- list(socio = CTRL_T, socio_w1 = c(CTRL_T, "CBAM_w1"),
             full = c(CTRL_T, "CBAM_w1", MOT_Z3), socio_mot = c(CTRL_T, MOT_Z3),
             costs = SPEC$M3)
RES$prog <- sapply(PROG, function(tt) c(
  ppo = mcf(fit_ppo(tt, datE), datE),
  ols = summary(lm(reformulate(tt, "CBAM2_ord"), data = datE))$r.squared))
print(round(RES$prog, 3))

# ------------------------------------------------------------------------------
# 3. OLS (HC2)
# ------------------------------------------------------------------------------
RES$ols <- lapply(SPEC[c("M1", "M1w", "M2")], function(tt) {
  o <- ols_hc2(reformulate(tt, "CBAM2_ord"), datE); s <- summary(o$m)
  list(ct = o$ct, r2 = s$r.squared, ar2 = s$adj.r.squared, N = nobs(o$m))
})

# ------------------------------------------------------------------------------
# 4. Shapley decomposition of the gain in fit from the three motivations
#    (average gain over all orders of entry; the other regressors always in)
# ------------------------------------------------------------------------------
shapley3 <- function(always, method, d = datE, mots = MOT_Z3) {
  ll0 <- null_ll(d)
  fitv <- function(S) {
    tt <- c(always, S)
    if (method == "ols") return(summary(lm(reformulate(tt, "CBAM2_ord"), data = d))$r.squared)
    1 - as.numeric(logLik(fit_ppo(tt, d))) / ll0
  }
  k <- length(mots)
  subs <- c(list(character(0)), unlist(lapply(1:k, function(j) combn(mots, j, simplify = FALSE)),
                                       recursive = FALSE))
  key <- function(s) if (!length(s)) "0" else paste(sort(s), collapse = "|")
  V <- setNames(lapply(subs, fitv), sapply(subs, key))
  phi <- sapply(mots, function(b) {
    oth <- setdiff(mots, b); tot <- 0
    for (j in 0:length(oth)) {
      cmb <- if (j == 0) list(character(0)) else combn(oth, j, simplify = FALSE)
      w <- factorial(j) * factorial(k - j - 1) / factorial(k)
      for (S in cmb) tot <- tot + w * (V[[key(c(S, b))]] - V[[key(S)]])
    }
    tot
  })
  data.frame(term = mots, phi = phi, share = 100 * phi / sum(phi))
}
ALWAYS <- c(CTRL_T, "CBAM_w1")
RES$shap <- list(M2_ppo = shapley3(ALWAYS, "ppo"), M2_ols = shapley3(ALWAYS, "ols"),
                 M3_ppo = shapley3(c(ALWAYS, COSTS), "ppo"))
print(lapply(RES$shap, function(x) round(x$share, 1)))

# ------------------------------------------------------------------------------
# 5. Predicted probabilities by motivation score (Figure 1), Model 2
#    Average predicted probability of each answer when one motivation is set
#    to each grid value and everything else is as observed; robust delta method.
# ------------------------------------------------------------------------------
GRID <- seq(-2.5, 2.5, by = 0.25)
r2 <- RES$M2
GX <- list()
for (z in MOT_Z3) for (v in GRID) { x <- DS_E; x[[z]] <- v; GX[[paste(z, v, sep = "|")]] <- clm_design(r2$m, x) }
pvec <- function(th) unlist(lapply(GX, function(X) colMeans(clm_P(r2$m, X, th))))
jp <- jacobian(pvec, r2$th)
se_p <- sqrt(pmax(diag(jp$J %*% r2$V %*% t(jp$J)), 0))
meta <- do.call(rbind, strsplit(names(GX), "|", fixed = TRUE))
RES$curves <- data.frame(motive = rep(meta[, 1], each = 5), level = rep(as.numeric(meta[, 2]), each = 5),
                         category = rep(CATS, length(GX)), prob = 100 * jp$est, se = 100 * se_p)

# ==============================================================================
# 6. Tables
# ==============================================================================
q <- function(k) RES[[k]]$ame
cell <- function(k, v, d = 2) {               # estimate and SE strings, "" if absent
  nm <- paste0(v, "|sup")
  if (!nm %in% names(q(k)$est)) return(c("", ""))
  x <- pick(q(k), nm); c(fe(x$est, x$p, d), fs(x$se, d))
}
MODS <- c("M1", "M1w", "M2", "M3")
shp <- list(M2 = RES$shap$M2_ppo, M3 = RES$shap$M3_ppo)

# --- Table 3 ------------------------------------------------------------------
body <- c(" & Model 1 & \\makecell{Model 1\\\\+ wave 1} & Model 2 & Model 3 \\\\", "\\midrule",
          "\\multicolumn{5}{l}{\\textit{Socioeconomic characteristics}} \\\\[2pt]")
lab3 <- c(CBAM_w1 = "CBAM support, wave 1", Genre = "Female", Age_c = "Age", Education = "Education",
          Revenu = "Income", has_child = "Has child")
for (v in names(lab3)) {
  cc <- sapply(MODS, function(k) cell(k, v))
  body <- c(body, rows2(paste("\\quad", lab3[[v]]), cc[1, ], cc[2, ]))
}
body <- c(body, "\\multicolumn{5}{l}{\\textit{Motivation for CBAM (1 SD)}} \\\\[2pt]")
for (v in MOT_Z3) {
  cc <- sapply(MODS, function(k) cell(k, v))
  sh <- c("", "", sprintf("[%s\\%%]", formatC(shp$M2$share[shp$M2$term == v], format = "f", digits = 0)),
          sprintf("[%s\\%%]", formatC(shp$M3$share[shp$M3$term == v], format = "f", digits = 0)))
  body <- c(body, rows2(paste("\\quad", LAB[[v]]), cc[1, ], cc[2, ]),
            sprintf(" & %s \\\\", paste(sh, collapse = " & ")))
}
body <- c(body, "\\multicolumn{5}{l}{\\textit{Cost perceptions}} \\\\[2pt]")
cc <- cell("M3", "CostConcern")
body <- c(body, rows2("\\quad Cost concern (1 point)", c("", "", "", cc[1]), c("", "", "", cc[2])))
for (k in names(COST_LEV)) {
  cc <- cell("M3", paste0("CostExp6", k))
  body <- c(body, rows2(paste("\\quad", COST_LEV[[k]]), c("", "", "", cc[1]), c("", "", "", cc[2])))
}
body <- c(body, "\\midrule",
          "Employment status and prefecture & \\multicolumn{4}{c}{Yes}\\\\",
          sprintf("Observations & \\multicolumn{4}{c}{%s}\\\\", fmt_n(nrow(datE))),
          sprintf("McFadden pseudo-$R^{2}$ & %s \\\\", paste(formatC(sapply(MODS, function(k) RES[[k]]$mcf),
                                                                       format = "f", digits = 3), collapse = " & ")),
          sprintf("OLS $R^{2}$ & %s \\\\", paste(formatC(RES$prog["ols", c("socio", "socio_w1", "full", "costs")],
                                                         format = "f", digits = 3), collapse = " & ")),
          sprintf("Parallel-lines test ($\\chi^{2}$) & %s \\\\",
                  paste(sapply(MODS, function(k) paste0(formatC(RES[[k]]$par["LR"], format = "f", digits = 0),
                                                         st(RES[[k]]$par["p"]))), collapse = " & ")))
wtex(tex_table("tab:ame_extended", "Why do people support CBAM? Average marginal effects, extended sample",
               "@{}l*{4}{>{\\centering\\arraybackslash}p{1.85cm}}@{}", body,
               paste0(NOTE_STARS, " Average marginal effects on the probability of supporting or strongly supporting CBAM, in percentage points; robust delta-method standard errors in parentheses. Brackets: share of the motivations' gain in pseudo-$R^{2}$ attributable to each (Shapley decomposition, averaged over all orders of entry; in Model~3, the cost perceptions are treated as controls). OLS $R^{2}$: same specifications estimated by OLS on the five-point scale. Motivations: one SD; binary variables: 0 to 1; cost concern: one point on the five-point scale; expected cost: each answer against ``will not increase much''. Last row: test of the partial against the standard ordered probit.")),
     "tab_ame_extended.tex")

# --- Table 4 ------------------------------------------------------------------
catrows <- function(k, v, lab) {
  x <- pick(q(k), paste0(v, "|cat", 1:5)); rows2(lab, fe(x$est, x$p), fs(x$se))
}
body <- c(" & \\makecell{Strongly\\\\oppose} & Oppose & Neutral & Support & \\makecell{Strongly\\\\support} \\\\",
          "\\midrule")
for (v in MOT_Z3) body <- c(body, catrows("M2", v, paste("\\quad", LAB[[v]])))
body <- c(body, "\\midrule", "Wave-1 support, socio-demographics & \\multicolumn{5}{c}{Yes} \\\\",
          "Employment status and prefecture & \\multicolumn{5}{c}{Yes} \\\\",
          sprintf("Observations & \\multicolumn{5}{c}{%s} \\\\", fmt_n(nrow(datE))))
wtex(tex_table("tab:cbam_ame_cat", "Where do respondents move? Average marginal effects of the motivations on each response category",
               "@{}l*{5}{>{\\centering\\arraybackslash}p{1.6cm}}@{}", body,
               paste0(NOTE_STARS, " Effect of one SD of each motivation on the probability of each response, in percentage points; robust delta-method standard errors in parentheses. Model~2, extended sample."),
               pre = "\\setlength{\\tabcolsep}{4pt}"), "tab_cbam_ame_cat.tex")

# --- Table 6 ------------------------------------------------------------------
body <- c(" & \\makecell{Strongly\\\\oppose} & Oppose & Neutral & Support & \\makecell{Strongly\\\\support} \\\\",
          "\\midrule")
x <- pick(q("M3"), paste0("CostConcern|cat", 1:5))
body <- c(body, sprintf("\\quad Cost concern (1 point) & %s\\\\", paste(fe(x$est, x$p), collapse = " & ")),
          sprintf(" & %s  \\\\", paste(fs(x$se), collapse = " & ")),
          "\\multicolumn{6}{@{}l}{\\quad \\textit{Expected cost (reference: ``will not increase much'')}} \\\\[1pt]")
lab6 <- c(`2` = "Up to 10,000 yen", `3` = "10,000--30,000 yen", `4` = "30,000--50,000 yen",
          `5` = "More than 50,000 yen", `6` = "``I'm not sure''")
for (k in names(lab6)) {
  x <- pick(q("M3"), paste0("CostExp6", k, "|cat", 1:5))
  body <- c(body, sprintf("\\quad\\quad %s & %s \\\\", lab6[[k]], paste(fe(x$est, x$p), collapse = " & ")),
            sprintf(" & %s  \\\\", paste(fs(x$se), collapse = " & ")))
}
SH_REF <- mean(datE$CostExp6 == "1"); SH_NS <- mean(datE$CostExp6 == "6")
body <- c(body, "\\midrule", "Controls of Model~2 & \\multicolumn{5}{c}{Yes} \\\\",
          sprintf("McFadden pseudo-$R^{2}$ & \\multicolumn{5}{c}{%.3f (Model~2: %.3f)} \\\\", RES$M3$mcf, RES$M2$mcf),
          sprintf("Observations & \\multicolumn{5}{c}{%s} \\\\", fmt_n(nrow(datE))))
wtex(tex_table("tab:cost_ame_cat", "How do costs matter? Average marginal effects of cost perceptions on each response category",
               "@{}l*{5}{c}@{}", body,
               sprintf("%s Model~3, extended sample: partial proportional odds probit. Effect on the probability of each response, in percentage points; robust delta-method standard errors in parentheses. Cost concern: one more point on the five-point scale. Expected cost: each answer against ``will not increase much'' (%s\\%% of respondents); %s\\%% answer ``I'm not sure''. Controls: motivations, wave-1 support, socio-demographic characteristics, employment status and prefecture. Last column: sum of the last two.",
                       NOTE_STARS, pct(SH_REF), pct(SH_NS)),
               pre = "\\setlength{\\tabcolsep}{3.5pt}"), "tab_cost_ame_cat.tex")

# --- Table D1: Model 2 coefficients at each threshold --------------------------
# ordinal's nominal effects shift the thresholds: the coefficient on the latent
# propensity at threshold j is minus the nominal effect.
thr <- c("1|2", "2|3", "3|4", "4|5")
coefD <- function(v) {
  nm <- paste0(thr, ".", v); e <- -r2$th[nm]; s <- sqrt(diag(r2$V)[nm])
  rows2(paste("\\quad", c(LAB, CBAM_w1 = "CBAM support, wave 1")[[v]]),
        fe(e, 2 * pnorm(-abs(e / s)), 3), fs(s, 3))
}
body <- c(" & \\multicolumn{4}{c}{Threshold} \\\\", "\\cmidrule(lr){2-5}",
          " & \\makecell{1$\\vert$2\\\\(above\\\\strong\\\\opposition)} & \\makecell{2$\\vert$3\\\\(above\\\\opposition)} & \\makecell{3$\\vert$4\\\\(above\\\\neutral)} & \\makecell{4$\\vert$5\\\\(strong\\\\support)} \\\\",
          "\\midrule")
for (v in c("CBAM_w1", SOCIO)) body <- c(body, coefD(v))
body <- c(body, "\\noalign{\\vskip 2pt}")
for (v in MOT_Z3) body <- c(body, coefD(v))
body <- c(body, "\\midrule", "Employment status and prefecture & \\multicolumn{4}{c}{Yes, common coefficients} \\\\",
          sprintf("Log-likelihood & \\multicolumn{4}{c}{$-$%s} \\\\", fmt_n(round(-RES$M2$ll))),
          sprintf("Parallel-lines test ($\\chi^{2}$) & \\multicolumn{4}{c}{%.0f%s} \\\\", RES$M2$par["LR"], st(RES$M2$par["p"])),
          sprintf("Observations & \\multicolumn{4}{c}{%s} \\\\", fmt_n(nrow(datE))))
wtex(tex_table("tab:coef_ppo", "Ordered probit with threshold-specific coefficients",
               "@{}l*{4}{>{\\centering\\arraybackslash}p{2.0cm}}@{}", body,
               paste0(NOTE_STARS, " Model~2. Coefficients of Equation~\\eqref{eq:ppo} on the latent propensity at each threshold; a positive coefficient raises the probability of answering above the threshold. Robust (sandwich) standard errors in parentheses. Parallel-lines test: likelihood-ratio test against the standard ordered probit."),
               pre = "\\setlength{\\tabcolsep}{5pt}"), "tab_coef_ppo.tex")

# --- Table E2: fit and Shapley shares ------------------------------------------
P <- RES$prog
f3 <- function(x) formatC(x, format = "f", digits = 3)
body <- c(" & OLS & \\makecell{Ordered\\\\probit} \\\\", "\\midrule",
          "\\multicolumn{3}{l}{\\textit{Panel A. Fit ($R^{2}$ for OLS, McFadden pseudo-$R^{2}$ for the ordered probit)}} \\\\[2pt]",
          sprintf("\\quad Socio-demographics only (Model 1) & %s & %s \\\\", f3(P["ols", "socio"]), f3(P["ppo", "socio"])),
          sprintf("\\quad + wave-1 support (Model 1 + wave 1) & %s & %s \\\\", f3(P["ols", "socio_w1"]), f3(P["ppo", "socio_w1"])),
          sprintf("\\quad + motivations (Model 2) & %s & %s \\\\", f3(P["ols", "full"]), f3(P["ppo", "full"])),
          sprintf("\\quad Socio-demographics + motivations, no wave-1 support & %s & %s \\\\", f3(P["ols", "socio_mot"]), f3(P["ppo", "socio_mot"])),
          "\\noalign{\\vskip 4pt} ",
          "\\multicolumn{3}{l}{\\textit{Panel B. Share of the gain from the motivations (\\%), Shapley decomposition}} \\\\[2pt]")
for (v in MOT_Z3)
  body <- c(body, sprintf("\\quad %s & %s & %s \\\\", LAB[[v]],
                          formatC(RES$shap$M2_ols$share[RES$shap$M2_ols$term == v], format = "f", digits = 0),
                          formatC(RES$shap$M2_ppo$share[RES$shap$M2_ppo$term == v], format = "f", digits = 0)))
body <- c(body, "\\midrule", sprintf("Observations & \\multicolumn{2}{c}{%s} \\\\", fmt_n(nrow(datE))))
wtex(tex_table("tab:shapley", "Where does the explanatory power come from? Fit by model and Shapley decomposition of the motivations",
               "@{}l*{2}{>{\\centering\\arraybackslash}p{2.2cm}}@{}", body,
               "Extended sample. All specifications include employment status and prefecture. Panel~B: Shapley decomposition (average gain in fit across all orders of entry); shares sum to 100 within each column."),
     "tab_shapley.tex")

# --- Table E3: OLS --------------------------------------------------------------
olsrow <- function(v, lab) {
  e <- s <- character(3)
  for (i in 1:3) {
    ct <- RES$ols[[i]]$ct
    if (v %in% rownames(ct)) { e[i] <- fe(ct[v, 1], ct[v, 4], 3); s[i] <- fs(ct[v, 2], 3) }
  }
  rows2(paste("\\quad", lab), e, s)
}
body <- c(" & Model 1 & \\makecell{Model 1\\\\+ wave 1} & Model 2 \\\\", "\\midrule",
          "\\multicolumn{4}{l}{\\textit{Socioeconomic characteristics}} \\\\[2pt]")
for (v in names(lab3)) body <- c(body, olsrow(v, lab3[[v]]))
body <- c(body, "\\noalign{\\vskip 3pt}", "\\multicolumn{4}{l}{\\textit{Motivation for CBAM (1 SD)}} \\\\[2pt]")
for (v in MOT_Z3) body <- c(body, olsrow(v, LAB[[v]]))
body <- c(body, "\\midrule", "Employment status and prefecture & Yes & Yes & Yes \\\\",
          sprintf("Observations & %s \\\\", paste(sapply(RES$ols, function(o) fmt_n(o$N)), collapse = " & ")),
          sprintf("R$^{2}$ & %s \\\\", paste(sapply(RES$ols, function(o) f3(o$r2)), collapse = " & ")),
          sprintf("Adjusted R$^{2}$ & %s \\\\", paste(sapply(RES$ols, function(o) f3(o$ar2)), collapse = " & ")))
wtex(tex_table("tab:cbam_ols", "Why do people support CBAM? OLS estimates",
               "@{}l*{3}{>{\\centering\\arraybackslash}p{1.9cm}}@{}", body,
               paste0(NOTE_STARS, " OLS on the five-point support scale, extended sample; HC2 standard errors in parentheses. Motivations: one SD.")),
     "tab_cbam_ols.tex")

# --- Numbers quoted in the text --------------------------------------------------
keep_num("pseudoR2_socio_mot", P["ppo", "socio_mot"])
keep_num("ols_coef_M2", RES$ols$M2$ct[MOT_Z3, 1])

save_res(RES, "01_main")
cat("\n01 done in", format(Sys.time() - t0, digits = 3), "\n")
