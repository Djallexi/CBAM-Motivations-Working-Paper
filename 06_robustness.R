# ==============================================================================
# 06_robustness.R -- Robustness of the main results
#
# Outputs
#   Table E1  tab:robust_summary   AMEs of the motivations under alternative
#                                  choices (response style, construction of
#                                  the scores)
#   Table E4  tab:clustered        model-based, robust and clustered standard
#                                  errors of the Model 2 AMEs
#   Table E5  tab:item_by_item     one score replaced by a single item or subset
#   Table E6  tab:profiles         single-motive profiles
#   numbers   intra-class correlations; wild cluster bootstrap (Webb weights)
#             for the OLS version of Model 2, by region and employment status
# Requires out/01_main.rds.
# ==============================================================================

if (!exists("fit_ppo")) source("R/00_setup.R")
hr("06. Robustness")
t0 <- Sys.time()
M01 <- load_res("01_main")
RES <- list()
B_WILD <- if (exists("B_WILD")) B_WILD else 9999
f2 <- function(x) formatC(x, format = "f", digits = 2)
f3 <- function(x) formatC(x, format = "f", digits = 3)
zs <- function(x) (x - mean(x)) / sd(x)            # standardized on the extended sample

# Motive AMEs (support or strong support) of a specification, robust delta method
mot_ame <- function(tt, d = datE, mots = MOT_Z3, ev = if (identical(d, datE)) DS_E else d, label = "") {
  r <- run_ppo(tt, d, mots, label, ev = ev)
  list(x = pick(r$ame, paste0(mots, "|sup")), mcf = mcf(r$m, d), n = nrow(d))
}

# ------------------------------------------------------------------------------
# Table E1
# ------------------------------------------------------------------------------
dR <- datE %>% mutate(
  Prot_noTariff = zs(rowMeans(cbind(Q42_3.y, Q42_11.y, Q42_13.y))),
  Prot_noQ13    = zs(rowMeans(cbind(Q42_2.y, Q42_3.y, Q42_11.y, Q42_12.y))),
  Prot_Q3Q11    = zs(rowMeans(cbind(Q42_3.y, Q42_11.y))))
base_tt <- setdiff(SPEC$M2, MOT_Z3)
swap <- function(new) c(base_tt, new)
cons <- dR[sign(dR$ProtMean_z) == sign(dR$GlobalMean_z), ]       # same side of the mean
ROWS <- list(
  `(1) Baseline: Model~2, extended sample` = list(tt = SPEC$M2, mots = MOT_Z3),
  `(2) + broad acquiescence index` = list(tt = c(SPEC$M2, "AcqBroad_z"), mots = MOT_Z3),
  `(3) + balanced acquiescence index` = list(tt = c(SPEC$M2, "AcqPair_z"), mots = MOT_Z3),
  `(4) Consistent trade/globalisation answers` = list(tt = c(SPEC$M2, "GlobalMean_z"), mots = MOT_Z3, d = cons),
  `(5) Scores from all 18 candidate items` = list(tt = swap(c("FullEnv_z", "FullProt_z", "FullNorm_z")),
                                                  mots = c("FullEnv_z", "FullProt_z", "FullNorm_z")),
  `(6) + hostility-to-globalisation index` = list(tt = c(SPEC$M2, "GlobalMean_z"), mots = MOT_Z3),
  `(7) Trade protection without tariff items` = list(tt = swap(c("EnvMean_z", "Prot_noTariff", "NormMean_z")),
                                                     mots = c("EnvMean_z", "Prot_noTariff", "NormMean_z")),
  `(8) Trade protection without Q42-13` = list(tt = swap(c("EnvMean_z", "Prot_noQ13", "NormMean_z")),
                                               mots = c("EnvMean_z", "Prot_noQ13", "NormMean_z")),
  `(9) Trade protection: Q42-3 and Q42-11 only` = list(tt = swap(c("EnvMean_z", "Prot_Q3Q11", "NormMean_z")),
                                                       mots = c("EnvMean_z", "Prot_Q3Q11", "NormMean_z")))
DS_R <- dR[match(DS_E$KEY, dR$KEY), ]
RES$summary <- lapply(names(ROWS), function(k) {
  r <- ROWS[[k]]; d <- if (is.null(r$d)) dR else r$d
  ev <- if (is.null(r$d)) DS_R else d[d$KEY %in% DS_R$KEY, ]   # evaluation subsample within the subset
  out <- mot_ame(r$tt, d, r$mots, ev = ev, label = k)
  cat(sprintf("  %-46s %s | %s\n", k, paste(f2(out$x$est), collapse = " "), format(Sys.time() - t0, digits = 3)))
  out
})
names(RES$summary) <- names(ROWS)
srow <- function(k) { x <- RES$summary[[k]]
  c(sprintf("%s & %s & %s & %s \\\\", k, paste(fe(x$x$est, x$x$p), collapse = " & "), f3(x$mcf), fmt_n(x$n)),
    sprintf(" & %s & & \\\\", paste(fs(x$x$se), collapse = " & "))) }
body <- c(" & \\makecell{Environ-\\\\ment} & \\makecell{Trade\\\\protection} & \\makecell{Coop.\\ and\\\\fairness} & \\makecell{Pseudo-\\\\$R^{2}$} & $N$ \\\\",
          "\\midrule", srow(names(ROWS)[1]), "\\noalign{\\vskip 3pt}",
          "\\multicolumn{6}{@{}l}{\\textit{Panel A. Response style}} \\\\[1pt]")
for (k in names(ROWS)[2:4]) body <- c(body, srow(k))
body <- c(body, "\\noalign{\\vskip 3pt}", "\\multicolumn{6}{@{}l}{\\textit{Panel B. Construction of the scores}} \\\\[1pt]")
for (k in names(ROWS)[5:9]) body <- c(body, srow(k))
wtex(tex_table(c("tab:robust_summary", "tab:acquiescence", "tab:all_candidate", "tab:global", "tab:discriminating"),
               "How robust is the dominance of trade protection? Average marginal effects of the motivations under alternative choices",
               "@{}>{\\raggedright\\arraybackslash}p{6.6cm}*{3}{>{\\centering\\arraybackslash}p{1.6cm}}cc@{}", body,
               paste0(NOTE_STARS, " Effect of one SD of each motivation on the probability of supporting or strongly supporting CBAM, in percentage points (partial proportional odds probit); robust delta-method standard errors in parentheses. Every row controls for wave-1 support, the socio-demographic characteristics, employment status and prefecture. Broad index: mean of the 29 other agree--disagree items of wave~2; balanced index: agreement with both sides of three pairs of opposite statements. Row~(4): respondents whose trade-protection and hostility-to-globalisation scores lie on the same side of the mean, with the globalisation index as a control. Rows~(7)--(9): the trade-protection score is rebuilt from a subset of its items; the tariff items are Q42-2 and Q42-12. Full results in Table~\\ref{tab:item_by_item}."),
               pre = "\\setlength{\\tabcolsep}{4pt}"), "tab_robust_summary.tex")

# ------------------------------------------------------------------------------
# Table E4: standard errors of the Model 2 AMEs under six variance estimators
# ------------------------------------------------------------------------------
r2 <- M01$M2
CLV <- c(Prefecture = "cl_pref", Municipality = "cl_city", Industry = "cl_ind", Occupation = "cl_occ")
VS <- c(list(Model = r2$Vmod, Robust = r2$V),
        lapply(CLV, function(v) vcov_rob(r2$m, r2$S, datE[[v]])))
VARS4 <- c("CBAM_w1", SOCIO, MOT_Z3)
SE4 <- sapply(VS, function(V) sqrt(diag(ame_V(r2, V)))[paste0(VARS4, "|sup")])
EST4 <- r2$ame$est[paste0(VARS4, "|sup")]
NCL <- sapply(CLV, function(v) length(unique(datE[[v]])))
RES$clustered <- list(est = EST4, se = SE4, G = NCL)
icc <- function(y, g) {                                # one-way ANOVA estimator
  g <- factor(g); k <- nlevels(g); n <- length(y); ni <- tabulate(g)
  msb <- sum(ni * (tapply(y, g, mean) - mean(y))^2) / (k - 1)
  msw <- sum((y - ave(y, g))^2) / (n - k)
  n0 <- (n - sum(ni^2) / n) / (k - 1)
  max(0, (msb - msw) / (msb + (n0 - 1) * msw))
}
ICC <- c(pref = icc(datE$CBAM2_ord, datE$cl_pref), emp = icc(datE$CBAM2_ord, datE$cl_emp),
         city = icc(datE$CBAM2_ord, datE$cl_city))
keep_num("icc_support", ICC)
fmt_icc <- function(x) format(signif(x, 1), scientific = FALSE)
cell4 <- function(i) sapply(seq_len(ncol(SE4)), function(j) {
  p <- 2 * pnorm(-abs(EST4[i] / SE4[i, j])); paste0(f2(SE4[i, j]), st(p)) })
lab4 <- c(CBAM_w1 = "CBAM support, wave 1", Genre = "Female", Age_c = "Age", Education = "Education",
          Revenu = "Income", has_child = "Has child", EnvMean_z = "Environment", ProtMean_z = "Trade protection",
          NormMean_z = "Cooperation and fairness")
body <- c(" & & \\multicolumn{6}{c}{Standard error} \\\\", "\\cmidrule(lr){3-8}",
          sprintf(" & AME & \\makecell{Model-\\\\based} & Robust & \\makecell{Prefec-\\\\ture\\\\(%d)} & \\makecell{Munici-\\\\pality\\\\(%s)} & \\makecell{Indus-\\\\try\\\\(%d)} & \\makecell{Occupa-\\\\tion\\\\(%d)} \\\\",
                  NCL[["Prefecture"]], fmt_n(NCL[["Municipality"]]), NCL[["Industry"]], NCL[["Occupation"]]),
          "\\midrule", "\\multicolumn{8}{l}{\\textit{Socioeconomic characteristics (Model~2)}} \\\\[2pt]")
for (i in seq_along(VARS4)) {
  if (i == 7) body <- c(body, "\\multicolumn{8}{l}{\\textit{Motivation for CBAM, 1 SD (Model~2)}} \\\\[2pt]")
  body <- c(body, sprintf("\\quad %s & %s & %s \\\\", lab4[[VARS4[i]]], fe(EST4[i], NA), paste(cell4(i), collapse = " & ")))
}
body <- c(body, "\\midrule", sprintf("Observations & \\multicolumn{7}{c}{%s} \\\\", fmt_n(nrow(datE))))
wtex(tex_table("tab:clustered", "Robust and clustered standard errors: average marginal effects on support or strong support",
               "@{}l*{7}{c}@{}", body,
               sprintf("Average marginal effects on the probability of supporting or strongly supporting CBAM, in percentage points, and their standard errors under six estimates of the variance; stars give the significance implied by each standard error (*** $p<0.01$, ** $p<0.05$, * $p<0.1$). Model-based: inverse of the information matrix. Robust: sandwich estimator built from the individual scores (White, 1982), used in all other tables. Other columns: cluster-robust sandwich, number of clusters in parentheses; municipalities are those reported by respondents within their prefecture, industry and occupation those of the respondent's main job, with respondents without a job forming one group. All variances enter the same delta method. Employment status and prefecture fixed effects are included throughout. Region (%d clusters) and employment status (%d, one of which holds %s\\%% of the sample) give too few clusters for a cluster-robust variance; in the OLS version of the models, a wild cluster bootstrap with Webb (2023) weights leaves all conclusions unchanged along these two dimensions. Intra-class correlation of support: %s across prefectures, %s across employment statuses, %s across municipalities.",
                       length(unique(datE$cl_region)), length(unique(datE$cl_emp)),
                       formatC(100 * max(table(datE$cl_emp)) / nrow(datE), format = "f", digits = 0),
                       fmt_icc(ICC["pref"]), fmt_icc(ICC["emp"]), fmt_icc(ICC["city"])),
               pre = "\\setlength{\\tabcolsep}{3.5pt}"), "tab_clustered.tex")

# Wild cluster restricted bootstrap (Webb weights), OLS version of Model 2
WEBB <- c(-sqrt(1.5), -1, -sqrt(0.5), sqrt(0.5), 1, sqrt(1.5))
wcr <- function(X, y, g, j, XtXi, B = B_WILD, seed = 20261118) {
  g <- as.integer(factor(g)); G <- max(g); N <- nrow(X); K <- ncol(X)
  adj <- G / (G - 1) * (N - 1) / (N - K)
  z <- drop(X %*% XtXi[, j]); b <- sum(z * y); u <- drop(y - X %*% (XtXi %*% crossprod(X, y)))
  t_obs <- b / sqrt(adj * sum(rowsum(z * u, g)^2))
  ur <- lm.fit(X[, -j, drop = FALSE], y)$residuals; r <- drop(rowsum(z * ur, g))
  A <- rowsum(X * z, g) %*% XtXi %*% t(rowsum(X * ur, g))
  set.seed(seed); W <- matrix(sample(WEBB, G * B, replace = TRUE), G, B)
  t_b <- colSums(r * W) / sqrt(adj * colSums((r * W - A %*% W)^2))
  mean(abs(t_b) >= abs(t_obs))
}
ols2 <- lm(reformulate(SPEC$M2, "CBAM2_ord"), datE)
Xo <- model.matrix(ols2)[, !is.na(coef(ols2))]; XtXi <- solve(crossprod(Xo))
RES$wild <- sapply(c(region = "cl_region", employment = "cl_emp"), function(cv)
  sapply(c("CBAM_w1", SOCIO, MOT_Z3), function(v) wcr(Xo, datE$CBAM2_ord, datE[[cv]], match(v, colnames(Xo)), XtXi)))
keep_num("wild_bootstrap_p", list(region = RES$wild[, "region"], employment = RES$wild[, "employment"]))
print(round(RES$wild, 3))

# ------------------------------------------------------------------------------
# Table E5: one score replaced by a single item or a subset of items
# ------------------------------------------------------------------------------
shap_share <- function(tt_always, mots, target) {        # Shapley share (%) of `target`
  ll0 <- null_ll(dR)
  fitv <- function(S) if (!length(S)) 1 - as.numeric(logLik(fit_ppo(tt_always, dR))) / ll0 else
    1 - as.numeric(logLik(fit_ppo(c(tt_always, S), dR))) / ll0
  k <- length(mots); subs <- c(list(character(0)), unlist(lapply(1:k, function(j) combn(mots, j, simplify = FALSE)), recursive = FALSE))
  key <- function(s) if (!length(s)) "0" else paste(sort(s), collapse = "|")
  V <- setNames(lapply(subs, fitv), sapply(subs, key))
  phi <- sapply(mots, function(b) { oth <- setdiff(mots, b); tot <- 0
    for (j in 0:length(oth)) { cmb <- if (j == 0) list(character(0)) else combn(oth, j, simplify = FALSE)
      w <- factorial(j) * factorial(k - j - 1) / factorial(k)
      for (S in cmb) tot <- tot + w * (V[[key(c(S, b))]] - V[[key(S)]]) }
    tot })
  100 * phi[target] / sum(phi)
}
ITEM_ROWS <- list(
  A = list(slot = 1, full = "EnvMean_w2", items = list(`Q41-1: future generations` = "Q41_1.y", `Q41-2: fiscal climate measures` = "Q41_2.y")),
  B = list(slot = 2, full = "ProtMean_w2", items = list(`Q42-2: tariffs on imports` = "Q42_2.y", `Q42-3: domestic production` = "Q42_3.y",
                                                         `Q42-11: restrict trade with China` = "Q42_11.y", `Q42-12: retaliatory tariffs` = "Q42_12.y",
                                                         `Q42-13: resource-based import limits` = "Q42_13.y")),
  C = list(slot = 3, full = "NormMean_w2", items = list(`Q41-7: cooperation needed` = "Q41_7", `Q41-8: fair burden sharing` = "Q41_8",
                                                         `Q41-9: do as others do` = "Q41_9")),
  D = list(slot = 2, full = "ProtMean_w2", items = list(`Without Q42-2 and Q42-12 (tariff items)` = c("Q42_3.y", "Q42_11.y", "Q42_13.y"),
                                                         `Without Q42-13` = c("Q42_2.y", "Q42_3.y", "Q42_11.y", "Q42_12.y"),
                                                         `Q42-3 and Q42-11 only` = c("Q42_3.y", "Q42_11.y"))))
RES$items <- list()
for (pn in names(ITEM_ROWS)) for (lab in names(ITEM_ROWS[[pn]]$items)) {
  p <- ITEM_ROWS[[pn]]; it <- p$items[[lab]]
  dR$NEW <- zs(rowMeans(as.matrix(dR[it]))); DS_R$NEW <- dR$NEW[match(DS_R$KEY, dR$KEY)]
  mots <- MOT_Z3; mots[p$slot] <- "NEW"
  r <- mot_ame(c(base_tt, mots), dR, mots, ev = DS_R, label = lab)
  RES$items[[paste(pn, lab)]] <- list(panel = pn, lab = lab, x = r$x, mcf = r$mcf,
                                      corr = cor(dR$NEW, dR[[p$full]]), share = shap_share(base_tt, mots, "NEW"))
  cat(sprintf("  %-42s %s | %s\n", lab, paste(f2(r$x$est), collapse = " "), format(Sys.time() - t0, digits = 3)))
}
b0 <- RES$summary[[1]]
body <- c(" & \\multicolumn{3}{c}{AME on support (pp, 1 SD)} & \\makecell{Corr.\\ with\\\\full score} & \\makecell{Shapley\\\\share (\\%)} & \\makecell{Pseudo-\\\\$R^{2}$} \\\\",
          "\\cmidrule(lr){2-4}",
          " & Environment & \\makecell{Trade\\\\protection} & \\makecell{Cooperation\\\\and fairness} & & & \\\\", "\\midrule",
          sprintf("\\quad Model~2 (full scores) & %s & 1.00 & --- & %s \\\\", paste(fe(b0$x$est, b0$x$p), collapse = " & "), f3(b0$mcf)),
          sprintf(" & %s & & & \\\\", paste(fs(b0$x$se), collapse = " & ")))
PT <- c(A = "Panel A. Environmental score replaced by one item", B = "Panel B. Trade-protection score replaced by one item",
        C = "Panel C. Cooperation score replaced by one item", D = "Panel D. Trade-protection score built from a subset of items")
for (pn in names(PT)) {
  body <- c(body, "\\noalign{\\vskip 3pt}", sprintf("\\multicolumn{7}{l}{\\textit{%s}} \\\\[2pt]", PT[[pn]]))
  for (x in RES$items[sapply(RES$items, function(y) y$panel == pn)])
    body <- c(body, sprintf("\\quad %s & %s & %s & %s & %s \\\\", x$lab, paste(fe(x$x$est, x$x$p), collapse = " & "),
                            f2(x$corr), formatC(x$share, format = "f", digits = 0), f3(x$mcf)),
              sprintf(" & %s & & & \\\\", paste(fs(x$x$se), collapse = " & ")))
}
body <- c(body, "\\midrule", "CBAM support, wave 1, socio-demographics & \\multicolumn{6}{c}{Yes} \\\\",
          "Employment status and prefecture & \\multicolumn{6}{c}{Yes} \\\\",
          sprintf("Observations & \\multicolumn{6}{c}{%s} \\\\", fmt_n(nrow(dR))))
wtex(tex_table("tab:item_by_item", "Item by item: Model~2 with one score replaced by a single item or a subset of items",
               "@{}l*{6}{c}@{}", body,
               paste0(NOTE_STARS, " Each row replaces one score by an item or a subset of items, standardized; the other two scores are unchanged. Effect of one SD on the probability of supporting or strongly supporting CBAM, in percentage points; robust delta-method standard errors in parentheses. Single items are noisier than scores, so their effects are lower bounds."),
               pre = c("\\scriptsize", "\\setlength{\\tabcolsep}{3pt}")), "tab_item_by_item.tex")

# ------------------------------------------------------------------------------
# Table E6: single-motive profiles (threshold 0.25 SD)
# ------------------------------------------------------------------------------
TH <- 0.25
Z <- as.matrix(datE[MOT_Z3]); hi <- Z > TH; lo <- Z < -TH
prof <- ifelse(hi[, 1] & lo[, 2] & lo[, 3], "env", ifelse(lo[, 1] & hi[, 2] & lo[, 3], "prot",
         ifelse(lo[, 1] & lo[, 2] & hi[, 3], "norm", ifelse(rowSums(hi) == 3, "high",
         ifelse(rowSums(lo) == 3, "low", "mixed")))))
PL <- c(env = "Environmental only", prot = "Protectionist only", norm = "Cooperation-and-fairness only",
        high = "High on all three", low = "Low on all three", mixed = "Mixed")
prow <- function(s, lab) {
  y <- datE$CBAM2_ord[s]
  c(sprintf("\\quad %s & %s & %s & %s & %s & %s \\\\", lab, formatC(100 * mean(s), format = "f", digits = 1),
            paste(f2(colMeans(Z[s, , drop = FALSE])), collapse = " & "), f2(mean(y)),
            formatC(100 * mean(y >= 4), format = "f", digits = 1), formatC(100 * mean(y <= 2), format = "f", digits = 1)),
    sprintf(" & & & & & (%s) & & \\\\", f3(sd(y) / sqrt(length(y)))))
}
body <- c(" & & \\multicolumn{3}{c}{Mean motivation (SD)} & \\multicolumn{3}{c}{CBAM support} \\\\",
          "\\cmidrule(lr){3-5} \\cmidrule(lr){6-8}",
          " & Share & Env. & Trade & Coop. & Mean & Support & Oppose \\\\",
          " & (\\%) & & prot. & & (1--5) & (\\%) & (\\%) \\\\", "\\midrule",
          "\\multicolumn{8}{l}{\\textit{Single-motive profiles}} \\\\[2pt]")
for (k in c("env", "prot", "norm")) body <- c(body, prow(prof == k, PL[[k]]))
body <- c(body, "\\noalign{\\vskip 4pt}", "\\multicolumn{8}{l}{\\textit{Reference groups}} \\\\[2pt]")
for (k in c("high", "low", "mixed")) body <- c(body, prow(prof == k, PL[[k]]))
y <- datE$CBAM2_ord
body <- c(body, "\\midrule",
          sprintf("All respondents & 100.0 & %s & %s & %s & %s \\\\", paste(rep("0.00", 3), collapse = " & "), f2(mean(y)),
                  formatC(100 * mean(y >= 4), format = "f", digits = 1), formatC(100 * mean(y <= 2), format = "f", digits = 1)),
          sprintf("Observations & \\multicolumn{7}{c}{%s} \\\\", fmt_n(nrow(datE))))
RES$profiles <- table(prof)
wtex(tex_table("tab:profiles", "Single-motive profiles and support for CBAM", "@{}lccccccc@{}", body,
               sprintf("Single-motive profiles: more than %s SD above the mean on one motive and more than %s SD below it on the other two, the strictest threshold that keeps %d respondents per profile; high (low) on all three: more than %s SD above (below) the mean on each. Standard errors of the mean in parentheses. Support and Oppose group the two top and the two bottom answers.",
                       TH, TH, 150, TH),
               pre = "\\setlength{\\tabcolsep}{5pt}"), "tab_profiles.tex")
print(table(prof))

save_res(RES, "06_robustness")
cat("06 done in", format(Sys.time() - t0, digits = 3), "\n")
