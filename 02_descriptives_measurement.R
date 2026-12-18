# ==============================================================================
# 02_descriptives_measurement.R -- Samples, descriptive statistics, the
#                                  motivation scores (statistics, reliability,
#                                  correlations, exploratory and confirmatory
#                                  factor analysis, items) and the balance of
#                                  the framing experiment
#
# Outputs
#   Main text
#     tab:descriptives        descriptive statistics: CBAM support (extended and
#                             restricted samples), socioeconomic characteristics,
#                             cost perception
#     tab:motivations         motivation scores: items, mean, SD, omega and
#                             correlations between the three scores
#   Appendix
#     Table A1  tab:attrition           sample construction and composition
#     Table A2  tab:cbam_distribution   CBAM support in wave 2 (distribution)
#     Table B1  tab:efa3                EFA, three factors
#     Table B2  tab:cfa3                CFA, all candidates vs retained items
#     Table B3  tab:efa4                EFA, four factors
#     Table B4  tab:items_excluded      candidate items not retained (wording)
#     Table B5  tab:items               retained items: statistics
#     Table F1  tab:balance             covariate balance across frames
#
# Restricted sample: respondents of the extended sample who state an expected
# cost (i.e. who do not answer "I'm not sure").
# ==============================================================================

if (!exists("fit_ppo")) source("R/00_setup.R")
suppressPackageStartupMessages({ library(psych); library(lavaan) })
hr("02. Descriptives and measurement")
f3 <- function(x) formatC(x, format = "f", digits = 3)
f2 <- function(x) formatC(x, format = "f", digits = 2)

N_E  <- fmt_n(nrow(datE))
datR <- datE[!is.na(datE$CostExp), ]                        # restricted: respondents who state a cost
N_R  <- fmt_n(nrow(datR))
SC   <- c(Env = "EnvMean_w2", Prot = "ProtMean_w2", Norm = "NormMean_w2")

# ------------------------------------------------------------------------------
# Table A2: CBAM support in wave 2 (distribution; appendix)
# ------------------------------------------------------------------------------
cnt <- function(x) { n <- table(factor(x, levels = 1:5)); list(n = as.vector(n), s = as.vector(n) / sum(n)) }
A <- cnt(ALL_W2$CBAM2_ord); E <- cnt(datE$CBAM2_ord)
cellc <- function(x, i) sprintf("%s (%s\\%%)", fmt_n(x$n[i]), formatC(100 * x$s[i], format = "f", digits = 1))
body <- c("Response category & All respondents & Extended sample \\\\", "\\midrule",
          sprintf("%d. %s & %s & %s \\\\", 1:5, CATS, sapply(1:5, cellc, x = A), sapply(1:5, cellc, x = E)),
          "\\midrule",
          sprintf("Total & %s (100\\%%) & %s (100\\%%) \\\\", fmt_n(sum(A$n)), fmt_n(sum(E$n))))
wtex(tex_table("tab:cbam_distribution", "CBAM support in the second-wave survey",
               "@{}l*{2}{>{\\centering\\arraybackslash}p{3cm}}@{}", body,
               "Column shares in parentheses. Extended sample: excludes straight-liners and respondents who did not report income (Table~\\ref{tab:attrition})."),
     "tab_cbam_distribution.tex")

# ------------------------------------------------------------------------------
# Descriptive statistics (main text): CBAM support, socioeconomic
# characteristics, cost perception
# ------------------------------------------------------------------------------
ms    <- function(x) c(mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
row_d <- function(lab, def, x) sprintf("\\quad %s & %s & %s & %s \\\\", lab, def, f3(x[1]), f3(x[2]))
panel <- function(title) sprintf("\\multicolumn{4}{l}{\\textit{%s}} \\\\[2pt]", title)
body <- c("Variable & Definition & \\makecell{Mean or\\\\share} & SD \\\\", "\\midrule",
          panel("Panel A. CBAM support, second wave"),
          row_d("Extended sample", "1--5 (1 = strongly oppose, 5 = strongly support)", ms(datE$CBAM2_ord)),
          row_d("Restricted sample", "Same scale; respondents who state an expected cost", ms(datR$CBAM2_ord)),
          "\\noalign{\\vskip 4pt}",
          panel("Panel B. Socioeconomic characteristics"),
          row_d("Age", "Years", ms(datE$Age)),
          row_d("Gender", "Share of women", ms(datE$Genre)),
          row_d("Education", "Highest degree, 1--11 (5 = junior college, 7 = university)", ms(datE$Education)),
          row_d("Income", "Own annual income, 1--13 (4 = 2--4 million yen)", ms(datE$Revenu)),
          row_d("Has child", "Share with at least one child", ms(datE$has_child)),
          "\\noalign{\\vskip 4pt}",
          panel("Panel C. Cost perception measures"),
          row_d("Concern about the cost burden", "1--5 (1 = not worried at all, 5 = very worried)", ms(datE$CostConcern)),
          row_d("Expected cost of CBAM", "1--5 (1 = will not increase much, 5 = more than 50,000 yen per year)", ms(datE$CostExp)),
          row_d("Unable to state a cost", "Share answering ``I'm not sure''", ms(as.integer(datE$CostExp6 == "6"))))
wtex(tex_table(c("tab:descriptives", "tab:desc_extended"), "Descriptive statistics",
               "@{}l>{\\raggedright\\arraybackslash}p{6.4cm}cc@{}", body,
               sprintf("Extended sample ($N = %s$), except the restricted sample: the %s respondents who state an expected cost, over whom the expected cost is also averaged. Education and income are ordinal brackets. In Model~3 the expected cost enters as one indicator per answer, ``I'm not sure'' included.",
                       N_E, N_R),
               pre = "\\setlength{\\tabcolsep}{4pt}"), "tab_descriptives.tex")
keep_num("corr_cost_concern_expected", cor(datE$CostConcern, datE$CostExp, use = "complete.obs"))
keep_num("cbam_support_mean_extended", mean(datE$CBAM2_ord, na.rm = TRUE))
keep_num("cbam_support_mean_restricted", mean(datR$CBAM2_ord, na.rm = TRUE))

# ------------------------------------------------------------------------------
# Table A1: sample construction and composition
# ------------------------------------------------------------------------------
n_raw <- nrow(ALL_W2); n_sl <- nrow(base); n_e <- nrow(datE)
VARS_A <- c(Female = "Genre", `Age (centred)` = "Age_c", Education = "Education", Income = "Revenu",
            `Has child` = "has_child", `CBAM support, wave 2` = "CBAM2_ord", `CBAM support, wave 1` = "CBAM_w1",
            `Environmental motivation` = "EnvMean_z", `Trade-protection motivation` = "ProtMean_z",
            `Cooperation and fairness` = "NormMean_z")
dstar <- function(a, b) { t <- t.test(a, b); paste0(fe(mean(a, na.rm = TRUE) - mean(b, na.rm = TRUE), NA, 3), st(t$p.value)) }
dplain <- function(a, b) { t <- t.test(a, b); x <- mean(a, na.rm = TRUE) - mean(b, na.rm = TRUE)
  paste0(fe(x, NA, 3), st(t$p.value)) }
body <- c("\\multicolumn{5}{@{}l}{\\textit{Panel A. Sample construction}} \\\\[2pt]",
          " & $N$ & Dropped & \\% of raw & \\\\", "\\cmidrule(lr){2-4}",
          sprintf("Second-wave respondents & %s & --- & 100.0 & \\\\", fmt_n(n_raw)),
          sprintf("$-$ Straight-liners & %s & %s & %.1f & \\\\", fmt_n(n_sl), fmt_n(n_raw - n_sl), 100 * n_sl / n_raw),
          sprintf("$-$ Income not reported (extended sample) & %s & %s & %.1f & \\\\", fmt_n(n_e), fmt_n(n_sl - n_e), 100 * n_e / n_raw),
          "\\noalign{\\vskip 6pt}",
          "\\multicolumn{5}{@{}l}{\\textit{Panel B. Sample means}} \\\\[2pt]",
          " & All & Extended & \\multicolumn{2}{c}{Difference} \\\\", "\\cmidrule(lr){4-5}",
          sprintf(" & (%s) & (%s) & Income filter & \\makecell{Without\\\\``not sure''} \\\\", fmt_n(n_sl), fmt_n(n_e)),
          "\\cmidrule(lr){2-5}")
for (lab in names(VARS_A)) {
  v <- VARS_A[[lab]]
  a <- base[[v]]; e <- datE[[v]]; r <- datR[[v]]
  inc <- if (v == "Revenu") "---" else dplain(e, a)
  body <- c(body, sprintf("\\quad %s & %s & %s & %s & %s \\\\", lab, f0(mean(a, na.rm = TRUE)),
                          f0(mean(e)), inc, dstar(r, e)))
}
wtex(tex_table(c("tab:attrition", "tab:attrition_means"), "Sample construction and composition",
               "@{}lcccc@{}", body,
               sprintf("%s Each filter is applied on top of the previous ones. Straight-liners give the same answer to all 19 attitudinal items. Panel~B: two-sample $t$ tests; last column: mean among the %s respondents who state an expected cost minus the extended-sample mean; age is centred on all respondents; motivations are standardized on the extended sample.",
                       NOTE_STARS, N_R),
               pre = "\\setlength{\\tabcolsep}{5pt}"), "tab_attrition.tex")

# ------------------------------------------------------------------------------
# Factor analysis
# ------------------------------------------------------------------------------
EFA_ITEMS <- c("Q42_11.y", "Q42_2.y", "Q42_3.y", "Q42_13.y", "Q42_12.y", "Q41_7", "Q41_9", "Q41_8",
               "Q41_2.y", "Q41_1.y", "Q35_6.y", "Q41_4.y", "Q34_12.y", "Q41_6.yr", "Q41_3.yr",
               "Q41_5.yr", "Q42_1.yr", "Q34_10.y")
X <- datE[EFA_ITEMS]
KMO_MSA <- KMO(X)$MSA; BART_P <- cortest.bartlett(cor(X), n = nrow(X))$p.value
efa <- function(k) fa(X, nfactors = k, fm = "ml", rotate = "oblimin")
E3 <- efa(3); E4 <- efa(4)
# Name the factors by their marker items and orient them so that markers load positively
name_factors <- function(f, markers) {
  L <- unclass(f$loadings)
  idx <- sapply(markers, function(m) which.max(abs(L[m, ])))
  L <- L[, idx, drop = FALSE]; colnames(L) <- names(markers)
  for (j in seq_along(markers)) if (L[markers[[j]], j] < 0) L[, j] <- -L[, j]
  # proportion of variance accounted for, factor correlations included (oblique rotation)
  list(L = L, var = f$Vaccounted["Proportion Var", idx])
}
MK3 <- c(`Trade\\\\protection` = "Q42_2.y", Cooperation = "Q41_7", Environment = "Q41_1.y")
MK4 <- c(MK3, Globalisation = "Q41_5.yr")
F3 <- name_factors(E3, MK3); F4 <- name_factors(E4, MK4)
RETAINED <- unlist(ITEMS)
item_lab <- function(v) {
  s <- sub("\\.(y|yr)$", "", v); s <- gsub("_", "\\\\_", s)
  if (grepl("yr$", v)) paste0(s, "$^{\\dagger}$") else s
}
efa_rows <- function(L, retained) {
  k <- ncol(L)
  prim <- apply(L, 1, function(x) if (max(abs(x)) >= 0.30) which.max(abs(x)) else 99)
  ord <- order(!(rownames(L) %in% retained), prim, -apply(abs(L), 1, max))
  out <- c(); first_not <- TRUE
  out <- c(out, sprintf("\\multicolumn{%d}{l}{\\textit{Items retained}} \\\\[2pt]", k + 1))
  for (i in ord) {
    v <- rownames(L)[i]; ret <- v %in% retained
    if (!ret && first_not) {
      out <- c(out, "\\noalign{\\vskip 4pt}", sprintf("\\multicolumn{%d}{l}{\\textit{Items not retained}} \\\\[2pt]", k + 1))
      first_not <- FALSE
    }
    cells <- sapply(L[i, ], function(x) if (abs(x) < 0.30) "" else
      if (ret) sprintf("\\textbf{%s}", f2(x)) else fe(x, NA, 2))
    out <- c(out, sprintf("%s\\quad %s & %s \\\\", if (ret) "\\rowcolor{gray!15} " else "", item_lab(v),
                          paste(cells, collapse = " & ")))
  }
  out
}
hdr <- function(L) paste0(" & ", paste(sprintf("\\makecell{%s}", colnames(L)), collapse = " & "), " \\\\")
body <- c(hdr(F3$L), "\\midrule", efa_rows(F3$L, RETAINED), "\\midrule",
          sprintf("Variance explained & %s \\\\", paste(f2(F3$var), collapse = " & ")),
          sprintf("RMSEA & \\multicolumn{3}{c}{%s} \\\\", f3(E3$RMSEA[1])),
          sprintf("TLI & \\multicolumn{3}{c}{%s} \\\\", f3(E3$TLI)),
          sprintf("Observations & \\multicolumn{3}{c}{%s} \\\\", N_E))
wtex(tex_table("tab:efa3", "Exploratory factor analysis, three-factor solution",
               "@{}l*{3}{>{\\centering\\arraybackslash}p{2.2cm}}@{}", body,
               sprintf("Maximum-likelihood extraction, oblimin rotation; loadings below 0.30 omitted. $^{\\dagger}$ reverse-coded items. Shaded rows: retained items. KMO $=%s$; Bartlett's test $p<0.001$.",
                       f2(KMO_MSA))), "tab_efa3.tex")
stopifnot(BART_P < 0.001)
body <- c(hdr(F4$L), "\\midrule", efa_rows(F4$L, c(RETAINED, ITEMS_GLOB)), "\\midrule",
          sprintf("Observations & \\multicolumn{4}{c}{%s} \\\\", N_E))
wtex(tex_table("tab:efa4", "Exploratory factor analysis, four-factor solution",
               "@{}l*{4}{>{\\centering\\arraybackslash}p{2.2cm}}@{}", body,
               "Maximum-likelihood extraction, oblimin rotation; loadings below 0.30 omitted. $^{\\dagger}$ reverse-coded items (high = hostility to openness). Shaded rows: items used in the scores."),
     "tab_efa4.tex")

# CFA: all candidates vs retained items (ML, robust standard errors)
ren <- function(x) gsub("\\.", "_", x)
dd <- datE; names(dd) <- ren(names(dd))
mk <- function(L) paste(sapply(names(L), function(f) paste(f, "=~", paste(ren(L[[f]]), collapse = " + "))), collapse = "\n")
cfa_fit <- function(L) {
  fit <- cfa(mk(L), data = dd, estimator = "MLR", std.lv = TRUE)
  ss <- standardizedSolution(fit); ss <- ss[ss$op == "=~", ]
  rel <- t(sapply(split(ss$est.std, ss$lhs), function(l)
    c(omega = sum(l)^2 / (sum(l)^2 + sum(1 - l^2)), ave = mean(l^2), n = length(l))))
  list(fm = fitMeasures(fit, c("cfi", "tli", "rmsea", "srmr")), rel = rel, fit = fit)
}
CF_ALL <- cfa_fit(ITEMS_FULL); CF_RET <- cfa_fit(ITEMS)
rr <- function(lab, f, k, d = 3) sprintf("\\quad %s & %s & %s \\\\", lab, formatC(f(CF_ALL)[k], format = "f", digits = d),
                                         formatC(f(CF_RET)[k], format = "f", digits = d))
body <- c(" & All candidates & Retained items \\\\", "\\midrule", "\\multicolumn{3}{l}{\\textit{Fit}} \\\\[2pt]",
          rr("CFI", function(x) x$fm, "cfi"), rr("TLI", function(x) x$fm, "tli"),
          rr("RMSEA", function(x) x$fm, "rmsea"), rr("SRMR", function(x) x$fm, "srmr"),
          "\\noalign{\\vskip 4pt}", "\\multicolumn{3}{l}{\\textit{Reliability}} \\\\[2pt]")
for (f in c(Env = "Environment", Prot = "Trade protection", Norm = "Cooperation")) {
  k <- names(which(c(Env = "Environment", Prot = "Trade protection", Norm = "Cooperation") == f))
  body <- c(body,
            sprintf("\\quad %s, $\\omega$ & %s & %s \\\\", f, f3(CF_ALL$rel[k, "omega"]), f3(CF_RET$rel[k, "omega"])),
            sprintf("\\quad %s, AVE & %s & %s \\\\", f, f3(CF_ALL$rel[k, "ave"]), f3(CF_RET$rel[k, "ave"])),
            sprintf("\\quad %s, items & %d & %d \\\\", f, CF_ALL$rel[k, "n"], CF_RET$rel[k, "n"]))
}
body <- c(body, "\\midrule", sprintf("Observations & %s & %s \\\\", N_E, N_E))
wtex(tex_table("tab:cfa3", "Confirmatory factor analysis: all candidate items versus retained items",
               "@{}lcc@{}", body,
               "Maximum-likelihood estimation with robust standard errors. $\\omega$: McDonald's reliability coefficient; AVE: average variance extracted."),
     "tab_cfa3.tex")

# ------------------------------------------------------------------------------
# Motivation scores (main text): items, mean, SD, reliability and correlations
# ------------------------------------------------------------------------------
MOT <- c(Env = "Environmental protection", Prot = "Trade protection", Norm = "Cooperation and fairness")
Z <- datE[unname(SC[names(MOT)])]
R_MOT <- cor(Z, use = "pairwise.complete.obs")
P_MOT <- outer(seq_along(MOT), seq_along(MOT),
               Vectorize(function(i, j) if (i == j) NA_real_ else cor.test(Z[[i]], Z[[j]])$p.value))
dimnames(P_MOT) <- dimnames(R_MOT)
cor_cell <- function(i, j) if (j >= i) "" else paste0(f2(R_MOT[i, j]), st(P_MOT[i, j]))
body <- c(" & & & & & \\multicolumn{2}{c}{Correlation} \\\\", "\\cmidrule(lr){6-7}",
          "Score & Items & Mean & SD & $\\omega$ & (1) & (2) \\\\", "\\midrule")
for (i in seq_along(MOT)) {
  s <- names(MOT)[i]; x <- datE[[SC[[s]]]]
  body <- c(body, sprintf("(%d) %s & %d & %s & %s & %s & %s & %s \\\\", i, MOT[[s]], length(ITEMS[[s]]),
                          f3(mean(x, na.rm = TRUE)), f3(sd(x, na.rm = TRUE)), f3(CF_RET$rel[s, "omega"]),
                          cor_cell(i, 1), cor_cell(i, 2)))
}
wtex(tex_table("tab:motivations", "Motivation scores: descriptive statistics and correlations",
               "@{}lcccccc@{}", body,
               sprintf("%s Extended sample ($N = %s$). Scores: mean of their items on the 1--5 scale, standardized in the regressions. $\\omega$: McDonald's reliability from the confirmatory factor analysis of the retained items (Table~\\ref{tab:cfa3}). Correlation: Pearson correlation between scores.",
                       NOTE_STARS, N_E),
               pre = "\\setlength{\\tabcolsep}{5pt}"), "tab_motivations.tex")
keep_num("corr_env_prot", R_MOT["EnvMean_w2", "ProtMean_w2"])
keep_num("corr_env_norm", R_MOT["EnvMean_w2", "NormMean_w2"])
keep_num("corr_prot_norm", R_MOT["ProtMean_w2", "NormMean_w2"])

# Table B4: wording of the items not retained (no estimates)
body <- c("Item & Wording & Reason \\\\", "\\midrule",
          "Q34-10 & We should prioritize future generations & Weak loading \\\\[2pt]",
          "Q34-12 & Even if it means clashing with other countries, Japan should pursue its own national interests & Weak loading \\\\[2pt]",
          "Q35-6 & To protect the Japanese economy, Japan should restrict imports of foreign products & Weak loading \\\\[2pt]",
          "Q41-4 & The government should protect domestic industries that are losing out to foreign competition, even if it costs money & Weak, on two dimensions \\\\[2pt]",
          "Q41-3$^{\\dagger}$ & For Japan, which lacks natural resources, continuing to promote globalization, including trade liberalization and the free movement of people and businesses, is a good thing & Globalisation \\\\[2pt]",
          "Q41-5$^{\\dagger}$ & From the perspective of my household (as a consumer), the benefits of globalization outweigh the costs & Globalisation \\\\[2pt]",
          "Q41-6$^{\\dagger}$ & From the perspective of my job and working conditions, the benefits of globalization outweigh the drawbacks & Globalisation \\\\[2pt]",
          "Q42-1$^{\\dagger}$ & Tariffs on imports should be lowered further so that various products can be purchased cheaply from abroad & Globalisation \\\\")
wtex(tex_table("tab:items_excluded", "Candidate items not retained in the scores",
               "@{}>{\\raggedright\\arraybackslash}p{1.2cm}>{\\raggedright\\arraybackslash}p{10.2cm}>{\\raggedright\\arraybackslash}p{3.0cm}@{}",
               body, "$^{\\dagger}$ Reverse-coded with respect to trade protection. Q34-10 was a candidate environmental item, the seven others candidate trade-protection items.",
               pre = c("\\scriptsize", "\\setlength{\\tabcolsep}{4pt}")), "tab_items_excluded.tex")

# ------------------------------------------------------------------------------
# Table B5: retained items (longtable)
# ------------------------------------------------------------------------------
WORD <- list(
  Q41_1.y = c("For the sake of future generations, people should be more committed to environmental protection", "General environmental value, framed as a duty to future generations."),
  Q41_2.y = c("The government should implement more focused fiscal measures to combat global warming", "Support for publicly funded climate policy; close in nature to supporting a climate measure such as CBAM."),
  Q42_2.y = c("To protect domestic industries, tariffs should be imposed on foreign products to restrict imports", "Protectionism in the strict sense: shielding domestic industry from imports."),
  Q42_3.y = c("For the sake of economic security, we should switch to domestic production for goods necessary for people's daily lives, even if it means prices will rise", "Economic security and self-sufficiency, accepting higher prices."),
  Q42_11.y = c("Even if it means higher prices for everyday goods, we should restrict trade and investment with China, which is strengthening its technological dominance", "Geopolitical restriction of trade with China, accepting higher prices."),
  Q42_12.y = c("If a country imposes tariffs on Japanese products, Japan should impose tariffs on imports from that country", "Reciprocity in trade: retaliation against countries that impose tariffs on Japan."),
  Q42_13.y = c("To ensure the sustainable use of natural resources, imports of agricultural and fishery products from countries that do not have adequate resource management should be restricted", "Conditional restriction: limiting imports from countries that do not manage resources sustainably; the item closest to CBAM's own logic."),
  Q41_7 = c("I believe that measures to combat global warming cannot move forward without cooperation among nations", "Belief about effectiveness: climate action requires international cooperation."),
  Q41_8 = c("I believe the burden of measures to combat global warming should be shared fairly among all countries", "Fairness norm: the burden of climate action should be shared fairly among countries."),
  Q41_9 = c("If other countries are taking measures to combat global warming, I think Japan should do the same", "Conditional cooperation: Japan should act if other countries act."))
LET <- c(Env = "E", Prot = "P", Norm = "N")
lt <- c("\\begin{ThreePartTable}", "\\begin{TableNotes}[flushleft]", "\\scriptsize",
        "\\item \\textit{Notes:} Item-rest: correlation with the mean of the other items of the same score. Other scores: E environment, P trade protection, N cooperation and fairness. Last column: correlation with wave-2 support.",
        "\\end{TableNotes}", "\\scriptsize", "\\setlength{\\tabcolsep}{3pt}",
        "\\begin{longtable}{@{}>{\\raggedright\\arraybackslash}p{1.1cm}>{\\raggedright\\arraybackslash}p{5.0cm}>{\\raggedright\\arraybackslash}p{4.2cm}ccccc@{}}",
        "\\caption{Items of the three motivation scores: wording, what they measure and how they correlate}",
        "\\label{tab:items} \\\\", "\\toprule",
        "Item & Wording & What it measures & Mean & SD & \\makecell{Item-\\\\rest} & \\makecell{Other\\\\scores} & \\makecell{CBAM\\\\support} \\\\",
        "\\midrule", "\\endfirsthead", "\\multicolumn{8}{l}{\\textit{Table \\thetable, continued}} \\\\", "\\toprule",
        "Item & Wording & What it measures & Mean & SD & \\makecell{Item-\\\\rest} & \\makecell{Other\\\\scores} & \\makecell{CBAM\\\\support} \\\\",
        "\\midrule", "\\endhead", "\\midrule", "\\multicolumn{8}{r}{\\footnotesize \\textit{continued}} \\\\", "\\endfoot",
        "\\bottomrule", "\\insertTableNotes", "\\endlastfoot")
HEAD <- c(Env = "Environment", Prot = "Trade protection", Norm = "Cooperation and fairness")
for (s in names(ITEMS)) {
  lt <- c(lt, sprintf("\\multicolumn{8}{l}{\\textit{%s}} \\\\*[2pt]", HEAD[[s]]))
  for (v in ITEMS[[s]]) {
    x <- datE[[v]]; others <- setdiff(ITEMS[[s]], v)
    ir <- cor(x, rowMeans(as.matrix(datE[others])))
    oth <- setdiff(names(SC), s)
    oc <- paste(sprintf("%s %s", LET[oth], f2(sapply(oth, function(o) cor(x, datE[[SC[[o]]]])))), collapse = "\\\\")
    lt <- c(lt, sprintf("%s & %s & %s & %s & %s & %s & \\makecell{%s} & %s \\\\[3pt]",
                        sub("_", "-", sub("\\.y$", "", v)), WORD[[v]][1], WORD[[v]][2], f2(mean(x)), f2(sd(x)),
                        f2(ir), oc, f2(cor(x, datE$CBAM2_ord))))
  }
}
lt <- c(lt, "\\end{longtable}", "\\end{ThreePartTable}")
wtex(lt, "tab_items.tex")
keep_num("corr_env_items_with_coop", range(sapply(ITEMS$Norm, function(v) cor(datE[[v]], datE$EnvMean_w2))))

# ------------------------------------------------------------------------------
# Table F1: covariate balance across the four wordings
# ------------------------------------------------------------------------------
dB <- datE %>% mutate(strata = factor(CBAM_w1))
BAL <- c(Female = "Genre", `Age (centred)` = "Age_c", Education = "Education", Income = "Revenu",
         `Has child` = "has_child", `CBAM support, wave 1` = "CBAM_w1",
         `Environment, wave 1` = "EnvMean_w1", `Environment, wave 2` = "EnvMean_w2",
         `Trade protection, wave 1` = "ProtMean_w1", `Trade protection, wave 2` = "ProtMean_w2",
         `Cooperation and fairness, wave 2` = "NormMean_w2")
ARMS <- c("Control", "Env", "Prot", "Norm")
# F: covariate on frame and wave-1 strata indicators, HC2 Wald test of the frames (3 df)
F_bal <- sapply(BAL, function(v) {
  f <- if (v == "CBAM_w1") reformulate("arm", v) else reformulate(c("arm", "strata"), v)
  m <- lm(f, dB); V <- vcovHC(m, "HC2"); b <- coef(m)[paste0("arm", ARMS[-1])]
  W <- drop(t(b) %*% solve(V[names(b), names(b)]) %*% b)
  c(F = W / 3, p = pf(W / 3, 3, m$df.residual, lower.tail = FALSE))
})
# Joint tests: LPM of assignment to a frame (vs control) on all covariates, HC2;
# multinomial logit of assignment on all covariates, likelihood-ratio test
J_arm <- sapply(ARMS[-1], function(a) {
  s <- dB[dB$arm %in% c("Control", a), ]; s$T <- as.integer(s$arm == a)
  m <- lm(reformulate(unname(BAL), "T"), s); V <- vcovHC(m, "HC2"); b <- coef(m)[unname(BAL)]
  W <- drop(t(b) %*% solve(V[names(b), names(b)]) %*% b)
  c(F = W / length(b), p = pf(W / length(b), length(b), m$df.residual, lower.tail = FALSE))
})
mn1 <- nnet::multinom(reformulate(unname(BAL), "arm"), dB, trace = FALSE)
mn0 <- nnet::multinom(arm ~ 1, dB, trace = FALSE)
LR_MN <- 2 * (as.numeric(logLik(mn1)) - as.numeric(logLik(mn0))); DF_MN <- 3 * length(BAL)
P_MN <- pchisq(LR_MN, DF_MN, lower.tail = FALSE)
body <- c(" & \\multicolumn{4}{c}{Wave-2 frame assignment} & \\\\", "\\cmidrule(lr){2-5}",
          " & Control & \\makecell{Environ-\\\\mental} & \\makecell{Protec-\\\\tionist} & \\makecell{Coop./\\\\fairness} & $F$ \\\\",
          "\\midrule")
for (lab in names(BAL)) {
  v <- BAL[[lab]]
  mm <- tapply(dB[[v]], dB$arm, mean)[ARMS]
  body <- c(body, sprintf("\\quad %s & %s & %s%s \\\\", lab, paste(f0(mm), collapse = " & "),
                          f2(F_bal["F", lab]), st(F_bal["p", lab])))
  if (lab %in% c("Has child", "CBAM support, wave 1")) body <- c(body, "\\noalign{\\vskip 3pt}")
}
body <- c(body, "\\midrule",
          sprintf("Joint test vs.\\ control ($F$) & --- & %s & \\\\", paste(f2(J_arm["F", ]), collapse = " & ")),
          sprintf("\\quad $p$-value & & %s & \\\\", paste(sprintf("[%s]", f3(J_arm["p", ])), collapse = " & ")),
          sprintf("Joint test, all arms & \\multicolumn{4}{c}{$\\chi^2(%d) = %.2f$, $p = %s$} & \\\\", DF_MN, LR_MN, f3(P_MN)),
          "\\midrule",
          sprintf("Observations & %s & \\\\", paste(fmt_n(as.vector(table(dB$arm)[ARMS])), collapse = " & ")))
wtex(tex_table("tab:balance", "Covariate balance across treatment arms",
               "@{}l*{5}{>{\\centering\\arraybackslash}p{1.75cm}}@{}", body,
               paste0(NOTE_STARS, " Group means. $F$: each covariate on group and stratum indicators (HC2). Joint tests: assignment on all covariates (linear probability model against the control; multinomial logit across all groups)."),
               pre = "\\setlength{\\tabcolsep}{3pt}"), "tab_balance.tex")

save_res(list(F_bal = F_bal, J_arm = J_arm, LR_MN = LR_MN, efa3 = F3, efa4 = F4, kmo = KMO_MSA,
              cfa = list(all = CF_ALL[c("fm", "rel")], ret = CF_RET[c("fm", "rel")]),
              mot_cor = R_MOT, mot_p = P_MOT,
              cbam_support = c(extended = mean(datE$CBAM2_ord, na.rm = TRUE),
                               restricted = mean(datR$CBAM2_ord, na.rm = TRUE))),
         "02_descriptives")
cat("02 done.\n")
