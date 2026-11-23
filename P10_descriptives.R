# ==============================================================
# P10_descriptives.R — DONNÉES, MESURE ET DESIGN
#
#   tab:cbam_distribution   soutien au CBAM par échantillon
#   tab:descriptives        statistiques descriptives
#   tab:attrition           construction de l'échantillon
#   tab:efa3, tab:efa4      analyse factorielle exploratoire
#   tab:cfa3                analyse factorielle confirmatoire
#   tab:balance             équilibre des bras de cadrage (HC2)
#   tab:motivation_dynamics motivations entre les deux vagues
#
# Écrit directement dans out/tables/.
# ==============================================================

if (!exists("fit_ppo")) source("P00_setup_data.R")
suppressMessages({ library(psych); library(lavaan); library(nnet) })
hr("P10. DONNÉES, MESURE ET DESIGN")

# --------------------------------------------------------------
# tab:cbam_distribution
# --------------------------------------------------------------
cnt <- function(y) { n <- table(factor(y, 1:5)); sprintf("%s (%.1f\\%%)", fmt_n(as.integer(n)), 100 * n / sum(n)) }
DIST <- cbind(cnt(num(w2$Q42_1__350)), cnt(datE$CBAM2_ord), cnt(datM$CBAM2_ord))
wt(tex_table("CBAM support in the second-wave survey", "tab:cbam_distribution",
             "@{}l*{3}{>{\\centering\\arraybackslash}p{3cm}}@{}",
             c("Response category & All respondents & Extended sample & Restricted sample \\\\", "\\midrule",
               sprintf("%d. %s & %s \\\\", 1:5, CATS, apply(DIST, 1, paste, collapse = " & ")), "\\midrule",
               sprintf("Total & %s (100\\%%) & %s (100\\%%) & %s (100\\%%) \\\\", fmt_n(nrow(w2)), fmt_n(nrow(datE)), fmt_n(nrow(datM)))),
             paste("Column shares in parentheses. Extended sample: excludes straight-liners and respondents who did not",
                   "report income. Restricted sample: also excludes respondents unable to state a cost expectation.")),
   "tab_cbam_distribution.tex")

# --------------------------------------------------------------
# tab:descriptives
# --------------------------------------------------------------
ds_row <- function(lab, def, k, x) sprintf("\\quad %s & %s & %s & %.3f & %.3f \\\\", lab, def, k, mean(x), sd(x))
wt(tex_table("Descriptive statistics", "tab:descriptives}\\label{tab:desc_extended}\\label{tab:desc_restricted",
             "@{}l>{\\raggedright\\arraybackslash}p{5.6cm}ccc@{}",
             c("Variable & Definition & Items & \\makecell{Mean or\\\\share} & SD \\\\", "\\midrule",
               sprintf("\\multicolumn{5}{l}{\\textit{Panel A. Motivation for supporting CBAM (extended sample, $N = %s$)}} \\\\[2pt]", fmt_n(nrow(datE))),
               ds_row("Environmental protection", "1--5 scale (mean of items)", 2, datE$EnvMean_w2),
               ds_row("Trade protection", "1--5 scale (mean of items)", 5, datE$ProtMean_w2),
               ds_row("Cooperation and fairness", "1--5 scale (mean of items)", 3, datE$NormMean_w2), "\\noalign{\\vskip 4pt}",
               sprintf("\\multicolumn{5}{l}{\\textit{Panel B. Socioeconomic characteristics (extended sample, $N = %s$)}} \\\\[2pt]", fmt_n(nrow(datE))),
               ds_row("Age", "Years", "", datE$Age), ds_row("Gender", "Share of women", "", datE$Genre),
               ds_row("Education", "Highest degree, 1--11 (5 = junior college, 7 = university)", "", datE$Education),
               ds_row("Income", "Own annual income, 1--13 (4 = 2--4 million yen)", "", datE$Revenu),
               ds_row("Has child", "Share with at least one child", "", datE$has_child), "\\noalign{\\vskip 4pt}",
               sprintf("\\multicolumn{5}{l}{\\textit{Panel C. Cost perception measures (restricted sample, $N = %s$)}} \\\\[2pt]", fmt_n(nrow(datM))),
               ds_row("Concern about the cost burden", "1--5 (3 = hard to say, 4 = a little worried)", "", datM$CostConcern),
               ds_row("Expected cost of CBAM", "1--5 (2 = up to 10,000 yen, 3 = 10,000--30,000 yen per year)", "", datM$CostExp)),
             paste("Panel~A: raw scores (mean of items, 1--5), standardized in the regressions. Education and income are",
                   "ordinal brackets. Panel~C: restricted sample only."), pre = c("\\small", "\\setlength{\\tabcolsep}{4pt}")),
   "tab_descriptives.tex")

# --------------------------------------------------------------
# tab:attrition : filtres successifs
# --------------------------------------------------------------
ok <- list(cbam = !is.na(base$CBAM2_ord),
           socio = with(base, !is.na(Genre) & !is.na(Age) & !is.na(Education) & !is.na(has_child)),
           mot = with(base, !is.na(EnvMean_w2) & !is.na(ProtMean_w2) & !is.na(NormMean_w2)),
           inc = !is.na(base$Revenu), w1 = !is.na(base$CBAM_w1),
           cost = !is.na(base$CostExp) & !is.na(base$CostConcern))
keep <- rep(TRUE, nrow(base)); N_STEP <- c(nrow(w2), nrow(base))
for (k in names(ok)) { keep <- keep & ok[[k]]; N_STEP <- c(N_STEP, sum(keep)) }
stopifnot(tail(N_STEP, 1) == nrow(datM), N_STEP[7] == nrow(datE))
STEP <- c("Raw second-wave respondents", "$-$ Straight-liners (zero variance)", "$+$ CBAM support, wave 2",
          "$+$ Socio-demographics", "$+$ Motivations", "$+$ Income", "$+$ CBAM support, wave 1", "$+$ Expected cost")
wt(tex_table("Data cleaning, sample construction and comparison of respondents", "tab:attrition",
             "@{}l*{4}{>{\\centering\\arraybackslash}p{2cm}}@{}",
             c("\\multicolumn{5}{l}{\\textit{Panel A. Sample construction}} \\\\[2pt]", "Step & $N$ & Dropped & \\% retained & \\\\", "\\midrule",
               sprintf("%s & %s & %s & %.1f & \\\\", STEP, fmt_n(N_STEP), c("---", fmt_n(-diff(N_STEP))), 100 * N_STEP / N_STEP[1])),
             paste("Each filter is applied on top of the previous ones. Straight-liners give the same answer to all 19",
                   "attitudinal items.")),
   "tab_attrition.tex")

# --------------------------------------------------------------
# tab:efa3, tab:efa4, tab:cfa3 (échantillon élargi, items d'ouverture inversés)
# --------------------------------------------------------------
REV <- c("Q41_3.y", "Q41_5.y", "Q41_6.y", "Q42_1.y")
POOL <- c("Q34_10.y", "Q41_1.y", "Q41_2.y", "Q34_12.y", "Q35_6.y", "Q41_3.y", "Q41_4.y", "Q41_5.y", "Q41_6.y",
          "Q42_1.y", "Q42_2.y", "Q42_3.y", "Q42_11.y", "Q42_12.y", "Q42_13.y", "Q41_7", "Q41_8", "Q41_9")
X <- datE[, POOL]; for (v in REV) X[[v]] <- 6 - X[[v]]
KMO_ <- KMO(X)$MSA
FTIT <- c(Prot = "Trade protection", Norm = "Cooperation", Env = "Environment", Glob = "Globalisation")
efa_tab <- function(k, keep, caption, label, fit_rows) {
  f <- fa(X, nfactors = k, fm = "ml", rotate = "oblimin"); L <- unclass(f$loadings)
  # nom de chaque facteur : celui des items retenus qui y chargent le plus
  nm <- sapply(seq_len(k), function(j) names(which.max(sapply(keep, function(it) mean(abs(L[it, j]))))))
  ord <- order(match(nm, names(FTIT))); L <- L[, ord, drop = FALSE]; nm <- nm[ord]
  fac <- apply(abs(L), 1, function(r) if (max(r) < .30) 99 else which.max(r))
  ret <- rownames(L) %in% unlist(keep)
  o <- order(!ret, fac, -apply(abs(L), 1, max))
  cell <- function(i) sapply(seq_len(k), function(j) if (abs(L[i, j]) < .30) "" else
    if (ret[i]) sprintf("\\textbf{%.2f}", L[i, j]) else sprintf("%.2f", L[i, j]))
  rows <- sapply(o, function(i) sprintf("%s\\quad %s%s & %s \\\\", if (ret[i]) "\\rowcolor{gray!15} " else "",
                                       gsub("_", "\\\\_", sub("\\.y$", "", rownames(L)[i])),
                                       if (rownames(L)[i] %in% REV) "$^{\\dagger}$" else "", paste(cell(i), collapse = " & ")))
  nr <- sum(ret)
  body <- c(sprintf(" & %s \\\\", paste(sprintf("\\makecell{%s}", gsub(" ", "\\\\\\\\", FTIT[nm])), collapse = " & ")), "\\midrule",
            sprintf("\\multicolumn{%d}{l}{\\textit{Items retained}} \\\\[2pt]", k + 1), rows[1:nr], "\\noalign{\\vskip 4pt}",
            sprintf("\\multicolumn{%d}{l}{\\textit{Items not retained}} \\\\[2pt]", k + 1), rows[-(1:nr)], "\\midrule",
            if (fit_rows) c(sprintf("Variance explained & %s \\\\", paste(sprintf("%.2f", f$Vaccounted["Proportion Var", ord]), collapse = " & ")),
                            sprintf("RMSEA & \\multicolumn{%d}{c}{%.3f} \\\\", k, f$RMSEA[1]),
                            sprintf("TLI & \\multicolumn{%d}{c}{%.3f} \\\\", k, f$TLI)),
            sprintf("Observations & \\multicolumn{%d}{c}{%s} \\\\", k, fmt_n(nrow(X))))
  wt(tex_table(caption, label, sprintf("@{}l*{%d}{>{\\centering\\arraybackslash}p{2.2cm}}@{}", k), body,
               paste0("Maximum-likelihood extraction, oblimin rotation; loadings below 0.30 omitted. $^{\\dagger}$ reverse-coded ",
                      "items. Shaded rows: retained items. KMO $=", sprintf("%.2f", KMO_), "$; Bartlett's test $p<0.001$.")),
     paste0("tab_", sub("tab:", "", label), ".tex"))
  f
}
efa3 <- efa_tab(3, ITEMS, "Exploratory factor analysis, three-factor solution", "tab:efa3", TRUE)
efa4 <- efa_tab(4, c(ITEMS, list(Glob = c("Q41_5.y", "Q41_6.y"))), "Exploratory factor analysis, four-factor solution",
                "tab:efa4", FALSE)

cfa_fit <- function(it) cfa(paste(sapply(names(it), function(f) paste(f, "=~", paste(it[[f]], collapse = " + "))),
                                  collapse = "\n"), data = X, estimator = "MLR", std.lv = TRUE)
ALL <- list(Env = c("Q34_10.y", "Q41_1.y", "Q41_2.y"), Prot = setdiff(POOL, c("Q34_10.y", "Q41_1.y", "Q41_2.y", ITEMS$Norm)),
            Norm = ITEMS$Norm)
CF <- list(cfa_fit(ALL), cfa_fit(ITEMS))
rel <- function(f) standardizedSolution(f) %>% filter(op == "=~") %>% group_by(lhs) %>%
  summarise(k = n(), omega = sum(est.std)^2 / (sum(est.std)^2 + sum(1 - est.std^2)), AVE = mean(est.std^2))
RL <- lapply(CF, rel)
fit_r <- sapply(c("cfi", "tli", "rmsea", "srmr"), function(ix)
  sprintf("\\quad %s & %.3f & %.3f \\\\", toupper(ix), fitMeasures(CF[[1]], ix), fitMeasures(CF[[2]], ix)))
rel_r <- unlist(lapply(c("Env", "Prot", "Norm"), function(f) { a <- RL[[1]][RL[[1]]$lhs == f, ]; b <- RL[[2]][RL[[2]]$lhs == f, ]
  c(sprintf("\\quad %s, $\\omega$ & %.3f & %.3f \\\\", FTIT[[f]], a$omega, b$omega),
    sprintf("\\quad %s, AVE & %.3f & %.3f \\\\", FTIT[[f]], a$AVE, b$AVE),
    sprintf("\\quad %s, items & %d & %d \\\\", FTIT[[f]], a$k, b$k)) }))
wt(tex_table("Confirmatory factor analysis: all candidate items versus retained items", "tab:cfa3", "@{}lcc@{}",
             c(" & All candidates & Retained items \\\\", "\\midrule", "\\multicolumn{3}{l}{\\textit{Fit}} \\\\[2pt]", fit_r,
               "\\noalign{\\vskip 4pt}", "\\multicolumn{3}{l}{\\textit{Reliability}} \\\\[2pt]", rel_r, "\\midrule",
               sprintf("Observations & %s & %s \\\\", fmt_n(nrow(X)), fmt_n(nrow(X)))),
             paste("Maximum-likelihood estimation with robust standard errors. $\\omega$: McDonald's reliability coefficient;",
                   "AVE: average variance extracted.")),
   "tab_cfa3.tex")

# --------------------------------------------------------------
# tab:balance : moyennes par bras ; F de chaque covariable sur les
# bras et les strates (soutien de vague 1), HC2 ; tests joints
# --------------------------------------------------------------
BAL <- c(Genre = "Female", Age_c = "Age (centred)", Education = "Education", Revenu = "Income", has_child = "Has child",
         CBAM_w1 = "CBAM support, wave 1", EnvMean_w1 = "Environment, wave 1", EnvMean_w2 = "Environment, wave 2",
         ProtMean_w1 = "Trade protection, wave 1", ProtMean_w2 = "Trade protection, wave 2",
         NormMean_w2 = "Cooperation and fairness, wave 2")
dB <- datE %>% mutate(strate = factor(CBAM_w1))
F_hc2 <- function(m, tt) { b <- coef(m)[tt]; W <- drop(t(b) %*% solve(vcovHC(m, type = "HC2")[tt, tt]) %*% b) / length(tt)
  c(F = W, p = pf(W, length(tt), m$df.residual, lower.tail = FALSE)) }
TTA <- c("armEnv", "armProt", "armNorm")
bal <- t(sapply(names(BAL), function(v) {
  m <- lm(reformulate(c("arm", if (v != "CBAM_w1") "strate"), v), dB)   # la strate est le soutien de vague 1
  c(tapply(dB[[v]], dB$arm, mean), F_hc2(m, TTA)) }))
jt <- sapply(c("Env", "Prot", "Norm"), function(a) { s <- dB[dB$arm %in% c("Controle", a), ]; s$y <- as.integer(s$arm == a)
  F_hc2(lm(reformulate(names(BAL), "y"), s), names(BAL)) })
mn <- 2 * (as.numeric(logLik(multinom(reformulate(names(BAL), "arm"), dB, trace = FALSE))) -
             as.numeric(logLik(multinom(arm ~ 1, dB, trace = FALSE))))
dfm <- 3 * length(BAL)
wt(tex_table("Covariate balance across treatment arms", "tab:balance", "@{}l*{5}{>{\\centering\\arraybackslash}p{1.75cm}}@{}",
             c(" & \\multicolumn{4}{c}{Wave-2 frame assignment} & \\\\", "\\cmidrule(lr){2-5}",
               " & Control & \\makecell{Environ-\\\\mental} & \\makecell{Protec-\\\\tionist} & \\makecell{Cooperation/\\\\fairness} & $F$ \\\\",
               "\\midrule",
               unlist(lapply(names(BAL), function(v) c(if (v %in% c("CBAM_w1", "EnvMean_w1")) "\\noalign{\\vskip 3pt}",
                 sprintf("\\quad %s & %s & %s \\\\", BAL[[v]], paste(fe(bal[v, 1:4], NA, 3), collapse = " & "),
                         fe(bal[v, "F"], bal[v, "p"]))))),
               "\\midrule", sprintf("Joint test vs.\\ control ($F$) & --- & %s & \\\\", paste(sprintf("%.2f", jt["F", ]), collapse = " & ")),
               sprintf("\\quad $p$-value & & %s & \\\\", paste(sprintf("[%.3f]", jt["p", ]), collapse = " & ")),
               sprintf("Joint test, all arms & \\multicolumn{4}{c}{$\\chi^2(%d) = %.2f$, $p = %.3f$} & \\\\", dfm, mn,
                       pchisq(mn, dfm, lower.tail = FALSE)),
               "\\midrule", sprintf("Observations & %s & \\\\", paste(fmt_n(as.integer(table(dB$arm))), collapse = " & "))),
             paste("*** $p<0.01$, ** $p<0.05$, * $p<0.1$. Group means. $F$: each covariate on group and stratum indicators (HC2).",
                   "Joint tests: assignment on all covariates (linear probability model against the control, HC2; multinomial",
                   "logit across all groups)."), pre = "\\setlength{\\tabcolsep}{3pt}"),
   "tab_balance.tex")

# --------------------------------------------------------------
# tab:motivation_dynamics
# --------------------------------------------------------------
dc <- datE %>% mutate(D_Env = (EnvMean_w2 - EnvMean_w1) / sd(EnvMean_w1), D_Prot = (ProtMean_w2 - ProtMean_w1) / sd(ProtMean_w1))
lv <- function(f, d = 3) unlist(lapply(c("EnvMean", "ProtMean"), function(s) sapply(c("_w1", "_w2"), function(w)
  formatC(f(dc[[paste0(s, w)]]), format = "f", digits = d))))
q <- function(p) function(x) quantile(x, p)
two <- function(f, d = 3) sprintf("\\multicolumn{2}{c}{%s} & \\multicolumn{2}{c}{%s}",
                                  fe(f(dc$D_Env), NA, d), fe(f(dc$D_Prot), NA, d))
sh <- function(sg) function(x) 100 * mean(sign(x) == sg)
wt(tex_table("Motivation scores: levels and changes between waves", "tab:motivation_dynamics",
             "@{}l*{4}{>{\\centering\\arraybackslash}p{2cm}}@{}",
             c(" & \\multicolumn{2}{c}{Environment} & \\multicolumn{2}{c}{Trade protection} \\\\", "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5}",
               " & Wave 1 & Wave 2 & Wave 1 & Wave 2 \\\\", "\\midrule",
               "\\multicolumn{5}{l}{\\textit{Panel A. Levels (five-point scale)}} \\\\[2pt]",
               sprintf("\\quad Mean & %s \\\\", paste(lv(mean), collapse = " & ")),
               sprintf("\\quad Standard deviation & %s \\\\", paste(lv(sd), collapse = " & ")),
               sprintf("\\quad 10th percentile & %s \\\\", paste(lv(q(.1), 2), collapse = " & ")),
               sprintf("\\quad Median & %s \\\\", paste(lv(median, 2), collapse = " & ")),
               sprintf("\\quad 90th percentile & %s \\\\", paste(lv(q(.9), 2), collapse = " & ")),
               sprintf("\\quad Correlation between waves & \\multicolumn{2}{c}{%.3f} & \\multicolumn{2}{c}{%.3f} \\\\[6pt]",
                       cor(dc$EnvMean_w1, dc$EnvMean_w2), cor(dc$ProtMean_w1, dc$ProtMean_w2)),
               "\\multicolumn{5}{l}{\\textit{Panel B. Change between waves (SD of the wave-1 level)}} \\\\[2pt]",
               sprintf("\\quad Mean & %s \\\\", two(mean)), sprintf("\\quad Standard deviation & %s \\\\", two(sd)),
               sprintf("\\quad %s percentile & %s \\\\", c("10th", "25th"), c(two(q(.1)), two(q(.25)))),
               sprintf("\\quad Median & %s \\\\", two(median)),
               sprintf("\\quad %s percentile & %s \\\\", c("75th", "90th"), c(two(q(.75)), two(q(.9)))),
               sprintf("\\quad %s (\\%%) & %s \\\\", c("Decreased", "Unchanged", "Increased"),
                       c(two(sh(-1), 1), two(sh(0), 1), two(sh(1), 1))),
               "\\multicolumn{5}{l}{\\textit{Panel C. Correlations between the two motives}} \\\\[2pt]",
               sprintf("\\quad Levels, wave 1 & \\multicolumn{4}{c}{%.3f} \\\\", cor(dc$EnvMean_w1, dc$ProtMean_w1)),
               sprintf("\\quad Levels, wave 2 & \\multicolumn{4}{c}{%.3f} \\\\", cor(dc$EnvMean_w2, dc$ProtMean_w2)),
               sprintf("\\quad Changes & \\multicolumn{4}{c}{%.3f} \\\\", cor(dc$D_Env, dc$D_Prot)),
               "\\midrule", sprintf("Observations & \\multicolumn{4}{c}{%s} \\\\", fmt_n(nrow(dc)))),
             "Panel~A: raw scores (1--5). Panel~B: change between waves, in SD of the wave-1 score."),
   "tab_motivation_dynamics.tex")
cat("P10 terminé.\n")
