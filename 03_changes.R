# ==============================================================================
# 03_changes.R -- Changes in motivation and changes in support between waves,
#                 and how far the motivation effects can be read causally
#
# Notation: E1, P1 (E2, P2) are the wave-1 (wave-2) environment and trade-
# protection scores on the wave-1 metric; D_Env = E2 - E1 and D_Prot = P2 - P1
# are within-respondent changes in SD of the wave-1 score. Cooperation and
# fairness was not asked in wave 1.
#
# Outputs
#   Table 5   tab:change               first differences (OLS, HC2)
#   Table E7  tab:motivation_dynamics  levels and changes of the scores
#   Table E8  tab:change_fe            conditional logit by threshold and
#                                      blow-up and cluster estimator
#   Table E9  tab:causal               sensitivity (Cinelli-Hazlett) and
#                                      cross-lagged model
#   numbers   ratio of the lagged-dependent-variable model
# ==============================================================================

if (!exists("fit_ppo")) source("R/00_setup.R")
suppressPackageStartupMessages(library(sensemakr))
hr("03. Changes in motivation")
RES <- list()
dC <- datE
f2 <- function(x) formatC(x, format = "f", digits = 2)
f3 <- function(x) formatC(x, format = "f", digits = 3)

# ------------------------------------------------------------------------------
# Table 5: first differences, OLS with HC2
# ------------------------------------------------------------------------------
FD_SPEC <- list(c("D_Env", "D_Prot", TT3),
                c("D_Env", "D_Prot", TT3, CTRL_T),
                c("D_Env", "D_Prot", TT3, CTRL_T, "E1", "P1"))
RES$fd <- lapply(FD_SPEC, function(tt) {
  o <- ols_hc2(reformulate(tt, "dY"), dC)
  list(ct = o$ct, r2 = summary(o$m)$r.squared, V = o$V[c("D_Env", "D_Prot"), c("D_Env", "D_Prot")])
})
q1 <- list(est = RES$fd[[1]]$ct[c("D_Env", "D_Prot"), 1], V = RES$fd[[1]]$V)
RES$fd_ratio <- ratio_dm(q1, "D_Prot", "D_Env")
cell_fd <- function(v) { e <- sapply(RES$fd, function(x) fe(x$ct[v, 1], x$ct[v, 4], 3))
  s <- sapply(RES$fd, function(x) fs(x$ct[v, 2], 3)); list(e = e, s = s) }
a <- cell_fd("D_Env"); b <- cell_fd("D_Prot")
body <- c(" & (1) & (2) & (3) \\\\", "\\midrule",
          rows2("Change in environmental motivation (1 SD)", a$e, a$s),
          rows2("Change in trade-protection motivation (1 SD)", b$e, b$s),
          "\\midrule",
          "Frame indicators & Yes & Yes & Yes \\\\",
          "Socio-demographic characteristics & No & Yes & Yes \\\\",
          "Employment status and prefecture & No & Yes & Yes \\\\",
          "Wave-1 motivation levels & No & No & Yes \\\\",
          sprintf("$R^2$ & %s \\\\", paste(sapply(RES$fd, function(x) f3(x$r2)), collapse = " & ")),
          sprintf("Observations & \\multicolumn{3}{c}{%s} \\\\", fmt_n(nrow(dC))))
wtex(tex_table("tab:change", "Changes in motivation and changes in CBAM support within respondents",
               "@{}l*{3}{>{\\centering\\arraybackslash}p{2.1cm}}@{}", body,
               paste0(NOTE_STARS, " OLS of the change in support between the waves (1--5 scale) on the changes in motivation (Equation~\\ref{eq:change}), in standard deviations of the wave-1 score; HC2 standard errors in parentheses. With two waves, this is the fixed-effects estimator: every stable characteristic of the respondent is removed. In columns~2 and~3, time-invariant characteristics let the change in support differ with them. Ratio: delta-method standard error.")),
     "tab_change.tex")
keep_num("fd_ratio_prot_env", RES$fd_ratio)

# Lagged-dependent-variable model: wave-2 support on wave-1 support (categories),
# wave-2 and wave-1 scores, controls and frames (OLS)
ldv <- lm(reformulate(c("factor(CBAM_w1)", "E2", "P2", "E1", "P1", CTRL_T, TT3), "CBAM2_ord"), dC)
RES$ldv_ratio <- unname(coef(ldv)["P2"] / coef(ldv)["E2"])
keep_num("ldv_ratio_prot_env", RES$ldv_ratio)
cat(sprintf("First-difference ratio %.2f | LDV ratio %.2f\n", RES$fd_ratio["est"], RES$ldv_ratio))

# ------------------------------------------------------------------------------
# Table E7: levels and changes of the motivation scores
# ------------------------------------------------------------------------------
sE <- W1_CONST[["sE"]]; sP <- W1_CONST[["sP"]]
lev <- function(x) c(mean(x), sd(x), quantile(x, c(.1, .5, .9)))
LV <- cbind(lev(dC$EnvMean_w1), lev(dC$EnvMean_w2), lev(dC$ProtMean_w1), lev(dC$ProtMean_w2))
chg <- function(x) c(mean(x), sd(x), quantile(x, c(.1, .25, .5, .75, .9)),
                     100 * c(mean(x < -1e-9), mean(abs(x) <= 1e-9), mean(x > 1e-9)))
CH <- cbind(chg(dC$D_Env), chg(dC$D_Prot))
rw <- c("Mean", "Standard deviation", "10th percentile", "Median", "90th percentile")
body <- c(" & \\multicolumn{2}{c}{Environment} & \\multicolumn{2}{c}{Trade protection} \\\\",
          "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5}", " & Wave 1 & Wave 2 & Wave 1 & Wave 2 \\\\", "\\midrule",
          "\\multicolumn{5}{l}{\\textit{Panel A. Levels (five-point scale)}} \\\\[2pt]")
for (i in 1:5) body <- c(body, sprintf("\\quad %s & %s \\\\", rw[i],
                                       paste(formatC(LV[i, ], format = "f", digits = if (i <= 2) 3 else 2), collapse = " & ")))
body <- c(body, sprintf("\\quad Correlation between waves & \\multicolumn{2}{c}{%s} & \\multicolumn{2}{c}{%s} \\\\[6pt]",
                        f3(cor(dC$EnvMean_w1, dC$EnvMean_w2)), f3(cor(dC$ProtMean_w1, dC$ProtMean_w2))),
          "\\multicolumn{5}{l}{\\textit{Panel B. Change between waves (SD of the wave-1 level)}} \\\\[2pt]")
rc <- c("Mean", "Standard deviation", "10th percentile", "25th percentile", "Median", "75th percentile",
        "90th percentile", "Decreased (\\%)", "Unchanged (\\%)", "Increased (\\%)")
fmt_c <- function(i, x) if (i <= 7) f0(x) else formatC(x, format = "f", digits = 1)
for (i in seq_along(rc)) body <- c(body, sprintf("\\quad %s & \\multicolumn{2}{c}{%s} & \\multicolumn{2}{c}{%s} \\\\", rc[i],
                                                 fmt_c(i, CH[i, 1]), fmt_c(i, CH[i, 2])))
body <- c(body, "\\multicolumn{5}{l}{\\textit{Panel C. Correlations between the two motives}} \\\\[2pt]",
          sprintf("\\quad Levels, wave 1 & \\multicolumn{4}{c}{%s} \\\\", f3(cor(dC$EnvMean_w1, dC$ProtMean_w1))),
          sprintf("\\quad Levels, wave 2 & \\multicolumn{4}{c}{%s} \\\\", f3(cor(dC$EnvMean_w2, dC$ProtMean_w2))),
          sprintf("\\quad Changes & \\multicolumn{4}{c}{%s} \\\\", f3(cor(dC$D_Env, dC$D_Prot))),
          "\\midrule", sprintf("Observations & \\multicolumn{4}{c}{%s} \\\\", fmt_n(nrow(dC))))
wtex(tex_table("tab:motivation_dynamics", "Motivation scores: levels and changes between waves",
               "@{}l*{4}{>{\\centering\\arraybackslash}p{2cm}}@{}", body,
               "Panel~A: raw scores (1--5). Panel~B: change between waves, in SD of the wave-1 score."),
     "tab_motivation_dynamics.tex")

# ------------------------------------------------------------------------------
# Table E8: fixed-effects ordered logit
#   (1)-(4) Chamberlain conditional logit at each threshold: logit of being
#           above the threshold in wave 2 on the changes, among respondents who
#           cross it between the waves (HC1)
#   (5)     blow-up and cluster: the four dichotomizations stacked, one
#           constant per threshold, common slopes, clustered by respondent
# ------------------------------------------------------------------------------
DELTA <- c("D_Env", "D_Prot")
stack <- do.call(rbind, lapply(1:4, function(cc) {
  B1 <- as.integer(dC$CBAM_w1 > cc); B2 <- as.integer(dC$CBAM2_ord > cc); s <- B1 != B2
  data.frame(id = dC$KEY[s], cut = cc, B2 = B2[s], D_Env = dC$D_Env[s], D_Prot = dC$D_Prot[s],
             T_Env = dC$T_Env[s], T_Prot = dC$T_Prot[s], T_Norm = dC$T_Norm[s])
}))
stack$cut <- factor(stack$cut)
CL <- lapply(1:4, function(cc) {
  sw <- stack[stack$cut == cc, ]
  m <- glm(B2 ~ D_Env + D_Prot + T_Env + T_Prot + T_Norm, family = binomial, data = sw)
  q <- list(est = coef(m)[DELTA], V = vcovHC(m, "HC1")[DELTA, DELTA])
  list(q = q, n = nrow(sw), ratio = ratio_dm(q, "D_Prot", "D_Env"))
})
buc <- glm(B2 ~ cut + D_Env + D_Prot + T_Env + T_Prot + T_Norm, family = binomial, data = stack)
Vb <- vcovCL(buc, cluster = ~ id, type = "HC0")
qB <- list(est = coef(buc)[DELTA], V = Vb[DELTA, DELTA])
RB <- ratio_dm(qB, "D_Prot", "D_Env")
# Equal slopes across thresholds: fully interacted stacked model, clustered Wald test (6 df)
full <- glm(B2 ~ cut / (D_Env + D_Prot + T_Env + T_Prot + T_Norm) - 1, family = binomial, data = stack)
Vf <- vcovCL(full, cluster = ~ id, type = "HC0")
nmE <- paste0("cut", 1:4, ":D_Env"); nmP <- paste0("cut", 1:4, ":D_Prot")
Cm <- matrix(0, 6, length(coef(full)), dimnames = list(NULL, names(coef(full))))
for (j in 1:3) { Cm[j, nmE[1]] <- 1; Cm[j, nmE[j + 1]] <- -1; Cm[3 + j, nmP[1]] <- 1; Cm[3 + j, nmP[j + 1]] <- -1 }
EQ <- wald(drop(Cm %*% coef(full)), Cm %*% Vf %*% t(Cm))
RES$fe <- list(CL = CL, buc = qB, ratio_buc = RB, equal = EQ, n_resp = length(unique(stack$id)), n_pairs = nrow(stack))
cl_cell <- function(i, what) c(sapply(CL, function(x) switch(what,
  est = fe(x$q$est[i], 2 * pnorm(-abs(x$q$est[i] / sqrt(x$q$V[i, i]))), 3), se = fs(sqrt(x$q$V[i, i]), 3))),
  switch(what, est = fe(qB$est[i], 2 * pnorm(-abs(qB$est[i] / sqrt(qB$V[i, i]))), 3), se = fs(sqrt(qB$V[i, i]), 3)))
body <- c(" & \\multicolumn{4}{c}{Threshold} & All thresholds \\\\", "\\cmidrule(lr){2-5}",
          " & 1$|$2 & 2$|$3 & 3$|$4 & 4$|$5 & (common slopes) \\\\", "\\midrule",
          sprintf("Change in environmental & %s \\\\", paste(cl_cell(1, "est"), collapse = " & ")),
          sprintf("\\quad motivation (1 SD) & %s \\\\", paste(cl_cell(1, "se"), collapse = " & ")),
          sprintf("Change in trade-protection & %s \\\\", paste(cl_cell(2, "est"), collapse = " & ")),
          sprintf("\\quad motivation (1 SD) & %s \\\\", paste(cl_cell(2, "se"), collapse = " & ")),
          "\\noalign{\\vskip 3pt}",
          sprintf("Ratio trade protection / & %s & %s \\\\", paste(sapply(CL, function(x) f2(x$ratio["est"])), collapse = " & "), f2(RB["est"])),
          sprintf("\\quad environment & %s & %s \\\\", paste(sapply(CL, function(x) fs(x$ratio["se"])), collapse = " & "), fs(RB["se"])),
          "\\midrule",
          sprintf("\\makecell[l]{Equal slopes across\\\\thresholds ($\\chi^{2}(6)$)} & \\multicolumn{5}{c}{%.2f ($p%s$)} \\\\",
                  EQ["W"], if (EQ["p"] < 0.001) "<0.001" else paste0(" = ", f3(EQ["p"]))),
          sprintf("\\makecell[l]{Respondents crossing\\\\the threshold} & %s & %s \\\\",
                  paste(sapply(CL, function(x) fmt_n(x$n)), collapse = " & "), fmt_n(RES$fe$n_resp)))
wtex(tex_table("tab:change_fe", "Changes in motivation and CBAM support: fixed-effects ordered logit",
               "@{}l*{5}{c}@{}", body,
               sprintf("%s Coefficients in log-odds. Columns 1$|$2 to 4$|$5: conditional logit (Chamberlain, 1980) of answering above the threshold in wave~2, estimated on the respondents who cross it between the waves; HC1 standard errors. Last column: the four dichotomizations stacked, with one constant per threshold and common slopes (blow-up and cluster estimator; Baetschmann et al., 2015); standard errors clustered by respondent, and the count is the number of respondents who cross at least one threshold (%s respondent--threshold pairs). Respondent fixed effects, and with them every stable characteristic, are conditioned out. All columns include the frame indicators. Changes in motivation in standard deviations of the wave-1 score. Ratio: delta-method standard error. Equal slopes: Wald test that the two coefficients are the same at the four thresholds.",
                       NOTE_STARS, fmt_n(nrow(stack))),
               pre = "\\setlength{\\tabcolsep}{4pt}"), "tab_change_fe.tex")

# ------------------------------------------------------------------------------
# Table E9: how causal can the motivation effects be?
#   Panel A: Cinelli and Hazlett (2020) sensitivity of the OLS version of
#            Model 2, wave-1 support as benchmark covariate
#   Panel B: two-wave cross-lagged model in SD units (OLS, HC2)
# ------------------------------------------------------------------------------
ols2 <- lm(reformulate(SPEC$M2, "CBAM2_ord"), datE)
SENS <- lapply(setNames(MOT_Z3, MOT_Z3), function(z) {
  s <- sensemakr(ols2, treatment = z, benchmark_covariates = "CBAM_w1", kd = 1)
  st_ <- s$sensitivity_stats; bb <- s$bounds
  # partial R2 of the benchmark with the motive and with support (Cinelli-Hazlett formulas)
  c(r2yd = st_$r2yd.x, rv_q = st_$rv_q, rv_qa = st_$rv_qa,
    r2dz = unname(partial_r2(lm(reformulate(setdiff(SPEC$M2, z), z), datE), covariates = "CBAM_w1")),
    r2yz = unname(partial_r2(ols2, covariates = "CBAM_w1")))
})
sdz <- function(x) (x - mean(x)) / sd(x)
zz <- dC %>% mutate(Y1 = sdz(CBAM_w1), Y2 = sdz(CBAM2_ord), Ez1 = sdz(EnvMean_w1), Ez2 = sdz(EnvMean_w2),
                    Pz1 = sdz(ProtMean_w1), Pz2 = sdz(ProtMean_w2))
# support_w2 on both wave-1 motives and wave-1 support; each motive_w2 on wave-1
# support and both wave-1 motives; controls throughout
mY <- lm(reformulate(c("Ez1", "Pz1", "Y1", CTRL_T), "Y2"), zz)
mE <- lm(reformulate(c("Y1", "Ez1", "Pz1", CTRL_T), "Ez2"), zz)
mP <- lm(reformulate(c("Y1", "Pz1", "Ez1", CTRL_T), "Pz2"), zz)
# Joint HC2 covariance of coefficients from two equations with the same regressors
joint_z <- function(m1, v1, m2, v2) {
  X <- model.matrix(m1); XtXi <- solve(crossprod(X)); h <- hatvalues(m1)
  w1 <- drop(X %*% XtXi[, v1]) * resid(m1) / sqrt(1 - h)
  w2 <- drop(X %*% XtXi[, v2]) * resid(m2) / sqrt(1 - h)
  V <- matrix(c(sum(w1^2), sum(w1 * w2), sum(w1 * w2), sum(w2^2)), 2)
  d <- coef(m1)[v1] - coef(m2)[v2]
  unname(d / sqrt(V[1, 1] + V[2, 2] - 2 * V[1, 2]))
}
hc <- function(m, v) coeftest(m, vcovHC(m, "HC2"))[v, ]
# z of the difference as in the paper: the two estimates treated as independent.
# z_joint keeps their covariance (same respondents, same regressors) and is smaller.
z_indep <- function(a, b) unname((a[1] - b[1]) / sqrt(a[2]^2 + b[2]^2))
CLAG <- list(Env = list(fw = hc(mY, "Ez1"), bw = hc(mE, "Y1")), Prot = list(fw = hc(mY, "Pz1"), bw = hc(mP, "Y1")))
CLAG$Env$z  <- z_indep(CLAG$Env$fw, CLAG$Env$bw);   CLAG$Env$z_joint  <- joint_z(mY, "Ez1", mE, "Y1")
CLAG$Prot$z <- z_indep(CLAG$Prot$fw, CLAG$Prot$bw); CLAG$Prot$z_joint <- joint_z(mY, "Pz1", mP, "Y1")
keep_num("crosslag_z_joint", c(Env = CLAG$Env$z_joint, Prot = CLAG$Prot$z_joint))
RES$causal <- list(sens = SENS, clag = CLAG)
pc <- function(x) formatC(100 * x, format = "f", digits = 1)
S <- do.call(cbind, SENS)
body <- c(" & Environment & \\makecell{Trade\\\\protection} & \\makecell{Cooperation\\\\and fairness} \\\\", "\\midrule",
          "\\multicolumn{4}{l}{\\textit{Panel A. Sensitivity to omitted confounders (OLS version of Model~2)}} \\\\[2pt]",
          sprintf("\\quad Partial $R^{2}$ of the motive with support (\\%%) & %s \\\\", paste(pc(S["r2yd", ]), collapse = " & ")),
          sprintf("\\quad Robustness value, effect driven to zero (\\%%) & %s \\\\", paste(pc(S["rv_q", ]), collapse = " & ")),
          sprintf("\\quad Robustness value, effect no longer significant (\\%%) & %s \\\\", paste(pc(S["rv_qa", ]), collapse = " & ")),
          sprintf("\\quad Wave-1 support: partial $R^{2}$ with the motive (\\%%) & %s \\\\", paste(pc(S["r2dz", ]), collapse = " & ")),
          sprintf("\\quad Wave-1 support: partial $R^{2}$ with support (\\%%) & \\multicolumn{3}{c}{%s} \\\\", pc(S["r2yz", 1])),
          "\\noalign{\\vskip 4pt}",
          "\\multicolumn{4}{l}{\\textit{Panel B. Two-wave cross-lagged model (SD units, OLS)}} \\\\[2pt]",
          rows2("\\quad Motive in wave 1 $\\rightarrow$ support in wave 2",
                c(fe(CLAG$Env$fw[1], CLAG$Env$fw[4], 3), fe(CLAG$Prot$fw[1], CLAG$Prot$fw[4], 3), "---"),
                c(fs(CLAG$Env$fw[2], 3), fs(CLAG$Prot$fw[2], 3), "")),
          rows2("\\quad Support in wave 1 $\\rightarrow$ motive in wave 2",
                c(fe(CLAG$Env$bw[1], CLAG$Env$bw[4], 3), fe(CLAG$Prot$bw[1], CLAG$Prot$bw[4], 3), "---"),
                c(fs(CLAG$Env$bw[2], 3), fs(CLAG$Prot$bw[2], 3), "")),
          sprintf("\\quad Difference between the two directions ($z$) & %s & %s & \\\\", f2(CLAG$Env$z), f2(CLAG$Prot$z)),
          "\\midrule",
          "\\makecell[l]{Socio-demographics, employment\\\\status and prefecture} & \\multicolumn{3}{c}{Yes} \\\\",
          sprintf("Observations & \\multicolumn{3}{c}{%s} \\\\", fmt_n(nrow(dC))))
wtex(tex_table("tab:causal", "How causal can the motivation effects be? Sensitivity and temporal order",
               "@{}>{\\raggedright\\arraybackslash}p{7.2cm}*{3}{>{\\centering\\arraybackslash}p{2.1cm}}@{}", body,
               paste0(NOTE_STARS, " Panel~A (Cinelli and Hazlett, 2020): share of the residual variance of both the motive and support that an omitted confounder must explain to drive the estimate to zero, or to make it insignificant at 5\\%. Panel~B: wave-2 variable on the wave-1 motive and support, controlling for its own wave-1 level; HC2 standard errors in parentheses. Cooperation and fairness was not measured in wave~1."),
               pre = "\\setlength{\\tabcolsep}{4pt}"), "tab_causal.tex")

save_res(RES, "03_changes")
cat("03 done.\n")
