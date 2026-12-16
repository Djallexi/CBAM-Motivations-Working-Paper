# ==============================================================================
# 05_pathways.R -- Socio-demographic characteristics and motivational pathways
#
# Outputs
#   Table 8   tab:socio_pathways   gaps in the motives (OLS, HC2); women - men in
#                                  the effect of each motive (Model 2 with gender
#                                  x motive interactions); becoming a parent
#   Table G1  tab:socio_ame        Model 1 by response category, share of the
#                                  effect that runs through the motives
#   Table G2  tab:socio_ame_full   Models 1, 1+w1 and 2 by response category
#   Table G3  tab:gender_slopes    linear probability models by gender
# Requires out/01_main.rds (01_main_models.R).
# ==============================================================================

if (!exists("fit_ppo")) source("R/00_setup.R")
hr("05. Socio-demographic characteristics and motivational pathways")
M01 <- load_res("01_main")
RES <- list()
f2 <- function(x) formatC(x, format = "f", digits = 2)
f3 <- function(x) formatC(x, format = "f", digits = 3)

# ------------------------------------------------------------------------------
# Gaps in the motives: OLS of each standardized motive on the Model 1 + wave 1
# controls, HC2
# ------------------------------------------------------------------------------
GAP <- lapply(setNames(MOT_Z3, MOT_Z3), function(z) ols_hc2(reformulate(SPEC$M1w, z), datE)$ct)
gap <- function(v, scale = 1) sapply(MOT_Z3, function(z) c(est = scale * GAP[[z]][v, 1], se = scale * GAP[[z]][v, 2], p = GAP[[z]][v, 4]))

# ------------------------------------------------------------------------------
# Becoming a parent between the waves (respondents childless in wave 1).
# Changes in SD of the wave-1 score (SD over the 10,320 respondents).
# ------------------------------------------------------------------------------
sdE <- sd(base$EnvMean_w1, na.rm = TRUE); sdP <- sd(base$ProtMean_w1, na.rm = TRUE)
dT <- base %>%
  mutate(status = case_when(child_w1 == 0 & child_w2 == 0 ~ "never", child_w1 == 0 & child_w2 == 1 ~ "became",
                            TRUE ~ "other"),
         dEnv = (EnvMean_w2 - EnvMean_w1) / sdE, dProt = (ProtMean_w2 - ProtMean_w1) / sdP) %>%
  filter(status != "other", !is.na(dEnv), !is.na(dProt), !is.na(CBAM_w1), !is.na(CBAM2_ord),
         !is.na(Genre), !is.na(Age_c), !is.na(Education), !is.na(Revenu)) %>%
  mutate(became = as.integer(status == "became"))
newpar <- function(v) {
  m <- lm(reformulate(c("became", "Genre", "became:Genre", "CBAM_w1", "Age_c", "Education", "Revenu", FE_VARS), v), dT)
  V <- vcovHC(m, "HC2"); b <- coef(m)
  L <- matrix(0, 3, length(b), dimnames = list(c("all", "fathers", "mothers"), names(b)))
  L["all", "became"] <- 1; L["all", "became:Genre"] <- mean(dT$Genre)
  L["fathers", "became"] <- 1; L["mothers", c("became", "became:Genre")] <- 1
  e <- drop(L %*% b); s <- sqrt(diag(L %*% V %*% t(L)))
  data.frame(est = e, se = s, p = 2 * pnorm(-abs(e / s)))
}
RES$newpar <- list(Env = newpar("dEnv"), Prot = newpar("dProt"), n = nrow(dT), n_became = sum(dT$became))
cat(sprintf("Transition sample %s, new parents %d\n", fmt_n(nrow(dT)), sum(dT$became)))

# ------------------------------------------------------------------------------
# Women - men in the effect of one SD of each motive (Model 2 + gender x motive)
# Effects on oppose (1+2), neutral (3) and support (4+5); robust delta method
# ------------------------------------------------------------------------------
rg <- run_ppo(c(SPEC$M2, paste0("Genre:", MOT_Z3)), datE, NULL, "M2 x gender")
Gg <- list()
for (z in MOT_Z3) for (g in 0:1) {
  e <- DS_E[DS_E$Genre == g, ]; d1 <- e; d1[[z]] <- d1[[z]] + H; d0 <- e; d0[[z]] <- d0[[z]] - H
  Gg[[paste(z, g, sep = "|")]] <- list(X1 = clm_design(rg$m, d1), X0 = clm_design(rg$m, d0), div = 2 * H)
}
grp <- function(c5) c(opp = c5[1] + c5[2], neu = c5[3], sup = c5[4] + c5[5])
gvec <- function(th) unlist(lapply(MOT_Z3, function(z) {
  a <- lapply(0:1, function(g) { x <- Gg[[paste(z, g, sep = "|")]]
    grp(100 * (colMeans(clm_P(rg$m, x$X1, th)) - colMeans(clm_P(rg$m, x$X0, th))) / x$div) })
  setNames(a[[2]] - a[[1]], paste(z, c("opp", "neu", "sup"), sep = "|"))
}))
jg <- jacobian(gvec, rg$th)
RES$gender_diff <- lin(list(est = jg$est, V = jg$J %*% rg$V %*% t(jg$J)), diag(length(jg$est)))
rownames(RES$gender_diff) <- names(jg$est)

# ------------------------------------------------------------------------------
# Table 8
# ------------------------------------------------------------------------------
cells3 <- function(x, d = 3) list(e = fe(x["est", ], x["p", ], d), s = fs(x["se", ], d))
GD <- RES$gender_diff
gd_row <- function(k, lab) { x <- GD[paste(MOT_Z3, k, sep = "|"), ]; rows2(lab, fe(x$est, x$p, 2), fs(x$se, 2)) }
np <- function(i, lab) rows2(lab, c(fe(RES$newpar$Env$est[i], RES$newpar$Env$p[i], 3), fe(RES$newpar$Prot$est[i], RES$newpar$Prot$p[i], 3), "--"),
                             c(fs(RES$newpar$Env$se[i], 3), fs(RES$newpar$Prot$se[i], 3), ""))
g_f <- cells3(gap("Genre")); g_c <- cells3(gap("has_child"))
g_a <- cells3(gap("Age_c", 10)); g_e <- cells3(gap("Education", 2)); g_i <- cells3(gap("Revenu", 2))
body <- c(" & Environment & \\makecell{Trade\\\\protection} & \\makecell{Cooperation\\\\and fairness} \\\\", "\\midrule",
          "\\multicolumn{4}{@{}l}{\\textit{Panel A.1. Gender}} \\\\[2pt]",
          rows2("\\quad Women $-$ men", g_f$e, g_f$s), "\\noalign{\\vskip 4pt}",
          "\\multicolumn{4}{@{}l}{\\textit{Panel A.2. Women $-$ men in the effect of one SD of each motive (pp)}} \\\\[2pt]",
          gd_row("opp", "\\quad Oppose or strongly oppose"), gd_row("neu", "\\quad Neutral"),
          gd_row("sup", "\\quad Support or strong support"), "\\noalign{\\vskip 4pt}",
          "\\multicolumn{4}{@{}l}{\\textit{Panel B. Parenthood}} \\\\[2pt]",
          rows2("\\quad Parents $-$ non-parents", g_c$e, g_c$s),
          "\\multicolumn{4}{@{}l}{\\quad \\textit{Becoming a parent between the waves (change in the motive):}} \\\\",
          np(1, sprintf("\\quad \\quad All new parents ($n = %d$)", RES$newpar$n_became)),
          np(2, "\\quad \\quad Fathers"), np(3, "\\quad \\quad Mothers"), "\\noalign{\\vskip 4pt}",
          "\\multicolumn{4}{@{}l}{\\textit{Panel C. Age, education and income}} \\\\[2pt]",
          rows2("\\quad Age (+10 years)", g_a$e, g_a$s), rows2("\\quad Education (+2 points)", g_e$e, g_e$s),
          rows2("\\quad Income (+2 brackets)", g_i$e, g_i$s), "\\midrule",
          "Controls as in Model~1 + wave~1 & \\multicolumn{3}{c}{Yes} \\\\",
          sprintf("Observations & \\multicolumn{3}{c}{%s (becoming a parent: %s)} \\\\", fmt_n(nrow(datE)), fmt_n(RES$newpar$n)))
wtex(tex_table("tab:socio_pathways", "Socio-demographic characteristics and the motives",
               "@{}l*{3}{>{\\centering\\arraybackslash}p{2.4cm}}@{}", body,
               paste0(NOTE_STARS, " Panels~A.1, B and~C: OLS, HC2 standard errors in parentheses. Panel~A.2:  from Model~2 with gender $\\times$ motive interactions; delta-method standard errors with a robust (sandwich) variance (Section~\\ref{sec:robust_se}).")),
     "tab_socio_pathways.tex")

# ------------------------------------------------------------------------------
# Tables G1 and G2: socio-demographic characteristics by response category
# ------------------------------------------------------------------------------
SOC <- c(Genre = "Female", Age_c = "Age", Education = "Education", Revenu = "Income", has_child = "Has child")
catq <- function(k, v) pick(M01[[k]]$ame, paste0(v, "|cat", 1:5))
# Share of the Model 1 + w1 effect on support that runs through the motives:
# sum over motives of (gap in the motive) x (Model 2 effect of the motive on support)
eff2 <- sapply(MOT_Z3, function(z) M01$M2$ame$est[[paste0(z, "|sup")]])
share <- sapply(names(SOC), function(v) {
  if (v == "Age_c") return(NA)
  tot <- M01$M1w$ame$est[[paste0(v, "|sup")]]
  100 * sum(sapply(MOT_Z3, function(z) GAP[[z]][v, 1]) * eff2) / tot
})
RES$share <- share
body <- c(" & \\makecell{Strongly\\\\oppose} & Oppose & Neutral & Support & \\makecell{Strongly\\\\support} & \\makecell{Share through\\\\motives (\\%)} \\\\",
          "\\midrule")
for (v in names(SOC)) {
  x <- catq("M1", v)
  body <- c(body, sprintf("\\quad %s & %s & %s \\\\", SOC[[v]], paste(fe(x$est, x$p), collapse = " & "),
                          if (is.na(share[v])) "---" else formatC(share[v], format = "f", digits = 0)),
            sprintf(" & %s & \\\\", paste(fs(x$se), collapse = " & ")))
}
body <- c(body, "\\midrule", "\\makecell[l]{Employment status\\\\and prefecture} & \\multicolumn{6}{c}{Yes} \\\\",
          sprintf("Observations & \\multicolumn{6}{c}{%s} \\\\", fmt_n(nrow(datE))))
wtex(tex_table("tab:socio_ame", "Who supports CBAM? Socio-demographic characteristics and each response category",
               "@{}>{\\raggedright\\arraybackslash}p{3.4cm}*{5}{>{\\centering\\arraybackslash}p{1.55cm}}>{\\centering\\arraybackslash}p{2.5cm}@{}", body,
               paste0(NOTE_STARS, " Model~1: probability of each response, in percentage points; robust delta-method standard errors in parentheses. Binary variables: 0 to 1; others: one unit. Last column: share of the effect on support or strong support (Model~1 + wave~1) accounted for by the motivations, i.e.\\ the gap in each motive times the effect of that motive (Model~2), summed over the three motives (Section~\\ref{sec:pathways}); age has no effect to decompose. Full results in Table~\\ref{tab:socio_ame_full}."),
               pre = "\\setlength{\\tabcolsep}{4pt}"), "tab_socio_ame.tex")

body <- c(" & \\makecell{Strongly\\\\oppose} & Oppose & Neutral & Support & \\makecell{Strongly\\\\support} \\\\", "\\midrule")
PAN <- c(M1 = "Panel A. Model 1: socio-demographic characteristics only", M1w = "Panel B. Model 1 + wave-1 support",
         M2 = "Panel C. Model 2: wave-1 support and motivations held constant")
for (k in names(PAN)) {
  body <- c(body, sprintf("\\multicolumn{6}{l}{\\textit{%s}} \\\\[2pt]", PAN[[k]]))
  for (v in names(SOC)) { x <- catq(k, v); body <- c(body, rows2(paste("\\quad", SOC[[v]]), fe(x$est, x$p), fs(x$se))) }
  body <- c(body, "\\noalign{\\vskip 5pt}")
}
body <- c(body, "\\multicolumn{6}{l}{\\textit{Panel D. Change once motivations are added (C $-$ B)}} \\\\[2pt]")
for (v in names(SOC)) {
  dlt <- catq("M2", v)$est - catq("M1w", v)$est
  body <- c(body, sprintf("\\quad %s & %s \\\\", SOC[[v]], paste(sprintf("\\textbf{%s}", fe(dlt, NA)), collapse = " & ")))
}
body <- c(body, "\\midrule", "Employment status and prefecture & \\multicolumn{5}{c}{Yes} \\\\",
          sprintf("Observations & \\multicolumn{5}{c}{%s} \\\\", fmt_n(nrow(datE))))
wtex(tex_table("tab:socio_ame_full", "Socio-demographic characteristics: average marginal effects on each response category, from Model~1 to Model~2",
               "@{}l*{5}{>{\\centering\\arraybackslash}p{1.6cm}}@{}", body,
               paste0(NOTE_STARS, " Probability of each response, in percentage points; robust delta-method standard errors in parentheses. Binary variables: 0 to 1; others: one unit. Panel~D = Panel~C $-$ Panel~B: the part of each association that runs through the motivations."),
               pre = "\\setlength{\\tabcolsep}{4pt}"), "tab_socio_ame_full.tex")

# ------------------------------------------------------------------------------
# Table G3: linear probability models with gender x motive interactions
# ------------------------------------------------------------------------------
dG <- datE; for (k in 1:5) dG[[paste0("A", k)]] <- 100 * (dG$CBAM2_ord == k)
fG <- function(y) lm(reformulate(c(SPEC$M2, paste0("Genre:", MOT_Z3)), y), dG)
LPM <- lapply(paste0("A", 1:5), fG)
X <- model.matrix(LPM[[1]]); XtXi <- solve(crossprod(X)); h <- hatvalues(LPM[[1]])
ixn <- paste0("Genre:", MOT_Z3)
LG <- lapply(MOT_Z3, function(z) {
  rows <- lapply(LPM, function(m) {
    V <- vcovHC(m, "HC2"); b <- coef(m); ix <- paste0("Genre:", z)
    L <- rbind(men = setNames(as.numeric(names(b) == z), names(b)),
               women = setNames(as.numeric(names(b) %in% c(z, ix)), names(b)),
               diff = setNames(as.numeric(names(b) == ix), names(b)))
    e <- drop(L %*% b); s <- sqrt(diag(L %*% V %*% t(L)))
    data.frame(est = e, se = s, p = 2 * pt(-abs(e / s), m$df.residual), row = c("Men", "Women", "Women $-$ men"))
  })
  rows
})
names(LG) <- MOT_Z3
# Joint test of the gender x motive interactions in four of the five answers:
# HC2 covariance across equations (same regressors, residuals of each answer)
W_ <- lapply(1:4, function(k) { r <- resid(LPM[[k]]) / sqrt(1 - h); (X %*% XtXi[, ixn]) * r })
Wm <- do.call(cbind, W_); Vj <- crossprod(Wm)
bj <- unlist(lapply(1:4, function(k) coef(LPM[[k]])[ixn]))
RES$gender_joint <- wald(bj, Vj)
body <- c(" & \\makecell{Strongly\\\\oppose} & Oppose & Neutral & Support & \\makecell{Strongly\\\\support} \\\\", "\\midrule")
for (z in MOT_Z3) {
  body <- c(body, sprintf("\\multicolumn{6}{@{}l}{\\textit{%s}} \\\\", LAB[[z]]))
  for (r in 1:3) {
    e <- sapply(LG[[z]], function(x) fe(x$est[r], x$p[r])); s <- sapply(LG[[z]], function(x) fs(x$se[r]))
    body <- c(body, rows2(paste("\\quad", LG[[z]][[1]]$row[r]), e, s))
  }
}
body <- c(body, "\\midrule",
          sprintf("Joint test of the 12 interactions & \\multicolumn{5}{c}{$\\chi^2(12) = %.2f$ ($p%s$)} \\\\", RES$gender_joint["W"],
                  if (RES$gender_joint["p"] < 0.001) "<0.001" else paste0(" = ", f3(RES$gender_joint["p"]))),
          sprintf("Observations & \\multicolumn{5}{c}{%s} \\\\", fmt_n(nrow(dG))))
wtex(tex_table(c("tab:gender_slopes_full", "tab:gender_contribution", "tab:gender_slopes"),
               "Gender and the motives: effect of one SD of each motive on the probability of each response",
               "@{}l*{5}{c}@{}", body,
               paste0(NOTE_STARS, " Linear probability models with the regressors of Model~2 and gender $\\times$ motive interactions; the outcome is 100 if the respondent gives that answer, so effects are in percentage points and each row sums to zero. Men: coefficient of the motive; women: coefficient of the motive plus its interaction with gender. HC2 standard errors in parentheses. Joint test: the gender $\\times$ motive interactions of four of the five answers, since each motive's five interactions sum to zero. The gap between women and men in each motive is in Table~\\ref{tab:socio_pathways}, Panel~A."),
               pre = c("\\scriptsize", "\\setlength{\\tabcolsep}{4pt}")), "tab_gender_slopes.tex")

save_res(RES, "05_pathways")
cat("05 done.\n")
