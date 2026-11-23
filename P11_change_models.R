# ==============================================================
# P11_change_models.R — MODÈLES EN CHANGEMENTS ET PARENTALITÉ
#
# Résultat : sens du changement de soutien entre les vagues
# (baisse < inchangé < hausse), probit ordonné partiel, variance
# sandwich. Changements de motivation en SD du niveau de vague 1.
#
#   M_C  : chg ~ ΔEnv + ΔProt + niveaux de vague 1 + soutien de
#          vague 1 + socio-démographie        -> tab:ame_change
#   M_CF : M_C + cadrage x (ΔEnv + ΔProt)     -> tab:ame_change_frame,
#                                                tab:change_frame_short
#   Devenir parent entre les vagues (sans enfant en vague 1) :
#     MCO des changements de motivation (HC2) et probit du
#     changement de soutien, par genre        -> tab:parenthood
#     (Panel A : écarts parents - non-parents, P08)
#
# Les AME sont évalués sur 2 500 répondants tirés comme dans le script
# d'origine (tri par KEY_2024, graine 20260914), ce qui redonne ses estimations.
# Sortie : out/P11.rds et les tables dans out/tables/.
# ==============================================================

if (!exists("fit_ppo")) source("P00_setup_data.R")
hr("P11. MODÈLES EN CHANGEMENTS ET PARENTALITÉ")
RES <- list(); CHG <- c("Decreased", "Unchanged", "Increased")
dD <- datE %>% mutate(
  d_raw = CBAM2_ord - CBAM_w1,
  chg = ordered(CHG[sign(d_raw) + 2], levels = CHG),
  D_Env = (EnvMean_w2 - EnvMean_w1) / sd(EnvMean_w1), D_Prot = (ProtMean_w2 - ProtMean_w1) / sd(ProtMean_w1),
  L_Env = as.numeric(scale(EnvMean_w1)), L_Prot = as.numeric(scale(ProtMean_w1)))
DELTAS <- c("D_Env", "D_Prot"); FRAMES <- c("Env", "Prot", "Norm")
BASE_T <- c(DELTAS, "L_Env", "L_Prot", "CBAM_w1", SOCIO, FE_VARS)
DS <- dD[order(dD$KEY_2024), ]; set.seed(20260914); DS <- DS[sample(nrow(DS), N_SUB), ]; DS$chg <- NULL

marg <- function(d, v) { d1 <- d; d1[[v]] <- d1[[v]] + H; d0 <- d; d0[[v]] <- d0[[v]] - H; list(d1 = d1, d0 = d0, div = 2 * H) }
cat3 <- function(dv, C) { x <- contrast(dv, C); x$k <- rep(1:3, length.out = nrow(x)); x }

# --- M_C -------------------------------------------------------
M_C <- fit_ppo(BASE_T, dD, y = "chg")
dvA <- delta_vec(M_C, ame_vecfun(M_C, lapply(setNames(DELTAS, DELTAS), function(v) marg(DS, v))))
RES$ameA <- cbind(delta = rep(DELTAS, each = 3), cat3(dvA, diag(6)))

# --- M_CF : AME sous chaque cadrage et écart au contrôle ----------
ARMS <- levels(dD$arm)
M_CF  <- fit_ppo(c("arm * (D_Env + D_Prot)", BASE_T[-(1:2)]), dD, y = "chg")
M_CF0 <- fit_ppo(c("arm", BASE_T), dD, y = "chg")
CELLS <- expand.grid(bras = ARMS, delta = DELTAS, stringsAsFactors = FALSE)
GB <- lapply(seq_len(nrow(CELLS)), function(i) { e <- DS; e$arm <- factor(CELLS$bras[i], levels = ARMS); marg(e, CELLS$delta[i]) })
dvB <- delta_vec(M_CF, ame_vecfun(M_CF, GB)); K <- length(dvB$est)
pos <- function(a, d, k) (which(CELLS$bras == a & CELLS$delta == d) - 1) * 3 + k
row_of <- function(a, d, k, minus_ctrl) { r <- numeric(K); r[pos(a, d, k)] <- 1; if (minus_ctrl) r[pos("Controle", d, k)] <- -1; r }
RES$ctrl <- bind_rows(lapply(DELTAS, function(d) cbind(delta = d, cat3(dvB, t(sapply(1:3, function(k) row_of("Controle", d, k, FALSE)))))))
RES$diffs <- bind_rows(lapply(DELTAS, function(d) bind_rows(lapply(FRAMES, function(a)
  cbind(delta = d, bras = a, cat3(dvB, t(sapply(1:3, function(k) row_of(a, d, k, TRUE)))))))))
# Interactions cadrage x changement : rapport de vraisemblance et Wald robuste
ix <- grep("arm.*:D_|D_.*:arm", names(theta_V(M_CF)$th), value = TRUE)
tv <- theta_V(M_CF); b <- tv$th[ix]; W <- drop(t(b) %*% solve(tv$V[ix, ix]) %*% b)
LR <- 2 * (as.numeric(logLik(M_CF)) - as.numeric(logLik(M_CF0)))
RES$ix_test <- c(W = W, p_W = pchisq(W, length(ix), lower.tail = FALSE), LR = LR,
                 p_LR = pchisq(LR, length(ix), lower.tail = FALSE), df = length(ix))
print(round(RES$ix_test, 3))

# --- Devenir parent -------------------------------------------
c1 <- data.frame(KEY_2024 = num(w1$KEY), child_w1 = !is.na(num(w1$Q3_2__20)))   # nombre d'enfants, vague 1
dT <- dD %>% left_join(c1, by = "KEY_2024") %>% filter(!child_w1) %>% mutate(became = has_child,   # SD de vague 1 sur les 10 320
  D_Env = (EnvMean_w2 - EnvMean_w1) / sd(base$EnvMean_w1, na.rm = TRUE), D_Prot = (ProtMean_w2 - ProtMean_w1) / sd(base$ProtMean_w1, na.rm = TRUE))
TT_T <- c("became", "Genre", "became:Genre", "CBAM_w1", "Age_c", "Education", "Revenu", FE_VARS)
sw <- mean(dT$Genre)
Lg <- rbind(Pooled = c(1, sw), Men = c(1, 0), Women = c(1, 1))           # poids de became et became:Genre
ols_b <- function(v) { m <- lm(reformulate(TT_T, v), dT); V <- vcovHC(m, type = "HC2"); nm <- c("became", "became:Genre")
  e <- drop(Lg %*% coef(m)[nm]); se <- sqrt(diag(Lg %*% V[nm, nm] %*% t(Lg))); data.frame(g = rownames(Lg), est = e, se = se, p = 2 * pnorm(-abs(e / se))) }
RES$par_ols <- list(D_Env = ols_b("D_Env"), D_Prot = ols_b("D_Prot"))
M_T <- fit_ppo(TT_T, dT, y = "chg")
GT <- lapply(c(0, 1), function(g) { e <- dT[dT$Genre == g, ]; e$chg <- NULL; d1 <- e; d1$became <- 1; d0 <- e; d0$became <- 0
  list(d1 = d1, d0 = d0, div = 1) })
dvT <- delta_vec(M_T, ame_vecfun(M_T, GT))
CT <- rbind(cbind(diag(3) * (1 - sw), diag(3) * sw), cbind(diag(3), 0 * diag(3)), cbind(0 * diag(3), diag(3)))
RES$par_ppo <- cbind(g = rep(rownames(Lg), each = 3), cat3(dvT, CT))
RES$par_n <- c(N = nrow(dT), became = sum(dT$became))
save_res(RES, "P11")

# --------------------------------------------------------------
# Tables
# --------------------------------------------------------------
DLAB <- c(D_Env = "Change in environmental motivation", D_Prot = "Change in trade-protection motivation")
FLAB <- c(Env = "Environmental frame", Prot = "Protectionist frame", Norm = "Cooperation/fairness frame")
r3 <- function(lab, x) c(sprintf("%s & %s \\\\", lab, paste(fe(x$est, x$p), collapse = " & ")),
                         sprintf(" & %s \\\\", paste(fs(x$se), collapse = " & ")))
NOTE_R <- "robust (sandwich) delta-method standard errors in parentheses"
wt(tex_table("How do shifting motivations move CBAM support?", "tab:ame_change", "@{}l*{3}{>{\\centering\\arraybackslash}p{2.3cm}}@{}",
             c(" & Decreased & No change & Increased \\\\", "\\midrule",
               unlist(lapply(DELTAS, function(d) r3(paste("\\quad", DLAB[[d]]), RES$ameA[RES$ameA$delta == d, ]))), "\\midrule",
               "Wave-1 support and motivation levels & \\multicolumn{3}{c}{Yes} \\\\",
               "Socio-demographic characteristics & \\multicolumn{3}{c}{Yes} \\\\",
               "Employment status and prefecture & \\multicolumn{3}{c}{Yes} \\\\",
               sprintf("Observations & \\multicolumn{3}{c}{%s} \\\\", fmt_n(nobs(M_C)))),
             paste0("*** $p<0.01$, ** $p<0.05$, * $p<0.1$. Effect of a one-SD change in motivation on the probability that ",
                    "support decreased, stayed the same or increased, in percentage points; ", NOTE_R, ".")),
   "tab_ame_change.tex")

bodyB <- unlist(lapply(seq_along(DELTAS), function(i) { d <- DELTAS[i]
  c(sprintf("\\multicolumn{4}{l}{\\textit{%s}} \\\\[2pt]", DLAB[[d]]), r3("\\quad Control frame", RES$ctrl[RES$ctrl$delta == d, ]),
    "\\noalign{\\vskip 2pt}", "\\multicolumn{4}{l}{\\quad \\emph{Difference from the control frame}} \\\\[1pt]",
    unlist(lapply(FRAMES, function(a) r3(paste("\\qquad", FLAB[[a]]), RES$diffs[RES$diffs$delta == d & RES$diffs$bras == a, ]))),
    if (i == 1) "\\noalign{\\vskip 5pt}") }))
JT <- sprintf("%.2f ($p = %.2f$)", RES$ix_test[["W"]], RES$ix_test[["p_W"]])
NOTE_IX <- sprintf(paste0("Joint test: robust Wald test of the %d frame-by-change interaction coefficients (the likelihood-ratio ",
                          "test gives %.2f, $p = %.2f$)."), RES$ix_test[["df"]], RES$ix_test[["LR"]], RES$ix_test[["p_LR"]])
wt(tex_table("Does the frame change how shifting motivations move support?", "tab:ame_change_frame",
             "@{}l*{3}{>{\\centering\\arraybackslash}p{2.2cm}}@{}",
             c(" & Decreased & No change & Increased \\\\", "\\midrule", bodyB, "\\midrule",
               sprintf("Joint test of the interactions ($\\chi^{2}(%d)$) & \\multicolumn{3}{c}{%s} \\\\", RES$ix_test[["df"]], JT),
               sprintf("Observations & \\multicolumn{3}{c}{%s} \\\\", fmt_n(nobs(M_CF)))),
             paste0("*** $p<0.01$, ** $p<0.05$, * $p<0.1$. Probability of each outcome, in percentage points, for a one-SD change ",
                    "in motivation; ", NOTE_R, ". ", NOTE_IX)),
   "tab_ame_change_frame.tex")

inc <- function(x) x[x$k == 3, ]
cs <- function(f) sapply(DELTAS, f)
wt(tex_table("Do frames change how shifting motivations move support?", "tab:change_frame_short",
             "@{}l*{2}{>{\\centering\\arraybackslash}p{3.2cm}}@{}",
             c(" & \\makecell{Change in\\\\environmental motivation} & \\makecell{Change in\\\\trade-protection motivation} \\\\", "\\midrule",
               sprintf("Effect under the control wording & %s \\\\", paste(cs(function(d) { x <- inc(RES$ctrl[RES$ctrl$delta == d, ]); fe(x$est, x$p) }), collapse = " & ")),
               sprintf(" & %s \\\\", paste(cs(function(d) fs(inc(RES$ctrl[RES$ctrl$delta == d, ])$se)), collapse = " & ")),
               "\\noalign{\\vskip 2pt}", "\\multicolumn{3}{l}{\\emph{Difference from the control wording}} \\\\[1pt]",
               unlist(lapply(FRAMES, function(a) { x <- lapply(DELTAS, function(d) inc(RES$diffs[RES$diffs$delta == d & RES$diffs$bras == a, ]))
                 c(sprintf("\\quad %s & %s \\\\", sub("frame", "wording", FLAB[[a]]), paste(sapply(x, function(y) fe(y$est, y$p)), collapse = " & ")),
                   sprintf(" & %s \\\\", paste(sapply(x, function(y) fs(y$se)), collapse = " & "))) })),
               "\\midrule", sprintf("Joint test of the interactions ($\\chi^{2}(%d)$) & \\multicolumn{2}{c}{%s} \\\\", RES$ix_test[["df"]], JT),
               sprintf("Observations & \\multicolumn{2}{c}{%s} \\\\", fmt_n(nobs(M_CF)))),
             paste0("*** $p<0.01$, ** $p<0.05$, * $p<0.1$. Probability that support increased, in percentage points, for a one-SD ",
                    "change in motivation; ", NOTE_R, ". All three outcomes are in Table~\\ref{tab:ame_change_frame}. ", NOTE_IX)),
   "tab_change_frame_short.tex")

R8 <- load_res("P08"); gp <- R8$endow$has_child$gap
PL <- c(Pooled = "All new parents", Men = "Fathers", Women = "Mothers")
bodyP <- c("\\multicolumn{6}{l}{\\textit{Panel A. Being a parent: parents versus non-parents}} \\\\[2pt]",
           " & Environment & \\makecell{Trade\\\\protection} & \\makecell{Coop.\\ and\\\\fairness} & & \\\\", "\\cmidrule(lr){2-4}",
           sprintf("\\quad Parents - Non-Parents & %s & & \\\\", paste(fe(gp$est, gp$p, 3), collapse = " & ")),
           sprintf(" & %s & & \\\\", paste(fs(gp$se, 3), collapse = " & ")), "\\noalign{\\vskip 6pt}",
           sprintf("\\multicolumn{6}{l}{\\textit{Panel B. Becoming a parent between the waves ($n = %d$), relative to staying childless}} \\\\[2pt]",
                   RES$par_n[["became"]]),
           " & Environment & \\makecell{Trade\\\\protection} & \\makecell{Support\\\\decreased} & \\makecell{Support\\\\unchanged} & \\makecell{Support\\\\increased} \\\\",
           "\\cmidrule(lr){2-6}",
           unlist(lapply(names(PL), function(g) { o <- lapply(RES$par_ol, function(x) x[x$g == g, ]); q <- RES$par_ppo[RES$par_ppo$g == g, ]
             c(sprintf("\\quad %s & %s & %s & %s \\\\", PL[[g]], fe(o$D_Env$est, o$D_Env$p, 3), fe(o$D_Prot$est, o$D_Prot$p, 3), paste(fe(q$est, q$p), collapse = " & ")),
               sprintf(" & %s & %s & %s \\\\", fs(o$D_Env$se, 3), fs(o$D_Prot$se, 3), paste(fs(q$se), collapse = " & "))) })),
           "\\midrule", sprintf("Observations & \\multicolumn{5}{c}{Panel A: %s; Panel B: %s} \\\\", fmt_n(nrow(dD)), fmt_n(nrow(dT))))
wt(tex_table("Being a parent and becoming a parent: motivations and support", "tab:parenthood",
             "@{}l*{5}{>{\\centering\\arraybackslash}p{1.65cm}}@{}", bodyP,
             paste0("*** $p<0.01$, ** $p<0.05$, * $p<0.1$. Panel~A: gap between parents and non-parents in each motive, in SD ",
                    "(OLS, controls of Model~1 + wave~1, HC2 standard errors). Panel~B: change in each motive, in SD (OLS, HC2 standard ",
                    "errors), and in the probability that support decreased, stayed unchanged or increased between the waves, in ",
                    "percentage points (partial proportional odds probit, ", NOTE_R, "), for respondents who became parents relative to ",
                    "those who stayed childless; both models control for wave-1 support, gender, age, education, income, employment ",
                    "status and prefecture, and interact parenthood with gender. All new parents: average of fathers and mothers ",
                    "weighted by the share of women."),
             pre = c("\\small", "\\setlength{\\tabcolsep}{4pt}")),
   "tab_parenthood.tex")
cat("P11 terminé.\n")
