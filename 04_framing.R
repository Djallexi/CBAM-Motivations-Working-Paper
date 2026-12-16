# ==============================================================================
# 04_framing.R -- The randomized framing experiment
#
# In wave 2 the CBAM question was worded in one of four versions (control,
# environmental, protectionist, cooperation-and-fairness), randomly assigned
# within strata of wave-1 support. Outcome: support on the 1-5 scale.
#
#   Average effects: ANCOVA (frames, wave-1 strata, motivations, Model 1
#   controls), HC2; difference in means; randomization inference.
#   Heterogeneity: on the control group and one frame's group, the effect of
#   the frame within each third of a motive, holding the two other motives
#   constant (frame x other motives), HC2; highest - lowest third.
#
# Outputs
#   Table 7   tab:frame_effects        average effects, thirds, opposition/support
#   Table F2  tab:thirds_robustness    alternative codings of the moderator
#   Table F3  tab:frame_groups_all     all nine frame-motive pairs, answer by answer
#   numbers   difference in means, randomization inference, Holm, alternative
#             straight-liner definition
# ==============================================================================

if (!exists("fit_ppo")) source("R/00_setup.R")
hr("04. Framing experiment")
t0 <- Sys.time()
RES <- list()
B_RI <- if (exists("B_RI")) B_RI else 5000          # permutations
f2 <- function(x) formatC(x, format = "f", digits = 2)
f3 <- function(x) formatC(x, format = "f", digits = 3)

dF <- datE %>% mutate(strata = factor(CBAM_w1), Y = CBAM2_ord)
CTRL_F <- c("strata", MOT_Z3, CTRL_T)               # covariates of the ANCOVA
FR <- c(T_Env = "Environmental", T_Prot = "Protectionist", T_Norm = "Coop./fairness")
MOT_RAW <- c(EnvMean_z = "EnvMean_w2", ProtMean_z = "ProtMean_w2", NormMean_z = "NormMean_w2")
MLAB <- c(EnvMean_z = "environment", ProtMean_z = "trade protection", NormMean_z = "coop./fairness")
MATCH <- c(T_Env = "EnvMean_z", T_Prot = "ProtMean_z", T_Norm = "NormMean_z")

# ------------------------------------------------------------------------------
# Thirds of a raw score: the two cut points, between distinct values, that make
# the three groups as close to equal as possible (extended sample)
# ------------------------------------------------------------------------------
thirds_cuts <- function(x) {
  u <- sort(unique(x)); cum <- cumsum(table(factor(x, levels = u))); N <- length(x)
  best <- c(Inf, NA, NA)
  for (a in seq_len(length(u) - 2)) for (b in (a + 1):(length(u) - 1)) {
    n <- c(cum[a], cum[b] - cum[a], N - cum[b]); dev <- sum(abs(n - N / 3))
    if (dev < best[1]) best <- c(dev, u[a], u[b])
  }
  best[2:3]                                        # upper value of thirds 1 and 2
}
third_of <- function(x, cuts) 1L + (x > cuts[1] + 1e-9) + (x > cuts[2] + 1e-9)
CUTS <- lapply(MOT_RAW, function(v) thirds_cuts(dF[[v]]))
for (z in MOT_Z3) dF[[paste0("G_", z)]] <- third_of(dF[[MOT_RAW[[z]]]], CUTS[[z]])
cut_lab <- function(z) {
  x <- dF[[MOT_RAW[[z]]]]; g <- dF[[paste0("G_", z)]]
  r <- lapply(1:3, function(k) range(x[g == k]))
  fmtv <- function(v) sub("0$", "", sub("\\.?0+$", "", formatC(v, format = "f", digits = 2)))
  f1 <- function(v) { s <- formatC(v, format = "f", digits = 2); if (grepl("0$", s)) formatC(v, format = "f", digits = 1) else s }
  mid <- if (r[[2]][1] == r[[2]][2]) f1(r[[2]][1]) else paste0(f1(r[[2]][1]), "--", f1(r[[2]][2]))
  c(low = f1(r[[1]][2]), mid = mid, high = f1(r[[3]][1]))
}

# ------------------------------------------------------------------------------
# Average effects
# ------------------------------------------------------------------------------
anc <- ols_hc2(reformulate(c(TT3, CTRL_F), "Y"), dF)
JA <- wald(coef(anc$m)[TT3], anc$V[TT3, TT3])
RES$ancova <- list(ct = anc$ct[TT3, ], joint = JA)
RES$diff_means <- sapply(names(FR), function(a) mean(dF$Y[dF[[a]] == 1]) - mean(dF$Y[dF$arm == "Control"]))
dm <- ols_hc2(reformulate(TT3, "Y"), dF)                    # plain difference in means
RES$se_ratio <- sqrt(diag(anc$V)[TT3]) / sqrt(diag(dm$V)[TT3])
# Randomization inference: frames permuted within wave-1 strata, ANCOVA coefficient
perm_within <- function(arm, strata) { out <- arm; for (s in levels(strata)) { i <- which(strata == s); out[i] <- arm[i][sample.int(length(i))] }; out }
Xc <- model.matrix(reformulate(CTRL_F), dF)
ri_coef <- function(arm) { Tm <- sapply(names(FR), function(a) as.integer(arm == sub("T_", "", a)))
  coef(lm.fit(cbind(Tm, Xc), dF$Y))[1:3] }
set.seed(20261216)
obs <- ri_coef(dF$arm)
RI <- replicate(B_RI, ri_coef(perm_within(dF$arm, dF$strata)))
RES$ri_p <- rowMeans(abs(RI) >= abs(obs) - 1e-12)
cat(sprintf("ANCOVA: %s | joint p = %.2f | RI p = %s\n", paste(f3(coef(anc$m)[TT3]), collapse = ", "), JA["p"],
            paste(f2(RES$ri_p), collapse = ", ")))
keep_num("frame_diff_means", RES$diff_means); keep_num("frame_ri_p", RES$ri_p)
keep_num("frame_se_ancova_vs_diff_means", RES$se_ratio)

# ------------------------------------------------------------------------------
# Effect of frame a within thirds of motive z (Equation thirds), on the control
# group and frame a's group; outcome y; other motives interacted with the frame
# ------------------------------------------------------------------------------
fit_thirds <- function(a, z, y = "Y", d = dF, gvar = paste0("G_", z), others = setdiff(MOT_Z3, z),
                       covs = CTRL_F) {
  s <- d[d$arm %in% c("Control", sub("T_", "", a)), ]
  s$F <- s[[a]]; s$G2 <- as.integer(s[[gvar]] == 2); s$G3 <- as.integer(s[[gvar]] == 3)
  s$G1 <- as.integer(s[[gvar]] == 1)
  ix <- if (length(others)) paste0("F:", others) else character(0)
  f <- reformulate(c("G2", "G3", "F:G1", "F:G2", "F:G3", ix, covs), y)
  m <- lm(f, s); V <- vcovHC(m, "HC2")
  tn <- c("G1:F", "F:G2", "F:G3"); tn <- sapply(tn, function(x) if (x %in% names(coef(m))) x else
    paste(rev(strsplit(x, ":")[[1]]), collapse = ":"))
  e <- coef(m)[tn]; Vt <- V[tn, tn]
  gap <- e[3] - e[1]; sg <- sqrt(Vt[3, 3] + Vt[1, 1] - 2 * Vt[1, 3])
  n <- as.vector(table(factor(s[[gvar]], levels = 1:3)))
  data.frame(third = c("1", "2", "3", "gap"), est = c(e, gap), se = c(sqrt(diag(Vt)), sg), n = c(n, NA)) %>%
    mutate(p = 2 * pnorm(-abs(est / se)))
}
dF <- dF %>% mutate(Opp = 100 * (Y <= 2), Sup = 100 * (Y >= 4))
for (k in 1:5) dF[[paste0("A", k)]] <- 100 * (dF$Y == k)

PAIRS <- expand.grid(a = names(FR), z = MOT_Z3, stringsAsFactors = FALSE)
ALL9 <- lapply(seq_len(nrow(PAIRS)), function(i) {
  a <- PAIRS$a[i]; z <- PAIRS$z[i]
  list(a = a, z = z, score = fit_thirds(a, z),
       ans = lapply(setNames(paste0("A", 1:5), CATS), function(y) fit_thirds(a, z, y)),
       opp = fit_thirds(a, z, "Opp"), sup = fit_thirds(a, z, "Sup"))
})
names(ALL9) <- paste(PAIRS$a, PAIRS$z, sep = "|")
gap_p <- sapply(ALL9, function(x) x$score$p[4])
RES$holm9 <- p.adjust(gap_p, "holm")
matched <- paste(names(MATCH), MATCH, sep = "|")
RES$holm3 <- p.adjust(gap_p[matched], "holm")
RES$all9 <- ALL9
print(round(cbind(gap = sapply(ALL9, function(x) x$score$est[4]), p = gap_p, holm9 = RES$holm9), 3))

# Stable thirds of trade protection: same third in both waves (others: own group)
CUT_W1 <- thirds_cuts(dF$ProtMean_w1)
dF$G1_ProtMean_z <- third_of(dF$ProtMean_w1, CUT_W1)
dF$Gs_ProtMean_z <- ifelse(dF$G1_ProtMean_z == dF$G_ProtMean_z, dF$G_ProtMean_z, 4L)
fit_stable <- function(a, z = "ProtMean_z") {
  s <- dF[dF$arm %in% c("Control", sub("T_", "", a)), ]
  s$F <- s[[a]]; for (k in 1:4) s[[paste0("S", k)]] <- as.integer(s$Gs_ProtMean_z == k)
  f <- reformulate(c("S2", "S3", "S4", "F:S1", "F:S2", "F:S3", "F:S4", paste0("F:", setdiff(MOT_Z3, z)), CTRL_F), "Y")
  m <- lm(f, s); V <- vcovHC(m, "HC2"); b <- coef(m)
  t1 <- grep("^(F:S1|S1:F)$", names(b), value = TRUE); t3 <- grep("^(F:S3|S3:F)$", names(b), value = TRUE)
  e <- b[t3] - b[t1]; se <- sqrt(V[t3, t3] + V[t1, t1] - 2 * V[t1, t3])
  c(est = unname(e), se = unname(se), p = unname(2 * pnorm(-abs(e / se))))
}
STABLE <- sapply(names(FR), fit_stable)
p9_stable <- gap_p; for (a in names(FR)) p9_stable[paste(a, "ProtMean_z", sep = "|")] <- STABLE["p", a]
RES$holm9_stable <- p.adjust(p9_stable, "holm")
keep_num("holm9", RES$holm9); keep_num("holm3_matched", RES$holm3); keep_num("holm9_stable", RES$holm9_stable)

# ------------------------------------------------------------------------------
# Table F2: alternative codings of the moderator (protectionist frame)
# ------------------------------------------------------------------------------
a <- "T_Prot"; sP <- dF[dF$arm %in% c("Control", "Prot"), ]; sP$F <- sP$T_Prot
slope <- function(z, others = character(0), d = sP) {
  f <- reformulate(c("F", paste0("F:", c(z, others)), CTRL_F), "Y")
  m <- lm(f, d); V <- vcovHC(m, "HC2"); nm <- grep(sprintf("^(F:%s|%s:F)$", z, z), names(coef(m)), value = TRUE)
  c(est = unname(coef(m)[nm]), se = unname(sqrt(V[nm, nm])), p = unname(2 * pnorm(-abs(coef(m)[nm] / sqrt(V[nm, nm])))))
}
# (1) all frames x all motives, full sample
full_ix <- function(d) {
  ix <- as.vector(outer(TT3, MOT_Z3, paste, sep = ":"))
  m <- lm(reformulate(c(TT3, ix, CTRL_F), "Y"), d); V <- vcovHC(m, "HC2")
  sapply(c(ProtMean_z = "T_Prot:ProtMean_z", NormMean_z = "T_Prot:NormMean_z"), function(nm)
    c(est = unname(coef(m)[nm]), se = unname(sqrt(V[nm, nm])), p = unname(2 * pnorm(-abs(coef(m)[nm] / sqrt(V[nm, nm]))))))
}
R1 <- full_ix(dF)
R2 <- sapply(c("ProtMean_z", "NormMean_z"), slope)
# (3) median split, strata only
med <- function(z) {
  s <- sP; v <- s[[MOT_RAW[[z]]]]; s$H <- as.integer(v > median(dF[[MOT_RAW[[z]]]]))
  m <- lm(Y ~ F * H + strata, s); V <- vcovHC(m, "HC2")
  c(est = unname(coef(m)["F:H"]), se = unname(sqrt(V["F:H", "F:H"])), p = unname(2 * pnorm(-abs(coef(m)["F:H"] / sqrt(V["F:H", "F:H"])))))
}
R3 <- sapply(c("ProtMean_z", "NormMean_z"), med)
gp <- function(r) c(est = r$est[4], se = r$se[4], p = r$p[4])
R4 <- sapply(c("ProtMean_z", "NormMean_z"), function(z) gp(fit_thirds(a, z, others = character(0))))
R5 <- sapply(c("ProtMean_z", "NormMean_z"), function(z) gp(ALL9[[paste(a, z, sep = "|")]]$score))
# (6) binning estimator (Hainmueller et al., 2019): within each third the motive and
# its interaction with the frame; effect at the median of each third
binning <- function(z) {
  s <- sP; g <- s[[paste0("G_", z)]]; x <- s[[z]]
  md <- sapply(1:3, function(k) median(x[g == k]))       # medians in the estimation sample
  for (k in 1:3) { s[[paste0("B", k)]] <- as.integer(g == k); s[[paste0("X", k)]] <- (x - md[k]) * (g == k) }
  f <- reformulate(c("B2", "B3", "F:B1", "F:B2", "F:B3", "X1", "X2", "X3", "F:X1", "F:X2", "F:X3", CTRL_F), "Y")
  m <- lm(f, s); V <- vcovHC(m, "HC2"); b <- coef(m)
  t1 <- grep("^(F:B1|B1:F)$", names(b), value = TRUE); t3 <- grep("^(F:B3|B3:F)$", names(b), value = TRUE)
  e <- b[t3] - b[t1]; se <- sqrt(V[t3, t3] + V[t1, t1] - 2 * V[t1, t3])
  c(est = unname(e), se = unname(se), p = unname(2 * pnorm(-abs(e / se))))
}
R6 <- sapply(c("ProtMean_z", "NormMean_z"), binning)
# (7) thirds of the wave-1 score; wave-1 motives replace the wave-2 ones among the
# covariates; the frame is also interacted with the other wave-1 motive
dF$Ew1 <- dF$E1; dF$Pw1 <- dF$P1
CTRL_W1 <- c("strata", "Ew1", "Pw1", CTRL_T)
R7 <- gp(fit_thirds(a, "ProtMean_z", gvar = "G1_ProtMean_z", others = "Ew1", covs = CTRL_W1))
R8 <- STABLE[, "T_Prot"]
RES$robust_thirds <- list(R1 = R1, R2 = R2, R3 = R3, R4 = R4, R5 = R5, R6 = R6, R7 = R7, R8 = R8)

# Randomization inference on the two interactions of row (1), frames permuted within strata
# column order of IX: frame j x (Env, Prot, Norm) -> T_Prot x Prot is column 3 + 5, T_Prot x Norm 3 + 6
ri_ix <- function(arm) {
  Tm <- sapply(names(FR), function(a) as.integer(arm == sub("T_", "", a)))
  IX <- do.call(cbind, lapply(1:3, function(j) Tm[, j] * as.matrix(dF[MOT_Z3])))
  coef(lm.fit(cbind(Tm, IX, Xc), dF$Y))[c(3 + 5, 3 + 6)]
}
set.seed(20261217)
obs_ix <- ri_ix(dF$arm)
stopifnot(abs(obs_ix[1] - R1["est", "ProtMean_z"]) < 1e-8)
RIX <- replicate(B_RI, ri_ix(perm_within(dF$arm, dF$strata)))
RES$ri_ix_p <- rowMeans(abs(RIX) >= abs(obs_ix) - 1e-12)
keep_num("frame_ri_interactions_p", RES$ri_ix_p)

# Straight-liners redefined on the pre-treatment items only
alt <- ALL_W2[!ALL_W2$straight_pre, ]
alt$in_E <- in_ext(alt); alt <- alt[alt$in_E, ]
alt$Age_c <- alt$Age - AGE_MEAN
alt <- alt %>% mutate(strata = factor(CBAM_w1), Y = CBAM2_ord)
RES$alt_sl <- list(N = nrow(alt), R1 = full_ix(alt))
keep_num("frame_alt_straightliners", list(N = nrow(alt), est = RES$alt_sl$R1["est", ]))
cat(sprintf("Alternative straight-liners: N = %s, interactions %.3f and %.3f\n", fmt_n(nrow(alt)),
            RES$alt_sl$R1["est", 1], RES$alt_sl$R1["est", 2]))

# ==============================================================================
# Tables
# ==============================================================================
cl <- function(x, d = 3) list(e = fe(x["est"], x["p"], d), s = fs(x["se"], d))
rowr <- function(e, s) c(sprintf("%s \\\\", e), sprintf("%s \\\\", s))
rf <- function(x, i, d = 3) c(fe(x$est[i], x$p[i], d))

# --- Table 7 ------------------------------------------------------------------
pa <- RES$ancova$ct
body <- c("\\multicolumn{5}{@{}l}{\\textit{Panel A. Average effect of each frame on support (1--5 scale)}} \\\\[2pt]",
          " & \\makecell{Environ-\\\\mental} & \\makecell{Protec-\\\\tionist} & \\makecell{Coop./\\\\fairness} & \\makecell{Joint\\\\test} \\\\",
          "\\cmidrule(lr){2-4}\\cmidrule(lr){5-5}",
          sprintf("Effect relative to control & %s & $p=%s$ \\\\", paste(fe(pa[, 1], pa[, 4], 3), collapse = " & "), f2(RES$ancova$joint["p"])),
          sprintf(" & %s & \\\\", paste(fs(pa[, 2], 3), collapse = " & ")),
          "\\midrule",
          "\\multicolumn{5}{@{}l}{\\textit{Panel B. Effect of the frame in each third of the motive (1--5 scale)}} \\\\[2pt]",
          " & \\makecell{Lowest\\\\third} & \\makecell{Middle\\\\third} & \\makecell{Highest\\\\third} & \\makecell{Highest\\\\$-$ lowest} \\\\",
          "\\cmidrule(lr){2-4}\\cmidrule(lr){5-5}")
PB <- list(c("T_Env", "EnvMean_z", "Environmental frame $\\times$ environment$^{\\dagger}$"),
           c("T_Prot", "ProtMean_z", "Protectionist frame $\\times$ trade protection$^{\\dagger}$"),
           c("T_Prot", "NormMean_z", " Protectionist frame $\\times$ coop./fairness"),
           c("T_Prot", "EnvMean_z", "Protectionist frame $\\times$ environment"),
           c("T_Norm", "NormMean_z", "Coop./fairness frame $\\times$ coop./fairness$^{\\dagger}$"))
for (k in seq_along(PB)) {
  r <- ALL9[[paste(PB[[k]][1], PB[[k]][2], sep = "|")]]$score
  body <- c(body, sprintf("%s & %s \\\\", PB[[k]][3], paste(fe(r$est, r$p, 3), collapse = " & ")),
            sprintf(" & %s \\\\%s", paste(fs(r$se, 3), collapse = " & "), if (k < length(PB)) "[2pt]" else "[2pt]"))
}
body <- c(body, "\\midrule",
          "\\multicolumn{5}{@{}l}{\\textit{Panel C. Protectionist frame: effect on the share opposing and supporting CBAM (pp)}} \\\\[2pt]",
          " & \\makecell{Lowest\\\\third} & \\makecell{Middle\\\\third} & \\makecell{Highest\\\\third} & \\makecell{Highest\\\\$-$ lowest} \\\\",
          "\\cmidrule(lr){2-4}\\cmidrule(lr){5-5}")
for (z in c("ProtMean_z", "NormMean_z")) {
  x <- ALL9[[paste("T_Prot", z, sep = "|")]]
  body <- c(body, sprintf("\\multicolumn{5}{@{}l}{\\textit{By %s%s}} \\\\", MLAB[[z]], if (z == "ProtMean_z") "$^{\\dagger}$" else ""))
  for (o in c("opp", "sup")) {
    r <- x[[o]]
    body <- c(body, sprintf("\\quad %s & %s \\\\", c(opp = "Oppose or strongly oppose", sup = "Support or strongly support")[[o]],
                            paste(fe(r$est, r$p, 2), collapse = " & ")),
              sprintf(" & %s \\\\[2pt]", paste(fs(r$se, 2), collapse = " & ")))
  }
}
cl_txt <- sapply(MOT_Z3, cut_lab)
thirds_note <- sprintf("trade protection $\\leq %s$ / %s / $\\geq %s$; environment $\\leq %s$ / %s / $\\geq %s$; coop./fairness $\\leq %s$ / %s / $\\geq %s$",
                       cl_txt["low", "ProtMean_z"], cl_txt["mid", "ProtMean_z"], cl_txt["high", "ProtMean_z"],
                       cl_txt["low", "EnvMean_z"], cl_txt["mid", "EnvMean_z"], cl_txt["high", "EnvMean_z"],
                       cl_txt["low", "NormMean_z"], cl_txt["mid", "NormMean_z"], cl_txt["high", "NormMean_z"])
wtex(tex_table("tab:frame_effects", "Do the frames move CBAM support, and for whom?", "@{}l*{4}{c}@{}", body,
               c(sprintf("%s OLS; HC2 standard errors in parentheses. All effects are relative to the control wording.", NOTE_STARS),
                 sprintf("Panel~A: Equation~(\\ref{eq:ancova}), $N=%s$; the joint test is that the three effects are zero.", sub(",", "{,}", fmt_n(nrow(dF)))),
                 "Panels~B and~C: Equation~(\\ref{eq:thirds}), estimated on the control group and the frame's group; each estimate holds the two other motives constant.",
                 sprintf("Thirds of the motive score are as close to equal as possible without splitting tied scores (%s).", thirds_note),
                 "Panel~C: the outcome is 100 if the respondent opposes (supports) CBAM, strongly or not.",
                 "$^{\\dagger}$ Frame and motive match. All nine frame--motive pairs, answer by answer, are in Table~\\ref{tab:frame_groups_all}.") |>
                 paste(collapse = "\n"),
               pre = "\\setlength{\\tabcolsep}{4pt}"), "tab_frame_effects.tex")

# --- Table F2 -----------------------------------------------------------------
c2 <- function(x) list(e = fe(x[, "ProtMean_z"]["est"], x[, "ProtMean_z"]["p"], 3), s = fs(x[, "ProtMean_z"]["se"], 3),
                       e2 = fe(x[, "NormMean_z"]["est"], x[, "NormMean_z"]["p"], 3), s2 = fs(x[, "NormMean_z"]["se"], 3))
rowF <- function(lab, x, single = FALSE) {
  if (single) return(c(sprintf("%s & %s & -- \\\\", lab, fe(x["est"], x["p"], 3)), sprintf(" & %s & \\\\", fs(x["se"], 3))))
  y <- c2(x); c(sprintf("%s & %s & %s \\\\", lab, y$e, y$e2), sprintf(" & %s & %s \\\\", y$s, y$s2))
}
body <- c(" & Trade protection & \\makecell{Cooperation\\\\and fairness} \\\\", "\\midrule",
          "\\multicolumn{3}{@{}l}{\\textit{Per standard deviation of the motive}} \\\\[2pt]",
          rowF("\\quad (1) All frames $\\times$ all motives, full sample", R1),
          rowF("\\quad (2) One motive at a time", R2),
          "\\noalign{\\vskip 4pt}",
          "\\multicolumn{3}{@{}l}{\\textit{Highest $-$ lowest group, wave-2 motive}} \\\\[2pt]",
          rowF("\\quad (3) Median split, strata only", R3),
          rowF("\\quad (4) Thirds, one motive at a time", R4),
          rowF("\\quad (5) Thirds, other motives held constant (Table~\\ref{tab:frame_effects})", R5),
          rowF("\\quad (6) Binning estimator at the medians of the thirds", R6),
          "\\noalign{\\vskip 4pt}",
          "\\multicolumn{3}{@{}l}{\\textit{Highest $-$ lowest third, motive measured in both waves}} \\\\[2pt]",
          rowF("\\quad (7) Thirds of the wave-1 motive", R7, TRUE),
          rowF("\\quad (8) Same third in both waves", R8, TRUE))
wtex(tex_table("tab:thirds_robustness", "Protectionist frame: heterogeneity under alternative codings of the motive",
               "@{}l*{2}{>{\\centering\\arraybackslash}p{2.5cm}}@{}", body,
               paste0(NOTE_STARS, " Outcome: CBAM support (1--5); HC2 standard errors in parentheses. Rows (1)--(2): change in the effect of the protectionist frame per standard deviation of the motive; row~(1) interacts the three frames with the three motives on the full sample. Rows (3)--(8): effect of the frame in the highest group minus the lowest group. Rows (2)--(8) are estimated on the control group and the protectionist frame. All rows except (3) include the covariates of Equation~\\eqref{eq:ancova}; rows (5), (7) and (8) also interact the frame with the other motives. Row (6): within each third, the motive and its interaction with the frame are added and the effect is evaluated at the median of the third (Hainmueller et al., 2019). Row (7): thirds of the wave-1 score, measured a year before the experiment; the wave-1 motives replace the wave-2 ones among the covariates, and the frame is also interacted with the other wave-1 motive. Row (8): respondents in the same third of the motive in both waves; those who changed third stay in the regression as a separate group. Cooperation and fairness was not measured in wave~1.")),
     "tab_thirds_robustness.tex")

# --- Table F3 (longtable) -----------------------------------------------------
cellp <- function(r, i, d) sprintf("%s (%s)", fe(r$est[i], r$p[i], d), formatC(r$se[i], format = "f", digits = d))
lt <- c("\\begin{ThreePartTable}", "\\begin{TableNotes}[flushleft]", "\\scriptsize",
        sprintf("\\item \\textit{Notes:} %s Each block is Equation~(\\ref{eq:thirds}) estimated on the control group and the frame's group, with respondents split into thirds of the raw motive score (cut points closest to equal thirds that never split tied scores; $n$: lowest / middle / highest third, control and frame groups together). The frame is also interacted with the two other motive scores, so that each estimate holds the other motives constant. Cells are the effect of the frame relative to the control wording within each third, and the difference between the highest and the lowest third; HC2 standard errors in parentheses. Score: support on the 1--5 scale. Answers: share giving that answer, in percentage points. $^{\\dagger}$ Matched frame and motive. Holm-adjusted $p$-values of the highest $-$ lowest difference on the score, across the nine pairs: %s (protectionist frame $\\times$ trade protection), %s (protectionist frame $\\times$ cooperation and fairness), %s (cooperation frame $\\times$ cooperation and fairness) and %s for the six other pairs; across the three matched pairs, %s for the protectionist frame $\\times$ trade protection.",
                NOTE_STARS, f3(RES$holm9["T_Prot|ProtMean_z"]), f3(RES$holm9["T_Prot|NormMean_z"]),
                f3(RES$holm9["T_Norm|NormMean_z"]),
                if (length(unique(round(RES$holm9[!names(RES$holm9) %in% c("T_Prot|ProtMean_z", "T_Prot|NormMean_z", "T_Norm|NormMean_z")], 3))) == 1)
                  f3(RES$holm9[!names(RES$holm9) %in% c("T_Prot|ProtMean_z", "T_Prot|NormMean_z", "T_Norm|NormMean_z")][1]) else "various",
                f3(RES$holm3["T_Prot|ProtMean_z"])),
        "\\end{TableNotes}", "\\scriptsize", "\\setlength{\\tabcolsep}{4pt}",
        "\\begin{longtable}{@{}lcccc@{}}",
        "\\caption{Effects of each frame relative to the control, by third of each motive: all nine frame--motive pairs}\\label{tab:frame_groups_all} \\\\",
        "\\toprule", " & Lowest third & Middle third & Highest third & Highest $-$ lowest \\\\", "\\midrule", "\\endfirsthead",
        "\\multicolumn{5}{l}{\\textit{Table \\thetable, continued}} \\\\", "\\toprule",
        " & Lowest third & Middle third & Highest third & Highest $-$ lowest \\\\", "\\midrule", "\\endhead",
        "\\midrule", "\\multicolumn{5}{r}{\\footnotesize\\textit{continued}} \\\\", "\\endfoot",
        "\\bottomrule", "\\insertTableNotes", "\\endlastfoot")
ORDER9 <- list(c("T_Env", "EnvMean_z"), c("T_Env", "ProtMean_z"), c("T_Env", "NormMean_z"),
               c("T_Prot", "EnvMean_z"), c("T_Prot", "ProtMean_z"), c("T_Prot", "NormMean_z"),
               c("T_Norm", "EnvMean_z"), c("T_Norm", "ProtMean_z"), c("T_Norm", "NormMean_z"))
FRF <- c(T_Env = "Environmental frame", T_Prot = "Protectionist frame", T_Norm = "Coop./fairness frame")
for (k in seq_along(ORDER9)) {
  a <- ORDER9[[k]][1]; z <- ORDER9[[k]][2]; x <- ALL9[[paste(a, z, sep = "|")]]
  cl_ <- cl_txt[, z]; n <- x$score$n[1:3]
  if (k == 8) lt <- c(lt, "\\pagebreak")
  lt <- c(lt, sprintf("\\multicolumn{5}{@{}l}{\\textit{%s $\\times$ %s%s} (thirds $\\leq$%s / %s / $\\geq$%s; $n$ = %s)} \\\\*",
                      FRF[[a]], MLAB[[z]], if (MATCH[[a]] == z) "$^{\\dagger}$" else "", cl_["low"], cl_["mid"], cl_["high"],
                      paste(fmt_n(n), collapse = " / ")),
              sprintf("\\quad Score 1--5 & %s \\\\", paste(sapply(1:4, function(i) cellp(x$score, i, 3)), collapse = " & ")))
  for (j in 1:5) lt <- c(lt, sprintf("\\quad %s & %s \\\\", CATS[j], paste(sapply(1:4, function(i) cellp(x$ans[[j]], i, 2)), collapse = " & ")))
  if (k < 9) lt <- c(lt, "\\noalign{\\vskip 3pt}")
}
lt <- c(lt, "\\end{longtable}", "\\end{ThreePartTable}")
wtex(lt, "tab_frame_groups_all.tex")

save_res(RES, "04_framing")
cat("04 done in", format(Sys.time() - t0, digits = 3), "\n")
