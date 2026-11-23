# ==============================================================
# P05_tables.R — TOUTES LES TABLES DU PAPIER, FORMAT DU .tex
#
# Lit out/P01.rds ... out/P04.rds, P07, P08, P09 et écrit une table par fichier
# dans out/tables/, avec les labels du papier. Écrit aussi
# out/numbers.txt : les chiffres cités dans le texte.
# ==============================================================

if (!exists("fmt_n")) fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")
if (!exists("OUT_DIR")) OUT_DIR <- "../out"
suppressMessages(library(dplyr))
R1 <- readRDS(file.path(OUT_DIR, "P01.rds")); R2 <- readRDS(file.path(OUT_DIR, "P02.rds"))
R3 <- readRDS(file.path(OUT_DIR, "P03.rds")); R4 <- readRDS(file.path(OUT_DIR, "P04.rds"))
R8 <- readRDS(file.path(OUT_DIR, "P08.rds")); R9 <- readRDS(file.path(OUT_DIR, "P09.rds"))
TD <- file.path(OUT_DIR, "tables"); dir.create(TD, showWarnings = FALSE)
wt <- function(x, f) writeLines(x, file.path(TD, f))

st <- function(p) ifelse(is.na(p), "", ifelse(p < .01, "***", ifelse(p < .05, "**", ifelse(p < .1, "*", ""))))
fe <- function(x, p = NA, d = 2) ifelse(is.na(x), "", paste0(ifelse(round(x, d) < 0, "$-$", ""),
                                        formatC(abs(x), format = "f", digits = d), st(p)))
fs <- function(x, d = 2) ifelse(is.na(x), "", sprintf("(%s)", formatC(x, format = "f", digits = d)))
fb <- function(x, d = 2) ifelse(is.na(x), "", paste0("\\textbf{", fe(x, NA, d), "}"))
fp <- function(p) ifelse(p < 0.001, "$<$0.001", sprintf("%.3f", p))

LAB <- c(CBAM_w1 = "CBAM support, wave 1", Genre = "Female", Age_c = "Age", Education = "Education",
         Revenu = "Income", has_child = "Has child", EnvMean_z = "Environment",
         ProtMean_z = "Trade protection", NormMean_z = "Cooperation and fairness",
         GlobalMean_z = "Hostility to globalisation", AcqBroad_z = "Acquiescence",
         AcqPair_z = "Acquiescence", Acq_z = "Acquiescence",
         CostConcern = "Cost concern", CostExp = "Expected cost",
         T_Env = "Environmental frame", T_Prot = "Protectionist frame",
         T_Norm = "Cooperation/fairness frame")
CATH <- "\\makecell{Strongly\\\\oppose} & Oppose & Neutral & Support & \\makecell{Strongly\\\\support}"
SOC <- c("CBAM_w1", "Genre", "Age_c", "Education", "Revenu", "has_child")
MOT <- c("EnvMean_z", "ProtMean_z", "NormMean_z")
TT3 <- c("T_Env", "T_Prot", "T_Norm")
COSTS <- c("CostConcern", "CostExp")
BLOCKS <- list("Socioeconomic characteristics" = SOC, "Motivation for CBAM (1 SD)" = MOT,
               "Cost perceptions (1 point)" = COSTS, "Information frames" = TT3)
MODLAB <- c(M1 = "Model 1", M1w = "\\makecell{Model 1\\\\+ wave 1}", M2 = "Model 2",
            M3 = "Model 3", M4 = "Model 4")
NUM <- character(0); addn <- function(...) NUM <<- c(NUM, sprintf(...))

# --------------------------------------------------------------
# Table générique : AME sur P(soutien), plusieurs modèles
# --------------------------------------------------------------
ame_cols <- function(R, mods, use = "ame") lapply(setNames(mods, mods), function(k) R[[k]][[use]]$sup)
sup_table <- function(cols, fitR, mods, caption, label, note, width = "1.9cm", extra_rows = NULL) {
  nc <- length(mods)
  tx <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}",
          sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label), "\\small",
          sprintf("\\begin{tabular}{@{}l*{%d}{>{\\centering\\arraybackslash}p{%s}}@{}}", nc, width),
          "\\toprule", sprintf(" & %s \\\\", paste(MODLAB[mods], collapse = " & ")), "\\midrule")
  for (b in names(BLOCKS)) {
    vv <- BLOCKS[[b]][BLOCKS[[b]] %in% unlist(lapply(cols, function(x) x$terme))]
    if (!length(vv)) next
    tx <- c(tx, sprintf("\\multicolumn{%d}{l}{\\textit{%s}} \\\\[2pt]", nc + 1, b))
    for (v in vv) {
      cc <- sapply(cols, function(x) { r <- x[x$terme == v, ]
        if (!nrow(r)) c("", "") else c(fe(r$est, r$p), fs(r$se)) })
      tx <- c(tx, sprintf("\\quad %s & %s \\\\", LAB[[v]], paste(cc[1, ], collapse = " & ")),
              sprintf(" & %s \\\\", paste(cc[2, ], collapse = " & ")))
    }
  }
  c(tx, "\\midrule",
    sprintf("Employment status and prefecture & %s \\\\", paste(rep("Yes", nc), collapse = " & ")),
    extra_rows,
    sprintf("Observations & %s \\\\", paste(sapply(mods, function(k) fmt_n(fitR[[k]]$N)), collapse = " & ")),
    sprintf("McFadden pseudo-$R^{2}$ & %s \\\\", paste(sapply(mods, function(k) sprintf("%.3f", fitR[[k]]$mcf)), collapse = " & ")),
    sprintf("Parallel-lines test ($\\chi^{2}$) & %s \\\\", paste(sapply(mods, function(k)
      sprintf("%.0f%s", fitR[[k]]$par["LR"], st(fitR[[k]]$par["p"]))), collapse = " & ")),
    "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}[flushleft]", "\\footnotesize",
    paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. ", note),
    "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
}
NOTE_SUP <- paste0("Average marginal effects on the probability of supporting or strongly supporting CBAM, ",
                   "in percentage points; robust delta-method standard errors in parentheses. ")
NOTE_MODS <- paste0("Model~1 includes only the socio-demographic characteristics; Model~1 + wave~1 adds ",
                    "first-wave support. Motivations: effect of one SD; binary variables and frames: change ",
                    "from 0 to 1, frames relative to the control frame. The last row tests the partial against ",
                    "the standard ordered probit.")

# --- tab:ame_extended -------------------------------------------
E <- R1$E
wt(sup_table(ame_cols(E, c("M1", "M1w", "M2", "M4")), E, c("M1", "M1w", "M2", "M4"),
             "Why do people support CBAM? Average marginal effects, extended sample", "tab:ame_extended",
             paste0(NOTE_SUP, "Extended sample. ", NOTE_MODS)), "tab_ame_extended.tex")
gs <- function(R, k, v, use = "ame") { x <- R[[k]][[use]]$sup; x[x$terme == v, ] }
for (v in c(MOT, "Genre", "CBAM_w1", "Education", "Revenu", "has_child", "Age_c"))
  for (k in c("M1", "M1w", "M2", "M4")) { x <- gs(E, k, v); if (nrow(x)) addn("ext %s %s AME %.2f (se %.2f, p %.3f)", k, v, x$est, x$se, x$p) }
for (k in names(E)) addn("ext %s McFadden %.3f | parallel %.0f | N %d", k, E[[k]]$mcf, E[[k]]$par["LR"], E[[k]]$N)

# --- tab:cbam_main (restreint, delta) et tab:cbam_main_boot --------
MR <- R1$M; modsR <- c("M1", "M1w", "M2", "M3", "M4")
wt(sup_table(ame_cols(MR, modsR), MR, modsR,
             "Main models on the restricted sample. Average marginal effects on support or strong support",
             "tab:cbam_main",
             paste0(NOTE_SUP, "Restricted sample, so that the pseudo-$R^{2}$ of all models can be compared directly. ",
                    NOTE_MODS), width = "1.7cm"), "tab_cbam_main.tex")
rs <- unlist(lapply(modsR, function(k) { a <- MR[[k]]$ame$sup; b <- MR[[k]]$boot$sup
  b$se[match(a$terme, b$terme)] / a$se }))
same <- unlist(lapply(modsR, function(k) { a <- MR[[k]]$ame$sup; b <- MR[[k]]$boot$sup
  (a$p < .05) == (b$p[match(a$terme, b$terme)] < .05) }))
addn("boot/delta se ratio: %.2f-%.2f ; signif changes at 5%%: %d", min(rs), max(rs), sum(!same))
wt(sup_table(ame_cols(MR, modsR, "boot"), MR, modsR,
             "Robustness: average marginal effects with simulated standard errors", "tab:cbam_main_boot",
             paste0("Same models, sample and point estimates as Table~\\ref{tab:cbam_main}; standard errors from ",
                    MR$M2$nboot, " draws from the estimated asymptotic distribution of the parameters, with the robust variance, instead of the delta method."),
             width = "1.7cm"), "tab_cbam_main_boot.tex")
for (k in modsR) addn("res %s McFadden %.3f | parallel %.0f", k, MR[[k]]$mcf, MR[[k]]$par["LR"])
for (v in c(COSTS, MOT)) for (k in c("M2", "M3")) { x <- gs(MR, k, v); if (nrow(x)) addn("res %s %s AME %.2f (p %.3f)", k, v, x$est, x$p) }

# --- tab:socio_ame : M1 -> M1w -> M2 ----------------------------
SO <- c("Genre", "Age_c", "Education", "Revenu", "has_child")
cat_rows <- function(cat, vars, bold = FALSE) unlist(lapply(vars, function(v) {
  x <- cat[cat$terme == v, ]; x <- x[match(c("Strongly oppose", "Oppose", "Neutral", "Support", "Strongly support"), x$categorie), ]
  c(sprintf("\\quad %s & %s \\\\", LAB[[v]], paste(fe(x$est, x$p), collapse = " & ")),
    sprintf(" & %s \\\\", paste(fs(x$se), collapse = " & ")))
}))
diff_rows <- function(c1, c0, vars) unlist(lapply(vars, function(v) {
  a <- c1[c1$terme == v, ]; b <- c0[c0$terme == v, ]
  sprintf("\\quad %s & %s \\\\", LAB[[v]], paste(fb(a$est - b$est), collapse = " & "))
}))
CATS5 <- c("Strongly oppose", "Oppose", "Neutral", "Support", "Strongly support")
cat_of <- function(R, k) { x <- R[[k]]$ame$cat; x$categorie <- factor(x$categorie, CATS5); x[order(x$terme, x$categorie), ] }
tS <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}",
        "\\caption{Socio-demographic characteristics: average marginal effects on each response category, from Model~1 to Model~2}",
        "\\label{tab:socio_ame_full}", "\\small", "\\setlength{\\tabcolsep}{5pt}",
        "\\begin{tabular}{@{}l*{5}{>{\\centering\\arraybackslash}p{1.75cm}}@{}}", "\\toprule",
        sprintf(" & %s \\\\", CATH), "\\midrule",
        "\\multicolumn{6}{l}{\\textit{Panel A. Model 1: socio-demographic characteristics only}} \\\\[2pt]",
        cat_rows(cat_of(E, "M1"), SO), "\\noalign{\\vskip 5pt}",
        "\\multicolumn{6}{l}{\\textit{Panel B. Model 1 + wave-1 support}} \\\\[2pt]",
        cat_rows(cat_of(E, "M1w"), SO), "\\noalign{\\vskip 5pt}",
        "\\multicolumn{6}{l}{\\textit{Panel C. Model 2: wave-1 support and motivations held constant}} \\\\[2pt]",
        cat_rows(cat_of(E, "M2"), SO), "\\noalign{\\vskip 5pt}",
        "\\multicolumn{6}{l}{\\textit{Panel D. Change once motivations are added (C $-$ B)}} \\\\[2pt]",
        diff_rows(cat_of(E, "M2"), cat_of(E, "M1w"), SO), "\\midrule",
        "Employment status and prefecture & \\multicolumn{5}{c}{Yes} \\\\",
        sprintf("Observations & \\multicolumn{5}{c}{%s} \\\\", fmt_n(E$M2$N)),
        "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}[flushleft]", "\\footnotesize",
        paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. Changes in the probability of each ",
               "response, in percentage points; robust delta-method standard errors in parentheses. Extended sample. Binary ",
               "variables: change from 0 to 1; other variables: one-unit increase. Panels~B and~C differ only by the ",
               "three motivations, so Panel~D isolates the part of each characteristic's association that runs through them."),
        "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tS, "tab_socio_ame_full.tex")
for (k in c("M1", "M1w", "M2")) { x <- cat_of(E, k); for (v in SO) addn("socio %s %s cats: %s", k, v, paste(sprintf("%.2f", x$est[x$terme == v]), collapse = " / ")) }

# --- tab:socio_ame (texte) : Model 1 et part qui passe par les motifs (P08) ---
SHR <- sapply(R8$endow, function(e) 100 * e$sum[["est"]] / e$total_M1w[["est"]])
x <- cat_of(E, "M1")
tS2 <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}",
         "\\caption{Who supports CBAM? Socio-demographic characteristics and each response category}",
         "\\label{tab:socio_ame}", "\\small", "\\setlength{\\tabcolsep}{4pt}",
         "\\begin{tabular}{@{}l*{5}{>{\\centering\\arraybackslash}p{1.55cm}}>{\\centering\\arraybackslash}p{2.0cm}@{}}",
         "\\toprule", sprintf(" & %s & \\makecell{Share through\\\\motives (\\%%)} \\\\", CATH), "\\midrule",
         unlist(lapply(SO, function(v) { r <- x[x$terme == v, ]
           c(sprintf("\\quad %s & %s & %s \\\\", LAB[[v]], paste(fe(r$est, r$p), collapse = " & "),
                     if (v == "Age_c") "---" else sprintf("%.0f", SHR[[v]])),
             sprintf(" & %s & \\\\", paste(fs(r$se), collapse = " & "))) })),
         "\\midrule", "Employment status and prefecture & \\multicolumn{6}{c}{Yes} \\\\",
         sprintf("Observations & \\multicolumn{6}{c}{%s} \\\\", fmt_n(E$M1$N)), "\\bottomrule", "\\end{tabular}",
         "\\begin{tablenotes}[flushleft]", "\\footnotesize",
         paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. Model~1: probability of each response, in ",
                "percentage points; robust delta-method standard errors in parentheses. Binary variables: 0 to 1; others: one unit. ",
                "Last column: share of the effect on support or strong support (Model~1 + wave~1) accounted for by the ",
                "motivations, i.e.\\ the gap in each motive times the effect of that motive (Model~2), summed over the three ",
                "motives (Section~\\ref{sec:pathways}); age has no effect to decompose. Full results in Table~\\ref{tab:socio_ame_full}."),
         "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tS2, "tab_socio_ame.tex")
addn("share through motives (%%): %s", paste(sprintf("%s %.0f", names(SHR), SHR), collapse = ", "))

# --- tab:socio_pathways : écarts de motif par caractéristique (P08) ---
SPL <- c(Age_c = "Age (+10 years)", Education = "Education (+2 points)", Revenu = "Income (+2 brackets)")
tSP <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}", "\\caption{Age, education, income and the motives}",
         "\\label{tab:socio_pathways}", "\\small", "\\begin{tabular}{@{}l*{3}{>{\\centering\\arraybackslash}p{2.4cm}}@{}}",
         "\\toprule", " & Environment & \\makecell{Trade\\\\protection} & \\makecell{Cooperation\\\\and fairness} \\\\", "\\midrule",
         unlist(lapply(names(SPL), function(v) { g <- R8$endow[[v]]$gap
           c(sprintf("\\quad %s & %s \\\\", SPL[[v]], paste(fe(g$est, g$p, 3), collapse = " & ")),
             sprintf(" & %s \\\\", paste(fs(g$se, 3), collapse = " & "))) })),
         "\\midrule", "Controls as in Model~1 + wave~1 & \\multicolumn{3}{c}{Yes} \\\\",
         sprintf("Observations & \\multicolumn{3}{c}{%s} \\\\", fmt_n(E$M2$N)), "\\bottomrule", "\\end{tabular}",
         "\\begin{tablenotes}[flushleft]", "\\footnotesize",
         paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. OLS with the controls of Model~1 + wave~1; ",
                "change in each motive, in SD; HC2 standard errors in parentheses. The steps in education and income are about one SD."),
         "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tSP, "tab_socio_pathways.tex")

# --- tab:clustered : erreurs-types robustes et en grappes (P09) ---
S9 <- R9$sup; VCOL <- c("Model", "HC", "Prefecture", "Municipality", "Industry", "Occupation")
GN <- R9$icc["G", ]
CROWS <- list("Socioeconomic characteristics (Model~2)" = list("M2", c("CBAM_w1", SO)),
              "Motivation for CBAM, 1 SD (Model~2)" = list("M2", MOT),
              "Cost perceptions, 1 point (Model~3, restricted sample)" = list("M3", COSTS),
              "Information frames (Model~4)" = list("M4", TT3))
tCl <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}",
         "\\caption{Robust and clustered standard errors: average marginal effects on support or strong support}",
         "\\label{tab:clustered}", "\\small", "\\setlength{\\tabcolsep}{3.5pt}", "\\begin{tabular}{@{}l*{7}{c}@{}}", "\\toprule",
         " & & \\multicolumn{6}{c}{Standard error} \\\\", "\\cmidrule(lr){3-8}",
         sprintf(" & AME & \\makecell{Model-\\\\based} & Robust & %s \\\\", paste(sprintf("\\makecell{%s\\\\(%s)}", VCOL[3:6], fmt_n(GN[VCOL[3:6]])), collapse = " & ")),
         "\\midrule")
for (h in names(CROWS)) {
  tCl <- c(tCl, sprintf("\\multicolumn{8}{l}{\\textit{%s}} \\\\[2pt]", h))
  for (v in CROWS[[h]][[2]]) { x <- S9[S9$model == CROWS[[h]][[1]] & S9$term == v, ]; x <- x[match(VCOL, x$V), ]
    tCl <- c(tCl, sprintf("\\quad %s & %s & %s \\\\", LAB[[v]], fe(x$est[1]),
                          paste(sprintf("%s%s", formatC(x$se, format = "f", digits = 2), st(x$p)), collapse = " & "))) }
}
tCl <- c(tCl, "\\midrule", sprintf("Observations & \\multicolumn{7}{c}{%s (Models~2 and 4); %s (Model~3)} \\\\", fmt_n(E$M2$N), fmt_n(MR$M3$N)),
         "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}[flushleft]", "\\footnotesize",
         paste0("\\item \\textit{Notes:} Average marginal effects on the probability of supporting or strongly supporting CBAM, ",
                "in percentage points, and their standard errors under six estimates of the variance; stars give the significance ",
                "implied by each standard error (*** $p<0.01$, ** $p<0.05$, * $p<0.1$). Model-based: inverse of the information matrix. ",
                "Robust: sandwich estimator built from the individual scores (White, 1982), used in all other tables. Other columns: ",
                "cluster-robust sandwich, number of clusters in parentheses; municipalities are those reported by respondents ",
                "within their prefecture, industry and occupation those of the respondent's main job, with respondents without ",
                "a job forming one group. All variances enter the same delta method. Employment status and prefecture fixed ",
                "effects are included throughout."),
         "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tCl, "tab_clustered.tex")
addn("ICC of support: %s", paste(sprintf("%s %.4f", colnames(R9$icc), R9$icc["icc", ]), collapse = ", "))

# --- tab:shapley avec progression (échantillon élargi seulement) ---
sh <- R1$shap; pg <- R1$prog
cell_sh <- function(s, m, v) sprintf("%.0f", sh[[s]][[m]]$part[sh[[s]][[m]]$terme == v])
cols2 <- list(c("E", "ols"), c("E", "ppo"))
r2 <- function(f) paste(sapply(cols2, function(cm) f(cm[1], cm[2])), collapse = " & ")
tSh <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}",
         "\\caption{Where does the explanatory power come from? Fit by model and Shapley decomposition of the motivations}",
         "\\label{tab:shapley}", "\\small",
         "\\begin{tabular}{@{}l*{2}{>{\\centering\\arraybackslash}p{2.2cm}}@{}}", "\\toprule",
         " & OLS & \\makecell{Ordered\\\\probit} \\\\", "\\midrule",
         "\\multicolumn{3}{l}{\\textit{Panel A. Fit ($R^{2}$ for OLS, McFadden pseudo-$R^{2}$ for the ordered probit)}} \\\\[2pt]",
         sprintf("\\quad Socio-demographics only (Model 1) & %s \\\\", r2(function(s, m) sprintf("%.3f", pg[[s]][m, "socio"]))),
         sprintf("\\quad + wave-1 support (Model 1 + wave 1) & %s \\\\", r2(function(s, m) sprintf("%.3f", pg[[s]][m, "socio_w1"]))),
         sprintf("\\quad + motivations (Model 2) & %s \\\\", r2(function(s, m) sprintf("%.3f", pg[[s]][m, "full"]))),
         sprintf("\\quad Socio-demographics + motivations, no wave-1 support & %s \\\\", r2(function(s, m) sprintf("%.3f", pg[[s]][m, "socio_mot"]))),
         "\\noalign{\\vskip 4pt}",
         "\\multicolumn{3}{l}{\\textit{Panel B. Share of the gain from the motivations (\\%), Shapley decomposition}} \\\\[2pt]")
for (v in MOT) tSh <- c(tSh, sprintf("\\quad %s & %s \\\\", LAB[[v]], r2(function(s, m) cell_sh(s, m, v))))
tSh <- c(tSh, "\\midrule",
         sprintf("Observations & \\multicolumn{2}{c}{%s} \\\\", fmt_n(E$M2$N)),
         "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}[flushleft]", "\\footnotesize",
         paste0("\\item \\textit{Notes:} Extended sample. All specifications include employment status and prefecture. ",
                "Panel~B: Shapley decomposition (average gain in fit across all orders of entry); shares sum to 100 within ",
                "each column. The restricted sample gives similar results."),
         "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tSh, "tab_shapley.tex")
for (s in c("E", "M")) for (m in c("ols", "ppo")) addn("prog %s %s: socio %.3f | +w1 %.3f | full %.3f | socio+mot %.3f | shapley env/prot/norm %s",
  s, m, pg[[s]][m, "socio"], pg[[s]][m, "socio_w1"], pg[[s]][m, "full"], pg[[s]][m, "socio_mot"],
  paste(sprintf("%.1f", sh[[s]][[m]]$part), collapse = "/"))

# --- tab:cbam_ame_cat, tab:cost_ame_cat --------------------------
cat_table <- function(cat, vars, caption, label, footer, N, note) c(
  "\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}", sprintf("\\caption{%s}", caption),
  sprintf("\\label{%s}", label), "\\setlength{\\tabcolsep}{5pt}",
  "\\begin{tabular}{@{}l*{5}{>{\\centering\\arraybackslash}p{1.75cm}}@{}}", "\\toprule",
  sprintf(" & %s \\\\", CATH), "\\midrule", cat_rows(cat, vars), "\\midrule",
  sprintf("%s & \\multicolumn{5}{c}{Yes} \\\\", footer),
  "Employment status and prefecture & \\multicolumn{5}{c}{Yes} \\\\",
  sprintf("Observations & \\multicolumn{5}{c}{%s} \\\\", fmt_n(N)),
  "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}[flushleft]", "\\footnotesize",
  paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. ", note),
  "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(cat_table(cat_of(E, "M2"), MOT, "Where do respondents move? Average marginal effects of the motivations on each response category",
             "tab:cbam_ame_cat", "Wave-1 support, socio-demographics", E$M2$N,
             paste0("Changes in the probability of each response, in percentage points, for a one-SD increase in each ",
                    "motivation; robust delta-method standard errors in parentheses. Model~2, extended sample.")), "tab_cbam_ame_cat.tex")
x <- cat_of(E, "M2"); for (v in MOT) addn("M2 cats %s: %s", v, paste(sprintf("%.2f", x$est[x$terme == v]), collapse = " / "))
wt(cat_table(cat_of(MR, "M3"), COSTS, "Where do respondents move? Average marginal effects of cost perceptions on each response category",
             "tab:cost_ame_cat", "Motivations and socio-demographics", MR$M3$N,
             paste0("Changes in the probability of each response, in percentage points, for a one-point increase; ",
                    "robust delta-method standard errors in parentheses. Model~3, restricted sample.")), "tab_cost_ame_cat.tex")
x <- cat_of(MR, "M3"); for (v in COSTS) addn("M3 cats %s: %s", v, paste(sprintf("%.2f", x$est[x$terme == v]), collapse = " / "))

# --- tab:frame_motive_cat : Panel A (Model 4, P03), Panel B (Model 5, sandwich, P09) ---
A <- R3$A$cat; A$categorie <- factor(A$categorie, CATS5); PB <- R9$panelB
MATCH <- c(T_Env = "EnvMean_z", T_Prot = "ProtMean_z", T_Norm = "NormMean_z")
MOTH <- c(EnvMean_z = "environment", ProtMean_z = "trade protection", NormMean_z = "cooperation and fairness")
rowB <- function(x, lab) c(sprintf("%s & %s & \\\\", lab, paste(fe(x$est, x$p_hc), collapse = " & ")),
                           sprintf(" & %s & \\\\", paste(fs(x$se_hc), collapse = " & ")))
tF <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}",
        "\\caption{Framing effects: average effects and effects by pre-existing motive}",
        "\\label{tab:frame_ame}\\label{tab:frame_motive_cat}", "\\small", "\\renewcommand{\\arraystretch}{0.85}",
        "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{@{}l*{5}{>{\\centering\\arraybackslash}p{1.45cm}}c@{}}",
        "\\toprule", sprintf(" & %s & \\makecell{Joint\\\\ $\\chi^{2}(4)$} \\\\", CATH), "\\midrule",
        "\\multicolumn{7}{l}{\\textbf{Panel A. Average effect of each frame (Model~4)}} \\\\[2pt]")
for (a in TT3) { x <- A[A$terme == a, ]; x <- x[order(x$categorie), ]
  tF <- c(tF, sprintf("\\quad %s & %s & %.2f%s \\\\", LAB[[a]], paste(fe(x$est, x$p), collapse = " & "),
                      R3$A_joint["W", a], st(R3$A_joint["p", a])),
          sprintf(" & %s & \\\\", paste(fs(x$se), collapse = " & "))) }
tF <- c(tF, "\\noalign{\\vskip 6pt}", "\\multicolumn{7}{l}{\\textbf{Panel B. Effect of one SD of each motive, by frame (Model~5)}} \\\\[2pt]")
for (m in MOT) {
  tF <- c(tF, sprintf("\\multicolumn{7}{l}{\\textit{Pre-existing %s motive (+1 SD)}} \\\\[2pt]", MOTH[[m]]),
          rowB(PB[PB$m == m & PB$a == "ctrl", ], "\\quad Control frame"), "\\noalign{\\vskip 2pt}",
          "\\multicolumn{7}{l}{\\quad \\emph{Difference from the control frame}} \\\\[1pt]")
  for (a in TT3) tF <- c(tF, rowB(PB[PB$m == m & PB$a == a, ],
                                  sprintf("\\qquad %s%s", LAB[[a]], if (MATCH[[a]] == m) "$^{\\dagger}$" else "")))
  if (m != tail(MOT, 1)) tF <- c(tF, "\\noalign{\\vskip 5pt}")
}
tF <- c(tF, "\\midrule", "Motivations and socio-demographics & \\multicolumn{6}{c}{Yes} \\\\",
        "Employment status and prefecture & \\multicolumn{6}{c}{Yes} \\\\",
        sprintf("Observations & \\multicolumn{6}{c}{%s} \\\\", fmt_n(R9$m5_N)), "\\bottomrule", "\\end{tabular}",
        "\\begin{tablenotes}[flushleft]", "\\footnotesize",
        paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. Probability of each response relative to ",
               "the control frame, in percentage points; robust (sandwich) delta-method standard errors (Section~\\ref{sec:robust_se}). ",
               "Panel~A: Model~4; last column: robust Wald test that the five effects are jointly zero. Panel~B: Model~5. ",
               "$^{\\dagger}$ matched frame. Table~\\ref{tab:frame_mht} corrects Panel~B for ",
               "multiple testing."),
        "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tF, "tab_frame_motive_cat.tex")
for (a in TT3) addn("frame A %s joint chi2 %.2f p %.3f ; cats %s", a, R3$A_joint["W", a], R3$A_joint["p", a],
                    paste(sprintf("%.2f%s", A$est[A$terme == a], st(A$p[A$terme == a])), collapse = " / "))
for (i in which(PB$p_hc < .1)) addn("frame B %s %s %s %.2f (p %.3f)", PB$m[i], PB$a[i], CATS5[PB$k[i]], PB$est[i], PB$p_hc[i])
r5 <- PB$se_hc / PB$se_model
addn("M5 se robust/model: max %.2f median %.2f", max(r5), median(r5))

# --- tab:frame_mht (annexe, sandwich, P09) ------------------------
SH <- c(EnvMean_z = "Environment", ProtMean_z = "Trade protection", NormMean_z = "Coop.\\ and fairness",
        T_Env = "Environmental", T_Prot = "Protectionist", T_Norm = "Coop./fairness")
dag <- function(a, m) ifelse(MATCH[a] == m, "$^{\\dagger}$", "")
mh <- R9$cells %>% arrange(match(m, MOT), match(a, TT3), k)
J9 <- R9$joint9 %>% arrange(match(m, MOT), match(a, TT3))
HD <- paste0("Motive (+1 SD) & Frame & Category & \\makecell{Effect\\\\(pp)} & \\makecell{Unadj.\\\\$p$} & ",
             "Holm & \\makecell{Benjamini-\\\\Hochberg} & \\makecell{Romano-\\\\Wolf} \\\\")
tM <- c("\\begin{ThreePartTable}", "\\begin{TableNotes}[flushleft]", "\\footnotesize",
        paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. Unadjusted significance, robust (sandwich) ",
               "standard errors. Each effect: difference from the control frame in the effect of one SD of the motive, in ",
               "percentage points. Holm and Romano--Wolf (500 draws from the asymptotic distribution of the estimates) control ",
               "the family-wise error rate, Benjamini--Hochberg the false discovery rate. Panel~B: joint test of the five ",
               "categories. $^{\\dagger}$ matched frame."),
        "\\end{TableNotes}", "\\footnotesize", "\\setlength{\\tabcolsep}{3pt}", "\\begin{longtable}{@{}lll*{5}{c}@{}}",
        "\\caption{Frame-by-motive effects after correcting for multiple testing}", "\\label{tab:frame_mht} \\\\",
        "\\toprule", HD, "\\midrule", "\\endfirsthead", "\\multicolumn{8}{l}{\\textit{Table \\thetable, continued}} \\\\",
        "\\toprule", HD, "\\midrule", "\\endhead", "\\midrule", "\\multicolumn{8}{r}{\\footnotesize \\textit{continued}} \\\\",
        "\\endfoot", "\\bottomrule", "\\insertTableNotes", "\\endlastfoot",
        sprintf("\\multicolumn{8}{l}{\\textit{Panel A. All %d cells (one family)}} \\\\*[2pt]", nrow(mh)),
        sprintf("%s & %s%s & %s & %s & %s & %s & %s & %s \\\\", SH[mh$m], SH[mh$a], dag(mh$a, mh$m), CATS5[mh$k],
                fe(mh$est, mh$p_hc), fp(mh$p_hc), fp(mh$p_holm), fp(mh$p_bh), fp(mh$p_rw)),
        "\\midrule", "\\multicolumn{8}{l}{\\textit{Panel B. Joint test of the five categories, per cell (one family of nine)}} \\\\*[2pt]",
        " & & & $\\chi^{2}(4)$ & \\makecell{Unadj.\\\\$p$} & Holm & \\makecell{Benjamini-\\\\Hochberg} & \\\\",
        sprintf("%s & %s%s & & %.2f & %s & %s & %s & \\\\", SH[J9$m], SH[J9$a], dag(J9$a, J9$m), J9$W_hc,
                fp(J9$p_hc), fp(J9$holm_hc), fp(J9$bh_hc)),
        "\\end{longtable}", "\\end{ThreePartTable}")
wt(tM, "tab_frame_mht.tex")
addn("MHT min p_rw %.3f | min p_bh %.3f | min p_holm %.3f", min(mh$p_rw), min(mh$p_bh), min(mh$p_holm))
for (i in seq_len(nrow(J9))) addn("joint9 %s %s W %.2f p %.3f holm %.3f bh %.3f | info. matrix holm %.3f", J9$m[i], J9$a[i],
                                  J9$W_hc[i], J9$p_hc[i], J9$holm_hc[i], J9$bh_hc[i], J9$holm_model[i])
BJ <- R9$boot_joint
for (i in seq_len(nrow(BJ))) addn("boot joint9 (%d draws) %s %s p %.3f holm %.3f bh %.3f", R9$boot_n, BJ$m[i], BJ$a[i],
                                  BJ$p[i], BJ$p_holm[i], BJ$p_bh[i])

# --- tab:gender_contribution : écarts de motif (P02), effets par genre (P09, sandwich) ---
GC <- R2$gender_contrib; GR <- R9$gender_rows; GT <- R9$gender_test
tG <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}",
        "\\caption{Gender and CBAM support: gap in motives and effect of each motive by gender}",
        "\\label{tab:gender_contribution}\\label{tab:gender_slopes}", "\\small", "\\renewcommand{\\arraystretch}{0.85}",
        "\\setlength{\\tabcolsep}{3pt}", "\\begin{tabular}{@{}l*{5}{>{\\centering\\arraybackslash}p{1.6cm}}@{}}", "\\toprule",
        "\\multicolumn{6}{l}{\\textit{Panel A. Gap in each motive, women $-$ men (SD)}} \\\\[2pt]",
        " & \\makecell{Environ-\\\\ment} & \\makecell{Trade\\\\protection} & \\makecell{Coop.\\ and\\\\fairness} & & \\\\",
        "\\cmidrule(lr){2-4}",
        sprintf("\\quad Women $-$ Men & %s & & \\\\", paste(fe(GC$a[MOT, "est"], GC$a[MOT, "p"], 3), collapse = " & ")),
        sprintf(" & %s & & \\\\", paste(fs(GC$a[MOT, "se"], 3), collapse = " & ")), "\\noalign{\\vskip 6pt}",
        "\\multicolumn{6}{l}{\\textit{Panel B. Effect of one SD of each motive on each response, by gender (pp)}} \\\\[2pt]",
        sprintf(" & %s \\\\", CATH), "\\cmidrule(lr){2-6}")
LABR <- c(Men = "Men", Women = "Women", Difference = "Difference (women $-$ men)")
for (z in MOT) {
  tG <- c(tG, sprintf("\\multicolumn{6}{l}{\\textit{%s}} \\\\[2pt]", LAB[[z]]))
  for (r in names(LABR)) { x <- GR[GR$m == z & GR$row == r, ]
    tG <- c(tG, sprintf("\\quad %s & %s \\\\", LABR[[r]], paste(fe(x$est, x$p_hc), collapse = " & ")),
            sprintf(" & %s \\\\", paste(fs(x$se_hc), collapse = " & "))) }
  if (z != tail(MOT, 1)) tG <- c(tG, "\\noalign{\\vskip 4pt}")
}
tG <- c(tG, "\\midrule",
        sprintf("Joint test of the interactions ($\\chi^2(%d)$) & \\multicolumn{5}{c}{%.2f ($p = %.3f$)} \\\\", GT[["df"]], GT[["W"]], GT[["p_W"]]),
        sprintf("Observations & \\multicolumn{5}{c}{%s} \\\\", fmt_n(E$M2$N)), "\\bottomrule", "\\end{tabular}",
        "\\begin{tablenotes}[flushleft]", "\\footnotesize",
        sprintf(paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. Panel~A: OLS with the controls of Model~1 ",
                       "+ wave~1, HC2 standard errors. Panel~B: Model~2 with gender $\\times$ motive interactions, robust (sandwich) ",
                       "delta-method standard errors (Section~\\ref{sec:robust_se}); the joint test is a ",
                       "robust Wald test of the twelve gender $\\times$ motive coefficients (a likelihood-ratio test, which ",
                       "assumes the model exactly right, gives %.2f, $p = %.3f$)."), GT[["LR"]], GT[["p_LR"]]),
        "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tG, "tab_gender_contribution.tex")
gt <- R2$gender_total
addn("gender total M1w cats %s | support %.2f", paste(sprintf("%.2f", gt$M1w$est), collapse = "/"), sum(gt$M1w$est[4:5]))
addn("gender total M2 cats %s | support %.2f", paste(sprintf("%.2f", gt$M2$est), collapse = "/"), sum(gt$M2$est[4:5]))
for (z in MOT) addn("gender gap %s %.3f ; contrib %s ; support %.2f", z, GC$a[z, "est"], paste(sprintf("%.2f", GC$cc[[z]]$est), collapse = "/"), sum(GC$cc[[z]]$est[4:5]))
addn("gender sum contrib %s ; support %.2f", paste(sprintf("%.2f", GC$sum$est), collapse = "/"), sum(GC$sum$est[4:5]))
addn("gender interactions: robust Wald %.2f p %.3f | LR %.2f p %.4f", GT[["W"]], GT[["p_W"]], GT[["LR"]], GT[["p_LR"]])

# --- tab:parenthood_contribution ---------------------------------
# Lignes « écart de motif x effet du motif » (utilisées par tab:parenthood_contribution)
ab_rows <- function(res, mots, lab = LAB) {
  out <- character(0)
  for (z in mots) { x <- res$cc[[z]]; a <- res$a[z, ]
    out <- c(out, sprintf("\\quad %s & %s & %s \\\\", lab[[z]], fe(a$est, a$p, 3), paste(fe(x$est, x$p), collapse = " & ")),
             sprintf(" & %s & %s \\\\", fs(a$se, 3), paste(fs(x$se), collapse = " & "))) }
  x <- res$sum
  c(out, "\\cmidrule(lr){3-7}", sprintf("\\quad Sum of contributions & & %s \\\\", paste(fe(x$est, x$p), collapse = " & ")),
    sprintf(" & & %s \\\\", paste(fs(x$se), collapse = " & ")))
}
PC <- R2$parent_contrib; PB <- R2$parent_by_gender
tP <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}",
        "\\caption{Parents and non-parents: contribution of each motive}", "\\label{tab:parenthood_contribution}",
        "\\small", "\\setlength{\\tabcolsep}{3pt}",
        "\\begin{tabular}{@{}l>{\\centering\\arraybackslash}p{1.7cm}*{5}{>{\\centering\\arraybackslash}p{1.35cm}}@{}}",
        "\\toprule", " & \\makecell{Gap in\\\\motive (SD)} & \\multicolumn{5}{c}{Contribution to parents $-$ non-parents, in pp} \\\\",
        "\\cmidrule(lr){3-7}", sprintf(" & & %s \\\\", CATH), "\\midrule",
        "\\multicolumn{7}{l}{\\textit{Panel A. Parents $-$ non-parents}} \\\\[2pt]", ab_rows(PC, MOT), "\\noalign{\\vskip 5pt}",
        "\\multicolumn{7}{l}{\\textit{Panel B. Fathers $-$ childless men}} \\\\[2pt]", ab_rows(PB$men, MOT), "\\noalign{\\vskip 5pt}",
        "\\multicolumn{7}{l}{\\textit{Panel C. Mothers $-$ childless women}} \\\\[2pt]", ab_rows(PB$women, MOT), "\\midrule",
        sprintf("Observations & \\multicolumn{6}{c}{%s} \\\\", fmt_n(E$M2$N)), "\\bottomrule", "\\end{tabular}",
        "\\begin{tablenotes}[flushleft]", "\\footnotesize",
        paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. Extended sample. First column: gap between ",
               "parents and non-parents in each motive (OLS, controls of Model~1 + wave~1). Other columns: this gap times ",
               "the effect of one SD of the motive on each response (Model~2), in percentage points. Panels~B and~C add a ",
               "parenthood $\\times$ gender interaction. Robust delta-method standard errors in parentheses."),
        "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tP, "tab_parenthood_contribution.tex")
pt <- R2$parent_total
addn("parent total M1w cats %s | support %.2f", paste(sprintf("%.2f", pt$M1w$est), collapse = "/"), sum(pt$M1w$est[4:5]))
for (nm in c("all", "men", "women")) { res <- if (nm == "all") PC else PB[[nm]]
  for (z in MOT) addn("parent %s gap %s %.3f (p %.3f) contrib %s", nm, z, res$a[z, "est"], res$a[z, "p"], paste(sprintf("%.2f%s", res$cc[[z]]$est, st(res$cc[[z]]$p)), collapse = "/"))
  addn("parent %s sum %s ; support %.2f", nm, paste(sprintf("%.2f%s", res$sum$est, st(res$sum$p)), collapse = "/"), sum(res$sum$est[4:5])) }

# --- tab:child_stage_ame, tab:child_stage_motives ----------------
STG <- c(S02 = "Youngest child 0--2", S35 = "Youngest child 3--5", S611 = "Youngest child 6--11", S12 = "Youngest child 12+")
sg <- R2$stage; nS <- R2$stage_n
row2 <- function(v, lab) { cc <- sapply(c("M1", "M2"), function(k) { x <- sg[[k]]$sup[sg[[k]]$sup$terme == v, ]
  if (!nrow(x)) c("", "") else c(fe(x$est, x$p), fs(x$se)) })
  c(sprintf("\\quad %s & %s \\\\", lab, paste(cc[1, ], collapse = " & ")), sprintf(" & %s \\\\", paste(cc[2, ], collapse = " & "))) }
tC <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}",
        "\\caption{Parenthood by age of the youngest child: average marginal effects on support or strong support}",
        "\\label{tab:child_stage_ame}", "\\small", "\\begin{tabular}{@{}l*{2}{>{\\centering\\arraybackslash}p{1.9cm}}@{}}",
        "\\toprule", " & Model 1 & Model 2 \\\\", "\\midrule", "\\multicolumn{3}{l}{\\textit{Socioeconomic characteristics}} \\\\[2pt]")
for (v in c("CBAM_w1", "Genre", "Age_c", "Education", "Revenu")) tC <- c(tC, row2(v, LAB[[v]]))
tC <- c(tC, "\\multicolumn{3}{l}{\\textit{Age of the youngest child (vs.\\ no child)}} \\\\[2pt]")
for (s in names(STG)) tC <- c(tC, row2(s, sprintf("%s ($n=%s$)", STG[[s]], fmt_n(nS[[s]]))))
tC <- c(tC, "\\multicolumn{3}{l}{\\textit{Motivation for CBAM (1 SD)}} \\\\[2pt]")
for (v in MOT) tC <- c(tC, row2(v, LAB[[v]]))
tC <- c(tC, "\\midrule", sprintf("Equality across child ages ($p$) & %.3f & %.3f \\\\", sg$M1$p_eq, sg$M2$p_eq),
        "Employment status and prefecture & Yes & Yes \\\\",
        sprintf("Reference: no child ($n=%s$) & & \\\\", fmt_n(E$M2$N - sum(nS))),
        sprintf("Observations & %s & %s \\\\", fmt_n(sg$M1$N), fmt_n(sg$M2$N)),
        sprintf("McFadden pseudo-$R^{2}$ & %.3f & %.3f \\\\", sg$M1$mcf, sg$M2$mcf),
        sprintf("Parallel-lines test ($\\chi^{2}$) & %.0f%s & %.0f%s \\\\", sg$M1$par["LR"], st(sg$M1$par["p"]), sg$M2$par["LR"], st(sg$M2$par["p"])),
        "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}[flushleft]", "\\footnotesize",
        paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. Average marginal effects on the probability ",
               "of supporting or strongly supporting CBAM, in percentage points, relative to respondents without children; ",
               "robust delta-method standard errors in parentheses. Extended sample. The equality row tests that the four age ",
               "ranges have the same effect (Wald, 3 degrees of freedom)."),
        "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tC, "tab_child_stage_ame.tex")
smo <- R2$stage_mot
tCM <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}", "\\caption{Parenthood by age of the youngest child: motivations}",
         "\\label{tab:child_stage_motives}", "\\begin{tabular}{@{}l*{3}{>{\\centering\\arraybackslash}p{2.5cm}}@{}}", "\\toprule",
         " & Environment & \\makecell{Trade\\\\protection} & \\makecell{Cooperation\\\\and fairness} \\\\", "\\midrule")
for (s in names(STG)) tCM <- c(tCM, sprintf("\\quad %s ($n=%s$) & %s \\\\", STG[[s]], fmt_n(nS[[s]]),
  paste(sapply(MOT, function(z) fe(smo[[z]]$ct[s, 1], smo[[z]]$ct[s, 4], 3)), collapse = " & ")),
  sprintf(" & %s \\\\", paste(sapply(MOT, function(z) fs(smo[[z]]$ct[s, 2], 3)), collapse = " & ")))
tCM <- c(tCM, "\\midrule", sprintf("Equality across child ages ($p$) & %s \\\\", paste(sapply(MOT, function(z) sprintf("%.3f", smo[[z]]$p_eq)), collapse = " & ")),
         "Controls of Model~1 & \\multicolumn{3}{c}{Yes} \\\\", sprintf("Reference: no child & \\multicolumn{3}{c}{$n=%s$} \\\\", fmt_n(E$M2$N - sum(nS))),
         sprintf("Observations & \\multicolumn{3}{c}{%s} \\\\", fmt_n(E$M2$N)), "\\bottomrule", "\\end{tabular}",
         "\\begin{tablenotes}[flushleft]", "\\footnotesize",
         paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. OLS of each standardized motive on the age ",
                "ranges of the youngest child (reference: no child) and the controls of Model~1; HC2 standard errors in ",
                "parentheses. The equality row tests that the four age ranges have the same coefficient (Wald, 3 degrees of freedom)."),
         "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tCM, "tab_child_stage_motives.tex")
for (s in names(STG)) addn("stage %s M1 %.2f M2 %.2f ; env %.3f prot %.3f norm %.3f", s,
  sg$M1$sup$est[sg$M1$sup$terme == s], sg$M2$sup$est[sg$M2$sup$terme == s], smo$EnvMean_z$ct[s, 1], smo$ProtMean_z$ct[s, 1], smo$NormMean_z$ct[s, 1])
addn("stage eq p M1 %.3f M2 %.3f ; motives eq p %s", sg$M1$p_eq, sg$M2$p_eq, paste(sprintf("%.3f", sapply(smo, `[[`, "p_eq")), collapse = "/"))

# --- tab:cbam_ols ------------------------------------------------
OL <- R1$ols; colsO <- c(paste0("M.", c("M1", "M1w", "M2", "M3", "M4")), paste0("E.", c("M1", "M1w", "M2", "M4")))
getO <- function(cn) { p <- strsplit(cn, ".", fixed = TRUE)[[1]]; OL[[p[1]]][[p[2]]] }
oc <- function(cn, v) { ct <- getO(cn)$ct; if (!v %in% rownames(ct)) return(c("", "")); c(fe(ct[v, 1], ct[v, 4], 3), fs(ct[v, 2], 3)) }
hd <- c("Model 1", "\\makecell{Model 1\\\\+ w1}", "Model 2", "Model 3", "Model 4", "Model 1", "\\makecell{Model 1\\\\+ w1}", "Model 2", "Model 4")
tO <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}", "\\caption{Why do people support CBAM? OLS estimates}",
        "\\label{tab:cbam_ols}", "\\scriptsize", "\\setlength{\\tabcolsep}{1.5pt}",
        "\\begin{tabular}{@{}l*{9}{>{\\centering\\arraybackslash}p{1.18cm}}@{}}", "\\toprule",
        " & \\multicolumn{5}{c}{Restricted sample} & \\multicolumn{4}{c}{Extended sample} \\\\", "\\cmidrule(lr){2-6}\\cmidrule(lr){7-10}",
        sprintf(" & %s \\\\", paste(hd, collapse = " & ")), "\\midrule")
for (b in names(BLOCKS)) {
  tO <- c(tO, sprintf("\\multicolumn{10}{l}{\\textit{%s}} \\\\[2pt]", b))
  for (v in BLOCKS[[b]]) { cc <- sapply(colsO, oc, v = v)
    tO <- c(tO, sprintf("\\quad %s & %s \\\\", LAB[[v]], paste(cc[1, ], collapse = " & ")), sprintf(" & %s \\\\", paste(cc[2, ], collapse = " & "))) }
  tO <- c(tO, "\\noalign{\\vskip 3pt}")
}
tO <- c(tO, "\\midrule", sprintf("Employment status and prefecture & %s \\\\", paste(rep("Yes", 9), collapse = " & ")),
        sprintf("Observations & %s \\\\", paste(sapply(colsO, function(cn) fmt_n(getO(cn)$N)), collapse = " & ")),
        sprintf("R$^{2}$ & %s \\\\", paste(sapply(colsO, function(cn) sprintf("%.3f", getO(cn)$r2)), collapse = " & ")),
        sprintf("Adjusted R$^{2}$ & %s \\\\", paste(sapply(colsO, function(cn) sprintf("%.3f", getO(cn)$ar2)), collapse = " & ")),
        "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}[flushleft]", "\\footnotesize",
        "\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. OLS on the five-point support scale; HC2 standard errors in parentheses. Model~3 is not estimated on the extended sample because the cost variables restrict the sample.",
        "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tO, "tab_cbam_ols.tex")
for (cn in colsO) addn("ols %s R2 %.3f prot %.3f env %.3f norm %.3f", cn, getO(cn)$r2,
  if ("ProtMean_z" %in% rownames(getO(cn)$ct)) getO(cn)$ct["ProtMean_z", 1] else NA,
  if ("EnvMean_z" %in% rownames(getO(cn)$ct)) getO(cn)$ct["EnvMean_z", 1] else NA,
  if ("NormMean_z" %in% rownames(getO(cn)$ct)) getO(cn)$ct["NormMean_z", 1] else NA)

# --- tab:motivation_first_stage ----------------------------------
FS <- R1$first
tFS <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}", "\\caption{Which respondents hold which motivations?}",
         "\\label{tab:motivation_first_stage}", "\\begin{tabular}{@{}l*{3}{>{\\centering\\arraybackslash}p{2.5cm}}@{}}", "\\toprule",
         " & Environment & \\makecell{Trade\\\\protection} & \\makecell{Cooperation\\\\and fairness} \\\\", "\\midrule")
for (v in c("Genre", "Age_c", "Education", "Revenu", "has_child")) tFS <- c(tFS,
  sprintf("\\quad %s & %s \\\\", LAB[[v]], paste(sapply(MOT, function(z) fe(FS[[z]][v, 1], FS[[z]][v, 4], 3)), collapse = " & ")),
  sprintf(" & %s \\\\", paste(sapply(MOT, function(z) fs(FS[[z]][v, 2], 3)), collapse = " & ")))
tFS <- c(tFS, "\\midrule", "Employment status and prefecture & Yes & Yes & Yes \\\\",
         sprintf("Observations & %s & %s & %s \\\\", fmt_n(E$M2$N), fmt_n(E$M2$N), fmt_n(E$M2$N)), "\\bottomrule", "\\end{tabular}",
         "\\begin{tablenotes}[flushleft]", "\\footnotesize",
         "\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. OLS of each standardized motivation on socio-demographic characteristics; HC2 standard errors in parentheses. Coefficients in SD per unit of the regressor.",
         "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tFS, "tab_motivation_first_stage.tex")
for (v in c("Genre", "has_child", "Age_c", "Education", "Revenu")) addn("first %s: %s", v, paste(sapply(MOT, function(z) sprintf("%.3f%s", FS[[z]][v, 1], st(FS[[z]][v, 4]))), collapse = " / "))

# --- tab:attrition_means -----------------------------------------
AM <- R4$attr_means
ALAB <- c(Genre = "Female", Age_c = "Age (centred)", Education = "Education", Revenu = "Income", has_child = "Has child",
          CBAM2_ord = "CBAM support, wave 2", CBAM_w1 = "CBAM support, wave 1", EnvMean_z = "Environmental motivation",
          ProtMean_z = "Trade-protection motivation", NormMean_z = "Cooperation and fairness")
tA <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}", "\\caption{Sample means at each filtering stage}",
        "\\label{tab:attrition_means}", "\\setlength{\\tabcolsep}{5pt}", "\\renewcommand{\\arraystretch}{1.05}",
        "\\begin{tabular}{@{}lccccc@{}}", "\\toprule", " & \\multicolumn{3}{c}{Mean} & \\multicolumn{2}{c}{Difference} \\\\",
        "\\cmidrule(lr){2-4} \\cmidrule(lr){5-6}", " & All & Extended & Restricted & \\small{Income filter} & \\small{Cost filter} \\\\",
        " & (10,320) & (9,163) & (5,755) &  &  \\\\", "\\midrule")
for (i in seq_len(nrow(AM))) { r <- AM[i, ]
  if (r$v %in% c("CBAM2_ord", "EnvMean_z")) tA <- c(tA, "\\noalign{\\vskip 3pt}")
  tA <- c(tA, sprintf("\\ %s & %s & %s & %s & %s & %s \\\\", ALAB[[r$v]], fe(r$all, NA, 3), fe(r$ext, NA, 3), fe(r$res, NA, 3),
                      if (r$v == "Revenu") "---" else fe(r$d_inc, r$p_inc, 3), fe(r$d_cost, r$p_cost, 3))) }
tA <- c(tA, "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}[flushleft]", "\\footnotesize",
        "\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. Two-sample $t$ tests. Income filter: extended minus all respondents; cost filter: restricted minus extended sample. Age is centred on all respondents; motivations are standardized on the extended sample.",
        "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tA, "tab_attrition_means.tex")
for (i in seq_len(nrow(AM))) addn("attr %s all %.3f ext %.3f res %.3f dcost %.3f p %.3f", AM$v[i], AM$all[i], AM$ext[i], AM$res[i], AM$d_cost[i], AM$p_cost[i])

# --- tab:all_candidate (3 panels) --------------------------------
BLK2 <- list("Socioeconomic characteristics" = SOC, "Motivation for CBAM (1 SD)" = c(MOT, "GlobalMean_z"),
             "Cost perceptions (1 point)" = COSTS, "Information frames" = TT3)
panel_rows <- function(R) {
  out <- character(0)
  for (b in names(BLK2)) {
    vv <- BLK2[[b]][BLK2[[b]] %in% unlist(lapply(R, function(x) x$ame$terme))]
    if (!length(vv)) next
    out <- c(out, sprintf("\\multicolumn{5}{l}{\\textit{%s}} \\\\[2pt]", b))
    for (v in vv) { cc <- sapply(R, function(x) { r <- x$ame[x$ame$terme == v, ]; if (!nrow(r)) c("", "") else c(fe(r$est, r$p), fs(r$se)) })
      out <- c(out, sprintf("\\quad %s & %s \\\\", LAB[[v]], paste(cc[1, ], collapse = " & ")), sprintf(" & %s \\\\", paste(cc[2, ], collapse = " & "))) }
    out <- c(out, "\\noalign{\\vskip 4pt}")
  }
  c(out, "\\midrule", "Employment status and prefecture & Yes & Yes & Yes & Yes \\\\",
    sprintf("Sample & %s \\\\", paste(sapply(R, `[[`, "samp"), collapse = " & ")),
    sprintf("Observations & %s \\\\", paste(sapply(R, function(x) fmt_n(x$N)), collapse = " & ")),
    sprintf("McFadden pseudo-R$^{2}$ & %s \\\\", paste(sprintf("%.3f", sapply(R, `[[`, "mcf")), collapse = " & ")),
    sprintf("Parallel-lines test ($\\chi^{2}$) & %s \\\\", paste(sapply(R, function(x) sprintf("%.0f%s", x$par["LR"], st(x$par["p"]))), collapse = " & ")))
}
tAC <- c("\\begin{ThreePartTable}", "\\begin{TableNotes}[flushleft]", "\\footnotesize",
         paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. Average marginal effects on the probability of ",
                "supporting or strongly supporting CBAM, in percentage points; robust delta-method standard errors in parentheses. ",
                "Models~1, 2 and~4 use the extended sample, Model~3 the restricted one. Panel~A: scores averaging all 18 ",
                "candidate items (openness items reverse-coded). Panel~B: adds a score of hostility to globalisation (Q41-5 and ",
                "Q41-6, reverse-coded). Panel~C: respondents whose trade-protection and hostility-to-globalisation scores fall on ",
                "the same side of the mean; a respondent who agrees with every statement is high on trade protection and low on ",
                "hostility, and is excluded."),
         "\\end{TableNotes}", "\\small", "\\renewcommand{\\arraystretch}{0.9}",
         "\\begin{longtable}{@{}l*{4}{>{\\centering\\arraybackslash}p{2.1cm}}@{}}",
         "\\caption{Robustness of the motivation scores: average marginal effects on support or strong support}",
         "\\label{tab:all_candidate}\\label{tab:global}\\label{tab:discriminating} \\\\",
         "\\toprule", " & Model 1 & Model 2 & Model 3 & Model 4 \\\\", "\\midrule", "\\endfirsthead",
         "\\multicolumn{5}{l}{\\textit{Table \\thetable, continued}} \\\\", "\\toprule", " & Model 1 & Model 2 & Model 3 & Model 4 \\\\",
         "\\midrule", "\\endhead", "\\midrule", "\\multicolumn{5}{r}{\\footnotesize \\textit{continued}} \\\\", "\\endfoot",
         "\\bottomrule", "\\insertTableNotes", "\\endlastfoot",
         "\\multicolumn{5}{l}{\\textbf{Panel A. Scores built from all candidate items}} \\\\*[2pt]", panel_rows(R4$all_cand), "\\midrule",
         "\\multicolumn{5}{l}{\\textbf{Panel B. Adding hostility to globalisation}} \\\\*[2pt]", panel_rows(R4$global), "\\midrule",
         "\\multicolumn{5}{l}{\\textbf{Panel C. Respondents consistent across trade protection and globalisation}} \\\\*[2pt]",
         panel_rows(R4$coherent), "\\end{longtable}", "\\end{ThreePartTable}")
wt(tAC, "tab_all_candidate.tex")
for (pn in c("all_cand", "global", "coherent")) for (k in c("M2", "M3")) { x <- R4[[pn]][[k]]$ame
  addn("%s %s N %d mcf %.3f : %s", pn, k, R4[[pn]][[k]]$N, R4[[pn]][[k]]$mcf,
       paste(sprintf("%s %.2f%s", x$terme[x$terme %in% c(MOT, "GlobalMean_z", COSTS)], x$est[x$terme %in% c(MOT, "GlobalMean_z", COSTS)],
                     st(x$p[x$terme %in% c(MOT, "GlobalMean_z", COSTS)])), collapse = ", ")) }
addn("cor prot glob(hostility) %.3f", R4$cor_prot_glob)

# --- tab:profiles ------------------------------------------------
PF <- R4$profiles; tb <- PF$tab
prow <- function(g) { r <- tb[tb$profil == g, ]
  c(sprintf("\\quad %s & %.1f & %s & %s & %s & %.2f & %.1f & %.1f \\\\", g, r$share, fe(r$E), fe(r$P), fe(r$N), r$mean, r$sup, r$opp),
    sprintf(" & & & & & (%.3f) & & \\\\", r$se)) }
tPr <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}", "\\caption{Single-motive profiles and support for CBAM}",
         "\\label{tab:profiles}", "\\setlength{\\tabcolsep}{5pt}", "\\begin{tabular}{@{}lccccccc@{}}", "\\toprule",
         " & & \\multicolumn{3}{c}{Mean motivation (SD)} & \\multicolumn{3}{c}{CBAM support} \\\\",
         "\\cmidrule(lr){3-5} \\cmidrule(lr){6-8}", " & Share & Env. & Trade & Coop. & Mean & Support & Oppose \\\\",
         " & (\\%) & & prot. & & (1--5) & (\\%) & (\\%) \\\\", "\\midrule", "\\multicolumn{8}{l}{\\textit{Single-motive profiles}} \\\\[2pt]",
         unlist(lapply(c("Environmental only", "Protectionist only", "Normative only"), prow)), "\\noalign{\\vskip 4pt}",
         "\\multicolumn{8}{l}{\\textit{Reference groups}} \\\\[2pt]",
         unlist(lapply(c("Motivated on all three", "Motivated on none", "Mixed"), prow)), "\\midrule",
         sprintf("All respondents & 100.0 & 0.00 & 0.00 & 0.00 & %.2f & %.1f & %.1f \\\\", PF$all["mean"], PF$all["sup"], PF$all["opp"]),
         sprintf("Observations & \\multicolumn{7}{c}{%s} \\\\", fmt_n(PF$N)), "\\bottomrule", "\\end{tabular}",
         "\\begin{tablenotes}[flushleft]", "\\footnotesize",
         sprintf(paste0("\\item \\textit{Notes:} Single-motive profiles score more than %.2f SD above the mean on one motive and more ",
                        "than %.2f SD below it on the other two; reference groups are defined symmetrically. The threshold is the most ",
                        "demanding one leaving at least 150 respondents in each single-motive profile. Standard errors of mean support ",
                        "in parentheses. ``Support'' and ``Oppose'' group the two top and the two bottom categories."), PF$S, PF$S),
         "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tPr, "tab_profiles.tex")
addn("profiles S %.2f", PF$S); for (i in seq_len(nrow(tb))) addn("profile %s share %.1f mean %.2f (se %.3f) sup %.1f opp %.1f", tb$profil[i], tb$share[i], tb$mean[i], tb$se[i], tb$sup[i], tb$opp[i])

# --- tab:ame_cat (annexe, restreint, M1-M4 par catégorie) --------
modsC <- c("M1", "M2", "M3", "M4")
pnl <- c("strongly oppose", "oppose", "neutral", "support", "strongly support")
tAC2 <- c("\\begin{ThreePartTable}", "\\begin{TableNotes}[flushleft]", "\\footnotesize",
          "\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. Average marginal effects on the probability of each response, in percentage points; robust delta-method standard errors in parentheses. Restricted sample, same models as Table~\\ref{tab:cbam_main}. Each variable's effects sum to zero across the five panels.",
          "\\end{TableNotes}", "\\small", "\\renewcommand{\\arraystretch}{0.9}",
          "\\begin{longtable}{@{}l*{4}{>{\\centering\\arraybackslash}p{1.9cm}}@{}}",
          "\\caption{Average marginal effects on the probability of each response, restricted sample}",
          "\\label{tab:ame_cat_1}\\label{tab:ame_cat_2}\\label{tab:ame_cat_3}\\label{tab:ame_cat_4}\\label{tab:ame_cat_5} \\\\",
          "\\toprule", " & Model 1 & Model 2 & Model 3 & Model 4 \\\\", "\\midrule", "\\endfirsthead",
          "\\multicolumn{5}{l}{\\textit{Table \\thetable, continued}} \\\\", "\\toprule", " & Model 1 & Model 2 & Model 3 & Model 4 \\\\",
          "\\midrule", "\\endhead", "\\midrule", "\\multicolumn{5}{r}{\\footnotesize \\textit{continued}} \\\\", "\\endfoot", "\\midrule",
          "Employment status and prefecture & Yes & Yes & Yes & Yes \\\\",
          sprintf("Observations & %s \\\\", paste(sapply(modsC, function(k) fmt_n(MR[[k]]$N)), collapse = " & ")),
          sprintf("McFadden pseudo-$R^{2}$ & %s \\\\", paste(sapply(modsC, function(k) sprintf("%.3f", MR[[k]]$mcf)), collapse = " & ")),
          sprintf("Parallel-lines test ($\\chi^{2}$) & %s \\\\", paste(sapply(modsC, function(k) sprintf("%.0f%s", MR[[k]]$par["LR"], st(MR[[k]]$par["p"]))), collapse = " & ")),
          "\\bottomrule", "\\insertTableNotes", "\\endlastfoot")
for (j in 1:5) {
  tAC2 <- c(tAC2, sprintf("\\multicolumn{5}{l}{\\textbf{Panel %s. Probability of answering ``%s''}} \\\\*[2pt]", LETTERS[j], pnl[j]))
  for (b in names(BLOCKS)) {
    tAC2 <- c(tAC2, sprintf("\\multicolumn{5}{l}{\\textit{%s}} \\\\[2pt]", b))
    for (v in BLOCKS[[b]]) { cc <- sapply(modsC, function(k) { x <- MR[[k]]$ame$cat; r <- x[x$terme == v & x$categorie == CATS5[j], ]
      if (!nrow(r)) c("", "") else c(fe(r$est, r$p), fs(r$se)) })
      tAC2 <- c(tAC2, sprintf("\\quad %s & %s \\\\", LAB[[v]], paste(cc[1, ], collapse = " & ")), sprintf(" & %s \\\\", paste(cc[2, ], collapse = " & "))) }
    tAC2 <- c(tAC2, "\\noalign{\\vskip 4pt}")
  }
}
tAC2 <- c(tAC2, "\\end{longtable}", "\\end{ThreePartTable}")
wt(tAC2, "tab_ame_cat.tex")

# --- tab:coef_ppo ------------------------------------------------
THR <- c("1|2", "2|3", "3|4", "4|5")
CS <- list(M1 = E$M1, M2 = E$M2, M3 = MR$M3, M4 = E$M4)
tCo <- c("\\begin{ThreePartTable}", "\\begin{TableNotes}[flushleft]", "\\footnotesize",
         "\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. Coefficients on the latent propensity to support CBAM, one per threshold; robust (sandwich) standard errors in parentheses. A positive coefficient means more support. Employment status and prefecture have common coefficients and are not reported.",
         "\\end{TableNotes}", "\\footnotesize", "\\setlength{\\tabcolsep}{6pt}",
         "\\begin{longtable}{@{}l*{4}{>{\\centering\\arraybackslash}p{2.2cm}}@{}}",
         "\\caption{Ordered probit coefficients with the parallel-lines assumption relaxed}", "\\label{tab:coef_ppo} \\\\",
         "\\toprule", " & Model 1 & Model 2 & Model 3 & Model 4 \\\\", "\\midrule", "\\endfirsthead",
         "\\multicolumn{5}{l}{\\textit{Table \\thetable, continued}} \\\\", "\\toprule", " & Model 1 & Model 2 & Model 3 & Model 4 \\\\",
         "\\midrule", "\\endhead", "\\midrule", "\\multicolumn{5}{r}{\\footnotesize \\textit{continued}} \\\\", "\\endfoot", "\\midrule",
         "Employment status and prefecture & Yes & Yes & Yes & Yes \\\\", "Sample & Extended & Extended & Restricted & Extended \\\\",
         sprintf("Observations & %s \\\\", paste(sapply(CS, function(x) fmt_n(x$N)), collapse = " & ")),
         sprintf("Log-likelihood & %s \\\\", paste(sapply(CS, function(x) gsub("^-", "$-$", formatC(x$ll, format = "d", big.mark = ","))), collapse = " & ")),
         sprintf("Parallel-lines test ($\\chi^{2}$) & %s \\\\", paste(sapply(CS, function(x) sprintf("%.0f%s", x$par["LR"], st(x$par["p"]))), collapse = " & ")),
         "\\bottomrule", "\\insertTableNotes", "\\endlastfoot")
for (b in names(BLOCKS)) {
  tCo <- c(tCo, sprintf("\\multicolumn{5}{l}{\\textit{%s}} \\\\*[2pt]", b))
  for (v in BLOCKS[[b]]) {
    if (!any(sapply(CS, function(x) any(x$coef$name == paste0("1|2.", v))))) next
    tCo <- c(tCo, sprintf("\\quad %s & & & & \\\\*", LAB[[v]]))
    for (j in THR) { cc <- sapply(CS, function(x) { r <- x$coef[x$coef$name == paste0(j, ".", v), ]
      if (!nrow(r)) c("", "") else c(fe(r$est, r$p, 3), fs(r$se, 3)) })
      tCo <- c(tCo, sprintf("\\qquad threshold %s & %s \\\\*", gsub("\\|", "$\\\\vert$", j), paste(cc[1, ], collapse = " & ")),
               sprintf(" & %s \\\\", paste(cc[2, ], collapse = " & "))) }
  }
}
tCo <- c(tCo, "\\end{longtable}", "\\end{ThreePartTable}")
wt(tCo, "tab_coef_ppo.tex")
addn("coef M2 prot thresholds %s", paste(sprintf("%.3f", sapply(THR, function(j) E$M2$coef$est[E$M2$coef$name == paste0(j, ".ProtMean_z")])), collapse = " / "))
addn("coef M1 Female thresholds %s", paste(sprintf("%.3f", sapply(THR, function(j) E$M1$coef$est[E$M1$coef$name == paste0(j, ".Genre")])), collapse = " / "))

# --- tab:acquiescence --------------------------------------------
AQ <- R4$acq
gq <- function(k, t, col) { x <- AQ[[k]]$ame; x <- x[x$terme == t, col]; if (length(x)) x else NA }
tQ <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}",
        "\\caption{Controlling for acquiescence: average marginal effects on support or strong support}", "\\label{tab:acquiescence}",
        "\\small", "\\begin{tabular}{@{}l*{3}{>{\\centering\\arraybackslash}p{2.6cm}}@{}}", "\\toprule",
        " & \\makecell{Model 2} & \\makecell{+ broad index\\\\(29 items)} & \\makecell{+ balanced index\\\\(3 opposite pairs)} \\\\", "\\midrule")
AQV <- c(none = NA, broad = "AcqBroad_z", pair = "AcqPair_z")
for (t in c(MOT, "acq")) {
  lab <- if (t == "acq") "Acquiescence" else LAB[[t]]
  cc <- sapply(names(AQV), function(k) { tt <- if (t == "acq") AQV[[k]] else t
    if (is.na(tt)) return(c("", "")); c(fe(gq(k, tt, "est"), gq(k, tt, "p")), fs(gq(k, tt, "se"))) })
  tQ <- c(tQ, sprintf("\\quad %s & %s \\\\", lab, paste(cc[1, ], collapse = " & ")), sprintf(" & %s \\\\", paste(cc[2, ], collapse = " & ")))
}
tQ <- c(tQ, "\\midrule",
        sprintf("Shapley share of trade protection (\\%%) & %s \\\\", paste(sapply(names(AQV), function(k) sprintf("%.0f", AQ[[k]]$shap$part[AQ[[k]]$shap$terme == "ProtMean_z"])), collapse = " & ")),
        sprintf("McFadden pseudo-$R^{2}$ & %s \\\\", paste(sapply(names(AQV), function(k) sprintf("%.3f", AQ[[k]]$mcf)), collapse = " & ")),
        "CBAM support, wave 1, socio-demographics & Yes & Yes & Yes \\\\", "Employment status and prefecture & Yes & Yes & Yes \\\\",
        sprintf("Observations & %s \\\\", paste(rep(fmt_n(E$M2$N), 3), collapse = " & ")), "\\bottomrule", "\\end{tabular}",
        "\\begin{tablenotes}[flushleft]", "\\footnotesize",
        paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. Model~2, extended sample; average marginal effects ",
               "of one SD on the probability of supporting or strongly supporting CBAM, in percentage points; robust delta-method ",
               "standard errors in parentheses. Both indices exclude the motivation items, every other item entered in the ",
               "factor analysis and the CBAM question, so they share no item with the scores. The broad index averages the ",
               "remaining 29 agree--disagree items of the second wave; the balanced index averages three pairs of opposite ",
               "statements (raise / cut taxes, expand / scale back social security, income inequality is too great / is ",
               "necessary), on which only agreeing with both sides raises the score. In the Shapley decomposition the index is ",
               "treated as a control."),
        "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tQ, "tab_acquiescence.tex")
addn("acq pairs r %s", paste(sprintf("%.3f", R4$acq_pairs), collapse = " / "))
addn("acq cor with motives broad %s pair %s", paste(sprintf("%.2f", R4$acq_cor["AcqBroad_z", MOT]), collapse = "/"), paste(sprintf("%.2f", R4$acq_cor["AcqPair_z", MOT]), collapse = "/"))
for (k in names(AQV)) addn("acq %s: %s | shap prot %.1f | mcf %.3f", k, paste(sprintf("%s %.2f%s", AQ[[k]]$ame$terme, AQ[[k]]$ame$est, st(AQ[[k]]$ame$p)), collapse = ", "),
  AQ[[k]]$shap$part[AQ[[k]]$shap$terme == "ProtMean_z"], AQ[[k]]$mcf)

# --- Annexe : items (description et item par item) -------------
WORD <- c(
  "Q41_1.y" = "For the sake of future generations, people should be more committed to environmental protection",
  "Q41_2.y" = "The government should implement more focused fiscal measures to combat global warming",
  "Q42_2.y" = "To protect domestic industries, tariffs should be imposed on foreign products to restrict imports",
  "Q42_3.y" = "For the sake of economic security, we should switch to domestic production for goods necessary for people's daily lives, even if it means prices will rise",
  "Q42_11.y" = "Even if it means higher prices for everyday goods, we should restrict trade and investment with China, which is strengthening its technological dominance",
  "Q42_12.y" = "If a country imposes tariffs on Japanese products, Japan should impose tariffs on imports from that country",
  "Q42_13.y" = "To ensure the sustainable use of natural resources, imports of agricultural and fishery products from countries that do not have adequate resource management should be restricted",
  "Q41_7" = "I believe that measures to combat global warming cannot move forward without cooperation among nations",
  "Q41_8" = "I believe the burden of measures to combat global warming should be shared fairly among all countries",
  "Q41_9" = "If other countries are taking measures to combat global warming, I think Japan should do the same")
WHAT <- c(
  "Q41_1.y" = "General environmental value, framed as a duty to future generations.",
  "Q41_2.y" = "Support for publicly funded climate policy; close in nature to supporting a climate measure such as CBAM.",
  "Q42_2.y" = "Protectionism in the strict sense: shielding domestic industry from imports.",
  "Q42_3.y" = "Economic security and self-sufficiency, accepting higher prices.",
  "Q42_11.y" = "Geopolitical restriction of trade with China, accepting higher prices.",
  "Q42_12.y" = "Reciprocity in trade: retaliation against countries that impose tariffs on Japan.",
  "Q42_13.y" = "Conditional restriction: limiting imports from countries that do not manage resources sustainably; the item closest to CBAM's own logic.",
  "Q41_7" = "Belief about effectiveness: climate action requires international cooperation.",
  "Q41_8" = "Fairness norm: the burden of climate action should be shared fairly among countries.",
  "Q41_9" = "Conditional cooperation: Japan should act if other countries act.")
ID <- R4$item_desc
QN <- function(i) sub("\\.y$", "", sub("_", "-", i))
SCL <- c(Env = "Environment", Prot = "Trade protection", Norm = "Cooperation and fairness")
tI <- c("\\begin{ThreePartTable}", "\\begin{TableNotes}[flushleft]", "\\footnotesize",
        paste0("\\item \\textit{Notes:} Extended sample. Items are rated from 1 (``I don't think so'') to 5 (``I think so''). ",
               "Item-rest: correlation of the item with the mean of the other items of its own score. The next two columns give ",
               "its correlation with the other two scores (E: environment, P: trade protection, N: cooperation and fairness). ",
               "Last column: correlation with wave-2 CBAM support."),
        "\\end{TableNotes}", "\\footnotesize", "\\setlength{\\tabcolsep}{3pt}",
        "\\begin{longtable}{@{}>{\\raggedright\\arraybackslash}p{1.1cm}>{\\raggedright\\arraybackslash}p{5.0cm}>{\\raggedright\\arraybackslash}p{4.2cm}ccccc@{}}",
        "\\caption{Items of the three motivation scores: wording, what they measure and how they correlate}", "\\label{tab:items} \\\\",
        "\\toprule", "Item & Wording & What it measures & Mean & SD & \\makecell{Item-\\\\rest} & \\makecell{Other\\\\scores} & \\makecell{CBAM\\\\support} \\\\",
        "\\midrule", "\\endfirsthead", "\\multicolumn{8}{l}{\\textit{Table \\thetable, continued}} \\\\", "\\toprule",
        "Item & Wording & What it measures & Mean & SD & \\makecell{Item-\\\\rest} & \\makecell{Other\\\\scores} & \\makecell{CBAM\\\\support} \\\\",
        "\\midrule", "\\endhead", "\\midrule", "\\multicolumn{8}{r}{\\footnotesize \\textit{continued}} \\\\", "\\endfoot",
        "\\bottomrule", "\\insertTableNotes", "\\endlastfoot")
ab1 <- c(Env = "E", Prot = "P", Norm = "N")
for (s in names(SCL)) {
  tI <- c(tI, sprintf("\\multicolumn{8}{l}{\\textit{%s}} \\\\*[2pt]", SCL[[s]]))
  for (i in ID$item[ID$score == s]) { r <- ID[ID$item == i, ]
    tI <- c(tI, sprintf("%s & %s & %s & %.2f & %.2f & %.2f & \\makecell{%s %.2f\\\\%s %.2f} & %.2f \\\\[3pt]", QN(i), WORD[[i]], WHAT[[i]],
                        r$mean, r$sd, r$r_rest, ab1[[r$o1]], r$r_o1, ab1[[r$o2]], r$r_o2, r$r_cbam)) }
}
tI <- c(tI, "\\end{longtable}", "\\end{ThreePartTable}")
wt(tI, "tab_items.tex")
for (i in seq_len(nrow(ID))) addn("item %s rest %.2f o1 %s %.2f o2 %s %.2f cbam %.2f", ID$item[i], ID$r_rest[i], ID$o1[i], ID$r_o1[i], ID$o2[i], ID$r_o2[i], ID$r_cbam[i])

IT <- R4$items
SCORE_OF <- c(Env = "EnvMean_z", Prot = "ProtMean_z", Norm = "NormMean_z")
irow <- function(k, lab) { x <- IT[[k]]; a <- x$ame; sc <- SCORE_OF[[x$score]]
  g <- function(t) a[a$terme == t, ]
  c(sprintf("\\quad %s & %s & %s & %s & %.2f & %.0f & %.3f \\\\", lab, fe(g("EnvMean_z")$est, g("EnvMean_z")$p),
            fe(g("ProtMean_z")$est, g("ProtMean_z")$p), fe(g("NormMean_z")$est, g("NormMean_z")$p), x$r_score,
            x$shap$part[x$shap$terme == sc], x$mcf),
    sprintf(" & %s & %s & %s & & & \\\\", fs(g("EnvMean_z")$se), fs(g("ProtMean_z")$se), fs(g("NormMean_z")$se))) }
SHORT <- c("Q41_1.y" = "future generations", "Q41_2.y" = "fiscal climate measures", "Q42_2.y" = "tariffs on imports",
           "Q42_3.y" = "domestic production", "Q42_11.y" = "restrict trade with China", "Q42_12.y" = "retaliatory tariffs",
           "Q42_13.y" = "resource-based import limits", "Q41_7" = "cooperation needed", "Q41_8" = "fair burden sharing",
           "Q41_9" = "do as others do")
pa <- E$M2$ame$sup
tV <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}",
        "\\caption{Item by item: Model~2 with one score replaced by a single item or a subset of items}", "\\label{tab:item_by_item}",
        "\\footnotesize", "\\setlength{\\tabcolsep}{3pt}", "\\begin{tabular}{@{}l*{6}{c}@{}}", "\\toprule",
        paste0(" & \\multicolumn{3}{c}{AME on support (pp, 1 SD)} & \\makecell{Corr.\\ with\\\\full score} & ",
               "\\makecell{Shapley\\\\share (\\%)} & \\makecell{Pseudo-\\\\$R^{2}$} \\\\"),
        "\\cmidrule(lr){2-4}", " & Environment & \\makecell{Trade\\\\protection} & \\makecell{Cooperation\\\\and fairness} & & & \\\\", "\\midrule",
        sprintf("\\quad Model~2 (full scores) & %s & %s & %s & 1.00 & --- & %.3f \\\\", fe(pa$est[pa$terme == "EnvMean_z"], pa$p[pa$terme == "EnvMean_z"]),
                fe(pa$est[pa$terme == "ProtMean_z"], pa$p[pa$terme == "ProtMean_z"]), fe(pa$est[pa$terme == "NormMean_z"], pa$p[pa$terme == "NormMean_z"]), E$M2$mcf),
        sprintf(" & %s & %s & %s & & & \\\\", fs(pa$se[pa$terme == "EnvMean_z"]), fs(pa$se[pa$terme == "ProtMean_z"]), fs(pa$se[pa$terme == "NormMean_z"])),
        "\\noalign{\\vskip 3pt}", "\\multicolumn{7}{l}{\\textit{Panel A. Environmental score replaced by one item}} \\\\[2pt]")
for (i in ITEMS_E <- c("Q41_1.y", "Q41_2.y")) tV <- c(tV, irow(i, sprintf("%s: %s", QN(i), SHORT[[i]])))
tV <- c(tV, "\\noalign{\\vskip 3pt}", "\\multicolumn{7}{l}{\\textit{Panel B. Trade-protection score replaced by one item}} \\\\[2pt]")
for (i in c("Q42_2.y", "Q42_3.y", "Q42_11.y", "Q42_12.y", "Q42_13.y")) tV <- c(tV, irow(i, sprintf("%s: %s", QN(i), SHORT[[i]])))
tV <- c(tV, "\\noalign{\\vskip 3pt}", "\\multicolumn{7}{l}{\\textit{Panel C. Cooperation score replaced by one item}} \\\\[2pt]")
for (i in c("Q41_7", "Q41_8", "Q41_9")) tV <- c(tV, irow(i, sprintf("%s: %s", QN(i), SHORT[[i]])))
tV <- c(tV, "\\noalign{\\vskip 3pt}", "\\multicolumn{7}{l}{\\textit{Panel D. Trade-protection score built from a subset of items}} \\\\[2pt]",
        irow("prot_no_tar", "Without Q42-2 and Q42-12 (tariff items)"), irow("prot_no_q13", "Without Q42-13"),
        irow("prot_core", "Q42-3 and Q42-11 only"), "\\midrule",
        "CBAM support, wave 1, socio-demographics & \\multicolumn{6}{c}{Yes} \\\\", "Employment status and prefecture & \\multicolumn{6}{c}{Yes} \\\\",
        sprintf("Observations & \\multicolumn{6}{c}{%s} \\\\", fmt_n(E$M2$N)), "\\bottomrule", "\\end{tabular}",
        "\\begin{tablenotes}[flushleft]", "\\footnotesize",
        paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. Model~2, extended sample, partial proportional odds ",
               "probit. Each row replaces one of the three scores by the item or subset named in the first column, standardized ",
               "on the extended sample; the other two scores are unchanged. AME: effect of one SD on the probability of supporting ",
               "or strongly supporting CBAM, in percentage points; robust delta-method standard errors in parentheses. Shapley share: part ",
               "of the gain in McFadden pseudo-$R^{2}$ from the three motivations attributable to the replaced score. A single ",
               "item carries more measurement error than a multi-item score, so its effect is a lower bound."),
        "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
wt(tV, "tab_item_by_item.tex")
for (k in names(IT)) { x <- IT[[k]]; sc <- SCORE_OF[[x$score]]
  addn("itemvar %s (%s): env %.2f prot %.2f norm %.2f | r %.2f | shap %.1f | mcf %.3f", k, x$score,
       x$ame$est[x$ame$terme == "EnvMean_z"], x$ame$est[x$ame$terme == "ProtMean_z"], x$ame$est[x$ame$terme == "NormMean_z"],
       x$r_score, x$shap$part[x$shap$terme == sc], x$mcf) }

# --- tab:causal (P07) ---------------------------------------------
if (file.exists(file.path(OUT_DIR, "P07.rds"))) {
  R7 <- readRDS(file.path(OUT_DIR, "P07.rds"))
  sn <- R7$sens; by <- R7$bench_y; bd <- R7$bench_d
  tCa <- c("\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}",
           "\\caption{How causal can the motivation effects be? Sensitivity and temporal order}",
           "\\label{tab:causal}", "\\small", "\\setlength{\\tabcolsep}{4pt}",
           "\\begin{tabular}{@{}l*{3}{>{\\centering\\arraybackslash}p{2.4cm}}@{}}", "\\toprule",
           " & Environment & \\makecell{Trade\\\\protection} & \\makecell{Cooperation\\\\and fairness} \\\\", "\\midrule",
           "\\multicolumn{4}{l}{\\textit{Panel A. Sensitivity to omitted confounders (OLS version of Model~2)}} \\\\[2pt]",
           sprintf("\\quad Partial $R^{2}$ of the motive with support (\\%%) & %s \\\\", paste(sprintf("%.1f", 100 * sn$r2_yd), collapse = " & ")),
           sprintf("\\quad Robustness value, effect driven to zero (\\%%) & %s \\\\", paste(sprintf("%.1f", 100 * sn$rv), collapse = " & ")),
           sprintf("\\quad Robustness value, effect no longer significant (\\%%) & %s \\\\", paste(sprintf("%.1f", 100 * sn$rv05), collapse = " & ")),
           sprintf("\\quad Wave-1 support: partial $R^{2}$ with the motive (\\%%) & %s \\\\", paste(sprintf("%.1f", 100 * bd["CBAM_w1", ]), collapse = " & ")),
           sprintf("\\quad Wave-1 support: partial $R^{2}$ with support (\\%%) & \\multicolumn{3}{c}{%.1f} \\\\", 100 * by[["CBAM_w1"]]),
           "\\noalign{\\vskip 4pt}",
           "\\multicolumn{4}{l}{\\textit{Panel B. Two-wave cross-lagged model (SD units, OLS)}} \\\\[2pt]")
  cr <- R7$cross
  cx <- function(i) sprintf("%s", fe(cr$est[i], cr$p[i], 3))
  tCa <- c(tCa,
           sprintf("\\quad Motive in wave 1 $\\rightarrow$ support in wave 2 & %s & %s & --- \\\\", cx(1), cx(2)),
           sprintf(" & %s & %s & \\\\", fs(cr$se[1], 3), fs(cr$se[2], 3)),
           sprintf("\\quad Support in wave 1 $\\rightarrow$ motive in wave 2 & %s & %s & --- \\\\", cx(3), cx(4)),
           sprintf(" & %s & %s & \\\\", fs(cr$se[3], 3), fs(cr$se[4], 3)),
           sprintf("\\quad Difference between the two directions ($z$) & %.2f & %.2f & \\\\", R7$cross_diff[["env"]], R7$cross_diff[["prot"]]))
  tCa <- c(tCa,
           "\\midrule", "Socio-demographics, employment status and prefecture & \\multicolumn{3}{c}{Yes} \\\\",
           sprintf("Observations & \\multicolumn{3}{c}{%s} \\\\", fmt_n(E$M2$N)), "\\bottomrule", "\\end{tabular}",
           "\\begin{tablenotes}[flushleft]", "\\footnotesize",
           paste0("\\item \\textit{Notes:} *** $p<0.01$, ** $p<0.05$, * $p<0.1$. Extended sample. Panel~A: Cinelli and Hazlett ",
                  "(2020). The robustness value is the share of the residual variance of both the motive and support that an ",
                  "omitted confounder would need to explain to drive the estimate to zero (or to make it insignificant at the 5\\% ",
                  "level); the last two rows give the same partial $R^{2}$ for wave-1 support, the strongest observed covariate. ",
                  "Panel~B: each row is a regression of the wave-2 variable on the wave-1 motive and wave-1 support, controlling for the ",
                  "wave-1 level of the dependent variable; cooperation and fairness was not measured in wave~1. ",
                  "All variables in SD units; HC2 standard errors in parentheses (Panel~B)."),
           "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
  wt(tCa, "tab_causal.tex")
  addn("causal rv %s rv05 %s r2yd %s", paste(sprintf("%.3f", sn$rv), collapse = "/"), paste(sprintf("%.3f", sn$rv05), collapse = "/"), paste(sprintf("%.3f", sn$r2_yd), collapse = "/"))
  addn("bench w1 r2 with y %.4f ; with motives %s", by[["CBAM_w1"]], paste(sprintf("%.4f", bd["CBAM_w1", ]), collapse = "/"))
  for (i in seq_len(nrow(cr))) addn("cross %s %.3f (se %.3f)", cr$path[i], cr$est[i], cr$se[i])
  addn("cross diff z prot %.2f env %.2f", R7$cross_diff[["prot"]], R7$cross_diff[["env"]])
}

writeLines(NUM, file.path(OUT_DIR, "numbers.txt"))

cat("P05 terminé :", length(list.files(TD)), "tables ;", length(NUM), "chiffres dans numbers.txt\n")
