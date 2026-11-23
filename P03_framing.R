# ==============================================================
# P03_framing.R — EXPÉRIENCE DE CADRAGE, EFFETS MOYENS (MODEL 4)
#
#   Panel A de tab:frame_motive_cat : effet moyen de chaque cadrage
#   sur les 5 catégories (méthode delta) et test joint à 4 ddl.
#   Le Panel B (Model 5, cadrage x motif) et les tests multiples
#   utilisent la variance sandwich : voir P09_robust_se.R.
#
# Sortie : out/P03.rds
# ==============================================================

if (!exists("fit_ppo")) source("P00_setup_data.R")
hr("P03. CADRAGE")
RES <- list()
M4 <- fit_ppo(SPEC$M4, datE)
A4 <- ame_all(M4, DS_E, TT3, "delta")
RES$A <- A4[c("cat", "sup")]
RES$A_joint <- sapply(seq_along(TT3), function(i) {
  ii <- (i - 1) * 5 + 1:4; e <- A4$dv$est[ii]
  W <- drop(t(e) %*% solve(A4$dv$V[ii, ii]) %*% e)
  c(W = W, p = pchisq(W, 4, lower.tail = FALSE))
})
colnames(RES$A_joint) <- TT3
print(round(RES$A_joint, 3))
save_res(RES, "P03")
cat("P03 terminé.\n")
