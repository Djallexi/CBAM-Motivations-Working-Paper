# ==============================================================
# P08_socio_pathways.R — CARACTÉRISTIQUES SOCIO-DÉMOGRAPHIQUES ET MOTIFS
#
# Pour le genre, l'âge, l'éducation, le revenu et la parentalité :
#   écart de motif (MCO multivariée, contrôles du Model 1w, HC2)
#   x effet du motif sur P(soutien) (Model 2) = contribution de
#   chaque motif à l'effet total de la caractéristique (Model 1w).
#   Méthode delta, les deux estimations étant traitées comme
#   indépendantes.
#
# Utilisé pour tab:socio_pathways (écarts de motif) et la colonne
# « Share through motives » de tab:socio_ame.
# Unités : genre et parentalité 0 -> 1 ; âge +10 ans ; éducation
# +2 points ; revenu +2 tranches (≈ 1 SD pour les deux derniers).
#
# Sortie : out/P08.rds
# ==============================================================

if (!exists("fit_ppo")) source("P00_setup_data.R")
hr("P08. CARACTÉRISTIQUES SOCIO-DÉMOGRAPHIQUES ET MOTIFS")
SCALE <- c(Genre = 1, Age_c = 10, Education = 2, Revenu = 2, has_child = 1)
M1w <- fit_ppo(SPEC$M1w, datE)
M2  <- fit_ppo(SPEC$M2,  datE)

# Effet de +1 SD de chaque motif sur P(soutien), Model 2
DVB <- delta_vec(M2, ame_vecfun(M2, ame_grid(DS_E, MOT_Z3)))
Csup <- t(sapply(seq_along(MOT_Z3), function(i) { r <- numeric(length(DVB$est)); r[(i - 1) * 5 + 4:5] <- 1; r }))
b  <- drop(Csup %*% DVB$est); Vb <- Csup %*% DVB$V %*% t(Csup)

# Écarts de motif : MCO multivariée, HC2
mg <- lm(as.formula(paste0("cbind(", paste(MOT_Z3, collapse = ", "), ") ~ ",
                           paste(SPEC$M1w, collapse = " + "))), data = datE)
VG <- sandwich::vcovHC(mg, type = "HC2"); BG <- coef(mg)

# Effets totaux sur P(soutien), Model 1w
tot1 <- ame_all(M1w, DS_E, names(SCALE))$sup

pp <- function(e, se) 2 * pnorm(-abs(e / se))
RES <- list(endow = lapply(setNames(names(SCALE), names(SCALE)), function(v) {
  s <- SCALE[[v]]
  a  <- s * BG[v, MOT_Z3]
  Va <- s^2 * VG[paste0(MOT_Z3, ":", v), paste0(MOT_Z3, ":", v)]
  ct <- a * b
  J <- cbind(diag(b), diag(a)); Vt <- rbind(cbind(Va, 0 * Va), cbind(0 * Vb, Vb))
  Vc <- J %*% Vt %*% t(J)
  T1 <- tot1[tot1$terme == v, ]
  list(gap = data.frame(motif = MOT_Z3, est = a, se = sqrt(diag(Va)), p = pp(a, sqrt(diag(Va)))),
       contrib = data.frame(motif = MOT_Z3, est = ct, se = sqrt(diag(Vc)), p = pp(ct, sqrt(diag(Vc)))),
       sum = c(est = sum(ct), se = sqrt(sum(Vc))),
       total_M1w = c(est = s * T1$est, se = s * T1$se, p = T1$p))
}))
save_res(RES, "P08")
for (v in names(SCALE)) { e <- RES$endow[[v]]
  cat(sprintf("%-10s gaps %s | total %.2f, via motifs %.2f (%.0f %%)\n", v,
              paste(sprintf("%.3f", e$gap$est), collapse = "/"), e$total_M1w["est"], e$sum["est"],
              100 * e$sum["est"] / e$total_M1w["est"])) }
cat("P08 terminé.\n")
