# ==============================================================
# P07_causal.R — JUSQU'OÙ LES ASSOCIATIONS PEUVENT-ELLES ÊTRE CAUSALES ?
#
#   (1) Sensibilité aux facteurs omis (Cinelli et Hazlett 2020) sur
#       la version MCO du Model 2 : valeurs de robustesse, et part de
#       variance qu'expliquent les covariables observées les plus fortes
#   (2) Modèle croisé à deux vagues : motivations de vague 1 -> soutien
#       de vague 2, et soutien de vague 1 -> motivations de vague 2
#   (3) Effet d'ordre : en vague 1, la question CBAM précède les items
#       de protection ; en vague 2, elle les suit. Même spécification
#       en coupe dans les deux vagues.
#
# Sortie : out/P07.rds
# ==============================================================

if (!exists("fit_ppo")) source("P00_setup_data.R")
hr("P07. INTERPRÉTATION CAUSALE")
RES <- list()
d <- datE %>% mutate(cbam = as.numeric(CBAM2_ord))

# --------------------------------------------------------------
# (1) Cinelli et Hazlett (2020)
# --------------------------------------------------------------

rv <- function(t, df, q = 1, alpha = NULL) {
  f <- q * abs(t) / sqrt(df)
  if (!is.null(alpha)) f <- f - abs(qt(alpha / 2, df - 1)) / sqrt(df - 1)
  if (f <= 0) return(0)
  0.5 * (sqrt(f^4 + 4 * f^2) - f^2)
}
m <- lm(reformulate(SPEC$M2, "cbam"), data = d)
ct <- coeftest(m)   # erreurs classiques : les valeurs de robustesse de Cinelli-Hazlett sont définies ainsi (seule exception à HC2)
dfr <- m$df.residual
pr2 <- function(t) t^2 / (t^2 + dfr)     # R² partiel d'un régresseur avec le résultat
RES$sens <- bind_rows(lapply(MOT_Z3, function(z) {
  t <- ct[z, 3]
  data.frame(terme = z, est = ct[z, 1], t = t, r2_yd = pr2(t), rv = rv(t, dfr), rv05 = rv(t, dfr, alpha = 0.05))
}))
# Covariables de référence : R² partiel avec le résultat (sachant le reste)
# et avec chaque motivation (sachant les autres covariables)
BENCH <- c("CBAM_w1", "Genre", "Revenu", "Education")
RES$bench_y <- sapply(BENCH, function(b) pr2(ct[b, 3]))
RES$bench_d <- sapply(MOT_Z3, function(z) {
  md <- lm(reformulate(setdiff(SPEC$M2, z), z), data = d); cd <- coeftest(md)
  sapply(BENCH, function(b) { t <- cd[b, 3]; t^2 / (t^2 + md$df.residual) })
})
print(RES$sens, digits = 3); print(round(RES$bench_y, 4)); print(round(RES$bench_d, 4))

# --------------------------------------------------------------
# (2) Modèle croisé à deux vagues (unités : écarts-types)
# --------------------------------------------------------------

zs <- function(x) (x - mean(x)) / sd(x)
dc <- d %>% mutate(E1 = zs(EnvMean_w1), P1 = zs(ProtMean_w1), E2 = zs(EnvMean_w2), P2 = zs(ProtMean_w2),
                   C1 = zs(CBAM_w1), C2 = zs(cbam))
XC <- CTRL_T
cl <- list(
  support = ols_hc2(reformulate(c("E1", "P1", "C1", XC), "C2"), dc)$ct,
  env     = ols_hc2(reformulate(c("C1", "E1", "P1", XC), "E2"), dc)$ct,
  prot    = ols_hc2(reformulate(c("C1", "E1", "P1", XC), "P2"), dc)$ct)
RES$cross <- data.frame(
  path = c("Environment w1 -> support w2", "Trade protection w1 -> support w2",
           "Support w1 -> environment w2", "Support w1 -> trade protection w2",
           "Support w1 -> support w2", "Environment w1 -> environment w2", "Trade protection w1 -> trade protection w2"),
  est = c(cl$support["E1", 1], cl$support["P1", 1], cl$env["C1", 1], cl$prot["C1", 1],
          cl$support["C1", 1], cl$env["E1", 1], cl$prot["P1", 1]),
  se = c(cl$support["E1", 2], cl$support["P1", 2], cl$env["C1", 2], cl$prot["C1", 2],
         cl$support["C1", 2], cl$env["E1", 2], cl$prot["P1", 2]))
RES$cross$p <- 2 * pnorm(-abs(RES$cross$est / RES$cross$se))
# Test d'égalité des deux sens pour la protection et l'environnement
RES$cross_diff <- c(
  prot = (cl$support["P1", 1] - cl$prot["C1", 1]) / sqrt(cl$support["P1", 2]^2 + cl$prot["C1", 2]^2),
  env  = (cl$support["E1", 1] - cl$env["C1", 1]) / sqrt(cl$support["E1", 2]^2 + cl$env["C1", 2]^2))
print(RES$cross, digits = 3); print(RES$cross_diff)

# --------------------------------------------------------------
# (3) Effet d'ordre : même coupe dans les deux vagues
# --------------------------------------------------------------

o1 <- ols_hc2(reformulate(c("E1", "P1", XC), "C1"), dc)$ct
o2 <- ols_hc2(reformulate(c("E2", "P2", XC), "C2"), dc)$ct
RES$order <- data.frame(wave = c("Wave 1 (CBAM asked before the protection items)", "",
                                 "Wave 2 (CBAM asked after the protection items)", ""),
                        motive = c("Environment", "Trade protection", "Environment", "Trade protection"),
                        est = c(o1["E1", 1], o1["P1", 1], o2["E2", 1], o2["P2", 1]),
                        se = c(o1["E1", 2], o1["P1", 2], o2["E2", 2], o2["P2", 2]))
RES$order$p <- 2 * pnorm(-abs(RES$order$est / RES$order$se))
RES$order_ratio <- c(w1 = o1["P1", 1] / o1["E1", 1], w2 = o2["P2", 1] / o2["E2", 1])
print(RES$order, digits = 3); print(RES$order_ratio)

save_res(RES, "P07")
cat("P07 terminé.\n")
