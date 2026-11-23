# ==============================================================
# P01_main_models.R — MODÈLES PRINCIPAUX (Models 1, 1w, 2, 3, 4)
#
#   * AME par catégorie et sur P(soutien), méthode delta, deux
#     échantillons ; bootstrap paramétrique (400) en robustesse
#     pour l'échantillon restreint
#   * Coefficients par seuil, ajustement, test du parallélisme
#   * Progression de l'ajustement : socio -> + vague 1 -> + motifs,
#     et socio + motifs sans vague 1 (pour montrer que le saut ne
#     vient pas de la vague 1)
#   * MCO (HC2), Shapley, régressions des motifs (« first stage »)
#   * Probabilités prédites par niveau de motif (figures)
#
# Sortie : out/P01.rds
# ==============================================================

if (!exists("fit_ppo")) source("P00_setup_data.R")
hr("P01. MODÈLES PRINCIPAUX")
t0 <- Sys.time()

AME_VARS <- c("CBAM_w1", SOCIO, MOT_Z3, COSTS, TT3, ACQ_T)
MODS_E <- c("M1", "M1w", "M2", "M4")
MODS_M <- c("M1", "M1w", "M2", "M3", "M4")

run_models <- function(mods, d, ds, tag, boot = FALSE) {
  lapply(setNames(mods, mods), function(k) {
    m <- fit_ppo(SPEC[[k]], d, label = paste(tag, k))
    pt <- par_test(m, d)
    am <- ame_all(m, ds, AME_VARS, "delta")
    ab <- if (boot) ame_all(m, ds, AME_VARS, "boot", B = 400, seed = 20261024) else NULL
    cat(sprintf("%-10s %-4s n = %s | McFadden = %.3f | %s\n", tag, k, fmt_n(nobs(m)),
                mcf(m, d), format(Sys.time() - t0, digits = 3)))
    s <- summary(m)$coefficients; se <- sqrt(diag(theta_V(m)$V))[rownames(s)]   # sandwich
    list(N = nobs(m), ll = as.numeric(logLik(m)), mcf = mcf(m, d), par = pt,
         ame = am[c("cat", "sup")], boot = if (!is.null(ab)) ab[c("cat", "sup")],
         nboot = if (!is.null(ab)) ab$dv$n,
         coef = data.frame(name = rownames(s), est = -s[, 1], se = se,
                           p = 2 * pnorm(-abs(s[, 1] / se)), row.names = NULL))
  })
}

RES <- list()
RES$E <- run_models(MODS_E, datE, DS_E, "élargi")
RES$M <- run_models(MODS_M, datM, DS_M, "restreint", boot = TRUE)

# --------------------------------------------------------------
# Progression de l'ajustement (pseudo-R² et R² des MCO)
# --------------------------------------------------------------

PROG <- list(socio = CTRL_T, socio_w1 = c(CTRL_T, "CBAM_w1"),
             socio_mot = c(CTRL_T, MOT_Z3), full = c(CTRL_T, "CBAM_w1", MOT_Z3))
prog_fit <- function(d) sapply(PROG, function(tt) c(
  ppo = mcf(fit_ppo(tt, d), d),
  ols = summary(lm(reformulate(tt, "as.integer(CBAM_out)"), data = d))$r.squared))
RES$prog <- list(E = prog_fit(datE), M = prog_fit(datM))
print(lapply(RES$prog, round, 3))

# --------------------------------------------------------------
# MCO, HC2
# --------------------------------------------------------------

ols_tab <- function(mods, d) lapply(setNames(mods, mods), function(k) {
  o <- ols_hc2(reformulate(SPEC[[k]], "as.integer(CBAM_out)"), d)
  s <- summary(o$m)
  list(ct = o$ct, r2 = s$r.squared, ar2 = s$adj.r.squared, N = nobs(o$m))
})
RES$ols <- list(M = ols_tab(MODS_M, datM), E = ols_tab(MODS_E, datE))

# --------------------------------------------------------------
# Shapley sur les trois motifs, conditionnel à socio + vague 1
# --------------------------------------------------------------

shapley3 <- function(d, always, method, mots = MOT_Z3) {
  ll0 <- null_ll(d)
  fitv <- function(S) {
    tt <- c(always, S)
    if (method == "ols") return(summary(lm(reformulate(tt, "as.integer(CBAM_out)"), data = d))$r.squared)
    1 - as.numeric(logLik(fit_ppo(tt, d))) / ll0
  }
  k <- length(mots)
  subs <- c(list(character(0)), unlist(lapply(1:k, function(j) combn(mots, j, simplify = FALSE)),
                                       recursive = FALSE))
  key <- function(s) if (!length(s)) "0" else paste(sort(s), collapse = "|")
  V <- setNames(lapply(subs, fitv), sapply(subs, key))
  phi <- sapply(mots, function(b) {
    oth <- setdiff(mots, b); tot <- 0
    for (j in 0:length(oth)) {
      cmb <- if (j == 0) list(character(0)) else combn(oth, j, simplify = FALSE)
      w <- factorial(j) * factorial(k - j - 1) / factorial(k)
      for (S in cmb) tot <- tot + w * (V[[key(c(S, b))]] - V[[key(S)]])
    }
    tot
  })
  data.frame(terme = mots, phi = phi, part = 100 * phi / sum(phi), gain = sum(phi), base = V[["0"]])
}
ALWAYS <- c(CTRL_T, "CBAM_w1", ACQ_T)
RES$shap <- list(M = list(ols = shapley3(datM, ALWAYS, "ols"), ppo = shapley3(datM, ALWAYS, "ppo")),
                 E = list(ols = shapley3(datE, ALWAYS, "ols"), ppo = shapley3(datE, ALWAYS, "ppo")))
print(lapply(RES$shap, function(x) lapply(x, function(y) round(y$part, 1))))

# --------------------------------------------------------------
# Qui a quelles motivations ? MCO des motifs, HC2
# --------------------------------------------------------------

RES$first <- lapply(setNames(MOT_Z3, MOT_Z3), function(z) ols_hc2(reformulate(CTRL_T, z), datE)$ct)

# --------------------------------------------------------------
# Probabilités prédites par niveau de motif (Model 2)
# --------------------------------------------------------------

GRID <- seq(-2.5, 2.5, by = 0.25)
curves <- function(d, ds, B = 200) {
  m <- fit_ppo(SPEC$M2, d)
  G <- list(); for (z in MOT_Z3) for (v in GRID) { x <- ds; x[[z]] <- v; G[[paste(z, v, sep = "|")]] <- x }
  vec <- function(th = NULL) { mm <- set_theta(m, th); unlist(lapply(G, function(x) p_cat(mm, x))) }
  est <- vec(); bt <- boot_vec(m, vec, B, seed = 7)
  meta <- do.call(rbind, strsplit(names(G), "|", fixed = TRUE))
  data.frame(motif = rep(meta[, 1], each = 5), niveau = rep(as.numeric(meta[, 2]), each = 5),
             categorie = rep(CATS, length(G)), prob = 100 * est,
             se = 100 * apply(bt, 2, sd))
}
RES$curves <- list(E = curves(datE, DS_E), M = curves(datM, DS_M))

save_res(RES, "P01")
cat("\nP01 terminé en", format(Sys.time() - t0, digits = 3), "\n")
