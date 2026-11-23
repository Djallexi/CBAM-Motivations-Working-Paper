# ==============================================================
# P02_heterogeneity.R — GENRE, PARENTALITÉ, ÂGE DU PLUS JEUNE ENFANT
#
#   * Genre : contribution de chaque motif à l'écart femmes - hommes
#     (écart de motif x effet du motif) ; l'effet des motifs par
#     genre est dans P09_robust_se.R (variance sandwich)
#   * Parents : contribution de chaque motif à l'écart parents -
#     non-parents, pères et mères séparément
#   * Âge du plus jeune enfant : AME sur le soutien (Models 1 et 2)
#     et écarts de motivation
#
# Les écarts de motif sont estimés avec les contrôles du Model 1w
# (socio + vague 1), l'effet des motifs avec le Model 2 : la
# décomposition compare deux modèles qui ne diffèrent que par les
# motivations.
#
# Sortie : out/P02.rds
# ==============================================================

if (!exists("fit_ppo")) source("P00_setup_data.R")
hr("P02. HÉTÉROGÉNÉITÉ")
t0 <- Sys.time()

RHS_1w <- SPEC$M1w
RES <- list()

# (a) écart de motif : MCO multivariée, HC2 ; L = termes pondérés
gap_motives <- function(d, rhs, L, mots = MOT_Z3) {
  m <- lm(as.formula(paste0("cbind(", paste(mots, collapse = ", "), ") ~ ",
                            paste(rhs, collapse = " + "))), data = d)
  V <- sandwich::vcovHC(m, type = "HC2"); B <- coef(m)
  # R écrit A:B ou B:A selon l'ordre des termes : on cherche par ensemble
  find1 <- function(v) { want <- sort(strsplit(v, ":", fixed = TRUE)[[1]])
    hit <- rownames(B)[vapply(strsplit(rownames(B), ":", fixed = TRUE),
                              function(p) identical(sort(p), want), TRUE)]
    stopifnot(length(hit) == 1); hit }
  nm <- sapply(L, function(l) find1(l$v)); w <- sapply(L, `[[`, "w")
  a <- sapply(mots, function(z) sum(w * B[nm, z]))
  C <- matrix(0, length(mots), nrow(V), dimnames = list(mots, rownames(V)))
  for (z in mots) for (i in seq_along(nm)) C[z, paste0(z, ":", nm[i])] <- w[i]
  list(a = a, V = C %*% V %*% t(C))
}
# (b) effet de +1 SD de chaque motif sur chaque catégorie
ame_motives <- function(m, ev, mots = MOT_Z3) {
  G <- ame_grid(ev, mots); delta_vec(m, ame_vecfun(m, G))
}
# a x b par motif et catégorie, plus la somme ; Sobel
contrib_ab <- function(gap, dvb) {
  a <- gap$a; b <- dvb$est; nz <- length(a); nk <- length(b) / nz; n <- nz * nk
  est <- numeric(n + nk); J <- matrix(0, n + nk, nz + n)
  for (j in seq_len(nz)) for (kk in seq_len(nk)) {
    r <- (j - 1) * nk + kk
    est[r] <- a[j] * b[r]; J[r, j] <- b[r]; J[r, nz + r] <- a[j]
    est[n + kk] <- est[n + kk] + est[r]; J[n + kk, j] <- b[r]; J[n + kk, nz + r] <- a[j]
  }
  Vt <- rbind(cbind(gap$V, matrix(0, nz, n)), cbind(matrix(0, n, nz), dvb$V))
  se <- sqrt(pmax(diag(J %*% Vt %*% t(J)), 0))
  out <- data.frame(est = est, se = se, p = 2 * pnorm(-abs(est / se)))
  sa <- sqrt(diag(gap$V))
  list(cc = lapply(setNames(seq_len(nz), names(a)), function(j) out[(j - 1) * nk + seq_len(nk), ]),
       sum = out[n + seq_len(nk), ],
       a = data.frame(est = a, se = sa, p = 2 * pnorm(-abs(a / sa)), row.names = names(a)))
}
# AME d'une binaire (0 -> 1), 5 catégories
ame_bin <- function(m, ev, v) {
  e1 <- ev; e1[[v]] <- 1; e0 <- ev; e0[[v]] <- 0
  dv <- delta_vec(m, function(th = NULL) { mm <- set_theta(m, th); 100 * (p_cat(mm, e1) - p_cat(mm, e0)) })
  contrast(dv, diag(5))
}

M1w <- fit_ppo(SPEC$M1w, datE)
M2  <- fit_ppo(SPEC$M2, datE)
DV_B <- ame_motives(M2, DS_E)                      # effets des motifs (Model 2)

# ==============================================================
# GENRE
# ==============================================================

RES$gender_total <- list(M1w = ame_bin(M1w, DS_E, "Genre"), M2 = ame_bin(M2, DS_E, "Genre"))
RES$gender_contrib <- contrib_ab(gap_motives(datE, RHS_1w, list(list(v = "Genre", w = 1))), DV_B)

# Effets des motifs par genre (Panel B de tab:gender_contribution) :
# variance sandwich, voir P09_robust_se.R
cat("Genre terminé :", format(Sys.time() - t0, digits = 3), "\n")

# ==============================================================
# PARENTS
# ==============================================================

RES$parent_total <- list(M1w = ame_bin(M1w, DS_E, "has_child"), M2 = ame_bin(M2, DS_E, "has_child"))
RES$parent_contrib <- contrib_ab(gap_motives(datE, RHS_1w, list(list(v = "has_child", w = 1))), DV_B)

RHS_A <- c(RHS_1w, "has_child:Genre")
M2I <- fit_ppo(c(SPEC$M2, "has_child:Genre"), datE)
L_P <- list(men = list(list(v = "has_child", w = 1)),
            women = list(list(v = "has_child", w = 1), list(v = "has_child:Genre", w = 1)))
RES$parent_by_gender <- lapply(c(men = 0, women = 1), function(g) {
  gl <- if (g == 0) "men" else "women"
  contrib_ab(gap_motives(datE, RHS_A, L_P[[gl]]), ame_motives(M2I, DS_E[DS_E$Genre == g, ]))
})
cat("Parents terminé :", format(Sys.time() - t0, digits = 3), "\n")

# ==============================================================
# ÂGE DU PLUS JEUNE ENFANT
# ==============================================================

STG <- c(S02 = "Youngest child 0--2", S35 = "Youngest child 3--5",
         S611 = "Youngest child 6--11", S12 = "Youngest child 12+")
add_stage <- function(d) d %>% mutate(
  S02 = as.integer(!is.na(youngest) & youngest <= 2),
  S35 = as.integer(!is.na(youngest) & youngest >= 3 & youngest <= 5),
  S611 = as.integer(!is.na(youngest) & youngest >= 6 & youngest <= 11),
  S12 = as.integer(!is.na(youngest) & youngest >= 12))
dS <- add_stage(datE); evS <- add_stage(DS_E)
RES$stage_n <- sapply(names(STG), function(s) sum(dS[[s]]))
SOC_NC <- setdiff(CTRL_T, "has_child")
stage_ame <- function(tt) {
  m <- fit_ppo(tt, dS)
  vars <- intersect(c("CBAM_w1", setdiff(SOCIO, "has_child"), MOT_Z3), tt)
  G <- ame_grid(evS, vars)
  for (s in names(STG)) { d0 <- evS; for (j in names(STG)) d0[[j]] <- 0L; d1 <- d0; d1[[s]] <- 1L
    G[[s]] <- list(d1 = d1, d0 = d0, div = 1) }
  dv <- delta_vec(m, ame_vecfun(m, G))
  allv <- names(G); K <- length(dv$est)
  Csup <- t(sapply(seq_along(allv), function(i) { r <- numeric(K); r[(i - 1) * 5 + 4:5] <- 1; r }))
  sup <- cbind(terme = allv, contrast(dv, Csup))
  # Égalité des quatre tranches (3 ddl) sur l'AME de soutien
  si <- match(names(STG), allv)
  D <- t(sapply(2:4, function(j) { r <- numeric(length(allv)); r[si[1]] <- 1; r[si[j]] <- -1; r }))
  e <- D %*% sup$est; Vs <- Csup %*% dv$V %*% t(Csup)
  W <- drop(t(e) %*% solve(D %*% Vs %*% t(D)) %*% e)
  list(sup = sup, p_eq = pchisq(W, 3, lower.tail = FALSE), mcf = mcf(m, dS), par = par_test(m, dS),
       N = nobs(m))
}
RES$stage <- list(M1 = stage_ame(c(SOC_NC, names(STG), if (M1_W1) "CBAM_w1", ACQ_T)),
                  M2 = stage_ame(c(SOC_NC, names(STG), "CBAM_w1", MOT_Z3, ACQ_T)))
RES$stage_mot <- lapply(setNames(MOT_Z3, MOT_Z3), function(z) {
  o <- ols_hc2(reformulate(c(SOC_NC, names(STG)), z), dS)
  V <- vcovHC(o$m, "HC2"); b <- coef(o$m)
  D <- t(sapply(2:4, function(j) { r <- setNames(numeric(length(b)), names(b))
    r[names(STG)[1]] <- 1; r[names(STG)[j]] <- -1; r }))
  e <- D %*% b; W <- drop(t(e) %*% solve(D %*% V %*% t(D)) %*% e)
  list(ct = o$ct[names(STG), ], p_eq = pchisq(W, 3, lower.tail = FALSE))
})

save_res(RES, "P02")
cat("\nP02 terminé en", format(Sys.time() - t0, digits = 3), "\n")
