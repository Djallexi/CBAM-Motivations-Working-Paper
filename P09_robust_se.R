# ==============================================================
# P09_robust_se.R — ERREURS-TYPES ROBUSTES ET EN GRAPPES
#
# Ce que le papier rapporte (section « Robust and clustered standard
# errors » et annexe sur les tests multiples) :
#   A. Corrélation intra-classe du soutien dans chaque regroupement
#   B. tab:clustered : AME sur P(soutien), Models 2 et 4 (élargi) et
#      3 (restreint), avec la variance du papier (inverse de la
#      hessienne), le sandwich (White 1982) et le sandwich en grappes
#      (préfecture, commune, branche, profession), dans la même
#      méthode delta
#   C. Région et statut d'emploi, trop peu de grappes : wild cluster
#      bootstrap restreint (poids de Webb) sur la version MCO
#   D. Model 5 (cadrage x motif) avec variance sandwich : Panel B de
#      tab:frame_motive_cat, 45 cellules (Holm, BH, Romano-Wolf) et
#      9 tests joints de tab:frame_mht
#   E. Bootstrap par paires du Model 5 (199 tirages) : 9 tests joints
#   F. Genre x motif (Panel B de tab:gender_contribution) : effets par
#      genre avec variance sandwich et Wald robuste des interactions
#
# Sandwich : scores individuels = dérivée numérique de log P(y_i) ;
# V = c B (sum_g s_g s_g') B, B = inverse de la hessienne,
# c = N/(N-1) (robuste) ou G/(G-1) (grappes).
#
# Sortie : out/P09.rds (~30 min, dont ~12 pour le bootstrap)
# ==============================================================

if (!exists("fit_ppo")) source("P00_setup_data.R")
hr("P09. ERREURS-TYPES ROBUSTES ET EN GRAPPES")
t0 <- Sys.time(); RES <- list()
tick <- function(x) cat(sprintf("  %-30s %s\n", x, format(Sys.time() - t0, digits = 3)))
pz <- function(e, se) 2 * pnorm(-abs(e / se))

# --------------------------------------------------------------
# Grappes (codes JIS des préfectures : 1 = Hokkaido ... 47 = Okinawa)
# --------------------------------------------------------------
REGION <- as.character(cut(1:47, c(0, 1, 7, 14, 23, 30, 35, 39, 47),
                           labels = c("Hokkaido", "Tohoku", "Kanto", "Chubu", "Kinki",
                                      "Chugoku", "Shikoku", "Kyushu-Okinawa")))
add_cl <- function(d) {
  i <- match(d$KEY, num(RAW$w2$KEY)); stopifnot(!anyNA(i))
  pc <- num(as.character(d$prefecture)); ind <- num(RAW$w2$Q12[i]); occ <- num(RAW$w2$Q10[i])
  d$cl_pref   <- as.character(d$prefecture)
  d$cl_city   <- paste(pc, trimws(RAW$w2$QS3_2[i]))                  # commune déclarée
  d$cl_ind    <- ifelse(is.na(ind), "none", as.character(ind))       # Q12, branche
  d$cl_occ    <- ifelse(is.na(occ), "none", as.character(occ))       # Q10, profession
  d$cl_region <- REGION[pc]
  d$cl_emp    <- as.character(d$employment_status)
  d
}
datE <- add_cl(datE); datM <- add_cl(datM)
CL <- c(Prefecture = "cl_pref", Municipality = "cl_city", Industry = "cl_ind",
        Occupation = "cl_occ", Region = "cl_region", Employment = "cl_emp")

# --------------------------------------------------------------
# A. Corrélation intra-classe du soutien (estimateur ANOVA)
# --------------------------------------------------------------
icc <- function(x, g) {
  g <- factor(g); n <- length(x); k <- nlevels(g); ng <- tabulate(g)
  mg <- as.vector(rowsum(x, g)) / ng
  msb <- sum(ng * (mg - mean(x))^2) / (k - 1); msw <- sum((x - mg[as.integer(g)])^2) / (n - k)
  n0 <- (n - sum(ng^2) / n) / (k - 1)
  (msb - msw) / (msb + (n0 - 1) * msw)
}
RES$icc <- sapply(CL, function(v) c(G = length(unique(datE[[v]])), icc = icc(datE$CBAM2_ord, datE[[v]])))
print(round(RES$icc, 4))

# --------------------------------------------------------------
# Outils : scores, sandwich, jacobien des AME
# --------------------------------------------------------------
# Scores et bread (inverse de la hessienne) : outils de P00
sc_of <- function(m, d) list(S = ppo_scores(m, d), B = theta_V(m, "model")$V)
vs <- function(sc, g = NULL) v_sand(sc$S, sc$B, g)
# Probabilités moyennes par catégorie : comme p_cat() de P00, mais une
# seule prédiction sur les données empilées (une copie par modalité)
KEEP_V <- c(FE_VARS, SOCIO, "CBAM_w1", MOT_Z3, TT3, COSTS)
slim <- function(ds) ds[, intersect(names(ds), KEEP_V)]
p_cat_f <- function(m, d) {
  lv <- m$y.levels; n <- nrow(d)
  dd <- d[rep(seq_len(n), length(lv)), , drop = FALSE]
  dd$CBAM_out <- factor(rep(lv, each = n), levels = lv, ordered = TRUE)
  colMeans(matrix(predict(m, newdata = dd, type = "prob")$fit, n))
}
jac <- function(m, vec) {
  th <- theta_V(m, "model")$th; est <- vec(NULL)
  J <- do.call(cbind, parallel::mclapply(seq_along(th), function(q) {
    e <- 1e-4 * max(1, abs(th[q])); tp <- tm <- th; tp[q] <- tp[q] + e; tm[q] <- tm[q] - e
    (vec(tp) - vec(tm)) / (2 * e) }, mc.cores = NCORE))
  colnames(J) <- names(th)
  list(est = est, J = J)
}
cat_vec <- function(m, G) function(th = NULL) {          # AME par catégorie, en points
  mm <- set_theta(m, th)
  unlist(lapply(G, function(g) 100 * (p_cat_f(mm, g$d1) - p_cat_f(mm, g$d0)) / g$div))
}
cov_C <- function(jj, C, V) { CJ <- C %*% jj$J; nm <- colnames(jj$J); CJ %*% V[nm, nm] %*% t(CJ) }

# --------------------------------------------------------------
# B. tab:clustered
# --------------------------------------------------------------
SUP_VARS <- c("CBAM_w1", SOCIO, MOT_Z3, COSTS, TT3)
RUNS <- list(M2 = list(d = datE, ds = DS_E), M4 = list(d = datE, ds = DS_E), M3 = list(d = datM, ds = DS_M))
RES$sup <- bind_rows(lapply(names(RUNS), function(k) {
  r <- RUNS[[k]]; m <- fit_ppo(SPEC[[k]], r$d); sc <- sc_of(m, r$d)
  Vs <- c(list(Model = sc$B, HC = vs(sc)), lapply(CL[1:4], function(v) vs(sc, r$d[[v]])))
  vars <- intersect(SUP_VARS, attr(m, "tt"))
  jj <- jac(m, cat_vec(m, ame_grid(slim(r$ds), vars)))
  C <- t(sapply(seq_along(vars), function(i) { x <- numeric(5 * length(vars)); x[(i - 1) * 5 + 4:5] <- 1; x }))
  e <- drop(C %*% jj$est); tick(k)
  bind_rows(lapply(names(Vs), function(v) { se <- sqrt(diag(cov_C(jj, C, Vs[[v]])))
    data.frame(model = k, term = vars, V = v, est = e, se = se, p = pz(e, se)) }))
})) %>% group_by(model, term) %>%
  mutate(ratio = se / se[V == "Model"], flip = (p < .05) != (p[V == "Model"] < .05)) %>% ungroup()

# --------------------------------------------------------------
# C. Wild cluster bootstrap restreint (Webb), version MCO
# --------------------------------------------------------------
# Écrit sur les sommes par grappe (Roodman et al. 2019) : sous H0,
# b*_j = r'w et sum_{i in g} z_i u*_i = r_g w_g - (A w)_g.
WEBB <- c(-sqrt(1.5), -1, -sqrt(0.5), sqrt(0.5), 1, sqrt(1.5))
wcr <- function(X, y, g, j, XtXi, B = 1999, seed = 20261118) {
  g <- as.integer(factor(g)); G <- max(g); N <- nrow(X); K <- ncol(X)
  adj <- G / (G - 1) * (N - 1) / (N - K)
  z <- drop(X %*% XtXi[, j]); b <- sum(z * y); u <- drop(y - X %*% (XtXi %*% crossprod(X, y)))
  t_obs <- b / sqrt(adj * sum(rowsum(z * u, g)^2))
  ur <- lm.fit(X[, -j, drop = FALSE], y)$residuals
  r <- drop(rowsum(z * ur, g)); A <- rowsum(X * z, g) %*% XtXi %*% t(rowsum(X * ur, g))
  set.seed(seed); W <- matrix(sample(WEBB, G * B, replace = TRUE), G, B)
  t_b <- colSums(r * W) / sqrt(adj * colSums((r * W - A %*% W)^2))
  mean(abs(t_b) >= abs(t_obs))
}
wild <- function(spec, d, vars) {
  m <- lm(reformulate(spec, "CBAM2_ord"), data = d); stopifnot(nobs(m) == nrow(d))
  X <- model.matrix(m)[, !is.na(coef(m)), drop = FALSE]; XtXi <- solve(crossprod(X)); b <- coef(m)[vars]
  out <- data.frame(term = vars, est = b, p_hc2 = pz(b, sqrt(diag(sandwich::vcovHC(m, type = "HC2"))[vars])))
  for (k in c("Region", "Employment"))
    out[[paste0("p_wild_", k)]] <- sapply(match(vars, colnames(X)), function(j) wcr(X, d$CBAM2_ord, d[[CL[[k]]]], j, XtXi))
  out
}
RES$wild <- bind_rows(wild(SPEC$M4, datE, c("CBAM_w1", SOCIO, MOT_Z3, TT3)), wild(SPEC$M3, datM, COSTS))
tick("wild bootstrap")

# --------------------------------------------------------------
# D. Model 5 avec variance sandwich
# --------------------------------------------------------------
M5 <- fit_ppo(SPEC$M5, datE); sc5 <- sc_of(M5, datE)
V5 <- list(Model = sc5$B, HC = vs(sc5))
set_arm <- function(d, a) { for (j in TT3) d[[j]] <- 0L; if (a != "ctrl") d[[a]] <- 1L; d }
GC <- list()
for (mz in MOT_Z3) for (a in c("ctrl", TT3)) {
  d <- set_arm(slim(DS_E), a); d1 <- d; d1[[mz]] <- d1[[mz]] + H; d0 <- d; d0[[mz]] <- d0[[mz]] - H
  GC[[paste(a, mz, sep = "|")]] <- list(d1 = d1, d0 = d0, div = 2 * H)
}
idx <- function(a, mz) (match(paste(a, mz, sep = "|"), names(GC)) - 1) * 5 + 1:5
jj5 <- jac(M5, cat_vec(M5, GC)); tick("Model 5")
# Lignes : contrôle (15) puis écarts au contrôle (45)
rows <- rbind(expand.grid(k = 1:5, a = "ctrl", m = MOT_Z3, stringsAsFactors = FALSE),
              expand.grid(k = 1:5, a = TT3, m = MOT_Z3, stringsAsFactors = FALSE))
C60 <- t(sapply(seq_len(nrow(rows)), function(r) { v <- numeric(5 * length(GC))
  v[idx(rows$a[r], rows$m[r])[rows$k[r]]] <- 1
  if (rows$a[r] != "ctrl") v[idx("ctrl", rows$m[r])[rows$k[r]]] <- -1; v }))
est60 <- drop(C60 %*% jj5$est); S60 <- lapply(V5, function(V) cov_C(jj5, C60, V))
RES$panelB <- cbind(rows, est = est60, se_model = sqrt(diag(S60$Model)), se_hc = sqrt(diag(S60$HC))) %>%
  mutate(p_model = pz(est, se_model), p_hc = pz(est, se_hc))
RES$m5_N <- nobs(M5)

# 45 cellules : Holm, BH, Romano-Wolf (500 tirages de la loi sandwich)
romano_wolf <- function(est, se, draws) {
  t_obs <- abs(est / se); t_bt <- abs(sweep(draws, 2, est) / rep(se, each = nrow(draws)))
  o <- order(t_obs, decreasing = TRUE); p <- numeric(length(est))
  for (j in seq_along(o)) p[o[j]] <- mean(apply(t_bt[, o[j:length(o)], drop = FALSE], 1, max) >= t_obs[o[j]])
  p[o] <- cummax(p[o]); p
}
i45 <- which(rows$a != "ctrl"); cells <- RES$panelB[i45, ]
set.seed(20261024); D45 <- MASS::mvrnorm(500, cells$est, S60$HC[i45, i45])
RES$cells <- cells %>% mutate(p_holm = p.adjust(p_hc, "holm"), p_bh = p.adjust(p_hc, "BH"),
                              p_rw = romano_wolf(est, se_hc, D45))
# 9 tests joints (4 premières catégories : les 5 somment à 0)
RES$joint9 <- bind_rows(lapply(MOT_Z3, function(mz) bind_rows(lapply(TT3, function(a) {
  ii <- i45[rows$m[i45] == mz & rows$a[i45] == a & rows$k[i45] <= 4]; e <- est60[ii]
  w <- sapply(S60, function(S) drop(t(e) %*% solve(S[ii, ii]) %*% e))
  data.frame(m = mz, a = a, W_model = w[["Model"]], W_hc = w[["HC"]])
})))) %>% mutate(p_model = pchisq(W_model, 4, lower.tail = FALSE), p_hc = pchisq(W_hc, 4, lower.tail = FALSE),
                 holm_hc = p.adjust(p_hc, "holm"), bh_hc = p.adjust(p_hc, "BH"),
                 holm_model = p.adjust(p_model, "holm"), bh_model = p.adjust(p_model, "BH"))
rm(sc5, jj5); invisible(gc())

# --------------------------------------------------------------
# E. Bootstrap par paires du Model 5 (répondants tirés avec remise)
# --------------------------------------------------------------
cells45 <- expand.grid(k = 1:5, a = TT3, m = MOT_Z3, stringsAsFactors = FALSE)
diff45 <- function(m) {
  v <- unlist(lapply(GC, function(g) 100 * (p_cat_f(m, g$d1) - p_cat_f(m, g$d0)) / g$div))
  vapply(seq_len(nrow(cells45)), function(r)
    v[idx(cells45$a[r], cells45$m[r])[cells45$k[r]]] - v[idx("ctrl", cells45$m[r])[cells45$k[r]]], 0)
}
dB <- datE[, c("CBAM_out", FE_VARS, SOCIO, "CBAM_w1", MOT_Z3, TT3)]
e45 <- diff45(M5)
BT <- do.call(rbind, parallel::mclapply(1:199, function(b) {
  set.seed(20261118 + b); d <- dB[sample(nrow(dB), replace = TRUE), ]
  d$prefecture <- droplevels(d$prefecture); d$employment_status <- droplevels(d$employment_status)
  r <- try(diff45(fit_ppo(SPEC$M5, d)), silent = TRUE)
  if (inherits(r, "try-error")) rep(NA_real_, nrow(cells45)) else r
}, mc.cores = NCORE))
BT <- BT[complete.cases(BT), , drop = FALSE]
RES$boot_joint <- bind_rows(lapply(MOT_Z3, function(mz) bind_rows(lapply(TT3, function(a) {
  ii <- which(cells45$m == mz & cells45$a == a & cells45$k <= 4)
  W <- drop(t(e45[ii]) %*% solve(cov(BT[, ii])) %*% e45[ii])
  data.frame(m = mz, a = a, W = W, p = pchisq(W, 4, lower.tail = FALSE))
})))) %>% mutate(p_holm = p.adjust(p, "holm"), p_bh = p.adjust(p, "BH"))
RES$boot_n <- nrow(BT); tick(sprintf("bootstrap (%d tirages)", nrow(BT)))
rm(M5, BT); invisible(gc())

# --------------------------------------------------------------
# F. Genre x motif avec variance sandwich
# --------------------------------------------------------------
M2  <- fit_ppo(SPEC$M2, datE)
M_S <- fit_ppo(c(SPEC$M2, paste0("Genre:", MOT_Z3)), datE)
scS <- sc_of(M_S, datE); VS <- list(Model = scS$B, HC = vs(scS))
ix <- grep("Genre:", colnames(scS$S), value = TRUE); b_ix <- theta_V(M_S, "model")$th[ix]
LR <- 2 * (as.numeric(logLik(M_S)) - as.numeric(logLik(M2)))
W  <- drop(t(b_ix) %*% solve(VS$HC[ix, ix]) %*% b_ix)
RES$gender_test <- c(LR = LR, p_LR = pchisq(LR, length(ix), lower.tail = FALSE),
                     W = W, p_W = pchisq(W, length(ix), lower.tail = FALSE), df = length(ix))
G_S <- list()
for (z in MOT_Z3) for (g in c(0, 1)) {
  e <- slim(DS_E)[DS_E$Genre == g, ]; d1 <- e; d1[[z]] <- d1[[z]] + H; d0 <- e; d0[[z]] <- d0[[z]] - H
  G_S[[length(G_S) + 1]] <- list(d1 = d1, d0 = d0, div = 2 * H)
}
jjS <- jac(M_S, cat_vec(M_S, G_S)); tick("genre")
W_ROW <- list(Men = c(1, 0), Women = c(0, 1), Difference = c(-1, 1))
RES$gender_rows <- bind_rows(lapply(seq_along(MOT_Z3), function(j) bind_rows(lapply(names(W_ROW), function(r) {
  C <- matrix(0, 5, length(jjS$est)); s <- 10 * (j - 1)
  for (kk in 1:5) { C[kk, s + kk] <- W_ROW[[r]][1]; C[kk, s + 5 + kk] <- W_ROW[[r]][2] }
  e <- drop(C %*% jjS$est)
  data.frame(m = MOT_Z3[j], row = r, k = 1:5, est = e, se_model = sqrt(diag(cov_C(jjS, C, VS$Model))),
             se_hc = sqrt(diag(cov_C(jjS, C, VS$HC))))
})))) %>% mutate(p_model = pz(est, se_model), p_hc = pz(est, se_hc))

save_res(RES, "P09")

# --------------------------------------------------------------
# Résumé : les chiffres cités dans le texte
# --------------------------------------------------------------
main <- RES$sup %>% filter(V != "Model", (model == "M2" & term %in% c("CBAM_w1", SOCIO, MOT_Z3)) |
                             (model == "M3" & term %in% COSTS) | (model == "M4" & term %in% TT3))
cat("\nRobuste / papier, écart max :", round(max(abs(main$ratio[main$V == "HC"] - 1)), 3),
    "| préfecture / papier (prot., coop.) :",
    round(main$ratio[main$V == "Prefecture" & main$term %in% MOT_Z3[2:3]], 2),
    "| significativité perdue à 5 % :", sum(main$flip & main$p > .05), "\n")
cat("Wild bootstrap, p max des effets significatifs en HC2 :",
    round(max(unlist(RES$wild[RES$wild$p_hc2 < .05, c("p_wild_Region", "p_wild_Employment")])), 3), "\n")
r5 <- RES$panelB$se_hc / RES$panelB$se_model
cat("Model 5, se robuste / se papier : max", round(max(r5), 2), "médiane", round(median(r5), 2), "\n\n")
print(RES$joint9 %>% select(m, a, W_hc, p_hc, holm_hc, bh_hc, holm_model), digits = 3, row.names = FALSE)
print(RES$boot_joint, digits = 3, row.names = FALSE)
cat("\nCellules : min Holm", round(min(RES$cells$p_holm), 3), "| min BH", round(min(RES$cells$p_bh), 3),
    "| min RW", round(min(RES$cells$p_rw), 3), "\n")
print(round(RES$gender_test, 4))
cat("\nP09 terminé en", format(Sys.time() - t0, digits = 3), "\n")
