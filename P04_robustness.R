# ==============================================================
# P04_robustness.R — ROBUSTESSE DES SCORES
#
#   * Scores construits sur tous les items candidats (Panel A),
#     ajout d'un score de mondialisation (Panel B), répondants
#     cohérents entre protection et mondialisation (Panel C)
#   * Profils à un seul motif
#   * Composition des échantillons (moyennes par étape de filtrage)
#   * Acquiescement : Model 2 + indice large / équilibré
#   * Item par item, pour les trois scores, et sous-ensembles
#     d'items de protection
#
# Sortie : out/P04.rds
# ==============================================================

if (!exists("fit_ppo")) source("P00_setup_data.R")
if (!exists("shapley3")) {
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
}
hr("P04. ROBUSTESSE")
t0 <- Sys.time()
RES <- list()
ALWAYS <- c(CTRL_T, "CBAM_w1", ACQ_T)
SUP_VARS <- c("CBAM_w1", SOCIO, MOT_Z3, "GlobalMean_z", COSTS, TT3, ACQ_T)

sup_only <- function(m, ds, vars) {
  vars <- intersect(vars, attr(m, "tt")); G <- ame_grid(ds, vars)
  vec <- function(th = NULL) { mm <- set_theta(m, th)
    vapply(G, function(g) 100 * sum((p_cat(mm, g$d1) - p_cat(mm, g$d0))[4:5]) / g$div, 0) }
  dv <- delta_vec(m, vec)
  data.frame(terme = vars, est = dv$est, se = sqrt(pmax(diag(dv$V), 0)),
             p = 2 * pnorm(-abs(dv$est / sqrt(pmax(diag(dv$V), 0)))))
}

# --------------------------------------------------------------
# A. Tous les candidats, mondialisation, répondants cohérents
# --------------------------------------------------------------

swap_scores <- function(d, full) {
  if (full) { d$EnvMean_z <- d$FullEnv_z; d$ProtMean_z <- d$FullProt_z; d$NormMean_z <- d$FullNorm_z }
  d
}
run4 <- function(dE, dM, extra = character(0), tag = "") {
  sp <- list(M1 = SPEC$M1, M2 = c(SPEC$M2, extra), M3 = c(SPEC$M3, extra), M4 = c(SPEC$M4, extra))
  lapply(setNames(names(sp), names(sp)), function(k) {
    d <- if (k == "M3") dM else dE
    ds <- d[sample(nrow(d), min(N_SUB, nrow(d))), ]; ds$CBAM_out <- NULL
    m <- fit_ppo(sp[[k]], d)
    cat(tag, k, "n =", nobs(m), "\n")
    list(ame = sup_only(m, ds, SUP_VARS), N = nobs(m), mcf = mcf(m, d), par = par_test(m, d),
         samp = if (k == "M3") "Restricted" else "Extended")
  })
}
set.seed(11)
RES$all_cand <- run4(swap_scores(datE, TRUE), swap_scores(datM, TRUE), tag = "Panel A")
RES$global   <- run4(datE, datM, "GlobalMean_z", tag = "Panel B")
# Répondants cohérents : protection et hostilité à la mondialisation
# du même côté de la moyenne. Un répondant qui acquiesce à tout est
# haut sur la protection et bas sur l'hostilité : il est exclu.
coh <- function(d) d[(d$ProtMean_z > 0 & d$GlobalMean_z > 0) | (d$ProtMean_z < 0 & d$GlobalMean_z < 0), ]
RES$coherent <- run4(coh(datE), coh(datM), "GlobalMean_z", tag = "Panel C")
RES$cor_prot_glob <- cor(datE$ProtMean_z, datE$GlobalMean_z)
cat("A terminé :", format(Sys.time() - t0, digits = 3), "\n")

# --------------------------------------------------------------
# B. Profils à un seul motif
# --------------------------------------------------------------

pr <- datE %>% transmute(E = EnvMean_z, P = ProtMean_z, N = NormMean_z, cbam = CBAM2_ord)
count_s <- function(s) c(env = sum(pr$E > s & pr$P < -s & pr$N < -s),
                         prot = sum(pr$P > s & pr$E < -s & pr$N < -s),
                         norm = sum(pr$N > s & pr$E < -s & pr$P < -s))
grid_s <- sapply(c(0, 0.25, 0.5, 0.75, 1), count_s)
S <- max(c(0, 0.25, 0.5, 0.75, 1)[apply(grid_s, 2, function(x) all(x >= 150))])
LEV <- c("Environmental only", "Protectionist only", "Normative only",
         "Motivated on all three", "Motivated on none", "Mixed")
pr$profil <- factor(with(pr, case_when(
  E > S & P < -S & N < -S ~ LEV[1], P > S & E < -S & N < -S ~ LEV[2],
  N > S & E < -S & P < -S ~ LEV[3], E > S & P > S & N > S ~ LEV[4],
  E < -S & P < -S & N < -S ~ LEV[5], TRUE ~ LEV[6])), levels = LEV)
RES$profiles <- list(S = S, grid = grid_s, tab = pr %>% group_by(profil) %>% summarise(
  n = n(), share = 100 * n() / nrow(pr), E = mean(E), P = mean(P), N = mean(N),
  mean = mean(cbam), se = sd(cbam) / sqrt(n()), sup = 100 * mean(cbam >= 4),
  opp = 100 * mean(cbam <= 2), .groups = "drop"),
  all = c(mean = mean(pr$cbam), sup = 100 * mean(pr$cbam >= 4), opp = 100 * mean(pr$cbam <= 2)),
  N = nrow(pr))

# --------------------------------------------------------------
# C. Composition des échantillons
# --------------------------------------------------------------

AV <- c("Genre", "Age_c", "Education", "Revenu", "has_child", "CBAM2_ord", "CBAM_w1", MOT_Z3)
RES$attr_means <- bind_rows(lapply(AV, function(v) {
  a <- base[[v]]; e <- datE[[v]]; r <- datM[[v]]
  data.frame(v = v, all = mean(a, na.rm = TRUE), ext = mean(e), res = mean(r),
             d_inc = mean(e) - mean(a, na.rm = TRUE), p_inc = t.test(a, e)$p.value,
             d_cost = mean(r) - mean(e), p_cost = t.test(e, r)$p.value)
}))

# --------------------------------------------------------------
# D. Acquiescement
# --------------------------------------------------------------

RES$acq_pairs <- sapply(ACQ_PAIRS, function(p) cor(base[[p[1]]], base[[p[2]]], use = "complete.obs"))
RES$acq_cor <- cor(datE[c("AcqBroad_z", "AcqPair_z", MOT_Z3)])
RES$acq <- lapply(c(none = NA, broad = "AcqBroad_z", pair = "AcqPair_z"), function(a) {
  tt <- SPEC$M2; alw <- ALWAYS; vars <- MOT_Z3
  if (!is.na(a)) { tt <- c(setdiff(tt, ACQ_T), a); alw <- c(setdiff(ALWAYS, ACQ_T), a); vars <- c(MOT_Z3, a) }
  m <- fit_ppo(tt, datE)
  list(ame = sup_only(m, DS_E, vars), shap = shapley3(datE, alw, "ppo"), mcf = mcf(m, datE))
})
cat("D terminé :", format(Sys.time() - t0, digits = 3), "\n")

# --------------------------------------------------------------
# E. Item par item (trois scores) et sous-ensembles de protection
# --------------------------------------------------------------

SCORE_OF <- c(Env = "EnvMean_z", Prot = "ProtMean_z", Norm = "NormMean_z")
VARIANTS <- c(
  lapply(setNames(ITEMS$Env, ITEMS$Env), function(i) list(s = "Env", items = i)),
  lapply(setNames(ITEMS$Prot, ITEMS$Prot), function(i) list(s = "Prot", items = i)),
  lapply(setNames(ITEMS$Norm, ITEMS$Norm), function(i) list(s = "Norm", items = i)),
  list(prot_no_tar = list(s = "Prot", items = c("Q42_3.y", "Q42_11.y", "Q42_13.y")),
       prot_no_q13 = list(s = "Prot", items = c("Q42_2.y", "Q42_3.y", "Q42_11.y", "Q42_12.y")),
       prot_core   = list(s = "Prot", items = c("Q42_3.y", "Q42_11.y"))))
RES$items <- lapply(VARIANTS, function(vv) {
  sc <- SCORE_OF[[vv$s]]
  x <- zE(raw_mean(base, vv$items))
  d <- datE; d[[sc]] <- x[base$in_E]
  ds <- DS_E; ds[[sc]] <- d[[sc]][match(DS_E$KEY, d$KEY)]
  m <- fit_ppo(SPEC$M2, d)
  out <- list(score = vv$s, items = vv$items, ame = sup_only(m, ds, MOT_Z3),
              shap = shapley3(d, ALWAYS, "ppo"), mcf = mcf(m, d),
              r_score = cor(d[[sc]], datE[[sc]]))
  cat(sprintf("%-12s %s AME %.2f | Shapley %.0f%% | %s\n", paste(vv$items, collapse = "+"), vv$s,
              out$ame$est[match(sc, out$ame$terme)], out$shap$part[match(sc, out$shap$terme)],
              format(Sys.time() - t0, digits = 3)))
  out
})

# Description des items : moyenne, écart-type, corrélation item-reste,
# corrélation avec les deux autres scores
RES$item_desc <- bind_rows(lapply(names(ITEMS), function(s) bind_rows(lapply(ITEMS[[s]], function(i) {
  own <- raw_mean(datE, setdiff(ITEMS[[s]], i))
  oth <- setdiff(names(ITEMS), s)
  data.frame(score = s, item = i, mean = mean(datE[[i]]), sd = sd(datE[[i]]),
             r_rest = cor(datE[[i]], own),
             r_o1 = cor(datE[[i]], raw_mean(datE, ITEMS[[oth[1]]])), o1 = oth[1],
             r_o2 = cor(datE[[i]], raw_mean(datE, ITEMS[[oth[2]]])), o2 = oth[2],
             r_cbam = cor(datE[[i]], datE$CBAM2_ord))
}))))
print(RES$item_desc, digits = 3)

save_res(RES, "P04")
cat("\nP04 terminé en", format(Sys.time() - t0, digits = 3), "\n")
