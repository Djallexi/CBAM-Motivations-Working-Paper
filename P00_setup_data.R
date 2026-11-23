# ==============================================================
# P00_setup_data.R — DONNÉES, SCORES ET OUTILS COMMUNS
#
# Pipeline complet du papier, de l'Excel brut aux tables. Ce script
# est sourcé en tête de tous les autres (P01 à P05).
#
# CHOIX DU PAPIER (version d'octobre 2026)
#   * Scores de motivation : moyenne des items bruts (1-5), puis
#     standardisation sur l'échantillon élargi (9 163) : une unité
#     = un écart-type dans l'échantillon d'estimation. Les mêmes
#     valeurs sont reportées dans l'échantillon restreint.
#     ZSCALE = "pipeline" reproduit l'ancienne construction
#     (moyenne des items standardisés, sans re-standardiser).
#   * Model 1 = socio-démographie seule ; Model 1w = + soutien de
#     vague 1 ; Model 2 = + motivations. M1_W1 = TRUE restaure
#     l'ancien Model 1 (avec vague 1).
#   * Bras : QGROUP 1 = contrôle, 2 = env., 3 = prot., 4 = coop.
#   * ACQ_IN_ALL = TRUE ajoute l'indice d'acquiescement équilibré à
#     tous les modèles de soutien (par défaut : robustesse seule).
#   * Inférence : variance sandwich (White 1982) pour tous les probits
#     ordonnés (VCOV_PPO = "model" pour l'inverse de la hessienne),
#     HC2 pour tous les MCO.
# ==============================================================

suppressMessages({
  library(dplyr); library(tidyr); library(readxl); library(ordinal)
  library(sandwich); library(lmtest)
  library(MASS, warn.conflicts = FALSE)
})
select <- dplyr::select

if (!exists("ZSCALE"))     ZSCALE     <- "sd"      # "sd" ou "pipeline"
if (!exists("M1_W1"))      M1_W1      <- FALSE     # TRUE = ancien Model 1
if (!exists("ACQ_IN_ALL")) ACQ_IN_ALL <- FALSE
if (!exists("VCOV_PPO"))   VCOV_PPO   <- "sandwich"  # ou "model" (inverse de la hessienne)
NCORE <- if (.Platform$OS.type == "unix") parallel::detectCores() else 1
if (!exists("DATA_DIR"))   DATA_DIR   <- "../data"
if (!exists("OUT_DIR"))    OUT_DIR    <- "../out"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

F_W1 <- file.path(DATA_DIR, "2024Feb Survery enUS.xlsx")   # vague 1, terrain mars 2025
F_W2 <- file.path(DATA_DIR, "2025Mar Survery enUS.xlsx")   # vague 2, terrain mars 2026

num <- function(x) suppressWarnings(as.numeric(as.character(x)))
fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")
hr <- function(x) cat("\n", strrep("=", 62), "\n", x, "\n", strrep("=", 62), "\n", sep = "")

# ==============================================================
# 1. LECTURE (avec cache)
# ==============================================================

CACHE <- file.path(OUT_DIR, "raw_cache.rds")
if (file.exists(CACHE)) {
  RAW <- readRDS(CACHE)
} else {
  # Noms en double (Q42_1 deux fois en vague 2) : suffixe de position
  read_pos <- function(f, sheet) {
    d <- read_excel(f, sheet = sheet, col_types = "text", .name_repair = "minimal")
    nm <- trimws(names(d)); dup <- duplicated(nm)
    nm[dup] <- paste0(nm[dup], "__", which(dup))
    names(d) <- nm
    as.data.frame(d)
  }
  RAW <- list(w1 = read_pos(F_W1, "Data"), w2 = read_pos(F_W2, "data"))
  saveRDS(RAW, CACHE)
}
w1 <- RAW$w1; w2 <- RAW$w2
stopifnot(nrow(w1) == 18470, nrow(w2) == 12092,
          all(c("Q42_1__350", "Q42_2__351", "Q42_3__352", "Q3_2__18") %in% names(w2)))

# ==============================================================
# 2. CONSTRUCTION DES VARIABLES
# ==============================================================

# Vague 1 : bloc Q42 décalé d'un rang (la question CBAM est Q42_1)
W1 <- data.frame(
  KEY_2024 = num(w1$KEY), CBAM_w1 = num(w1$Q42_1),
  Q41_1.x = num(w1$Q41_1), Q41_2.x = num(w1$Q41_2),
  Q42_3.x = num(w1$Q42_3), Q42_4.x = num(w1$Q42_4), Q42_12.x = num(w1$Q42_12),
  Q42_13.x = num(w1$Q42_13), Q42_14.x = num(w1$Q42_14))

ITEMS_W2 <- c(paste0("Q34_", 1:12), paste0("Q35_", 1:13),
              paste0("Q41_", 1:9), paste0("Q42_", 1:13))
W2 <- w2[, c("KEY", "KEY_2024", ITEMS_W2)]
W2[] <- lapply(W2, num)
names(W2)[match(ITEMS_W2, names(W2))] <- ifelse(grepl("^Q41_[7-9]$", ITEMS_W2),
                                               ITEMS_W2, paste0(ITEMS_W2, ".y"))

# Âge du plus jeune enfant au moment de la vague 2 (mars 2026)
child_age <- sapply(1:5, function(k) {
  y <- num(w2[[sprintf("Q3_3_%d_1", k)]]); m <- num(w2[[sprintf("Q3_3_%d_2", k)]])
  2026 - y - ifelse(!is.na(m) & m > 3, 1, 0)
})
youngest <- suppressWarnings(apply(child_age, 1, function(a) if (all(is.na(a))) NA else min(a, na.rm = TRUE)))

W2 <- W2 %>% mutate(
  Genre = as.integer(num(w2$QS1) == 2),
  Age = num(w2$QS2_1),
  Education = num(w2$QS4),
  Revenu = ifelse(num(w2$Q8) %in% 1:13, num(w2$Q8), NA),          # 14 = ne sait pas
  n_child = num(w2$Q3_2__18),
  has_child = as.integer(!is.na(n_child) & n_child > 0),
  youngest = youngest,
  employment_status = factor(num(w2$QS5)),
  prefecture = factor(num(w2$QS3_1)),
  CBAM2_ord = num(w2$Q42_1__350),
  CostExp = ifelse(num(w2$Q42_2__351) %in% 1:5, num(w2$Q42_2__351), NA),  # 6 = pas sûr
  CostConcern = num(w2$Q42_3__352),
  QGROUP = num(w2$QGROUP),
  arm = factor(c("Controle", "Env", "Prot", "Norm")[QGROUP],
               levels = c("Controle", "Env", "Prot", "Norm")),
  T_Env = as.integer(arm == "Env"), T_Prot = as.integer(arm == "Prot"),
  T_Norm = as.integer(arm == "Norm"))

M <- left_join(W2, W1, by = "KEY_2024")

# Straight-liners : écart-type nul sur les 18 candidats de l'EFA et
# la question CBAM (19 items) — reproduit les 1 772 exclus du papier
SL_ITEMS <- c("Q34_10.y", "Q41_1.y", "Q41_2.y", "Q34_12.y", "Q35_6.y", "Q41_3.y",
              "Q41_4.y", "Q41_5.y", "Q41_6.y", "Q42_1.y", "Q42_2.y", "Q42_3.y",
              "Q42_11.y", "Q42_12.y", "Q42_13.y", "Q41_7", "Q41_8", "Q41_9")
sdv <- apply(cbind(as.matrix(M[SL_ITEMS]), M$CBAM2_ord), 1, sd, na.rm = TRUE)
MergedSurveyRaw <- M
base <- M[!(sdv == 0 & !is.na(sdv)), ]

# ==============================================================
# 3. ITEMS ET SCORES
# ==============================================================

ITEMS <- list(
  Env  = c("Q41_1.y", "Q41_2.y"),
  Prot = c("Q42_2.y", "Q42_3.y", "Q42_11.y", "Q42_12.y", "Q42_13.y"),
  Norm = c("Q41_7", "Q41_8", "Q41_9"))
ENV_W1  <- c("Q41_1.x", "Q41_2.x")
PROT_W1 <- c("Q42_3.x", "Q42_4.x", "Q42_12.x", "Q42_13.x", "Q42_14.x")
REV_ITEMS <- c("Q41_3.y", "Q41_5.y", "Q41_6.y", "Q42_1.y")       # sens « ouverture »
for (v in REV_ITEMS) base[[paste0(v, "r")]] <- 6 - base[[v]]

# Tous les candidats de l'EFA (robustesse), items d'ouverture inversés
ITEMS_FULL <- list(
  Env  = c("Q34_10.y", "Q41_1.y", "Q41_2.y"),
  Prot = c("Q34_12.y", "Q35_6.y", "Q41_3.yr", "Q41_4.y", "Q41_5.yr", "Q41_6.yr",
           "Q42_1.yr", "Q42_2.y", "Q42_3.y", "Q42_11.y", "Q42_12.y", "Q42_13.y"),
  Norm = c("Q41_7", "Q41_8", "Q41_9"))
ITEMS_GLOB <- c("Q41_5.yr", "Q41_6.yr")       # hostilité à la mondialisation

# Acquiescement : aucun item commun avec les candidats de l'EFA ni la
# question CBAM. Large = tous les items d'accord restants ; équilibré
# = trois paires d'énoncés opposés.
EFA_POOL  <- c("Q34_10", "Q34_12", "Q35_6", paste0("Q41_", 1:9), "Q42_1", "Q42_2",
               "Q42_3", "Q42_11", "Q42_12", "Q42_13")
ACQ_BROAD <- paste0(setdiff(c(paste0("Q34_", 1:12), paste0("Q35_", 1:13),
                              paste0("Q42_", 4:10)), EFA_POOL), ".y")
ACQ_PAIRS <- list(c("Q35_7.y", "Q35_8.y"), c("Q35_9.y", "Q35_10.y"),
                  c("Q34_6.y", "Q34_7.y"))

raw_mean <- function(d, items) rowMeans(as.matrix(d[items]))
base <- base %>% mutate(
  EnvMean_w2 = raw_mean(., ITEMS$Env), ProtMean_w2 = raw_mean(., ITEMS$Prot),
  NormMean_w2 = raw_mean(., ITEMS$Norm),
  EnvMean_w1 = raw_mean(., ENV_W1), ProtMean_w1 = raw_mean(., PROT_W1),
  GlobMean_w2 = raw_mean(., ITEMS_GLOB),
  AcqBroad = raw_mean(., ACQ_BROAD), AcqPair = raw_mean(., unlist(ACQ_PAIRS)),
  FullEnv = raw_mean(., ITEMS_FULL$Env), FullProt = raw_mean(., ITEMS_FULL$Prot),
  FullNorm = raw_mean(., ITEMS_FULL$Norm))

# Échantillon élargi (Models 1, 2 et 4) et restreint (Model 3)
keep_E <- with(base, !is.na(Revenu) & !is.na(Genre) & !is.na(Age) & !is.na(Education) &
                 !is.na(has_child) & !is.na(CBAM2_ord) & !is.na(CBAM_w1) &
                 !is.na(EnvMean_w2) & !is.na(ProtMean_w2) & !is.na(NormMean_w2))
base$in_E <- keep_E
base$in_M <- keep_E & !is.na(base$CostExp) & !is.na(base$CostConcern)

# Standardisation : moyenne et écart-type de l'échantillon élargi,
# appliqués à toutes les lignes de base (donc aussi au restreint)
zE <- function(x) {
  if (ZSCALE == "pipeline") return((x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE))
  (x - mean(x[base$in_E])) / sd(x[base$in_E])
}
zE_items <- function(items) {          # ancienne construction (ZSCALE = "pipeline")
  Z <- sapply(items, function(v) (base[[v]] - mean(base[[v]], na.rm = TRUE)) /
                sd(base[[v]], na.rm = TRUE))
  rowMeans(Z)
}
score_z <- function(items, raw) if (ZSCALE == "pipeline") zE_items(items) else zE(raw)

base$EnvMean_z  <- score_z(ITEMS$Env,  base$EnvMean_w2)
base$ProtMean_z <- score_z(ITEMS$Prot, base$ProtMean_w2)
base$NormMean_z <- score_z(ITEMS$Norm, base$NormMean_w2)
base$GlobalMean_z <- zE(base$GlobMean_w2)
base$AcqBroad_z <- zE(base$AcqBroad)
base$AcqPair_z  <- zE(base$AcqPair)
base$FullEnv_z  <- zE(base$FullEnv); base$FullProt_z <- zE(base$FullProt)
base$FullNorm_z <- zE(base$FullNorm)
base$Age_c <- base$Age - mean(base$Age, na.rm = TRUE)

datE <- base[base$in_E, ] %>% mutate(CBAM_out = ordered(CBAM2_ord))
datM <- base[base$in_M, ] %>% mutate(CBAM_out = ordered(CBAM2_ord))
stopifnot(nrow(base) == 10320, nrow(datE) == 9163, nrow(datM) == 5755)
cat(sprintf("base %s | élargi %s | restreint %s | ZSCALE = %s | M1 avec vague 1 = %s\n",
            fmt_n(nrow(base)), fmt_n(nrow(datE)), fmt_n(nrow(datM)), ZSCALE, M1_W1))

# ==============================================================
# 4. SPÉCIFICATIONS
# ==============================================================

FE_VARS <- c("employment_status", "prefecture")
SOCIO   <- c("Genre", "Age_c", "Education", "Revenu", "has_child")
CTRL_T  <- c(SOCIO, FE_VARS)
MOT_Z3  <- c("EnvMean_z", "ProtMean_z", "NormMean_z")
TT3     <- c("T_Env", "T_Prot", "T_Norm")
COSTS   <- c("CostConcern", "CostExp")
ACQ_T   <- if (ACQ_IN_ALL) "AcqPair_z" else character(0)
IX9     <- as.vector(outer(TT3, MOT_Z3, paste, sep = ":"))
CATS    <- c("Strongly oppose", "Oppose", "Neutral", "Support", "Strongly support")
VARS_BIN <- c("Genre", "has_child", TT3)

SPEC <- list(
  M1  = c(CTRL_T, if (M1_W1) "CBAM_w1", ACQ_T),
  M1w = c(CTRL_T, "CBAM_w1", ACQ_T),
  M2  = c(CTRL_T, "CBAM_w1", MOT_Z3, ACQ_T),
  M3  = c(CTRL_T, "CBAM_w1", MOT_Z3, COSTS, ACQ_T),
  M4  = c(CTRL_T, "CBAM_w1", MOT_Z3, TT3, ACQ_T),
  M5  = c(CTRL_T, "CBAM_w1", MOT_Z3, TT3, IX9, ACQ_T))

LAB <- c(CBAM_w1 = "CBAM support, wave 1", Genre = "Female", Age_c = "Age",
         Education = "Education", Revenu = "Income", has_child = "Has child",
         EnvMean_z = "Environment", ProtMean_z = "Trade protection",
         NormMean_z = "Cooperation and fairness", GlobalMean_z = "Globalisation",
         AcqPair_z = "Acquiescence (balanced)", AcqBroad_z = "Acquiescence (broad)",
         CostConcern = "Cost concern", CostExp = "Expected cost",
         T_Env = "Environmental frame", T_Prot = "Protectionist frame",
         T_Norm = "Cooperation/fairness frame")

# ==============================================================
# 5. OUTILS D'ESTIMATION
# ==============================================================

# Probit ordonné partiel : tout relâché sauf les effets fixes
fit_ppo <- function(tt, d, y = "CBAM_out", label = "") {
  nom <- setdiff(tt, FE_VARS)
  fe  <- intersect(tt, FE_VARS)
  loc <- as.formula(paste(y, "~", if (length(fe)) paste(fe, collapse = " + ") else "1"))
  m <- try(clm(loc, nominal = as.formula(paste("~", paste(nom, collapse = " + "))),
               data = d, link = "probit"), silent = TRUE)
  if (inherits(m, "try-error"))
    stop(label, " : probit partiel non convergent — ", conditionMessage(attr(m, "condition")))
  attr(m, "tt") <- tt; attr(m, "data") <- d; attr(m, "cache") <- new.env()
  m
}
fit_std <- function(tt, d, y = "CBAM_out")
  clm(as.formula(paste(y, "~", paste(tt, collapse = " + "))), data = d, link = "probit")
null_ll <- function(d, y = "CBAM_out")
  as.numeric(logLik(clm(as.formula(paste(y, "~ 1")), data = d, link = "probit")))
mcf <- function(m, d) 1 - as.numeric(logLik(m)) / null_ll(d)
par_test <- function(m, d) {
  ms <- fit_std(attr(m, "tt"), d)
  lr <- 2 * (as.numeric(logLik(m)) - as.numeric(logLik(ms)))
  df <- length(coef(m)) - length(coef(ms))
  c(LR = lr, df = df, p = pchisq(lr, df, lower.tail = FALSE))
}

set_theta <- function(m, th) {
  if (is.null(th)) return(m)
  a <- intersect(names(m$alpha), names(th)); b <- intersect(names(m$beta), names(th))
  m$alpha[a] <- th[a]; if (length(b)) m$beta[b] <- th[b]
  m$coefficients <- c(m$alpha, m$beta); m
}
# Contribution de chaque répondant au score : dérivée numérique de
# log P(y_i | x_i) par rapport à chaque paramètre
ppo_scores <- function(m, d = attr(m, "data")) {
  th <- c(m$alpha, m$beta); th <- th[intersect(names(th), rownames(vcov(m)))]
  lli <- function(t) log(predict(set_theta(m, t), newdata = d, type = "prob")$fit)
  stopifnot(abs(sum(lli(NULL)) - as.numeric(logLik(m))) < 1e-4)
  S <- do.call(cbind, parallel::mclapply(seq_along(th), function(q) {
    e <- 1e-5 * max(1, abs(th[q])); tp <- tm <- th; tp[q] <- tp[q] + e; tm[q] <- tm[q] - e
    (lli(tp) - lli(tm)) / (2 * e) }, mc.cores = NCORE))
  colnames(S) <- names(th); S
}
# Sandwich B (sum_g s_g s_g') B, B = inverse de la hessienne ;
# g = NULL : robuste (c = N/(N-1)) ; sinon en grappes (c = G/(G-1))
v_sand <- function(S, B, g = NULL) {
  U <- if (is.null(g)) S else rowsum(S, g)
  nrow(U) / (nrow(U) - 1) * B %*% crossprod(U) %*% B
}
# Paramètres et variance ; le sandwich est calculé une fois par modèle
theta_V <- function(m, type = VCOV_PPO) {
  th <- c(m$alpha, m$beta); V <- vcov(m)
  nm <- intersect(names(th), rownames(V)); th <- th[nm]; V <- V[nm, nm]
  if (type == "sandwich") {
    ca <- attr(m, "cache")
    if (is.null(ca$V)) ca$V <- v_sand(ppo_scores(m), V)
    V <- ca$V
  }
  list(th = th, V = V)
}
p_cat <- function(m, d) colMeans(predict(m, newdata = d, type = "prob")$fit)

# Méthode delta : vec(theta) -> estimations et matrice de covariance
delta_vec <- function(m, vec) {
  est <- vec(NULL); tv <- theta_V(m)
  J <- matrix(NA_real_, length(est), length(tv$th))
  for (q in seq_along(tv$th)) {
    eps <- 1e-4 * max(1, abs(tv$th[q]))
    tp <- tm <- tv$th; tp[q] <- tp[q] + eps; tm[q] <- tm[q] - eps
    J[, q] <- (vec(tp) - vec(tm)) / (2 * eps)
  }
  list(est = est, V = J %*% tv$V %*% t(J))
}
# Bootstrap paramétrique : tirages de vec(theta)
boot_vec <- function(m, vec, B, seed = 1) {
  set.seed(seed); tv <- theta_V(m)
  dr <- MASS::mvrnorm(B, tv$th, tv$V); colnames(dr) <- names(tv$th)
  bt <- t(sapply(seq_len(B), function(b) {
    r <- try(vec(dr[b, ]), silent = TRUE); if (inherits(r, "try-error")) NA else r }))
  bt[complete.cases(bt), , drop = FALSE]
}
contrast <- function(dv, C) {
  e <- drop(C %*% dv$est); se <- sqrt(pmax(diag(C %*% dv$V %*% t(C)), 0))
  data.frame(est = e, se = se, p = 2 * pnorm(-abs(e / se)))
}

H <- 0.01
# Grilles contrefactuelles pour l'AME des variables `vars`, en points
ame_grid <- function(ds, vars) lapply(setNames(vars, vars), function(v) {
  if (v %in% TT3) { d0 <- ds; for (j in TT3) d0[[j]] <- 0L; d1 <- d0; d1[[v]] <- 1L
    list(d1 = d1, d0 = d0, div = 1)
  } else if (v %in% c("Genre", "has_child")) {
    d1 <- ds; d1[[v]] <- 1; d0 <- ds; d0[[v]] <- 0; list(d1 = d1, d0 = d0, div = 1)
  } else { d1 <- ds; d1[[v]] <- d1[[v]] + H; d0 <- ds; d0[[v]] <- d0[[v]] - H
    list(d1 = d1, d0 = d0, div = 2 * H) }
})
ame_vecfun <- function(m, G) function(th = NULL) {
  mm <- set_theta(m, th)
  unlist(lapply(G, function(g) 100 * (p_cat(mm, g$d1) - p_cat(mm, g$d0)) / g$div))
}
# AME par catégorie et sur P(soutien) = catégories 4 + 5
ame_all <- function(m, ds, vars, method = c("delta", "boot"), B = 400, seed = 1) {
  method <- match.arg(method)
  vars <- intersect(vars, attr(m, "tt"))
  G <- ame_grid(ds, vars); vec <- ame_vecfun(m, G)
  if (method == "delta") dv <- delta_vec(m, vec) else {
    bt <- boot_vec(m, vec, B, seed); dv <- list(est = vec(NULL), V = cov(bt), n = nrow(bt)) }
  nC <- 5; K <- length(dv$est)
  Ccat <- diag(K)
  Csup <- t(sapply(seq_along(vars), function(i) { r <- numeric(K); r[(i - 1) * nC + 4:5] <- 1; r }))
  if (length(vars) == 1) Csup <- matrix(Csup, nrow = 1)
  list(cat = cbind(terme = rep(vars, each = nC), categorie = rep(CATS, length(vars)),
                   contrast(dv, Ccat)),
       sup = cbind(terme = vars, contrast(dv, Csup)), dv = dv, vars = vars)
}

# Sous-échantillons d'évaluation, fixés une fois (2 500 répondants)
set.seed(20261024)
N_SUB <- 2500
DS_E <- datE[sample(nrow(datE), N_SUB), ]; DS_E$CBAM_out <- NULL
DS_M <- datM[sample(nrow(datM), N_SUB), ]; DS_M$CBAM_out <- NULL

ols_hc2 <- function(f, d) { m <- lm(f, data = d); list(m = m, ct = coeftest(m, vcov. = vcovHC(m, "HC2"))) }

# Mise en forme des tables (P05, P10, P11)
st <- function(p) ifelse(is.na(p), "", ifelse(p < .01, "***", ifelse(p < .05, "**", ifelse(p < .1, "*", ""))))
fe <- function(x, p = NA, d = 2) ifelse(is.na(x), "", paste0(ifelse(round(x, d) < 0, "$-$", ""),
                                        formatC(abs(x), format = "f", digits = d), st(p)))
fs <- function(x, d = 2) ifelse(is.na(x), "", sprintf("(%s)", formatC(x, format = "f", digits = d)))
TD <- file.path(OUT_DIR, "tables"); dir.create(TD, showWarnings = FALSE)
wt <- function(x, f) writeLines(x, file.path(TD, f))
tex_table <- function(caption, label, colspec, body, note, pre = NULL) c(
  "\\begin{table}[!ht]", "\\centering", "\\begin{threeparttable}", sprintf("\\caption{%s}", caption),
  sprintf("\\label{%s}", label), pre, sprintf("\\begin{tabular}{%s}", colspec), "\\toprule", body,
  "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}[flushleft]", "\\footnotesize",
  paste0("\\item \\textit{Notes:} ", note), "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")

save_res <- function(x, name) saveRDS(x, file.path(OUT_DIR, paste0(name, ".rds")))
load_res <- function(name) readRDS(file.path(OUT_DIR, paste0(name, ".rds")))

cat("P00 chargé.\n")
