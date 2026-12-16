# ==============================================================================
# 00_setup.R -- Data, samples, motivation scores and shared estimation tools
#
# Strange Bedfellows? Public Support for Carbon Border Adjustment Measures
# Alexis Baudrier and Shigeru Matsumoto (working paper, December 2026)
#
# Sourced at the top of every other script. It
#   1. reads the two survey waves (Excel files in DATA_DIR),
#   2. builds the variables, drops straight-liners and respondents who did not
#      report income (extended sample, N = 9,163),
#   3. builds the three motivation scores (mean of the retained items,
#      standardized on the extended sample),
#   4. defines the model specifications and the estimation tools:
#      partial proportional odds probit, robust (sandwich) variance from the
#      individual scores, average marginal effects by the delta method,
#      OLS with HC2 standard errors, and LaTeX helpers.
#
# Inference: robust sandwich variance for every ordered probit, HC2 for every
# OLS, unless a table says otherwise.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readxl); library(ordinal)
  library(sandwich); library(lmtest)
})
select <- dplyr::select

if (!exists("DATA_DIR")) DATA_DIR <- "data"
if (!exists("OUT_DIR"))  OUT_DIR  <- "out"
TAB_DIR <- file.path(OUT_DIR, "tables")
FIG_DIR <- file.path(OUT_DIR, "figures")
for (p in c(OUT_DIR, TAB_DIR, FIG_DIR)) dir.create(p, showWarnings = FALSE, recursive = TRUE)

F_W1 <- file.path(DATA_DIR, "2024Feb Survery enUS.xlsx")   # wave 1, fielded March 2025
F_W2 <- file.path(DATA_DIR, "2025Mar Survery enUS.xlsx")   # wave 2, fielded March 2026

num   <- function(x) suppressWarnings(as.numeric(as.character(x)))
fmt_n <- function(x) formatC(x, format = "d", big.mark = ",")
hr    <- function(x) cat("\n", strrep("=", 70), "\n", x, "\n", strrep("=", 70), "\n", sep = "")

# Numbers quoted in the text are collected here and written to numbers.txt
if (!exists("NUM")) NUM <- list()
keep_num <- function(name, value) { NUM[[name]] <<- value; invisible(value) }

# ==============================================================================
# 1. Read the two waves (cached as .rds after the first read)
# ==============================================================================

CACHE <- file.path(OUT_DIR, "raw_cache.rds")
if (file.exists(CACHE)) {
  RAW <- readRDS(CACHE)
} else {
  # Wave 2 has duplicated column names (Q42_1 twice): add a position suffix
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

# ==============================================================================
# 2. Variables
# ==============================================================================

# Wave 1: the Q42 block is shifted by one (the CBAM question is Q42_1)
W1 <- data.frame(
  KEY_2024 = num(w1$KEY), CBAM_w1 = num(w1$Q42_1),
  Q41_1.x = num(w1$Q41_1), Q41_2.x = num(w1$Q41_2),
  Q42_3.x = num(w1$Q42_3), Q42_4.x = num(w1$Q42_4), Q42_12.x = num(w1$Q42_12),
  Q42_13.x = num(w1$Q42_13), Q42_14.x = num(w1$Q42_14),
  child_w1 = as.integer(!is.na(w1$Q3_2__20)))        # has a child: number of children answered

ITEMS_W2 <- c(paste0("Q34_", 1:12), paste0("Q35_", 1:13),
              paste0("Q41_", 1:9), paste0("Q42_", 1:13))
W2 <- w2[, c("KEY", "KEY_2024", ITEMS_W2)]
W2[] <- lapply(W2, num)
names(W2)[match(ITEMS_W2, names(W2))] <- ifelse(grepl("^Q41_[7-9]$", ITEMS_W2),
                                               ITEMS_W2, paste0(ITEMS_W2, ".y"))

# Prefectures in JIS order (1 = Hokkaido ... 47 = Okinawa), grouped in 8 regions
REGION <- as.character(cut(1:47, c(0, 1, 7, 14, 23, 30, 35, 39, 47),
                           labels = c("Hokkaido", "Tohoku", "Kanto", "Chubu", "Kinki",
                                      "Chugoku", "Shikoku", "Kyushu-Okinawa")))

W2 <- W2 %>% mutate(
  Genre      = as.integer(num(w2$QS1) == 2),                       # 1 = woman
  Age        = num(w2$QS2_1),
  Education  = num(w2$QS4),
  Revenu     = ifelse(num(w2$Q8) %in% 1:13, num(w2$Q8), NA),       # 14 = does not know
  n_child    = num(w2$Q3_2__18),
  has_child  = as.integer(!is.na(n_child) & n_child > 0),
  child_w2   = as.integer(!is.na(w2$Q3_2__18)),                    # same definition as wave 1
  employment_status = factor(num(w2$QS5)),
  prefecture = factor(num(w2$QS3_1)),
  CBAM2_ord  = num(w2$Q42_1__350),
  CostExp6   = num(w2$Q42_2__351),                                 # 1-5 brackets, 6 = not sure
  CostExp    = ifelse(CostExp6 %in% 1:5, CostExp6, NA),
  CostConcern = num(w2$Q42_3__352),
  QGROUP     = num(w2$QGROUP),                                     # 1 control, 2 env., 3 prot., 4 coop.
  arm        = factor(c("Control", "Env", "Prot", "Norm")[QGROUP],
                      levels = c("Control", "Env", "Prot", "Norm")),
  T_Env = as.integer(arm == "Env"), T_Prot = as.integer(arm == "Prot"),
  T_Norm = as.integer(arm == "Norm"),
  # clustering variables (Appendix E): municipality within prefecture, industry, occupation
  cl_pref   = as.character(num(w2$QS3_1)),
  cl_region = REGION[num(w2$QS3_1)],
  cl_city   = paste(num(w2$QS3_1), trimws(w2$QS3_2)),
  cl_emp    = as.character(num(w2$QS5)),
  cl_ind    = ifelse(is.na(num(w2$Q12)), "none", as.character(num(w2$Q12))),
  cl_occ    = ifelse(is.na(num(w2$Q10)), "none", as.character(num(w2$Q10))))

M <- left_join(W2, W1, by = "KEY_2024")

# Straight-liners: zero SD over the 18 candidate items and the CBAM question
SL_ITEMS <- c("Q34_10.y", "Q41_1.y", "Q41_2.y", "Q34_12.y", "Q35_6.y", "Q41_3.y",
              "Q41_4.y", "Q41_5.y", "Q41_6.y", "Q42_1.y", "Q42_2.y", "Q42_3.y",
              "Q42_11.y", "Q42_12.y", "Q42_13.y", "Q41_7", "Q41_8", "Q41_9")
sd_sl  <- apply(cbind(as.matrix(M[SL_ITEMS]), M$CBAM2_ord), 1, sd, na.rm = TRUE)
sd_pre <- apply(as.matrix(M[SL_ITEMS]), 1, sd, na.rm = TRUE)     # pre-treatment items only
M$straight     <- sd_sl == 0 & !is.na(sd_sl)
M$straight_pre <- sd_pre == 0 & !is.na(sd_pre)
ALL_W2 <- M                                    # all 12,092 second-wave respondents
base   <- M[!M$straight, ]                     # 10,320 after dropping straight-liners

# ==============================================================================
# 3. Items and scores
# ==============================================================================

ITEMS <- list(
  Env  = c("Q41_1.y", "Q41_2.y"),
  Prot = c("Q42_2.y", "Q42_3.y", "Q42_11.y", "Q42_12.y", "Q42_13.y"),
  Norm = c("Q41_7", "Q41_8", "Q41_9"))
ENV_W1  <- c("Q41_1.x", "Q41_2.x")                                   # same items, wave 1
PROT_W1 <- c("Q42_3.x", "Q42_4.x", "Q42_12.x", "Q42_13.x", "Q42_14.x")
REV_ITEMS <- c("Q41_3.y", "Q41_5.y", "Q41_6.y", "Q42_1.y")           # globalisation items
add_reversed <- function(d) { for (v in REV_ITEMS) d[[paste0(v, "r")]] <- 6 - d[[v]]; d }
base <- add_reversed(base); ALL_W2 <- add_reversed(ALL_W2)

# All 18 candidates (robustness), openness items reversed
ITEMS_FULL <- list(
  Env  = c("Q34_10.y", "Q41_1.y", "Q41_2.y"),
  Prot = c("Q34_12.y", "Q35_6.y", "Q41_3.yr", "Q41_4.y", "Q41_5.yr", "Q41_6.yr",
           "Q42_1.yr", "Q42_2.y", "Q42_3.y", "Q42_11.y", "Q42_12.y", "Q42_13.y"),
  Norm = c("Q41_7", "Q41_8", "Q41_9"))
ITEMS_GLOB <- c("Q41_5.yr", "Q41_6.yr")        # hostility to globalisation

# Acquiescence: no item in common with the EFA candidates or the CBAM question.
# Broad = all remaining agree-disagree items; balanced = three pairs of opposite statements.
EFA_POOL  <- c("Q34_10", "Q34_12", "Q35_6", paste0("Q41_", 1:9), "Q42_1", "Q42_2",
               "Q42_3", "Q42_11", "Q42_12", "Q42_13")
ACQ_BROAD <- paste0(setdiff(c(paste0("Q34_", 1:12), paste0("Q35_", 1:13),
                              paste0("Q42_", 4:10)), EFA_POOL), ".y")
ACQ_PAIRS <- list(c("Q35_7.y", "Q35_8.y"), c("Q35_9.y", "Q35_10.y"), c("Q34_6.y", "Q34_7.y"))

raw_mean <- function(d, items) rowMeans(as.matrix(d[items]))
add_scores <- function(d) d %>% mutate(
  EnvMean_w2 = raw_mean(., ITEMS$Env), ProtMean_w2 = raw_mean(., ITEMS$Prot),
  NormMean_w2 = raw_mean(., ITEMS$Norm),
  EnvMean_w1 = raw_mean(., ENV_W1), ProtMean_w1 = raw_mean(., PROT_W1),
  GlobMean_w2 = raw_mean(., ITEMS_GLOB),
  AcqBroad = raw_mean(., ACQ_BROAD), AcqPair = raw_mean(., unlist(ACQ_PAIRS)),
  FullEnv = raw_mean(., ITEMS_FULL$Env), FullProt = raw_mean(., ITEMS_FULL$Prot),
  FullNorm = raw_mean(., ITEMS_FULL$Norm))
base <- add_scores(base); ALL_W2 <- add_scores(ALL_W2)

# Extended sample: income reported, all model variables observed
in_ext <- function(d) with(d, !is.na(Revenu) & !is.na(Genre) & !is.na(Age) & !is.na(Education) &
                             !is.na(has_child) & !is.na(CBAM2_ord) & !is.na(CBAM_w1) &
                             !is.na(EnvMean_w2) & !is.na(ProtMean_w2) & !is.na(NormMean_w2))
base$in_E <- in_ext(base)

# Standardization constants: mean and SD of the raw score in the extended sample
Z_CONST <- lapply(c(Env = "EnvMean_w2", Prot = "ProtMean_w2", Norm = "NormMean_w2",
                    Glob = "GlobMean_w2", AcqBroad = "AcqBroad", AcqPair = "AcqPair",
                    FullEnv = "FullEnv", FullProt = "FullProt", FullNorm = "FullNorm"),
                  function(v) c(m = mean(base[[v]][base$in_E]), s = sd(base[[v]][base$in_E])))
zE <- function(x, k) (x - Z_CONST[[k]]["m"]) / Z_CONST[[k]]["s"]
add_z <- function(d) d %>% mutate(
  EnvMean_z = zE(EnvMean_w2, "Env"), ProtMean_z = zE(ProtMean_w2, "Prot"),
  NormMean_z = zE(NormMean_w2, "Norm"), GlobalMean_z = zE(GlobMean_w2, "Glob"),
  AcqBroad_z = zE(AcqBroad, "AcqBroad"), AcqPair_z = zE(AcqPair, "AcqPair"),
  FullEnv_z = zE(FullEnv, "FullEnv"), FullProt_z = zE(FullProt, "FullProt"),
  FullNorm_z = zE(FullNorm, "FullNorm"))
base <- add_z(base); ALL_W2 <- add_z(ALL_W2)
AGE_MEAN <- mean(base$Age, na.rm = TRUE)                 # age centred on all 10,320
base$Age_c <- base$Age - AGE_MEAN

datE <- base[base$in_E, ] %>% mutate(
  CBAM_out = ordered(CBAM2_ord),
  CostExp6 = relevel(factor(CostExp6), ref = "1"))
stopifnot(nrow(base) == 10320, nrow(datE) == 9163, !anyNA(datE$CostConcern),
          !anyNA(datE$CostExp6), nlevels(datE$CostExp6) == 6)

# Wave-1 and wave-2 environment and trade-protection scores on the wave-1 metric
# (mean and SD of the wave-1 score in the extended sample), for the change models
W1_CONST <- c(mE = mean(datE$EnvMean_w1), sE = sd(datE$EnvMean_w1),
              mP = mean(datE$ProtMean_w1), sP = sd(datE$ProtMean_w1))
datE <- datE %>% mutate(
  E1 = (EnvMean_w1 - W1_CONST["mE"]) / W1_CONST["sE"], E2 = (EnvMean_w2 - W1_CONST["mE"]) / W1_CONST["sE"],
  P1 = (ProtMean_w1 - W1_CONST["mP"]) / W1_CONST["sP"], P2 = (ProtMean_w2 - W1_CONST["mP"]) / W1_CONST["sP"],
  D_Env = E2 - E1, D_Prot = P2 - P1, dY = CBAM2_ord - CBAM_w1)

# Average marginal effects are averaged over a fixed random subsample of 2,500
# respondents of the extended sample (as in the paper); AME_FULL = TRUE averages
# over all 9,163 respondents instead (effects change by less than 0.05 points).
if (!exists("AME_FULL")) AME_FULL <- FALSE
set.seed(20261024)
DS_E <- if (AME_FULL) datE else datE[sample(nrow(datE), 2500), ]

cat(sprintf("Respondents: wave 2 %s | without straight-liners %s | extended sample %s\n",
            fmt_n(nrow(ALL_W2)), fmt_n(nrow(base)), fmt_n(nrow(datE))))

# ==============================================================================
# 4. Specifications
# ==============================================================================

FE_VARS <- c("employment_status", "prefecture")
SOCIO   <- c("Genre", "Age_c", "Education", "Revenu", "has_child")
CTRL_T  <- c(SOCIO, FE_VARS)
MOT_Z3  <- c("EnvMean_z", "ProtMean_z", "NormMean_z")
TT3     <- c("T_Env", "T_Prot", "T_Norm")
COSTS   <- c("CostConcern", "CostExp6")
CATS    <- c("Strongly oppose", "Oppose", "Neutral", "Support", "Strongly support")
BIN_VARS <- c("Genre", "has_child", TT3)

SPEC <- list(
  M1  = CTRL_T,                                   # who supports CBAM
  M1w = c(CTRL_T, "CBAM_w1"),                     # + wave-1 support
  M2  = c(CTRL_T, "CBAM_w1", MOT_Z3),             # + motivations
  M3  = c(CTRL_T, "CBAM_w1", MOT_Z3, COSTS))      # + cost perceptions

LAB <- c(CBAM_w1 = "CBAM support, wave 1", Genre = "Female", Age_c = "Age",
         Education = "Education", Revenu = "Income", has_child = "Has child",
         EnvMean_z = "Environment", ProtMean_z = "Trade protection",
         NormMean_z = "Cooperation and fairness", CostConcern = "Cost concern")
COST_LEV <- c(`2` = "Expected cost: up to 10,000 yen", `3` = "Expected cost: 10,000--30,000 yen",
              `4` = "Expected cost: 30,000--50,000 yen", `5` = "Expected cost: more than 50,000 yen",
              `6` = "Expected cost: ``I'm not sure''")

# ==============================================================================
# 5. Partial proportional odds probit
# ==============================================================================

# Every regressor has threshold-specific coefficients except the employment
# status and prefecture fixed effects, which keep common coefficients.
fit_ppo <- function(tt, d, y = "CBAM_out", label = "") {
  nom <- setdiff(tt, FE_VARS); fe <- intersect(tt, FE_VARS)
  loc <- as.formula(paste(y, "~", if (length(fe)) paste(fe, collapse = " + ") else "1"))
  m <- try(clm(loc, nominal = as.formula(paste("~", paste(nom, collapse = " + "))),
               data = d, link = "probit"), silent = TRUE)
  if (inherits(m, "try-error"))
    stop(label, ": partial probit did not converge -- ", conditionMessage(attr(m, "condition")))
  attr(m, "tt") <- tt
  m
}
fit_std <- function(tt, d, y = "CBAM_out")
  clm(as.formula(paste(y, "~", paste(tt, collapse = " + "))), data = d, link = "probit")
null_ll <- function(d, y = "CBAM_out")
  as.numeric(logLik(clm(as.formula(paste(y, "~ 1")), data = d, link = "probit")))
mcf <- function(m, d, y = "CBAM_out") 1 - as.numeric(logLik(m)) / null_ll(d, y)
# Likelihood-ratio test of the partial model against the standard ordered probit
par_test <- function(m, d) {
  ms <- fit_std(attr(m, "tt"), d)
  lr <- 2 * (as.numeric(logLik(m)) - as.numeric(logLik(ms)))
  df <- length(coef(m)) - length(coef(ms))
  c(LR = lr, df = df, p = pchisq(lr, df, lower.tail = FALSE))
}

# --- Design matrices and category probabilities for any parameter vector -----
clm_design <- function(m, d) {
  tn <- m$nom.terms; tl <- delete.response(m$terms)
  Xn <- model.matrix(tn, model.frame(tn, d, xlev = m$nom.xlevels, na.action = na.pass),
                     contrasts.arg = m$nom.contrasts)
  Xl <- model.matrix(tl, model.frame(tl, d, xlev = m$xlevels, na.action = na.pass),
                     contrasts.arg = m$contrasts)
  list(n = Xn, l = Xl[, colnames(Xl) != "(Intercept)", drop = FALSE])
}
# P(Y <= j) = Phi(Xn a_j - Xl beta), a_j = threshold j and its nominal effects
clm_P <- function(m, X, th = NULL) {
  if (is.null(th)) th <- c(m$alpha, m$beta)
  lv <- m$y.levels; thr <- paste0(lv[-length(lv)], "|", lv[-1])
  A <- matrix(vapply(thr, function(s) th[paste0(s, ".", colnames(X$n))],
                     numeric(ncol(X$n))), nrow = ncol(X$n))
  if (anyNA(A)) stop("clm_P: nominal parameter not found (aliased term?)")
  eta <- X$n %*% A
  if (ncol(X$l)) eta <- eta - drop(X$l %*% th[colnames(X$l)])
  cum <- pnorm(eta)
  cbind(cum, 1) - cbind(0, cum)
}
resp_name <- function(m) as.character(attr(m$terms, "variables"))[2]
check_P <- function(m, d, n = 500) {
  nd <- d[seq_len(min(n, nrow(d))), ]; nd[[resp_name(m)]] <- NULL
  e <- max(abs(clm_P(m, clm_design(m, nd)) - predict(m, newdata = nd, type = "prob")$fit))
  if (e > 1e-8) stop("clm_P does not reproduce predict(): gap ", signif(e, 3))
  invisible(e)
}

# --- Individual scores and sandwich variance ----------------------------------
score_mat <- function(m, d) {
  X <- clm_design(m, d); y <- as.integer(d[[resp_name(m)]])
  th0 <- c(m$alpha, m$beta); ii <- cbind(seq_len(nrow(d)), y)
  lli <- function(th) log(clm_P(m, X, th)[ii])
  stopifnot(abs(sum(lli(th0)) - as.numeric(logLik(m))) < 1e-4)
  S <- vapply(seq_along(th0), function(q) {
    e <- 1e-5 * max(1, abs(th0[q])); tp <- tm <- th0
    tp[q] <- tp[q] + e; tm[q] <- tm[q] - e
    (lli(tp) - lli(tm)) / (2 * e) }, numeric(nrow(d)))
  colnames(S) <- names(th0); S
}
# White (1982) sandwich; with `cluster`, scores are summed within clusters (CR1)
vcov_rob <- function(m, S, cluster = NULL) {
  B <- vcov(m)[colnames(S), colnames(S)]
  if (anyNA(B)) stop("vcov not available (singular Hessian)")
  if (!is.null(cluster)) S <- rowsum(S, cluster)
  G <- nrow(S); G / (G - 1) * B %*% crossprod(S) %*% B
}
jacobian <- function(vec, th0) {
  est <- vec(th0)
  J <- vapply(seq_along(th0), function(q) {
    e <- 1e-4 * max(1, abs(th0[q])); tp <- tm <- th0
    tp[q] <- tp[q] + e; tm[q] <- tm[q] - e
    (vec(tp) - vec(tm)) / (2 * e) }, numeric(length(est)))
  J <- matrix(J, nrow = length(est), dimnames = list(names(est), names(th0)))
  list(est = est, J = J)
}

# --- Average marginal effects --------------------------------------------------
# Continuous regressors: derivative (central difference +/- H) times one unit
# (one SD for the motivations); binary regressors: 0 -> 1; expected cost: each
# answer against "will not increase much". Averaged over all respondents of d.
H <- 0.01
ame_grids <- function(m, d, vars) {
  out <- list()
  for (v in vars) {
    if (v == "CostExp6") {
      for (k in levels(d$CostExp6)[-1]) {
        d1 <- d; d1$CostExp6 <- factor(k, levels = levels(d$CostExp6))
        d0 <- d; d0$CostExp6 <- factor("1", levels = levels(d$CostExp6))
        out[[paste0("CostExp6", k)]] <- list(X1 = clm_design(m, d1), X0 = clm_design(m, d0), div = 1)
      }
    } else if (v %in% BIN_VARS) {
      d1 <- d; d0 <- d
      if (v %in% TT3) for (j in TT3) { d1[[j]] <- 0L; d0[[j]] <- 0L }
      d1[[v]] <- 1L; d0[[v]] <- 0L
      out[[v]] <- list(X1 = clm_design(m, d1), X0 = clm_design(m, d0), div = 1)
    } else {
      d1 <- d; d1[[v]] <- d1[[v]] + H; d0 <- d; d0[[v]] <- d0[[v]] - H
      out[[v]] <- list(X1 = clm_design(m, d1), X0 = clm_design(m, d0), div = 2 * H)
    }
  }
  out
}
# Five categories and support (categories 4 + 5), in percentage points
ame_vec <- function(m, G, th) unlist(lapply(names(G), function(v) {
  g <- G[[v]]
  cat5 <- 100 * (colMeans(clm_P(m, g$X1, th)) - colMeans(clm_P(m, g$X0, th))) / g$div
  setNames(c(cat5, cat5[4] + cat5[5]), paste(v, c(paste0("cat", 1:5), "sup"), sep = "|"))
}))

# Fit, robust variance and AMEs in one call (AMEs averaged over `ev`)
run_ppo <- function(tt, d, vars = NULL, label = "", y = "CBAM_out", cluster = NULL,
                    ev = if (identical(d, datE)) DS_E else d) {
  m <- fit_ppo(tt, d, y = y, label = label)
  if (m$convergence$code != 0) warning(label, ": convergence code ", m$convergence$code)
  check_P(m, d)
  S  <- score_mat(m, d)
  V  <- vcov_rob(m, S, cluster)
  th <- c(m$alpha, m$beta)[colnames(S)]
  out <- list(m = m, S = S, V = V, th = th, n = nrow(d), ll = as.numeric(logLik(m)))
  if (length(vars)) {
    G  <- ame_grids(m, ev, vars)
    jj <- jacobian(function(t) ame_vec(m, G, t), th)
    out$G <- G; out$J <- jj$J
    out$ame <- list(est = jj$est, V = jj$J %*% V %*% t(jj$J))
  }
  out
}
# AME variance under another parameter variance (model-based, clustered)
ame_V <- function(r, V) r$J %*% V %*% t(r$J)

# --- Linear combinations, ratios, Wald tests -----------------------------------
lin <- function(q, C) {
  e <- drop(C %*% q$est); se <- sqrt(pmax(diag(C %*% q$V %*% t(C)), 0))
  data.frame(est = e, se = se, p = ifelse(se > 1e-10, 2 * pnorm(-abs(e / se)), NA))
}
pick <- function(q, nm) {
  C <- matrix(0, length(nm), length(q$est), dimnames = list(nm, names(q$est)))
  C[cbind(nm, nm)] <- 1; lin(q, C)
}
ratio_dm <- function(q, num, den) {
  a <- q$est[[num]]; b <- q$est[[den]]; g <- c(1 / b, -a / b^2)
  V <- q$V[c(num, den), c(num, den)]
  c(est = a / b, se = sqrt(drop(t(g) %*% V %*% g)))
}
wald <- function(e, V) {
  W <- drop(t(e) %*% solve(V) %*% e)
  c(W = W, df = length(e), p = pchisq(W, length(e), lower.tail = FALSE))
}
ols_hc2 <- function(f, d) {
  m <- lm(f, data = d); V <- vcovHC(m, type = "HC2")
  list(m = m, V = V, ct = coeftest(m, vcov. = V))
}

# ==============================================================================
# 6. LaTeX helpers
# ==============================================================================

st <- function(p) ifelse(is.na(p), "", ifelse(p < .01, "***", ifelse(p < .05, "**", ifelse(p < .1, "*", ""))))
# Estimate with stars; "$-$" for negative numbers that do not round to zero
fe <- function(x, p = NA, d = 2) paste0(ifelse(x < 0 & round(abs(x), d) > 0, "$-$", ""),
                                        formatC(abs(x), format = "f", digits = d), st(p))
fs <- function(x, d = 2) sprintf("(%s)", formatC(x, format = "f", digits = d))
f0 <- function(x, d = 3) paste0(ifelse(x < 0 & round(abs(x), d) > 0, "$-$", ""),
                                formatC(abs(x), format = "f", digits = d))
pv <- function(p, d = 3) formatC(p, format = "f", digits = d)
wtex <- function(x, f) writeLines(x, file.path(TAB_DIR, f))
NOTE_STARS <- "*** $p<0.01$, ** $p<0.05$, * $p<0.1$."
pct <- function(x, d = 0) formatC(100 * x, format = "f", digits = d)
# Table in the paper's layout: threeparttable, booktabs rules, notes in script size
tex_table <- function(label, caption, colspec, body, notes, pre = NULL)
  c("\\begin{table}[htbp]", "\\centering", "\\begin{threeparttable}",
    sprintf("\\caption{%s}", caption), paste(sprintf("\\label{%s}", label), collapse = ""), pre,
    sprintf("\\begin{tabular}{%s}", colspec), "\\toprule", body, "\\bottomrule", "\\end{tabular}",
    "\\begin{tablenotes}[flushleft]", "\\scriptsize", paste0("\\item \\textit{Notes:} ", notes),
    "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
# Estimate row and standard-error row
rows2 <- function(lab, est, se)
  c(sprintf("%s & %s \\\\", lab, paste(est, collapse = " & ")),
    sprintf(" & %s \\\\", paste(se, collapse = " & ")))
save_res <- function(x, name) saveRDS(x, file.path(OUT_DIR, paste0(name, ".rds")))
load_res <- function(name) readRDS(file.path(OUT_DIR, paste0(name, ".rds")))

cat("00_setup.R loaded.\n")
