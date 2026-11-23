# ==============================================================
# run_all.R — LANCE TOUT LE PIPELINE, DANS L'ORDRE
#
# À lancer depuis le dossier code/ :   Rscript run_all.R
#
# Données : les deux fichiers xlsx de l'enquête dans ../data (non
# fournis : données confidentielles). Sorties : ../out (résultats
# .rds, tables .tex dans ../out/tables, figures .png, numbers.txt).
#
# Chaque script après P00 tourne dans son propre environnement et
# les scripts communiquent par les fichiers .rds.
# Inférence : variance sandwich pour les probits ordonnés, HC2 pour
# les MCO (voir P00). Durée indicative : 3 à 5 h selon la machine
# (P01, P04 et P09 sont les plus longs).
# ==============================================================

DATA_DIR <- "../data"
OUT_DIR  <- "../out"
source("P00_setup_data.R")       # données, scores, fonctions communes
run <- function(f) { cat("\n>>>", f, "\n"); sys.source(f, envir = new.env(parent = globalenv())); invisible(gc()) }

run("P01_main_models.R")      # Models 1 à 4 : AME, Shapley, MCO, courbes
run("P02_heterogeneity.R")    # genre, parents, âge du plus jeune enfant
run("P03_framing.R")          # cadrage : effets moyens (Model 4)
run("P04_robustness.R")       # scores, acquiescement, profils, items
run("P07_causal.R")           # sensibilité, modèle croisé
run("P08_socio_pathways.R")   # caractéristiques socio-démographiques et motifs
run("P09_robust_se.R")        # sandwich, grappes, Model 5, genre x motif
run("P10_descriptives.R")     # descriptives, attrition, EFA/CFA, équilibre des bras
run("P11_change_models.R")    # modèles en changements, devenir parent
run("P05_tables.R")           # tables des scripts P01 à P09 et numbers.txt
run("P06_figures.R")          # probabilités prédites
