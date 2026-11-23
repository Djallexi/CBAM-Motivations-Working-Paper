# ==============================================================
# P06_figures.R — PROBABILITÉS PRÉDITES PAR NIVEAU DE MOTIF
# Sorties : support_cbam_env_prot_norm_3.png (élargi)
#           support_cbam_env_prot_norm_6.png (restreint et élargi)
# ==============================================================

suppressMessages({library(ggplot2); library(dplyr)})
if (!exists("OUT_DIR")) OUT_DIR <- "../out"
R1 <- readRDS(file.path(OUT_DIR, "P01.rds"))
CATS <- c("Strongly oppose", "Oppose", "Neutral", "Support", "Strongly support")
CAT_LONG <- paste(1:5, "-", CATS)
MT <- c(EnvMean_z = "Environment", ProtMean_z = "Trade protection", NormMean_z = "Cooperation and fairness")
nE <- 9163; nM <- 5755
LAB_R <- sprintf("Restricted sample (n = %s)", format(nM, big.mark = ","))
LAB_X <- sprintf("Extended sample (n = %s)", format(nE, big.mark = ","))
d <- bind_rows(mutate(R1$curves$M, echantillon = LAB_R), mutate(R1$curves$E, echantillon = LAB_X)) %>%
  mutate(categorie = factor(CAT_LONG[match(categorie, CATS)], levels = CAT_LONG),
         panneau = factor(MT[motif], levels = MT), lo = prob - 1.96 * se, hi = prob + 1.96 * se,
         echantillon = factor(echantillon, levels = c(LAB_R, LAB_X)))
PAL <- setNames(c("#F8766D", "#B79F00", "#00BA38", "#00B0F6", "#E76BF3"), CAT_LONG)
plot_c <- function(x, sub, rows = FALSE) {
  g <- ggplot(x, aes(niveau, prob, colour = categorie, fill = categorie)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) + geom_line(linewidth = 0.85) +
    scale_colour_manual(values = PAL, name = "CBAM support") + scale_fill_manual(values = PAL, guide = "none") +
    scale_y_continuous(labels = function(v) paste0(v, "%")) + scale_x_continuous(breaks = -2:2) +
    labs(x = "Motivation score (SD units)", y = "Predicted probability",
         title = "Predicted CBAM support by motivation level", subtitle = sub) +
    theme_minimal(base_size = 11) + theme(legend.position = "right", panel.grid.minor = element_blank())
  if (rows) g + facet_grid(echantillon ~ panneau) else g + facet_wrap(~ panneau)
}
ggsave(file.path(OUT_DIR, "support_cbam_env_prot_norm_3.png"),
       plot_c(filter(d, echantillon == LAB_X), paste("Partial proportional odds probit,", tolower(LAB_X))),
       width = 9, height = 4.5, dpi = 200)
ggsave(file.path(OUT_DIR, "support_cbam_env_prot_norm_6.png"),
       plot_c(d, "Similar curves indicate the exclusions do not bias the estimates", rows = TRUE),
       width = 9, height = 7, dpi = 200)
cat("P06 terminé : deux figures.\n")
