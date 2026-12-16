# ==============================================================================
# 07_figure.R -- Figure 1: predicted probability of each CBAM answer by
#                motivation score (Model 2)
#
# Each panel sets one motivation to each value on the grid (-2.5 to 2.5 SD),
# leaves every other variable as observed, and averages the predicted
# probability of each answer over the evaluation subsample; bands are 95%
# confidence intervals from the robust delta method (01_main_models.R).
# Output: out/figures/support_cbam_env_prot_norm_3.png (page width, 6.3 in)
# ==============================================================================

if (!exists("fit_ppo")) source("R/00_setup.R")
suppressPackageStartupMessages(library(ggplot2))
M01 <- load_res("01_main")
cv <- M01$curves
cv$motive <- factor(c(EnvMean_z = "Environmental protection", ProtMean_z = "Trade protection",
                      NormMean_z = "Cooperation and fairness")[cv$motive],
                    levels = c("Environmental protection", "Trade protection", "Cooperation and fairness"))
cv$category <- factor(cv$category, levels = CATS)
cv$lo <- pmax(cv$prob - 1.96 * cv$se, 0); cv$hi <- pmin(cv$prob + 1.96 * cv$se, 100)

# Ordered answers: diverging colours around a grey neutral (no red-green
# contrast), with distinct line types so that the answers stay apart in greyscale
PAL <- c("Strongly oppose" = "#8C510A", "Oppose" = "#D8A35D", "Neutral" = "#6B6B6B",
         "Support" = "#5AA7D6", "Strongly support" = "#1F4E79")
LTY <- c("Strongly oppose" = "solid", "Oppose" = "22", "Neutral" = "solid", "Support" = "22",
         "Strongly support" = "solid")
SHP <- c("Strongly oppose" = 1, "Oppose" = 2, "Neutral" = 0, "Support" = 17, "Strongly support" = 16)

p <- ggplot(cv, aes(level, prob, colour = category, fill = category, linetype = category)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.7) +
  geom_point(data = cv[cv$level %in% -2:2, ], aes(shape = category), size = 1.6, stroke = 0.6) +
  facet_wrap(~ motive, nrow = 1) +
  scale_colour_manual(values = PAL, name = NULL) + scale_fill_manual(values = PAL, name = NULL) +
  scale_linetype_manual(values = LTY, name = NULL) + scale_shape_manual(values = SHP, name = NULL) +
  scale_x_continuous("Motivation score (SD from the mean)", breaks = -2:2, expand = expansion(mult = 0.02)) +
  scale_y_continuous("Predicted probability (%)", limits = c(0, NA), expand = expansion(mult = c(0, 0.04))) +
  theme_classic(base_size = 9) +
  theme(legend.position = "top", legend.text = element_text(size = 8), legend.key.width = unit(1.4, "lines"),
        strip.background = element_blank(), strip.text = element_text(size = 9, hjust = 0),
        axis.text = element_text(size = 7.5, colour = "black"), axis.title = element_text(size = 9),
        panel.spacing = unit(0.8, "lines"))
FIG_FILE <- file.path(FIG_DIR, "support_cbam_env_prot_norm_3.png")
# Shows: CBAM support by motivation: line plot, motivation score (SD) across, predicted probability (%) up, three panels (environment, trade protection, cooperation), five answers. From -2 to +2 SD of trade protection, strong support rises from 1.00% to 24.29%.
# Methods:
# 1. Model 2: partial proportional odds probit of wave-2 support on the three standardized motivations, wave-1 support and socio-demographic controls (N = 9,163).
# 2. One motivation set to each value from -2.5 to 2.5 SD, other variables as observed, probabilities averaged over the 2,500-respondent evaluation subsample.
# 3. Bands: 95% confidence intervals, robust (sandwich) delta method, clipped to 0-100.
# 4. Markers at whole SD values tell the five answers apart without colour.
ggsave(FIG_FILE, p, width = 6.3, height = 2.7, dpi = 400)
cat("Figure written to", FIG_FILE, "\n")
