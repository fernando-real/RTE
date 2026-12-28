# Script 5
# Platelet-associated HIV RNA within immunological status groups
# (Supplementary Fig. 3 and Fig. 4C)
#
# A. Supplementary Fig. 3
# For each of 24 clinical and flow cytometry parameters: univariable logistic regression
# of platelet-associated HIV RNA (positive = 1), fitted separately in responders (IR) and
# non-responders (InR), with the parameter scaled to its SD within the group.
#   - Odds ratio per SD with profile-likelihood 95% CI; P = likelihood-ratio test.
#   - Interaction P = likelihood-ratio test of the parameter-by-immunological
#     status interaction.
# B. Fig. 4C: RTE CD4 frequency in IR and InR negative or positive for platelet-associated
#    HIV RNA (mean +/- SEM); two-sided Mann-Whitney tests (normal approximation).
# P values are not corrected for multiple testing.
#
# Input : data/RTE_data.xlsx (one row per individual)
# Output: output/SuppFig3_results.csv, output/SuppFig3.pdf,
#         output/Fig4C_statistics.csv, output/Fig4C.pdf
# =============================================================================

library(tidyverse)
library(readxl)

dir.create("output", showWarnings = FALSE)

############################################################
# 1. Load and recode
############################################################
df <- read_excel("data/RTE_data.xlsx", sheet = 1) %>%
  mutate(y   = as.numeric(HIV_IN_PLATELETS == "positive"),
         InR = as.numeric(STATUS != "responder"))        # 1 = non-responder

zscore <- function(x) (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE)

############################################################
# 2. Variables (RTE CD8 and DN T cells excluded a priori)
############################################################
variables <- c(
  "AGE",
  "CLINICAL_LYMPHOCYTES_per_ul",
  "CLINICAL_CD4_per_ul",
  "CLINICAL_CD8_per_ul",
  "CLINICAL_CD4_CD8_ratio",
  "CLINICAL_PLATELETS_per_ul",
  "FACS_CD4_RTE",
  "FACS_CD4_RTE_conjugatePT",
  "FACS_CD4",
  "FACS_CD4_conjugatePT",
  "FACS_CD8",
  "FACS_CD8_conjugatePT",
  "UMAP_CD4naive_freq",
  "UMAP_CD4naive_conjugate",
  "UMAP_CD4memory_freq",
  "UMAP_CD4memory_conjugate",
  "UMAP_CD4effector_freq",
  "UMAP_CD4effector_conjugate",
  "UMAP_CD8naive_freq",
  "UMAP_CD8naive_conjugate",
  "UMAP_CD8memory_freq",
  "UMAP_CD8memory_conjugate",
  "UMAP_CD8effector_freq",
  "UMAP_CD8effector_conjugate")

############################################################
# 3. Odds ratios per stratum and interaction P
############################################################
odds_ratio <- function(z, y) {
  m  <- glm(y ~ z, family = binomial)
  ci <- suppressMessages(confint(m))["z", ]
  tibble(OR = exp(coef(m)["z"]), lo = exp(ci[1]), hi = exp(ci[2]),
         P = anova(m, test = "LRT")[2, "Pr(>Chi)"])
}

results <- map_dfr(variables, function(v) {
  d <- df %>% select(y, InR, value = all_of(v)) %>% drop_na() %>%
    group_by(InR) %>% mutate(z = zscore(value)) %>% ungroup()     # SD within each stratum
  p_int <- anova(glm(y ~ z + InR, data = d, family = binomial),
                 glm(y ~ z * InR, data = d, family = binomial), test = "LRT")[2, "Pr(>Chi)"]
  bind_rows(
    odds_ratio(d$z[d$InR == 0], d$y[d$InR == 0]) %>% mutate(stratum = "Responders"),
    odds_ratio(d$z[d$InR == 1], d$y[d$InR == 1]) %>% mutate(stratum = "Non-responders")) %>%
    mutate(variable = v, P_interaction = p_int)
}) %>% select(variable, stratum, OR, lo, hi, P, P_interaction)

# Order variables by their smallest within-stratum P (responders or non-responders), smallest on top
var_order <- results %>% group_by(variable) %>% summarise(P_min = min(P)) %>%
  arrange(P_min) %>% pull(variable)
results <- results %>% arrange(factor(variable, levels = var_order), stratum != "Responders")

print(results, n = Inf)
write.csv(results, "output/SuppFig3_results.csv", row.names = FALSE)

############################################################
# 4. Supplementary Fig. 3
############################################################
labels <- c(
  AGE = "Age", CLINICAL_LYMPHOCYTES_per_ul = "Lymphocyte count", CLINICAL_CD4_per_ul = "CD4+ T-cell count",
  CLINICAL_CD8_per_ul = "CD8+ T-cell count", CLINICAL_CD4_CD8_ratio = "CD4+/CD8+ T-cell ratio",
  CLINICAL_PLATELETS_per_ul = "Platelet count",
  FACS_CD4_RTE = "RTE CD4 (% of CD4+ T)", FACS_CD4_RTE_conjugatePT = "CD42b+ in RTE CD4",
  FACS_CD4 = "CD4+ T (all, % of CD3+)", FACS_CD4_conjugatePT = "CD42b+ in CD4+ T (all)",
  FACS_CD8 = "CD8+ T (all, % of CD3+)", FACS_CD8_conjugatePT = "CD42b+ in CD8+ T (all)",
  UMAP_CD4naive_freq = "CD4+ T naïve-like", UMAP_CD4naive_conjugate = "CD42b+ in CD4+ T naïve-like",
  UMAP_CD4memory_freq = "CD4+ T cm-like", UMAP_CD4memory_conjugate = "CD42b+ in CD4+ T cm-like",
  UMAP_CD4effector_freq = "CD4+ T em-like", UMAP_CD4effector_conjugate = "CD42b+ in CD4+ T em-like",
  UMAP_CD8naive_freq = "CD8+ T naïve-like", UMAP_CD8naive_conjugate = "CD42b+ in CD8+ T naïve-like",
  UMAP_CD8memory_freq = "CD8+ T em-like", UMAP_CD8memory_conjugate = "CD42b+ in CD8+ T em-like",
  UMAP_CD8effector_freq = "CD8+ T TEMRA-like", UMAP_CD8effector_conjugate = "CD42b+ in CD8+ T TEMRA-like")

plot_data <- results %>%
  mutate(label   = factor(labels[variable], levels = rev(labels[var_order])),
         stratum = factor(stratum, levels = c("Responders", "Non-responders")),
         lo = pmax(lo, 0.05), hi = pmin(hi, 20),          # intervals truncated for display
         fill = ifelse(P < 0.05, as.character(stratum), "ns"))
p_int <- distinct(plot_data, label, P_interaction)
dodge <- position_dodge(width = 0.6)
cols  <- c(Responders = "#666666", `Non-responders` = "#F0A170")

suppfig3 <- ggplot(plot_data, aes(OR, label, colour = stratum, group = stratum)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey50") +
  geom_linerange(aes(xmin = lo, xmax = hi), position = dodge) +
  geom_point(aes(shape = stratum, fill = fill), size = 2, position = dodge) +
  geom_text(data = p_int, aes(x = 30, y = label, label = sprintf("%.2f", P_interaction),
                              fontface = ifelse(P_interaction < 0.05, "bold", "plain")),
            inherit.aes = FALSE, size = 2.8) +
  scale_x_log10(limits = c(0.05, 40), breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 10)) +
  scale_colour_manual(values = cols, name = NULL) +
  scale_fill_manual(values = c(cols, ns = "white"), guide = "none") +
  scale_shape_manual(values = c(Responders = 21, `Non-responders` = 24), name = NULL) +
  labs(x = "Odds ratio per SD (95% CI, log scale); right column, interaction P", y = NULL) +
  theme_classic(base_size = 9) + theme(legend.position = "top")
ggsave("output/SuppFig3.pdf", suppfig3, width = 6.3, height = 7.4, device = cairo_pdf)

############################################################
# 5. Fig. 4C: RTE CD4 by immunological status and platelet-associated HIV RNA
############################################################
rte <- df %>%
  transmute(status = factor(ifelse(InR == 1, "InR", "IR"), levels = c("IR", "InR")),
            hiv    = factor(ifelse(y == 1, "pos", "neg"), levels = c("neg", "pos")),
            value  = as.numeric(FACS_CD4_RTE)) %>%
  drop_na()

mann_whitney <- function(a, b) wilcox.test(a, b, exact = FALSE)$p.value
values <- function(s, h = c("neg", "pos")) rte$value[rte$status == s & rte$hiv %in% h]
fig4C_tests <- tibble(
  comparison = c("IR pos vs IR neg", "InR pos vs InR neg", "IR pos vs all InR"),
  P = c(mann_whitney(values("IR", "pos"),  values("IR", "neg")),
        mann_whitney(values("InR", "pos"), values("InR", "neg")),
        mann_whitney(values("IR", "pos"),  values("InR"))))
fig4C_summary <- rte %>% group_by(status, hiv) %>%
  summarise(n = n(), median = median(value), mean = mean(value),
            sem = sd(value) / sqrt(n()), .groups = "drop")
print(fig4C_summary)
print(fig4C_tests)
write.csv(fig4C_tests, "output/Fig4C_statistics.csv", row.names = FALSE)

x_pos <- c("IR neg" = 1, "IR pos" = 2, "InR neg" = 3.2, "InR pos" = 4.2)
rte <- rte %>% mutate(x = unname(x_pos[paste(status, hiv)]))
brackets <- tibble(x = c(1, 3.2, 2), xend = c(2, 4.2, 3.7), y = c(40, 40, 46.5),
                   label = paste0("P = ", signif(fig4C_tests$P, 2), c("", "", " (vs all InR)")))
set.seed(1)
fig4C <- ggplot(rte, aes(x, value)) +
  annotate("rect", xmin = 2.6, xmax = 4.8, ymin = -Inf, ymax = Inf, fill = "#F2F2F2") +
  geom_jitter(aes(fill = hiv, shape = status), width = 0.2, height = 0, size = 2.2,
              stroke = 0, colour = "transparent", alpha = 0.9) +
  stat_summary(aes(colour = hiv, group = x), fun.data = mean_se, geom = "errorbar", width = 0.25, linewidth = 0.5) +
  stat_summary(aes(colour = hiv, group = x), fun = mean, geom = "crossbar", width = 0.6, linewidth = 0.35) +
  geom_segment(data = brackets, aes(x = x, xend = xend, y = y, yend = y), linewidth = 0.3) +
  geom_segment(data = brackets, aes(x = x, xend = x, y = y - 1, yend = y), linewidth = 0.3) +
  geom_segment(data = brackets, aes(x = xend, xend = xend, y = y - 1, yend = y), linewidth = 0.3) +
  geom_text(data = brackets, aes(x = (x + xend) / 2, y = y, label = label), vjust = -0.4, size = 2.6) +
  annotate("text", x = c(1.5, 3.7), y = 53, label = c("IR", "InR"), fontface = "bold", size = 3.2) +
  scale_fill_manual(values = c(neg = "#A6DFF7", pos = "#F0A170"), guide = "none") +
  scale_colour_manual(values = c(neg = "#3DB5E6", pos = "#D9772F"), guide = "none") +
  scale_shape_manual(values = c(IR = 21, InR = 24), guide = "none") +
  scale_x_continuous(breaks = x_pos, labels = c("neg", "pos", "neg", "pos"),
                     limits = c(0.4, 4.8), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 55), breaks = seq(0, 50, 10), expand = expansion(mult = c(0.01, 0))) +
  labs(x = "Platelet HIV RNA", y = "% RTE among CD4+ T cells") +
  theme_classic(base_size = 9)
ggsave("output/Fig4C.pdf", fig4C, width = 2.9, height = 3.2, device = cairo_pdf)
