#Script 5
# Platelet-associated HIV RNA within immunological status groups
#
# For each of 24 clinical and flow cytometry parameters: univariable logistic regression
# of platelet-associated HIV RNA (positive = 1), fitted separately in responders (IR) and
# non-responders (InR), with the parameter scaled to its SD within the group.
#   - Odds ratio per SD with profile-likelihood 95% CI; P = likelihood-ratio test.
#   - Interaction P = likelihood-ratio test of parameter x immunological status.
# P values are not corrected for multiple testing.
#
# Input : data/RTE_data.xlsx (one row per individual)
# Output: output/SuppFig4_results.csv, output/SuppFig4.pdf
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
write.csv(results, "output/SuppFig4_results.csv", row.names = FALSE)

############################################################
# 4. Supplementary Fig. 4
############################################################
labels <- c(
  AGE = "Age", CLINICAL_LYMPHOCYTES_per_ul = "Lymphocyte count", CLINICAL_CD4_per_ul = "CD4+ T-cell count",
  CLINICAL_CD8_per_ul = "CD8+ T-cell count", CLINICAL_CD4_CD8_ratio = "CD4+/CD8+ T-cell ratio",
  CLINICAL_PLATELETS_per_ul = "Platelet count",
  FACS_CD4_RTE = "% RTE CD4", FACS_CD4_RTE_conjugatePT = "% CD42b+ among RTE CD4",
  FACS_CD4 = "% CD4+ T", FACS_CD4_conjugatePT = "% CD42b+ among CD4+ T",
  FACS_CD8 = "% CD8+ T", FACS_CD8_conjugatePT = "% CD42b+ among CD8+ T",
  UMAP_CD4naive_freq = "% CD4+ T naïve-like", UMAP_CD4naive_conjugate = "% CD42b+ among CD4+ T naïve-like",
  UMAP_CD4memory_freq = "% CD4+ T cm-like", UMAP_CD4memory_conjugate = "% CD42b+ among CD4+ T cm-like",
  UMAP_CD4effector_freq = "% CD4+ T em-like", UMAP_CD4effector_conjugate = "% CD42b+ among CD4+ T em-like",
  UMAP_CD8naive_freq = "% CD8+ T naïve-like", UMAP_CD8naive_conjugate = "% CD42b+ among CD8+ T naïve-like",
  UMAP_CD8memory_freq = "% CD8+ T em-like", UMAP_CD8memory_conjugate = "% CD42b+ among CD8+ T em-like",
  UMAP_CD8effector_freq = "% CD8+ T TEMRA-like", UMAP_CD8effector_conjugate = "% CD42b+ among CD8+ T TEMRA-like")

plot_data <- results %>%
  mutate(label   = factor(labels[variable], levels = rev(labels[var_order])),
         stratum = factor(stratum, levels = c("Responders", "Non-responders")),
         lo = pmax(lo, 0.05), hi = pmin(hi, 20),          # intervals truncated for display
         fill = ifelse(P < 0.05, as.character(stratum), "ns"))
p_int <- distinct(plot_data, label, P_interaction)
dodge <- position_dodge(width = 0.6)
cols  <- c(Responders = "#666666", `Non-responders` = "#F0A170")

suppfig4 <- ggplot(plot_data, aes(OR, label, colour = stratum, group = stratum)) +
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
ggsave("output/SuppFig4.pdf", suppfig4, width = 6.3, height = 7.4, device = cairo_pdf)
