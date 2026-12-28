# Script 01
# Two‑component Gaussian mixture model for dPCR partition positivity
# Purpose:  (i) Define a stringent RFU threshold using a 2‑component GMM
#           (ii) Classify dPCR partitions
#           (iii) Compute per‑well Poisson rate ratio vs a negative control
#           (iv) Produce plate‑level RFU plots with threshold and p‑values (Fig. 1A, left)
#           (v) Compare the frequency of positive partitions between controls and
#               PLWH groups over all runs (Fig. 1A, right)
#
# Steps 1-3 are run once per dPCR run. PLWH are classified as positive for
# platelet-associated HIV RNA when P < 0.05 in step 3.
#
# Input:    data/data.csv, one dPCR run, with columns at least:
#           - Well        : 96‑well ID (e.g. "A1", "H3")
#           - Partition   : partition index
#           - RFU         : fluorescence
#           data/dPCR_all_runs.csv, one row per control or PLWH, all runs (step 4):
#           - run         : dPCR run
#           - group       : negctrl, neg, pos or posctrl (negative control, PLWH negative,
#                           PLWH positive, positive control)
#           - positives   : number of partitions above the threshold of the run
#           - partitions  : number of valid partitions
# Output:   output/final_results.xlsx, output/Fig1A_statistics.csv, output/Fig1A_right.pdf

# 0. Load packages

library(mclust)
library(ggplot2)
library(tibble)
library(dplyr)
library(tidyr)
library(writexl)

# load dPCR data (edit for your system)
# QIAcuity export: ";"-separated, "." as decimal mark; one file per dPCR run
exp1 <- read.csv2("data/data.csv", dec = ".")
exp <- na.omit(exp1[, c("Well", "Partition", "RFU")])
dir.create("output", showWarnings = FALSE)

# 1. Define Threshold

# load data positive control (e.g. well G3)
pos <- exp %>%
  filter(Well == "G3") %>%
  drop_na()
RFU <- as.numeric(pos$RFU)
hist(RFU, breaks = 1000, ylim = c(0,10))

# Fit a two-component Gaussian mixture model
gmm <- Mclust(RFU, G=2)

# Extract parameters
n_partitions <- length(RFU)
means <- gmm$parameters$mean
sds <- rep_len(sqrt(gmm$parameters$variance$sigmasq), 2)  # one value if both components share the variance
props <- gmm$parameters$pro

# Order components: negative = lower mean, positive = higher mean
if (means[1] > means[2]) {
  means <- rev(means)
  sds <- rev(sds)
  props <- rev(props)}

# Ensure means[1] is the negative population
neg_mean <- means[1]
neg_sd <- sds[1]
pos_mean <- means[2]
pos_sd <- sds[2]

# Calculate separation factor (k)
separation_factor <- abs(pos_mean - neg_mean) / sqrt((neg_sd^2 + pos_sd^2)/2)
cat("Separation factor (k):", separation_factor, "\n")

# Set a restrictive threshold: n_sd SDs above the negative mean.
# n_sd is set for each run so that the threshold lies above the negative partition
# population of the positive control; the threshold is applied to every well of the run.
n_sd <- 10  # ADJUST! Increase for even more restrictiveness
threshold <- neg_mean + n_sd * neg_sd

# Classify partitions
is_positive <- RFU > threshold
n_pos <- sum(is_positive)
n_neg <- n_partitions - n_pos

# Poisson statistics
lambda <- -log(n_neg / n_partitions)
copies_per_reaction <- lambda * n_partitions

# Output
cat("Proposed threshold:", threshold, "\n")
cat("Number of positive partitions:", n_pos, "\n")
cat("Number of negative partitions:", n_neg, "\n")
cat("Lambda (mean target copies per partition):", lambda, "\n")
cat("Estimated total target copies in reaction:", copies_per_reaction, "\n")

# 2. Graphs

data <- exp
# Preview the data
head(data)
# Make sure the first column (Well) is a factor
data[[1]] <- as.factor(data[[1]])
# Generate dot plot, one panel per well
data2 <- data %>%
  separate(Well, into = c("Row", "Column"), sep = 1, remove = FALSE)
ggplot(data2, aes(x = Partition, y = RFU)) +
  geom_jitter(width = 0.5, size = 0.3, alpha = 0.2, fill = "black", colour = "black") +
  labs(title = "RFU per sample",
       x = "Partition",
       y = "RFU") +
  facet_grid(Row ~ Column, scales = "fixed") +
  coord_cartesian(ylim = c(20, 150)) +
  geom_hline(yintercept = threshold, linetype = "solid", color = "red", linewidth = 0.5) +
  theme_bw() +
  theme(legend.position = "none")

# 3. Statistics per sample

# Classify partitions as positive or negative
exp2 <- exp %>%
  mutate(is_positive = RFU > threshold)
# Summarize per well: count positive and total valid partitions
well_summary <- exp2 %>%
  group_by(Well) %>%
  summarise(
    positives = sum(is_positive),
    partitions = n(), .groups = 'drop')
# Define the negative reference well of the run: HIV-negative donor or no-template blank (e.g., well H3)
ref_well <- "H3"
ref_data <- well_summary %>% filter(Well == ref_well)

# Likelihood ratio test (LRT) function for Poisson rates
run_lrt_rateratio <- function(positives, partitions, ref_pos, ref_partitions) {
  rate_well <- positives / partitions
  rate_ref <- ref_pos / ref_partitions
  
  total_pos <- positives + ref_pos
  total_partitions <- partitions + ref_partitions
  pooled_rate <- total_pos / total_partitions
  
  ll_null <- dpois(positives, lambda = partitions * pooled_rate, log = TRUE) +
    dpois(ref_pos, lambda = ref_partitions * pooled_rate, log = TRUE)
  
  ll_alt <- dpois(positives, lambda = partitions * rate_well, log = TRUE) +
    dpois(ref_pos, lambda = ref_partitions * rate_ref, log = TRUE)
  
  lr_stat <- 2 * (ll_alt - ll_null)
  
  # One-sided p-value (greater alternative)
  p_value <- ifelse(rate_well > rate_ref, pchisq(lr_stat, df = 1, lower.tail = FALSE) / 2, 1)
  
  tibble(
    rate_ratio = rate_well / rate_ref,
    rate_well = rate_well,
    rate_ref = rate_ref,
    p_value = p_value
  )
}
# Apply the LRT to all wells except the reference
results <- well_summary %>%
  filter(Well != ref_well) %>%
  rowwise() %>%
  mutate(
    stats = list(run_lrt_rateratio(positives, partitions, ref_data$positives, ref_data$partitions))
  ) %>%
  unnest(cols = c(stats))

# Add the reference well with NA for stats
ref_row <- well_summary %>%
  filter(Well == ref_well) %>%
  mutate(rate_ratio = NA, rate_well = NA, rate_ref = NA, p_value = NA)

final_results <- bind_rows(ref_row, results)

final_results <- final_results %>%
  mutate(signif = ifelse(p_value < 0.05, "*", ""))  # P < 0.05: positive for HIV RNA
final_results <- final_results %>%
  # Extract well row (letter) and column (number)
  mutate(
    well_row = substr(Well, 1, 1),
    well_col = as.integer(substr(Well, 2, nchar(Well)))
  ) %>%
  # Arrange by row alphabetically and then column numerically
  arrange(well_row, well_col) %>%
  # Drop temporary columns if you prefer
  select(-well_row, -well_col)

print(final_results, n = Inf)

# Generate dot plot with the P value of each well

pval_df <- final_results %>%
  mutate(
    Row = substr(Well, 1, 1),
    Column = substr(Well, 2, nchar(Well)),
    label = paste0("p = ", signif(p_value, 2)),
    x = 5000,       # Choose an x value that is visible in your plot
    y = 130      # Choose a y value near the top of your y-axis
  )

ggplot(data2, aes(x = Partition, y = RFU)) +
  geom_jitter(width = 0.5, size = 0.3, alpha = 0.2, fill = "black", colour = "black") +
  labs(title = "Poisson rate ratio test per sample",
       x = "Partition",
       y = "RFU") +
  facet_grid(Row ~ Column, scales = "fixed") +
  coord_cartesian(ylim = c(20, 150)) +
  geom_hline(yintercept = threshold, linetype = "solid", color = "red", linewidth = 0.5) +
  theme_bw() +
  theme(legend.position = "none")+
  geom_text(
    data = pval_df,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    size = 3
  )

writexl::write_xlsx(final_results, "output/final_results.xlsx")

# 4. All runs: frequency of positive partitions in controls and PLWH (Fig. 1A, right)

groups <- c(negctrl = "Negative controls", neg = "PLWH negative",
            pos = "PLWH positive", posctrl = "Positive controls")
runs <- read.csv("data/dPCR_all_runs.csv") %>%
  mutate(group = factor(group, levels = names(groups)),
         run   = factor(run, levels = unique(run)),
         freq  = 1e4 * positives / partitions)      # positive partitions per 10,000

# Kruskal-Wallis test, then Dunn's pairwise comparisons (ties corrected, Holm adjustment)
kw <- kruskal.test(freq ~ group, data = runs)
dunn_test <- function(x, g) {
  N    <- length(x)
  ties <- table(x)
  v    <- N * (N + 1) / 12 - sum(ties^3 - ties) / (12 * (N - 1))
  mean_rank <- tapply(rank(x), g, mean)
  n    <- table(g)
  pr   <- combn(levels(g), 2)
  z    <- (mean_rank[pr[1, ]] - mean_rank[pr[2, ]]) /
    sqrt(v * (1 / as.numeric(n[pr[1, ]]) + 1 / as.numeric(n[pr[2, ]])))
  p    <- 2 * pnorm(-abs(z))
  tibble(group1 = pr[1, ], group2 = pr[2, ], z = as.numeric(z), p = as.numeric(p),
         p_holm = p.adjust(as.numeric(p), "holm"))
}
dunn <- dunn_test(runs$freq, runs$group) %>% mutate(p_kruskal_wallis = kw$p.value)
print(dunn)
write.csv(dunn, "output/Fig1A_statistics.csv", row.names = FALSE)

# Mean of PLWH negative and PLWH positive within each run (dark grey symbols, joined by a line)
run_means <- runs %>%
  filter(group %in% c("neg", "pos")) %>%
  group_by(run, group) %>%
  summarise(freq = mean(freq), .groups = "drop")

# Mean +/- SEM per group, calculated on the untransformed values
group_means <- runs %>%
  group_by(group) %>%
  summarise(m = mean(freq), sem = sd(freq) / sqrt(n()), .groups = "drop")

group_cols <- c(negctrl = "#8C8C8C", neg = "#5AD2FD", pos = "#FF8520", posctrl = "#8C8C8C")
set.seed(1)
fig1A_right <- ggplot(runs, aes(group, freq)) +
  geom_line(data = run_means, aes(group = run), colour = "grey45", linewidth = 0.35) +
  geom_jitter(aes(shape = run, fill = group), width = 0.18, height = 0, size = 1.6,
              stroke = 0, colour = "transparent") +
  geom_point(data = run_means, aes(shape = run), fill = "grey45", colour = "transparent",
             size = 1.9, stroke = 0) +
  geom_errorbar(data = group_means, aes(x = group, ymin = m - sem, ymax = m + sem, colour = group),
                inherit.aes = FALSE, width = 0.25, linewidth = 0.4) +
  geom_errorbar(data = group_means, aes(x = group, ymin = m, ymax = m, colour = group),
                inherit.aes = FALSE, width = 0.55, linewidth = 0.7) +
  scale_fill_manual(values = c(negctrl = "#C8C8C8", neg = "#ACE8FE", pos = "#FFC18C", posctrl = "#C8C8C8"),
                    guide = "none") +
  scale_colour_manual(values = group_cols, guide = "none") +
  scale_shape_manual(values = rep_len(21:25, nlevels(runs$run)), name = "dPCR run") +
  guides(shape = guide_legend(override.aes = list(fill = "grey45"))) +
  scale_x_discrete(limits = names(groups), labels = sub(" ", "\n", groups)) +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.4, base = 10),
                     breaks = c(0, 1, 10, 100, 1000, 10000)) +
  labs(x = NULL, y = "Positive partitions per 10,000",
       title = paste("Kruskal-Wallis P =", signif(kw$p.value, 1))) +
  theme_classic(base_size = 9)
print(fig1A_right)
ggsave("output/Fig1A_right.pdf", fig1A_right, width = 4.8, height = 3.4)
