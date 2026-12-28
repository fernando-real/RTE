# Script 3
# Elastic net logistic regression of platelet-associated HIV RNA (Fig. 4A)
#
# Outcome   : platelet-associated HIV RNA (positive = 1), 58 PLWH
# Predictors: immunological status, sex, age, clinical counts, and frequencies and
#             platelet-conjugate frequencies of the T-cell populations.
#             Double-negative (CD4-CD8-) T cells and RTE CD8 are excluded a priori.
# Steps     : 1. collinearity filter (|r| > 0.8), median imputation
#             2. choice of alpha by 5-fold cross-validation (same folds for each alpha)
#             3. AUC over 100 repeats of stratified 5-fold cross-validation
#             4. stability selection on 200 half-subsamples
#             5. permutation P values: step 4 repeated on 200 shuffles of the outcome;
#                per variable, and family-wise from the maximum selection frequency
#                across variables in each permutation
# The penalty is set at lambda.min. The analysis is exploratory.
#
# Input : data/RTE_data.xlsx (one row per individual)
# Output: output/Fig4A_elastic_net_results.csv, output/Fig4A.pdf
# =============================================================================

library(tidyverse)
library(readxl)
library(glmnet)
library(pROC)
library(parallel)

dir.create("output", showWarnings = FALSE)

############################################################
# 0. Settings
############################################################
DATA_FILE <- "data/RTE_data.xlsx"
LAMBDA    <- "lambda.min"   # lambda.1se is too sparse at n = 58 (22 events)
N_CV      <- 100            # repeats of 5-fold cross-validation (AUC)
N_SUB     <- 200            # subsamples for stability selection
N_PERM    <- 200            # permutations of the outcome labels
N_CORES   <- 1              # keep 1 on Windows

# stratified fold assignment (keeps positives and negatives in every fold)
strat_folds <- function(y, k) {
  f <- integer(length(y))
  for (cl in unique(y)) {
    i <- which(y == cl)
    f[i] <- sample(rep(1:k, length.out = length(i)))
  }
  f
}

############################################################
# 1. Load and recode
############################################################
df <- read_excel(DATA_FILE) %>%
  mutate(
    HIV_IN_PLATELETS_bin = case_when(
      HIV_IN_PLATELETS %in% c("positive", "Positive", "POS", "+") ~ 1,
      HIV_IN_PLATELETS %in% c("negative", "Negative", "NEG", "-") ~ 0,
      TRUE ~ NA_real_),
    SEX = factor(SEX)
  )

############################################################
# 2. Predictors (DN T cells and RTE CD8 excluded a priori)
############################################################
predictors <- c("STATUS", "SEX", "AGE",
                "CLINICAL_LYMPHOCYTES_per_ul", "CLINICAL_CD4_per_ul", "CLINICAL_CD8_per_ul",
                "CLINICAL_CD4_CD8_ratio", "CLINICAL_PLATELETS_per_ul",
                "FACS_CD4_RTE", "FACS_CD4_RTE_conjugatePT",
                "FACS_CD4", "FACS_CD4_conjugatePT",
                "FACS_CD8", "FACS_CD8_conjugatePT",
                "UMAP_CD4effector_freq", "UMAP_CD4effector_conjugate",
                "UMAP_CD4memory_freq",   "UMAP_CD4memory_conjugate",
                "UMAP_CD8effector_freq", "UMAP_CD8effector_conjugate",
                "UMAP_CD8memory_freq",   "UMAP_CD8memory_conjugate",
                "UMAP_CD4naive_freq",    "UMAP_CD4naive_conjugate",
                "UMAP_CD8naive_freq",    "UMAP_CD8naive_conjugate")

dat <- df %>%
  select(HIV_IN_PLATELETS_bin, all_of(predictors)) %>%
  drop_na(HIV_IN_PLATELETS_bin)

# collinearity filter: of any pair with |r| > 0.8, keep the first, drop the second
cor_matrix <- cor(dat %>% select(all_of(predictors)) %>% select(where(is.numeric)), use = "complete.obs")
to_remove <- character(0)
for (i in 1:(ncol(cor_matrix) - 1)) for (j in (i + 1):ncol(cor_matrix)) {
  if (abs(cor_matrix[i, j]) > 0.8 && !(colnames(cor_matrix)[j] %in% to_remove))
    to_remove <- c(to_remove, colnames(cor_matrix)[j])
}
cat("Removed for collinearity:", paste(to_remove, collapse = ", "), "\n")
predictors <- setdiff(predictors, to_remove)

# median imputation of missing values
dat <- dat %>% mutate(across(where(is.numeric), ~ ifelse(is.na(.x), median(.x, na.rm = TRUE), .x)))

# design matrix
x <- model.matrix(as.formula(paste("HIV_IN_PLATELETS_bin ~", paste(predictors, collapse = " + "))), data = dat)[, -1, drop = FALSE]
y <- dat$HIV_IN_PLATELETS_bin
cat("Individuals:", length(y), "(", sum(y), "positive )  Predictors:", ncol(x), "\n")

############################################################
# 3. Choose alpha (same stratified folds for every alpha)
############################################################
set.seed(123)
foldid <- strat_folds(y, 5)
alpha_grid <- c(0.25, 0.5, 0.75, 1)
cv_list <- lapply(alpha_grid, function(a)
  cv.glmnet(x, y, family = "binomial", alpha = a, foldid = foldid, type.measure = "deviance", standardize = TRUE))
best <- which.min(sapply(cv_list, function(z) min(z$cvm)))
best_alpha <- alpha_grid[best]
best_fit <- cv_list[[best]]
cat("Best alpha:", best_alpha, "\n")

############################################################
# 4. Coefficients of the final model
############################################################
coef_table <- tibble(variable = rownames(coef(best_fit, s = LAMBDA))[-1],
                     coefficient = as.numeric(coef(best_fit, s = LAMBDA))[-1]) %>%
  arrange(desc(abs(coefficient)))
print(filter(coef_table, coefficient != 0))

############################################################
# 5. Repeated cross-validated AUC
############################################################
set.seed(123)
auc_values <- numeric(N_CV)
for (r in 1:N_CV) {
  fold_id <- strat_folds(y, 5)
  pred_all <- rep(NA_real_, length(y))
  for (f in 1:5) {
    tr <- which(fold_id != f); te <- which(fold_id == f)
    fit <- cv.glmnet(x[tr, ], y[tr], family = "binomial", alpha = best_alpha,
                     foldid = strat_folds(y[tr], 5), standardize = TRUE)
    pred_all[te] <- as.numeric(predict(fit, newx = x[te, , drop = FALSE], s = LAMBDA, type = "response"))
  }
  auc_values[r] <- as.numeric(auc(roc(y, pred_all, quiet = TRUE)))
}
cat(sprintf("Repeated CV AUC = %.3f +/- %.3f\n", mean(auc_values), sd(auc_values)))

############################################################
# 6. Stability selection (half-subsamples of each class)
############################################################
stability <- function(x, y, n_sub) {
  sel <- matrix(0, n_sub, ncol(x), dimnames = list(NULL, colnames(x)))
  for (b in 1:n_sub) {
    idx <- c(sample(which(y == 0), floor(sum(y == 0) / 2)),
             sample(which(y == 1), floor(sum(y == 1) / 2)))
    fit <- cv.glmnet(x[idx, ], y[idx], family = "binomial", alpha = best_alpha, nfolds = 5, standardize = TRUE)
    sel[b, ] <- as.integer(as.matrix(coef(fit, s = LAMBDA))[-1, 1] != 0)
  }
  colMeans(sel)
}
set.seed(123)
selection_frequency <- stability(x, y, N_SUB)

############################################################
# 7. Permutation test: how often is each variable selected by chance?
#    Labels are shuffled, and step 6 is repeated on each shuffle.
############################################################
null <- do.call(rbind, mclapply(1:N_PERM, function(p) {
  set.seed(1000 + p); y_perm <- sample(y)
  set.seed(2000 + p); suppressWarnings(stability(x, y_perm, N_SUB))
}, mc.cores = N_CORES))
results <- tibble(variable = colnames(x),
                  selection_frequency = selection_frequency,
                  P_perm = (1 + colSums(sweep(null, 2, selection_frequency, ">="))) / (1 + N_PERM),
                  P_familywise = sapply(selection_frequency, function(s) (1 + sum(apply(null, 1, max) >= s)) / (1 + N_PERM))) %>%
  left_join(coef_table, by = "variable") %>%
  arrange(desc(selection_frequency))
print(results, n = Inf)
write.csv(results, "output/Fig4A_elastic_net_results.csv", row.names = FALSE)

############################################################
# 8. Fig. 4A: selection frequency, colour = permutation P
############################################################
labels <- c(
  UMAP_CD8effector_freq      = "% CD8+ T TEMRA-like among T cells (unsupervised)",
  UMAP_CD8memory_freq        = "% CD8+ T em-like among T cells (unsupervised)",
  UMAP_CD8naive_freq         = "% CD8+ T naïve-like among T cells (unsupervised)",
  UMAP_CD4naive_freq         = "% CD4+ T naïve-like among T cells (unsupervised)",
  UMAP_CD4memory_freq        = "% CD4+ T cm-like among T cells (unsupervised)",
  UMAP_CD4effector_freq      = "% CD4+ T em-like among T cells (unsupervised)",
  UMAP_CD4memory_conjugate   = "% CD42b+ among CD4+ T cm-like (unsupervised)",
  UMAP_CD4effector_conjugate = "% CD42b+ among CD4+ T em-like (unsupervised)",
  FACS_CD4_RTE               = "% RTE CD4 among CD4+ T cells (supervised)",
  FACS_CD4_RTE_conjugatePT   = "% CD42b+ among RTE CD4 (supervised)",
  FACS_CD8_conjugatePT       = "% CD42b+ among CD8+ T cells (supervised)",
  CLINICAL_CD4_per_ul        = "CD4+ T-cell count (clinical data)",
  CLINICAL_CD8_per_ul        = "CD8+ T-cell count (clinical data)",
  CLINICAL_CD4_CD8_ratio     = "CD4+/CD8+ T-cell ratio (clinical data)",
  CLINICAL_LYMPHOCYTES_per_ul = "Lymphocyte count (clinical data)",
  CLINICAL_PLATELETS_per_ul  = "Platelet count (clinical data)",
  STATUSresponder            = "Immunological status (clinical data)",
  SEXM = "Sex", AGE = "Age")
plot_data <- results %>%
  mutate(label = coalesce(unname(labels[variable]), variable),
         label = fct_reorder(label, selection_frequency))

fig4A <- ggplot(plot_data, aes(selection_frequency, label, fill = P_perm)) +
  geom_point(size = 3.5, shape = 21) +
  scale_fill_gradientn(colours = rev(c("#FFF5B0", "#FED976", "#FD8D3C", "#E31A1C", "#800026")),
                       trans = "log10", limits = c(0.004, 1), breaks = c(0.01, 0.05, 0.1, 1),
                       name = "Permutation P") +
  scale_x_continuous(limits = c(0, NA)) +
  labs(x = "Subsampling selection frequency", y = NULL,
       subtitle = sprintf("Elastic net, CV AUC = %.3f ± %.3f", mean(auc_values), sd(auc_values))) +
  theme_classic(base_size = 9) +
  theme(panel.grid.major.y = element_line(colour = "grey92"))
ggsave("output/Fig4A.pdf", fig4A, width = 7, height = 4.5, device = cairo_pdf)
