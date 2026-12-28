# Script 4
# Factor analysis of mixed data (FAMD) (Fig. 4B)
#
# 1. Active variables: sex and 26 clinical and flow cytometry parameters.
#    Immunological status (IR/InR), platelet-associated HIV RNA (negative/positive) and
#    their combination (4 groups) are supplementary: they are projected on the map but do
#    not contribute to the dimensions.
# 2. Missing values are imputed with mice (predictive mean matching, m = 5, maxit = 50,
#    seed 123; first completed data set).
# 3. FactoMineR::FAMD (ncp = 5).
# 4. Tests:
#    - MANOVA (Wilks) on Dim1 and Dim2 across the 4 groups, then pairwise Wilcoxon
#      rank-sum tests per dimension (Benjamini-Hochberg correction).
#    - Individuals are projected onto the direction of the RTE CD4 loading in the
#      Dim1-Dim2 plane; positive and negative individuals are compared within IR and
#      within InR (two-sided Mann-Whitney tests).
# 5. Plot: individuals, 95% confidence ellipses of the 4 group means and direction of the
#    RTE CD4 loading (dashed axis). The sign of a FAMD axis is arbitrary; it is set so that
#    InR lie on the right and IR positive for platelet-associated HIV RNA below 0 on Dim2.
#
# Input : data/RTE_data.xlsx (one row per individual)
# Output: output/Fig4B_FAMD_results.xlsx, output/Fig4B.pdf
# =============================================================================

library(readxl)
library(mice)
library(FactoMineR)
library(ggplot2)
library(ggpubr)
library(openxlsx)

dir.create("output", showWarnings = FALSE)

# ---------- 1. Data ----------
d <- as.data.frame(read_excel("data/RTE_data.xlsx", sheet = 1))
names(d) <- gsub("-", "_", names(d))
num <- c("AGE","CLINICAL_LYMPHOCYTES_per_ul","CLINICAL_CD4_per_ul","CLINICAL_CD8_per_ul","CLINICAL_CD4_CD8_ratio",
  "CLINICAL_PLATELETS_per_ul","FACS_CD4_RTE","FACS_CD4_RTE_conjugatePT","FACS_CD4","FACS_CD4_conjugatePT","FACS_CD8",
  "FACS_CD8_conjugatePT","FACS_DN","FACS_DN_conjugatePT","UMAP_CD4effector_freq","UMAP_CD4effector_conjugate",
  "UMAP_CD4memory_freq","UMAP_CD4memory_conjugate","UMAP_CD8effector_freq","UMAP_CD8effector_conjugate",
  "UMAP_CD8memory_freq","UMAP_CD8memory_conjugate","UMAP_CD4naive_freq","UMAP_CD4naive_conjugate",
  "UMAP_CD8naive_freq","UMAP_CD8naive_conjugate")
st <- ifelse(d$STATUS == "responder", "IR", "InR")
s2 <- paste0(ifelse(st == "IR", ifelse(d$HIV_IN_PLATELETS == "negative", "1", "2"),
                                ifelse(d$HIV_IN_PLATELETS == "negative", "3", "4")), st, d$HIV_IN_PLATELETS)
X <- data.frame(status = factor(st), status2 = factor(s2), PCRtest = factor(d$HIV_IN_PLATELETS),
                SEX = factor(d$SEX), d[num], check.names = FALSE)

# ---------- 2. Imputation ----------
set.seed(123)
imp <- complete(mice(X, method = "pmm", m = 5, maxit = 50, printFlag = FALSE, seed = 123))

# ---------- 3. FAMD ----------
sup <- which(names(imp) %in% c("status", "status2", "PCRtest"))
res <- FAMD(imp, graph = FALSE, ncp = 5, sup.var = sup)
eig <- res$eig[1:2, 2]

co <- as.data.frame(res$ind$coord)
co$group <- imp$status2
co$imm <- factor(ifelse(grepl("InR", co$group), "InR", "IR"), levels = c("IR", "InR"))
co$hiv <- factor(ifelse(grepl("positive", co$group), "pos", "neg"), levels = c("neg", "pos"))
qv <- as.data.frame(res$quanti.var$coord)

# orientation (sign of an FAMD axis is arbitrary): InR on the right of Dim1, IR HIVpos below 0 on Dim2
s1 <- if (mean(co$Dim.1[co$imm == "InR"]) < 0) -1 else 1
s2 <- if (mean(co$Dim.2[co$group == "2IRpositive"]) > 0) -1 else 1
sgn <- c(Dim.1 = s1, Dim.2 = s2)
for (k in names(sgn)) { co[[k]] <- co[[k]] * sgn[k]; qv[[k]] <- qv[[k]] * sgn[k] }

# ---------- 4. Tests ----------
wil  <- summary(manova(cbind(Dim.1, Dim.2) ~ group, data = co), test = "Wilks")$stats[1, ]
pw1  <- pairwise.wilcox.test(co$Dim.1, co$group, p.adjust.method = "BH")$p.value
pw2  <- pairwise.wilcox.test(co$Dim.2, co$group, p.adjust.method = "BH")$p.value
pairs <- na.omit(data.frame(group1 = rep(rownames(pw1), ncol(pw1)), group2 = rep(colnames(pw1), each = nrow(pw1)),
                            P_BH_Dim1 = as.vector(pw1), P_BH_Dim2 = as.vector(pw2)))

u <- unlist(qv["FACS_CD4_RTE", c("Dim.1", "Dim.2")]); u <- u / sqrt(sum(u^2))
co$RTE_axis <- as.vector(as.matrix(co[, c("Dim.1", "Dim.2")]) %*% u)
mw <- function(a, b) wilcox.test(a, b, exact = FALSE)$p.value
rte_tests <- data.frame(
  comparison = c("IR HIVpos vs IR HIVneg", "InR HIVpos vs InR HIVneg", "IR HIVpos vs all InR"),
  P_MannWhitney = c(with(co, mw(RTE_axis[group == "2IRpositive"],  RTE_axis[group == "1IRnegative"])),
                    with(co, mw(RTE_axis[group == "4InRpositive"], RTE_axis[group == "3InRnegative"])),
                    with(co, mw(RTE_axis[group == "2IRpositive"],  RTE_axis[imm == "InR"]))))
cen <- aggregate(cbind(Dim.1, Dim.2, RTE_axis) ~ group, co, mean)
med <- aggregate(RTE_axis ~ group, co, median); names(med)[2] <- "RTE_axis_median"
grp_summary <- merge(merge(as.data.frame(table(group = co$group)), cen, by = "group"), med, by = "group")
names(grp_summary)[names(grp_summary) == "Freq"] <- "n"

# ---------- 5. Complete FAMD results table ----------
tidy <- function(m, id = "variable") { m <- as.data.frame(m); out <- data.frame(rownames(m), m, check.names = FALSE); names(out)[1] <- id; out }
flip_cols <- function(df) { for (k in names(sgn)) if (k %in% names(df)) df[[k]] <- df[[k]] * sgn[k]; df }
sheets <- list(
  eigenvalues        = tidy(res$eig, "dimension"),
  quanti_var_coord   = flip_cols(tidy(res$quanti.var$coord)),
  quanti_var_cos2    = tidy(res$quanti.var$cos2),
  quanti_var_contrib = tidy(res$quanti.var$contrib),
  quali_var_coord    = flip_cols(tidy(res$quali.var$coord, "category")),
  quali_var_contrib  = tidy(res$quali.var$contrib, "category"),
  all_var_coord_eta2 = tidy(res$var$coord),
  all_var_contrib    = tidy(res$var$contrib),
  supp_categories_coord  = flip_cols(tidy(res$quali.sup$coord, "category")),
  supp_categories_vtest  = tidy(res$quali.sup$v.test, "category"),
  supp_variables_eta2    = tidy(res$quali.sup$eta2),
  individuals_coord  = data.frame(ind = d$indiviual_code_UMAP, status = imp$status, platelet_HIV = imp$PCRtest,
                                  co[, c(paste0("Dim.", 1:5), "RTE_axis")]),
  group_summary      = grp_summary,
  test_MANOVA_4groups = data.frame(test = "Wilks", t(wil), check.names = FALSE),
  test_pairwise_Wilcoxon = pairs,
  test_RTE_axis      = rte_tests
)
wb <- createWorkbook()
for (nm in names(sheets)) { addWorksheet(wb, nm); writeData(wb, nm, sheets[[nm]]); setColWidths(wb, nm, cols = 1:ncol(sheets[[nm]]), widths = "auto") }
saveWorkbook(wb, "output/Fig4B_FAMD_results.xlsx", overwrite = TRUE)

# ---------- 6. Figure ----------
negc <- "#A6DFF7"; posc <- "#F0A170"; rtec <- "#7B3294"
lim <- max(abs(co[, c("Dim.1", "Dim.2")])) + 0.6
L <- lim * 0.95
rte_line <- data.frame(x = -u[1] * L, y = -u[2] * L, xend = u[1] * L, yend = u[2] * L)

p <- ggplot(co, aes(Dim.1, Dim.2)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_segment(data = rte_line, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE,
               linetype = "22", colour = rtec, linewidth = 0.5, arrow = arrow(length = unit(2, "mm"), type = "closed")) +
  annotate("text", x =  u[1] * L, y =  u[2] * L, label = "High RTE CD4", colour = rtec, size = 2.6, hjust = 0.2, vjust = -0.7, fontface = "bold") +
  annotate("text", x = -u[1] * L, y = -u[2] * L, label = "Low RTE CD4",  colour = rtec, size = 2.6, hjust = 0.8, vjust = 1.6,  fontface = "bold") +
  stat_conf_ellipse(aes(group = group, colour = hiv, linetype = imm), geom = "path", linewidth = 0.6, show.legend = FALSE) +
  geom_point(aes(fill = hiv, shape = imm), size = 2.4, stroke = 0, colour = "transparent", alpha = 0.9) +
  annotate("text", x = -lim * 0.98, y = lim * 0.98, label = "IR",  fontface = "bold", size = 3.4, hjust = 0, vjust = 1) +
  annotate("text", x =  lim * 0.98, y = lim * 0.98, label = "InR", fontface = "bold", size = 3.4, hjust = 1, vjust = 1) +
  scale_fill_manual(values = c(neg = negc, pos = posc), name = NULL,
                    labels = c(neg = expression(HIV^neg~platelets), pos = expression(HIV^pos~platelets))) +
  scale_colour_manual(values = c(neg = "#3DB5E6", pos = "#D9772F"), guide = "none") +
  scale_shape_manual(values = c(IR = 21, InR = 24), name = NULL,
                     labels = c(IR = "Immune responders (IR)", InR = "Non-responders (InR)")) +
  scale_linetype_manual(values = c(IR = "solid", InR = "42")) +
  guides(fill  = guide_legend(order = 2, override.aes = list(shape = 21, size = 2.6)),
         shape = guide_legend(order = 1, override.aes = list(fill = "white", colour = "black", stroke = 0.35, size = 2.6))) +
  coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
  labs(x = sprintf("Dim1 (%.1f%%)", eig[1]), y = sprintf("Dim2 (%.1f%%)", eig[2])) +
  theme_classic(base_size = 8) +
  theme(legend.position = "bottom", legend.box = "vertical",
        legend.spacing.y = unit(0, "mm"), legend.margin = margin(0, 0, 0, 0))
ggsave("output/Fig4B.pdf", p, width = 3.6, height = 4.3)

cat(sprintf("Dim1 %.1f%%, Dim2 %.1f%% | MANOVA (4 groups) P = %.2g\n", eig[1], eig[2], wil["Pr(>F)"]))
print(rte_tests, row.names = FALSE)
