# Script 2
# Platelet-T-cell conjugates: comparison between T-cell subsets and correlations
# (Fig. 3B, 3C and 3D)
# Purpose: in PLWH negative or positive for platelet-associated HIV RNA,
#   A. compare the frequency of platelet conjugates (CD42b+) between the T-cell subsets of
#      the same individuals (Fig. 3B, CD4+ T cells; Fig. 3C, CD8+ T cells);
#   B. for each T-cell subset, assess the association between the frequency of the subset
#      and the frequency of conjugates formed within it (Fig. 3D).
#
# A. Friedman test within each group, then two-sided paired Wilcoxon signed-rank tests
#    (normal approximation) with Holm correction within each lineage and group.
#    Total T cells are shown but not tested. Naive-like cells are not compared with RTE CD4
#    because the two populations overlap.
# B. Primary analysis, all individuals:
#   - Spearman's rank correlation per subset and group.
#   - Difference between groups: interaction term of a linear model on ranks,
#     rank(freq) ~ rank(CD42b) * status; Benjamini-Hochberg (BH) q values across the
#     10 subsets.
#    Sensitivity analysis: outliers identified per subset and group by robust linear
#    regression (MASS::rlm; residual more than 3 scaled MADs from the median residual)
#    are removed and all tests repeated. They are drawn as open symbols.
#    Lines in the figure are least-squares fits on all individuals.
#
# Input : data/RTE_data.xlsx (one row per individual)
# Output: output/Fig3BC_statistics.csv, output/Fig3B.pdf, output/Fig3C.pdf,
#         output/Fig3D_statistics.csv, output/Fig3D.pdf
# =============================================================================

library(MASS)       # rlm; loaded first so that dplyr::select is not masked
library(ggplot2)
library(dplyr)
library(tidyr)
library(readxl)
library(cowplot)

dir.create("output", showWarnings = FALSE)
MAD_CUTOFF <- 3     # sensitivity rule: |residual - median| > 3 scaled MADs

wide <- read_excel("data/RTE_data.xlsx", sheet = 1)
FONT <- "sans"

# =============================================================================
# A. Conjugates compared between T-cell subsets (Fig. 3B and 3C)
# =============================================================================
# FlowSOM cluster columns: CD4effector = em-like, CD4memory = cm-like,
#                          CD8memory = em-like, CD8effector = TEMRA-like
subsets_CD4 <- c("CD4+ T (all)"     = "FACS_CD4_conjugatePT",
                 "na\u00efve-like" = "UMAP_CD4naive_conjugate",
                 "em-like"          = "UMAP_CD4effector_conjugate",
                 "cm-like"          = "UMAP_CD4memory_conjugate",
                 "RTE CD4"          = "FACS_CD4_RTE_conjugatePT")
subsets_CD8 <- c("CD8+ T (all)"     = "FACS_CD8_conjugatePT",
                 "na\u00efve-like" = "UMAP_CD8naive_conjugate",
                 "em-like"          = "UMAP_CD8memory_conjugate",
                 "TEMRA-like"       = "UMAP_CD8effector_conjugate")
# compared pairs (positions in the lists above) and height of their bracket in the figure
pairs_CD4 <- data.frame(a = c(3, 2, 2, 4, 3), b = c(4, 3, 4, 5, 5), level = c(1, 2, 3, 2, 4))
pairs_CD8 <- data.frame(a = c(2, 3, 2), b = c(3, 4, 4), level = c(1, 1, 2))

compare_subsets <- function(subsets, pairs, group) {
  m <- sapply(wide[wide$HIV_IN_PLATELETS == group, subsets], as.numeric)
  m <- m[complete.cases(m), ]
  colnames(m) <- names(subsets)
  p <- mapply(function(a, b) wilcox.test(m[, a], m[, b], paired = TRUE,
                                         exact = FALSE, correct = FALSE)$p.value,
              pairs$a, pairs$b)
  tibble(status = group, n = nrow(m),
         subset1 = names(subsets)[pairs$a], subset2 = names(subsets)[pairs$b],
         median1 = apply(m, 2, median)[pairs$a], median2 = apply(m, 2, median)[pairs$b],
         p_friedman = friedman.test(m[, -1])$p.value,      # total T cells (column 1) not tested
         p_wilcoxon = p, p_holm = p.adjust(p, "holm"),
         a = pairs$a, b = pairs$b, level = pairs$level)
}

fmt_holm <- function(p) ifelse(p < 0.0001, "<0.0001", ifelse(p < 0.01, sprintf("%.4f", p), sprintf("%.3f", p)))

plot_subsets <- function(subsets, tests, y_max) {
  long <- wide %>%
    dplyr::select(status = HIV_IN_PLATELETS, all_of(subsets)) %>%
    mutate(across(-status, as.numeric)) %>%
    drop_na() %>%
    pivot_longer(-status, names_to = "subset", values_to = "conj") %>%
    mutate(subset = factor(subset, levels = names(subsets)))
  brackets <- tests %>%                                    # only P < 0.05 is indicated
    filter(p_holm < 0.05) %>%
    mutate(y = y_max * (1.02 + 0.09 * level), label = fmt_holm(p_holm))
  set.seed(1)
  ggplot(long, aes(subset, conj)) +
    geom_jitter(aes(fill = status), shape = 21, stroke = 0, colour = "transparent",
                width = 0.18, height = 0, size = 1.6) +
    stat_summary(aes(colour = status), fun.data = mean_se, geom = "errorbar", width = 0.3, linewidth = 0.5) +
    stat_summary(aes(colour = status), fun = mean, geom = "crossbar", width = 0.6, linewidth = 0.35) +
    geom_segment(data = brackets, aes(x = a + 0.05, xend = b - 0.05, y = y, yend = y), linewidth = 0.4) +
    geom_segment(data = brackets, aes(x = a + 0.05, xend = a + 0.05, y = y - 0.02 * y_max, yend = y), linewidth = 0.4) +
    geom_segment(data = brackets, aes(x = b - 0.05, xend = b - 0.05, y = y - 0.02 * y_max, yend = y), linewidth = 0.4) +
    geom_text(data = brackets, aes(x = (a + b) / 2, y = y, label = label), vjust = -0.35, size = 2.5, family = FONT) +
    facet_wrap(~status) +
    scale_fill_manual(values = c(negative = "#ACE0FE", positive = "#FFC18C"), guide = "none") +
    scale_colour_manual(values = c(negative = "#5AC8FD", positive = "#FF8520"), guide = "none") +
    scale_y_continuous(limits = c(0, y_max * 1.48), breaks = seq(0, y_max, length.out = 5),
                       expand = expansion(mult = c(0.02, 0))) +
    labs(x = NULL, y = "Frequency of CD42b+ among subtype (%)",
         title = "Platelet-associated HIV RNA") +
    theme_classic(base_size = 9, base_family = FONT) +
    theme(plot.title = element_text(size = 9, hjust = 0.5), strip.background = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, colour = "black"))
}

tests_CD4 <- bind_rows(compare_subsets(subsets_CD4, pairs_CD4, "negative"),
                       compare_subsets(subsets_CD4, pairs_CD4, "positive"))
tests_CD8 <- bind_rows(compare_subsets(subsets_CD8, pairs_CD8, "negative"),
                       compare_subsets(subsets_CD8, pairs_CD8, "positive"))
tests_BC <- bind_rows("3B" = tests_CD4, "3C" = tests_CD8, .id = "figure") %>%
  dplyr::select(-a, -b, -level)
print(tests_BC, n = Inf, width = Inf)
write.csv(tests_BC, "output/Fig3BC_statistics.csv", row.names = FALSE)

fig3B <- plot_subsets(subsets_CD4, tests_CD4, 80)
fig3C <- plot_subsets(subsets_CD8, tests_CD8, 100)
print(fig3B); print(fig3C)
ggsave("output/Fig3B.pdf", fig3B, width = 5.2, height = 3.4, device = cairo_pdf)
ggsave("output/Fig3C.pdf", fig3C, width = 4.6, height = 3.4, device = cairo_pdf)

# =============================================================================
# B. Subset frequency vs conjugates formed within the subset (Fig. 3D)
# =============================================================================
# ---- Data: one row per individual and subset --------------------------------
# subset = c(column with its frequency, column with its CD42b+ frequency)
columns <- list(
  CD4         = c("FACS_CD4",              "FACS_CD4_conjugatePT"),
  CD4naive    = c("UMAP_CD4naive_freq",    "UMAP_CD4naive_conjugate"),
  CD4effector = c("UMAP_CD4effector_freq", "UMAP_CD4effector_conjugate"),
  CD4memory   = c("UMAP_CD4memory_freq",   "UMAP_CD4memory_conjugate"),
  RTECD4      = c("FACS_CD4_RTE",          "FACS_CD4_RTE_conjugatePT"),
  CD8         = c("FACS_CD8",              "FACS_CD8_conjugatePT"),
  CD8naive    = c("UMAP_CD8naive_freq",    "UMAP_CD8naive_conjugate"),
  CD8effector = c("UMAP_CD8effector_freq", "UMAP_CD8effector_conjugate"),
  CD8memory   = c("UMAP_CD8memory_freq",   "UMAP_CD8memory_conjugate"),
  RTECD8      = c("FACS_CD8_RTE",          "FACS_CD8_RTE_conjugatePT"))

df_panel <- bind_rows(lapply(names(columns), function(cl) {
  tibble(cell   = cl,
         status = wide$HIV_IN_PLATELETS,
         freq   = as.numeric(wide[[columns[[cl]][1]]]),
         CD42b  = as.numeric(wide[[columns[[cl]][2]]]))
})) %>%
  filter(!is.na(freq), !is.na(CD42b)) %>%
  mutate(cell   = factor(cell, levels = names(columns)),
         status = factor(status, levels = c("negative", "positive")))

# ---- Sensitivity flag: robust fit, 3 scaled MADs ----------------------------
flag_outliers <- function(d) {
  m <- try(rlm(freq ~ CD42b, data = d, maxit = 100), silent = TRUE)
  if (inherits(m, "try-error")) { d$outlier <- FALSE; return(d) }
  r <- residuals(m)
  s <- mad(r)                       # scaled MAD (x 1.4826), centred on median
  d$outlier <- if (s > 0) abs(r - median(r)) > MAD_CUTOFF * s else FALSE
  d
}
df_panel <- df_panel %>%
  group_by(cell, status) %>%
  group_modify(~ flag_outliers(.x)) %>%
  ungroup()

# ---- Tests ------------------------------------------------------------------
spear <- function(d) {
  ct <- suppressWarnings(cor.test(d$CD42b, d$freq, method = "spearman", exact = FALSE))
  tibble(n = nrow(d), rho = unname(ct$estimate), p = ct$p.value)
}
interaction_p <- function(d) {
  d <- d %>% mutate(r_freq = rank(freq), r_conj = rank(CD42b))
  fit <- lm(r_freq ~ r_conj * status, data = d)
  summary(fit)$coefficients["r_conj:statuspositive", "Pr(>|t|)"]
}

# Primary (all points) and sensitivity (flagged points removed)
per_group <- bind_rows(
  df_panel %>% group_by(cell, status) %>% group_modify(~ spear(.x)) %>%
    ungroup() %>% mutate(analysis = "all"),
  df_panel %>% filter(!outlier) %>% group_by(cell, status) %>%
    group_modify(~ spear(.x)) %>% ungroup() %>% mutate(analysis = "sens")
)

per_cell <- bind_rows(
  df_panel %>% group_by(cell) %>%
    summarise(p_int = interaction_p(pick(everything())), .groups = "drop") %>%
    mutate(analysis = "all"),
  df_panel %>% filter(!outlier) %>% group_by(cell) %>%
    summarise(p_int = interaction_p(pick(everything())), .groups = "drop") %>%
    mutate(analysis = "sens")
) %>%
  group_by(analysis) %>% mutate(q_int_BH = p.adjust(p_int, "BH")) %>% ungroup()

stats_table <- per_group %>%
  pivot_wider(names_from = analysis, values_from = c(n, rho, p)) %>%
  left_join(per_cell %>% pivot_wider(names_from = analysis,
                                     values_from = c(p_int, q_int_BH)),
            by = "cell") %>%
  arrange(cell, status) %>%
  dplyr::select(cell, status,
                n_all, rho_all, p_all, p_int_all, q_int_BH_all,
                n_sens, rho_sens, p_sens, p_int_sens, q_int_BH_sens)

write.csv(stats_table, "output/Fig3D_statistics.csv", row.names = FALSE)
print(stats_table, n = Inf, width = Inf)


# ---- Fig. 3D: row 1 CD4+ subsets, row 2 CD8+ subsets ------------------------
col_status <- c(negative = "lightblue", positive = "orange")   # points and lines
col_text   <- c(negative = "#6BAED6",  positive = "orange")    # stat lines (a touch deeper blue for legibility)

panel_titles <- c(CD4 = "CD4+ T (all)", CD4naive = "CD4+ T na\u00efve-like",
                  CD4effector = "CD4+ T em-like", CD4memory = "CD4+ T cm-like",
                  RTECD4 = "RTE CD4",
                  CD8 = "CD8+ T (all)", CD8naive = "CD8+ T na\u00efve-like",
                  CD8effector = "CD8+ T TEMRA-like", CD8memory = "CD8+ T em-like",
                  RTECD8 = "RTE CD8")
row_CD4 <- c("CD4", "CD4naive", "CD4effector", "CD4memory", "RTECD4")
row_CD8 <- c("CD8", "CD8naive", "CD8memory", "CD8effector")  

fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", paste("=", formatC(signif(p, 2), format = "fg", digits = 2, flag = "#")))
fmt_r <- function(r) sub("-", "\u2212", sprintf("%.2f", r))

df_plot <- df_panel %>%
  mutate(point_type = ifelse(outlier, "flagged", "kept"))

make_panel <- function(cl) {
  d  <- df_plot %>% filter(cell == cl)
  st <- stats_table %>% filter(cell == cl)
  sn <- st %>% filter(status == "negative"); sp <- st %>% filter(status == "positive")
  lines <- list(
    list(txt = paste0("Neg: \u03c1 = ", fmt_r(sn$rho_all), ", P ", fmt_p(sn$p_all)),
         col = col_text["negative"], bold = sn$p_all < 0.05),
    list(txt = paste0("Pos: \u03c1 = ", fmt_r(sp$rho_all), ", P ", fmt_p(sp$p_all)),
         col = col_text["positive"], bold = sp$p_all < 0.05),
    list(txt = paste0("Int. P ", fmt_p(st$p_int_all[1]), " (sens. ",
                      sub("= ", "", fmt_p(st$p_int_sens[1])), ")"),
         col = "black", bold = st$p_int_all[1] < 0.05))
  g <- ggplot(d, aes(x = CD42b, y = freq, colour = status)) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.7) +
    geom_point(aes(shape = point_type), size = 1.6, stroke = 0.8) +
    scale_colour_manual(values = col_status, drop = FALSE,
                        labels = c(negative = "negative", positive = "positive"), name = NULL) +
    scale_shape_manual(values = c(kept = 16, flagged = 1), drop = FALSE,
                       breaks = "flagged", labels = "flagged outlier (sensitivity only)", name = NULL) +
    guides(colour = guide_legend(order = 1, override.aes = list(shape = 16)),
           shape  = guide_legend(order = 2, override.aes = list(colour = "grey50"))) +
    scale_x_continuous(expand = expansion(mult = 0.05)) +
    scale_y_continuous(expand = expansion(mult = 0.06)) +
    coord_cartesian(clip = "off") +
    labs(title = panel_titles[[cl]], x = NULL, y = NULL) +
    theme_classic(base_size = 9, base_family = FONT) +
    theme(aspect.ratio = 1,                                  # square panels
          text = element_text(family = FONT),
          plot.title = element_text(face = "bold", size = 9, hjust = 0.5,
                                    margin = margin(b = 34)), # room for 3 stat lines
          axis.text = element_text(size = 7, colour = "black"),
          legend.text = element_text(size = 8),
          legend.position = "none",
          plot.margin = margin(2, 6, 2, 2))
  for (i in seq_along(lines)) {
    g <- g + annotation_custom(
      grid::textGrob(lines[[i]]$txt, x = 0.5,
                     y = unit(1, "npc") + unit(3.2 - (i - 1) * 1.05, "lines"),
                     gp = grid::gpar(col = lines[[i]]$col, fontsize = 7, fontfamily = FONT,
                                     fontface = ifelse(lines[[i]]$bold, "bold", "plain"))),
      xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf)
  }
  g
}

panels <- lapply(c(row_CD4, row_CD8), make_panel); names(panels) <- c(row_CD4, row_CD8)
legend <- get_plot_component(panels[["CD4naive"]] + theme(legend.position = "top",
                                                  legend.box = "horizontal"),
                             "guide-box-top", return_all = TRUE)
if (is.list(legend) && !inherits(legend, "grob")) legend <- legend[[1]]

row_plot <- function(cells, pad) {
  core <- plot_grid(plotlist = panels[cells], nrow = 1, align = "hv")
  core <- plot_grid(NULL, core, NULL, nrow = 1, rel_widths = c(pad, length(cells), pad))
  ylab <- ggdraw() + draw_label("Frequency of subtype (%)", angle = 90, size = 9,
                                fontface = "bold", fontfamily = FONT)
  xlab <- ggdraw() + draw_label("Frequency of CD42b+ among subtype (%)", size = 9,
                                fontface = "bold", fontfamily = FONT)
  plot_grid(plot_grid(ylab, core, nrow = 1, rel_widths = c(0.04, 1)),
            xlab, ncol = 1, rel_heights = c(1, 0.06))
}
pltCD42b <- plot_grid(legend,
                      row_plot(row_CD4, 0),
                      row_plot(row_CD8, 0.5),
                      ncol = 1, rel_heights = c(0.06, 1, 1))
print(pltCD42b)

ggsave("output/Fig3D.pdf", pltCD42b, width = 7.2, height = 4.9, device = cairo_pdf)
