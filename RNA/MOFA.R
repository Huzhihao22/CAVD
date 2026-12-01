# 0. PATHS AND PARAMETERS ---------------------------------------------------
data_dir  <- "data"
out_dir   <- "output"
fig_dir   <- file.path(out_dir, "figures")
tab_dir   <- file.path(out_dir, "tables")
model_dir <- file.path(out_dir, "models")

for (d in c(out_dir, fig_dir, tab_dir, model_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

clinical_file <- file.path(data_dir, "clinical", "sample_metadata.csv")

# One matrix per view: features in rows, samples in columns.
view_files <- c(
  pbmc            = file.path(data_dir, "views", "pbmc_celltype_proportions.csv"),
  valve           = file.path(data_dir, "views", "valve_celltype_proportions.csv"),
  Amide           = file.path(data_dir, "views", "Amide.csv"),
  C18             = file.path(data_dir, "views", "C18.csv"),
  DIA             = file.path(data_dir, "views", "4DDIA.csv"),
  Lipidomics      = file.path(data_dir, "views", "Lipidomics.csv"),
  N_Glycoproteome = file.path(data_dir, "views", "N_Glycoproteome.csv")
)

composition_views   <- c("pbmc", "valve")  # CLR-transformed before MOFA
FACTOR_OF_INTEREST  <- "Factor4"
N_FACTORS           <- 10                  # choose for your dataset
N_TOP               <- 20                  # top weights shown / carried forward
N_AUC               <- 5                   # features finally used for scoring
N_LABELS            <- 20                  # labels on the PCA biplot
MAX_MISSING         <- NULL                # NULL: keep all, then impute
SEED                <- NULL                # NULL: no fixed seed
USE_BASILISK        <- FALSE               # TRUE: let MOFA2 build its Python env

PDF_DEVICE <- if (capabilities("cairo")) grDevices::cairo_pdf else "pdf"

pkgs <- c(
  "ggplot2", "patchwork", "ggrepel", "pROC", "compositions",
  "MOFA2", "vegan", "clusterProfiler", "enrichplot", "org.Hs.eg.db",
  "glmnet"
)
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    stop("Missing package: ", p, ". See README.md for installation.")
  }
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}

theme_set(
  theme_minimal(base_size = 7, base_family = "Arial") +
    theme(
      panel.grid   = element_blank(),
      axis.line    = element_line(colour = "black", linewidth = 0.3),
      axis.ticks   = element_line(colour = "black", linewidth = 0.3),
      axis.text    = element_text(colour = "black"),
      plot.title   = element_text(hjust = 0.5)
    )
)

COL_GROUP <- c(Control = "#007EB7", Disease = "#9F0001")


# 1. CLINICAL TABLE ---------------------------------------------------------
stopifnot(file.exists(clinical_file))
meta <- read.csv(clinical_file, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot("SampleID" %in% names(meta))
meta$SampleID <- as.character(meta$SampleID)

if (!"Group" %in% names(meta)) {
  stop("Clinical table must contain a 'Group' column with Disease / Control.")
}
meta$Group <- as.character(meta$Group)
meta$Group[meta$Group %in% c("Normal", "normal", "Control", "control")] <- "Control"
meta$Group[meta$Group %in% c("Disease", "disease", "Calcified", "Thicken")] <- "Disease"
meta$Group <- factor(meta$Group, levels = c("Control", "Disease"))
if (anyNA(meta$Group)) stop("Group could not be mapped to Disease / Control.")

if ("Gender" %in% names(meta)) {
  meta$Gender <- factor(meta$Gender, levels = intersect(c("F", "M"), unique(meta$Gender)))
}
if ("Number" %in% names(meta)) {
  number <- ifelse(is.na(meta$Number), "None", as.character(meta$Number))
  number[number %in% c("Normal", "normal")] <- "None"
  meta$Number <- factor(number, levels = intersect(c("None", "Two", "Three"), unique(number)))
}

rownames(meta) <- meta$SampleID


# 2. READ AND ALIGN THE MOLECULAR VIEWS -------------------------------------
views <- list()
for (v in names(view_files)) {
  f <- view_files[[v]]
  if (!file.exists(f)) stop("Input file not found: ", f)
  ext <- tolower(tools::file_ext(f))
  if (ext == "rds") {
    m <- readRDS(f)
  } else if (ext == "csv") {
    m <- read.csv(f, row.names = 1, check.names = FALSE)
  } else if (ext %in% c("tsv", "txt")) {
    m <- read.delim(f, row.names = 1, check.names = FALSE)
  } else {
    stop("Unsupported input format: ", ext)
  }
  m <- as.matrix(m)
  if (!is.numeric(m)) stop("View is not numeric: ", f)
  storage.mode(m) <- "double"
  m[!is.finite(m)] <- NA_real_
  views[[v]] <- m[rowSums(!is.na(m)) > 0, , drop = FALSE]
}

# CLR for cell-type proportions (zeros replaced by a small pseudo-value).
for (v in intersect(composition_views, names(views))) {
  m <- views[[v]]
  if (anyNA(m)) stop("CLR view contains NA: ", v)
  if (any(m <= 0)) {
    positive <- m[m > 0]
    if (length(positive) == 0) stop("No positive proportions in view: ", v)
    m[m <= 0] <- min(positive) / 10
  }
  views[[v]] <- t(compositions::clr(compositions::acomp(t(m))))
}

# Union of samples, identical column order in every view.
all_samples <- sort(unique(unlist(lapply(views, colnames))))
for (v in names(views)) {
  m <- views[[v]]
  shared <- intersect(colnames(m), all_samples)
  out <- matrix(
    NA_real_, nrow = nrow(m), ncol = length(all_samples),
    dimnames = list(rownames(m), all_samples)
  )
  out[, shared] <- m[, shared, drop = FALSE]
  views[[v]] <- out
}

qc <- data.frame(view = names(views), n_features = NA_integer_,
                 n_samples = NA_integer_, missing_pct = NA_real_)
for (i in seq_along(views)) {
  m <- views[[i]]
  qc$n_features[i]  <- nrow(m)
  qc$n_samples[i]   <- sum(colSums(!is.na(m)) > 0)
  qc$missing_pct[i] <- round(mean(is.na(m)) * 100, 1)
}
write.csv(qc, file.path(tab_dir, "01_view_summary.csv"), row.names = FALSE)
print(qc)


# 3. TRAIN MOFA+ ------------------------------------------------------------
mofa <- MOFA2::create_mofa(views)

sample_order <- mofa@samples_metadata$sample
sm <- merge(mofa@samples_metadata, meta,
            by.x = "sample", by.y = "SampleID",
            all.x = TRUE, sort = FALSE)
sm <- sm[match(sample_order, sm$sample), , drop = FALSE]
rownames(sm) <- sm$sample
mofa@samples_metadata <- sm

model_opts <- MOFA2::get_default_model_options(mofa)
model_opts$num_factors <- N_FACTORS

train_opts <- MOFA2::get_default_training_options(mofa)
if (!is.null(SEED)) train_opts$seed <- SEED

data_opts <- MOFA2::get_default_data_options(mofa)
data_opts$scale_views <- FALSE

mofa <- MOFA2::prepare_mofa(
  mofa,
  data_options = data_opts,
  model_options = model_opts,
  training_options = train_opts
)
mofa <- MOFA2::run_mofa(
  mofa,
  outfile = file.path(model_dir, "mofa.hdf5"),
  save_data = TRUE,
  use_basilisk = USE_BASILISK
)
saveRDS(mofa, file.path(model_dir, "mofa.rds"))


# 4. VARIANCE EXPLAINED -------------------------------------------
r2 <- MOFA2::get_variance_explained(mofa, as.data.frame = TRUE)$r2_per_factor
r2$value[!is.finite(r2$value)] <- 0
r2_agg <- aggregate(value ~ view + factor, data = r2, FUN = mean, na.rm = TRUE)
r2_agg$factor <- factor(
  r2_agg$factor,
  levels = unique(r2_agg$factor[order(as.integer(gsub("\\D", "", r2_agg$factor)))])
)
p_var <- ggplot(r2_agg, aes(factor, view, fill = value)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  scale_fill_gradientn(
    colours = c("#FFFFCC", "#FEB24C", "#B10026"),
    name = "Variance\nexplained (%)"
  ) +
  labs(x = NULL, y = NULL)
ggsave(file.path(fig_dir, "Fig4E_variance_explained.pdf"), p_var,
       width = 3.4, height = 2.6, device = PDF_DEVICE)


# 5. FACTOR SCORES AND COVARIATE ASSOCIATION ----------------------
fs_list <- MOFA2::get_factors(mofa, factors = "all")
fs <- do.call(rbind, fs_list)
fs <- as.data.frame(fs)
fs$sample <- rownames(fs)
dat <- merge(fs, mofa@samples_metadata, by = "sample", all.x = TRUE, sort = FALSE)

factor_cols <- grep("^Factor[1-10]+$", names(fs), value = TRUE)
covariates  <- c("Group", "Gender", "Age")

assoc <- data.frame()
for (f in factor_cols) {
  for (cv in covariates) {
    if (!cv %in% names(dat)) next
    d <- dat[, c(f, cv)]
    names(d) <- c("score", "covariate")
    d <- d[stats::complete.cases(d), , drop = FALSE]
    if (nrow(d) < 3 || length(unique(d$covariate)) < 2) next

    if (is.numeric(d$covariate) && length(unique(d$covariate)) > 2) {
      test <- stats::cor.test(d$score, d$covariate, method = "spearman")
      assoc <- rbind(assoc, data.frame(
        factor = f, covariate = cv,
        statistic = unname(test$estimate), p.value = test$p.value,
        test = "spearman", stringsAsFactors = FALSE
      ))
    } else {
      d$covariate <- factor(d$covariate)
      test <- stats::kruskal.test(score ~ covariate, data = d)
      assoc <- rbind(assoc, data.frame(
        factor = f, covariate = cv,
        statistic = unname(test$statistic), p.value = test$p.value,
        test = "kruskal", stringsAsFactors = FALSE
      ))
    }
  }
}

if (nrow(assoc) > 0) {
  assoc$p.adj <- stats::p.adjust(assoc$p.value, method = "BH")
  assoc$neglog <- -log10(pmax(assoc$p.adj, .Machine$double.xmin))
  assoc$factor <- factor(assoc$factor, levels = factor_cols)
  assoc$covariate <- factor(assoc$covariate, levels = covariates)
  p_cov <- ggplot(assoc, aes(covariate, factor, fill = neglog)) +
    geom_tile(colour = "grey85", linewidth = 0.3) +
    scale_fill_gradientn(
      colours = c("#FFFFE5", "#FEB24C", "#B10026"),
      name = bquote(-log[10](adj.~P))
    ) +
    labs(x = NULL, y = NULL) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(fig_dir, "Fig4D_factor_covariate_heatmap.pdf"), p_cov,
         width = 3.2, height = 2.6, device = PDF_DEVICE)
  write.csv(assoc, file.path(tab_dir, "03_factor_covariates.csv"), row.names = FALSE)
}


# 6. UMAP AND PERMANOVA  -------------------------------------------
umap_args <- list(
  object = mofa, factors = "all", groups = "all",
  n_neighbors = 15, min_dist = 0.1, metric = "cosine"
)
if (!is.null(SEED)) umap_args$seed <- SEED
mofa <- do.call(MOFA2::run_umap, umap_args)

p_umap <- MOFA2::plot_dimred(mofa, method = "UMAP", color_by = "Group")
umap_df <- as.data.frame(p_umap$data)
dist_umap <- vegan::vegdist(umap_df[, c("x", "y")], method = "euclidean")
if (!is.null(SEED)) set.seed(SEED)
perm <- vegan::adonis2(dist_umap ~ color_by, data = umap_df, permutations = 999)
p_umap <- p_umap +
  scale_colour_manual(values = COL_GROUP, name = "Group") +
  annotate(
    "text", x = -Inf, y = Inf,
    label = paste0("PERMANOVA\np = ", signif(perm[["Pr(>F)"]][1], 3),
                   "\nR2 = ", round(perm[["R2"]][1], 3)),
    hjust = -0.05, vjust = 1.1, size = 2.5
  ) +
  theme(legend.position = "right")
ggsave(file.path(fig_dir, "Fig4C_UMAP_group.pdf"), p_umap,
       width = 3.2, height = 2.8, device = PDF_DEVICE)


# 7. Factor4 WEIGHTS AND FEATURE HEATMAPS -------------------------
FAC_IDX <- as.integer(gsub("\\D", "", FACTOR_OF_INTEREST))

for (v in names(views)) {
  w <- MOFA2::get_weights(mofa, views = v, factors = FAC_IDX, as.data.frame = TRUE)
  w <- data.frame(feature = w$feature, weight = w$value, stringsAsFactors = FALSE)
  w <- w[order(-abs(w$weight)), , drop = FALSE]
  w_top <- head(w, N_TOP)
  w_top$label <- make.unique(sub("^[^|]+\\|[^|]+\\|([^_]+)_.*$", "\\1", w_top$feature))
  w_top$label <- factor(w_top$label, levels = rev(w_top$label))

  p_w <- ggplot(w_top, aes(weight, label, fill = weight > 0)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = c(`TRUE` = "#C51B7D", `FALSE` = "#4575B4"),
                      guide = "none") +
    labs(x = "MOFA weight", y = NULL, title = paste(v, FACTOR_OF_INTEREST))
  ggsave(file.path(fig_dir, paste0("weights_", v, "_", FACTOR_OF_INTEREST, ".pdf")),
         p_w, width = 2.2, height = 2.4, device = PDF_DEVICE)
  write.csv(w_top, file.path(tab_dir, paste0("04_weights_", v, ".csv")), row.names = FALSE)
}

for (v in intersect(c("pbmc", "valve", "DIA"), names(views))) {
  w <- MOFA2::get_weights(mofa, views = v, factors = FAC_IDX, as.data.frame = TRUE)
  w <- data.frame(feature = w$feature, weight = w$value, stringsAsFactors = FALSE)
  w_top <- head(w[order(-abs(w$weight)), , drop = FALSE], N_TOP)
  w_top$label <- make.unique(sub("^[^|]+\\|[^|]+\\|([^_]+)_.*$", "\\1", w_top$feature))
  w_top$label <- factor(w_top$label, levels = rev(w_top$label))

  mat <- MOFA2::get_data(mofa, views = v)[[v]][[1]]
  mat <- mat[intersect(w_top$feature, rownames(mat)), , drop = FALSE]
  sm2 <- mofa@samples_metadata
  sm2 <- sm2[sm2$sample %in% colnames(mat), , drop = FALSE]
  sm2 <- sm2[order(sm2$Group, sm2$sample), , drop = FALSE]
  mat <- mat[, sm2$sample, drop = FALSE]

  z <- t(scale(t(mat)))
  z[!is.finite(z)] <- 0
  labels <- make.unique(sub("^[^|]+\\|[^|]+\\|([^_]+)_.*$", "\\1", rownames(z)))
  df_long <- data.frame(
    feature = factor(rep(labels, times = ncol(z)), levels = rev(labels)),
    sample  = factor(rep(colnames(z), each = nrow(z)), levels = sm2$sample),
    value   = as.vector(z),
    stringsAsFactors = FALSE
  )

  p_heat <- ggplot(df_long, aes(sample, feature, fill = value)) +
    geom_tile() +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, name = "Row-scaled\nvalue") +
    labs(x = NULL, y = NULL) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

  strip <- data.frame(
    sample = factor(sm2$sample, levels = sm2$sample),
    group  = sm2$Group
  )
  p_strip <- ggplot(strip, aes(sample, 1, fill = group)) +
    geom_tile() +
    scale_fill_manual(values = COL_GROUP, guide = "none") +
    theme_void()

  p_bar <- ggplot(w_top, aes(weight, label, fill = weight > 0)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = c(`TRUE` = "#C51B7D", `FALSE` = "#4575B4"),
                      guide = "none") +
    labs(x = "Weight", y = NULL, title = paste(v, FACTOR_OF_INTEREST))

  p_comb <- (p_bar | (p_strip / p_heat + plot_layout(heights = c(1, 14)))) +
    plot_layout(widths = c(1, 3))
  ggsave(file.path(fig_dir, paste0("Fig4F_", v, "_weights_heatmap.pdf")),
         p_comb, width = 5.2, height = 3, device = PDF_DEVICE)
}


# 8. WEIGHTED FEATURE SCORE AND ROC (Factor4 -> 4DDIA) ----------------------
if ("DIA" %in% names(views)) {
  w_dia <- MOFA2::get_weights(mofa, views = "DIA", factors = FAC_IDX,
                              as.data.frame = TRUE)
  w_dia <- data.frame(feature = w_dia$feature, weight = w_dia$value,
                      stringsAsFactors = FALSE)

  mat <- MOFA2::get_data(mofa, views = "DIA")[["DIA"]][[1]]
  top_f <- head(w_dia$feature[order(-abs(w_dia$weight))], N_TOP)
  top_f <- intersect(top_f, rownames(mat))
  top_f <- top_f[!is.na(top_f)]

  x <- as.data.frame(t(mat[top_f, , drop = FALSE]))
  x$SampleID <- rownames(x)
  d <- merge(x, meta[, c("SampleID", "Group")], by = "SampleID")
  y <- as.integer(d$Group == "Disease")
  ok <- !is.na(y)
  d <- d[ok, , drop = FALSE]
  y <- y[ok]

  if (!is.null(MAX_MISSING)) {
    keep <- rowMeans(is.na(d[, top_f, drop = FALSE])) <= MAX_MISSING
    d <- d[keep, , drop = FALSE]
    y <- y[keep]
  }

  # Group-wise median imputation.
  for (j in top_f) {
    vj <- d[[j]]
    if (anyNA(vj)) {
      for (g in unique(d$Group)) {
        idx <- which(is.na(vj) & d$Group == g)
        if (length(idx) == 0) next
        med <- stats::median(vj[d$Group == g], na.rm = TRUE)
        if (!is.finite(med)) med <- stats::median(vj, na.rm = TRUE)
        if (is.finite(med)) vj[idx] <- med
      }
      d[[j]] <- vj
    }
  }

  cc <- stats::complete.cases(d[, top_f, drop = FALSE])
  d <- d[cc, , drop = FALSE]
  y <- y[cc]

  aucs <- rep(NA_real_, length(top_f))
  names(aucs) <- top_f
  for (j in top_f) {
    if (stats::sd(d[[j]], na.rm = TRUE) > 0) {
      roc_j <- pROC::roc(y, d[[j]], quiet = TRUE)
      aucs[j] <- as.numeric(pROC::auc(roc_j))
    }
  }
  aucs <- aucs[is.finite(aucs)]
  if (length(aucs) == 0) {
    sel <- top_f[1]
  } else {
    sel <- names(sort(aucs, decreasing = TRUE))[seq_len(min(N_AUC, length(aucs)))]
  }
  sw <- stats::setNames(w_dia$weight[match(sel, w_dia$feature)], sel)
  den <- max(abs(sw))
  if (!is.finite(den) || den == 0) den <- 1
  eff_w <- sw / den

  score <- as.numeric(scale(as.matrix(d[, sel, drop = FALSE])) %*% eff_w)
  roc_score <- pROC::roc(y, score, quiet = TRUE)

  roc_df <- data.frame(
    fpr = 1 - roc_score$specificities,
    tpr = roc_score$sensitivities
  )
  p_roc <- ggplot(roc_df, aes(fpr, tpr)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
    geom_path(colour = "#2E86C1", linewidth = 0.8) +
    annotate("text", x = 0.6, y = 0.12, size = 2.5,
             label = paste0("AUC = ", round(as.numeric(pROC::auc(roc_score)), 3))) +
    coord_equal() +
    labs(x = "1 - Specificity", y = "Sensitivity",
         title = paste("4DDIA", FACTOR_OF_INTEREST, "weighted score"))
  ggsave(file.path(fig_dir, "Fig4_factor4_weighted_score_ROC.pdf"), p_roc,
         width = 2.4, height = 2.4, device = PDF_DEVICE)

  write.csv(
    data.frame(feature = sel, weight = as.numeric(sw), effective_weight = as.numeric(eff_w)),
    file.path(tab_dir, "04_factor4_score_features.csv"), row.names = FALSE
  )
}


# 9. PCA BIPLOT FOR 4DDIA  -----------------------------------------
if ("DIA" %in% names(views)) {
  mat <- MOFA2::get_data(mofa, views = "DIA")[["DIA"]][[1]]
  x <- t(mat)
  x <- x[stats::complete.cases(x), , drop = FALSE]
  keep <- apply(x, 2, stats::sd) > 0
  x <- x[, keep, drop = FALSE]
  if (nrow(x) < 3 || ncol(x) < 2) stop("Not enough complete data for the DIA PCA.")
  pc <- stats::prcomp(x, center = TRUE, scale. = TRUE)

  scores <- as.data.frame(pc$x[, 1:2, drop = FALSE])
  scores$sample <- rownames(scores)
  load <- pc$rotation[, 1:2, drop = FALSE]

  mult <- 0.8 * max(abs(scores[, c("PC1", "PC2")])) / max(abs(load))
  if (!is.finite(mult) || mult == 0) mult <- 1
  seg <- data.frame(
    feature = rownames(load),
    xend = load[, 1] * mult,
    yend = load[, 2] * mult,
    stringsAsFactors = FALSE
  )
  w_dia <- MOFA2::get_weights(mofa, views = "DIA", factors = FAC_IDX,
                              as.data.frame = TRUE)
  wv <- stats::setNames(w_dia$value, w_dia$feature)
  seg$weight <- as.numeric(wv[seg$feature])
  seg$label <- make.unique(sub("^[^|]+\\|[^|]+\\|([^_]+)_.*$", "\\1", seg$feature))

  pts <- merge(scores, meta[, c("SampleID", "Group")],
               by.x = "sample", by.y = "SampleID", all.x = TRUE)
  lab <- head(seg[order(-abs(seg$weight)), , drop = FALSE], N_LABELS)

  p_bi <- ggplot() +
    geom_point(data = pts, aes(PC1, PC2, fill = Group),
               shape = 21, colour = "white", stroke = 0.2, size = 1.6, alpha = 0.85) +
    geom_segment(
      data = seg,
      aes(x = 0, y = 0, xend = xend, yend = yend, colour = weight),
      linewidth = 0.35,
      arrow = grid::arrow(length = grid::unit(0.05, "inches"))
    ) +
    ggrepel::geom_text_repel(
      data = lab, aes(xend, yend, label = label),
      inherit.aes = FALSE, size = 1.9, max.overlaps = Inf
    ) +
    scale_fill_manual(values = COL_GROUP, name = "Group") +
    scale_colour_gradient2(low = "#4575B4", mid = "grey85", high = "#D73027",
                           midpoint = 0, name = "MOFA weight") +
    coord_equal() +
    labs(
      x = paste0("PC1 (", round(100 * pc$sdev[1]^2 / sum(pc$sdev^2), 1), "%)"),
      y = paste0("PC2 (", round(100 * pc$sdev[2]^2 / sum(pc$sdev^2), 1), "%)"),
      title = paste("4DDIA", FACTOR_OF_INTEREST)
    )
  ggsave(file.path(fig_dir, "Fig4G_4DDIA_PCA_biplot.pdf"), p_bi,
         width = 4, height = 4, device = PDF_DEVICE)

  # Circular version: angle = loading direction, radius = loading length.
  angle <- atan2(seg$yend, seg$xend)
  angle[angle < 0] <- angle[angle < 0] + 2 * pi
  radius <- sqrt(seg$xend^2 + seg$yend^2)
  angle_lab <- atan2(lab$yend, lab$xend)
  angle_lab[angle_lab < 0] <- angle_lab[angle_lab < 0] + 2 * pi
  lab_polar <- data.frame(
    angle = angle_lab,
    radius = sqrt(lab$xend^2 + lab$yend^2),
    label = lab$label
  )

  p_polar <- ggplot() +
    geom_segment(
      data = data.frame(angle = angle, radius = radius, weight = seg$weight),
      aes(x = 0, y = 0, xend = angle, yend = radius, colour = weight),
      linewidth = 0.35,
      arrow = grid::arrow(length = grid::unit(0.05, "inches"))
    ) +
    ggrepel::geom_text_repel(
      data = lab_polar, aes(angle, radius, label = label),
      inherit.aes = FALSE, size = 1.9, max.overlaps = Inf
    ) +
    scale_colour_gradient2(low = "#4575B4", mid = "grey85", high = "#D73027",
                           midpoint = 0, name = "MOFA weight") +
    coord_polar() +
    labs(x = NULL, y = NULL, title = paste("4DDIA", FACTOR_OF_INTEREST)) +
    theme_void() +
    theme(legend.position = "right")
  ggsave(file.path(fig_dir, "Fig4G_4DDIA_PCA_biplot_polar.pdf"), p_polar,
         width = 4, height = 4, device = PDF_DEVICE)
}


# 10. GO ENRICHMENT OF POSITIVE-WEIGHT 4DDIA PROTEINS  -------------
if ("DIA" %in% names(views)) {
  w_dia <- MOFA2::get_weights(mofa, views = "DIA", factors = FAC_IDX,
                              as.data.frame = TRUE)
  pos <- w_dia$feature[w_dia$value > 0]
  acc <- sub("^(sp|tr)\\|([^|]+)\\|.*$", "\\2", pos)
  if (length(acc) == 0) stop("No positive-weight 4DDIA proteins for GO enrichment.")

  map <- clusterProfiler::bitr(
    gene = acc, fromType = "UNIPROT", toType = "ENTREZID",
    OrgDb = org.Hs.eg.db
  )
  if (nrow(map) == 0) stop("No UniProt -> ENTREZID mapping for positive weights.")

  go <- clusterProfiler::enrichGO(
    gene = unique(map$ENTREZID),
    OrgDb = org.Hs.eg.db,
    keyType = "ENTREZID",
    ont = "all",
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05,
    readable = TRUE
  )
  go_df <- as.data.frame(go)
  write.csv(go_df, file.path(tab_dir, "06_GO_positive_4DDIA.csv"), row.names = FALSE)

  if (nrow(go_df) > 0) {
    p_go <- barplot(go, split = "ONTOLOGY", showCategory = 5, label_format = 100) +
      scale_fill_gradientn(colours = c("#FEE0B6", "#D94801")) +
      labs(title = "GO enrichment (positive 4DDIA weights)")
    ggsave(file.path(fig_dir, "Fig4H_GO_positive_4DDIA.pdf"), p_go,
           width = 4.2, height = 6, device = PDF_DEVICE)
  }
}


# 11. FACTOR-BASED CLASSIFICATION --------------------------------
factor_scores <- do.call(rbind, MOFA2::get_factors(mofa, factors = "all"))
factor_scores <- as.data.frame(factor_scores)
factor_scores$sample <- rownames(factor_scores)
clin <- merge(meta, factor_scores, by.x = "SampleID", by.y = "sample", all.x = TRUE)

if (length(factor_cols) >= 2 && "Group" %in% names(clin)) {
  d <- clin[stats::complete.cases(clin[, c(factor_cols, "Group")]), , drop = FALSE]
  if (nrow(d) >= 20 && length(unique(d$Group)) == 2) {
    if (!is.null(SEED)) set.seed(SEED)
    idx <- sample(seq_len(nrow(d)), size = floor(0.7 * nrow(d)))
    if (min(table(d$Group[idx])) >= 3 &&
        length(unique(d$Group[-idx])) == 2) {
      fit <- glmnet::cv.glmnet(
        x = as.matrix(d[idx, factor_cols, drop = FALSE]),
        y = d$Group[idx],
        family = "binomial", type.measure = "auc",
        nfolds = min(10, nrow(d[idx, factor_cols, drop = FALSE]))
      )
      prob_test <- stats::predict(
        fit, as.matrix(d[-idx, factor_cols, drop = FALSE]),
        s = "lambda.min", type = "response"
      )
      prob_train <- stats::predict(
        fit, as.matrix(d[idx, factor_cols, drop = FALSE]),
        s = "lambda.min", type = "response"
      )
      roc_test <- pROC::roc(d$Group[-idx], as.numeric(prob_test), quiet = TRUE)
      roc_train <- pROC::roc(d$Group[idx], as.numeric(prob_train), quiet = TRUE)

      roc_df <- data.frame(
        fpr = 1 - roc_test$specificities,
        tpr = roc_test$sensitivities
      )
      p_roc <- ggplot(roc_df, aes(fpr, tpr)) +
        geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
        geom_path(colour = "#2E86C1", linewidth = 0.8) +
        annotate("text", x = 0.6, y = 0.12, size = 2.5,
                 label = paste0("AUC = ",
                                round(as.numeric(pROC::auc(roc_test)), 3))) +
        coord_equal() +
        labs(x = "1 - Specificity", y = "Sensitivity",
             title = "Factor-based classification")

      auc_df <- data.frame(
        set = c("Test", "Train", "CV mean"),
        auc = c(
          as.numeric(pROC::auc(roc_test)),
          as.numeric(pROC::auc(roc_train)),
          max(fit$cvm, na.rm = TRUE)
        )
      )
      p_auc <- ggplot(auc_df, aes(set, auc, fill = set)) +
        geom_col(width = 0.6) +
        geom_text(aes(label = round(auc, 3)), vjust = -0.4, size = 2.4) +
        coord_cartesian(ylim = c(0, 1)) +
        scale_fill_manual(values = c("#2E86C1", "#B2182B", "#E69F00"),
                          guide = "none") +
        labs(x = NULL, y = "AUC")

      ggsave(file.path(fig_dir, "FigS5L_factor_lasso_ROC.pdf"),
             p_roc | p_auc, width = 5, height = 2.4, device = PDF_DEVICE)
    }
  }
}


# 12. SESSION -----------------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
message("Done. Figures: ", fig_dir, "\nTables:  ", tab_dir)
