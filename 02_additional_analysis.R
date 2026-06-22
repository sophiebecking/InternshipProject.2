
## Author   : Sophie Becking 
## Project  : Internship Project 2 for Sander Canisius at NKI-ALV
## Date     : 22 June 2026
## Course   : Major Big Biomedical Data Analysis; MSc Neurobiology; Biomedical Sciences; UvA
## Filename : 02_additional_analyses.R
## Content  : Additional analyses: QC, sensitivity analyses, hierarchical clustering, cluster quality metrics, appendix figures and supplementary tables
## Note     : this code is a follow-up on 01_main_analysis.R and contains all figures displayed in my appendix.
## Note2    : titles correspons to appendix titles

##########################
# 0. Setup and load data
##########################

setwd("/DATA/users/s.becking")

out_root <- "/DATA/users/s.becking/Final/Output"
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_root, "Data"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_root, "Figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_root, "Tables"), recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(ggplot2)
library(ComplexHeatmap)
library(circlize)
library(cluster)
library(pheatmap)
library(grid)
library(tidyr)
library(tibble)
library(RColorBrewer)
library(officer)
library(magrittr)

# Load all data if needed
load(file.path(out_root, "Data", "expression_core.RData"))
load(file.path(out_root, "Data", "genotype_meta_core.RData"))
load(file.path(out_root, "Data", "nes_mat_w_pca.RData"))
load(file.path(out_root, "Data", "biclust_bc_final.RData"))
load(file.path(out_root, "Data", "limma_dosage_exprPCA.RData"))
load(file.path(out_root, "Data", "limma_weighted_exprPCA.RData"))
load(file.path(out_root, "Data", "limma_dosage_noPC.RData"))
load(file.path(out_root, "Data", "limma_weighted_noPC.RData"))
fgsea_all <- list()
fgsea_all$PCA_Dosage <- read.csv(file.path(out_root, "Data", "fgsea_results_PCA_Dosage.csv"))
fgsea_all$NoPCA_Dosage <- read.csv(file.path(out_root, "Data", "fgsea_results_NoPCA_Dosage.csv"))
fgsea_all$PCA_Weighted <- read.csv(file.path(out_root, "Data", "fgsea_results_PCA_Weighted.csv"))
fgsea_all$NoPCA_Weighted <- read.csv(file.path(out_root, "Data", "fgsea_results_NoPCA_Weighted.csv"))


##########################
# B1. PCA
##########################

# PCA on genotype data
genomat <- t(as.matrix(dosage_df))
mode(genomat) <- "numeric"

if (anyNA(genomat)) {
  colmeans <- apply(genomat, 2, function(x) mean(x, na.rm = TRUE))
  for (j in seq_len(ncol(genomat))) {
    genomat[is.na(genomat[, j]), j] <- colmeans[j]
  }
}

snpvar <- apply(genomat, 2, var, na.rm = TRUE)
nonconst <- snpvar > 0

cat("SNPs before filtering:", ncol(genomat), "\n")
cat("Constant SNPs removed:", sum(!nonconst), "\n")
cat("SNPs retained for genotype PCA:", sum(nonconst), "\n")

genomat_filt <- genomat[, nonconst, drop = FALSE]

genopca <- prcomp(genomat_filt, center = TRUE, scale. = TRUE)

maxpcs <- min(50, ncol(genopca$x))
genopca_var <- genopca$sdev[1:maxpcs]^2
pvar <- genopca_var / sum(genopca$sdev^2)

#Figure B.1
scree_df <- data.frame(
  PC = seq_len(maxpcs),
  VarExplained = pvar
)

p_scree <- ggplot(scree_df, aes(x = PC, y = VarExplained)) +
  geom_col(fill = "grey40") +
  labs(
    title = "Scree plot of genotype principal components",
    x = "Principal component",
    y = "Proportion of variance explained"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(out_root, "Figures", "FigureB1_genotype_PCA_scree.png"),
  plot = p_scree,
  width = 6,
  height = 4,
  dpi = 300
)

#Figure B.2
genosamples <- rownames(genomat_filt)

genopca_df <- data.frame(
  SUBJID_clean = genosamples,
  PC1_geno = genopca$x[, 1],
  PC2_geno = genopca$x[, 2],
  PC3_geno = genopca$x[, 3]
)

expr_pca_small <- expr_pca_df %>%
  dplyr::select(SUBJID_clean, AGE, SMCENTER, PC1_expr, PC2_expr, PC3_expr) %>%
  distinct(SUBJID_clean, .keep_all = TRUE)

genopca_df <- genopca_df %>%
  left_join(expr_pca_small, by = "SUBJID_clean")

p_pca_scatter <- ggplot(genopca_df, aes(x = PC1_geno, y = PC2_geno, colour = SMCENTER)) +
  geom_point(alpha = 0.75, size = 2) +
  labs(
    title = "Genotype PC1 versus PC2 coloured by sequencing centre",
    x = "Genotype PC1",
    y = "Genotype PC2",
    colour = "SMCENTER"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(out_root, "Figures", "FigureB2_genotype_PC1_PC2.png"),
  plot = p_pca_scatter,
  width = 5.5,
  height = 4.5,
  dpi = 300
)

#Figure B.3
pca_var_expr <- pca_expr$sdev^2 / sum(pca_expr$sdev^2)
scree_expr_df <- data.frame(
  PC = seq_len(20),
  VarExplained = pca_var_expr[1:20]
)

p_scree_expr <- ggplot(scree_expr_df, aes(x = PC, y = VarExplained)) +
  geom_col(fill = "grey40") +
  labs(
    title = "Scree plot of expression principal components",
    x = "Principal component",
    y = "Proportion of variance explained"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(out_root, "Figures", "FigureB3_expression_PCA_scree.png"),
  plot = p_scree_expr,
  width = 6,
  height = 4,
  dpi = 300
)

#Figure B.4
p_scatter_expr <- ggplot(expr_pca_df, aes(x = PC1_expr, y = PC2_expr, colour = AGE)) +
  geom_point(alpha = 0.75, size = 2) +
  scale_colour_gradient(low = "#2166ac", high = "#b2182b") +
  labs(
    title = "Expression PC1 versus PC2 coloured by age",
    x = "PC1",
    y = "PC2",
    colour = "Age"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(out_root, "Figures", "FigureB4_expression_PC1_PC2.png"),
  plot = p_scatter_expr,
  width = 5.5,
  height = 4.5,
  dpi = 300
)

#Table B.1
corr_df <- genopca_df %>%
  dplyr::select(PC1_geno, PC2_geno, PC3_geno, PC1_expr, PC2_expr, PC3_expr, AGE)

corr_mat <- cor(corr_df, use = "pairwise.complete.obs", method = "pearson")

write.csv(
  corr_mat,
  file.path(out_root, "Tables", "TableB1_corr_genoPC_exprPC_age.csv"),
  row.names = TRUE
)

##########################
# B2. Sensitivity analysis on limma models
##########################

combined_res <- rbind(
  transform(do.call(rbind, all_snp_results), Analysis = "DosagePC"),
  transform(do.call(rbind, all_snp_results_weighted), Analysis = "WeightedPC"),
  transform(do.call(rbind, all_snp_results_noPC), Analysis = "DosagenoPC"),
  transform(do.call(rbind, all_snp_results_weighted_noPC), Analysis = "WeightednoPC")
)

rep_snp <- colnames(dosage_matrix_matched)[1]
cat("Representative SNP for sensitivity volcano figure:", rep_snp, "\n")

#Figure B.5
volcano_plot_multi <- function(df, snp_name) {
  df_snp <- df[df$SNP == snp_name, ]
  
  ggplot(df_snp, aes(x = logFC, y = -log10(P.Value), colour = Analysis)) +
    geom_point(alpha = 0.5, size = 0.8) +
    scale_colour_manual(values = c(
      "DosagePC" = "#1b9e77",
      "WeightedPC" = "#d95f02",
      "DosagenoPC" = "#7570b3",
      "WeightednoPC" = "#e7298a"
    )) +
    labs(
      title = paste0("Volcano plots for Variant ", snp_name),
      x = "log2 fold change",
      y = "-log10 raw p-value",
      colour = "Model"
    ) +
    theme_minimal()
}

p_volcano_rep <- volcano_plot_multi(combined_res, rep_snp)

ggsave(
  filename = file.path(out_root, "Figures", "FigureB5_volcano_sensitivity_repSNP.png"),
  plot = p_volcano_rep,
  width = 6,
  height = 5,
  dpi = 300
)

#Table B.2
get_t_matrix_for_model <- function(limma_list) {
  all_snps <- names(limma_list)
  all_genes <- rownames(limma_list[[1]])
  
  mat_t <- matrix(
    NA_real_,
    nrow = length(all_genes),
    ncol = length(all_snps),
    dimnames = list(all_genes, all_snps)
  )
  
  for (snp in all_snps) {
    mat_t[rownames(limma_list[[snp]]), snp] <- limma_list[[snp]]$t
  }
  
  mat_t
}

t_dosagePC <- get_t_matrix_for_model(all_snp_results)
t_weightedPC <- get_t_matrix_for_model(all_snp_results_weighted)
t_dosagenoPC <- get_t_matrix_for_model(all_snp_results_noPC)
t_weightednoPC <- get_t_matrix_for_model(all_snp_results_weighted_noPC)

common_genes <- Reduce(intersect, list(
  rownames(t_dosagePC),
  rownames(t_weightedPC),
  rownames(t_dosagenoPC),
  rownames(t_weightednoPC)
))

common_snps <- Reduce(intersect, list(
  colnames(t_dosagePC),
  colnames(t_weightedPC),
  colnames(t_dosagenoPC),
  colnames(t_weightednoPC)
))

t_dosagePC <- t_dosagePC[common_genes, common_snps]
t_weightedPC <- t_weightedPC[common_genes, common_snps]
t_dosagenoPC <- t_dosagenoPC[common_genes, common_snps]
t_weightednoPC <- t_weightednoPC[common_genes, common_snps]

model_vecs <- list(
  DosagePC = as.vector(t_dosagePC),
  WeightedPC = as.vector(t_weightedPC),
  DosagenoPC = as.vector(t_dosagenoPC),
  WeightednoPC = as.vector(t_weightednoPC)
)

model_names <- names(model_vecs)
n_models <- length(model_vecs)

corr_models <- matrix(
  NA_real_,
  nrow = n_models,
  ncol = n_models,
  dimnames = list(model_names, model_names)
)

for (i in seq_len(n_models)) {
  for (j in seq_len(n_models)) {
    corr_models[i, j] <- cor(model_vecs[[i]], model_vecs[[j]], use = "pairwise.complete.obs")
  }
}

write.csv(
  corr_models,
  file.path(out_root, "Tables", "TableB2_corr_limma_models.csv"),
  row.names = TRUE
)

##########################
# B3. Hierarchical clustering on NES profiles
##########################

nes_bc <- as.matrix(nes_mat_w_pca)

clean_pathway_labels <- function(x) gsub("^HALLMARK_", "", x)

path_sd <- apply(nes_bc, 2, sd, na.rm = TRUE)
top10 <- names(sort(path_sd, decreasing = TRUE))[1:10]
top15 <- names(sort(path_sd, decreasing = TRUE))[1:15]
top20 <- names(sort(path_sd, decreasing = TRUE))[1:20]

plot_hclust_heatmap <- function(mat, file_prefix, title_suffix, dist_method = "pearson", k = 2) {
  mat <- as.matrix(mat)
  colnames_plot <- clean_pathway_labels(colnames(mat))
  
  if (dist_method == "pearson") {
    cor_rows <- cor(t(mat), method = "pearson", use = "pairwise.complete.obs")
    dist_rows <- as.dist(1 - cor_rows)
  } else if (dist_method == "euclidean") {
    dist_rows <- dist(mat, method = "euclidean")
  } else {
    stop("Unknown distance method")
  }
  
  hc_rows <- hclust(dist_rows, method = "complete")
  row_clusters <- cutree(hc_rows, k = k)
  row_clusters <- factor(row_clusters, levels = sort(unique(row_clusters)))
  names(row_clusters) <- rownames(mat)
  
  base_cols <- brewer.pal(8, "Set2")
  pal_k <- rep(base_cols, length.out = k)
  pal_k <- pal_k[seq_len(k)]
  names(pal_k) <- levels(row_clusters)
  
  ha <- rowAnnotation(
    cluster = row_clusters,
    col = list(cluster = pal_k)
  )
  
  ht <- Heatmap(
    mat,
    name = "NES",
    cluster_rows = hc_rows,
    cluster_columns = TRUE,
    show_row_names = FALSE,
    show_column_names = TRUE,
    column_labels = colnames_plot,
    column_names_rot = 90,
    column_names_gp = gpar(fontsize = 8),
    left_annotation = ha,
    column_title = title_suffix
  )
  
  png(
    filename = file.path(out_root, "Figures", paste0(file_prefix, ".png")),
    width = 1800,
    height = 1400,
    res = 300
  )
  draw(ht, heatmap_legend_side = "right", annotation_legend_side = "right")
  dev.off()
}

plot_hclust_heatmap(
  nes_bc,
  file_prefix = "FigureB6A_NES_Pearson_k2",
  title_suffix = "NES hierarchical clustering Pearson, k = 2",
  dist_method = "pearson",
  k = 2
)

plot_hclust_heatmap(
  nes_bc,
  file_prefix = "FigureB6B_NES_Pearson_k4",
  title_suffix = "NES hierarchical clustering Pearson, k = 4",
  dist_method = "pearson",
  k = 4
)

plot_hclust_heatmap(
  nes_bc,
  file_prefix = "FigureB6C_NES_Euclidean_k2",
  title_suffix = "NES hierarchical clustering Euclidean, k = 2",
  dist_method = "euclidean",
  k = 2
)

plot_hclust_heatmap(
  nes_bc,
  file_prefix = "FigureB6D_NES_Euclidean_k4",
  title_suffix = "NES hierarchical clustering Euclidean, k = 4",
  dist_method = "euclidean",
  k = 4
)

plot_hclust_heatmap(
  nes_bc[, top10, drop = FALSE],
  file_prefix = "FigureB7A_NES_top10_Pearson_k2",
  title_suffix = "NES clustering top-10 SD pathways, Pearson, k = 2",
  dist_method = "pearson",
  k = 2
)

plot_hclust_heatmap(
  nes_bc[, top15, drop = FALSE],
  file_prefix = "FigureB7B_NES_top15_Pearson_k2",
  title_suffix = "NES clustering top-15 SD pathways, Pearson, k = 2",
  dist_method = "pearson",
  k = 2
)

plot_hclust_heatmap(
  nes_bc[, top20, drop = FALSE],
  file_prefix = "FigureB7C_NES_top20_Pearson_k2",
  title_suffix = "NES clustering top-20 SD pathways, Pearson, k = 2",
  dist_method = "pearson",
  k = 2
)

##########################
# B4. Variant correlation structure	
##########################

cor_snp <- cor(t(nes_bc), use = "pairwise.complete.obs")
cor_snp[cor_snp > 1] <- 1
cor_snp[cor_snp < -1] <- -1

cor_col_fun <- circlize::colorRamp2(
  breaks = c(-1, 0, 1),
  colors = c("#313695", "white", "#a50026")
)

ht_cor <- Heatmap(
  cor_snp,
  name = "corNES",
  col = cor_col_fun,
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  use_raster = TRUE,
  raster_quality = 2,
  column_title = "Correlation heatmap of variant-wise NES profiles"
)
show(ht_cor)
png(
  file.path(out_root, "Figures", "FigureB8_SNP_NES_correlation.png"),
  width = 1800,
  height = 1600,
  res = 300
)
draw(ht_cor, heatmap_legend_side = "right")
dev.off()

##########################
# B5. Cluster quality metrics and stability
##########################

cluster_quality_metrics <- function(mat, dist_method = "pearson", k_values = 2:5) {
  
  if (dist_method == "pearson") {
    dist_rows <- as.dist(1 - cor(mat, method = "pearson"))
  } else {
    dist_rows <- dist(mat, method = dist_method)
  }
  
  hc <- hclust(dist_rows, method = "complete")
  
  out <- lapply(k_values, function(k) {
    cl <- cutree(hc, k = k)
    sil <- silhouette(cl, dist_rows)
    avg_sil <- mean(sil[, "sil_width"])
    
    centers <- sapply(unique(cl), function(g) {
      colMeans(as.matrix(mat[cl == g, , drop = FALSE]))
    })
    centers <- t(centers)
    
    Si <- sapply(unique(cl), function(g) {
      rows_g <- mat[cl == g, , drop = FALSE]
      mean(dist(rbind(centers[g, ], rows_g))[-seq_len(nrow(rows_g))])
    })
    names(Si) <- unique(cl)
    
    k_ids <- unique(cl)
    Rij <- matrix(0, nrow = length(k_ids), ncol = length(k_ids))
    
    for (i in seq_along(k_ids)) {
      for (j in seq_along(k_ids)) {
        if (i != j) {
          Rij[i, j] <- (Si[i] + Si[j]) / sqrt(sum((centers[i, ] - centers[j, ])^2))
        }
      }
    }
    
    DB <- mean(apply(Rij, 1, max))
    
    data.frame(
      dist_method = dist_method,
      k = k,
      avg_sil = avg_sil,
      DB_index = DB
    )
  })
  
  do.call(rbind, out)
}

metrics_full_pearson <- cluster_quality_metrics(nes_bc, dist_method = "pearson")
metrics_top15 <- cluster_quality_metrics(nes_bc[, top15, drop = FALSE], dist_method = "pearson")
metrics_top20 <- cluster_quality_metrics(nes_bc[, top20, drop = FALSE], dist_method = "pearson")

metrics_all <- rbind(
  cbind(subset = "all_pathways", metrics_full_pearson),
  cbind(subset = "top15", metrics_top15),
  cbind(subset = "top20", metrics_top20)
)

# Figure B.9A
p_sil <- ggplot(metrics_all, aes(x = k, y = avg_sil, colour = subset, group = subset)) +
  geom_line() +
  geom_point() +
  labs(
    title = "Average silhouette width across clustering settings",
    x = "Number of clusters (k)",
    y = "Average silhouette width",
    colour = "Subset"
  ) +
  theme_minimal()

ggsave(
  file.path(out_root, "Figures", "FigureB9A_silhouette_vs_k.png"),
  p_sil,
  width = 6,
  height = 4,
  dpi = 300
)

# Figure B.9B
p_db <- ggplot(metrics_all, aes(x = k, y = DB_index, colour = subset, group = subset)) +
  geom_line() +
  geom_point() +
  labs(
    title = "Davies-Bouldin index across clustering settings",
    x = "Number of clusters (k)",
    y = "Davies-Bouldin index",
    colour = "Subset"
  ) +
  theme_minimal()

ggsave(
  file.path(out_root, "Figures", "FigureB9B_DB_vs_k.png"),
  p_db,
  width = 6,
  height = 4,
  dpi = 300
)

# Figure B.10
set.seed(1)

mat_sub <- nes_bc[, top15, drop = FALSE]
dist_sub <- as.dist(1 - cor(mat_sub, method = "pearson"))
hc_sub <- hclust(dist_sub, method = "complete")
cl_ref <- cutree(hc_sub, k = 2)

snps <- rownames(mat_sub)
n_runs <- 100

stab_mat <- matrix(
  NA_integer_,
  nrow = length(snps),
  ncol = n_runs,
  dimnames = list(snps, paste0("run", seq_len(n_runs)))
)

for (r in seq_len(n_runs)) {
  set.seed(100 + r)
  idx_snp <- sample(seq_len(nrow(mat_sub)), size = nrow(mat_sub), replace = TRUE)
  mat_boot <- mat_sub[idx_snp, , drop = FALSE]
  
  dist_boot <- as.dist(1 - cor(mat_boot, method = "pearson"))
  hc_boot <- hclust(dist_boot, method = "complete")
  cl_boot <- cutree(hc_boot, k = 2)
  
  snps_boot <- rownames(mat_boot)
  cl_boot_mapped <- rep(NA_integer_, length(snps))
  names(cl_boot_mapped) <- snps
  
  for (i in seq_along(snps_boot)) {
    snp_i <- snps_boot[i]
    cl_boot_mapped[snp_i] <- cl_boot[i]
  }
  
  present_snps <- names(cl_boot_mapped)[!is.na(cl_boot_mapped)]
  ref_present <- cl_ref[present_snps]
  boot_present <- cl_boot_mapped[present_snps]
  
  agreement_original <- sum(boot_present == ref_present, na.rm = TRUE)
  agreement_swapped <- sum((3 - boot_present) == ref_present, na.rm = TRUE)
  
  if (agreement_swapped > agreement_original) {
    cl_boot_mapped[!is.na(cl_boot_mapped)] <- 3 - cl_boot_mapped[!is.na(cl_boot_mapped)]
  }
  
  stab_mat[, r] <- cl_boot_mapped
}

stab_df <- data.frame(
  SNP = snps,
  ref_cluster = cl_ref[snps],
  prop_cluster1 = rowMeans(stab_mat == 1, na.rm = TRUE),
  prop_cluster2 = rowMeans(stab_mat == 2, na.rm = TRUE)
)

stab_long <- tidyr::pivot_longer(
  stab_df,
  cols = starts_with("prop_cluster"),
  names_to = "cluster",
  values_to = "prop"
)

stab_long$cluster <- factor(
  ifelse(stab_long$cluster == "prop_cluster1", "1", "2"),
  levels = c("1", "2")
)

p_stab <- ggplot(stab_long, aes(x = prop, fill = cluster)) +
  geom_histogram(position = "identity", alpha = 0.5, bins = 20) +
  scale_fill_manual(values = c("1" = "#66c2a5", "2" = "#fc8d62")) +
  labs(
    title = "Bootstrap stability of k = 2 variant clusters",
    x = "Proportion of bootstrap runs assigned to given cluster",
    y = "Number of variants",
    fill = "Cluster"
  ) +
  theme_minimal()

ggsave(
  file.path(out_root, "Figures", "FigureB10_cluster_stability_hist.png"),
  p_stab,
  width = 6,
  height = 4,
  dpi = 300
)

##########################
# C2. Supplementary bicluster tables
##########################

for (j in seq_len(bc_final@Number)) {
  rows_j <- which(bc_final@RowxNumber[, j] > 0)
  cols_j <- which(bc_final@NumberxCol[j, ] > 0)
  
  nes_j <- nes_mat_w_pca[rows_j, cols_j, drop = FALSE]
  df_j <- as.data.frame(nes_j)
  df_j <- tibble::rownames_to_column(df_j, var = "SNPID")
  df_j[, -1] <- round(df_j[, -1], 3)
  
  write.csv(
    df_j,
    file.path(out_root, "Tables", paste0("SupplementaryTable_Bicluster", j, "_NES.csv")),
    row.names = FALSE
  )
}

##########################
# D. Volcano plots all variants (all four models)
##########################
all_snp_names <- colnames(dosage_matrix_matched)

plots_all <- lapply(all_snp_names, function(snp) {
  volcano_plot_multi(combined_res, snp)
})

n_per_page <- 15
n_pages <- ceiling(length(plots_all) / n_per_page)

# Save as individual page PNGs first
page_files <- c()
for (pg in seq_len(n_pages)) {
  idx_start <- (pg - 1) * n_per_page + 1
  idx_end   <- min(pg * n_per_page, length(plots_all))
  plots_page <- plots_all[idx_start:idx_end]
  
  # crop to 15 for if last page is incomplete
  while (length(plots_page) < n_per_page) {
    plots_page <- c(plots_page, list(ggplot() + theme_void()))
  }
  
  fname <- file.path(out_root, "Figures", "Volcano_all", sprintf("VolcanoPage%03d.png", pg))
  page_files <- c(page_files, fname)
  
  png(fname, width = 3300, height = 5500, res = 300)
  gridExtra::grid.arrange(grobs = plots_page, ncol = 3, nrow = 5)
  dev.off()
}

# Combine all pages into one Word document
doc <- read_docx()

for (fname in page_files) {
  doc <- doc %>%
    body_add_img(src = fname, width = 6.5, height = 10.5) %>%
    body_add_break()
}

fname <- file.path(out_root, "Figures", sprintf("VolcanoPage%03d.png", pg))

print(doc, target = file.path(out_root, "Figures", "D_Volcano_all_variants.docx"))

# End of additional analysis
################################################################################
