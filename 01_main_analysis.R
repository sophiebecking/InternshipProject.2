
## Author   : Sophie Becking 
## Project  : Internship Project 2 for Sander Canisius at NKI-ALV
## Date     : 15 may 2026
## Course   : Major Big Biomedical Data Analysis; MSc Neurobiology; Biomedical Sciences
## Filename : 01_main_analysis.R
## Content  : preprocessing + limma + FGSEA + NES matrix + biclustering + thesis figures


##########################
# 0. Setup
##########################

setwd("/DATA/users/s.becking")

# Create output space
out_root <- "/DATA/users/s.becking/Final/Output"
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_root, "Data"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_root, "Figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_root, "Tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_root, "Appendix"), recursive = TRUE, showWarnings = FALSE)

# Package installation (once)
# install.packages("remotes")
# remotes::install_version("biclust", version = "2.0.3.1")

library(dplyr)
library(data.table)
library(VariantAnnotation)
library(GenomicRanges)
library(limma)
library(ggplot2)
library(fgsea)
library(msigdbr)
library(biomaRt)
library(tidyr)
library(tibble)
library(ComplexHeatmap)
library(biclust)
library(pheatmap)
library(gridExtra)
library(circlize)
library(grid)


##########################
# 1. Load data
##########################

# Expression data 
expr_gct <- read.delim(
  "/DATA/users/s.becking/Input/Expression data/gene_reads_v10_breast_mammary_tissue.gct.gz",
  skip = 2
)
expr_sample_ids <- colnames(expr_gct)[-(1:2)]

# GTEx sample metadata 
sample_raw <- read.table(
  "/DATA/users/s.becking/Input/Metadata/phs000424.v8.pht002743.v8.p2.c1.GTEx_Sample_Attributes.GRU.txt.gz",
  sep = "\t",
  header = FALSE,
  comment.char = "#",
  quote = "",
  fill = TRUE
)
colnames(sample_raw) <- sample_raw[1, ]
sample_md <- as.data.frame(sample_raw[-1, ])

# GTEx subject metadata 
subject_raw <- read.table(
  "/DATA/users/s.becking/Input/Metadata/phs000424.v8.pht002742.v8.p2.c1.GTEx_Subject_Phenotypes.GRU.txt.gz",
  sep = "\t",
  header = FALSE,
  comment.char = "#",
  quote = "",
  fill = TRUE
)
colnames(subject_raw) <- subject_raw[1, ]

subject_md <- subject_raw[-1, ] %>%
  mutate(
    SUBJID = as.character(SUBJID),
    SEX    = as.numeric(SEX),
    AGE    = as.numeric(AGE),
    RACE   = as.numeric(RACE)
  ) %>%
  filter(RACE == 3)

# Filter breast tissue, women 
breast_md <- sample_md %>%
  filter(SMTSD == "Breast - Mammary Tissue") %>%
  mutate(SUBJID = sub("^([^-]+-[^-]+).*", "\\1", SAMPID)) %>%
  left_join(subject_md, by = "SUBJID") %>%
  filter(SEX == 2)

# Match sample IDs 
breast_md$SAMPID <- gsub("-", ".", breast_md$SAMPID)
matched_samples <- intersect(expr_sample_ids, breast_md$SAMPID)

expr_matched <- expr_gct[, c("Name", "Description", matched_samples)]
women_md <- breast_md %>% filter(SAMPID %in% matched_samples)

# Expression matrix (samples × genes)
expr_t <- t(expr_matched[, -c(1, 2)])
colnames(expr_t) <- expr_matched$Name
rownames(expr_t) <- matched_samples

expr_df <- data.frame(
  SAMPID = rownames(expr_t),
  expr_t,
  check.names = FALSE
)

expr_meta <- merge(expr_df, women_md, by = "SAMPID")


##########################
# 2. Expression preprocessing
##########################

expr_log2 <- log2(expr_t + 1)

keep_genes <- rowMeans(t(expr_log2)) > 1
expr_log2_filt <- expr_log2[, keep_genes]

cat("Number of genes after filtering:", ncol(expr_log2_filt), "\n")


##########################
# 3. Expression PCA
##########################

gene_var <- apply(expr_log2_filt, 2, var)
top_genes <- names(sort(gene_var, decreasing = TRUE))[1:2000]

expr_mat_top <- expr_log2_filt[, top_genes]
expr_scaled <- scale(expr_mat_top)

pca_expr <- prcomp(expr_scaled, center = FALSE, scale. = FALSE)

expr_pca_df <- data.frame(
  SAMPID   = rownames(expr_mat_top),
  PC1_expr = pca_expr$x[, 1],
  PC2_expr = pca_expr$x[, 2],
  PC3_expr = pca_expr$x[, 3]
) %>%
  left_join(
    women_md %>% dplyr::select(SAMPID, AGE, SMCENTER),
    by = "SAMPID"
  ) %>%
  mutate(
    SUBJID_clean = sub("^GTEX\\.(\\w+)\\..*", "\\1", SAMPID)
  )


##########################
# 4. PRS SNP data
##########################

prs_raw <- fread("/DATA/users/s.becking/Input/PRS data/PRS_mavaddat.csv")

setnames(
  prs_raw,
  old = c(
    "Reference Allele",
    "Effect Allele",
    "Overall Breast Cancer",
    "hybrid ER-positive",
    "hybrid ER-negative"
  ),
  new = c(
    "Reference.Allele",
    "Effect.Allele",
    "OB.Cancer",
    "hybrid.ER.pos",
    "hybrid.ER.neg"
  )
)

prs_raw$snp_key <- paste0(prs_raw$Chromosome, "_", prs_raw$Position)


##########################
# 5. VCF data & dosage matrix
##########################

vcf_file <- "/DATA/users/s.becking/Input/PRS data/reimputed-prs-variants-wgs/gtex-wgs-prs313.vcf.gz"

prs_gr <- GRanges(
  seqnames = as.character(prs_raw$Chromosome),
  ranges = IRanges(start = prs_raw$Position, end = prs_raw$Position)
)

vcf <- readVcf(
  vcf_file,
  genome = "hg38",
  param = ScanVcfParam(which = prs_gr)
)

vcf_samples <- gsub("^GTEX-", "", colnames(vcf))
expr_subjects_all <- sub("^GTEX\\.(\\w+)\\..*", "\\1", expr_meta$SAMPID)
common_samples <- intersect(vcf_samples, expr_subjects_all)

vcf <- vcf[, vcf_samples %in% common_samples]

vcf_snp_keys <- paste0(seqnames(rowRanges(vcf)), "_", start(rowRanges(vcf)))
common_snps <- intersect(prs_raw$snp_key, vcf_snp_keys)

vcf <- vcf[vcf_snp_keys %in% common_snps, ]

gt <- geno(vcf)$GT
dosage <- matrix(NA, nrow = nrow(gt), ncol = ncol(gt))

for (i in seq_len(nrow(gt))) {
  for (j in seq_len(ncol(gt))) {
    if (gt[i, j] %in% c("0/0", "0|0")) dosage[i, j] <- 0
    if (gt[i, j] %in% c("0/1", "1/0", "0|1", "1|0")) dosage[i, j] <- 1
    if (gt[i, j] %in% c("1/1", "1|1")) dosage[i, j] <- 2
  }
}

dosage_df <- as.data.frame(dosage)
rownames(dosage_df) <- common_snps
colnames(dosage_df) <- gsub("^GTEX-", "", colnames(vcf))

prs_final <- prs_raw[match(common_snps, prs_raw$snp_key), ]
dosage_df <- dosage_df[common_snps, ]

prs_dosage_df <- cbind(prs_final, dosage_df)

write.csv(
  prs_dosage_df,
  file.path(out_root, "Data", "PRS_SNP_dosage_matrix.csv"),
  row.names = FALSE
)


##########################
# 6. Match expression and genotype
##########################

dosage_matrix <- t(as.matrix(dosage_df))

expr_subjects <- sub("^GTEX\\.(\\w+)\\..*", "\\1", rownames(expr_log2_filt))
common_subs <- intersect(expr_subjects, rownames(dosage_matrix))

expr_t_matched <- expr_log2_filt[expr_subjects %in% common_subs, ]
dosage_matrix_matched <- dosage_matrix[common_subs, ]

snp_var <- apply(dosage_matrix_matched, 2, var, na.rm = TRUE)
keep_snps <- snp_var > 0

cat("Total SNPs before variance filter:", length(snp_var), "\n")
cat("SNPs with zero variance:", sum(!keep_snps), "\n")

dosage_matrix_matched <- dosage_matrix_matched[, keep_snps, drop = FALSE]
prs_final <- prs_final[keep_snps, ]

cat("Total SNPs after variance filter:", ncol(dosage_matrix_matched), "\n")

expr_for_limma <- t(expr_t_matched)
colnames(expr_for_limma) <- common_subs

metadata_analysis <- expr_pca_df %>%
  distinct(SUBJID_clean, .keep_all = TRUE) %>%
  filter(SUBJID_clean %in% common_subs) %>%
  arrange(match(SUBJID_clean, common_subs))

rownames(metadata_analysis) <- metadata_analysis$SUBJID_clean

stopifnot(identical(colnames(expr_for_limma), rownames(metadata_analysis)))
stopifnot(identical(rownames(dosage_matrix_matched), rownames(metadata_analysis)))


##########################
# 7. Limma: SNP-wise association analysis (4 models)
##########################

all_snp_results <- list()
all_snp_results_weighted <- list()
all_snp_results_noPC <- list()
all_snp_results_weighted_noPC <- list()

for (snp in colnames(dosage_matrix_matched)) {
  
  dosage_vec <- dosage_matrix_matched[, snp]
  snp_index <- match(snp, colnames(dosage_matrix_matched))
  prs_coeff <- prs_final$OB.Cancer[snp_index]
  
  geno_weighted_vec <- dosage_vec * prs_coeff
  
  keep <- !is.na(dosage_vec) & !is.na(geno_weighted_vec)
  
  design_a <- model.matrix(
    ~ dosage_vec[keep] + AGE + PC1_expr + PC2_expr + PC3_expr,
    data = metadata_analysis[keep, ]
  )
  colnames(design_a)[2] <- "Dosage"
  
  fit_a <- eBayes(lmFit(expr_for_limma[, keep], design_a))
  res_a <- topTable(fit_a, coef = "Dosage", number = Inf, sort.by = "P")
  res_a$SNP <- snp
  all_snp_results[[snp]] <- res_a
  
  design_b <- model.matrix(
    ~ geno_weighted_vec[keep] + AGE + PC1_expr + PC2_expr + PC3_expr,
    data = metadata_analysis[keep, ]
  )
  colnames(design_b)[2] <- "Geno_weighted"
  
  fit_b <- eBayes(lmFit(expr_for_limma[, keep], design_b))
  res_b <- topTable(fit_b, coef = "Geno_weighted", number = Inf, sort.by = "P")
  res_b$SNP <- snp
  all_snp_results_weighted[[snp]] <- res_b
  
  design_c <- model.matrix(
    ~ dosage_vec[keep] + AGE,
    data = metadata_analysis[keep, ]
  )
  colnames(design_c)[2] <- "Dosage"
  
  fit_c <- eBayes(lmFit(expr_for_limma[, keep], design_c))
  res_c <- topTable(fit_c, coef = "Dosage", number = Inf, sort.by = "P")
  res_c$SNP <- snp
  all_snp_results_noPC[[snp]] <- res_c
  
  design_d <- model.matrix(
    ~ geno_weighted_vec[keep] + AGE,
    data = metadata_analysis[keep, ]
  )
  colnames(design_d)[2] <- "Geno_weighted"
  
  fit_d <- eBayes(lmFit(expr_for_limma[, keep], design_d))
  res_d <- topTable(fit_d, coef = "Geno_weighted", number = Inf, sort.by = "P")
  res_d$SNP <- snp
  all_snp_results_weighted_noPC[[snp]] <- res_d
}

save(
  all_snp_results,
  file = file.path(out_root, "Data", "limma_dosage_exprPCA.RData")
)

save(
  all_snp_results_weighted,
  file = file.path(out_root, "Data", "limma_weighted_exprPCA.RData")
)

save(
  all_snp_results_noPC,
  file = file.path(out_root, "Data", "limma_dosage_noPC.RData")
)

save(
  all_snp_results_weighted_noPC,
  file = file.path(out_root, "Data", "limma_weighted_noPC.RData")
)


##########################
# 8. Volcano function + combine results
##########################

volcano_plot <- function(df, snp_name = NULL) {
  if (!is.null(snp_name)) {
    df <- df[df$SNP == snp_name, ]
  }
  
  ggplot(df, aes(x = logFC, y = -log10(adj.P.Val), color = Analysis)) +
    geom_point(alpha = 0.5, size = 0.8) +
    labs(
      title = ifelse(
        is.null(snp_name),
        "Volcano plot (all SNPs)",
        paste("SNP:", snp_name)
      ),
      x = "log2 Fold Change",
      y = "-log10(FDR)"
    ) +
    theme_minimal()
}

combined_res <- rbind(
  transform(do.call(rbind, all_snp_results), Analysis = "Dosage_PC"),
  transform(do.call(rbind, all_snp_results_weighted), Analysis = "Weighted_PC"),
  transform(do.call(rbind, all_snp_results_noPC), Analysis = "Dosage_noPC"),
  transform(do.call(rbind, all_snp_results_weighted_noPC), Analysis = "Weighted_noPC")
)


##########################
# 9. FGSEA: pathway analysis
##########################

hallmark_genesets_df <- msigdbr(
  species = "Homo sapiens",
  category = "H"
)

hallmark_genesets <- split(
  hallmark_genesets_df$gene_symbol,
  hallmark_genesets_df$gs_name
)

mart <- useEnsembl(
  biomart = "ensembl",
  dataset = "hsapiens_gene_ensembl"
)

run_fgsea_for_snp <- function(res, hallmark_genesets, mart,
                              minSize = 15, maxSize = 500) {
  
  res$ensembl_id <- sub("\\.\\d+$", "", rownames(res))
  
  annot <- getBM(
    attributes = c("ensembl_gene_id", "hgnc_symbol"),
    filters = "ensembl_gene_id",
    values = res$ensembl_id,
    mart = mart
  )
  
  res_annot <- merge(
    res,
    annot,
    by.x = "ensembl_id",
    by.y = "ensembl_gene_id",
    all.x = TRUE
  )
  
  res_annot <- res_annot[!is.na(res_annot$hgnc_symbol) &
                           res_annot$hgnc_symbol != "", ]
  
  res_annot <- res_annot[order(-abs(res_annot$t)), ]
  res_annot <- res_annot[!duplicated(res_annot$hgnc_symbol), ]
  
  stats <- setNames(res_annot$t, res_annot$hgnc_symbol)
  stats <- stats[is.finite(stats)]
  
  if (length(stats) < minSize) return(NULL)
  
  fgsea(
    pathways = hallmark_genesets,
    stats = stats,
    minSize = minSize,
    maxSize = maxSize
  )
}

run_fgsea_for_group <- function(limma_list, group_name,
                                hallmark_genesets, mart) {
  
  fgsea_list <- lapply(names(limma_list), function(snp) {
    res <- tryCatch(
      run_fgsea_for_snp(limma_list[[snp]], hallmark_genesets, mart),
      error = function(e) NULL
    )
    if (!is.null(res)) res$SNP <- snp
    res
  })
  
  fgsea_list <- fgsea_list[!sapply(fgsea_list, is.null)]
  fgsea_df <- do.call(rbind, fgsea_list)
  
  if (nrow(fgsea_df) > 0) {
    fgsea_df$leadingEdge <- vapply(
      fgsea_df$leadingEdge,
      paste,
      collapse = ";",
      FUN.VALUE = character(1)
    )
  }
  
  save(
    fgsea_list,
    fgsea_df,
    file = file.path(out_root, "Data", paste0("fgsea_results_", group_name, ".RData"))
  )
  
  write.csv(
    fgsea_df,
    file.path(out_root, "Data", paste0("fgsea_results_", group_name, ".csv")),
    row.names = FALSE
  )
  
  return(fgsea_df)
}

fgsea_all <- list(
  PCA_Dosage = run_fgsea_for_group(
    all_snp_results,
    "PCA_Dosage",
    hallmark_genesets,
    mart
  ),
  NoPCA_Dosage = run_fgsea_for_group(
    all_snp_results_noPC,
    "NoPCA_Dosage",
    hallmark_genesets,
    mart
  ),
  PCA_Weighted = run_fgsea_for_group(
    all_snp_results_weighted,
    "PCA_Weighted",
    hallmark_genesets,
    mart
  ),
  NoPCA_Weighted = run_fgsea_for_group(
    all_snp_results_weighted_noPC,
    "NoPCA_Weighted",
    hallmark_genesets,
    mart
  )
)


##########################
# 10. Build NES matrix 
##########################

fgsea_main <- fgsea_all$PCA_Weighted

fgsea_filt <- fgsea_main %>%
  filter(padj < 0.25) %>%
  dplyr::select(SNP, pathway, NES)

nes_mat_w_pca <- fgsea_filt %>%
  pivot_wider(names_from = pathway, values_from = NES) %>%
  tibble::column_to_rownames("SNP")

nes_mat_w_pca <- nes_mat_w_pca[
  rowMeans(is.na(nes_mat_w_pca)) < 0.5,
  colMeans(is.na(nes_mat_w_pca)) < 0.5
]

nes_mat_w_pca[is.na(nes_mat_w_pca)] <- 0

cat(
  "NES matrix dimensions (SNP × pathway):",
  nrow(nes_mat_w_pca), "×", ncol(nes_mat_w_pca), "\n"
)

nes_bc <- as.matrix(nes_mat_w_pca)


##########################
# 11. Biclustering (BCCC)
##########################

set.seed(1)

bc_final <- biclust(
  nes_bc,
  method = BCCC(),
  delta = 0.5,
  number = 5
)

bc_final

sizes_final <- data.frame(
  bicluster = seq_len(bc_final@Number),
  n_snps = colSums(bc_final@RowxNumber > 0),
  n_paths = rowSums(bc_final@NumberxCol > 0)
)

print(sizes_final)


##########################
# 12. Heatmaps per bicluster
##########################

plot_bc_heatmap <- function(bc_obj, j, nes_matrix) {
  rows_j <- which(bc_obj@RowxNumber[, j])
  cols_j <- which(bc_obj@NumberxCol[j, ])
  
  if (length(rows_j) == 0 || length(cols_j) == 0) return(NULL)
  
  sub_j <- nes_matrix[rows_j, cols_j, drop = FALSE]
  colnames(sub_j) <- gsub("^HALLMARK_", "", colnames(sub_j))
  
  Heatmap(
    sub_j,
    name = "NES",
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    show_row_names = FALSE,
    column_title = paste0(
      "Bicluster ", j,
      " | nSNP = ", length(rows_j),
      " | nPath = ", length(cols_j)
    ),
    row_title = "SNPs",
    column_names_rot = 90,
    column_names_gp = grid::gpar(fontsize = 8)
  )
}

graphics.off()

for (j in seq_len(bc_final@Number)) {
  ht <- plot_bc_heatmap(bc_final, j, nes_bc)
  if (!is.null(ht)) draw(ht)
}


##########################
# 13. SNP and pathway content per bicluster
##########################

for (j in seq_len(bc_final@Number)) {
  rows_j <- which(bc_final@RowxNumber[, j])
  cols_j <- which(bc_final@NumberxCol[j, ])
  
  cat("\n=== Bicluster", j, "===\n")
  cat("SNPs (n =", length(rows_j), "):\n")
  print(rownames(nes_bc)[rows_j])
  cat("Pathways (n =", length(cols_j), "):\n")
  print(gsub("^HALLMARK_", "", colnames(nes_bc)[cols_j]))
}


##########################
# 14. Thesis figures
##########################

dir.create(file.path(out_root, "Figures"), recursive = TRUE, showWarnings = FALSE)

### Figure 2 Volcano plots for top 6 SNPs from main model
top_snps <- names(
  sort(sapply(all_snp_results_weighted, function(x) min(x$P.Value, na.rm = TRUE)))
)[1:6]

volcano_list <- list()

for (snp in top_snps) {
  df <- all_snp_results_weighted[[snp]]
  df$direction <- ifelse(df$logFC > 0, "Up", "Down")
  
  p <- ggplot(df, aes(x = logFC, y = -log10(P.Value), color = direction)) +
    geom_point(alpha = 0.5, size = 0.8) +
    scale_color_manual(values = c("Up" = "red", "Down" = "blue")) +
    theme_minimal() +
    ggtitle(paste("SNP:", snp)) +
    xlab("logFC") +
    ylab("-log10(raw p-value)") +
    theme(legend.position = "none")
  
  volcano_list[[snp]] <- p
}

pdf(
  file.path(out_root, "Figures", "Figure2_VolcanoGrid.pdf"),
  width = 10,
  height = 8
)
grid.arrange(grobs = volcano_list, ncol = 2)
dev.off()

### Figure 3 Full NES matrix heatmap
nes_full <- as.matrix(nes_mat_w_pca)
nes_full <- t(nes_full)

snp_order <- order(colMeans(nes_full))
nes_full <- nes_full[, snp_order, drop = FALSE]

rownames(nes_full) <- gsub("^HALLMARK_", "", rownames(nes_full))

col_fun <- colorRamp2(c(-3, 0, 3), c("blue", "white", "red"))
ht_opt$message <- FALSE

pdf(
  file.path(out_root, "Figures", "Figure3_NES_full_FINAL.pdf"),
  width = 20,
  height = 10
)

draw(
  Heatmap(
    nes_full,
    name = "NES",
    col = col_fun,
    cluster_rows = FALSE,
    cluster_columns = FALSE,
    show_row_names = TRUE,
    show_column_names = FALSE,
    column_title = "PRS313 SNPs",
    row_title = "Hallmark pathways",
    row_names_gp = gpar(fontsize = 9),
    heatmap_legend_param = list(
      title = "NES",
      legend_width = unit(6, "cm"),
      title_gp = gpar(fontsize = 10),
      labels_gp = gpar(fontsize = 9)
    )
  )
)
dev.off()

### Figures 4–8 Bicluster heatmaps

load("/DATA/users/s.becking/Output/Data/nes_mat_w_pca.RData")
load("/DATA/users/s.becking/Output/Data/biclust_bc_final.RData")

nes_bc     <- as.matrix(nes_mat_w_pca)
col_fun_bc <- colorRamp2(c(-3, 0, 3), c("blue", "white", "red"))

plot_bc_heatmap <- function(bc_obj, j, mat) {
  rows_j <- which(bc_obj@RowxNumber[, j])
  cols_j <- which(bc_obj@NumberxCol[j, ])
  if (length(rows_j) == 0 || length(cols_j) == 0) return(NULL)
  
  sub_j           <- mat[rows_j, cols_j, drop = FALSE]
  colnames(sub_j) <- gsub("^HALLMARK_", "", colnames(sub_j))
  
  Heatmap(
    sub_j,
    name             = "NES",
    col              = col_fun_bc,
    cluster_rows     = TRUE,
    cluster_columns  = TRUE,
    show_row_names   = FALSE,
    row_title        = "SNPs",
    column_title     = paste0(
      "Bicluster ", j,
      " | nSNP = ",  length(rows_j),
      " | nPath = ", length(cols_j)
    ),
    column_names_rot = 90,
    column_names_gp  = gpar(fontsize = 8)
  )
}

fig_dir <- "/DATA/users/s.becking/Final/Output/Figures"
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

graphics.off()
for (j in seq_len(bc_final@Number)) {
  ht <- plot_bc_heatmap(bc_final, j, nes_bc)
  if (is.null(ht)) next
  
  draw(ht)
  
  png(
    filename = file.path(fig_dir, sprintf("Figure%d_Bicluster%d.png", j + 3, j)),
    width = 1600, height = 1200, res = 150
  )
  draw(ht)
  dev.off()
}

##########################
# 15. Save data
##########################

save(
  expr_log2_filt,
  expr_pca_df,
  file = file.path(out_root, "Data", "expression_core.RData")
)

save(
  dosage_df,
  dosage_matrix_matched,
  prs_final,
  metadata_analysis,
  file = file.path(out_root, "Data", "genotype_meta_core.RData")
)

save(
  fgsea_all,
  file = file.path(out_root, "Data", "fgsea_all_main.RData")
)

save(
  nes_mat_w_pca,
  file = file.path(out_root, "Data", "nes_mat_w_pca.RData")
)

save(
  bc_final,
  file = file.path(out_root, "Data", "biclust_bc_final.RData")
)

write.csv(
  sizes_final,
  file.path(out_root, "Data", "bicluster_sizes_main.csv"),
  row.names = FALSE
)


##########################
# End of thesis script
##########################
