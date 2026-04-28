# ==============================
# Cancer RNA-seq DESeq2 analysis and visualisation
# Project: LIFE4136 Rotation 2 Group 5
# Comparison: Embryonal carcinoma vs Hepatocellular carcinoma
# Input: STAR ReadsPerGene output files
# ==============================

library(DESeq2)
library(ggplot2)
library(ggrepel)
library(pheatmap)

# ------------------------------
# 1. Input and output directories
# ------------------------------

input_dir <- "Results/STAR_summary"
out_dir <- "Results/DESeq2"
data_dir <- "Data/count_matrix"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------
# 2. Define input files and sample metadata
# ------------------------------

files <- c(
  "ERR1404781_RPG.out.tab",
  "ERR1404782_RPG.out.tab",
  "ERR1404783_RPG.out.tab",
  "ERR1404784_RPG.out.tab",
  "ERR1404785_RPG.out.tab",
  "ERR1404786_RPG.out.tab",
  "ERR1404787_RPG.out.tab"
)

sample_names <- c(
  "ERR1404781", "ERR1404782", "ERR1404783", "ERR1404784",
  "ERR1404785", "ERR1404786", "ERR1404787"
)

# ERR1404781-ERR1404784 = Hepatocellular carcinoma
# ERR1404785-ERR1404787 = Embryonal carcinoma
condition <- c(
  "Hepato", "Hepato", "Hepato", "Hepato",
  "Embryo", "Embryo", "Embryo"
)

# ------------------------------
# 3. Generate count matrix
# ------------------------------

first_file <- read.table(
  file.path(input_dir, files[1]),
  header = FALSE,
  stringsAsFactors = FALSE,
  fill = TRUE
)

gene_ids <- first_file[, 1]

count_list <- lapply(files, function(f) {
  dat <- read.table(
    file.path(input_dir, f),
    header = FALSE,
    stringsAsFactors = FALSE,
    fill = TRUE
  )
  
  # STAR ReadsPerGene.out.tab columns:
  # column 1 = gene ID
  # column 2 = unstranded counts
  # column 3 = stranded forward
  # column 4 = stranded reverse
  # Here column 4 is used following the original analysis.
  counts <- as.numeric(dat[, 4])
  return(counts)
})

count_matrix <- do.call(cbind, count_list)

rownames(count_matrix) <- gene_ids
colnames(count_matrix) <- sample_names

# Remove STAR summary rows
count_matrix <- count_matrix[!grepl("^N_", rownames(count_matrix)), ]

# Convert to numeric data frame
count_matrix <- as.data.frame(count_matrix)
count_matrix[] <- lapply(count_matrix, as.numeric)

# Remove rows containing NA values
na_rows <- rowSums(is.na(count_matrix)) > 0
cat("Rows with NA removed:", sum(na_rows), "\n")
count_matrix <- count_matrix[!na_rows, ]

# Remove genes with zero counts across all samples
count_matrix <- count_matrix[rowSums(count_matrix) > 0, ]

# Save count matrix
write.csv(
  count_matrix,
  file = file.path(data_dir, "cancer_count_matrix.csv"),
  row.names = TRUE
)

cat("Count matrix generated successfully.\n")
cat("Number of genes:", nrow(count_matrix), "\n")

# ------------------------------
# 4. Create sample information table
# ------------------------------

coldata <- data.frame(
  condition = condition
)

rownames(coldata) <- colnames(count_matrix)
coldata$condition <- factor(coldata$condition)

# Check that sample order matches
if (!all(rownames(coldata) == colnames(count_matrix))) {
  stop("Sample names in coldata do not match count matrix column names.")
}

print(coldata)

# ------------------------------
# 5. Run DESeq2
# ------------------------------

dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(count_matrix)),
  colData = coldata,
  design = ~ condition
)

dds <- DESeq(dds)

# Contrast: Embryo vs Hepato
# Positive log2FoldChange = higher expression in Embryo
# Negative log2FoldChange = higher expression in Hepato
res <- results(dds, contrast = c("condition", "Embryo", "Hepato"))
res <- res[order(res$padj), ]

res_df <- as.data.frame(res)
res_df$gene <- rownames(res_df)

write.csv(
  res_df,
  file = file.path(out_dir, "DESeq2_Embryo_vs_Hepato_results.csv"),
  row.names = FALSE
)

# Save significant DEGs
res_sig <- res_df[!is.na(res_df$padj) & res_df$padj < 0.05, ]

write.csv(
  res_sig,
  file = file.path(out_dir, "DESeq2_significant_padj0.05.csv"),
  row.names = FALSE
)

# Save upregulated genes in each condition
embryo_up <- res_df[
  !is.na(res_df$padj) &
    res_df$padj < 0.05 &
    res_df$log2FoldChange > 1,
]

hepato_up <- res_df[
  !is.na(res_df$padj) &
    res_df$padj < 0.05 &
    res_df$log2FoldChange < -1,
]

write.csv(
  embryo_up,
  file = file.path(out_dir, "DESeq2_UP_in_Embryo.csv"),
  row.names = FALSE
)

write.csv(
  hepato_up,
  file = file.path(out_dir, "DESeq2_UP_in_Hepato.csv"),
  row.names = FALSE
)

cat("Embryo upregulated genes:", nrow(embryo_up), "\n")
cat("Hepato upregulated genes:", nrow(hepato_up), "\n")

# ------------------------------
# 6. Variance stabilising transformation
# ------------------------------

vsd <- vst(dds, blind = FALSE)

# ------------------------------
# 7. PCA plot
# ------------------------------

pcaData <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
pcaData$sample <- rownames(pcaData)

percentVar <- round(100 * attr(pcaData, "percentVar"))

p_pca <- ggplot(
  pcaData,
  aes(PC1, PC2, color = condition, label = sample)
) +
  geom_point(size = 5) +
  geom_text_repel(size = 4, show.legend = FALSE) +
  theme_classic(base_size = 14) +
  labs(
    title = "PCA of RNA-seq samples",
    x = paste0("PC1 (", percentVar[1], "%)"),
    y = paste0("PC2 (", percentVar[2], "%)"),
    color = "Condition"
  )

ggsave(
  filename = file.path(out_dir, "PCA_Embryo_vs_Hepato.png"),
  plot = p_pca,
  width = 8,
  height = 6,
  dpi = 300
)

# ------------------------------
# 8. Top 20 DEG heatmap
# ------------------------------

resOrdered <- res[!is.na(res$padj), ]
resOrdered <- resOrdered[order(resOrdered$padj), ]

topGenes <- rownames(resOrdered)[1:20]

mat <- assay(vsd)[topGenes, ]
mat <- t(scale(t(mat)))

annotation_col <- data.frame(
  Condition = coldata$condition
)
rownames(annotation_col) <- colnames(mat)

png(
  filename = file.path(out_dir, "Heatmap_Top20_DEGs.png"),
  width = 1800,
  height = 1400,
  res = 200
)

pheatmap(
  mat,
  annotation_col = annotation_col,
  show_rownames = TRUE,
  show_colnames = TRUE,
  cluster_cols = TRUE,
  cluster_rows = TRUE,
  color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
  main = "Top 20 Differentially Expressed Genes"
)

dev.off()

# ------------------------------
# 9. Volcano plot
# ------------------------------

volcano_df <- res_df[!is.na(res_df$padj), ]

volcano_df$change <- "Not significant"

volcano_df$change[
  volcano_df$padj < 0.05 &
    volcano_df$log2FoldChange > 1
] <- "Embryo upregulated"

volcano_df$change[
  volcano_df$padj < 0.05 &
    volcano_df$log2FoldChange < -1
] <- "Hepato upregulated"

embryo_up_n <- sum(volcano_df$change == "Embryo upregulated")
hepato_up_n <- sum(volcano_df$change == "Hepato upregulated")

# Label top 15 most significant genes
top_label <- volcano_df[order(volcano_df$padj), ][1:15, ]

p_volcano <- ggplot(
  volcano_df,
  aes(x = log2FoldChange, y = -log10(padj), color = change)
) +
  geom_point(alpha = 0.7, size = 1.8) +
  scale_color_manual(
    values = c(
      "Embryo upregulated" = "blue",
      "Hepato upregulated" = "red",
      "Not significant" = "grey70"
    )
  ) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  geom_text_repel(
    data = top_label,
    aes(label = gene),
    size = 3,
    max.overlaps = Inf,
    show.legend = FALSE
  ) +
  annotate(
    "text",
    x = max(volcano_df$log2FoldChange, na.rm = TRUE) * 0.55,
    y = max(-log10(volcano_df$padj), na.rm = TRUE) * 0.85,
    label = paste0("Embryo up: ", embryo_up_n),
    color = "blue",
    size = 6
  ) +
  annotate(
    "text",
    x = min(volcano_df$log2FoldChange, na.rm = TRUE) * 0.55,
    y = max(-log10(volcano_df$padj), na.rm = TRUE) * 0.85,
    label = paste0("Hepato up: ", hepato_up_n),
    color = "red",
    size = 6
  ) +
  theme_classic(base_size = 14) +
  labs(
    title = "Volcano Plot: Embryo vs Hepato",
    x = "log2 Fold Change (Embryo / Hepato)",
    y = "-log10 Adjusted p-value",
    color = "Expression change"
  )

ggsave(
  filename = file.path(out_dir, "Volcano_Embryo_vs_Hepato.png"),
  plot = p_volcano,
  width = 10,
  height = 7,
  dpi = 300
)

cat("Cancer DESeq2 analysis completed successfully.\n")
