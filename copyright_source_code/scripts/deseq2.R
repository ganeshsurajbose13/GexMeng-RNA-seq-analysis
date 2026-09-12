#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
  library(pheatmap)
})

args <- commandArgs(trailingOnly = TRUE)

counts_file   <- args[1]
metadata_file <- args[2]
output_file   <- args[3]
norm_file     <- args[4]

outdir <- dirname(output_file)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

cat("\n========== DESEQ2 PIPELINE ==========\n")

# =========================
# LOAD COUNTS
# =========================
df <- read.table(counts_file, header = TRUE, sep = "\t",
                 comment.char = "#", stringsAsFactors = FALSE,
                 check.names = FALSE)

count_matrix <- df[, 7:ncol(df)]
rownames(count_matrix) <- df$Geneid

count_matrix <- as.data.frame(count_matrix)
count_matrix[] <- lapply(count_matrix, function(x) as.numeric(as.character(x)))
count_matrix <- as.matrix(count_matrix)
count_matrix[is.na(count_matrix)] <- 0
storage.mode(count_matrix) <- "integer"

# =========================
# CLEAN SAMPLE NAMES
# =========================
clean_names <- function(x) {
  x <- gsub(".*/samples/", "", x)
  x <- gsub("/alignment/Aligned.sortedByCoord.out.bam", "", x)
  trimws(x)
}
colnames(count_matrix) <- clean_names(colnames(count_matrix))

# =========================
# LOAD METADATA
# =========================
metadata <- read.csv(metadata_file, stringsAsFactors = FALSE)
metadata$sample_id <- trimws(metadata$sample_id)

if (!"condition" %in% colnames(metadata)) stop("missing condition column")

metadata <- metadata[match(colnames(count_matrix), metadata$sample_id), ]

if (any(is.na(metadata$sample_id))) stop("metadata mismatch")

metadata$condition <- factor(metadata$condition)

coldata <- data.frame(
  row.names = metadata$sample_id,
  condition = metadata$condition
)

# =========================
# DESEQ2
# =========================
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = coldata,
  design = ~ condition
)

dds <- dds[rowSums(counts(dds)) > 5, ]

dds <- DESeq(dds)

res <- results(dds)
norm_counts <- counts(dds, normalized = TRUE)

# =========================
# LOAD ANNOTATION (GENE SYMBOL)
# =========================
annotation_file <- "/home/ilab/gexmeng_rna/references/gencode.v45.annotation.gtf"

gtf <- rtracklayer::import(annotation_file)
genes <- gtf[gtf$type == "gene"]

annotation <- data.frame(
  Geneid = genes$gene_id,
  gene_symbol = genes$gene_name,
  gene_type = genes$gene_type,
  stringsAsFactors = FALSE
)

annotation$Geneid <- sub("\\..*", "", annotation$Geneid)
annotation <- unique(annotation)

# =========================
# CLEAN IDS
# =========================
res_df <- as.data.frame(res)
res_df$Geneid <- sub("\\..*", "", rownames(res_df))

norm_df <- as.data.frame(norm_counts)
norm_df$Geneid <- sub("\\..*", "", rownames(norm_df))

# =========================
# MERGE ANNOTATION
# =========================
res_annot <- merge(res_df, annotation, by = "Geneid", all.x = TRUE)
norm_annot <- merge(norm_df, annotation, by = "Geneid", all.x = TRUE)

# replace NA symbols
res_annot$gene_symbol[is.na(res_annot$gene_symbol)] <- res_annot$Geneid[is.na(res_annot$gene_symbol)]

# =========================
# SAVE OUTPUTS
# =========================
write.csv(res_annot, output_file, row.names = FALSE)
write.csv(norm_annot, norm_file, row.names = FALSE)

# =========================
# PCA
# =========================
vsd <- tryCatch(
  varianceStabilizingTransformation(dds, blind = FALSE),
  error = function(e) rlog(dds, blind = FALSE)
)

pca <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)

pca_plot <- ggplot(pca, aes(PC1, PC2, color = condition)) +
  geom_point(size = 4) +
  theme_minimal()

ggsave(file.path(outdir, "pca.png"), pca_plot)

# =========================
# VOLCANO (WITH SYMBOLS)
# =========================
res_annot$padj[is.na(res_annot$padj)] <- 1

res_annot$significant <- ifelse(
  res_annot$padj < 0.05 & abs(res_annot$log2FoldChange) > 1,
  "YES", "NO"
)

top <- head(res_annot[order(res_annot$padj), ], 10)

volcano <- ggplot(res_annot, aes(log2FoldChange, -log10(padj))) +
  geom_point(aes(color = significant), alpha = 0.7) +
  geom_text_repel(data = top, aes(label = gene_symbol), size = 3) +
  theme_minimal()

ggsave(file.path(outdir, "volcano.png"), volcano)

# =========================
# HEATMAP (GENE SYMBOL BASED)
# =========================
top_var <- head(order(rowVars(norm_counts), decreasing = TRUE), 50)
mat <- norm_counts[top_var, ]

gene_ids <- sub("\\..*", "", rownames(mat))

labels <- annotation$gene_symbol[match(gene_ids, annotation$Geneid)]
labels[is.na(labels)] <- gene_ids

rownames(mat) <- labels

pheatmap::pheatmap(
  mat,
  scale = "row",
  filename = file.path(outdir, "heatmap.png")
)

cat("\n========== COMPLETE ==========\n")
