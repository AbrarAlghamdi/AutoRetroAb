
#   Rscript family_enrichment.R <de_csv> <out_csv> <alpha> <log2fc>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Usage: Rscript family_enrichment_FIXED.R <de_csv> <out_csv> <alpha> <log2fc>")
}

de_file <- args[1]
out_file <- args[2]
alpha    <- as.numeric(args[3])
log2fc   <- as.numeric(args[4])

de <- read.csv(de_file, stringsAsFactors = FALSE)
if (!"locus_id" %in% colnames(de)) stop("DE results must contain locus_id")

# --- family = prefix of locus_id, before the first underscore ---
de$family <- sub("_.*", "", de$locus_id)

# --- significance: padj < alpha AND |log2FC| >= log2fc ---
de$sig <- !is.na(de$padj) & de$padj < alpha & abs(de$log2FoldChange) >= log2fc

total     <- nrow(de)
total_sig <- sum(de$sig)

families <- sort(unique(de$family))
res <- data.frame()

for (fam in families) {
  in_fam <- de$family == fam
  a <- sum(de$sig &  in_fam)   # significant, in family
  c <- sum(!de$sig & in_fam)   # non-significant, in family
  b <- total_sig - a           # significant, outside family
  d <- (total - total_sig) - c # non-significant, outside family
  if (a == 0) next             # skip families with no significant locus

  ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2), alternative = "greater")
  res <- rbind(res, data.frame(
    family = fam,
    significant_in_family = a,
    total_in_family = a + c,
    odds_ratio = unname(ft$estimate),
    pvalue = ft$p.value
  ))
}

if (nrow(res) == 0) {
  write.csv(data.frame(), out_file, row.names = FALSE)
  cat("No family contains a significant locus.\n")
  quit(save = "no")
}

res$padj <- p.adjust(res$pvalue, method = "BH")   # Benjamini-Hochberg FDR
res <- res[order(res$padj), ]

write.csv(res, out_file, row.names = FALSE)
cat(sprintf("Tested %d families among %d loci (%d significant).\n",
            nrow(res), total, total_sig))
cat("Saved:", out_file, "\n")
