
# Usage (one or more DE csvs; combine HERV+L1 by listing both):
#   Rscript cyto_enrich.R <de1.csv> [de2.csv ...] <alpha> <log2fc>
# Example:
#   Rscript cyto_enrich.R herv_deseq2_results.csv l1_deseq2_results.csv 0.05 1
 
args <- commandArgs(trailingOnly=TRUE); n <- length(args)
alpha <- as.numeric(args[n-1]); lfc <- as.numeric(args[n]); files <- args[1:(n-2)]
de <- do.call(rbind, lapply(files, function(f) read.csv(f, stringsAsFactors=FALSE)))
pos <- sub("^[^_]*_","",de$locus_id)          # drop family prefix
de$cyto  <- sub("[a-z]+$","",pos)             # strip trailing locus letter -> cytoband
de$chrom <- sub("[pq].*","",de$cyto)          # chromosome
de$sig <- !is.na(de$padj) & de$padj<alpha & abs(de$log2FoldChange)>=lfc
tot <- nrow(de); tsig <- sum(de$sig)
 
enr <- function(key,lab){
  res<-data.frame()
  for(k in unique(key)){
    inf<-key==k; a<-sum(de$sig&inf); c<-sum(!de$sig&inf); if(a==0) next
    ft<-fisher.test(matrix(c(a,tsig-a,c,(tot-tsig)-c),nrow=2,byrow=TRUE),alternative="greater")
    res<-rbind(res,data.frame(key=k,sig=a,total=a+c,
          odds_ratio=round(unname(ft$estimate),2),pvalue=signif(ft$p.value,3)))
  }
  res$padj<-signif(p.adjust(res$pvalue,method="BH"),3)
  res<-res[order(res$padj),]
  cat(sprintf("\n== %s enrichment : %d significant / %d loci ==\n",lab,tsig,tot))
  print(res,row.names=FALSE)
  invisible(res)
}
cat(sprintf("Input: %d loci from %d file(s)\n",tot,length(files)))
enr(de$cyto,"CYTOBAND")
enr(de$chrom,"CHROMOSOME")
 
