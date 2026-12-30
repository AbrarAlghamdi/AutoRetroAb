#!/usr/bin/env python3
 
Usage:
    python check_l1_similarity.py <l1_deseq2_results.csv> [alpha] [log2fc]
Defaults: alpha = 0.05, log2fc = 1
Writes:   <input>_with_warnings.csv
"""
 
import sys
import os
import pandas as pd
 
HERE = os.path.dirname(os.path.abspath(__file__))
QC_FILE = os.path.join(HERE, "..", "resources", "qc", "L1_high_redundancy_loci.tsv")
 
 
def load_high_redundancy(path):
    """Return the set of high-redundancy locus names.
    Lines look like:  L1FLI_10p11.22::chr10:33509832-33517879(-)\t369
    Keep only the locus name before '::' to match DESeq2 locus ids.
    """
    risky = set()
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            name = line.split("\t")[0].split("::")[0]
            risky.add(name)
    return risky
 
 
def main(de_file, alpha=0.05, log2fc=1.0):
    de = pd.read_csv(de_file)
 
    # locate the locus-id column (prefer locus_id)
    id_col = ("locus_id" if "locus_id" in de.columns
              else "transcript" if "transcript" in de.columns
              else de.columns[0])
 
    risky = load_high_redundancy(QC_FILE)
    de["_locus"] = de[id_col].astype(str).str.split("::").str[0]
    de["Similarity_Warning"] = de["_locus"].isin(risky)
 
    padj_col = "padj" if "padj" in de.columns else "adj.P.Val"
    lfc_col = "log2FoldChange" if "log2FoldChange" in de.columns else "logFC"
    sig = (de[padj_col] < alpha) & (de[lfc_col].abs() >= log2fc)
 
    n_sig = int(sig.sum())
    n_sig_risky = int((sig & de["Similarity_Warning"]).sum())
 
    out = de.drop(columns=["_locus"])
    out_path = de_file.replace(".csv", "") + "_with_warnings.csv"
    out.to_csv(out_path, index=False)
 
    print(f"High-redundancy L1 loci in QC list          : {len(risky)}")
    print(f"Significant L1 loci (padj<{alpha}, |log2FC|>={log2fc}) : {n_sig}")
    print(f"  of which flagged high-redundancy          : {n_sig_risky}")
    if n_sig:
        print(f"  percentage flagged                        : {100*n_sig_risky/n_sig:.1f}%")
    print(f"Annotated results written to                : {out_path}")
 
 
if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python check_l1_similarity.py <l1_deseq2_results.csv> [alpha] [log2fc]")
        sys.exit(1)
    a = float(sys.argv[2]) if len(sys.argv) > 2 else 0.05
    l = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    main(sys.argv[1], a, l)
 
