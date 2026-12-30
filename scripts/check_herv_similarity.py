#!/usr/bin/env python3

 
Usage:
    python check_herv_similarity.py <herv_deseq2_results.csv> [alpha] [log2fc]
Defaults: alpha = 0.05, log2fc = 1
Writes:   <input>_with_warnings.csv
"""
 
import sys
import os
import pandas as pd
 
HERE = os.path.dirname(os.path.abspath(__file__))
QC_FILE = os.path.join(HERE, "..", "resources", "qc", "high_similarity_herv_loci.txt")
 
 
def load_risky(path):
    with open(path) as fh:
        return set(line.strip().split("::")[0] for line in fh if line.strip())
 
 
def main(de_file, alpha=0.05, log2fc=1.0):
    de = pd.read_csv(de_file)
 
    # locate the locus-id column (prefer locus_id)
    id_col = ("locus_id" if "locus_id" in de.columns
              else "transcript" if "transcript" in de.columns
              else de.columns[0])
 
    risky = load_risky(QC_FILE)
    de["_locus"] = de[id_col].astype(str).str.split("::").str[0]
    de["Similarity_Warning"] = de["_locus"].isin(risky)
 
    sig = (de["padj"] < alpha) & (de["log2FoldChange"].abs() >= log2fc)
    n_sig = int(sig.sum())
    n_sig_risky = int((sig & de["Similarity_Warning"]).sum())
 
    out = de.drop(columns=["_locus"])
    out_path = de_file.replace(".csv", "") + "_with_warnings.csv"
    out.to_csv(out_path, index=False)
 
    print(f"High-similarity HERV loci in QC list       : {len(risky)}")
    print(f"Significant HERV loci (padj<{alpha}, |log2FC|>={log2fc}) : {n_sig}")
    print(f"  of which flagged high-similarity         : {n_sig_risky}")
    if n_sig:
        print(f"  percentage flagged                       : {100*n_sig_risky/n_sig:.1f}%")
    print(f"Annotated results written to               : {out_path}")
 
 
if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python check_herv_similarity.py <herv_deseq2_results.csv> [alpha] [log2fc]")
        sys.exit(1)
    a = float(sys.argv[2]) if len(sys.argv) > 2 else 0.05
    l = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
    main(sys.argv[1], a, l)
 
