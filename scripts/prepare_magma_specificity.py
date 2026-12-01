import pandas as pd
import os

print("--- Step 1: Loading Ensembl -> Symbol mappings ---")
scores_file = "results/snrna_gene_scores.tsv"
scores = pd.read_csv(scores_file, sep="\t", usecols=["ensembl_id", "symbol"]).dropna()
ens_to_sym = dict(zip(scores["ensembl_id"], scores["symbol"]))
print(f"Loaded {len(ens_to_sym):,} Ensembl -> Symbol mappings.")

print("--- Step 2: Loading Symbol -> Entrez mappings from NCBI37.3.gene.loc ---")
loc_file = "references/magma/NCBI37.3.gene.loc"
sym_to_entrez = {}
with open(loc_file, "r") as f:
    for line in f:
        parts = line.strip().split()
        if len(parts) >= 6:
            sym_to_entrez[parts[5].upper()] = parts[0]
print(f"Loaded {len(sym_to_entrez):,} Symbol -> Entrez mappings.")

print("--- Step 3: Cleaning specificity matrix column names ---")
spec_file = "results/specificity.txt"
spec = pd.read_csv(spec_file, sep="\t")

# Fix spaces and special symbols
spec.columns = [
    c.strip().replace("Endothelial cells", "Endothelial_cells")
             .replace("CADPS2+ neurons", "CADPS2pos_neurons")
             .replace(" ", "_")
             .replace("+", "pos")
    for c in spec.columns
]
print("Clean columns:", list(spec.columns))

print("--- Step 4: Mapping to numeric Entrez IDs ---")
spec["ENTREZ"] = spec["GENE"].apply(lambda ens: sym_to_entrez.get(ens_to_sym.get(ens, "").upper()))
matched = spec.dropna(subset=["ENTREZ"]).copy()

cols = ["ENTREZ"] + [c for c in spec.columns if c not in ["GENE", "ENTREZ"]]
matched = matched[cols].rename(columns={"ENTREZ": "GENE"})
matched = matched.groupby("GENE", as_index=False).mean()

out_dir = "results/magma"
os.makedirs(out_dir, exist_ok=True)
out_file = os.path.join(out_dir, "specificity_magma.txt")
matched.to_csv(out_file, sep="\t", index=False)
print(f"SUCCESS: Generated {out_file} with {len(matched):,} genes and {len(matched.columns)-1} cell types.")
