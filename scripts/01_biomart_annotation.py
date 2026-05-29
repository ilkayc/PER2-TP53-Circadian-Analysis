"""
Script 01: Ensembl BioMart Gene Annotation
==========================================
Retrieves GO biological process annotations and disease phenotypes
for the 14-gene circadian-oncogenic panel from Ensembl v110.

Output: Functional annotation table (Table 1 in manuscript)

Software: Python 3.x, biomart, pandas
Database: Ensembl Genes 110 (GRCh38)
"""

import pandas as pd
from biomart import BiomartServer

# ── GENE PANEL ────────────────────────────────────────────────────────────────
GENES = [
    "PER1", "PER2", "PER3", "CLOCK", "ARNTL",
    "CRY1", "CRY2",                              # Core circadian regulators
    "TP53", "MYC", "CCND1", "CDKN1A",           # Cell cycle regulators
    "BRCA1", "BRCA2", "CHEK2"                    # DNA damage response
]

# ── BIOMART CONNECTION ────────────────────────────────────────────────────────
print("Connecting to Ensembl BioMart (v110)...")
server   = BiomartServer("http://www.ensembl.org/biomart")
mart     = server.datasets["hsapiens_gene_ensembl"]

# ── QUERY: GO BIOLOGICAL PROCESS ─────────────────────────────────────────────
print("Querying GO Biological Process annotations...")
go_response = mart.search({
    "filters": {"hgnc_symbol": GENES},
    "attributes": [
        "hgnc_symbol",
        "go_id",
        "name_1006",          # GO term name
        "namespace_1003",     # GO domain (biological_process etc.)
    ]
})

go_data = []
for line in go_response.iter_lines():
    decoded = line.decode("utf-8")
    fields  = decoded.split("\t")
    if len(fields) == 4 and fields[2] == "biological_process":
        go_data.append({
            "Gene":    fields[0],
            "GO_ID":   fields[1],
            "GO_Term": fields[3],
        })

go_df = pd.DataFrame(go_data)
print(f"  GO annotations retrieved: {len(go_df)} entries")

# ── QUERY: DISEASE PHENOTYPES ─────────────────────────────────────────────────
print("Querying disease phenotype annotations...")
pheno_response = mart.search({
    "filters": {"hgnc_symbol": GENES},
    "attributes": [
        "hgnc_symbol",
        "phenotype_description",
    ]
})

pheno_data = []
for line in pheno_response.iter_lines():
    decoded = line.decode("utf-8")
    fields  = decoded.split("\t")
    if len(fields) == 2 and fields[1]:
        pheno_data.append({
            "Gene":       fields[0],
            "Phenotype":  fields[1],
        })

pheno_df = pd.DataFrame(pheno_data)
print(f"  Phenotype annotations retrieved: {len(pheno_df)} entries")

# ── SAVE OUTPUTS ──────────────────────────────────────────────────────────────
go_df.to_csv("results/go_annotations.csv", index=False)
pheno_df.to_csv("results/phenotype_annotations.csv", index=False)
print("\nOutputs saved:")
print("  results/go_annotations.csv")
print("  results/phenotype_annotations.csv")
print("\nDone!")
