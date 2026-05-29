"""
Script 06: Pathway Enrichment Analysis via Enrichr
===================================================
Performs pathway enrichment analysis for:
1. Full 14-gene panel
2. PER2 direct interaction partners (n=9 genes)

Databases queried:
- KEGG 2021 Human
- Reactome 2022
- GO Biological Process 2023
- WikiPathway 2023 Human

Significance threshold: adjusted p-value < 0.05

Key results (manuscript, Figure 4):
- KEGG Circadian Rhythm: adj p = 2.72e-15
- KEGG Breast Cancer: adj p = 1.57e-08
- KEGG p53 Signaling: adj p = 1.44e-06
- GO Photoperiodism: adj p = 1.77e-15
- WikiPathways Melatonin Metabolism: adj p = 1.21e-11

Output: figures/figure4_pathway_enrichment.png
        results/pathway_enrichment_14gene.csv
        results/pathway_enrichment_per2hub.csv

Software: Python 3.x, requests, pandas, matplotlib
Platform: Enrichr (Chen EY et al., BMC Bioinformatics 2013)
"""

import requests
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import time

# ── GENE LISTS ────────────────────────────────────────────────────────────────
GENES_ALL = [
    "PER2","TP53","BRCA1","BRCA2","CHEK2",
    "PER1","PER3","CLOCK","ARNTL","CRY1","CRY2",
    "MYC","CCND1","CDKN1A"
]

# PER2 direct interaction partners from STRING (degree=8)
GENES_PER2_HUB = [
    "PER2","TP53","ARNTL","CRY1","CRY2","PER1","PER3","CLOCK","MYC"
]

ENRICHR_URL = "https://maayanlab.cloud/Enrichr"

DATABASES = {
    "KEGG_2021_Human":            "KEGG Pathways",
    "Reactome_2022":              "Reactome",
    "GO_Biological_Process_2023": "GO Biological Process",
    "WikiPathway_2023_Human":     "WikiPathways",
}

def run_enrichr(genes, description):
    """Submit gene list to Enrichr and retrieve enrichment results."""
    print(f"  Submitting: {description}")

    r = requests.post(
        f"{ENRICHR_URL}/addList",
        files={
            "list":        (None, "\n".join(genes)),
            "description": (None, description)
        }
    )
    user_list_id = r.json()["userListId"]
    time.sleep(1.5)

    results = {}
    for db, label in DATABASES.items():
        r2 = requests.get(
            f"{ENRICHR_URL}/enrich",
            params={"userListId": user_list_id, "backgroundType": db}
        )
        data = r2.json().get(db, [])
        df   = pd.DataFrame(data, columns=[
            "rank","term","p_value","z_score","combined_score",
            "genes","adj_p_value","old_p","old_adj_p"
        ])
        df = df[df["adj_p_value"] < 0.05].sort_values("combined_score", ascending=False)
        results[label] = df
        print(f"    {label}: {len(df)} significant pathways")
        time.sleep(0.5)

    return results

def save_csv(results, filename):
    rows = []
    for label, df in results.items():
        for _, row in df.head(10).iterrows():
            rows.append({
                "database":    label,
                "term":        row["term"],
                "adj_p_value": round(row["adj_p_value"], 8),
                "combined_score": round(row["combined_score"], 2),
                "n_genes":     len(row["genes"]),
                "genes":       ", ".join(row["genes"]) if isinstance(row["genes"], list)
                               else str(row["genes"])
            })
    pd.DataFrame(rows).to_csv(filename, index=False)
    print(f"  Saved: {filename}")

# ── RUN ANALYSES ──────────────────────────────────────────────────────────────
print("Running pathway enrichment analysis...")
print("\nAnalysis 1: Full 14-gene panel")
results_all  = run_enrichr(GENES_ALL,  "14-Gene Circadian-Oncogenic Panel")
save_csv(results_all, "results/pathway_enrichment_14gene.csv")

print("\nAnalysis 2: PER2 hub network")
results_per2 = run_enrichr(GENES_PER2_HUB, "PER2 Direct Interaction Partners")
save_csv(results_per2, "results/pathway_enrichment_per2hub.csv")

# ── FIGURE ────────────────────────────────────────────────────────────────────
print("\nGenerating Figure 4...")

def shorten(term, maxlen=38):
    t = term.split("(")[0].strip()
    return t[:maxlen-3]+"..." if len(t)>maxlen else t

fig, axes = plt.subplots(2, 2, figsize=(22, 18))
fig.patch.set_facecolor("white")

panels = [
    ("KEGG Pathways",         "#2C3E8C", axes[0,0], "14-Gene Panel — KEGG",    results_all),
    ("KEGG Pathways",         "#2E7D32", axes[0,1], "PER2 Hub — KEGG",         results_per2),
    ("GO Biological Process", "#8B1A1A", axes[1,0], "14-Gene Panel — GO BP",   results_all),
    ("GO Biological Process", "#6A1B9A", axes[1,1], "PER2 Hub — GO BP",        results_per2),
]

for db, color, ax, title, results in panels:
    df = results.get(db, pd.DataFrame())
    if len(df) == 0:
        ax.text(0.5,0.5,"No significant results",ha="center",va="center",transform=ax.transAxes)
        ax.set_title(title, fontsize=12, fontweight="bold")
        continue

    top = df.head(8).copy()
    top["term_short"] = top["term"].apply(shorten)
    top["-log10p"]    = -np.log10(top["adj_p_value"].clip(lower=1e-10))

    ax.barh(range(len(top)), top["-log10p"].values,
            color=color, alpha=0.82, edgecolor="white", height=0.65)
    ax.set_yticks(range(len(top)))
    ax.set_yticklabels(top["term_short"].values, fontsize=10)

    for i, (_, row) in enumerate(top.iterrows()):
        n = len(row["genes"]) if isinstance(row["genes"],list) else len(str(row["genes"]).split(","))
        ax.text(row["-log10p"]+0.1, i, f"n={n}", va="center", fontsize=9, color="#333333")
        ax.text(0.15, i, f"p={row['adj_p_value']:.1e}",
                va="center", ha="left", fontsize=8, color="white", fontweight="bold")

    ax.axvline(-np.log10(0.05), color="gray", linestyle="--", linewidth=1.5, label="adj p=0.05")
    ax.set_xlabel("-log10(adj p-value)", fontsize=11)
    ax.set_title(f"{title}\n(adj p < 0.05)", fontsize=11, fontweight="bold", color=color)
    ax.invert_yaxis()
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.legend(fontsize=9, loc="lower right")

plt.suptitle(
    "Pathway Enrichment: Full 14-Gene Panel vs PER2 Hub Network\n"
    "Enrichr (Chen EY et al., BMC Bioinformatics 2013); adj p < 0.05",
    fontsize=13, fontweight="bold", y=1.02
)
plt.tight_layout()
plt.savefig("figures/figure4_pathway_enrichment.png", dpi=300, bbox_inches="tight", facecolor="white")
print("Figure saved: figures/figure4_pathway_enrichment.png")
print("Done!")
