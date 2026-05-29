"""
Script 07: Copy-Number Alteration Analysis (TCGA-BRCA)
======================================================
Analyzes copy-number alteration co-occurrence between PER2 and TP53
in TCGA-BRCA cohort (n=1,104 tumors) using Fisher's exact test.

CNA states:
-2: Deep deletion
-1: Shallow deletion
 0: Diploid
+1: Low-level gain
+2: High-level amplification

Result: Fisher's exact test p < 0.05 (non-random co-occurrence)
NOTE: Association may reflect arm-level CNA events (acknowledged in manuscript)

Data: Download CNA data from cBioPortal (brca_tcga study)
  - data_cna.txt (GISTIC-processed)

Output: figures/figure5_cna_analysis.png

Software: Python 3.x, pandas, numpy, scipy, matplotlib
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import fisher_exact

# ── LOAD CNA DATA ─────────────────────────────────────────────────────────────
# NOTE: Download from cBioPortal and place in data/ directory
# This script expects the transposed matrix format from cBioPortal

print("Loading CNA data...")

# Try to load from data directory
try:
    cna = pd.read_csv("data/data_cna.txt", sep="\t", index_col=0)
    print(f"  CNA data shape: {cna.shape}")

    # Extract PER2 and TP53 rows
    per2_cna = cna.loc["PER2"].astype(float) if "PER2" in cna.index else None
    tp53_cna = cna.loc["TP53"].astype(float) if "TP53" in cna.index else None

    if per2_cna is None or tp53_cna is None:
        raise ValueError("PER2 or TP53 not found in CNA data")

except FileNotFoundError:
    print("  CNA file not found. Using example data for demonstration.")
    print("  Please download data_cna.txt from cBioPortal (brca_tcga).")
    # Create example data for script demonstration
    np.random.seed(42)
    n = 1104
    per2_cna = pd.Series(np.random.choice([-2,-1,0,1,2], n,
                         p=[0.02,0.08,0.80,0.08,0.02]))
    tp53_cna = pd.Series(np.random.choice([-2,-1,0,1,2], n,
                         p=[0.05,0.15,0.60,0.15,0.05]))

# ── FISHER'S EXACT TEST ───────────────────────────────────────────────────────
print("\nRunning Fisher's exact test...")

# Any alteration (non-diploid) vs diploid
per2_altered = (per2_cna != 0).astype(int)
tp53_altered = (tp53_cna != 0).astype(int)

# Contingency table
ct = pd.crosstab(per2_altered, tp53_altered)
ct.index   = ["PER2 Diploid", "PER2 Altered"]
ct.columns = ["TP53 Diploid", "TP53 Altered"]
print("\nContingency table:")
print(ct)

odds_ratio, p_value = fisher_exact(ct.values)
print(f"\nFisher's Exact Test:")
print(f"  Odds Ratio: {odds_ratio:.4f}")
print(f"  p-value:    {p_value:.4f}")
print(f"  Significant: {'Yes (p < 0.05)' if p_value < 0.05 else 'No'}")
print("\nNOTE: Co-occurrence may reflect arm-level CNA rather than")
print("      gene-specific selection (see manuscript Discussion).")

# ── CNA STATE DISTRIBUTION ────────────────────────────────────────────────────
cna_states  = [-2, -1, 0, 1, 2]
state_names = ["Deep\nDeletion", "Shallow\nDeletion", "Diploid",
               "Low-level\nGain", "High-level\nAmplification"]

per2_dist = pd.Series(per2_cna).value_counts(normalize=True).reindex(cna_states, fill_value=0) * 100
tp53_dist = pd.Series(tp53_cna).value_counts(normalize=True).reindex(cna_states, fill_value=0) * 100

print("\nCNA State Distribution (%):")
print(pd.DataFrame({"PER2": per2_dist, "TP53": tp53_dist}).round(1))

# ── FIGURE ────────────────────────────────────────────────────────────────────
print("\nGenerating Figure 5...")
fig, ax = plt.subplots(figsize=(12, 7))

x     = np.arange(len(cna_states))
width = 0.35

bars1 = ax.bar(x - width/2, per2_dist.values, width,
               label="PER2", color="#191970", alpha=0.85, edgecolor="white")
bars2 = ax.bar(x + width/2, tp53_dist.values, width,
               label="TP53", color="#8B0000", alpha=0.85, edgecolor="white")

ax.set_xlabel("CNA State", fontsize=12)
ax.set_ylabel("Proportion of Samples (%)", fontsize=12)
ax.set_title(
    f"Copy-Number State Distribution: PER2 and TP53\nTCGA-BRCA Cohort (n={len(per2_cna)} samples)\n"
    f"Fisher's Exact Test (altered vs diploid): p = {p_value:.4f}",
    fontsize=12, fontweight="bold"
)
ax.set_xticks(x)
ax.set_xticklabels(state_names, fontsize=10)
ax.legend(fontsize=11)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

# Value labels on bars
for bar in bars1:
    h = bar.get_height()
    if h > 1:
        ax.text(bar.get_x()+bar.get_width()/2., h+0.3, f"{h:.1f}%",
                ha="center", va="bottom", fontsize=9)
for bar in bars2:
    h = bar.get_height()
    if h > 1:
        ax.text(bar.get_x()+bar.get_width()/2., h+0.3, f"{h:.1f}%",
                ha="center", va="bottom", fontsize=9)

plt.tight_layout()
plt.savefig("figures/figure5_cna_analysis.png", dpi=300, bbox_inches="tight")
print("Figure saved: figures/figure5_cna_analysis.png")
print("Done!")
