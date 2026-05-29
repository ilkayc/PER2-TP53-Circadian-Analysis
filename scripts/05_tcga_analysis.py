"""
Script 05: TCGA-BRCA Transcriptomic Validation
===============================================
Performs comprehensive mRNA expression analysis using TCGA-BRCA data (n=1,107).

Analyses:
1. Kaplan-Meier overall survival (PER2-High vs PER2-Low)
2. Molecular subtype comparison (HR+, HER2+, Triple Negative)
3. TP53 mutation status vs PER2 expression
4. PER2 vs TP53 Spearman correlation
5. Spearman correlation matrix (14-gene panel)
6. Differential expression (PER2-High vs PER2-Low)

Key results (manuscript):
- Log-rank p = 0.4468 (survival, not significant)
- Kruskal-Wallis p = 1.03e-37 (subtypes)
- Mann-Whitney U p = 6.78e-29 (TP53-WT vs Mutant)
- Spearman r = -0.017, p = 0.5741 (PER2 vs TP53)

Data: Download from cBioPortal (https://www.cbioportal.org/study/summary?id=brca_tcga)
  - mRNA_expression__RNA_Seq_V2_RSEM_.txt
  - mutations.txt
  - data_clinical_patient.txt

Output: figures/figure7_tcga_analysis.png

Software: Python 3.x, pandas, numpy, scipy, lifelines, matplotlib, seaborn
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import seaborn as sns
from scipy import stats
from scipy.stats import mannwhitneyu, kruskal
from matplotlib.patches import Patch
import warnings
warnings.filterwarnings("ignore")

from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test

# ── GENE PANEL ────────────────────────────────────────────────────────────────
GENES = ["PER2","TP53","BRCA1","BRCA2","CHEK2","PER1","PER3",
         "CLOCK","BMAL1","CRY1","CRY2","MYC","CCND1","CDKN1A"]

# ── LOAD DATA ─────────────────────────────────────────────────────────────────
# NOTE: Download these files from cBioPortal (brca_tcga study)
# and place them in the data/ directory

print("Loading TCGA-BRCA data...")
# Adjust paths if needed
mrna = pd.read_csv("data/mRNA_expression__RNA_Seq_V2_RSEM_.txt", sep="\t")
mut  = pd.read_csv("data/mutations.txt", sep="\t")
clin = pd.read_csv("data/data_clinical_patient.txt", sep="\t",
                   comment="#", header=0, low_memory=False)

print(f"  Samples: {len(mrna)}")

# ── DATA PREPARATION ──────────────────────────────────────────────────────────
# Log2 transform RSEM values
for g in GENES:
    if g in mrna.columns:
        mrna[g] = np.log2(pd.to_numeric(mrna[g], errors="coerce") + 1)

# Mutation status: NP=not profiled, WT=wild-type, other=mutant
for g in ["TP53","PER2"]:
    if g in mut.columns:
        mut[g+"_mut"] = mut[g].apply(
            lambda x: np.nan if str(x).strip()=="NP"
            else (0 if str(x).strip()=="WT" else 1)
        )

# Patient IDs
mrna["patientId"] = mrna["SAMPLE_ID"].str[:12]
mut["patientId"]  = mut["SAMPLE_ID"].str[:12]
clin["patientId"] = clin["PATIENT_ID"]

# Survival
clin["OS_MONTHS"] = pd.to_numeric(clin["OS_MONTHS"], errors="coerce")
clin["event"]     = clin["OS_STATUS"].astype(str).str.contains("1:|DECEASED|DEAD").astype(int)

# Molecular subtype (IHC-based)
def get_subtype(row):
    er  = str(row.get("ER_STATUS_BY_IHC","")).upper()
    pr  = str(row.get("PR_STATUS_BY_IHC","")).upper()
    her = str(row.get("IHC_HER2","")).upper()
    if "POSITIVE" in her:                           return "HER2+"
    elif "POSITIVE" in er or "POSITIVE" in pr:      return "HR+"
    elif "NEGATIVE" in er and "NEGATIVE" in pr:     return "Triple Negative"
    return "Unknown"

clin["SUBTYPE"] = clin.apply(get_subtype, axis=1)

# Merge datasets
mut_cols = ["patientId","SAMPLE_ID"] + [g+"_mut" for g in ["TP53","PER2"]
                                         if g+"_mut" in mut.columns]
merged = mrna.merge(mut[mut_cols], on=["SAMPLE_ID","patientId"], how="left")
merged = merged.merge(
    clin[["patientId","OS_MONTHS","event","SUBTYPE"]], on="patientId", how="left"
)
merged["TP53_mut"] = merged["TP53_mut"].fillna(0)

# PER2 median split
per2_median = merged["PER2"].median()
merged["PER2_group"] = np.where(merged["PER2"] > per2_median, "PER2-High", "PER2-Low")

print(f"  Final merged: {len(merged)} samples")
print(f"  PER2 median: {per2_median:.4f}")
print(f"  PER2-High: {(merged['PER2_group']=='PER2-High').sum()}")
print(f"  PER2-Low: {(merged['PER2_group']=='PER2-Low').sum()}")
print(f"  TP53 mutant: {int(merged['TP53_mut'].sum())}")

# ── STATISTICAL TESTS ─────────────────────────────────────────────────────────
# Spearman correlation
x = pd.to_numeric(merged["PER2"], errors="coerce")
y = pd.to_numeric(merged["TP53"], errors="coerce")
v = ~(x.isna()|y.isna())
r_val, p_corr = stats.spearmanr(x[v], y[v])

# Mann-Whitney: TP53-WT vs Mutant
wt  = merged[merged["TP53_mut"]==0]["PER2"].dropna()
mt  = merged[merged["TP53_mut"]==1]["PER2"].dropna()
_, p_mw = mannwhitneyu(wt, mt, alternative="two-sided")

# Kruskal-Wallis: subtypes
top    = ["HR+","HER2+","Triple Negative"]
groups = [merged[merged["SUBTYPE"]==s]["PER2"].dropna().values for s in top]
_, p_kw = kruskal(*[g for g in groups if len(g)>5])

# Log-rank survival
sd = merged[["OS_MONTHS","event","PER2_group"]].dropna()
hm = sd["PER2_group"]=="PER2-High"; lm = sd["PER2_group"]=="PER2-Low"
lr = logrank_test(sd.loc[hm,"OS_MONTHS"], sd.loc[lm,"OS_MONTHS"],
                  sd.loc[hm,"event"],    sd.loc[lm,"event"])

print(f"\n=== STATISTICAL RESULTS ===")
print(f"  Kruskal-Wallis (subtypes):          p = {p_kw:.2e}")
print(f"  Mann-Whitney (TP53-WT vs Mutant):   p = {p_mw:.2e}")
print(f"  Spearman (PER2 vs TP53):            r = {r_val:.3f}, p = {p_corr:.4f}")
print(f"  Log-rank (OS PER2-High vs Low):     p = {lr.p_value:.4f}")

# ── FIGURE ────────────────────────────────────────────────────────────────────
print("\nGenerating Figure 7...")
fig = plt.figure(figsize=(20, 24))
gs  = gridspec.GridSpec(3, 2, figure=fig, hspace=0.45, wspace=0.35)

# Panel A: Kaplan-Meier
ax1 = fig.add_subplot(gs[0, 0])
kmf = KaplanMeierFitter()
for group, color in [("PER2-High","#8B0000"),("PER2-Low","#191970")]:
    mask = sd["PER2_group"] == group
    kmf.fit(sd.loc[mask,"OS_MONTHS"], sd.loc[mask,"event"],
            label=f"{group} (n={mask.sum()})")
    kmf.plot_survival_function(ax=ax1, ci_show=True, color=color)
ax1.set_title(f"Overall Survival: PER2-High vs PER2-Low\n(Log-rank p = {lr.p_value:.4f})",
              fontsize=12, fontweight="bold")
ax1.set_xlabel("Time (Months)", fontsize=11)
ax1.set_ylabel("Survival Probability", fontsize=11)
ax1.legend(loc="upper right")

# Panel B: Molecular subtypes
ax2 = fig.add_subplot(gs[0, 1])
valid_pairs = [(s, merged[merged["SUBTYPE"]==s]["PER2"].dropna().values)
               for s in top if len(merged[merged["SUBTYPE"]==s]["PER2"].dropna())>5]
lbs, grps = zip(*valid_pairs)
bp = ax2.boxplot(grps, labels=[f"{s}\n(n={len(g)})" for s,g in zip(lbs,grps)],
                 patch_artist=True, widths=0.5)
for patch, color in zip(bp["boxes"], ["#8B6914","#8B0000","#191970"]):
    patch.set_facecolor(color); patch.set_alpha(0.75)
ax2.set_title(f"PER2 Expression by Molecular Subtype\n(Kruskal-Wallis p = {p_kw:.2e})",
              fontsize=12, fontweight="bold")
ax2.set_ylabel("PER2 Expression (log2 RSEM+1)", fontsize=11)

# Panel C: TP53 mutation status
ax3 = fig.add_subplot(gs[1, 0])
bp3 = ax3.boxplot([wt, mt],
                  labels=[f"TP53-WT\n(n={len(wt)})", f"TP53-Mutant\n(n={len(mt)})"],
                  patch_artist=True, widths=0.5)
bp3["boxes"][0].set_facecolor("#191970"); bp3["boxes"][0].set_alpha(0.7)
bp3["boxes"][1].set_facecolor("#8B0000"); bp3["boxes"][1].set_alpha(0.7)
y_max = max(wt.max(), mt.max())
ax3.plot([1,2],[y_max*1.03,y_max*1.03],"k-",linewidth=1)
ax3.text(1.5, y_max*1.05, "***", ha="center", fontsize=14, fontweight="bold")
ax3.set_title(f"PER2 Expression: TP53-WT vs TP53-Mutant\n(Mann-Whitney U p = {p_mw:.2e})",
              fontsize=12, fontweight="bold")
ax3.set_ylabel("PER2 Expression (log2 RSEM+1)", fontsize=11)

# Panel D: Scatter PER2 vs TP53
ax4 = fig.add_subplot(gs[1, 1])
colors_s = merged.loc[v,"TP53_mut"].map({0:"#191970",1:"#8B0000"}).fillna("gray")
ax4.scatter(x[v], y[v], c=colors_s, alpha=0.35, s=15)
z = np.polyfit(x[v], y[v], 1)
xl = np.linspace(x[v].min(), x[v].max(), 100)
ax4.plot(xl, np.poly1d(z)(xl), "k--", linewidth=1.5)
ax4.legend(handles=[Patch(color="#191970",alpha=0.7,label="TP53-WT"),
                    Patch(color="#8B0000",alpha=0.7,label="TP53-Mutant")], loc="upper right")
ax4.set_xlabel("PER2 Expression (log2 RSEM+1)", fontsize=11)
ax4.set_ylabel("TP53 Expression (log2 RSEM+1)", fontsize=11)
ax4.set_title(f"PER2 vs TP53 Expression\n(Spearman r = {r_val:.3f}, p = {p_corr:.4f})",
              fontsize=12, fontweight="bold")

# Panel E: Correlation matrix
ax5 = fig.add_subplot(gs[2, 0])
avail = [g for g in GENES if g in merged.columns]
gd    = merged[avail].apply(pd.to_numeric, errors="coerce")
corr  = gd.corr(method="spearman")
mask  = np.triu(np.ones_like(corr, dtype=bool))
sns.heatmap(corr, mask=mask, annot=True, fmt=".2f", cmap="RdBu_r",
            center=0, vmin=-1, vmax=1, ax=ax5,
            cbar_kws={"label":"Spearman r"}, annot_kws={"size":7})
ax5.set_title("Spearman Correlation Matrix\n14-Gene Panel (TCGA-BRCA)",
              fontsize=12, fontweight="bold")
ax5.tick_params(axis="x", rotation=45, labelsize=8)
ax5.tick_params(axis="y", rotation=0,  labelsize=8)

# Panel F: Differential expression PER2-High vs Low
ax6 = fig.add_subplot(gs[2, 1])
pvals = {}
for g in GENES:
    if g=="PER2" or g not in merged.columns: continue
    h = merged[merged["PER2_group"]=="PER2-High"][g].dropna()
    l = merged[merged["PER2_group"]=="PER2-Low"][g].dropna()
    if len(h)>10 and len(l)>10:
        _, p = mannwhitneyu(h, l, alternative="two-sided")
        pvals[g] = p

pval_df = pd.DataFrame({"Gene":list(pvals.keys()), "p":list(pvals.values())})
pval_df["-log10p"] = -np.log10(pval_df["p"])
pval_df = pval_df.sort_values("-log10p", ascending=True)
colors_bar = ["#8B0000" if p<0.05 else "#191970" for p in pval_df["p"]]
ax6.barh(pval_df["Gene"], pval_df["-log10p"], color=colors_bar, alpha=0.8)
ax6.axvline(-np.log10(0.05), color="gray", linestyle="--", linewidth=1.5)
ax6.set_xlabel("-log10(p-value)", fontsize=11)
ax6.set_title("Gene Expression Differences\nPER2-High vs PER2-Low",
              fontsize=12, fontweight="bold")
ax6.legend(handles=[Patch(color="#8B0000",alpha=0.8,label="p < 0.05"),
                    Patch(color="#191970",alpha=0.8,label="p ≥ 0.05")], fontsize=9)

plt.suptitle("TCGA-BRCA: PER2–TP53 Axis Comprehensive Analysis\n(n=1,107 samples)",
             fontsize=14, fontweight="bold", y=1.01)
plt.savefig("figures/figure7_tcga_analysis.png", dpi=300, bbox_inches="tight")
print("Figure saved: figures/figure7_tcga_analysis.png")
print("Done!")
