"""
Script 03: Network Centrality Metrics and Community Detection
=============================================================
Computes four centrality metrics for all 14 nodes and performs
community detection using greedy modularity optimization (Figure 3).

Metrics computed:
- Degree centrality
- Betweenness centrality (weighted, normalized)
- Closeness centrality
- Eigenvector centrality (weighted)
- Community structure (Clauset et al. 2004)

Output: figure3_centrality_metrics.png, results/centrality_metrics.csv

Software: Python 3.x, networkx, matplotlib, seaborn, pandas
Reference: Hagberg et al. (2008) for NetworkX
"""

import json
import networkx as nx
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns

# ── LOAD DATA ─────────────────────────────────────────────────────────────────
print("Loading STRING network data...")
with open("data/string_network_data.json") as f:
    edges = json.load(f)

GENES = [
    "PER1", "PER2", "PER3", "CLOCK", "ARNTL",
    "CRY1", "CRY2",
    "TP53", "MYC", "CCND1", "CDKN1A",
    "BRCA1", "BRCA2", "CHEK2"
]

G = nx.Graph()
G.add_nodes_from(GENES)
for e in edges:
    a, b = e["preferredName_A"], e["preferredName_B"]
    if a in GENES and b in GENES:
        G.add_edge(a, b, weight=e["score"])

print(f"  Graph: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")

# ── COMPUTE CENTRALITY METRICS ────────────────────────────────────────────────
print("Computing centrality metrics...")

degree_cent      = nx.degree_centrality(G)
betweenness_cent = nx.betweenness_centrality(G, weight="weight", normalized=True)
closeness_cent   = nx.closeness_centrality(G)

try:
    eigenvector_cent = nx.eigenvector_centrality(G, weight="weight", max_iter=1000)
except nx.PowerIterationFailedConvergence:
    print("  WARNING: Eigenvector centrality did not converge. Using degree centrality.")
    eigenvector_cent = degree_cent

# Results DataFrame
results = pd.DataFrame({
    "Gene":                   list(degree_cent.keys()),
    "Degree Centrality":      [round(degree_cent[g],      4) for g in degree_cent],
    "Betweenness Centrality": [round(betweenness_cent[g], 4) for g in degree_cent],
    "Closeness Centrality":   [round(closeness_cent[g],   4) for g in degree_cent],
    "Eigenvector Centrality": [round(eigenvector_cent[g], 4) for g in degree_cent],
    "Degree (raw)":           [G.degree(g) for g in degree_cent],
})
results = results.sort_values("Degree Centrality", ascending=False).reset_index(drop=True)

print("\n=== CENTRALITY RESULTS ===")
print(results.to_string(index=False))

results.to_csv("results/centrality_metrics.csv", index=False)
print("\nSaved: results/centrality_metrics.csv")

# Rankings per metric
print("\n=== RANKINGS ===")
for metric in ["Degree Centrality","Betweenness Centrality","Closeness Centrality","Eigenvector Centrality"]:
    ranked = results.sort_values(metric, ascending=False)["Gene"].tolist()
    per2_rank = ranked.index("PER2") + 1
    tp53_rank = ranked.index("TP53") + 1
    print(f"  {metric}: PER2={per2_rank}, TP53={tp53_rank} | Top5={ranked[:5]}")

# ── COMMUNITY DETECTION ───────────────────────────────────────────────────────
print("\n=== COMMUNITY DETECTION (Greedy Modularity) ===")
try:
    from networkx.algorithms.community import greedy_modularity_communities
    communities = greedy_modularity_communities(G, weight="weight")
    print(f"  Modules detected: {len(communities)}")
    for i, community in enumerate(communities, 1):
        print(f"  Module {i}: {sorted(community)}")
except Exception as ex:
    print(f"  Community detection error: {ex}")

# ── FIGURE ────────────────────────────────────────────────────────────────────
print("\nGenerating Figure 3...")
fig, axes = plt.subplots(1, 2, figsize=(18, 7))

# Left: Heatmap
heatmap_data = results.set_index("Gene")[[
    "Degree Centrality", "Betweenness Centrality",
    "Closeness Centrality", "Eigenvector Centrality"
]]
sns.heatmap(heatmap_data, annot=True, fmt=".3f", cmap="YlOrRd",
            linewidths=0.5, ax=axes[0],
            cbar_kws={"label": "Centrality Score"})
axes[0].set_title("Network Centrality Metrics — 14-Gene Panel",
                  fontsize=12, fontweight="bold")
axes[0].tick_params(axis="x", rotation=30)

# Right: Bar chart — Degree Centrality
colors = ["#8B0000" if g in ["PER2","TP53"] else "#191970"
          for g in results["Gene"]]
axes[1].barh(results["Gene"], results["Degree Centrality"], color=colors)
axes[1].set_xlabel("Degree Centrality", fontsize=11)
axes[1].set_title("Degree Centrality by Gene", fontsize=12, fontweight="bold")
axes[1].invert_yaxis()
axes[1].axvline(results["Degree Centrality"].mean(), color="gray",
                linestyle="--", linewidth=1, label="Mean")
axes[1].legend()

plt.tight_layout()
plt.savefig("figures/figure3_centrality_metrics.png", dpi=300, bbox_inches="tight")
print("Figure saved: figures/figure3_centrality_metrics.png")
print("Done!")
