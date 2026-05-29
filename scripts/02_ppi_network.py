"""
Script 02: STRING PPI Network Construction and Visualization
============================================================
Constructs a protein-protein interaction network for the 14-gene panel
using STRING v12.0 API and visualizes it (Figure 2 in manuscript).

Key parameters:
- Species: Homo sapiens (taxon ID: 9606)
- Combined score threshold for network visualization: 0.400 (medium confidence)
- Combined score threshold for gene panel construction: 0.700 (high confidence)
- Total edges retrieved: 52

Output: figure2_ppi_network.png

Software: Python 3.x, requests, networkx, matplotlib
Database: STRING v12.0 (Szklarczyk et al., Nucleic Acids Res., 2023)
"""

import requests
import json
import networkx as nx
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# ── GENE PANEL ────────────────────────────────────────────────────────────────
GENES = [
    "PER1", "PER2", "PER3", "CLOCK", "ARNTL",   # Core circadian regulators
    "CRY1", "CRY2",
    "TP53", "MYC", "CCND1", "CDKN1A",           # Cell cycle regulators
    "BRCA1", "BRCA2", "CHEK2"                    # DNA damage response
]

CIRCADIAN = ["PER1","PER2","PER3","CLOCK","ARNTL","CRY1","CRY2"]
ONCOGENIC = ["TP53","BRCA1","BRCA2","CHEK2","MYC","CCND1","CDKN1A"]

# ── STRING API QUERY ──────────────────────────────────────────────────────────
# NOTE: required_score=400 applied for network visualization
# Gene panel construction used 0.700 threshold for non-circadian gene selection
# (all non-circadian genes scored >=0.990 against TP53 — see manuscript Methods 2.1)

print("Fetching PPI data from STRING v12.0...")
url = "https://string-db.org/api/json/network"
params = {
    "identifiers":     "%0d".join(GENES),
    "species":         9606,
    "required_score":  400,   # 0.400 medium confidence threshold
    "caller_identity": "academic_research"
}
response = requests.get(url, params=params)
edges    = response.json()

# Save raw data
with open("data/string_network_data.json", "w") as f:
    json.dump(edges, f, indent=2)

print(f"  Total edges retrieved: {len(edges)}")

# ── BUILD GRAPH ───────────────────────────────────────────────────────────────
G = nx.Graph()
G.add_nodes_from(GENES)
for e in edges:
    a, b, s = e["preferredName_A"], e["preferredName_B"], e["score"]
    if a in GENES and b in GENES:
        G.add_edge(a, b, weight=s)

print(f"  Nodes: {G.number_of_nodes()}, Edges: {G.number_of_edges()}")
print(f"  PER2 degree: {G.degree('PER2')}")
print(f"  PER2-TP53 score: {G['PER2']['TP53']['weight']:.3f}")
print(f"  ARNTL-TP53 score: {G['ARNTL']['TP53']['weight']:.3f}")

# ── LAYOUT ────────────────────────────────────────────────────────────────────
pos = {
    "ARNTL": (-2.2,  0.8), "CLOCK": (-2.2, -0.8),
    "CRY1":  (-1.5,  1.8), "CRY2":  (-1.5, -1.8),
    "PER1":  (-0.5,  2.0), "PER3":  (-0.5, -2.0),
    "PER2":  ( 0.2,  0.0),
    "TP53":  ( 1.5,  0.0),
    "BRCA1": ( 2.5,  1.2), "BRCA2": ( 2.5, -1.2),
    "CHEK2": ( 3.2,  0.0),
    "MYC":   ( 2.0,  2.2), "CCND1": ( 2.0, -2.2),
    "CDKN1A":( 3.2,  1.8),
}

# Colors and sizes
CIRC_COLOR = "#1B3A6B"
ONCO_COLOR = "#7B1010"
PER2_COLOR = "#2E7D32"
BG_COLOR   = "#F8F9FA"

node_colors, node_sizes = [], []
for g in G.nodes():
    if g == "PER2":
        node_colors.append(PER2_COLOR); node_sizes.append(2800)
    elif g == "TP53":
        node_colors.append("#8B1010"); node_sizes.append(2400)
    elif g in CIRCADIAN:
        node_colors.append(CIRC_COLOR); node_sizes.append(1200 + G.degree(g)*80)
    else:
        node_colors.append(ONCO_COLOR); node_sizes.append(1200 + G.degree(g)*80)

edge_colors, edge_widths = [], []
for u, v, d in G.edges(data=True):
    s = d["weight"]
    if s >= 0.900:   edge_colors.append("#C0392B"); edge_widths.append(3.5)
    elif s >= 0.600: edge_colors.append("#7F8C8D"); edge_widths.append(1.8)
    else:            edge_colors.append("#BDC3C7"); edge_widths.append(0.8)

# ── FIGURE ────────────────────────────────────────────────────────────────────
fig, ax = plt.subplots(1, 1, figsize=(16, 12))
fig.patch.set_facecolor(BG_COLOR)
ax.set_facecolor(BG_COLOR)

# Module background ellipses
from matplotlib.patches import Ellipse
ax.add_patch(Ellipse((-1.5, 0), width=3.2, height=5.5,
                     facecolor=CIRC_COLOR, alpha=0.06, zorder=0))
ax.add_patch(Ellipse(( 2.5, 0), width=3.5, height=5.5,
                     facecolor=ONCO_COLOR, alpha=0.06, zorder=0))
ax.text(-2.0, 3.0, "CIRCADIAN\nMODULE", fontsize=11, color=CIRC_COLOR,
        fontweight="bold", alpha=0.5, ha="center", fontstyle="italic")
ax.text( 2.8, 3.0, "ONCOGENIC\nMODULE", fontsize=11, color=ONCO_COLOR,
        fontweight="bold", alpha=0.5, ha="center", fontstyle="italic")

# Draw network
nx.draw_networkx_edges(G, pos, ax=ax,
                       edge_color=edge_colors, width=edge_widths, alpha=0.75)
nx.draw_networkx_nodes(G, pos, ax=ax,
                       node_color=node_colors, node_size=node_sizes,
                       alpha=0.92, linewidths=2, edgecolors="white")

# Node labels
for gene, (x, y) in pos.items():
    fs = 12 if gene in ["PER2","TP53"] else 10
    fw = "bold" if gene in ["PER2","TP53"] else "semibold"
    ax.text(x, y, gene, fontsize=fs, fontweight=fw,
            color="white", ha="center", va="center", zorder=10)

# PER2 highlight ring
per2_x, per2_y = pos["PER2"]
ax.add_patch(plt.Circle((per2_x, per2_y), 0.42, color=PER2_COLOR,
                         fill=False, linewidth=2.5, linestyle="--",
                         alpha=0.7, zorder=5))

# Key edge score labels
for a, b, label in [("PER2","TP53","0.879"), ("ARNTL","TP53","0.446"),
                     ("ARNTL","PER2","0.997"), ("BRCA1","TP53","0.999")]:
    xa, ya = pos[a]; xb, yb = pos[b]
    ax.text((xa+xb)/2, (ya+yb)/2, label, fontsize=7.5, color="#444444",
            ha="center", va="center",
            bbox=dict(boxstyle="round,pad=0.2", facecolor="white",
                      edgecolor="#CCCCCC", alpha=0.85))

# Legend
legend_elements = [
    mpatches.Patch(facecolor=CIRC_COLOR, label="Core Circadian Regulators"),
    mpatches.Patch(facecolor=PER2_COLOR, label="PER2 (Hub Node, Degree=8)"),
    mpatches.Patch(facecolor="#8B1010",  label="TP53 (Central Oncogenic Hub)"),
    mpatches.Patch(facecolor=ONCO_COLOR, label="Cell Cycle / DNA Repair Genes"),
    plt.Line2D([0],[0], color="#C0392B", linewidth=3, label="High confidence (≥0.900)"),
    plt.Line2D([0],[0], color="#7F8C8D", linewidth=2, label="Medium confidence (0.600–0.899)"),
    plt.Line2D([0],[0], color="#BDC3C7", linewidth=1, label="Lower confidence (0.400–0.599)"),
]
ax.legend(handles=legend_elements, loc="lower left",
          framealpha=0.9, fontsize=9, frameon=True,
          edgecolor="#CCCCCC", fancybox=True)

ax.set_title("Integrated PPI Network: 14-Gene Circadian–Oncogenic Panel\n"
             "STRING v12.0 (combined score threshold: 0.400; n=52 interactions)",
             fontsize=13, fontweight="bold", pad=16)
ax.text(0.99, 0.01,
        "Node size reflects degree centrality. Edge width/color scaled to STRING combined confidence score.\n"
        "PER2 (Degree=8) positioned as cross-module hub between circadian and oncogenic regulatory networks.",
        transform=ax.transAxes, fontsize=8, color="#555555", ha="right", va="bottom",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="white", alpha=0.7, edgecolor="none"))

ax.set_xlim(-3.2, 4.2); ax.set_ylim(-3.2, 3.8); ax.axis("off")
plt.tight_layout()
plt.savefig("figures/figure2_ppi_network.png", dpi=300,
            bbox_inches="tight", facecolor=BG_COLOR)
print("\nFigure saved: figures/figure2_ppi_network.png")
print("Done!")
