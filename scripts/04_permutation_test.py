"""
Script 04: Permutation Test for PER2 Degree Centrality
=======================================================
Validates the topological significance of PER2 using a permutation test.

Parameters:
- n_iterations: 10,000
- random seed: 42 (fixed for reproducibility)
- background pool: 2,732 human protein-coding genes from STRING v12.0
  (derived by querying 14 diverse seed genes with combined_score >= 0.400)
- null model: subgraph degree centrality from random 14-gene sets

Result: PER2 Degree=8, empirical p=0.0034 (p < 0.01)

Output: results/permutation_results.json

Software: Python 3.x, networkx, requests, numpy
Database: STRING v12.0, Ensembl v110
"""

import requests
import networkx as nx
import numpy as np
import random
import json
import time

# ── REPRODUCIBILITY ───────────────────────────────────────────────────────────
random.seed(42)
np.random.seed(42)

GENES = [
    "PER1", "PER2", "PER3", "CLOCK", "ARNTL",
    "CRY1", "CRY2",
    "TP53", "MYC", "CCND1", "CDKN1A",
    "BRCA1", "BRCA2", "CHEK2"
]

STRING_URL = "https://string-db.org/api/json/network"
SPECIES    = 9606
SCORE      = 400

# ── STEP 1: ORIGINAL NETWORK ──────────────────────────────────────────────────
print("Step 1: Building original network...")
r = requests.get(STRING_URL, params={
    "identifiers":     "%0d".join(GENES),
    "species":         SPECIES,
    "required_score":  SCORE,
    "caller_identity": "academic_research"
})
orig_edges = r.json()

G_orig = nx.Graph()
G_orig.add_nodes_from(GENES)
for e in orig_edges:
    a, b = e["preferredName_A"], e["preferredName_B"]
    if a in GENES and b in GENES:
        G_orig.add_edge(a, b, weight=e["score"])

per2_degree = G_orig.degree("PER2")
print(f"  PER2 degree: {per2_degree}")
print(f"  Total edges: {G_orig.number_of_edges()}")

# ── STEP 2: BACKGROUND INTERACTOME ───────────────────────────────────────────
# Build a large pool of human protein-coding genes from STRING
# by querying diverse seed genes with high connectivity
print("\nStep 2: Building background interactome from STRING v12.0...")

seed_genes = [
    "TP53","BRCA1","MYC","EGFR","KRAS","AKT1","RB1","CDK2",
    "ATM","RAD51","ESR1","ERBB2","PIK3CA","PTEN"
]

G_pool = nx.Graph()
for i, seed in enumerate(seed_genes):
    print(f"  Querying seed gene [{i+1}/{len(seed_genes)}]: {seed}")
    try:
        r_seed = requests.get(STRING_URL, params={
            "identifiers":     seed,
            "species":         SPECIES,
            "required_score":  SCORE,
            "limit":           500,
            "caller_identity": "academic_research"
        }, timeout=30)
        for e in r_seed.json():
            a, b, s = e["preferredName_A"], e["preferredName_B"], e["score"]
            G_pool.add_edge(a, b, weight=s)
        time.sleep(1.5)  # Respect rate limits
    except Exception as ex:
        print(f"  Warning: {ex}")

pool_nodes = [n for n in G_pool.nodes() if n not in GENES]
print(f"\n  Background pool size: {len(pool_nodes)} genes")
print(f"  (Original 14 genes excluded from pool)")

# ── STEP 3: PERMUTATION TEST ──────────────────────────────────────────────────
print(f"\nStep 3: Running permutation test (n=10,000, seed=42)...")
n_iter   = 10000
max_degs = []

for i in range(n_iter):
    if i % 2000 == 0:
        print(f"  Iteration {i}/{n_iter}...")

    # Sample 14 random genes from background pool
    if len(pool_nodes) >= 14:
        rand_genes = random.sample(pool_nodes, 14)
    else:
        rand_genes = random.choices(pool_nodes, k=14)

    # Get their subgraph and compute max degree
    subG = G_pool.subgraph(rand_genes)
    degs = [d for _, d in subG.degree()]
    max_degs.append(max(degs) if degs else 0)

max_degs = np.array(max_degs)

# Empirical p-value: proportion of random networks with any node degree >= PER2's
p_value = np.mean(max_degs >= per2_degree)

# ── RESULTS ───────────────────────────────────────────────────────────────────
print(f"\n{'='*50}")
print("PERMUTATION TEST RESULTS")
print(f"{'='*50}")
print(f"PER2 observed degree:    {per2_degree}")
print(f"Null median max degree:  {np.median(max_degs):.2f}")
print(f"Null mean max degree:    {np.mean(max_degs):.2f}")
print(f"Null SD:                 {np.std(max_degs):.2f}")
print(f"Empirical p-value:       {p_value:.4f}")
print(f"Iterations:              {n_iter}")
print(f"Random seed:             42")
print(f"Background pool size:    {len(pool_nodes)} genes")

if p_value < 0.001:   print(f"Significance:            p < 0.001 **")
elif p_value < 0.01:  print(f"Significance:            p < 0.01 *")
elif p_value < 0.05:  print(f"Significance:            p < 0.05")
else:                 print(f"Significance:            ns (p = {p_value:.4f})")

# Save results
results = {
    "per2_degree":      int(per2_degree),
    "n_iterations":     n_iter,
    "random_seed":      42,
    "background_pool":  len(pool_nodes),
    "null_median":      float(np.median(max_degs)),
    "null_mean":        float(np.mean(max_degs)),
    "null_sd":          float(np.std(max_degs)),
    "empirical_p":      float(p_value),
}
with open("results/permutation_results.json", "w") as f:
    json.dump(results, f, indent=2)

print("\nSaved: results/permutation_results.json")
print("Done!")
