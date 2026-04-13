#!/usr/bin/env python3
"""
pipeline.py — Metagenomic Community Diversity Pipeline
=======================================================
Steps
-----
1. Load OTU table, metadata, taxonomy
2. Alpha diversity: Shannon entropy and Simpson index
3. Rarefaction curves (sub-sampling without replacement)
4. Beta diversity: Bray-Curtis dissimilarity + PCoA
5. Phylum-level barplot
"""

import warnings; warnings.filterwarnings("ignore")
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.spatial.distance import cdist
from sklearn.decomposition import PCA

DATA    = Path("data")
RESULTS = Path("results"); RESULTS.mkdir(exist_ok=True)

# ── 1. Load data ───────────────────────────────────────────────────
otu   = pd.read_csv(DATA / "otu_table.csv",      index_col="sample_id")
meta  = pd.read_csv(DATA / "sample_metadata.csv").set_index("sample_id")
tax   = pd.read_csv(DATA / "otu_taxonomy.csv",   index_col=0)

# ── 2. Alpha diversity ─────────────────────────────────────────────
def shannon(row):
    """Shannon entropy H = -Σ p_i * log(p_i)"""
    counts = row[row > 0]
    p = counts / counts.sum()
    return -np.sum(p * np.log(p))

def simpson(row):
    """Simpson index D = 1 - Σ p_i^2"""
    counts = row[row > 0]
    p = counts / counts.sum()
    return 1 - np.sum(p**2)

alpha = pd.DataFrame({
    "shannon": otu.apply(shannon, axis=1),
    "simpson": otu.apply(simpson, axis=1),
    "richness": (otu > 0).sum(axis=1),
})
alpha = alpha.join(meta)
alpha.to_csv(RESULTS / "alpha_diversity.csv")

# Boxplot of alpha diversity
fig, axes = plt.subplots(1, 2, figsize=(9, 4))
env_order = ["gut", "soil", "ocean"]
palette   = {"gut": "#e07b54", "soil": "#7bb274", "ocean": "#5b9bd5"}
for ax, metric in zip(axes, ["shannon", "simpson"]):
    sns.boxplot(data=alpha, x="environment", y=metric,
                order=env_order, palette=palette, ax=ax, width=0.5)
    sns.stripplot(data=alpha, x="environment", y=metric,
                  order=env_order, palette=palette, ax=ax,
                  size=5, jitter=True, edgecolor="white", linewidth=0.5)
    ax.set_title(f"{metric.capitalize()} Diversity")
    ax.set_xlabel("")
plt.suptitle("Alpha Diversity by Environment", y=1.01)
plt.tight_layout()
plt.savefig(RESULTS / "alpha_diversity.png", dpi=150, bbox_inches="tight")
plt.close()
print("Saved alpha_diversity.png")

# ── 3. Rarefaction curves ──────────────────────────────────────────
def rarefy(counts: np.ndarray, depths: np.ndarray, n_iter: int = 5) -> np.ndarray:
    """
    Estimate expected species richness at each sequencing depth
    by sub-sampling the community without replacement.
    """
    total  = counts.sum()
    pool   = np.repeat(np.arange(len(counts)), counts)
    result = []
    for d in depths:
        if d > total:
            result.append(np.nan)
            continue
        rng = np.random.default_rng(0)
        richnesses = []
        for _ in range(n_iter):
            sample = rng.choice(pool, size=int(d), replace=False)
            richnesses.append(len(np.unique(sample)))
        result.append(np.mean(richnesses))
    return np.array(result)

fig, ax = plt.subplots(figsize=(8, 5))
depths = np.linspace(100, otu.sum(axis=1).min(), 20).astype(int)
env_colors = {"gut": "#e07b54", "soil": "#7bb274", "ocean": "#5b9bd5"}
for sid in otu.index:
    env  = meta.loc[sid, "environment"]
    rich = rarefy(otu.loc[sid].values, depths)
    ax.plot(depths, rich, color=env_colors[env], alpha=0.6, lw=1.2)

from matplotlib.lines import Line2D
legend_els = [Line2D([0],[0], color=c, lw=2, label=e)
              for e, c in env_colors.items()]
ax.legend(handles=legend_els)
ax.set_xlabel("Sequencing depth (reads)")
ax.set_ylabel("Observed richness (OTUs)")
ax.set_title("Rarefaction Curves")
plt.tight_layout()
plt.savefig(RESULTS / "rarefaction_curves.png", dpi=150)
plt.close()
print("Saved rarefaction_curves.png")

# ── 4. Beta diversity — Bray-Curtis + PCoA ─────────────────────────
def bray_curtis_matrix(df: pd.DataFrame) -> np.ndarray:
    """
    Bray-Curtis dissimilarity between all sample pairs.
    BC(i,j) = 1 - 2 * sum(min(x_ik, x_jk)) / (sum(x_i) + sum(x_j))
    """
    X   = df.values.astype(float)
    n   = X.shape[0]
    bc  = np.zeros((n, n))
    tot = X.sum(axis=1)
    for i in range(n):
        for j in range(i+1, n):
            shared = np.minimum(X[i], X[j]).sum()
            bc[i,j] = bc[j,i] = 1 - 2 * shared / (tot[i] + tot[j])
    return bc

print("Computing Bray-Curtis distances …")
bc_dist = bray_curtis_matrix(otu)
# Classical MDS (PCoA) via eigen-decomposition of centred distance matrix
n = bc_dist.shape[0]
H = np.eye(n) - np.ones((n,n)) / n
B = -0.5 * H @ (bc_dist**2) @ H
eigvals, eigvecs = np.linalg.eigh(B)
# Sort descending
order   = np.argsort(eigvals)[::-1]
eigvals = eigvals[order]
eigvecs = eigvecs[:, order]
# Keep positive eigenvalues
pos  = eigvals > 0
coords = eigvecs[:, pos] * np.sqrt(eigvals[pos])
var_ex = eigvals[pos] / eigvals[pos].sum() * 100

fig, ax = plt.subplots(figsize=(6, 5))
for env, grp in meta.groupby("environment"):
    idxs = [list(otu.index).index(s) for s in grp.index]
    ax.scatter(coords[idxs, 0], coords[idxs, 1],
               label=env, color=env_colors[env], s=80, edgecolors="white")
ax.set_xlabel(f"PCoA1 ({var_ex[0]:.1f} %)")
ax.set_ylabel(f"PCoA2 ({var_ex[1]:.1f} %)")
ax.set_title("Beta Diversity — Bray-Curtis PCoA")
ax.legend()
plt.tight_layout()
plt.savefig(RESULTS / "beta_diversity_pcoa.png", dpi=150)
plt.close()
print("Saved beta_diversity_pcoa.png")

# ── 5. Taxonomy barplot ────────────────────────────────────────────
# Aggregate OTU counts to phylum level
phylum_counts = otu.T.copy()
phylum_counts.index = tax["phylum"].values
phylum_agg = phylum_counts.groupby(phylum_counts.index).sum().T
phylum_rel  = phylum_agg.div(phylum_agg.sum(axis=1), axis=0) * 100

# Sort samples by environment
sample_order = sorted(phylum_rel.index, key=lambda s: meta.loc[s, "environment"])
phylum_rel   = phylum_rel.loc[sample_order]

fig, ax = plt.subplots(figsize=(12, 5))
phylum_rel.plot(kind="bar", stacked=True, ax=ax, colormap="tab20", width=0.85)
ax.set_ylabel("Relative abundance (%)")
ax.set_xlabel("Sample")
ax.set_title("Phylum-level Community Composition")
ax.legend(loc="upper right", bbox_to_anchor=(1.22, 1), fontsize=7)
plt.xticks(rotation=45, ha="right", fontsize=7)
plt.tight_layout()
plt.savefig(RESULTS / "taxonomy_barplot.png", dpi=150, bbox_inches="tight")
plt.close()
print("Saved taxonomy_barplot.png")

print("\n=== Pipeline complete ===")
print(alpha.groupby("environment")[["shannon","simpson"]].mean().round(3).to_string())
