#!/usr/bin/env python3
"""
generate_data.py — Synthetic metagenomics OTU table
====================================================
Simulates taxonomic read counts for 20 samples from 3 environments.
Each environment has a distinct community profile (Dirichlet-based),
mimicking real ecological variation.
"""

import numpy as np
import pandas as pd

SEED        = 7
N_OTU       = 200          # number of operational taxonomic units
N_SAMPLES   = 20
ENVS        = ["gut", "soil", "ocean"]
SAMPLES_PER = N_SAMPLES // len(ENVS)   # ~6-7 per env
READ_DEPTH  = 50_000       # average sequencing depth

rng = np.random.default_rng(SEED)

# --- Define environment-specific Dirichlet concentration vectors
# Higher concentration on certain phyla per environment
phyla = ["Firmicutes","Bacteroidetes","Proteobacteria","Actinobacteria",
         "Verrucomicrobia","Planctomycetes","Chloroflexi","Cyanobacteria",
         "Fusobacteria","Spirochaetes","Tenericutes","Deinococcus-Thermus"]
n_phyla = len(phyla)

# OTU → phylum assignment
otus_per_phylum = N_OTU // n_phyla
otu_phylum = []
for p in phyla:
    otu_phylum.extend([p] * otus_per_phylum)
otu_phylum += [phyla[0]] * (N_OTU - len(otu_phylum))  # pad
otu_ids = [f"OTU_{i:04d}" for i in range(N_OTU)]

# Environment-specific phylum abundances (Dirichlet alpha vectors)
env_profiles = {
    "gut":   np.array([50,40,20,15,5,1,1,1,2,1,3,1], dtype=float),
    "soil":  np.array([10,5,30,25,2,15,8,2,1,1,1,3], dtype=float),
    "ocean": np.array([2,2,35,10,1,5,5,30,1,1,1,5],  dtype=float),
}

rows = []
sample_meta = []
for env, alpha_vec in env_profiles.items():
    n = SAMPLES_PER + (1 if env == ENVS[-1] and N_SAMPLES % 3 else 0)
    for s in range(n):
        # Sample phylum-level proportions from Dirichlet
        phylum_props = rng.dirichlet(alpha_vec)
        # Distribute proportion to OTUs within each phylum
        otu_props = np.zeros(N_OTU)
        for pi, p in enumerate(phyla):
            idxs = [i for i, ph in enumerate(otu_phylum) if ph == p]
            sub  = rng.dirichlet(np.ones(len(idxs)))
            otu_props[idxs] = phylum_props[pi] * sub
        # Sample read depth
        depth = int(rng.normal(READ_DEPTH, READ_DEPTH * 0.1))
        counts = rng.multinomial(depth, otu_props / otu_props.sum())
        rows.append(counts)
        sample_meta.append({"sample_id": f"{env}_{s+1:02d}", "environment": env})

meta_df = pd.DataFrame(sample_meta)
otu_df  = pd.DataFrame(rows, columns=otu_ids, index=meta_df["sample_id"])
otu_df.index.name = "sample_id"

otu_df.to_csv("data/otu_table.csv")
meta_df.to_csv("data/sample_metadata.csv", index=False)
pd.Series(otu_phylum, index=otu_ids, name="phylum").to_csv("data/otu_taxonomy.csv", header=True)
print(f"Saved OTU table ({otu_df.shape}), metadata, taxonomy.")
