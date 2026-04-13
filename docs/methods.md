# Methods — Metagenomic Community Diversity

## Biological Background

Metagenomics sequences all DNA in an environmental sample directly,
bypassing the need for culture.  OTUs (Operational Taxonomic Units)
cluster reads by 97 % 16S similarity and serve as proxies for species.

## Data Simulation

A Dirichlet-multinomial model generates realistic community profiles:
* Each environment has a distinct Dirichlet concentration vector over phyla.
* Within each phylum, read proportions are uniformly distributed.
* Sequencing depth follows N(50 000, 5 000).

## Alpha Diversity

| Index | Formula | Interpretation |
|-------|---------|----------------|
| Shannon (H') | -Σ p_i ln p_i | Both richness and evenness |
| Simpson (D) | 1 - Σ p_i² | Probability two random reads differ |
| Richness | Count of OTUs > 0 | Species richness |

## Rarefaction

Rarefaction sub-samples read pools to estimate expected richness at
lower depths, revealing whether sequencing depth is sufficient.

## Beta Diversity

**Bray-Curtis dissimilarity** quantifies compositional differences between
samples.  Principal Coordinates Analysis (PCoA / classical MDS) ordinate
samples in 2D while preserving these distances.

## References

* Whittaker (1972). Evolution and measurement of species diversity.
* Lozupone & Knight (2005). UniFrac. *Appl. Env. Microbiol.*
* Bray & Curtis (1957). Ecological Monographs.
