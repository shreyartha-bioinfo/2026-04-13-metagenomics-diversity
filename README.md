            # Metagenomic Community Diversity Analysis

            **Date:** 2026-04-13
            **Tags:** `metagenomics` `ecology` `diversity` `microbiome`
            **Repo:** `2026-04-13-metagenomics-diversity`

            ---

            ## Problem Statement

            Shotgun metagenomics enables culture-independent characterisation of microbial
communities. This pipeline simulates taxonomic read counts for 20 samples across
three environments (gut, soil, ocean), then calculates Shannon and Simpson
alpha-diversity indices, constructs rarefaction curves to assess sequencing
depth adequacy, performs Bray-Curtis-based PCoA for beta-diversity, and plots
stacked barplots of phylum-level community composition.

            ---

            ## Project Structure

            ```
            2026-04-13-metagenomics-diversity/
            ├── data/
            │   └── generate_data.py   # Creates all synthetic input datasets
            ├── analysis/
            │   └── pipeline.py        # End-to-end analysis pipeline
            ├── results/               # Output files and figures (git-tracked)
            ├── docs/
            │   └── methods.md         # Detailed methods and biological context
            ├── requirements.txt
            └── README.md
            ```

            ---

            ## Quick Start

            ```bash
            # 1. Install dependencies
            pip install -r requirements.txt

            # 2. Generate synthetic input data
            python3 data/generate_data.py

            # 3. Run the full analysis pipeline
            python3 analysis/pipeline.py

            # 4. Inspect outputs
            ls results/
            ```

            ---

            ## Methods Summary

            See [`docs/methods.md`](docs/methods.md) for a full description of the
            biological background, data model, statistical methods, and interpretation
            guide.

            ---

            ## Results Overview

            After running the pipeline you will find the following in `results/`:

            | File | Description |
|------|-------------|
| `results/otu_table.csv` | Simulated OTU count table |
| `results/alpha_diversity.csv` | Per-sample Shannon & Simpson indices |
| `results/beta_diversity_pcoa.png` | PCoA of Bray-Curtis distances |
| `results/rarefaction_curves.png` | Rarefaction curves per sample |
| `results/taxonomy_barplot.png` | Phylum-level stacked barplot |


            ---

            ## Dependencies

            | Package | Purpose |
            |---------|---------|
            | `numpy` | Numerical arrays and linear algebra |
| `pandas` | Tabular data handling |
| `matplotlib` | Base plotting library |
| `seaborn` | Statistical visualisation |
| `scipy` | Statistical tests and signal processing |
| `scikit-learn` | Machine learning algorithms |

            ---

            *Pipeline generated automatically by the Daily Bioinformatics Pipeline Generator.*
