# 🧬 Melanoma Network Analysis Project

## 📌 Overview

This project analyzes RNA-seq data from melanoma patients treated with immunotherapy to identify:

- Differentially expressed genes
- Core interaction networks
- Biological pathways (GO, KEGG, Reactome)
- Potential drug targets

The pipeline integrates:

- RNA-seq expression data
- STRING protein-protein interaction network
- Network topology metrics (degree, betweenness)
- Enrichment analysis
- Drug–gene interaction databases

---

## ⚠️ Important: Data Not Included

This repository **does NOT include raw datasets** because they are large.

👉 Instead, this README explains exactly:

- What to download  
- Where to place it  
- How to run everything  

---

## 📁 Project Structure

```text
melanoma_project/
│
├── src/                 # All scripts
├── data/
│   ├── raw/             # ⬅️ YOU MUST PUT FILES HERE
│   └── processed/       # Generated automatically
│
├── README.md
└── requirements.txt

Required Data (Manual Download)

1. RNA-seq Dataset (GEO)

Dataset used:

Barrón-Gallardo et al. 2022
PMID: 34981997
GEO: https://www.ncbi.nlm.nih.gov/geo/

👉 Download:

Expression / count files
Sample metadata

👉 Place in:

data/raw/

Required Data (Manual Download)
1. RNA-seq Dataset (GEO)

Dataset used:

Barrón-Gallardo et al. 2022
PMID: 34981997
GEO: https://www.ncbi.nlm.nih.gov/geo/

👉 Download:

Expression / count files
Sample metadata

👉 Place in:

data/raw/

2. GTF Annotation (Gene Mapping)

Download from Ensembl:

👉 https://www.ensembl.org

File:

Homo_sapiens.GRCh38.115.gtf

👉 Place in:

data/raw/Homo_sapiens.GRCh38.115.gtf


3. STRING Protein Interaction Network

Download from:

👉 https://string-db.org

→ Downloads → Protein links

File:

9606.protein.links.v12.0.txt.gz

👉 Place in:

data/raw/9606.protein.links.v12.0.txt.gz


Generated Files (Automatic)
Protein → Gene mapping
py src/generate_protein_to_gene.py

Output:

data/raw/protein_to_gene.csv

Installation

Create environment:

python -m venv venv

Activate:

venv\Scripts\activate

Install dependencies:

pip install pandas numpy matplotlib networkx scipy scikit-learn statsmodels gseapy requests


Pipeline Execution

Run scripts in order:

Step 1 — Data preprocessing
py src/step1_*.py

Outputs:

counts_matrix.csv
tpm_matrix.csv
metadata.csv
filtered_tpm_matrix.csv


Step 2 — Network construction
py src/step2_network.py

Outputs:

step2_pruned_edges.csv
step2_node_metrics.csv
step2_graph.graphml

Step 3 — Differential expression
py src/step3_differential_expression.py

Outputs:

differential expression table
volcano plot
PCA plot

Step 4 — Node scoring
py src/step4_score_nodes.py

Step 5 — Ranking genes
py src/step5_rank_top_nodes.py
Step 6 — Core network
py src/step6_core_network.py

Step 7 — Enrichment analysis
py src/step7_enrichment.py

Step 8 — Drug–gene interactions
py src/step8_drug_targets.py

Final — Visualizations & exports
py src/graficos.py

Outputs:

data/processed/
├── figures/      # All plots for report
├── cytoscape/    # Network visualization files
└── neo4j/        # Graph database import files