# Protein half-life reference data

These lightweight tables support the external validation section in notebook 08. They contain derived gene-level measurements, not raw proteomics data.

## Mathieson et al. 2018

- File: `mathieson_2018_human_protein_half_lives.tsv.gz`
- Source: [Systematic analysis of protein turnover in primary cells](https://www.nature.com/articles/s41467-018-03106-1), Supplementary Data 2.
- Derivation: average available high-quality replicates within each human cell type, exclude mouse neurons, and report the median and range across the four human cell types.
- Rebuild script: `analysis/scripts/build_mathieson_2018_half_life_reference.py`

## Ly et al. 2018

- File: `ly_2018_mcf10a_basal_protein_half_lives.tsv.gz`
- Source: [Proteome-wide analysis of protein abundance and turnover remodelling during oncogenic transformation of human breast epithelial cells](https://pmc.ncbi.nlm.nih.gov/articles/PMC5989152/), Supplementary Table 4.
- Derivation: take the median of positive synthesis/degradation curve half-life fits per protein entry, then the median across protein entries mapped to the same gene symbol. Fit-quality values are retained for filtering in notebook 08.
- Rebuild script: `analysis/scripts/build_ly_2018_mcf10a_half_life_reference.py`

The committed tables allow the notebook to run without internet access on compute nodes. See each build script for the source supplement URL and command-line arguments.
