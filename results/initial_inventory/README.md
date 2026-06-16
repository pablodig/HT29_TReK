# Initial Inventory Summary

This folder contains the first directory and FASTQ inventory for the HT29 TReK dataset.

## Top-Level Paths

- Processed data: `/groups/ac2248_gp/shares/HT29_TReK`
- FASTQs: `/groups/ac2248_gp/shares/HT29_TReK_fastq`

## Processed Data

The processed-data inventory shows a `GEO_upload` folder with two large expression matrices:

- `HT29_1d_UMI_counts_matrix.txt`
- `HT29_4d_UMI_counts_matrix.txt`

No Cell Ranger `libraries.csv`, feature reference CSV, or sample-to-target design map is visible in the processed-data inventory.

## FASTQ Data

- Total FASTQs: 288
- Total inferred samples: 32
- FASTQs per sample: 9
- Lanes: `002`, `003`, `004`
- Reads: `I1`, `R1`, `R2`

Samples are organized by timepoint:

- `1d`: `AJ066A`, `AJ066B`, `AJ066C`, `AJ066D`, `AJ066E`, `AJ066F`, `AJ066FA`, `AJ066FB`, `AJ066FC`, `AJ066FD`, `AJ066FE`, `AJ066FF`, `AJ066FG`, `AJ066FH`, `AJ066G`, `AJ066H`
- `4d`: `AJ065A`, `AJ065B`, `AJ065C`, `AJ065D`, `AJ065E`, `AJ065F`, `AJ065FA`, `AJ065FB`, `AJ065FC`, `AJ065FD`, `AJ065FE`, `AJ065FF`, `AJ065FG`, `AJ065FH`, `AJ065G`, `AJ065H`

The Cell Ranger manifest in `../../config/samples.tsv` was updated from this inventory.
