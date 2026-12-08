# Incretin dysesthesia: analysis code and saved outputs

Code, protocols and saved outputs for two related studies:

1. **Dysesthesia with semaglutide rises with dose and weight loss: randomized trial and pharmacovigilance evidence** (clinical paper). ClinicalTrials.gov posted results, FAERS 2018Q1–2026Q3, Canada Vigilance and JADER.
2. **Incretin and amylin receptors along the pain pathway: *GLP1R* is undetectable in human nociceptors** (receptor paper). Public single-cell and single-nucleus RNA-sequencing data of human, macaque, mouse and guinea pig sensory tissue.

Both come from one protocol, time-stamped on 2026-11-25 before any main analysis was run.

## Layout

| Folder | Contents |
|---|---|
| `protocol/` | `PROTOCOL.md` (clinical hypotheses H1–H8 and addenda), `PROTOCOL_ATLAS.md` (receptor atlas), and dated deviation logs `DEVIATIONS.md`, `DEVIATIONS_ATLAS.md` |
| `kaggle/` | One folder per Kaggle notebook: the code and `kernel-metadata.json` (inputs and dependencies between notebooks) |
| `results/` | Saved outputs of each notebook (CSV tables, logs). Every number in both papers is read from these files |
| `manuscript_tools/` | Script that builds the supplemental results tables from `results/` |
| `tools/chain.sh` | Pushes notebooks to Kaggle in order and waits for each |
| `atlas_null_genes.txt` | The 50 off-target genes that set the detection threshold in the receptor paper |

## Notebooks

**Clinical paper (`npd-*`)**

| Notebook | Purpose |
|---|---|
| npd-00-novelty | Literature counts (Europe PMC) |
| npd-01-incretin | Smoke test seen before the protocol was frozen |
| npd-03-arms | Arm-level dataset from ClinicalTrials.gov posted results |
| npd-04-faers | FAERS deduplication, ROR, tirzepatide vs semaglutide (H4), time to onset, dose gradient |
| npd-06-model | Arm-level binomial GLMM (H1–H3) |
| npd-08-faers-sens | FAERS sensitivity analyses |
| npd-10-discover, npd-12-discover2 | File structure checks for Canada Vigilance and JADER; yearly notoriety test (H8) |
| npd-11-replication | JADER (H6) and Canada Vigilance (H7) replication |
| npd-13-dosecontrast | Within-trial randomized dose contrasts and NNH (B1) |
| npd-14-dechal | Dechallenge and rechallenge (B2) |
| npd-21-robust | Robustness of H1 and B1 |
| npd-15-figdata, npd-17-figures-v2 | Figure data export and plotting |

**Receptor paper (`atl-*` and the detectability notebooks)**

| Notebook | Purpose |
|---|---|
| npd-05-drg, npd-07-drg | First-stage human DRG analysis (H5) |
| npd-18-detect, npd-19-thin | Detectability: off-target genes, low-abundance GPCRs, islet nuclei thinned to DRG depth |
| atl-00-smoke | Structure check of each dataset (no receptor values printed) |
| atl-01 … atl-04, atl-06, atl-07, atl-09, atl-10 | Extraction of receptor and control genes per dataset (trigeminal ganglion, spinal cord, skin, species, controls, mouse hindbrain, deep re-clustering) |
| atl-05-stats | The prespecified decision rule applied to every panel |
| atl-08-robust | Robustness criteria and the maximum hidden *GLP1R* fraction |
| atl-11-figdata, atl-12-figures | Figure data export and plotting |
| `atlas_src/` | Shared code block and the build script that assembles the atl-0x notebooks |

npd-02, npd-09, npd-16 and npd-20 are an earlier exploratory test and earlier figure versions. They are kept for completeness.

## Running

Every notebook runs on Kaggle. Its inputs (Kaggle datasets and the outputs of earlier notebooks) are listed in its `kernel-metadata.json`. Notebooks that download public data (ClinicalTrials.gov API, FAERS quarterly files, Canada Vigilance, JADER, GEO) need internet access. Plotting notebooks run offline. To push a notebook to your own Kaggle account, change the `id` in its `kernel-metadata.json`.

## Data sources

All input data are public: ClinicalTrials.gov, the FDA Adverse Event Reporting System (FAERS), the Canada Vigilance adverse reaction database, the Japanese Adverse Drug Event Report database (JADER, published by the Pharmaceuticals and Medical Devices Agency), and Gene Expression Omnibus series cited in the papers. This repository contains only derived, aggregated outputs and gene panels from public datasets. It contains no raw report files.

## License

Code: MIT License (`LICENSE`). Saved outputs in `results/`: CC BY 4.0.
