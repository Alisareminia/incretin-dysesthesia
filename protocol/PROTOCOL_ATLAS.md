# Incretin and amylin receptors along the human pain axis (pre-registration)

**Frozen 2026-12-06, before any receptor result in the new tissues or species was computed.**

Already seen at freezing (from the semaglutide dysesthesia study and its short communication):

- GLP1R, GIPR and GCGR detection in human DRG nociceptors (GSE168243, GSE201586, GSE310000, GSE249746);
- human islet controls (GSE202491).

No receptor data had been looked at for any of the following: the trigeminal ganglion, spinal cord, skin, the mouse/macaque/guinea-pig DRG, or the mouse nodose ganglion. Changes after this date go in `DEVIATIONS_ATLAS.md` and are labelled exploratory.

## 1. Question

Incretin and amylin drugs (semaglutide, tirzepatide, retatrutide, cagrilintide/semaglutide, amycretin) cause dose-related dysesthesia. Where along the human pain pathway are their receptors? The pathway runs: sensory ganglia → spinal cord → skin.

And does the answer differ between humans and the animals used to study them?

## 2. Receptors (targets)

| Drug class | Receptor gene(s) |
|---|---|
| GLP-1 | GLP1R |
| GIP | GIPR |
| Glucagon | GCGR |
| Amylin | CALCR plus RAMP1, RAMP2, RAMP3. An amylin receptor needs CALCR and a RAMP in the same cell, so co-detection is reported. |

## 3. Data (all public; processing on Kaggle)

| Tissue | Dataset | Use |
|---|---|---|
| Human DRG | GSE168243, GSE201586, GSE310000, GSE249746 (single-soma) | primary (already characterised for GLP1R/GIPR/GCGR) |
| Human trigeminal ganglion | GSE197289 (human) | primary, new |
| Human spinal cord | GSE190442 (dorsal-horn neurons from authors' labels) | primary, new |
| Human skin | GSE130973 | primary, new (keratinocytes, fibroblasts, endothelium, immune, others) |
| Mouse, macaque, guinea-pig DRG | GSE201653, GSE201585, GSE201546 (same lab and pipeline as human GSE201586) | species comparison |
| Mouse trigeminal ganglion | GSE197289 (mouse) | species comparison |
| Mouse nodose/jugular ganglion | GSE124312 | neuronal positive control (Glp1r+ vagal neurons) |
| Human islets | GSE202491 | non-neuronal positive control (done) |

## 4. Primary measure and decision rule (fixed now)

- **Unit.** Cell or nucleus. Detection means at least one UMI (read for single-soma data).
- **Depth-adjusted detection.** For each gene and compartment, a logistic model of detection on log total counts per cell; the adjusted detection rate is evaluated at the compartment's median depth.
- **Background null.** A panel of about 50 tissue-restricted genes from organs other than the one analysed (liver, lung, heart, skeletal muscle, pancreas, thyroid, pituitary, kidney, stomach, blood), fixed in `atlas_null_genes.txt` before analysis. Genes expressed in the analysed tissue are removed using the tissue's own data.
- **"Expressed above background".** In a compartment, a receptor is called expressed if its depth-adjusted detection exceeds the 95th percentile of the null panel AND it is detected in ≥10 cells.
- **"Enriched in nociceptors".** Requires the depth-adjusted nociceptor/other-neuron odds ratio to exceed the 95th percentile of the null-panel odds ratios.
- **Sensitivity references.** Known low-abundance GPCRs of each tissue are reported alongside, as in the short communication.

## 5. Hypotheses (written so they can fail)

- **A1 — human sensory ganglia.** GLP1R is not expressed above background in nociceptors of the human DRG (4 datasets) or the human trigeminal ganglion.
  - Fails if any human ganglion dataset calls GLP1R expressed in nociceptors.
- **A2 — neuronal positive control.** The same rule calls Glp1r expressed in a subset of mouse nodose/jugular sensory neurons.
  - Fails if it does not; that would mean the rule cannot detect neuronal Glp1r.
- **A3 — species.** Descriptive and two-sided: does Glp1r/GLP1R detection in DRG nociceptors differ between human, macaque, mouse and guinea pig in the same-pipeline series? Reported with depth-adjusted rates and the background rule.
- **A4 — GIPR and GCGR.** Each is tested against the A1 rule and the enrichment rule in human ganglia. No direction is predicted.
- **A5 — amylin receptors.** CALCR detection and CALCR+RAMP co-detection in human ganglia, spinal cord and skin. Descriptive, against the background rule.
- **A6 — skin and spinal cord.** For each receptor, the cell types in which it is expressed above background. Descriptive.

Multiplicity: A1 and A2 are confirmatory (α 0.05 each, as the rule is threshold-based, no p-value). A3–A6 are descriptive and labelled as such.

## 6. Reporting

- Every number comes from saved CSV outputs.
- Figures are made in a figures-only notebook.
- Negative results (including A2 failing) are reported.
