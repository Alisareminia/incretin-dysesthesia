# Deviations and clarifications for PROTOCOL_ATLAS.md (frozen 2026-12-06)

1. **2026-12-06, before any receptor value was computed: neuronal positive control replaced.**
   - **Old:** GSE124312 (mouse vagal atlas).
   - **Why replaced:** its public expression table lacks Glp1r (filtered gene list) and holds normalized, non-integer values. Found in the atl-00 structure smoke test.
   - **New:** GSE185173, a mouse nodose ganglion scRNA-seq set with raw integer counts and Glp1r in the gene list: 28,692 genes × 5,507 cells, with Kupari NG/JG cell-type labels (predicted.id).
   - Only gene presence and count format were checked; no Glp1r values were looked at.
2. **2026-12-06, clarifications from atl-00 (structure only).**
   - **GSE197289 trigeminal ganglion:** authors' labels used for compartments.
     - Neurons: class == "neuron".
     - Nociceptors: cellID in PEP, NP, SST.
     - TRPM8 cold neurons are reported separately; NF and cLTMR count as other neurons.
     - The RDS count files need a different reader (fix in atl-01).
   - **GSE190442 spinal cord:** dorsal-horn neurons are subtypes beginning "Ex-Dorsal" or "Inh-Dorsal"; other neurons are reported separately.
   - **GSE130973 skin:** no cell labels in the open files. Cell types are assigned by canonical markers per Leiden cluster: keratinocytes KRT14/KRT10, fibroblasts COL1A1/DCN, endothelium PECAM1/VWF, immune PTPRC, melanocytes PMEL/MLANA, smooth muscle/pericytes ACTA2/RGS5.
3. **2026-12-06, before any receptor value was computed: further labelling and sample rules.**
   - Mouse trigeminal ganglion: only untreated animals (model Naive or Control) are used. The other samples are migraine-model or PBS-injected animals.
   - Mouse nodose (GSE185173):
     - vagal sensory neurons = predicted.id NG1–NG18 or JG1–JG6;
     - A2 is tested per neuronal cluster (≥10 cells) and in all vagal neurons.
   - Human islets (GSE202491): adult endocrine cells only (alpha, beta, delta, gamma); stem-cell-derived cells are excluded.
   - Datasets processed with the npd-07 marker rule use case-insensitive gene matching for non-human species, plus mouse aliases (Ins1/Ins2, Gh, Pga5, Cela3a/b).
4. **2026-12-06, before any receptor value was computed: implementation details of the rule (atl-05-stats).**
   - Logistic model: GLM binomial, detection ~ log(total counts), fitted within each group. Groups with 0 or all-detected cells take the raw rate.
   - "Null genes expressed in the analysed tissue" are those detected in >10% of cells in any compartment of that dataset; they are dropped from that dataset's null.
   - The rule is also applied per subtype or cluster with ≥50 cells. This is exploratory, except for the per-cluster A2 test in mouse nodose.
   - Enrichment: GLM with log depth and a nociceptor indicator among neurons. The null OR distribution needs ≥5 null genes with ≥5 detections.
5. **2026-12-06, after the first atl-05 run (post hoc; recorded before any re-analysis).**
   - **A2 failed as specified.** Glp1r has 0 counts in all 5,507 cells of GSE185173, although vagal markers are abundant (Trpv1 1,606 cells; Cckar 1,313; Npy2r 1,210).
     - Mouse Glp1r is also ~0 in mouse DRG (2 cells) and mouse TG (2 cells), and was absent from the GSE124312 gene list.
     - This points to a technical failure to capture mouse Glp1r in these droplet datasets, not a biological absence.
     - Planned diagnosis: a mouse tissue where Glp1r-expressing neurons are well documented (dorsal vagal complex or hypothalamus snRNA-seq). The species comparison for GLP1R will not be interpreted until resolved.
     - The human non-neuronal positive control passed: GLP1R called in islet beta cells, 8.36% vs background threshold 2.98%.
   - **Guinea pig "nociceptor" cluster (GSE201546)** has median depth 37,341 vs ~1,900 elsewhere, likely doublets/debris. Guinea pig labels are to be re-checked (doublet removal, per-cluster depth filter) before use.
   - **Enrichment OR is unstable for sparse null genes:** null 95th percentiles reached ~1e9. It will be replaced by Firth-penalized logistic regression; the decision rule is otherwise unchanged.
6. **2026-12-06, post hoc (before re-analysis).**
   - Species series QC, applied identically to human, mouse, macaque and guinea pig: Scrublet doublet removal per sample, then removal of clusters with median depth >5× the dataset median.
   - Mouse positive controls added: hindbrain snRNA-seq incl. area postrema/NTS (GSE168737) and islet multiome GEX (GSE313095, ZT2 sample). The rule is applied per Leiden cluster.
   - New output: per-sample (donor/library) nociceptor detection of each target against that sample's own null threshold, to check consistency (e.g. GCGR).
7. **2026-12-06, after the second atl-05 run (post hoc; error in deviation 6).**
   - **The >5× median-depth cluster filter was wrong for snRNA-seq ganglia.** Neuronal nuclei carry ~10–20× the UMI of glial nuclei, so the filter removed real neuron clusters, not doublets:
     - mouse DRG: 6 clusters, all with SCN10A in 0.94–1.00 of nuclei;
     - macaque DRG: 4 clusters, incl. all nociceptor clusters (SCN10A 0.95–0.97), leaving no macaque nociceptor compartment;
     - guinea pig DRG: 2 clusters (SCN10A 0.98).
   - The same error affects the reading in deviation 5 that the guinea pig 37,341-UMI cluster was doublets.
   - The human GSE201586 series was not affected (no cluster removed).
   - Species (A3) results from this run are void. Proposed fix: keep Scrublet; drop the depth filter, or apply it only against the median of the cluster's own compartment (neuronal vs non-neuronal). Fix applied (filter relative to the cluster class median, neuronal vs non-neuronal); re-run approved by the user and launched 2026-12-06.
   - Unaffected by this error: mouse hindbrain and islet controls (no depth filter); all human ganglion, spinal cord and skin calls.
8. **2026-12-07, outcome of the item-7 re-run (atl-03-species v3).**
   - The class-relative filter (5× the neuronal or non-neuronal median) restored most neuron clusters. Nociceptors: mouse 10,944 (was 7,160); macaque 2,821 (was 0); guinea pig 2,244 (unchanged); human 4,228 (unchanged).
   - Clusters still removed:
     - mouse cl17 (30,712 UMI; SCN10A 0.73, MPZ 0.37);
     - macaque cl22 (37,586 UMI; SCN10A 0.95) and cl31 (12,255 UMI; SCN10A 0.35), both labelled non-neuronal by the marker rule and so judged against the glial median;
     - guinea pig cl17 (23,032 UMI; SCN10A 0.98) and cl19 (45,345 UMI; SCN10A 0.98).
   - Several removed clusters are probably real nociceptors, so the A3 species comparison is reported as conditional on this filter. A sensitivity run without the depth filter (Scrublet only) is proposed.
9. **2026-12-07, sensitivity run (approved by the user).** atl-07-species-nofilt repeats the mouse, macaque and guinea pig DRG with Scrublet only and no depth-based cluster filter. Result: GLP1R not called in any nociceptor compartment or restored cluster in any species; conclusion unchanged. Datasets are labelled "no depth filter"; atl-05 reads them alongside the primary (filtered) results. Cluster-level calls cover clusters that the marker rule labels non-neuronal despite high SCN10A (macaque cl22).
10. **2026-12-07, robustness addendum (post hoc, requested by the user; written before any of these analyses was run).**
    - **Positive calls tested.** Every compartment-level target call (GLP1R, GIPR, GCGR, CALCR) outside the control datasets in atl-05 v4.
      - Examples: GIPR in spinal dorsal-horn neurons; GCGR in human DRG nociceptors (GSE168243, GSE310000) and macaque nociceptors; GCGR in DRG non-neuronal cells.
    - A positive call is **robust** only if all six criteria hold; otherwise each failed criterion is reported.
      - (a) Still called when detection is defined as ≥2 UMI (null re-computed the same way).
      - (b) Exceeds the null 99th percentile.
      - (c) Exceeds the null 95th percentile with each null organ group left out in turn (all organ groups).
      - (d) Above the sample's own null threshold in ≥50% of samples with ≥30 cells.
      - (e) Not explained by ambient RNA:
        - observed detecting cells exceed the ambient-expected number, where contamination comes from markers exclusive to other compartments (worst-case = maximum marker estimate);
        - for datasets with raw droplet matrices, the soup profile comes from empty droplets (10–100 UMI).
      - (f) For clustering-defined compartments, called at Leiden resolutions 0.5, 1.0 and 2.0.
    - **Negative calls.** For GLP1R in every ganglion compartment, the maximum hidden fraction is reported:
      - formula: the upper 95% Clopper–Pearson bound of detection ÷ the per-cell capture probability of GLP1R-expressing cells at the same depth;
      - capture probability from islet beta cells (human GSE202491; mouse GSE313095) binomially thinned to that depth.
      - Also reported: whether GLP1R stays uncalled under a lenient rule (null 90th percentile, ≥5 cells).
    - **GCGR/GIPR biology (descriptive).**
      - Neuronal re-clustering of the Jung human and macaque DRG and GSE168243/GSE310000, with subtype marker genes.
      - Target detection per neuronal subtype against the null.
      - Cross-species correspondence of subtypes by correlation of pseudobulk marker expression.
    - **Kernels.** atl-08-robust (panel-based a–e, maximum hidden fraction); atl-09-deep-human and atl-10-deep-macaque (empty-droplet ambient, resolutions, neuronal subtypes). The deep kernels use Scrublet and no depth filter (deviation 9 showed no effect).
11. **2026-12-07, result note (deep robustness, macaque).** The macaque GCGR nociceptor call (passing criteria a–e in atl-08) is library-specific:
    - present in 4 of 9 libraries (12–17% of neurons);
    - absent from others of the same donor and neuron class.
    It is reported as not robust. GLP1R stays uncalled at all three clustering resolutions.
12. **2026-12-07, result note (deep robustness, human).**
    - In GSE201586 (the only human dataset with raw droplets), nociceptor GCGR and GIPR do not exceed their ambient expectation from empty droplets (0.90 and 0.37).
    - Human ganglion GCGR/GIPR calls are reported as not robust.
    - Under the empty-droplet model, 54% of null genes exceed ambient, so the null-panel threshold remains the primary rule.
13. **2026-12-08, exploratory addition after external review (spatial data and harmonized atlas).**
    - The Tavares-Ferreira human DRG spatial data have raw reads in controlled access (dbGaP phs001158). The authors' public portal (sensoryomics.shinyapps.io/RNA-Data, dataset "Spatial Transcriptomics (DRG)") lists mean expression of 21,805 genes in 12 neuronal subtypes of near-single-neuron barcodes. Its gene search states that low-expressed genes are not available.
    - Read on 2026-12-08: GLP1R is not among the 21,805 genes. INS and MYH6 are also absent. GIPR (0 to 0.007), CALCR (0 to 0.004) and GCGR (0.023 to 0.154) are listed; for comparison OPRD1 is 0 to 0.142, CNR1 0.023 to 0.491, SCN10A 0.067 to 1.197 and ALB 0 to 0.009. Units are those of the portal (per-subtype means), not detection fractions, so these values are descriptive and not on the scale of the atlas rule.
    - Correction: the harmonized cross-species atlas (Bhuiyan 2024) was described as viewer-only. It is in fact released as Seurat objects (Dropbox, DRG neurons 3.78 GB; GEO GSE255436). It was not analyzed; whether to analyze it is a separate decision, to be logged before any run.
14. **2026-12-08, exploratory addition after external review (harmonized DRG neuron atlas; logged before any run).**
    - **Data.** Bhuiyan 2024 harmonized DRG neuron atlas, DRG_neurons_release.Rds (authors' Dropbox release, 3.78 GB). Neurons only; the non-neuronal and TG objects are not used.
    - **Extraction (atl-13-harmonized).** Counts of the frozen panel (targets, null genes, sensitivity receptors, markers), per-cell total counts, and all author metadata (species, study, sample, harmonized cell type).
    - **Compartments, fixed before the labels are seen.** Nociceptor = peptidergic (Calca+ types) and non-peptidergic (Mrgprd, Mrgpra3/Mrgprb4, Sst) types, as in atl-01. Trpm8 types = "TRPM8 neuron". Injured (Atf3) types are excluded. All other neuronal types = "other neuron". Any label that does not fit is listed and assigned "other neuron" before the rule is run.
    - **Rule.** Unchanged atl-05 rule: depth-adjusted detection against the 95th percentile of the null panel, at least 10 detecting cells, and the Firth-penalized nociceptor-versus-other-neuron enrichment. Applied per species and, in human, per contributing study. Primary readout: GLP1R in human nociceptors. GIPR, GCGR and CALCR are secondary.
    - **Independence.** Human studies in the atlas that were already analyzed in the paper (overlapping GEO series) are flagged. Only the studies not analyzed before count as independent replication.
    - **No positive control.** The atlas has no islet cells, so detectability cannot be calibrated here. Results are interpreted against the null panel only.
15. **2026-12-08, result note (harmonized atlas, atl-13-harmonized v3).** Versions 1 and 2 failed in code before any result (integrated assay has no counts; default assay could not be dropped); v3 reads RNA-assay counts. The label map matched item 14 exactly (Atf3 excluded; 10 types nociceptor; Trpm8; 6 other).
    - GLP1R: not called in any compartment of any species. Human nociceptors 4 of 2,299 (GSE201586 4/1,058; GSE168243 0/903; Tavares-Ferreira spatial 0/338); not enriched anywhere. One subtype call: mouse Pvalb (43/2,365, 0.94% vs 0.71%).
    - GCGR: called in human nociceptors of all three studies (2.12, 4.54, 7.03% vs 1.20, 0.89, 1.87%), above per-sample threshold in 14 of 17 human samples, also called in human other neurons (2.77% vs 1.19%); not enriched pooled (OR 1.45 vs 9.21), enriched in GSE168243 only. Ambient criterion not applicable (no empty droplets). Reported as a recurring, non-nociceptor-specific signal.
    - GIPR: called only in GSE168243 nociceptors (1.29% vs 0.89%). CALCR: not called in nociceptors of any species.
