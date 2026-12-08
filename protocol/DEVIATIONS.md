# Deviations and clarifications (after the 2026-11-25 freeze)

1. **2026-11-25, clarification of arm counts.** A participant can be counted under several cluster
   terms (for example dysaesthesia and hyperaesthesia).
   - Primary arm count: the maximum count of any single cluster term (a lower bound on participants
     affected).
   - Sensitivity: the sum, capped at N.
   - This was set before the model was run.
2. **2026-11-25, molecule classes.** LY3493269 (Lilly) has no public mechanism. It is classed as
   "unclassified" and left out of the H2 class contrast, but kept in sensitivity analyses.
   - Retatrutide (GIP/GLP-1/glucagon) is analysed as GIP-containing, with a separate indicator.
   - Mazdutide and survodutide (GLP-1/glucagon) form their own exploratory class.
3. **2026-11-25, exploratory observation (not tested).** GTEx v8 tibial nerve median TPM:
   GCGR 12.86, GLP1R 0.91, GIPR 0.49. Noted for the discussion only.
4. **2026-11-25, after the first H1–H3 run.**
   - **Bug fix.** The weight-outcome parser had picked up responder outcomes ("percentage of
     participants losing ≥5%", "HbA1c <7% and no weight gain") as percent weight change in 4 arms
     (liraglutide, lixisenatide). None of them were in listing trials, so only the censored sensitivity
     analysis was affected. Responder titles are now excluded and npd-03 and npd-06 were rerun. Both
     versions are kept.
   - **Pre-registered result stands.** H2 failed in the primary analysis (weight-loss OR 2.02 per
     5 points, p = 0.019; GIP-class OR 0.81, 0.20–3.28). Under the fixed-sequence rule, H3 and H4 are
     therefore reported as nominal, not confirmatory.
   - **Added exploratory models,** labelled EXPL:
     - separate tirzepatide and retatrutide indicators;
     - a within-semaglutide model with dose tier and weight loss together.
5. **2026-11-25, FAERS sensitivity analyses** (requested after H4; all exploratory).
   - Prompted by tirzepatide's median time to onset of 1 day, which suggests injection-site burning.
   - **Terms:**
     - core 5-term cluster (no burning terms);
     - excluding generic "burning sensation";
     - excluding reports that co-report an injection-, administration- or application-site term.
   - **Subsets:**
     - health-professional reporters;
     - obesity indication; diabetes indication;
     - reports from 2022Q3 on (after tirzepatide launch);
     - US reports.
   - Also a semaglutide dose gradient on the core terms (route-aware).
6. **2026-11-26: B3 (VigiAccess) not performed.**
   - The VigiAccess API is fee-based.
   - UMC's terms state VigiAccess "cannot be used to compare the safety profiles of different
     medicinal products".
   - Decided before any VigiAccess data were accessed.
7. **2026-11-26: H6 (JADER) result is not estimable.**
   - 0/780 semaglutide vs 1/1,109 tirzepatide reports.
   - JADER is dominated by serious events, and Japan does not use the highest semaglutide doses.
   - Reported as uninformative.
8. **2026-11-26: dose parsing corrected (found while fixing Figure 1b labels).**
   - Arms whose title gave no dose took the last dose within the first 160 characters of the description. This picked the
     starting or intermediate dose of escalation schemes (e.g. SOUL oral semaglutide read as 7 mg, maintenance 14 mg)
     and sometimes a comparator dose (sitagliptin 100 mg).
   - New rule (npd-03 `desc_dose`): highest study-drug dose in the full description, after removing pen concentrations
     (mg/mL) and comparator doses.
9. **2026-11-26: registry term matching corrected.** Three free-text terms outside the prespecified cluster had matched its
   patterns and were excluded: hemihyperaesthesia (SOUL, NCT03914326), oral dysaesthesia (NCT01144338) and "vaginal
   itching or foreskin pain" (NCT02324842).
   - **Effect of items 8 and 9 (npd-03 v6, npd-06 v4, npd-13 v4):**
     - listing trials 28 → 25;
     - H1 primary OR per tier 3.63 (2.47–5.35) → 3.45 (2.11–5.64);
     - censored 2.99 → 3.45 (2.21–5.39);
     - summed terms 4.07 → 4.39;
     - nausea control 1.57 → 1.55;
     - B1 semaglutide vs placebo 7 trials RR 4.09 → 6 trials RR 5.31 (1.90–14.87), because SOUL is now a double-zero trial.
   - **Unchanged:** H2, H3, B1 dose contrast (3.73) and NNH (17), and all FAERS, replication and DRG results.
   - Earlier outputs are kept as `*_before_dosefix.csv`.
10. **2026-12-02/03: detectability analyses (exploratory, added after external review).**
    - **npd-18:** one detection measure (≥1 UMI per nucleus) applied across:
      - a 30-gene panel (incretin receptors; 16 known low-abundance DRG GPCRs; 7 off-target genes, ALB INS GCG SFTPC MYH6 TG PRL; 4 neuronal markers);
      - the three DRG snRNA-seq datasets (same pipeline as npd-07);
      - deep single-soma human DRG RNA-seq (Yu 2024, GSE249746);
      - a positive control, human islet snRNA-seq (GSE202491; authors' labels).
    - **npd-19:** islet nuclei binomially thinned to DRG neuron depth.
    - **Not analysable:**
      - Bhuiyan harmonized atlas: GSE255436 holds only an axolotl sample; the atlas is a Shiny viewer only.
      - Tavares-Ferreira Visium: raw data in dbGaP phs001158, processed data in a viewer only.
      - Yu 2024 Xenium: the panel lacks GLP1R.
    - **Correction:** the earlier exploratory "nociceptor enrichment" of GIPR/GCGR (and GLP1R) is not interpretable. Off-target genes show the same nociceptor excess (e.g. ALB 1.13% vs 0.29% in GSE201586) because nociceptor nuclei have more UMIs. Do not report it as biology.
11. **2026-12-07: clinical robustness addendum (exploratory, requested by the user; written before running).** Kernel npd-21-robust, on the same arms.csv (npd-03 v6).
    - **H1 (semaglutide dose tier):**
      - leave-one-trial-out over the listing trials (range of ORs; number of fits with 95% CI excluding 1);
      - subcutaneous-only and oral-only fits;
      - population-restricted fits (T2D; obesity without T2D);
      - a trial-cluster bootstrap (1,000 resamples) of the tier OR.
    - **B1 (within-trial highest vs lowest dose RR):**
      - leave-one-trial-out;
      - Hartung–Knapp–Sidik–Jonkman confidence interval;
      - Mantel–Haenszel fixed-effect RR (without continuity correction for single-zero trials, using the Greenland–Robins variance);
      - an exact-type sensitivity with the 0.5 continuity correction replaced by treatment-arm correction.
    - **Robustness rule.** H1 and B1 are called robust if the point estimate stays above 1 in every leave-one-out fit and the HKSJ and bootstrap intervals exclude 1.
12. **2026-12-07: maximum hidden fraction added to the short communication (exploratory).**
    - Upper 95% Clopper–Pearson bound of nociceptor GLP1R detection (npd-18 counts) ÷ thinned β-cell capture (npd-19): GSE168243 17.7%, GSE201586 23.6%, GSE310000 42.4%.
    - Pooled with a Poisson bound: 19.3% (16 detecting nuclei; Σ n·q = 134.4).
    - Computed locally from saved outputs.
