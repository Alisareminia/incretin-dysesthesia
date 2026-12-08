# Incretin-associated dysesthesia: receptor exposure, not weight loss? (pre-registration)

**Frozen 2026-11-25, before any main analysis was run.** At freezing, only the smoke tests in
`results/npd-01-incretin/` had been seen:

- FAERS RORs by drug;
- raw dysesthesia counts in posted trial arms.

No meta-regression, weight-loss model, time-to-onset analysis or DRG expression result had been computed.
Any change after this date goes in `DEVIATIONS.md` and is labelled exploratory.

## 1. Question

Dysesthesia, allodynia and skin pain are neuropathic-pain-type sensations reported with
incretin drugs. Does their risk follow GLP-1 receptor agonist exposure (molecule and dose), or does it
follow the amount of weight lost?

## 2. Why it matters

Tens of millions of people take these drugs, and doses keep rising:

- semaglutide 7.2 mg;
- oral semaglutide 25 and 50 mg;
- next-generation agonists (retatrutide, orforglipron, mazdutide, cagrilintide/semaglutide).

If the effect is receptor-driven, the drug choice for patients with existing neuropathic pain should
favour agents with lower GLP-1 receptor potency. If it follows weight loss, the mechanism is metabolic
or compressive, and every effective agent carries it.

## 3. Hypotheses, written so they can fail

- **H1 — exposure-response.** Within semaglutide, the odds of a dysesthesia-cluster event rise
  monotonically with dose (0.5/1/2.4/7.2/16 mg subcutaneous; 3/7/14/25/50 mg oral, by dose tier).
  - Fails if the dose-tier slope is ≤ 0 or its 95% CI includes 0.
- **H2 — dissociation from weight loss.** In an arm-level meta-regression on all active incretin
  arms, the drug-class term (GLP-1 mono-agonist vs GIP/GLP-1 co-agonist) predicts dysesthesia after
  adjustment for placebo-adjusted percent weight loss. Weight loss does not.
  - Fails if the weight-loss coefficient is significant with the class term non-significant.
  - Fails if the class term disappears after adjustment.
- **H3 — tirzepatide contrast.** Tirzepatide arms have a lower dysesthesia risk than semaglutide arms
  with equal or smaller weight loss (2.4 mg and above).
  - Fails if the pooled tirzepatide vs semaglutide ≥2.4 mg risk ratio has an upper CI ≥ 1.
- **H4 — pharmacovigilance concordance.** In FAERS (all quarters 2018 to the latest available),
  semaglutide has a higher ROR for the dysesthesia cluster than tirzepatide. This must hold in a
  head-to-head analysis restricted to reports where the drug is the primary suspect.
  - Time to onset is median ≤ 90 days (descriptive).
- **H5 — anatomical plausibility.** GLP1R transcripts are detectable in human DRG neurons (public
  snRNA-seq, GSE168243) above the non-neuronal background, and enriched in at least one nociceptor
  cluster. This is descriptive. Absence is reported as a negative finding and weakens a direct
  sensory-neuron mechanism.

Negative control outcomes are nausea and vomiting, which are known to follow GLP-1 receptor
exposure. They are used only to check that the pipeline recovers a known exposure-response.

## 4. Data, all public, all processed on Kaggle

| Source | Unit | Use |
|---|---|---|
| ClinicalTrials.gov API v2, completed incretin trials with posted results | trial arm | H1–H3 |
| FAERS quarterly ASCII files (FDA), 2018Q1 onward | report | H4 |
| GEO GSE168243 human DRG snRNA-seq | nucleus | H5 |

## 5. Definitions fixed now

- **Dysesthesia cluster (MedDRA PT).** Dysaesthesia, hyperaesthesia, allodynia, skin burning
  sensation, pain of skin, sensitive skin, skin sensitisation-type sensory terms, burning sensation.
  - Excluded: injection-site terms and palmar-plantar erythrodysaesthesia.
  - Secondary cluster: paraesthesia and hypoaesthesia.
- **Arm event counts.** CT.gov reports "other" adverse events only above a frequency threshold, so
  trials that do not list any cluster term are left-censored.
  - **Primary analysis:** trials listing at least one cluster term in any arm. Counts in the other
    arms of those trials are observed.
  - **Sensitivity analysis:** all trials, with a censored binomial likelihood (count < threshold × N).
- **Weight loss.** Placebo-adjusted mean percent change in body weight at the primary time point,
  from posted outcome measures. Where there is no placebo arm, the absolute percent change is used,
  with an indicator.
- **Model.** Arm-level binomial GLMM with a trial random intercept. Predictors:
  - molecule class;
  - dose tier;
  - weight loss;
  - population (type 2 diabetes vs obesity);
  - trial duration.

  Two-sided α = 0.05. H1–H4 are tested in that order (fixed-sequence) to control the family-wise
  error rate.

## 6. Reporting

All arms, exclusions and parsing decisions are written to `results/` as CSV files. Every number in the
manuscript comes from those files.

---

## Addendum A (frozen 2026-11-25, before any JADER or Canada Vigilance data were downloaded)

**Purpose.** Independent replication of H4 outside FAERS, plus a test of notoriety bias.

- **H6 — JADER (Japan, PMDA).** Among single-incretin primary-suspect reports, tirzepatide has
  lower odds than semaglutide of a dysesthesia-cluster term.
  - Model: logistic, adjusted for age band, sex and report year.
  - Supported if the OR upper 95% CI is below 1.
  - MedDRA/J terms:
    - 異常感覚 (dysaesthesia), 感覚過敏 (hyperaesthesia), アロディニア (allodynia), 皮膚疼痛 (pain of skin);
    - 皮膚灼熱感 (skin burning sensation), 灼熱感 (burning sensation), 敏感肌 (sensitive skin).
  - Controls: 悪心 (nausea) and 嘔吐 (vomiting).
- **H7 — Canada Vigilance.** The same contrast and the same rule, using English MedDRA PTs.
- **H8 — notoriety bias (FAERS).**
  - If dysesthesia appears in the semaglutide labelling and the media and that drives reporting,
    the tirzepatide/semaglutide OR should fall over time.
  - Test: drug × calendar-year interaction, 2022–2026, primary 7-term cluster.
  - A significant downward trend counts as evidence of notoriety bias. A stable OR counts as
    evidence against it.
- **Ordering.** H6 and H7 are tested together, Bonferroni α = 0.025 each. H8 is descriptive.
- **Combined estimate.** Random-effects meta-analysis (DerSimonian–Laird) of the log-OR from
  FAERS, JADER and Canada Vigilance.

---

## Addendum B (frozen 2026-11-26, before any of these analyses were run)

These analyses were added after H1–H8. They are labelled "pre-specified post hoc".

- **B1 — randomized dose contrasts.**
  - Unit: trials that randomized participants to two or more semaglutide doses, or to semaglutide vs placebo.
  - Estimate: within-trial risk ratio for the dysesthesia cluster (higher dose vs the lowest arm).
  - Pooling: Mantel–Haenszel random-effects; 0.5 continuity correction only for single-zero cells; double-zero trials excluded.
  - Comparison: the same analysis for tirzepatide 10/15 vs 5 mg and tirzepatide vs placebo.
  - Prediction: semaglutide high vs standard dose RR > 1 (lower CI > 1). For tirzepatide the RR CI includes 1, and the semaglutide RR exceeds the tirzepatide RR (ratio of RRs).
  - Number needed to harm: from the pooled risk difference of semaglutide 7.2 mg vs 2.4 mg.
- **B2 — dechallenge and rechallenge (FAERS).** Among primary-suspect single-incretin dysesthesia reports, the proportion with positive dechallenge (event abated after withdrawal) and positive rechallenge.
  - Reported by drug, descriptive.
  - Nausea reports are the reference.
- **B3 — global aggregate replication (WHO VigiAccess).** Only if its terms permit automated retrieval.
  - Proportion of each drug's reports carrying a dysesthesia-cluster term; tirzepatide vs semaglutide proportion ratio with a Wald CI.
  - Descriptive, because duplicates and covariates are not available.
