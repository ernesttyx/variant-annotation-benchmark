# Variant-annotation predictor benchmark — head-to-head on identical ClinVar variants

Reproducible mini-benchmark that turns one sentence in Pilalis & Chatziioannou (2025) — *"cross-tool benchmark not comprehensive (different data sources)"* — into a concrete, common-footing comparison of 7 missense pathogenicity predictors on the **same** variants.

## Dataset
- **3000** ClinVar missense variants with usable labels (1500 pathogenic / 1500 benign)
- Source: MyVariant.info (dbNSFP precomputed scores + ClinVar labels) — free, no auth
- VUS / conflicting variants dropped

## Headline
- **Best by MCC:** REVEL (MCC 0.861, accuracy 0.930, coverage 100.0%)
- **Weakest by MCC:** FATHMM (MCC 0.560, accuracy 0.780)
- **Lowest pairwise agreement:** FATHMM vs CADD = 0.67 — the tools disagree on a real fraction of variants
- **433 variants** are genuinely contested (>=5 tools scoring, 30–70% call them damaging) — see `disagreement_cases.csv`

## Full table
| tool | coverage | accuracy | sensitivity | specificity | MCC | AUC |
|---|---|---|---|---|---|---|
| REVEL | 100.0% | 0.930 | 0.929 | 0.931 | 0.861 | 0.979 |
| MetaLR | 100.0% | 0.882 | 0.863 | 0.901 | 0.765 | — |
| PROVEAN | 99.8% | 0.849 | 0.904 | 0.795 | 0.703 | — |
| SIFT | 99.4% | 0.810 | 0.923 | 0.697 | 0.636 | — |
| PolyPhen-2 | 95.5% | 0.811 | 0.909 | 0.716 | 0.636 | — |
| CADD | 100.0% | 0.782 | 0.981 | 0.583 | 0.615 | 0.908 |
| FATHMM | 99.1% | 0.780 | 0.782 | 0.778 | 0.560 | — |

## Files
- `tool_benchmark.csv` — per-tool confusion + metrics
- `agreement_matrix.csv` / `figure_agreement.png` — pairwise agreement
- `figure_accuracy.png` — accuracy/MCC + coverage
- `disagreement_cases.csv` — variants where predictors split

## Honest caveats
- Uses dbNSFP's **precomputed** scores (the published, deterministic per-variant values), not local re-runs of each tool.
- ClinVar labels carry ascertainment bias; some labels may themselves have been informed by these predictors, mildly inflating apparent accuracy.
- Thresholds are the common-practice defaults (REVEL≥0.5, CADD-phred≥20, PolyPhen-2 'D'/'P' = damaging). Different thresholds shift sensitivity/specificity.
- Coding **missense only**; the review's non-coding/regulatory gap is out of scope here.
