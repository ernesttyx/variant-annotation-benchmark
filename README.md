# Variant-annotation predictor benchmark on identical ClinVar variants

A reproducible mini-benchmark that turns one sentence in Pilalis & Chatziioannou's
2025 review (*Front. Pharmacol.* — "cross-tool benchmark not comprehensive (different
data sources)") into a concrete, common-footing comparison of **7 missense
pathogenicity predictors** on the **same** ClinVar variants.

The review's obstacle was "different data sources." We remove it by pulling every
predictor's **precomputed** score from a single source (dbNSFP, via the free
MyVariant.info API) alongside the ClinVar gold-standard label.

## Run it
```
pip install -r requirements.txt
python run.py            # uses cached data/variants_raw.csv if present
python run.py --refresh  # re-pull from MyVariant.info
```
~2–3 min (API-bound). Laptop, no GPU, no tool installs.

## Headline (current run)
- 3,000 ClinVar missense variants (1,500 pathogenic / 1,500 benign)
- **REVEL** is best (MCC 0.861, AUC 0.979, 100% coverage); **FATHMM** weakest (MCC 0.560)
- Lowest pairwise agreement: **FATHMM vs CADD = 0.67**
- **433** variants are genuinely contested (≥5 tools scoring, 30–70% call damaging)

## Files
| File | What |
|---|---|
| `run.py` | Entry point: fetch → analyze → verify |
| `fetch.py` | Pull ClinVar missense + dbNSFP scores from MyVariant.info → `data/variants_raw.csv` |
| `analyze.py` | Per-tool confusion/metrics, agreement matrix, figures → `out/` |
| `verify.py` | Sanity checks → `out/verification.md` |
| `out/REPORT.md` | Human-readable findings (start here) |
| `out/tool_benchmark.csv` | Per-tool metrics |
| `out/agreement_matrix.csv` | Pairwise call agreement |
| `out/disagreement_cases.csv` | Variants where predictors split |

## Honest caveats
- Uses dbNSFP **precomputed** scores (deterministic per variant), not local tool re-runs.
- ClinVar labels carry ascertainment bias; some may have been informed by these
  predictors, mildly inflating apparent accuracy.
- Default thresholds (REVEL≥0.5, CADD-phred≥20, PolyPhen-2 'D'/'P' = damaging).
- Coding missense only; non-coding/regulatory out of scope.
