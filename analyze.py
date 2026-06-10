"""Benchmark missense pathogenicity predictors on identical ClinVar variants.

Offline: reads data/variants_raw.csv, writes CSVs + figures + REPORT.md to out/.
"""
import math
import os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "data", "variants_raw.csv")
OUT = os.path.join(HERE, "out")

# tool -> how to turn its raw column into a binary "damaging" call (1) / tolerated (0)
CAT_TOOLS = {            # categorical D/T columns from fetch.py
    "SIFT": "sift_pred",
    "PolyPhen-2": "pp2_pred",
    "MetaLR": "metalr_pred",
    "PROVEAN": "provean_pred",
    "FATHMM": "fathmm_pred",
}
NUM_TOOLS = {            # numeric score + threshold for "damaging"
    "CADD": ("cadd_phred", 20.0),
    "REVEL": ("revel_score", 0.5),
}


def _binary_call(df, tool):
    if tool in CAT_TOOLS:
        s = df[CAT_TOOLS[tool]]
        return s.map({"D": 1, "T": 0})           # None/NaN stay NaN = no call
    col, thr = NUM_TOOLS[tool]
    s = pd.to_numeric(df[col], errors="coerce")
    out = pd.Series(np.where(s >= thr, 1.0, 0.0), index=df.index)
    out[s.isna()] = np.nan
    return out


def _mcc(tp, fp, tn, fn):
    denom = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return ((tp * tn) - (fp * fn)) / denom if denom else 0.0


def _auc(scores, labels):
    """Mann-Whitney AUC: P(score_pos > score_neg)."""
    pos = scores[labels == 1].dropna().values
    neg = scores[labels == 0].dropna().values
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    allv = np.concatenate([pos, neg])
    order = allv.argsort()
    ranks = np.empty(len(allv), float)
    ranks[order] = np.arange(1, len(allv) + 1)
    # average ties
    _, inv, counts = np.unique(allv, return_inverse=True, return_counts=True)
    sums = np.zeros(len(counts))
    np.add.at(sums, inv, ranks)
    ranks = (sums / counts)[inv]
    r_pos = ranks[:len(pos)].sum()
    return (r_pos - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg))


def analyze():
    os.makedirs(OUT, exist_ok=True)
    df = pd.read_csv(RAW)
    df = df[df["label"].isin(["pathogenic", "benign"])].copy()
    df["y"] = (df["label"] == "pathogenic").astype(int)
    total = len(df)
    n_path = int(df["y"].sum())
    n_benign = total - n_path
    tools = list(CAT_TOOLS) + list(NUM_TOOLS)

    rows = []
    calls = {}
    for tool in tools:
        call = _binary_call(df, tool)
        calls[tool] = call
        mask = call.notna()
        y = df["y"][mask]
        p = call[mask].astype(int)
        tp = int(((p == 1) & (y == 1)).sum())
        fp = int(((p == 1) & (y == 0)).sum())
        tn = int(((p == 0) & (y == 0)).sum())
        fn = int(((p == 0) & (y == 1)).sum())
        n = tp + fp + tn + fn
        acc = (tp + tn) / n if n else float("nan")
        sens = tp / (tp + fn) if (tp + fn) else float("nan")
        spec = tn / (tn + fp) if (tn + fp) else float("nan")
        prec = tp / (tp + fp) if (tp + fp) else float("nan")
        auc = float("nan")
        if tool in NUM_TOOLS:
            auc = _auc(pd.to_numeric(df[NUM_TOOLS[tool][0]], errors="coerce"), df["y"])
        rows.append({
            "tool": tool, "n_scored": n, "coverage": n / total,
            "TP": tp, "FP": fp, "TN": tn, "FN": fn,
            "accuracy": acc, "sensitivity": sens, "specificity": spec,
            "precision": prec, "MCC": _mcc(tp, fp, tn, fn), "AUC": auc,
        })

    res = pd.DataFrame(rows).sort_values("MCC", ascending=False).reset_index(drop=True)
    res.to_csv(os.path.join(OUT, "tool_benchmark.csv"), index=False,
               float_format="%.4f")

    # pairwise agreement matrix (binary damaging-call agreement)
    agree = pd.DataFrame(index=tools, columns=tools, dtype=float)
    for a in tools:
        for b in tools:
            m = calls[a].notna() & calls[b].notna()
            agree.loc[a, b] = (calls[a][m] == calls[b][m]).mean() if m.sum() else float("nan")
    agree.to_csv(os.path.join(OUT, "agreement_matrix.csv"), float_format="%.3f")

    # disagreement cases: variants where tools split most (for the PI to eyeball)
    bcall = pd.DataFrame({t: calls[t] for t in tools})
    frac_dmg = bcall.mean(axis=1, skipna=True)
    n_called = bcall.notna().sum(axis=1)
    disagree = df.assign(frac_tools_damaging=frac_dmg, n_tools_scoring=n_called)
    disagree = disagree[(n_called >= 5) & (frac_dmg > 0.3) & (frac_dmg < 0.7)]
    disagree = disagree[["_id", "genename", "label", "frac_tools_damaging",
                         "n_tools_scoring", "clinvar_sig"]]
    disagree.sort_values("frac_tools_damaging").to_csv(
        os.path.join(OUT, "disagreement_cases.csv"), index=False, float_format="%.2f")

    _figures(res, agree)
    _report(res, agree, total, n_path, n_benign, len(disagree))
    print("Analysis done -> %s" % OUT)
    return res


def _figures(res, agree):
    # 1. accuracy + MCC + coverage bars
    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    r = res.sort_values("MCC", ascending=True)
    y = np.arange(len(r))
    ax[0].barh(y - 0.2, r["MCC"], height=0.4, label="MCC", color="#2c7fb8")
    ax[0].barh(y + 0.2, r["accuracy"], height=0.4, label="accuracy", color="#7fcdbb")
    ax[0].set_yticks(y); ax[0].set_yticklabels(r["tool"])
    ax[0].set_xlim(0, 1); ax[0].legend(loc="lower right")
    ax[0].set_title("Predictor accuracy on identical ClinVar variants")
    ax[0].set_xlabel("score")
    ax[1].barh(y, r["coverage"], color="#d95f0e")
    ax[1].set_yticks(y); ax[1].set_yticklabels(r["tool"])
    ax[1].set_xlim(0, 1)
    ax[1].set_title("Coverage (fraction of variants the tool actually scores)")
    ax[1].set_xlabel("coverage")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "figure_accuracy.png"), dpi=130)
    plt.close(fig)

    # 2. agreement heatmap
    fig, ax = plt.subplots(figsize=(7, 6))
    m = agree.astype(float).values
    im = ax.imshow(m, vmin=0.5, vmax=1.0, cmap="viridis")
    ax.set_xticks(range(len(agree))); ax.set_xticklabels(agree.columns, rotation=45, ha="right")
    ax.set_yticks(range(len(agree))); ax.set_yticklabels(agree.index)
    for i in range(len(agree)):
        for j in range(len(agree)):
            ax.text(j, i, "%.2f" % m[i, j], ha="center", va="center",
                    color="white" if m[i, j] < 0.85 else "black", fontsize=8)
    ax.set_title("Pairwise call agreement")
    fig.colorbar(im, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "figure_agreement.png"), dpi=130)
    plt.close(fig)


def _report(res, agree, total, n_path, n_benign, n_disagree):
    best = res.iloc[0]
    worst = res.iloc[-1]
    off = agree.where(~np.eye(len(agree), dtype=bool))
    lo = off.min().min()
    pair = off.stack().idxmin()
    lines = []
    A = lines.append
    A("# Variant-annotation predictor benchmark — head-to-head on identical ClinVar variants\n")
    A("Reproducible mini-benchmark that turns one sentence in Pilalis & Chatziioannou (2025) "
      "— *\"cross-tool benchmark not comprehensive (different data sources)\"* — into a concrete, "
      "common-footing comparison of 7 missense pathogenicity predictors on the **same** variants.\n")
    A("## Dataset")
    A("- **%d** ClinVar missense variants with usable labels (%d pathogenic / %d benign)"
      % (total, n_path, n_benign))
    A("- Source: MyVariant.info (dbNSFP precomputed scores + ClinVar labels) — free, no auth")
    A("- VUS / conflicting variants dropped\n")
    A("## Headline")
    A("- **Best by MCC:** %s (MCC %.3f, accuracy %.3f, coverage %.1f%%)"
      % (best["tool"], best["MCC"], best["accuracy"], 100 * best["coverage"]))
    A("- **Weakest by MCC:** %s (MCC %.3f, accuracy %.3f)"
      % (worst["tool"], worst["MCC"], worst["accuracy"]))
    A("- **Lowest pairwise agreement:** %s vs %s = %.2f — the tools disagree on a real fraction of variants"
      % (pair[0], pair[1], lo))
    A("- **%d variants** are genuinely contested (>=5 tools scoring, 30–70%% call them damaging) — see `disagreement_cases.csv`\n"
      % n_disagree)
    A("## Full table")
    A("| tool | coverage | accuracy | sensitivity | specificity | MCC | AUC |")
    A("|---|---|---|---|---|---|---|")
    for _, r in res.iterrows():
        auc = "%.3f" % r["AUC"] if not math.isnan(r["AUC"]) else "—"
        A("| %s | %.1f%% | %.3f | %.3f | %.3f | %.3f | %s |"
          % (r["tool"], 100 * r["coverage"], r["accuracy"], r["sensitivity"],
             r["specificity"], r["MCC"], auc))
    A("\n## Files")
    A("- `tool_benchmark.csv` — per-tool confusion + metrics")
    A("- `agreement_matrix.csv` / `figure_agreement.png` — pairwise agreement")
    A("- `figure_accuracy.png` — accuracy/MCC + coverage")
    A("- `disagreement_cases.csv` — variants where predictors split")
    A("\n## Honest caveats")
    A("- Uses dbNSFP's **precomputed** scores (the published, deterministic per-variant values), "
      "not local re-runs of each tool.")
    A("- ClinVar labels carry ascertainment bias; some labels may themselves have been informed by "
      "these predictors, mildly inflating apparent accuracy.")
    A("- Thresholds are the common-practice defaults (REVEL≥0.5, CADD-phred≥20, PolyPhen-2 'D'/'P' = damaging). "
      "Different thresholds shift sensitivity/specificity.")
    A("- Coding **missense only**; the review's non-coding/regulatory gap is out of scope here.")
    with open(os.path.join(OUT, "REPORT.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    analyze()
