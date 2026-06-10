"""Sanity-check the benchmark outputs and flag edge cases.

Reads out/tool_benchmark.csv + data/variants_raw.csv, writes out/verification.md.
"""
import os
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
RAW = os.path.join(HERE, "data", "variants_raw.csv")


def verify():
    df = pd.read_csv(RAW)
    res = pd.read_csv(os.path.join(OUT, "tool_benchmark.csv"))
    checks = []

    # 1. class balance present
    counts = df["label"].value_counts().to_dict()
    checks.append(("both classes present",
                   counts.get("pathogenic", 0) > 0 and counts.get("benign", 0) > 0,
                   str(counts)))

    # 2. every metric in [0,1]
    metric_cols = ["coverage", "accuracy", "sensitivity", "specificity", "precision", "MCC"]
    ok = True
    for c in metric_cols:
        if c == "MCC":
            ok = ok and res[c].between(-1, 1).all()
        else:
            ok = ok and res[c].dropna().between(0, 1).all()
    checks.append(("all metrics in valid range", bool(ok), "MCC in [-1,1], rest in [0,1]"))

    # 3. confusion sums == n_scored
    sums_ok = (res[["TP", "FP", "TN", "FN"]].sum(axis=1) == res["n_scored"]).all()
    checks.append(("confusion counts sum to n_scored", bool(sums_ok), ""))

    # 4. coverage gap exists (the practical point: tools differ in coverage)
    cov_spread = res["coverage"].max() - res["coverage"].min()
    checks.append(("coverage varies across tools (practical signal)",
                   cov_spread > 0.01, "spread=%.3f" % cov_spread))

    # 5. no tool is trivially perfect (would indicate a leak/bug)
    checks.append(("no tool is suspiciously perfect (MCC<0.999)",
                   (res["MCC"] < 0.999).all(), "max MCC=%.3f" % res["MCC"].max()))

    lines = ["# Verification\n"]
    all_ok = True
    for name, passed, note in checks:
        all_ok = all_ok and passed
        lines.append("- [%s] %s%s" % ("PASS" if passed else "FAIL", name,
                                      (" — " + note) if note else ""))
    lines.append("\n**Overall: %s**" % ("ALL PASS" if all_ok else "SOME CHECKS FAILED"))
    with open(os.path.join(OUT, "verification.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("Verification: %s" % ("ALL PASS" if all_ok else "SOME FAILED"))
    return all_ok


if __name__ == "__main__":
    verify()
