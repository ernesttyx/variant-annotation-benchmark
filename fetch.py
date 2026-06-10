"""Fetch identical ClinVar missense variants + precomputed predictor scores.

Source: MyVariant.info (free, no auth) -> dbNSFP precomputed scores + ClinVar labels.
Output: data/variants_raw.csv  (one row per variant, reduced across transcripts)

Only this file touches the network. analyze.py works fully offline on the CSV.
"""
import csv
import os
import time
import requests

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
RAW = os.path.join(DATA, "variants_raw.csv")
BASE = "https://myvariant.info/v1/query"

# Predictor fields requested from dbNSFP (+ top-level cadd).
FIELDS = ",".join([
    "clinvar.rcv.clinical_significance",
    "dbnsfp.genename",
    "dbnsfp.sift.pred",
    "dbnsfp.polyphen2.hvar.pred",
    "dbnsfp.cadd.phred",
    "cadd.phred",
    "dbnsfp.revel.score",
    "dbnsfp.metalr.pred",
    "dbnsfp.provean.pred",
    "dbnsfp.fathmm.pred",
])

COLUMNS = ["_id", "genename", "clinvar_sig", "label",
           "sift_pred", "pp2_pred", "cadd_phred", "revel_score",
           "metalr_pred", "provean_pred", "fathmm_pred"]

PATH_TERMS = ("pathogenic",)        # matches "Pathogenic", "Likely_pathogenic"
BENIGN_TERMS = ("benign",)          # matches "Benign", "Likely_benign"


def _as_list(x):
    if x is None:
        return []
    return x if isinstance(x, list) else [x]


def _majority_pred(vals, damaging_codes):
    """Return 'D' (damaging) / 'T' (tolerated) by majority over transcripts, or None."""
    codes = [str(v).upper() for v in _as_list(vals) if v not in (None, "", ".")]
    if not codes:
        return None
    dmg = sum(1 for c in codes if c in damaging_codes)
    return "D" if dmg >= (len(codes) - dmg) else "T"


def _max_num(vals):
    nums = []
    for v in _as_list(vals):
        try:
            nums.append(float(v))
        except (TypeError, ValueError):
            pass
    return max(nums) if nums else None


def _label_from_clinvar(rcv):
    sigs = [str(d.get("clinical_significance", "")).lower()
            for d in _as_list(rcv)]
    joined = "; ".join(s for s in sigs if s)
    has_path = any(any(t in s for t in PATH_TERMS) for s in sigs)
    has_benign = any(any(t in s for t in BENIGN_TERMS) for s in sigs)
    if has_path and not has_benign:
        return "pathogenic", joined
    if has_benign and not has_path:
        return "benign", joined
    return None, joined          # VUS / conflicting -> dropped


def _row_from_hit(hit):
    dn = hit.get("dbnsfp", {}) or {}
    label, sig = _label_from_clinvar((hit.get("clinvar", {}) or {}).get("rcv"))
    if label is None:
        return None
    cadd = _max_num((dn.get("cadd", {}) or {}).get("phred"))
    if cadd is None:
        cadd = _max_num((hit.get("cadd", {}) or {}).get("phred"))
    gn = _as_list(dn.get("genename"))
    return {
        "_id": hit.get("_id"),
        "genename": gn[0] if gn else "",
        "clinvar_sig": sig,
        "label": label,
        "sift_pred": _majority_pred((dn.get("sift", {}) or {}).get("pred"), {"D"}),
        "pp2_pred": _majority_pred((dn.get("polyphen2", {}) or {}).get("hvar", {}).get("pred"), {"D", "P"}),
        "cadd_phred": cadd,
        "revel_score": _max_num((dn.get("revel", {}) or {}).get("score")),
        "metalr_pred": _majority_pred((dn.get("metalr", {}) or {}).get("pred"), {"D"}),
        "provean_pred": _majority_pred((dn.get("provean", {}) or {}).get("pred"), {"D"}),
        "fathmm_pred": _majority_pred((dn.get("fathmm", {}) or {}).get("pred"), {"D"}),
    }


def _query(significance, target, page=1000):
    """Page through MyVariant.info for missense variants of one ClinVar class."""
    q = ('clinvar.rcv.clinical_significance:%s AND '
         'snpeff.ann.effect:missense_variant AND _exists_:dbnsfp.revel' % significance)
    rows, frm = [], 0
    while len(rows) < target and frm < 10000:
        params = {"q": q, "fields": FIELDS, "size": page, "from": frm}
        r = requests.get(BASE, params=params, timeout=60)
        r.raise_for_status()
        hits = r.json().get("hits", [])
        if not hits:
            break
        for h in hits:
            row = _row_from_hit(h)
            if row:
                rows.append(row)
        frm += page
        print("  %s: %d collected (from=%d)" % (significance, len(rows), frm))
        time.sleep(0.4)
    return rows[:target]


def fetch(target_per_class=1500):
    os.makedirs(DATA, exist_ok=True)
    print("Fetching pathogenic missense variants ...")
    rows = _query("Pathogenic", target_per_class)
    print("Fetching benign missense variants ...")
    rows += _query("Benign", target_per_class)
    # de-duplicate by _id (a variant can appear in both classes -> conflicting, keep first)
    seen, uniq = set(), []
    for row in rows:
        if row["_id"] in seen:
            continue
        seen.add(row["_id"])
        uniq.append(row)
    with open(RAW, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        w.writerows(uniq)
    print("Wrote %d variants -> %s" % (len(uniq), RAW))
    return RAW


if __name__ == "__main__":
    fetch()
