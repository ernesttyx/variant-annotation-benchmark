"""Entry point: fetch -> analyze -> verify.

    python run.py            # use cached data/variants_raw.csv if present
    python run.py --refresh  # re-pull from MyVariant.info
"""
import os
import sys

import fetch
import analyze
import verify

RAW = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "variants_raw.csv")


def main():
    refresh = "--refresh" in sys.argv
    if refresh or not os.path.exists(RAW):
        fetch.fetch()
    else:
        print("Using cached %s (pass --refresh to re-download)" % RAW)
    analyze.analyze()
    verify.verify()


if __name__ == "__main__":
    main()
