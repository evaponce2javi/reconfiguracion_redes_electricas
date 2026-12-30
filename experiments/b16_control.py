"""B16 controls on the design cells: test on the calibration period itself (no drift), or on 2018-2019 only (B16_TEST)."""
import os

import pandas as pd
import b16_real_errors as b
from b8_ppf_baselines import CASES
from cdhim import save_table
from common import parallel

orig = b.load_errors
MODE = os.environ.get("B16_TEST", "calibration")   # or "2018-2019"


def other_test():
    cal, test = orig()
    if MODE == "calibration":
        return cal, cal
    return cal, test[: 2 * 8760]                        # 2018 and 2019: before the pandemic


def run(task):
    b.load_errors = other_test
    return b.run(task)

if __name__ == "__main__":
    rows = [r for o in parallel(run, [(c, 1.0, "design", d, 20000) for c, d in CASES.items()], workers=3) for r in o]
    d = pd.DataFrame(rows)
    save_table(f"b16_control_{MODE}", rows, {"test": MODE, "cells": "design cells of B16", "n_samples": 20000})
    for s in ("iid", "joint"):
        print(s)
        print(d[d.scenario == s].groupby("kind").agg(n=("case", "size"), over=("n_over_alpha", lambda v: int((v > 0).sum())),
                                                    worst=("max_pct", "max"), frac=("frac_over_alpha", "max")).round(3))
