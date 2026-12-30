"""B18 -- Can the Wilks margin be set from past data only?

Wilks bounds [lo, hi] (min/max of 4.000 AC flows on historical errors of 2015-2017) are multiplied by a factor gamma
obtained by backtesting inside 2015-2017. For a backtest fold (history years H, check year y) the factor a target needs
is the (1 - alpha) quantile, over AC flows on the errors of y, of max(dv / hi_H, dv / lo_H).
Rules, fixed before running (none looks at 2018-2020):
  none        gamma = 1
  last_q99    one factor: 99th percentile over targets of the needs of the fold ({2015, 2016} -> 2017)
  last_max    one factor: maximum over targets of the same fold
  loyo_q99    one factor: the worst 99th percentile over the three leave-one-year-out folds
  loyo_max    one factor: the worst maximum over the three folds
  loyo_target one factor per target: its worst need over the three folds
Every factor is at least 1. Test years: 2018, 2019 and 2020 (to September). Cells and scenarios as in B16.

    python experiments/b18_margin_rule.py
Writes results/b18_margin_rule.csv
"""
from time import perf_counter

import numpy as np
import pandas as pd

from common import CFG, grid, method, parallel, pct, seed_for, study, worker_threads
from cdhim import SecondOrder, loadability_limit, save_table
from cdhim.affine_forms import affine_radius, bus_targets, drop_targets
from cdhim.validation import VIOLATION_ATOL
from b8_ppf_baselines import CASES
from b9_branch_currents import current_model
from b13_empirical_quantile import Tails, k_pac
from b14_misspecified_law import ALPHA, N_CAL
from b16_real_errors import COUNTRIES, DATA, load_errors

EXP = CFG["experiments"]
N_CHECK = 10_000
PAST, FUTURE = (2015, 2016, 2017), (2018, 2019, 2020)


def errors_by_year():
    """year -> eps (hours x countries), same cleaning and scaling as B16."""
    load_errors()                                           # downloads the file if needed
    cols = [c + s for c in COUNTRIES for s in ("_load_actual_entsoe_transparency", "_load_forecast_entsoe_transparency")]
    d = pd.read_csv(DATA, usecols=["utc_timestamp"] + cols, parse_dates=["utc_timestamp"], index_col="utc_timestamp")
    E = pd.DataFrame({c: d[c + "_load_actual_entsoe_transparency"] / d[c + "_load_forecast_entsoe_transparency"] - 1.0
                      for c in COUNTRIES})
    E = E.where(E.abs() <= 0.3)
    cal = E.loc["2015":"2017"]
    z = (E - cal.mean()) / cal.std()
    z = z.where(z.abs() <= 8.0) / np.sqrt(3.0)
    return {y: z.loc[str(y)].to_numpy() for y in PAST + FUTURE}


def run(task):
    case, lf, tag, delta = task
    t0 = perf_counter()
    years = errors_by_year()
    st = study(case, load_factor=lf, threads=worker_threads())
    res = st.run(delta, method())
    v = res.valid
    n_pq = st.C1.shape[0]
    Ws = {"bus": bus_targets(n_pq), "drop": drop_targets(n_pq, res.fi[v], res.ti[v])}
    WT = {k: W.T.tocsr() for k, W in Ws.items()}
    Yb, I0, Ci, _ = current_model(st, SecondOrder(st, delta))
    C = {k: np.asarray(W.T @ (st.C1 * delta)) for k, W in Ws.items()}
    C["current"] = Ci
    targets = list(C)
    nrow = {k: C[k].shape[0] for k in targets}
    live = {k: affine_radius(C[k]) > 1e-10 for k in targets}
    of_bus = np.random.default_rng(seed_for("b16_zone", case)).integers(len(COUNTRIES), size=int(st.src.bus.max()) + 1)
    zone = of_bus[st.src.bus]

    def ac_samples(scen, ys, n, seed):
        E = np.vstack([years[y] for y in ys])
        pool, hours = E[np.isfinite(E)], E[np.isfinite(E).all(axis=1)]
        rng = np.random.default_rng(seed)
        for s in range(0, n, CFG["powerflow"]["batch"]):
            m = min(CFG["powerflow"]["batch"], n - s)
            if scen == "iid":
                eps = pool[rng.integers(len(pool), size=(st.src.n, m))]
            else:
                eps = hours[rng.integers(len(hours), size=m)].T[zone]
            V, conv, _ = st.solver.solve(st.injections(eps, delta))
            dv = np.abs(V[st.grid.pq][:, conv]) - st.vm_star[:, None]
            tv = {k: WT[k] @ dv for k in Ws}
            tv["current"] = np.abs(Yb @ V[:, conv]) - np.abs(I0)[:, None]
            yield tv, int(conv.sum())

    def wilks(scen, ys):
        tails = {k: Tails(nrow[k], 5) for k in targets}
        n_ok = 0
        for tv, nc in ac_samples(scen, ys, N_CAL, seed_for("b18_cal", case, lf, delta, scen, str(ys))):
            n_ok += nc
            for k in targets:
                tails[k].add(tv[k])
        return {k: tails[k].kth(max(k_pac(n_ok), 1)) for k in targets}

    rows = []
    for scen in ("iid", "joint"):
        need = {}                                            # check year -> target type -> factor each target needs
        for y in PAST:
            bounds = wilks(scen, tuple(a for a in PAST if a != y))
            top = {k: Tails(nrow[k], int(np.ceil(ALPHA * N_CHECK))) for k in targets}
            n_ok = 0
            for tv, nc in ac_samples(scen, (y,), N_CHECK, seed_for("b18_check", case, lf, delta, scen, y)):
                n_ok += nc
                for k in targets:
                    lo, hi = bounds[k]
                    ratio = np.maximum(tv[k] / np.maximum(hi, VIOLATION_ATOL)[:, None],
                                       tv[k] / np.minimum(lo, -VIOLATION_ATOL)[:, None])
                    ratio[np.abs(tv[k]) <= VIOLATION_ATOL] = 0.0
                    top[k].add(ratio)
            need[y] = {k: top[k].kth(max(1, int(np.floor(ALPHA * n_ok))))[1] for k in targets}

        def one(y, q):
            return max(1.0, float(np.quantile(np.concatenate([need[y][k][live[k]] for k in targets]), q)))

        gammas = {"none": {k: 1.0 for k in targets},
                  "last_q99": {k: one(2017, 0.99) for k in targets}, "last_max": {k: one(2017, 1.0) for k in targets},
                  "loyo_q99": {k: max(one(y, 0.99) for y in PAST) for k in targets},
                  "loyo_max": {k: max(one(y, 1.0) for y in PAST) for k in targets},
                  "loyo_target": {k: np.maximum(1.0, np.max([need[y][k] for y in PAST], axis=0)) for k in targets}}
        base = wilks(scen, PAST)
        for test in FUTURE:
            counts = {(k, r): np.zeros(nrow[k], np.int64) for k in targets for r in gammas}
            ref = {k: Tails(nrow[k], int(round(ALPHA / 2 * EXP["n_ac"]))) for k in targets}
            n_ac = 0
            for tv, nc in ac_samples(scen, (test,), N_CHECK, seed_for("b18_test", case, lf, delta, scen, test)):
                n_ac += nc
                for k in targets:
                    ref[k].add(tv[k])
                    for r, g in gammas.items():
                        lo, hi = base[k]
                        gl, gh = (g[k] * lo)[:, None], (g[k] * hi)[:, None]
                        counts[(k, r)] += ((tv[k] < gl - VIOLATION_ATOL) | (tv[k] > gh + VIOLATION_ATOL)).sum(axis=1)
            oracle = {k: ref[k].kth(max(1, int(round(ALPHA / 2 * n_ac)))) for k in targets}
            for (k, r), c in counts.items():
                lo, hi = base[k]
                olo, ohi = oracle[k]
                ok = live[k] & (ohi - olo > 1e-12)
                rate = c / max(n_ac, 1)
                g = np.broadcast_to(gammas[r][k], lo.shape)
                rows.append({"case": case, "load_factor": lf, "load_level": tag, "delta": delta, "scenario": scen,
                             "test_year": test, "n_samples": N_CHECK, "n_ac_not_converged": N_CHECK - n_ac,
                             "target": k, "rule": r, "gamma_median": float(np.median(g[ok])),
                             "max_pct": pct(rate.max()), "n_over_alpha": int((rate > ALPHA).sum()),
                             "frac_over_alpha": float((rate[ok] > ALPHA).mean()),
                             "width_over_ac_quantile_median": float(np.median((g * (hi - lo))[ok] / (ohi - olo)[ok]))})
    print(f"[b18] {case:26s} lf={lf:.3f} delta={delta:.2f} {perf_counter() - t0:5.0f}s", flush=True)
    return rows


def main():
    load_errors()
    tasks = []
    for case, d in CASES.items():
        tasks.append((case, 1.0, "design", d))
        tasks.append((case, 1.2, "stress_delta", 0.30))
        lam, _ = loadability_limit(grid(case), tol=CFG["powerflow"]["tol_pu"])
        tasks.append((case, round(EXP["near_limit_fraction"] * lam, 4), "near_limit", 0.15))
    rows = [r for o in parallel(run, tasks, workers=3) for r in o]
    print(save_table("b18_margin_rule", rows, {
        "alpha": ALPHA, "n_calibration": N_CAL, "n_check": N_CHECK, "past": PAST, "test": FUTURE,
        "note": "margin factor of the Wilks bounds set by backtesting on 2015-2017 only"}))


if __name__ == "__main__":
    main()
