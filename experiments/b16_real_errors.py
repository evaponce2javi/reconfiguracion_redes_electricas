"""B16 -- Real load forecast errors (ENTSO-E day-ahead, via Open Power System Data, release 2020-10-06).

Relative errors e = (actual - forecast) / forecast of 30 European countries, hourly. Calibration period 2015-2017,
test period 2018-2020. |e| > 0.3 is dropped as a data error; each country is centred and scaled with its calibration
mean and standard deviation (z); |z| > 8 is dropped too. The noise symbols take eps = z / sqrt(3), so the real law has
(on the calibration period) the variance of the uniform law that B14 and B15 assume, but not its shape or support.
Scenarios:
  iid    every symbol draws independently from the pooled errors (effect of the shape of the law alone)
  joint  every bus is assigned to a country and takes that country's error of one common hour, for P and Q
         (adds the real dependence of errors in time)
Methods (AC calibration flows: 4.000 per source):
  wilks_uni   min/max rule on AC flows of the uniform law
  hyb_uni     Bernstein (variance 1/3, |eps| <= 1) + range of the AC residual, uniform law
  hyb_robust  Bernstein (variance 1) + AC residual over uniform and two-point flows
  wilks_hist  min/max rule on AC flows drawn from the calibration-period errors
  hyb_hist    Bernstein with the historical support and variance + AC residual of the same historical flows;
              symbols taken as independent
  hyb_hist_zone (joint only) the same with one symbol per country (independence between countries only)

    python experiments/b16_real_errors.py
Writes results/b16_real_errors.csv
"""
import urllib.request
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd

from common import CFG, grid, method, parallel, pct, seed_for, study, worker_threads
from cdhim import SecondOrder, loadability_limit, sample_eps, save_table
from cdhim.affine_forms import affine_radius, bernstein_radius, bus_targets, certified_split, drop_targets
from cdhim.validation import VIOLATION_ATOL
from b8_ppf_baselines import CASES
from b9_branch_currents import current_model
from b13_empirical_quantile import Tails, k_pac
from b14_misspecified_law import ALPHA, N_CAL, RADEMACHER

EXP = CFG["experiments"]
URL = "https://data.open-power-system-data.org/time_series/2020-10-06/time_series_60min_singleindex.csv"
DATA = Path(__file__).resolve().parents[1] / "data" / "opsd_time_series_60min.csv"
COUNTRIES = ("AT BE BG CH CZ DE DK EE ES FI FR GB_GBN GR HR HU IE IT LT LU LV ME NL NO PL PT RO RS SE SI SK").split()


def load_errors():
    """(calibration, test) arrays of eps, hours x countries, NaN where the value is missing or dropped."""
    if not DATA.exists():
        DATA.parent.mkdir(exist_ok=True)
        urllib.request.urlretrieve(URL, DATA)
    cols = [c + s for c in COUNTRIES for s in ("_load_actual_entsoe_transparency", "_load_forecast_entsoe_transparency")]
    d = pd.read_csv(DATA, usecols=["utc_timestamp"] + cols, parse_dates=["utc_timestamp"], index_col="utc_timestamp")
    E = pd.DataFrame({c: d[c + "_load_actual_entsoe_transparency"] / d[c + "_load_forecast_entsoe_transparency"] - 1.0
                      for c in COUNTRIES})
    E = E.where(E.abs() <= 0.3)
    cal = E.loc["2015":"2017"]
    z = (E - cal.mean()) / cal.std()
    z = z.where(z.abs() <= 8.0) / np.sqrt(3.0)
    return z.loc["2015":"2017"].to_numpy(), z.loc["2018":"2020"].to_numpy()


def run(task):
    case, lf, tag, delta, n_mc = task
    t0 = perf_counter()
    cal, test = load_errors()
    pool_cal, pool_te = cal[np.isfinite(cal)], test[np.isfinite(test)]
    hours_cal, hours_te = cal[np.isfinite(cal).all(axis=1)], test[np.isfinite(test).all(axis=1)]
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
    n_sym = st.src.n
    # country of every symbol: fixed random assignment of the buses, the same for P and Q
    of_bus = np.random.default_rng(seed_for("b16_zone", case)).integers(len(COUNTRIES), size=int(st.src.bus.max()) + 1)
    zone = of_bus[st.src.bus]
    P = np.zeros((n_sym, len(COUNTRIES)))
    P[np.arange(n_sym), zone] = 1.0

    def draw(kind, rng, n):
        if kind == "uniform":
            return sample_eps(rng, n_sym, n)
        if kind == "rademacher":
            return sample_eps(rng, n_sym, n, RADEMACHER)
        scen, per = kind.split("_")
        if scen == "iid":
            pool = pool_cal if per == "cal" else pool_te
            return pool[rng.integers(len(pool), size=(n_sym, n))]
        hours = hours_cal if per == "cal" else hours_te
        return hours[rng.integers(len(hours), size=n)].T[zone]

    def ac_samples(kind, n, seed):
        rng = np.random.default_rng(seed)
        for s in range(0, n, CFG["powerflow"]["batch"]):
            eps = draw(kind, rng, min(CFG["powerflow"]["batch"], n - s))
            V, conv, _ = st.solver.solve(st.injections(eps, delta))
            dv = np.abs(V[st.grid.pq][:, conv]) - st.vm_star[:, None]
            tv = {k: WT[k] @ dv for k in Ws}
            tv["current"] = np.abs(Yb @ V[:, conv]) - np.abs(I0)[:, None]
            yield tv, eps[:, conv], int(conv.sum())

    def calibrate(kind):
        """Extremes of the AC target and of the AC residual over N_CAL flows."""
        tails = {k: Tails(nrow[k], 5) for k in targets}
        lo = {k: np.full(nrow[k], np.inf) for k in targets}
        hi = {k: np.full(nrow[k], -np.inf) for k in targets}
        n_ok = 0
        for tv, eps, nc in ac_samples(kind, N_CAL, seed_for("b16_cal", case, lf, delta, kind)):
            n_ok += nc
            for k in targets:
                tails[k].add(tv[k])
                R = tv[k] - C[k] @ eps
                lo[k] = np.minimum(lo[k], R.min(axis=1))
                hi[k] = np.maximum(hi[k], R.max(axis=1))
        return tails, lo, hi, n_ok

    cals = {kind: calibrate(kind) for kind in ("uniform", "rademacher", "iid_cal", "joint_cal")}

    def hybrid(r, lo, hi):
        return -r + np.minimum(0, lo), r + np.maximum(0, hi)

    rows = []
    for scen in ("iid", "joint"):
        bounds = {}
        tu, lou, hiu, nu = cals["uniform"]
        _, lor, hir, _ = cals["rademacher"]
        th, loh, hih, nh = cals[f"{scen}_cal"]
        pool = pool_cal if scen == "iid" else hours_cal.ravel()
        b = float(np.abs(pool).max())
        var = float(np.mean(pool ** 2)) / b ** 2
        for k in targets:
            a_u, a_h = certified_split(ALPHA, nu), certified_split(ALPHA, nh)
            bounds[(k, "wilks_uni")] = tu[k].kth(max(k_pac(nu), 1))
            bounds[(k, "hyb_uni")] = hybrid(bernstein_radius(C[k], a_u), lou[k], hiu[k])
            bounds[(k, "hyb_robust")] = hybrid(bernstein_radius(C[k], a_u, var_eps=1.0),
                                               np.minimum(lou[k], lor[k]), np.maximum(hiu[k], hir[k]))
            bounds[(k, "wilks_hist")] = th[k].kth(max(k_pac(nh), 1))
            bounds[(k, "hyb_hist")] = hybrid(bernstein_radius(C[k] * b, a_h, var_eps=var), loh[k], hih[k])
            if scen == "joint":
                bounds[(k, "hyb_hist_zone")] = hybrid(bernstein_radius((C[k] @ P) * b, a_h, var_eps=var), loh[k], hih[k])

        counts = {bk: np.zeros(nrow[bk[0]], np.int64) for bk in bounds}
        ref = {k: Tails(nrow[k], max(1, int(round(ALPHA / 2 * n_mc)))) for k in targets}
        n_ac = 0
        for tv, _, nc in ac_samples(f"{scen}_te", n_mc, seed_for("b16_val", case, lf, delta, scen)):
            n_ac += nc
            for k in targets:
                ref[k].add(tv[k])
            for bk, (lo, hi) in bounds.items():
                bad = (tv[bk[0]] < lo[:, None] - VIOLATION_ATOL) | (tv[bk[0]] > hi[:, None] + VIOLATION_ATOL)
                counts[bk] += bad.sum(axis=1)
        oracle = {k: ref[k].kth(max(1, int(round(ALPHA / 2 * n_ac)))) for k in targets}
        for (k, kind), c in counts.items():
            lo, hi = bounds[(k, kind)]
            olo, ohi = oracle[k]
            live = (affine_radius(C[k]) > 1e-10) & (ohi - olo > 1e-12)
            rate = c / max(n_ac, 1)
            rows.append({"case": case, "load_factor": lf, "load_level": tag, "delta": delta, "scenario": scen,
                         "n_samples": n_mc, "n_ac_not_converged": n_mc - n_ac, "target": k, "kind": kind,
                         "support_hist": b, "n_targets": int(live.sum()), "max_pct": pct(rate.max()),
                         "mean_pct": pct(rate.mean()), "n_over_alpha": int((rate > ALPHA).sum()),
                         "frac_over_alpha": float((rate[live] > ALPHA).mean()),
                         "width_over_ac_quantile_median": float(np.median((hi - lo)[live] / (ohi - olo)[live]))})
    print(f"[b16] {case:26s} lf={lf:.3f} delta={delta:.2f} {perf_counter() - t0:5.0f}s", flush=True)
    return rows


def main():
    load_errors()  # download once, before the workers start
    tasks = []
    for case, d in CASES.items():
        tasks.append((case, 1.0, "design", d, EXP["n_ac"]))
        tasks.append((case, 1.2, "stress_delta", 0.30, EXP["n_ac"]))
        lam, _ = loadability_limit(grid(case), tol=CFG["powerflow"]["tol_pu"])
        tasks.append((case, round(EXP["near_limit_fraction"] * lam, 4), "near_limit", 0.15, EXP["n_ac"]))
    rows = [r for o in parallel(run, tasks, workers=3) for r in o]
    cal, test = load_errors()
    print(save_table("b16_real_errors", rows, {
        "n_samples": EXP["n_ac"], "alpha": ALPHA, "n_calibration": N_CAL, "data": URL, "countries": COUNTRIES,
        "eps_max_calibration": float(np.nanmax(np.abs(cal))), "eps_max_test": float(np.nanmax(np.abs(test))),
        "eps_std_test": float(np.nanstd(test)),
        "note": "calibration 2015-2017, test 2018-2020; eps = standardized load forecast error / sqrt(3)"}))


if __name__ == "__main__":
    main()
