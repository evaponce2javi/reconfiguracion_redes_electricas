"""B19 -- Margin updated with recent data: does it keep the level on 2018-2020?

Month by month, in time order. The bounds and factors used in month m see only months before m (the previous month's
errors are taken as known when month m starts). Each month gets 1.000 AC flows on errors of that month; the bounds are
Wilks order statistics (k_pac) of the pooled flows of a history window. Test: 2018, 2019 and 2020 (to September);
2016-2017 only warm up the factors. Cells and scenarios as in B16.

Rules, fixed before running:
  fixed      bounds of 2015-2017, never updated (reference)
  roll12     bounds of the last 12 months, updated monthly
  roll3      bounds of the last 3 months
  last_need  roll12 times, per target, the factor the previous month needed (at least 1)
  max12_need roll12 times, per target, the largest factor needed in the last 12 months
  aci02, aci05  roll12 times a per-target factor tracked online (after Gibbs and Candes, 2021): starting at 1, after
             each month it is multiplied by exp(eta (e - 0.1)), e = 1 if the target exceeded alpha in that month,
             eta = 0.2 or 0.5; at least 1
The factor a target needed in a month is the (1 - alpha) quantile of max(dv / hi, dv / lo), with the roll12 bounds in
force that month.
With dependence, months with fewer than 100 hours complete for the 30 countries are skipped, both as history and as
test (January to May 2015 and December 2019): a window then holds the last months that do have data.

    python experiments/b19_adaptive_margin.py
Writes results/b19_adaptive_margin.csv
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
from b14_misspecified_law import ALPHA
from b16_real_errors import COUNTRIES, DATA, load_errors
from b18_margin_rule import errors_by_year

EXP = CFG["experiments"]
N_MONTH = 1000
MIN_HOURS = 100
KEEP = 80                                   # extremes kept per month and side; must cover k_pac of the largest window
MONTHS = [(y, m) for y in range(2015, 2021) for m in range(1, 13) if (y, m) <= (2020, 9)]
TEST = (2018, 2019, 2020)
ACI = {"aci02": 0.2, "aci05": 0.5}
ACI_TARGET = 0.1
RULES = ("fixed", "roll12", "roll3", "last_need", "max12_need", *ACI)


def errors_by_month():
    """(year, month) -> eps (hours x countries), same cleaning and scaling as B16/B18."""
    load_errors()
    cols = [c + s for c in COUNTRIES for s in ("_load_actual_entsoe_transparency", "_load_forecast_entsoe_transparency")]
    d = pd.read_csv(DATA, usecols=["utc_timestamp"] + cols, parse_dates=["utc_timestamp"], index_col="utc_timestamp")
    E = pd.DataFrame({c: d[c + "_load_actual_entsoe_transparency"] / d[c + "_load_forecast_entsoe_transparency"] - 1.0
                      for c in COUNTRIES})
    E = E.where(E.abs() <= 0.3)
    cal = E.loc["2015":"2017"]
    z = (E - cal.mean()) / cal.std()
    z = z.where(z.abs() <= 8.0) / np.sqrt(3.0)
    out = {(y, m): z.loc[f"{y}-{m:02d}"].to_numpy() for y, m in MONTHS}
    years = errors_by_year()
    for y in years:                                          # same data as B18
        a = np.vstack([out[k] for k in MONTHS if k[0] == y])
        assert np.array_equal(a, years[y], equal_nan=True), y
    return out


def merge(parts, n):
    """k_pac-th smallest and largest of the pooled months, from the extremes kept for each."""
    k = max(k_pac(n), 1)
    assert k <= KEEP
    lo = np.hstack([p[0] for p in parts])
    hi = np.hstack([p[1] for p in parts])
    return np.partition(lo, k - 1, axis=1)[:, k - 1], -np.partition(-hi, k - 1, axis=1)[:, k - 1]


def run(task):
    case, lf, tag, delta = task
    t0 = perf_counter()
    months = errors_by_month()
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

    def ac_month(scen, key):
        E = months[key]
        pool, hours = E[np.isfinite(E)], E[np.isfinite(E).all(axis=1)]
        rng = np.random.default_rng(seed_for("b19", case, lf, delta, scen, str(key)))
        out = {k: [] for k in targets}
        for s in range(0, N_MONTH, CFG["powerflow"]["batch"]):
            m = min(CFG["powerflow"]["batch"], N_MONTH - s)
            if scen == "iid":
                eps = pool[rng.integers(len(pool), size=(st.src.n, m))]
            else:
                eps = hours[rng.integers(len(hours), size=m)].T[zone]
            V, conv, _ = st.solver.solve(st.injections(eps, delta))
            dv = np.abs(V[st.grid.pq][:, conv]) - st.vm_star[:, None]
            for k in Ws:
                out[k].append(WT[k] @ dv)
            out["current"].append(np.abs(Yb @ V[:, conv]) - np.abs(I0)[:, None])
        return {k: np.hstack(x) for k, x in out.items()}

    rows = []
    for scen in ("iid", "joint"):
        past = []                                            # per month: {target: (lo extremes, hi extremes)}, n
        need = []                                            # per month from 2016: {target: factor needed}
        gam = {r: {k: np.ones(nrow[k]) for k in targets} for r in ACI}
        fixed, n_fixed = None, 0
        acc = {}
        for key in MONTHS:
            if scen == "joint" and np.isfinite(months[key]).all(axis=1).sum() < MIN_HOURS:
                continue
            tv = ac_month(scen, key)
            n = tv["bus"].shape[1]
            year = key[0]
            if year >= 2016:
                base = {k: merge([p[0][k] for p in past[-12:]], sum(p[1] for p in past[-12:])) for k in targets}
                if year >= 2018 and fixed is None:
                    fixed = {k: merge([p[0][k] for p in past[:n_fixed]], sum(p[1] for p in past[:n_fixed])) for k in targets}
                g = {"roll12": {k: np.ones(nrow[k]) for k in targets},
                     "last_need": {k: need[-1][k] if need else np.ones(nrow[k]) for k in targets},
                     "max12_need": {k: np.max([q[k] for q in need[-12:]], axis=0) if need else np.ones(nrow[k])
                                    for k in targets}, **gam}
                bounds = {r: {k: (g[r][k] * base[k][0], g[r][k] * base[k][1]) for k in targets} for r in g}
                if year >= 2018:
                    bounds["fixed"] = fixed
                    bounds["roll3"] = {k: merge([p[0][k] for p in past[-3:]], sum(p[1] for p in past[-3:]))
                                       for k in targets}
                count = {}
                for r, b in bounds.items():
                    for k in targets:
                        lo, hi = b[k]
                        count[(r, k)] = ((tv[k] < lo[:, None] - VIOLATION_ATOL) |
                                         (tv[k] > hi[:, None] + VIOLATION_ATOL)).sum(axis=1)
                if year >= 2018:
                    a = acc.setdefault(year, {"n": 0, "n_months": 0, "count": {}, "worst": {}, "width": {},
                                              "gamma": {}, "ref": {}})
                    a["n"] += n
                    a["n_months"] += 1
                    for (r, k), c in count.items():
                        a["count"][(r, k)] = a["count"].get((r, k), 0) + c
                        a["worst"][(r, k)] = np.maximum(a["worst"].get((r, k), 0.0), c / n)
                        lo, hi = bounds[r][k]
                        a["width"][(r, k)] = a["width"].get((r, k), 0.0) + (hi - lo)
                        a["gamma"][(r, k)] = a["gamma"].get((r, k), 0.0) + (g[r][k] if r in g else 1.0)
                    for k in targets:
                        a["ref"].setdefault(k, Tails(nrow[k], 30)).add(tv[k])
                # state seen by the following months
                q = {}
                for k in targets:
                    lo, hi = base[k]
                    ratio = np.maximum(tv[k] / np.maximum(hi, VIOLATION_ATOL)[:, None],
                                       tv[k] / np.minimum(lo, -VIOLATION_ATOL)[:, None])
                    ratio[np.abs(tv[k]) <= VIOLATION_ATOL] = 0.0
                    top = Tails(nrow[k], max(1, int(np.floor(ALPHA * n))))
                    top.add(ratio)
                    q[k] = np.maximum(1.0, top.kth(top.K)[1])
                    for r, eta in ACI.items():
                        e = count[(r, k)] / n > ALPHA
                        gam[r][k] = np.maximum(1.0, gam[r][k] * np.exp(eta * (e - ACI_TARGET)))
                need.append(q)
            ext = {}
            for k in targets:
                t = Tails(nrow[k], KEEP)
                t.add(tv[k])
                ext[k] = (t.lo.copy(), t.hi.copy())       # copies: views would retain the whole month
            past.append((ext, n))
            n_fixed += year <= 2017

        for year, a in acc.items():
            for k in targets:
                kk = max(1, int(round(ALPHA / 2 * a["n"])))
                assert kk <= a["ref"][k].K
                olo, ohi = a["ref"][k].kth(kk)
                ok = live[k] & (ohi - olo > 1e-12)
                for r in RULES:
                    rate = a["count"][(r, k)] / a["n"]
                    g = np.broadcast_to(a["gamma"][(r, k)] / a["n_months"], rate.shape)
                    rows.append({"case": case, "load_factor": lf, "load_level": tag, "delta": delta, "scenario": scen,
                                 "test_year": year, "n_samples": N_MONTH * a["n_months"],
                                 "n_ac_not_converged": N_MONTH * a["n_months"] - a["n"], "target": k, "rule": r,
                                 "gamma_median": float(np.median(g[ok])), "max_pct": pct(rate.max()),
                                 "n_over_alpha": int((rate > ALPHA).sum()),
                                 "frac_over_alpha": float((rate[ok] > ALPHA).mean()),
                                 "worst_month_pct": pct(a["worst"][(r, k)].max()),
                                 "width_over_ac_quantile_median":
                                     float(np.median((a["width"][(r, k)] / a["n_months"])[ok] / (ohi - olo)[ok]))})
        print(f"[b19] {case:26s} lf={lf:.3f} delta={delta:.2f} {scen:6s} {perf_counter() - t0:5.0f}s", flush=True)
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
    print(save_table("b19_adaptive_margin", rows, {
        "alpha": ALPHA, "n_per_month": N_MONTH, "test": TEST, "aci_eta": ACI, "aci_target": ACI_TARGET,
        "note": "bounds and margin factors updated monthly using past months only"}))


if __name__ == "__main__":
    main()
