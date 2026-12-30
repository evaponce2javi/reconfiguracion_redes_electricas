"""B17 -- The obvious competitor on real errors: Wilks on historical errors plus a margin.

Same cells, scenarios, calibration seeds (gamma = 1) and validation samples as B16, so rows compare one to one with
results/b16_real_errors.csv (hyb_hist, hyb_hist_zone). Two ways of adding the margin:
  in_<g>   the historical errors are multiplied by g before the 4.000 AC flows (min/max rule)
  out_<g>  the min/max bounds of the unmodified historical flows are multiplied by g (no extra flows)
The factors are not chosen on held-out data: reading the best one from the test results favours this competitor.

    python experiments/b17_wilks_margin.py
Writes results/b17_wilks_margin.csv
"""
from time import perf_counter

import numpy as np

from common import CFG, grid, method, parallel, pct, seed_for, study, worker_threads
from cdhim import SecondOrder, loadability_limit, save_table
from cdhim.affine_forms import affine_radius, bus_targets, drop_targets
from cdhim.validation import VIOLATION_ATOL
from b8_ppf_baselines import CASES
from b9_branch_currents import current_model
from b13_empirical_quantile import Tails, k_pac
from b14_misspecified_law import ALPHA, N_CAL
from b16_real_errors import COUNTRIES, load_errors

EXP = CFG["experiments"]
IN = (1.0, 1.2, 1.5, 2.0)
OUT = (1.2, 1.5, 2.0, 3.0)


def run(task):
    case, lf, tag, delta, n_mc = task
    t0 = perf_counter()
    cal, test = load_errors()
    pools = {"iid": (cal[np.isfinite(cal)], test[np.isfinite(test)])}
    hours = (cal[np.isfinite(cal).all(axis=1)], test[np.isfinite(test).all(axis=1)])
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
    of_bus = np.random.default_rng(seed_for("b16_zone", case)).integers(len(COUNTRIES), size=int(st.src.bus.max()) + 1)
    zone = of_bus[st.src.bus]

    def ac_samples(scen, per, gamma, n, seed):
        rng = np.random.default_rng(seed)
        for s in range(0, n, CFG["powerflow"]["batch"]):
            m = min(CFG["powerflow"]["batch"], n - s)
            if scen == "iid":
                pool = pools["iid"][per]
                eps = pool[rng.integers(len(pool), size=(st.src.n, m))]
            else:
                eps = hours[per][rng.integers(len(hours[per]), size=m)].T[zone]
            V, conv, _ = st.solver.solve(st.injections(gamma * eps, delta))
            dv = np.abs(V[st.grid.pq][:, conv]) - st.vm_star[:, None]
            tv = {k: WT[k] @ dv for k in Ws}
            tv["current"] = np.abs(Yb @ V[:, conv]) - np.abs(I0)[:, None]
            yield tv, int(conv.sum())

    rows = []
    for scen in ("iid", "joint"):
        bounds, cal_fail = {}, {}
        for g in IN:
            tails = {k: Tails(nrow[k], 5) for k in targets}
            n_ok = 0
            for tv, nc in ac_samples(scen, 0, g, N_CAL, seed_for("b16_cal", case, lf, delta, f"{scen}_cal")):
                n_ok += nc
                for k in targets:
                    tails[k].add(tv[k])
            for k in targets:
                lo, hi = tails[k].kth(max(k_pac(n_ok), 1))
                bounds[(k, f"in_{g}")] = (lo, hi)
                cal_fail[f"in_{g}"] = N_CAL - n_ok
                if g == 1.0:
                    for o in OUT:
                        bounds[(k, f"out_{o}")] = (o * lo, o * hi)
                        cal_fail[f"out_{o}"] = N_CAL - n_ok

        counts = {bk: np.zeros(nrow[bk[0]], np.int64) for bk in bounds}
        ref = {k: Tails(nrow[k], max(1, int(round(ALPHA / 2 * n_mc)))) for k in targets}
        n_ac = 0
        for tv, nc in ac_samples(scen, 1, 1.0, n_mc, seed_for("b16_val", case, lf, delta, scen)):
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
                         "n_samples": n_mc, "n_ac_not_converged": n_mc - n_ac, "n_cal_not_converged": cal_fail[kind],
                         "target": k, "kind": kind, "n_targets": int(live.sum()), "max_pct": pct(rate.max()),
                         "n_over_alpha": int((rate > ALPHA).sum()),
                         "frac_over_alpha": float((rate[live] > ALPHA).mean()),
                         "width_over_ac_quantile_median": float(np.median((hi - lo)[live] / (ohi - olo)[live]))})
    print(f"[b17] {case:26s} lf={lf:.3f} delta={delta:.2f} {perf_counter() - t0:5.0f}s", flush=True)
    return rows


def main():
    tasks = []
    for case, d in CASES.items():
        tasks.append((case, 1.0, "design", d, EXP["n_ac"]))
        tasks.append((case, 1.2, "stress_delta", 0.30, EXP["n_ac"]))
        lam, _ = loadability_limit(grid(case), tol=CFG["powerflow"]["tol_pu"])
        tasks.append((case, round(EXP["near_limit_fraction"] * lam, 4), "near_limit", 0.15, EXP["n_ac"]))
    rows = [r for o in parallel(run, tasks, workers=3) for r in o]
    print(save_table("b17_wilks_margin", rows, {
        "n_samples": EXP["n_ac"], "alpha": ALPHA, "n_calibration": N_CAL, "gamma_in": IN, "gamma_out": OUT,
        "note": "Wilks on historical errors with a margin; calibration 2015-2017, test 2018-2020, as B16"}))


if __name__ == "__main__":
    main()
