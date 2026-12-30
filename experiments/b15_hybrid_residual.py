"""B15 -- Hybrid bound: concentration radius for the linear part + range of the AC residual.

For a target Y(eps) of the AC solution (change from the nominal point) with linear form L = c @ eps,
    bound = [-r + min(0, R_min), r + max(0, R_max)],   R = Y - L  from n AC power flows,
with r the Bernstein radius at alpha - 2/(n + 1). If the calibration law is the true law the level alpha holds for
the AC solution itself (order statistics on R), with no second-order model and no unbounded third order.
Variants:
  hyb_var13       variance 1/3, R from 4.000 AC flows of the uniform law
  hyb_robust_uni  variance 1 (support only), R from the same uniform flows (no extra cost)
  hyb_robust      variance 1, R over the uniform flows and 4.000 AC flows of the two-point law
Cells, laws, calibration seeds and validation samples are those of B14, so the rows compare one to one with
results/b14_misspecified_law.csv (ours_var13, ours_robust, wilks_*).

    python experiments/b15_hybrid_residual.py
Writes results/b15_hybrid_residual.csv
"""
from time import perf_counter

import numpy as np

from common import CFG, grid, method, parallel, pct, seed_for, study, worker_threads
from cdhim import SecondOrder, loadability_limit, sample_eps, save_table
from cdhim.affine_forms import affine_radius, bernstein_radius, bus_targets, certified_split, drop_targets
from cdhim.validation import VIOLATION_ATOL
from b8_ppf_baselines import CASES
from b9_branch_currents import current_model
from b13_empirical_quantile import Tails
from b14_misspecified_law import ALPHA, LAWS, N_CAL, RADEMACHER

EXP = CFG["experiments"]


def run(task):
    case, lf, tag, delta, n_mc = task
    t0 = perf_counter()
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

    def ac_samples(law, n, seed):
        rng = np.random.default_rng(seed)
        for s in range(0, n, CFG["powerflow"]["batch"]):
            eps = sample_eps(rng, st.src.n, min(CFG["powerflow"]["batch"], n - s), law)
            V, conv, _ = st.solver.solve(st.injections(eps, delta))
            dv = np.abs(V[st.grid.pq][:, conv]) - st.vm_star[:, None]
            tv = {k: WT[k] @ dv for k in Ws}
            tv["current"] = np.abs(Yb @ V[:, conv]) - np.abs(I0)[:, None]
            yield tv, eps[:, conv], int(conv.sum())

    rng_r, n_cal = {}, {}
    for lab, law in (("uniform", None), ("rademacher", RADEMACHER)):
        lo = {k: np.full(nrow[k], np.inf) for k in targets}
        hi = {k: np.full(nrow[k], -np.inf) for k in targets}
        n_ok = 0
        for tv, eps, nc in ac_samples(law, N_CAL, seed_for("b14_ac", case, lf, delta, lab)):
            n_ok += nc
            for k in targets:
                R = tv[k] - C[k] @ eps
                lo[k] = np.minimum(lo[k], R.min(axis=1))
                hi[k] = np.maximum(hi[k], R.max(axis=1))
        rng_r[lab], n_cal[lab] = (lo, hi), n_ok

    bounds = {}
    for k in targets:
        a_l = certified_split(ALPHA, n_cal["uniform"])
        r13 = bernstein_radius(C[k], a_l)
        r1 = bernstein_radius(C[k], a_l, var_eps=1.0)
        lo, hi = rng_r["uniform"][0][k], rng_r["uniform"][1][k]
        lo2 = np.minimum(lo, rng_r["rademacher"][0][k])
        hi2 = np.maximum(hi, rng_r["rademacher"][1][k])
        bounds[(k, "hyb_var13")] = (-r13 + np.minimum(0, lo), r13 + np.maximum(0, hi))
        bounds[(k, "hyb_robust_uni")] = (-r1 + np.minimum(0, lo), r1 + np.maximum(0, hi))
        bounds[(k, "hyb_robust")] = (-r1 + np.minimum(0, lo2), r1 + np.maximum(0, hi2))

    rows = []
    for lname, law in LAWS.items():
        counts = {b: np.zeros(nrow[b[0]], np.int64) for b in bounds}
        anyc = {b: 0 for b in bounds}
        ref = {k: Tails(nrow[k], max(1, int(round(ALPHA / 2 * n_mc)))) for k in targets}
        n_ac = 0
        for tv, _, nc in ac_samples(law, n_mc, seed_for("b14_val", case, lf, delta, lname)):
            n_ac += nc
            for k in targets:
                ref[k].add(tv[k])
            for bk, (lo, hi) in bounds.items():
                bad = (tv[bk[0]] < lo[:, None] - VIOLATION_ATOL) | (tv[bk[0]] > hi[:, None] + VIOLATION_ATOL)
                counts[bk] += bad.sum(axis=1)
                anyc[bk] += int(bad.any(axis=0).sum())
        oracle = {k: ref[k].kth(max(1, int(round(ALPHA / 2 * n_ac)))) for k in targets}
        for (k, kind), c in counts.items():
            lo, hi = bounds[(k, kind)]
            olo, ohi = oracle[k]
            live = (affine_radius(C[k]) > 1e-10) & (ohi - olo > 1e-12)
            rate = c / max(n_ac, 1)
            rows.append({"case": case, "load_factor": lf, "load_level": tag, "delta": delta, "true_law": lname,
                         "n_samples": n_mc, "n_ac_not_converged": n_mc - n_ac, "target": k, "kind": kind,
                         "n_targets": int(live.sum()), "max_pct": pct(rate.max()), "mean_pct": pct(rate.mean()),
                         "n_over_alpha": int((rate > ALPHA).sum()), "frac_over_alpha": float((rate[live] > ALPHA).mean()),
                         "any_target_pct": pct(anyc[(k, kind)] / max(n_ac, 1)),
                         "width_over_ac_quantile_median": float(np.median((hi - lo)[live] / (ohi - olo)[live]))})
    print(f"[b15] {case:26s} lf={lf:.3f} delta={delta:.2f} {perf_counter() - t0:5.0f}s", flush=True)
    return rows


def main():
    tasks = []
    for case, d in CASES.items():
        tasks.append((case, 1.0, "design", d, EXP["n_ac"]))
        tasks.append((case, 1.2, "stress_delta", 0.30, EXP["n_ac"]))
        lam, _ = loadability_limit(grid(case), tol=CFG["powerflow"]["tol_pu"])
        tasks.append((case, round(EXP["near_limit_fraction"] * lam, 4), "near_limit", 0.15, EXP["n_ac"]))
    rows = [r for o in parallel(run, tasks, workers=3) for r in o]
    print(save_table("b15_hybrid_residual", rows, {
        "n_samples": EXP["n_ac"], "alpha": ALPHA, "n_calibration": N_CAL, "laws": list(LAWS),
        "note": "Bernstein radius for the linear part plus the range of the AC residual; same cells, calibration "
                "seeds and validation samples as B14"}))


if __name__ == "__main__":
    main()
