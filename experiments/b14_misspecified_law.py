"""B14 -- Misspecified input law: calibrated with the assumed law (uniform), validated under other laws.

Wilks-type bounds (order statistics of Monte Carlo samples, B13) need samples from the true law of the injections.
The Bernstein radius needs only zero mean, support [-1, 1] and a variance bound. Here every method is calibrated
with the uniform law, as a practitioner would, and validated with 20.000 AC samples drawn from other zero-mean laws
on [-1, 1]:
  uniform          control (the assumed law)
  beta0505_ushape  U-shaped, variance 1/2
  rademacher       two points +-1, variance 1 (the largest variance on [-1, 1])
  beta25_support   skewed, variance 0.05
  triangular       variance 1/6
Methods (all per target, certified level alpha for the model they sample, PAC 95 % for the order statistics):
  ours_var13       Bernstein at alpha_L with variance 1/3 + range of 4.000 uniform samples of Q   (paper)
  ours_robust      Bernstein at alpha_L with variance 1 (support only) + range of Q over 4.000 uniform and
                   4.000 two-point samples
  wilks_ac         min/max of 4.000 AC power flows sampled from the uniform law                 (B13 emp_ac_pac)
  wilks_ac_2pt     the same with 4.000 AC power flows from the two-point law (the natural robust variant of MC)
  wilks_so         min/max of 4.000 samples of Y = L + Q from the uniform law                   (B13 emp_so_pac)
Widths are reported against ours_var13 and against the alpha/2 quantiles of the validation samples of each law.

    python experiments/b14_misspecified_law.py
Writes results/b14_misspecified_law.csv
"""
from time import perf_counter

import numpy as np
from scipy import stats

from common import CFG, grid, method, parallel, pct, seed_for, study, worker_threads
from cdhim import SecondOrder, loadability_limit, marginal_catalogue, sample_eps, save_table
from cdhim.affine_forms import affine_radius, bernstein_radius, bus_targets, certified_split, drop_targets
from cdhim.uncertainty import Marginal
from cdhim.validation import VIOLATION_ATOL
from b8_ppf_baselines import CASES
from b9_branch_currents import current_model
from b13_empirical_quantile import Tails, k_pac

EXP = CFG["experiments"]
ALPHA = 1.0 - CFG["method"]["confidence"]
N_CAL = 4000
BATCH = 250
CAT = marginal_catalogue()
RADEMACHER = Marginal("rademacher", stats.bernoulli(0.5), 0.5, 2.0, note="two points +-1")
LAWS = {"uniform": None, "beta0505_ushape": CAT["beta0505_ushape"], "rademacher": RADEMACHER,
        "beta25_support": CAT["beta25_support"], "triangular": CAT["triangular"]}


def run(task):
    case, lf, tag, delta, n_mc = task
    t0 = perf_counter()
    st = study(case, load_factor=lf, threads=worker_threads())
    res = st.run(delta, method())
    so = SecondOrder(st, delta)
    v = res.valid
    n_pq = st.C1.shape[0]
    Ws = {"bus": bus_targets(n_pq), "drop": drop_targets(n_pq, res.fi[v], res.ti[v])}
    WT = {k: W.T.tocsr() for k, W in Ws.items()}
    Yb, I0, Ci, _ = current_model(st, so)
    C = {k: np.asarray(W.T @ (st.C1 * delta)) for k, W in Ws.items()}
    C["current"] = Ci
    targets = list(C)
    nrow = {k: C[k].shape[0] for k in targets}

    def so_samples(law, n, seed):
        """Streams Q and Y = L + Q of n samples of the second-order model under ``law``."""
        rng = np.random.default_rng(seed)
        for s in range(0, n, BATCH):
            eps = sample_eps(rng, st.src.n, min(BATCH, n - s), law)
            q = so.quadratic(eps)
            Q = {k: WT[k] @ q for k in Ws}
            Q["current"] = np.abs(I0[:, None] + Yb @ so.state(eps)) - np.abs(I0)[:, None] - Ci @ eps
            yield Q, {k: C[k] @ eps + Q[k] for k in targets}

    def ac_samples(law, n, seed):
        rng = np.random.default_rng(seed)
        for s in range(0, n, CFG["powerflow"]["batch"]):
            eps = sample_eps(rng, st.src.n, min(CFG["powerflow"]["batch"], n - s), law)
            V, conv, _ = st.solver.solve(st.injections(eps, delta))
            dv = np.abs(V[st.grid.pq][:, conv]) - st.vm_star[:, None]
            tv = {k: WT[k] @ dv for k in Ws}
            tv["current"] = np.abs(Yb @ V[:, conv]) - np.abs(I0)[:, None]
            yield tv, int(conv.sum())

    # --- calibration, all with the assumed (uniform) law except the robust variants
    qr = {lab: {k: [np.full(nrow[k], np.inf), np.full(nrow[k], -np.inf)] for k in targets} for lab in ("uniform", "rademacher")}
    ys = {k: Tails(nrow[k], 1) for k in targets}
    for lab, law in (("uniform", None), ("rademacher", RADEMACHER)):
        for Q, Y in so_samples(law, N_CAL, seed_for("b14_so", case, lf, delta, lab)):
            for k in targets:
                qr[lab][k][0] = np.minimum(qr[lab][k][0], Q[k].min(axis=1))
                qr[lab][k][1] = np.maximum(qr[lab][k][1], Q[k].max(axis=1))
                if lab == "uniform":
                    ys[k].add(Y[k])
    kp = k_pac(N_CAL)
    bounds = {}
    for k in targets:
        r13 = bernstein_radius(C[k], certified_split(ALPHA, N_CAL))
        r1 = bernstein_radius(C[k], certified_split(ALPHA, N_CAL), var_eps=1.0)
        qlo, qhi = qr["uniform"][k]
        bounds[(k, "ours_var13")] = (-r13 + np.minimum(0, qlo), r13 + np.maximum(0, qhi))
        qlo2 = np.minimum(qlo, qr["rademacher"][k][0])
        qhi2 = np.maximum(qhi, qr["rademacher"][k][1])
        bounds[(k, "ours_robust")] = (-r1 + np.minimum(0, qlo2), r1 + np.maximum(0, qhi2))
        bounds[(k, "wilks_so")] = ys[k].kth(kp)
    for lab, law, kind in (("uniform", None, "wilks_ac"), ("rademacher", RADEMACHER, "wilks_ac_2pt")):
        tails = {k: Tails(nrow[k], 5) for k in targets}
        n_ok = 0
        for tv, nc in ac_samples(law, N_CAL, seed_for("b14_ac", case, lf, delta, lab)):
            n_ok += nc
            for k in targets:
                tails[k].add(tv[k])
        kk = k_pac(n_ok)
        for k in targets:
            bounds[(k, kind)] = tails[k].kth(max(kk, 1))

    # --- validation under each true law
    rows = []
    for lname, law in LAWS.items():
        counts = {b: np.zeros(nrow[b[0]], np.int64) for b in bounds}
        anyc = {b: 0 for b in bounds}
        K_ref = max(1, int(round(ALPHA / 2 * n_mc)))
        ref = {k: Tails(nrow[k], K_ref) for k in targets}
        n_ac = 0
        for tv, nc in ac_samples(law, n_mc, seed_for("b14_val", case, lf, delta, lname)):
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
            blo, bhi = bounds[(k, "ours_var13")]
            live = (affine_radius(C[k]) > 1e-10) & (ohi - olo > 1e-12)
            rate = c / max(n_ac, 1)
            w = (hi - lo)[live]
            rows.append({"case": case, "load_factor": lf, "load_level": tag, "delta": delta, "true_law": lname,
                         "n_samples": n_mc, "n_ac_not_converged": n_mc - n_ac, "target": k, "kind": kind,
                         "n_targets": int(live.sum()), "max_pct": pct(rate.max()), "mean_pct": pct(rate.mean()),
                         "n_over_alpha": int((rate > ALPHA).sum()), "frac_over_alpha": float((rate[live] > ALPHA).mean()),
                         "any_target_pct": pct(anyc[(k, kind)] / max(n_ac, 1)),
                         "width_over_ac_quantile_median": float(np.median(w / (ohi - olo)[live])),
                         "width_over_ours_var13_median": float(np.median(w / (bhi - blo)[live]))})
    print(f"[b14] {case:26s} lf={lf:.3f} delta={delta:.2f} {perf_counter() - t0:5.0f}s", flush=True)
    return rows


def main():
    tasks = []
    for case, d in CASES.items():
        tasks.append((case, 1.0, "design", d, EXP["n_ac"]))
        tasks.append((case, 1.2, "stress_delta", 0.30, EXP["n_ac"]))
        lam, _ = loadability_limit(grid(case), tol=CFG["powerflow"]["tol_pu"])
        tasks.append((case, round(EXP["near_limit_fraction"] * lam, 4), "near_limit", 0.15, EXP["n_ac"]))
    rows = [r for o in parallel(run, tasks, workers=3) for r in o]
    print(save_table("b14_misspecified_law", rows, {
        "n_samples": EXP["n_ac"], "alpha": ALPHA, "n_calibration": N_CAL, "laws": list(LAWS),
        "note": "every method calibrated with the uniform law except ours_robust (Q range also over two-point samples) "
                "and wilks_ac_2pt (AC samples from the two-point law); validated with AC samples from each true law"}))


if __name__ == "__main__":
    main()
