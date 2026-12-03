"""B13 -- Against the empirical quantile: is the Bernstein + range construction better than an order statistic?

Reviewer objection: the order-statistics argument of B11 applies directly to the whole target Y = L + Q of the
second-order model. With n exchangeable samples of Y and k = floor(alpha (n + 1) / 2),
    P(Y_new < Y_(k)) <= k / (n + 1)   and   P(Y_new > Y_(n+1-k)) <= k / (n + 1),
so [Y_(k), Y_(n+1-k)] has level alpha for the second-order model without Bernstein and without splitting L and Q.
The same argument on n AC power-flow samples gives level alpha for the AC model itself, at the cost of n power flows.

Compared, per target (bus |V|, branch drop, branch-end |I|), on the 12 cells of B8 and B11:
  ours_certified      Bernstein at alpha - 2/(n+1) plus the range of n = 4.000 samples of Q        (B11)
  ours_bernstein_only the same radius without the range of Q (how much of the width the range adds)
  emp_so_<n>          order statistics of n samples of Y = L + Q, n = 1.000, 4.000, 10.000
  emp_ac_4000         order statistics of 4.000 AC power-flow samples (independent of the validation set)
  *_pac_*             the same with k chosen so that, with probability 1 - BETA over the calibration samples, the
                      level holds for that target (the exceedance of Y_(n+1-k) is Beta(k, n+1-k)); the plain version
                      only holds on average over the calibration draw, so single targets can sit above alpha
  ac_quantile         alpha/2 and 1 - alpha/2 empirical quantiles of the 20.000 validation AC samples: the width an
                      oracle would need; it is the denominator of the width ratios, not a method.
All bounds are tested against the same 20.000 AC samples as B11 (same seed).

    python experiments/b13_empirical_quantile.py
Writes results/b13_empirical_quantile.csv
"""
from time import perf_counter

import numpy as np
from scipy.stats import beta as beta_dist

from common import CFG, grid, method, parallel, pct, seed_for, study, worker_threads
from cdhim import SecondOrder, loadability_limit, sample_eps, save_table
from cdhim.affine_forms import affine_radius, bernstein_radius, bus_targets, certified_split, drop_targets
from cdhim.validation import VIOLATION_ATOL
from b8_ppf_baselines import CASES
from b9_branch_currents import current_model

EXP = CFG["experiments"]
ALPHA = 1.0 - CFG["method"]["confidence"]
SO_SIZES = (1000, 4000, 10000)
N_OURS = 4000
N_AC_CAL = 4000
BATCH = 250
BETA = 0.05                                          # confidence of the PAC variant, split over the two sides


def k_of(n: int) -> int:
    """Largest k with 2k/(n+1) <= alpha (two one-sided order statistics)."""
    return int(np.floor(ALPHA * (n + 1) / 2))


def k_pac(n: int) -> int:
    """Largest k with P(exceedance of Y_(n+1-k) > alpha/2) <= BETA/2; 0 if not even k = 1 works."""
    k = 0
    while beta_dist.ppf(1 - BETA / 2, k + 1, n - k) <= ALPHA / 2:
        k += 1
    return k


class Tails:
    """Streaming K smallest and K largest values per row."""

    def __init__(self, n_rows: int, K: int):
        self.K = K
        self.lo = np.full((n_rows, 0), np.inf)
        self.hi = np.full((n_rows, 0), -np.inf)

    def add(self, x: np.ndarray):
        lo = np.hstack([self.lo, x])
        hi = np.hstack([self.hi, x])
        K = min(self.K, lo.shape[1])
        self.lo = np.partition(lo, K - 1, axis=1)[:, :K]
        self.hi = -np.partition(-hi, K - 1, axis=1)[:, :K]

    def kth(self, k: int):
        """k-th smallest and k-th largest (k >= 1)."""
        return np.sort(self.lo, axis=1)[:, k - 1], -np.sort(-self.hi, axis=1)[:, k - 1]


def run(task):
    case, lf, tag, delta, n_mc = task
    t0 = perf_counter()
    seed = seed_for("b11", case, lf, delta)               # same validation AC samples as B11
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

    # --- samples of the second-order model: Q for our bound, Y = L + Q for the empirical quantile
    K = k_of(max(SO_SIZES))
    tails = {k: Tails(C[k].shape[0], K) for k in targets}
    qmin = {k: np.full(C[k].shape[0], np.inf) for k in targets}
    qmax = {k: np.full(C[k].shape[0], -np.inf) for k in targets}
    so_kth = {}
    t_q = t_l = 0.0
    rng = np.random.default_rng(seed_for("b13_so", case, lf, delta))
    done = 0
    while done < max(SO_SIZES):
        b = min(BATCH, max(SO_SIZES) - done)
        eps = sample_eps(rng, st.src.n, b)
        t = perf_counter()
        q = so.quadratic(eps)
        Q = {k: WT[k] @ q for k in Ws}
        Q["current"] = np.abs(I0[:, None] + Yb @ so.state(eps)) - np.abs(I0)[:, None] - Ci @ eps
        t_q += perf_counter() - t
        t = perf_counter()
        Y = {k: C[k] @ eps + Q[k] for k in targets}
        t_l += perf_counter() - t
        for k in targets:
            if done < N_OURS:
                qq = Q[k][:, : N_OURS - done]
                qmin[k] = np.minimum(qmin[k], qq.min(axis=1))
                qmax[k] = np.maximum(qmax[k], qq.max(axis=1))
            tails[k].add(Y[k])
        done += b
        for m in SO_SIZES:
            if done == m:
                so_kth[m] = {k: tails[k].kth(k_of(m)) for k in targets}
                if k_pac(m) >= 1:
                    so_kth[("pac", m)] = {k: tails[k].kth(k_pac(m)) for k in targets}

    bounds = {}
    for k in targets:
        r = bernstein_radius(C[k], certified_split(ALPHA, N_OURS))
        bounds[(k, "ours_certified")] = (-r + np.minimum(0, qmin[k]), r + np.maximum(0, qmax[k]))
        bounds[(k, "ours_bernstein_only")] = (-r, r)
        for m in SO_SIZES:
            bounds[(k, f"emp_so_{m}")] = so_kth[m][k]
            if ("pac", m) in so_kth:
                bounds[(k, f"emp_so_pac_{m}")] = so_kth[("pac", m)][k]

    # --- calibration AC samples (independent stream) for the empirical quantile of the AC model
    def ac_targets(V, conv):
        dv = np.abs(V[st.grid.pq][:, conv]) - st.vm_star[:, None]
        tv = {k: WT[k] @ dv for k in Ws}
        tv["current"] = np.abs(Yb @ V[:, conv]) - np.abs(I0)[:, None]
        return tv

    t = perf_counter()
    rng = np.random.default_rng(seed_for("b13_ac", case, lf, delta))
    cal = {k: Tails(C[k].shape[0], k_of(N_AC_CAL)) for k in targets}
    n_cal = 0
    for s in range(0, N_AC_CAL, CFG["powerflow"]["batch"]):
        b = min(CFG["powerflow"]["batch"], N_AC_CAL - s)
        eps = sample_eps(rng, st.src.n, b)
        V, conv, _ = st.solver.solve(st.injections(eps, delta))
        n_cal += int(conv.sum())
        tv = ac_targets(V, conv)
        for k in targets:
            cal[k].add(tv[k])
    t_ac = perf_counter() - t
    for k in targets:
        bounds[(k, "emp_ac_4000")] = cal[k].kth(k_of(n_cal))
        if k_pac(n_cal) >= 1:
            bounds[(k, "emp_ac_pac_4000")] = cal[k].kth(k_pac(n_cal))

    # --- validation: the 20.000 AC samples of B11, and their own alpha/2 quantiles as the oracle width
    counts = {b: np.zeros(C[b[0]].shape[0], np.int64) for b in bounds}
    anyc = {b: 0 for b in bounds}
    K_ref = max(1, int(round(ALPHA / 2 * n_mc)))
    ref = {k: Tails(C[k].shape[0], K_ref) for k in targets}
    rng = np.random.default_rng(seed)
    n_ac = 0
    for s in range(0, n_mc, CFG["powerflow"]["batch"]):
        b = min(CFG["powerflow"]["batch"], n_mc - s)
        eps = sample_eps(rng, st.src.n, b)
        V, conv, _ = st.solver.solve(st.injections(eps, delta))
        n_ac += int(conv.sum())
        tv = ac_targets(V, conv)
        for k in targets:
            ref[k].add(tv[k])
        for bk, (lo, hi) in bounds.items():
            bad = (tv[bk[0]] < lo[:, None] - VIOLATION_ATOL) | (tv[bk[0]] > hi[:, None] + VIOLATION_ATOL)
            counts[bk] += bad.sum(axis=1)
            anyc[bk] += int(bad.any(axis=0).sum())
    k_ref = max(1, int(round(ALPHA / 2 * n_ac)))
    oracle = {k: ref[k].kth(k_ref) for k in targets}

    t_ours = t_q * N_OURS / max(SO_SIZES)
    rows = []
    for (k, kind), c in counts.items():
        lo, hi = bounds[(k, kind)]
        olo, ohi = oracle[k]
        clo, chi = bounds[(k, "ours_certified")]
        live = (affine_radius(C[k]) > 1e-10) & (ohi - olo > 1e-12)
        rate = c / max(n_ac, 1)
        w = (hi - lo)[live]
        if kind.startswith("emp_so_"):
            m = int(kind.rsplit("_", 1)[1])
            t_method = (t_q + t_l) * m / max(SO_SIZES)
        elif kind.startswith("emp_ac_"):
            t_method = t_ac
        else:
            t_method = t_ours
        rows.append({"case": case, "load_factor": lf, "load_level": tag, "delta": delta, "n_samples": n_mc,
                     "n_ac_not_converged": n_mc - n_ac, "n_ac_calibration": n_cal, "seed": seed, "target": k,
                     "kind": kind, "n_targets": int(live.sum()),
                     "max_pct": pct(rate.max()), "mean_pct": pct(rate.mean()), "n_over_alpha": int((rate > ALPHA).sum()),
                     "frac_over_alpha": float((rate[live] > ALPHA).mean()),
                     "any_target_pct": pct(anyc[(k, kind)] / max(n_ac, 1)),
                     "width_over_ac_quantile_median": float(np.median(w / (ohi - olo)[live])),
                     "width_over_ac_quantile_max": float(np.max(w / (ohi - olo)[live])),
                     "width_over_ours_median": float(np.median(w / (chi - clo)[live])),
                     "width_over_ours_min": float(np.min(w / (chi - clo)[live])),
                     "width_over_ours_max": float(np.max(w / (chi - clo)[live])),
                     "t_method_s": round(t_method, 2)})
    print(f"[b13] {case:26s} lf={lf:.3f} delta={delta:.2f} {perf_counter() - t0:5.0f}s "
          f"(Q {t_q:.1f}s, L {t_l:.1f}s, AC cal {t_ac:.1f}s)", flush=True)
    return rows


def main():
    tasks = []
    for case, d in CASES.items():
        tasks.append((case, 1.0, "design", d, EXP["n_ac"]))
        tasks.append((case, 1.2, "stress_delta", 0.30, EXP["n_ac"]))
        lam, _ = loadability_limit(grid(case), tol=CFG["powerflow"]["tol_pu"])
        tasks.append((case, round(EXP["near_limit_fraction"] * lam, 4), "near_limit", 0.15, EXP["n_ac"]))
    rows = [r for o in parallel(run, tasks, workers=3) for r in o]
    print(save_table("b13_empirical_quantile", rows, {
        "n_samples": EXP["n_ac"], "alpha": ALPHA, "so_sizes": list(SO_SIZES), "n_ours": N_OURS, "n_ac_calibration": N_AC_CAL, "beta_pac": BETA,
        "k": {n: k_of(n) for n in SO_SIZES}, "k_pac": {n: k_pac(n) for n in SO_SIZES},
        "note": "emp_*: [Y_(k), Y_(n+1-k)] with k = floor(alpha (n+1)/2); ac_quantile oracle = alpha/2 quantiles of the "
                "validation AC samples; t_method_s from runs in parallel (inflated, use as ratios); ours and emp_so share "
                "the samples of Q, emp_so also needs L = C eps"}))


if __name__ == "__main__":
    main()
