"""Stage 6: the coset token on simulated IBM devices. Writes results/stage6_*.csv

SIMULATOR ONLY. The devices are offline fake backends (calibration snapshots shipped with
qiskit-ibm-runtime); nothing contacts IBM, and no account or API key is used.

For every device, connectivity scenario and length n, random keys are compiled to circuits with
explicit noise (qtoken/circuits.py) and simulated two independent ways: Qiskit Aer's stabilizer
method, and a Pauli-frame sampler that also records each shot's exact error pattern.
"""
import csv
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import StatePreparation
from scipy.optimize import brentq
from scipy.stats import binom
from scipy.stats import t as student

from qtoken import circuits as C
from qtoken import device as D
from qtoken import f2
from qtoken import layout as L
from qtoken.formulas import coset_optimal_attack
from qtoken.optimal import optimal_fiducial
from qtoken.parallel import workers

OUT = Path(__file__).resolve().parents[1] / "results"
SCENARIOS = ("all-to-all", "device")
NS = (8, 16, 26, 34)
DESIGNS = {26: 1, 34: 2}  # the two Stage 5 designs (n, t)
TARGETS = (0.90, 0.95)
TS = (0, 1, 2, 3)
K, SHOTS = 12, 20000  # keys per cell, frame shots per key and sign
K_SCAN, SHOTS_SCAN = 6, 5000  # for the error-scale and storage sweeps
SCALES = (1.0, 0.8, 0.6, 0.5, 0.4, 0.3, 0.25, 0.2, 0.15, 0.1, 0.07, 0.05, 0.03, 0.02, 0.01, 0.0)
STORE_SCALES = (1.0, 0.5, 0.25, 0.1, 0.0)
TAUS = [0.0] + [float(x) for x in np.logspace(-7, -2, 26)]  # 0.1 us to 10 ms
LEVEL = {"all-to-all": 1, "device": 1}  # levels 2-3 re-synthesise blocks into non-Clifford gates


def write(name, header, rows):
    OUT.mkdir(exist_ok=True)
    with open(OUT / name, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def bits(e, n):
    return ((e[:, None] >> np.arange(n, dtype=np.uint64)) & np.uint64(1)).astype(np.float64)


def pack(B):
    return (B.astype(np.uint64) << np.arange(B.shape[1], dtype=np.uint64)).sum(axis=1, dtype=np.uint64)


def mean_ci(vals):
    """Mean over keys with a 95% interval from the spread between keys (Student t)."""
    v = np.asarray(vals, float)
    se = v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else 0.0
    h = student.ppf(0.975, len(v) - 1) * se if len(v) > 1 else 0.0
    return v.mean(), v.mean() - h, v.mean() + h


def verdict(lo, hi, target):
    return "meets" if lo >= target else ("fails" if hi < target else "unclear")


def iid_effective_p(us, keys, sign, t, n, target):
    """The independent flip rate p whose exact honest success (lucky errors included) equals target.
    Common random numbers: e = (U < p) with U fixed, so the estimate is monotone in p."""
    def acc(p):
        return np.mean([np.mean(C.coset_distance(pack(u < p), k.checks(sign), n, t) <= t) for u, k in zip(us, keys)])
    if acc(0.5) >= target:
        return 0.5
    if acc(0.0) < target:
        return 0.0
    return brentq(lambda p: acc(p) - target, 0.0, 0.5, xtol=1e-6)


def crossing(xs, ys, target, log=False):
    """First x where y falls below target, interpolated (xs increasing, ys roughly decreasing)."""
    for i in range(1, len(xs)):
        if ys[i] < target <= ys[i - 1]:
            a, b = (np.log(xs[i - 1]), np.log(xs[i])) if log and xs[i - 1] > 0 else (xs[i - 1], xs[i])
            x = a + (ys[i - 1] - target) / (ys[i - 1] - ys[i]) * (b - a)
            return float(np.exp(x)) if log and xs[i - 1] > 0 else float(x)
    return None


def cell(args):
    """One (device, scenario, n): circuits, noise statistics, designs, sweeps, Aer cross-check."""
    warnings.filterwarnings("ignore")
    dev, sc, n = args
    cal = D.calibration(dev)
    k = n // 2
    root = np.random.SeedSequence([6, D.DEVICES.index(dev), SCENARIOS.index(sc), n])
    key_ss, run_ss = root.spawn(2)
    krng = np.random.default_rng(key_ss)
    R = f2.random_subspaces(krng, K, n, k)
    keys = [C.Key(R[i], n, int(krng.integers(2**n)), int(krng.integers(2**n))) for i in range(K)]
    # streams per (key, sign): 0 ideal, 1 frame, 2 independent model, 3 effective p, 4 sources, 5 scale, 6 storage, 7 Aer
    streams = {(i, b): s.spawn(8) for (i, b), s in zip([(i, b) for i in range(K) for b in (0, 1)], run_ss.spawn(2 * K))}
    rng = lambda i, b, j: np.random.default_rng(streams[(i, b)][j])
    # Real wiring: noise-aware qubit choice (qtoken/layout.py); all-to-all: the compiler as before.
    comps, out = {}, {"circuits": [], "noise": [], "sources": [], "scale": [], "storage": [], "aer": [], "layout": []}
    for i in range(K):
        for b in (0, 1):
            qc = C.token_circuit(R[i], n, keys[i].s, keys[i].s2, b)
            c = L.choose(cal, qc, sc, seed=100 + i, level=LEVEL[sc])
            comps[(i, b)] = c
            if sc == "device":
                base = C.Compiled(cal, qc, sc, seed=100 + i, level=LEVEL[sc])
                ro = lambda x: float(np.mean([L.ro_err(cal, x.phys[q]) for q, _ in x.meas]))
                out["layout"].append([dev, sc, n, i, b, base.n2q, ro(base), L.no_error_probability(base),
                                      c.layout_source, c.n2q, ro(c), c.score])
    tag = [dev, sc, n]

    for b in (0, 1):
        cs = [comps[(i, b)] for i in range(K)]
        out["circuits"].append(tag + [b, np.mean([c.m for c in cs]), np.mean([c.n2q for c in cs]),
                                      np.mean([c.n1q for c in cs]), 1e6 * np.mean([c.duration for c in cs])])

    # ---- exact error patterns at storage time 0, and the independent model with the same marginals
    E, us = {}, {}
    for b in (0, 1):
        per = {f: [] for f in ("p", "pmin", "pmax", "disp", "cmean", "cmax")}
        acc, acc_ind, wt = {t: [] for t in TS}, {t: [] for t in TS}, {t: [] for t in TS}
        us[b] = []
        for i in range(K):
            ideal = keys[i].ideal(rng(i, b, 0), b, SHOTS)
            e = C.frame_run(comps[(i, b)], [0.0], SHOTS, rng(i, b, 1), ideal)[0.0]
            E[(i, b)] = e
            B = bits(e, n)
            p = B.mean(0)
            w = B.sum(1)
            v = p * (1 - p)
            cov = B.T @ B / SHOTS - np.outer(p, p)
            sd = np.sqrt(np.maximum(v, 1e-300))
            corr = (cov / np.outer(sd, sd))[~np.eye(n, dtype=bool) & (np.outer(v, v) > 0)]
            per["p"].append(p.mean()), per["pmin"].append(p.min()), per["pmax"].append(p.max())
            per["disp"].append(w.var() / v.sum() if v.sum() > 0 else 1.0)
            per["cmean"].append(corr.mean() if corr.size else 0.0), per["cmax"].append(np.abs(corr).max() if corr.size else 0.0)
            ind = pack(rng(i, b, 2).random((SHOTS, n)) < p)
            d = C.coset_distance(e, keys[i].checks(b), n, max(TS))
            di = C.coset_distance(ind, keys[i].checks(b), n, max(TS))
            for t in TS:
                acc[t].append(np.mean(d <= t)), acc_ind[t].append(np.mean(di <= t)), wt[t].append(np.mean(w <= t))
            us[b].append(rng(i, b, 3).random((SHOTS_SCAN, n)))
        pbar = float(np.mean(per["p"]))
        for t in TS:
            a, lo, hi = mean_ci(acc[t])
            ai = float(np.mean(acc_ind[t]))
            pe_bound = brentq(lambda q: binom.cdf(t, n, q) - a, 1e-9, 0.5) if binom.cdf(t, n, 0.5) < a < 1 else ""
            pe_iid = iid_effective_p(us[b], keys, b, t, n, a) if t <= 2 else ""
            out["noise"].append(tag + [b, t, pbar, np.mean(per["pmin"]), np.mean(per["pmax"]), np.mean(per["disp"]),
                                       np.mean(per["cmean"]), np.mean(per["cmax"]), a, lo, hi, ai, a - ai,
                                       (1 - a) / (1 - ai) if ai < 1 else "", float(np.mean(wt[t])),
                                       binom.cdf(t, n, pbar), pe_bound, pe_iid])

    if n in DESIGNS:
        t = DESIGNS[n]
        # ---- which noise source does the damage
        kinds = ("readout", "2q", "1q", "idle")
        for b in (0, 1):
            for only in kinds:
                a, ps = [], []
                for i in range(K_SCAN):
                    c = comps[(i, b)].without(tuple(x for x in kinds if x != only))
                    r = rng(i, b, 4)
                    e = C.frame_run(c, [0.0], SHOTS_SCAN, r, keys[i].ideal(r, b, SHOTS_SCAN))[0.0]
                    a.append(np.mean(C.coset_distance(e, keys[i].checks(b), n, t) <= t))
                    ps.append(np.bitwise_count(e).mean() / n)
                out["sources"].append(tag + [b, t, only, np.mean(ps), np.mean(a)])
        # ---- how much better must the hardware be? all gate, idle and readout errors x factor
        for lam in SCALES:
            a = {}
            for b in (0, 1):
                vals = []
                for i in range(K_SCAN):
                    r = rng(i, b, 5)  # the same random numbers for every factor
                    ideal = keys[i].ideal(r, b, SHOTS_SCAN)
                    e = C.frame_run(comps[(i, b)].scaled(lam), [0.0], SHOTS_SCAN, r, ideal)[0.0]
                    vals.append(np.mean(C.coset_distance(e, keys[i].checks(b), n, t) <= t))
                a[b] = mean_ci(vals)
            out["scale"].append(tag + [t, lam, a[0][0], a[1][0], min(a[0][0], a[1][0]), min(a[0][1], a[1][1])])
        # ---- storage: honest success against storage time, for several hardware-improvement factors
        for lam in STORE_SCALES:
            curves = {}
            for b in (0, 1):
                vals = np.zeros((K_SCAN, len(TAUS)))
                for i in range(K_SCAN):
                    r = rng(i, b, 6)
                    ideal = keys[i].ideal(r, b, SHOTS_SCAN)
                    es = C.frame_run(comps[(i, b)].scaled(lam), TAUS, SHOTS_SCAN, r, ideal)
                    vals[i] = [np.mean(C.coset_distance(es[tau], keys[i].checks(b), n, t) <= t) for tau in TAUS]
                curves[b] = vals.mean(0)
            for j, tau in enumerate(TAUS):
                out["storage"].append(tag + [t, lam, tau, curves[0][j], curves[1][j], min(curves[0][j], curves[1][j])])

    # ---- Aer stabilizer method on the same compiled circuits (key 0), against the frame sampler
    t = DESIGNS.get(n, 1)
    shots = 4000 if (sc == "all-to-all" or n <= 16) else 1000
    taus = (0.0, 2e-5) if (sc == "all-to-all" and n in DESIGNS) else (0.0,)
    for b in (0, 1):
        for tau in taus:
            obs = C.run_aer(comps[(0, b)], tau, shots, seed=int(root.generate_state(1)[0]) + b)
            da = C.coset_distance(obs ^ np.uint64(keys[0].shift(b)), keys[0].checks(b), n, 4)
            if tau == 0:
                ef = E[(0, b)]
            else:  # Aer cannot do amplitude damping: compare with the twirled storage channel
                r = rng(0, b, 7)
                ef = C.frame_run(comps[(0, b)], [tau], SHOTS, r, keys[0].ideal(r, b, SHOTS), exact_storage=False)[tau]
            dfm = C.coset_distance(ef, keys[0].checks(b), n, 4)
            pa, pf = np.mean(da <= t), np.mean(dfm <= t)
            z = (pa - pf) / np.sqrt(pa * (1 - pa) / shots + pf * (1 - pf) / len(dfm) + 1e-300)
            ha, hf = np.bincount(da, minlength=6)[:6] / shots, np.bincount(dfm, minlength=6)[:6] / len(dfm)
            out["aer"].append(tag + [b, t, tau, shots, len(dfm), pa, pf, z, 0.5 * np.abs(ha - hf).sum()])
    return out


# ------------------------------------------------------------ small n: exact density matrices ---------


def twirl_job(args):
    """Exact (non-Pauli) channels against their Pauli twirl, density matrix, plus the frame sampler."""
    warnings.filterwarnings("ignore")
    dev, sc, n = args
    cal = D.calibration(dev)
    seed = [66, D.DEVICES.index(dev), SCENARIOS.index(sc), n]
    krng = np.random.default_rng(seed)
    rows = []
    for i in range(4):
        R = f2.random_subspaces(krng, 1, n, n // 2)[0]
        key = C.Key(R, n, int(krng.integers(2**n)), int(krng.integers(2**n)))
        for b in (0, 1):
            comp = C.Compiled(cal, C.token_circuit(R, n, key.s, key.s2, b), sc, seed=200 + i, level=LEVEL[sc])
            if comp.m > 10:
                continue
            r = np.random.default_rng(seed + [i, b])
            es = C.frame_run(comp, (0.0, 1e-5, 1e-4), 100000, r, key.ideal(r, b, 100000))
            for tau in (0.0, 1e-5, 1e-4):
                Pe, Pt = C.exact_token_probs(comp, tau, True), C.exact_token_probs(comp, tau, False)
                for t in (0, 1):
                    ae, at = C.accept_from_probs(Pe, key, b, t), C.accept_from_probs(Pt, key, b, t)
                    af = np.mean(C.coset_distance(es[tau], key.checks(b), n, t) <= t)
                    rows.append([dev, sc, n, i, b, comp.m, tau, t, ae, at, at - ae, af, af - ae])
    return {"twirl": rows}


def attack_success(P, key, n, t):
    """P over 2n bits: token bits y (low), helper bits x (high). Win if both strings are accepted."""
    j = np.arange(len(P), dtype=np.uint64)
    y, x = j & np.uint64(2**n - 1), j >> np.uint64(n)
    dx = C.coset_distance(x ^ np.uint64(key.s), key.checks(0), n, t)
    dy = C.coset_distance(y ^ np.uint64(key.s2), key.checks(1), n, t)
    return float(P[(dx <= t) & (dy <= t)].sum())


def perfect_attacker_probs(comp, n, fid, tau, exact):
    """Noisy (or noiseless) token from comp, then a NOISELESS attacker: helpers in fid, CNOT token -> helper,
    H on the token qubit. Exact probabilities over (token bits y, helper bits x), index y + 2^n x."""
    order = [q for q, c in sorted(comp.meas, key=lambda qc: qc[1])]
    qc = QuantumCircuit(comp.m + n, n)
    qc.compose(C.aer_circuit(comp, tau, exact, measure=False), qubits=range(comp.m), clbits=range(n), inplace=True)
    helpers = list(range(comp.m, comp.m + n))
    prep = QuantumCircuit(n)
    prep.append(StatePreparation(fid), range(n))
    qc.compose(transpile(prep, basis_gates=["u", "cx"], optimization_level=0), qubits=helpers, inplace=True)
    for q, h in zip(order, helpers):
        qc.cx(q, h)
        qc.h(q)
    return C.exact_probs(qc, order + helpers)


def attack_job(args):
    """The optimal Stage 3 attack (helper qubits in |0..0>+|+..+>, then Bell measurements), small n."""
    warnings.filterwarnings("ignore")
    dev, n = args
    cal = D.calibration(dev)
    sc = "all-to-all"
    root = np.random.SeedSequence([666, D.DEVICES.index(dev), n])
    krng = np.random.default_rng(root)
    fid = optimal_fiducial(n)
    keys = []
    for rows in f2.all_subspaces(n, n // 2):
        if n == 2:  # every coset of A and of A-perp
            keys += [C.Key(np.array(rows, np.uint64), n, s, s2) for s in range(4) for s2 in range(4)]
        else:
            keys.append(C.Key(np.array(rows, np.uint64), n, int(krng.integers(2**n)), int(krng.integers(2**n))))
    res = {}
    for i, key in enumerate(keys):
        tok = C.Compiled(cal, C.token_circuit(key.basis, n, key.s, key.s2, 0), sc, seed=300 + i)
        for variant, tau, exact in (("noiseless", 0.0, True), ("noisy token, perfect attacker", 0.0, True),
                                    ("noisy token, perfect attacker (twirled)", 0.0, False),
                                    ("noisy token stored 20 us, perfect attacker", 2e-5, True)):
            comp = tok.without(("1q", "2q", "idle", "readout")) if variant == "noiseless" else tok
            P = perfect_attacker_probs(comp, n, fid, tau, exact)
            for t in (0, 1):
                res.setdefault((variant, t), []).append(attack_success(P, key, n, t))
        # attacker on the same noisy hardware: compile token AND attack together
        qc = C.prep_circuit(key.basis, n, key.s, key.s2)
        full = QuantumCircuit(2 * n, 2 * n)
        full.compose(qc, qubits=range(n), clbits=range(n), inplace=True)
        full.barrier()
        full.append(StatePreparation(fid), range(n, 2 * n))
        for q in range(n):
            full.cx(q, n + q)
            full.h(q)
        full.measure(range(2 * n), range(2 * n))
        comp = C.Compiled(cal, full, sc, seed=400 + i)
        P = C.exact_token_probs(comp, 0.0, True)
        for t in (0, 1):
            res.setdefault(("noisy token, attacker on the same noisy device", t), []).append(attack_success(P, key, n, t))
    rows = []
    for (variant, t), v in res.items():
        rows.append([dev, sc, n, t, variant, len(v), float(np.mean(v)), coset_optimal_attack(n) if t == 0 else ""])
    return {"attack": rows}


class timed:
    """Wrap a job so it also reports how long it took (picklable, for the process pool)."""

    def __init__(self, f):
        self.f = f

    def __call__(self, a):
        import time
        t0 = time.time()
        out = self.f(a)
        out["timing"] = [[self.f.__name__, *a, round(time.time() - t0, 1)]]
        return out


def main():
    jobs = [("cell", (d, s, n)) for n in sorted(NS, reverse=True) for s in reversed(SCENARIOS) for d in D.DEVICES]
    jobs += [("twirl", ("torino", "device", 4)), ("twirl", ("torino", "device", 6)), ("twirl", ("torino", "all-to-all", 8)),
             ("attack", ("torino", 2)), ("attack", ("torino", 4))]
    fn = {"cell": timed(cell), "twirl": timed(twirl_job), "attack": timed(attack_job)}
    acc = {}
    with ProcessPoolExecutor(workers()) as ex:
        futs = [ex.submit(fn[kind], a) for kind, a in jobs]
        for f in futs:
            for name, rows in f.result().items():
                acc.setdefault(name, []).extend(rows)
    srt = lambda rows: sorted(rows, key=lambda r: [str(x) for x in r[:3]] + [float(x) if isinstance(x, (int, float, np.floating)) else 0 for x in r[3:5]])

    write("stage6_calibration.csv", list(D.calibration(D.DEVICES[0]).summary()),
          [list(D.calibration(d).summary().values()) for d in D.DEVICES])
    write("stage6_circuits.csv", ["device", "scenario", "n", "sign", "qubits_used", "two_qubit_gates", "one_qubit_gates",
                                  "prep_and_measure_time_us"], srt(acc["circuits"]))
    write("stage6_noise.csv", ["device", "scenario", "n", "sign", "t", "mean_flip_rate", "lowest_bit_flip_rate",
                               "highest_bit_flip_rate", "weight_variance_ratio", "mean_pair_correlation",
                               "largest_pair_correlation", "honest_accept", "accept_ci_low", "accept_ci_high",
                               "independent_same_marginals_accept", "accept_minus_independent",
                               "failure_ratio_vs_independent", "P(at_most_t_flips)", "binomial_bound_at_mean_rate",
                               "effective_p_binomial_bound", "effective_p_independent_exact"], srt(acc["noise"]))
    write("stage6_sources.csv", ["device", "scenario", "n", "sign", "t", "only_this_noise", "mean_flip_rate",
                                 "honest_accept"], srt(acc["sources"]))
    write("stage6_scale.csv", ["device", "scenario", "n", "t", "error_factor", "accept_sign0", "accept_sign1",
                               "accept_worse_sign", "accept_worse_sign_ci_low"], srt(acc["scale"]))
    write("stage6_storage.csv", ["device", "scenario", "n", "t", "error_factor", "storage_s", "accept_sign0",
                                 "accept_sign1", "accept_worse_sign"], srt(acc["storage"]))
    write("stage6_aer_check.csv", ["device", "scenario", "n", "sign", "t", "storage_s", "aer_shots", "frame_shots",
                                   "aer_accept", "frame_accept", "z", "distance_histogram_tv"], srt(acc["aer"]))
    write("stage6_twirl_check.csv", ["device", "scenario", "n", "key", "sign", "qubits", "storage_s", "t",
                                     "exact_channels", "pauli_twirl", "twirl_minus_exact", "frame_sampler",
                                     "frame_minus_exact"], acc["twirl"])
    write("stage6_layout.csv", ["device", "scenario", "n", "key", "sign", "compiler_two_qubit_gates",
                                "compiler_mean_readout_error", "compiler_log_no_error_prob", "chosen_layout",
                                "chosen_two_qubit_gates", "chosen_mean_readout_error", "chosen_log_no_error_prob"],
          srt(acc["layout"]))
    write("stage6_attack.csv", ["device", "scenario", "n", "t", "variant", "keys", "success", "stage3_exact_optimum"],
          acc["attack"])

    # ---- summaries: do the designs meet the targets, how much better must hardware be, storage limits
    des, need, store = [], [], []
    for r in acc["noise"]:
        dev, sc, n, b, t = r[:5]
        if DESIGNS.get(n) == t:
            des.append(r[:5] + [r[5], r[11], r[12], r[13]] + [verdict(r[12], r[13], h) for h in TARGETS] + [r[19], r[20]])
    for (dev, sc, n) in {tuple(r[:3]) for r in acc["scale"]}:
        rows = sorted([r for r in acc["scale"] if tuple(r[:3]) == (dev, sc, n)], key=lambda r: r[4])
        for h in TARGETS:  # rows run from factor 0 (perfect hardware) to factor 1 (today's device)
            if rows[-1][7] >= h:
                v = "already met"
            elif rows[0][7] < h:
                v = "never (fails even with perfect gates and readout)"
            else:
                v = crossing([r[4] for r in rows], [r[7] for r in rows], h)
            need.append([dev, sc, n, DESIGNS[n], h, v, rows[-1][7]])
    for (dev, sc, n, lam) in {(r[0], r[1], r[2], r[4]) for r in acc["storage"]}:
        rows = sorted([r for r in acc["storage"] if (r[0], r[1], r[2], r[4]) == (dev, sc, n, lam)], key=lambda r: r[5])
        taus, a = [r[5] for r in rows], [r[8] for r in rows]
        for h in TARGETS:
            if a[0] < h:
                v = "fails before storage"
            else:
                x = crossing(taus, a, h, log=True)
                v = x if x is not None else f"> {taus[-1]:g}"
            store.append([dev, sc, n, DESIGNS[n], lam, h, a[0], v])
    write("stage6_designs.csv", ["device", "scenario", "n", "sign", "t", "mean_flip_rate", "honest_accept", "ci_low",
                                 "ci_high", "meets_90pct", "meets_95pct", "effective_p_binomial_bound",
                                 "effective_p_independent_exact"], srt(des))
    write("stage6_hardware_needed.csv", ["device", "scenario", "n", "t", "honest_target", "largest_error_factor_that_works",
                                         "accept_at_factor_1"], srt(need))
    write("stage6_storage_limit.csv", ["device", "scenario", "n", "t", "error_factor", "honest_target",
                                       "accept_at_storage_0", "longest_storage_s"], srt(store))

    print("Stage 6 (simulator only; offline fake backends, no account or API key)")
    for r in srt(des):
        print(f"  {r[0]:10s} {r[1]:10s} (n={r[2]}, t={r[4]}) sign {r[3]}: flip rate {r[5]:.4f}, honest {r[6]:.4f} "
              f"[{r[7]:.4f}, {r[8]:.4f}]  90%: {r[9]}, 95%: {r[10]}")
    for r in srt(need):
        print(f"  error factor needed {r[0]:10s} {r[1]:10s} (n={r[2]}, t={r[3]}) for {r[4]:.0%}: {r[5]}")
    slow = sorted(acc["timing"], key=lambda r: -r[-1])[:3]
    print("  slowest jobs (s):", "; ".join(" ".join(map(str, r)) for r in slow))
    worst = max(abs(r[10]) for r in acc["aer"]) if acc["aer"] else 0
    print(f"  Aer stabilizer vs Pauli frame: largest |z| = {worst:.2f} over {len(acc['aer'])} comparisons")


if __name__ == "__main__":
    main()
