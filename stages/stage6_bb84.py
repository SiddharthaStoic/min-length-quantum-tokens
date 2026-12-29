"""BB84 comparison on the Stage 6 simulated devices. Writes results/stage6_bb84_*.csv

SIMULATOR ONLY (offline fake backends; no account, no API key). Same noise model, compiler and
simulators as stages/stage6.py. The BB84 token has no two-qubit gates: qubit i gets X^{x_i}, then H
if theta_i = 1; sign b applies H to every qubit if b = 1, then measures. The verifier counts errors
on the positions with theta_i = b only.
"""
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator

from qtoken import bb84 as BB
from qtoken import circuits as C
from qtoken import device as D
from qtoken.parallel import workers
from stages.stage6 import SCENARIOS, TAUS, crossing, mean_ci, verdict, write

DESIGNS = [(76, 2)]  # shortest proved BB84 design for honest >= 90% (and 95%), forgery <= 1%, at p = 2%
TARGETS = (0.90, 0.95)
K, SHOTS = 12, 20000
K_SCAN, SHOTS_SCAN = 6, 5000
STORE_SCALES = (1.0, 0.0)


def bb84_circuit(x, theta, n, sign):
    qc = QuantumCircuit(n, n)
    for i in range(n):
        if (x >> i) & 1:
            qc.x(i)
        if (theta >> i) & 1:
            qc.h(i)
    qc.barrier()
    if sign:
        qc.h(range(n))
    qc.measure(range(n), range(n))
    return qc


def big_ideal(rng, x, theta, n, sign, shots):
    """n can exceed 64: return the ideal bits as a boolean array (shots, n) instead."""
    checked = np.array([((theta >> i) & 1) == sign for i in range(n)])
    xb = np.array([(x >> i) & 1 for i in range(n)], bool)
    rnd = rng.integers(0, 2, size=(shots, n)).astype(bool)
    return np.where(checked, xb, rnd), checked


def frame_errors(comp, taus, shots, rng, ideal_bits, exact_storage=True):
    """Like circuits.frame_run, but with bit arrays so that n may exceed 64. Returns {tau: (shots, n) bool}."""
    X = np.zeros((comp.m, shots), bool)
    Z = np.zeros((comp.m, shots), bool)
    cut = next(i for i, op in enumerate(comp.ops) if op[0] == "storage")
    for op in comp.ops[:cut]:
        C._apply(op, X, Z, rng, 0, comp)
    classical = exact_storage and not any(op[0] in ("gate", "err") for op in comp.ops[cut + 1:])
    out = {}
    for tau in taus:
        x, z = X.copy(), Z.copy()
        for op in comp.ops[cut:]:
            C._apply(op, x, z, rng, 0 if classical else tau, comp)
        E = np.zeros((shots, comp.n), bool)
        for q, c in comp.meas:
            ib = ideal_bits[:, c]
            seen = ib ^ x[q]
            if classical and tau > 0:
                T1, _ = comp.cal.t1t2(comp.phys[q], comp.typical)
                seen = seen & ~(rng.random(shots) < 1 - np.exp(-tau / T1))
            r = comp.readout[q]
            flip = rng.random(shots) < np.where(seen, r[1, 0], r[0, 1])
            E[:, c] = (seen ^ ib) ^ flip
        out[tau] = E
    return out


def best_qubits(cal, n):
    ok = [q for q in sorted(cal.readout) if np.isfinite(cal.T1[q]) and np.isfinite(cal.T2[q])]
    return sorted(ok, key=lambda q: (cal.readout[q][0, 1] + cal.readout[q][1, 0]) / 2)[:n]


def cell(args):
    warnings.filterwarnings("ignore")
    dev, sc, n, t = args
    cal = D.calibration(dev)
    root = np.random.SeedSequence([84, D.DEVICES.index(dev), SCENARIOS.index(sc), n])
    key_ss, run_ss = root.spawn(2)
    krng = np.random.default_rng(key_ss)
    as_int = lambda bits: sum(int(v) << i for i, v in enumerate(bits))
    keys = [(as_int(krng.integers(0, 2, n)), as_int(krng.integers(0, 2, n))) for _ in range(K)]  # (x, theta)
    streams = {(i, b): s.spawn(4) for (i, b), s in zip([(i, b) for i in range(K) for b in (0, 1)], run_ss.spawn(2 * K))}
    rng = lambda i, b, j: np.random.default_rng(streams[(i, b)][j])
    # No two-qubit gates, so the compiler has no reason to pick good qubits (it would take qubits 0..n-1).
    # On the real chip we choose the n qubits with the lowest mean readout error, as an experimenter would.
    layout = best_qubits(cal, n) if sc == "device" else None
    comps = {(i, b): C.Compiled(cal, bb84_circuit(*keys[i], n, b), sc, seed=500 + i, initial_layout=layout)
             for i in range(K) for b in (0, 1)}
    out = {"designs": [], "storage": [], "aer": [], "circuits": []}
    tag = [dev, sc, n, t]
    for b in (0, 1):
        acc, rate, disp = [], [], []
        for i in range(K):
            r = rng(i, b, 0)
            ideal, checked = big_ideal(r, *keys[i], n, b, SHOTS)
            E = frame_errors(comps[(i, b)], [0.0], SHOTS, rng(i, b, 1), ideal)[0.0][:, checked]
            w = E.sum(1)
            p = E.mean(0)
            acc.append(np.mean(w <= t))
            rate.append(p.mean())
            disp.append(w.var() / max((p * (1 - p)).sum(), 1e-300))
        a, lo, hi = mean_ci(acc)
        pr = float(np.mean(rate))
        out["designs"].append(tag + [b, pr, float(np.mean(disp)), a, lo, hi, BB.honest(n, t, pr)]
                              + [verdict(lo, hi, h) for h in TARGETS])
        out["circuits"].append(tag + [b, np.mean([comps[(i, b)].m for i in range(K)]),
                                      np.mean([comps[(i, b)].n2q for i in range(K)]),
                                      1e6 * np.mean([comps[(i, b)].duration for i in range(K)])])
    for lam in STORE_SCALES:
        curves = {}
        for b in (0, 1):
            vals = np.zeros((K_SCAN, len(TAUS)))
            for i in range(K_SCAN):
                r = rng(i, b, 2)
                ideal, checked = big_ideal(r, *keys[i], n, b, SHOTS_SCAN)
                es = frame_errors(comps[(i, b)].scaled(lam), TAUS, SHOTS_SCAN, r, ideal)
                vals[i] = [np.mean(es[tau][:, checked].sum(1) <= t) for tau in TAUS]
            curves[b] = vals.mean(0)
        for j, tau in enumerate(TAUS):
            out["storage"].append(tag + [lam, tau, curves[0][j], curves[1][j], min(curves[0][j], curves[1][j])])
    # Aer stabilizer cross-check, key 0
    shots = 4000
    for b in (0, 1):
        res = AerSimulator(method="stabilizer").run(C.aer_circuit(comps[(0, b)], 0.0), shots=shots,
                                                      noise_model=C.readout_model(comps[(0, b)]),
                                                      seed_simulator=int(root.generate_state(1)[0]) + b,
                                                      memory=True).result()
        x, th = keys[0]
        checked = np.array([((th >> i) & 1) == b for i in range(n)])
        xb = np.array([(x >> i) & 1 for i in range(n)], bool)
        obs = np.array([[ch == "1" for ch in s[::-1]] for s in res.get_memory()])
        pa = np.mean((obs[:, checked] ^ xb[checked]).sum(1) <= t)
        r = rng(0, b, 3)
        ideal, chk = big_ideal(r, x, th, n, b, SHOTS)
        pf = np.mean(frame_errors(comps[(0, b)], [0.0], SHOTS, r, ideal)[0.0][:, chk].sum(1) <= t)
        z = (pa - pf) / np.sqrt(pa * (1 - pa) / shots + pf * (1 - pf) / SHOTS + 1e-300)
        out["aer"].append(tag + [b, shots, SHOTS, pa, pf, z])
    return out


def main():
    jobs = [(d, s, n, t) for (n, t) in DESIGNS for s in SCENARIOS for d in D.DEVICES]
    acc = {}
    with ProcessPoolExecutor(workers()) as ex:
        for res in ex.map(cell, jobs):
            for k, rows in res.items():
                acc.setdefault(k, []).extend(rows)
    write("stage6_bb84_designs.csv", ["device", "scenario", "n", "t", "sign", "flip_rate_checked_bits",
                                      "weight_variance_ratio", "honest_accept", "ci_low", "ci_high",
                                      "independent_model_at_this_rate", "meets_90pct", "meets_95pct"], acc["designs"])
    write("stage6_bb84_circuits.csv", ["device", "scenario", "n", "t", "sign", "qubits_used", "two_qubit_gates",
                                       "prep_and_measure_time_us"], acc["circuits"])
    write("stage6_bb84_storage.csv", ["device", "scenario", "n", "t", "error_factor", "storage_s", "accept_sign0",
                                      "accept_sign1", "accept_worse_sign"], acc["storage"])
    write("stage6_bb84_aer_check.csv", ["device", "scenario", "n", "t", "sign", "aer_shots", "frame_shots", "aer_accept",
                                        "frame_accept", "z"], acc["aer"])
    lim = []
    for key in sorted({tuple(r[:5]) for r in acc["storage"]}):
        rows = sorted([r for r in acc["storage"] if tuple(r[:5]) == key], key=lambda r: r[5])
        taus, a = [r[5] for r in rows], [r[8] for r in rows]
        for h in TARGETS:
            v = "fails before storage" if a[0] < h else (crossing(taus, a, h, log=True) or f"> {taus[-1]:g}")
            lim.append(list(key) + [h, a[0], v])
    write("stage6_bb84_storage_limit.csv", ["device", "scenario", "n", "t", "error_factor", "honest_target",
                                            "accept_at_storage_0", "longest_storage_s"], lim)
    print("BB84 design on the simulated devices (simulator only)")
    for r in acc["designs"]:
        print(f"  {r[0]:10s} {r[1]:10s} (n={r[2]}, t={r[3]}) sign {r[4]}: checked-bit flip rate {r[5]:.4f}, "
              f"variance ratio {r[6]:.2f}, honest {r[7]:.4f} [{r[8]:.4f}, {r[9]:.4f}]  90%: {r[11]}, 95%: {r[12]}")
    for r in lim:
        if r[4] == 1.0 and r[5] == 0.9:
            print(f"  storage {r[0]} {r[1]}: {r[7]}")
    print(f"  Aer vs frame: largest |z| = {max(abs(r[-1]) for r in acc['aer']):.2f} over {len(acc['aer'])}")


if __name__ == "__main__":
    main()
