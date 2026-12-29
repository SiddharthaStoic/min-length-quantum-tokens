"""Noise-aware qubit choice for the real-wiring ("device") scenario.

Qiskit's default placement at optimization level 1 is noise-aware only when the circuit fits the chip
without SWAPs (VF2Layout); our fan-out circuits do not, so it falls back to SABRE, which ignores error
rates. To give the coset designs the same advantage as BB84 (whose qubits are picked by readout error),
we:
  1. grow connected regions of good qubits (finite T1/T2) from every qubit, greedily adding the
     neighbour with the lowest readout error + two-qubit gate error on the joining edge;
  2. route the circuit inside the best few regions with SABRE (several seeds);
  3. score every candidate, the compiler's own full-chip choice included, by its estimated
     probability of no error at all: the product of (1 - error) over every gate, idle and readout
     error in the compiled circuit (as in the "mapomatic" approach), and keep the best.
The compiler's own choice is always a candidate, so the result is never worse by this score.
"""
import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.transpiler import CouplingMap

REGIONS = 3          # best regions tried per size
SIZES = (0, 4)       # region sizes n + these extra qubits
SEEDS = 2            # SABRE seeds per region


def _graph(cal):
    good = {q for q in cal.readout if np.isfinite(cal.T1[q]) and np.isfinite(cal.T2[q])}
    edges = {}
    for (g, qs), e in cal.calerr.items():
        if g == cal.twoq and e is not None and e < 1 and len(qs) == 2 and qs[0] in good and qs[1] in good:
            key = tuple(sorted(qs))
            edges[key] = min(e, edges.get(key, 1.0))
    adj = {q: {} for q in good}
    for (a, b), e in edges.items():
        adj[a][b] = adj[b][a] = e
    return adj


def ro_err(cal, q):
    r = cal.readout[q]
    return (r[0, 1] + r[1, 0]) / 2


def regions(cal, size, count=REGIONS):
    """The `count` best distinct connected regions of `size` qubits, best first."""
    adj = _graph(cal)
    found = {}
    for s in adj:
        reg, cost = [s], ro_err(cal, s)
        while len(reg) < size:
            best = None
            for u in reg:
                for v, e in adj[u].items():
                    if v not in reg:
                        c = ro_err(cal, v) + e
                        if best is None or c < best[0]:
                            best = (c, v)
            if best is None:
                break
            reg.append(best[1])
            cost += best[0]
        if len(reg) == size:
            found.setdefault(frozenset(reg), cost)
    return [sorted(r) for r, _ in sorted(found.items(), key=lambda kv: kv[1])[:count]]


def _directed_edges(cal, region):
    idx = {q: i for i, q in enumerate(region)}
    tgt = cal.backend.target
    return [(idx[a], idx[b]) for (a, b) in tgt[cal.twoq] if a in idx and b in idx
            and (tgt[cal.twoq][(a, b)].error is None or tgt[cal.twoq][(a, b)].error < 1)]


def route_in_region(cal, qc, region, seed, level=1):
    """Transpile qc onto the region only, then relabel onto the chip's physical qubits."""
    cm = CouplingMap(_directed_edges(cal, region))
    small = transpile(qc, coupling_map=cm, basis_gates=[cal.twoq, "rz", "sx", "x"], optimization_level=level,
                      seed_transpiler=seed)
    big = QuantumCircuit(cal.backend.num_qubits, qc.num_clbits)
    for ins in small.data:
        qs = [region[small.find_bit(q).index] for q in ins.qubits]
        cs = [small.find_bit(c).index for c in ins.clbits]
        big.append(ins.operation, qs, cs)
    return big


def no_error_probability(comp):
    """Estimated probability that no gate, idle or readout error happens (the selection score)."""
    logp = 0.0
    for op in comp.ops:
        if op[0] == "err":
            logp += np.log(max(op[3][0], 1e-300))
    for q, r in comp.readout.items():
        logp += np.log(1 - (r[0, 1] + r[1, 0]) / 2)
    return logp


def choose(cal, qc, scenario, seed, level=1, compiled_cls=None, **kw):
    """Compiled circuit with the best score among the compiler's own choice and region-routed candidates."""
    from qtoken.circuits import Compiled
    cls = compiled_cls or Compiled
    best = cls(cal, qc, scenario, seed, level=level, **kw)
    best.layout_source = "compiler"
    best.score = no_error_probability(best)
    if scenario != "device":
        return best
    n = qc.num_qubits
    for extra in SIZES:
        for r, reg in enumerate(regions(cal, n + extra)):
            for s in range(SEEDS):
                tq = route_in_region(cal, qc, reg, seed=1000 * seed + 10 * r + s, level=level)
                c = cls(cal, qc, scenario, seed, level=level, pretranspiled=tq, **kw)
                c.score = no_error_probability(c)
                if c.score > best.score:
                    c.layout_source = f"region n+{extra} #{r + 1}"
                    best = c
    return best
