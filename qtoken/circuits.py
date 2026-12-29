"""Stage 6: coset-token circuits, compiled to a device, with explicit noise, run two independent ways.

Preparation of |A_{s,s'}> from a reduced basis of A (each row's lowest set bit is its pivot):
    H on every pivot qubit, then CNOT pivot -> j for every other 1 in that row, then X^s, then Z^{s'}.
(The pivots carry free coefficients c_i; CNOTs copy them into the non-pivot bits, giving sum_c |sum c_i r_i>.)
Honest measurement: sign 0 measures directly; sign 1 applies H to every qubit first.
A barrier marks the storage period between preparation and measurement.

Two simulators of the SAME compiled, noisy circuit:
  * run_aer: Qiskit Aer, stabilizer method (or density matrix, for the exact non-Pauli channels);
  * frame_run: an independent Pauli-frame sampler written here, which also returns each shot's
    exact error pattern (Aer only returns the measured string).
"""
import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.circuit.library import RZGate
from qiskit.quantum_info import Clifford, Pauli
from qiskit_aer import AerSimulator
from qiskit_aer.noise import NoiseModel, ReadoutError, pauli_error

from . import device as dev
from . import f2
from .tolerant import ball, perp_basis, syndrome

PIVOT = lambda r: (int(r) & -int(r)).bit_length() - 1


def fanout_layers(edges):
    """Greedy parallel layers: no qubit twice in one layer."""
    layers, left = [], list(edges)
    while left:
        used, layer, rest = set(), [], []
        for c, t in left:
            if c in used or t in used:
                rest.append((c, t))
            else:
                layer.append((c, t))
                used |= {c, t}
        layers.append(layer)
        left = rest
    return layers


def prep_circuit(basis, n, s, s2):
    qc = QuantumCircuit(n, n)
    rows = [int(r) for r in basis]
    piv = [PIVOT(r) for r in rows]
    for p in piv:
        qc.h(p)
    edges = [(p, j) for r, p in zip(rows, piv) for j in range(n) if (r >> j) & 1 and j != p]
    for layer in fanout_layers(edges):
        for c, t in layer:
            qc.cx(c, t)
    for j in range(n):
        if (s >> j) & 1:
            qc.x(j)
    for j in range(n):
        if (s2 >> j) & 1:
            qc.z(j)
    return qc


def token_circuit(basis, n, s, s2, sign):
    qc = prep_circuit(basis, n, s, s2)
    qc.barrier()  # storage happens here
    if sign:
        qc.h(range(n))
    qc.measure(range(n), range(n))
    return qc


class Compiled:
    """A compiled token circuit as a list of operations with explicit noise.

    ops entries:  ("gate", operation, qubits) | ("err", qubits, labels, probs, exact, kind) | ("storage",)
    kind is "1q", "2q" (gate errors) or "idle". `scaled` multiplies chosen error rates by a factor.
    Qubits are compact indices 0..m-1; phys[i] is the physical qubit. meas = [(qubit, clbit)].
    Timing: as soon as possible; a qubit's clock starts at its first gate (|0> does not decay).
    """

    def __init__(self, cal, qc, scenario, seed, level=1, stabilizer_only=False, initial_layout=None,
                 pretranspiled=None):
        typical = scenario == "all-to-all"
        if pretranspiled is not None:  # already routed onto the chip (see qtoken/layout.py)
            tq = pretranspiled
        elif typical:
            tq = transpile(qc, basis_gates=[cal.twoq, "rz", "sx", "x"], optimization_level=level, seed_transpiler=seed)
        else:
            tq = transpile(qc, backend=cal.backend, optimization_level=level, seed_transpiler=seed,
                           initial_layout=initial_layout)
        self.tq = tq
        used = sorted({tq.find_bit(q).index for ins in tq.data for q in ins.qubits if ins.operation.name != "barrier"})
        cmap = {p: i for i, p in enumerate(used)}
        self.cal, self.scenario, self.typical, self.n, self.m, self.phys = cal, scenario, typical, qc.num_clbits, len(used), used
        self.ops, self.meas, self.n2q, self.n1q = [], [], 0, 0
        clock = {}
        T = lambda i: cal.t1t2(used[i], typical)

        def idle_to(i, t):
            if i in clock and t > clock[i] + 1e-15:
                gap = t - clock[i]
                T1, T2 = T(i)
                self.ops.append(("err", (i,), *dev.idle_twirl(T1, T2, gap), ("idle", T1, T2, gap), "idle"))
            clock[i] = t

        for ins in tq.data:
            name = ins.operation.name
            ph = tuple(tq.find_bit(q).index for q in ins.qubits)
            qs = tuple(cmap[p] for p in ph if p in cmap)
            if name == "barrier":
                t0 = max(clock.values())
                for i in list(clock):
                    idle_to(i, t0)
                self.ops.append(("storage",))
                continue
            if name == "measure":
                self.meas.append((qs[0], tq.find_bit(ins.clbits[0]).index))
                continue
            start = max([clock[i] for i in qs if i in clock], default=0.0)
            for i in qs:
                if i in clock:
                    idle_to(i, start)
                else:
                    clock[i] = start
            if name == "rz":  # must be a Clifford angle (a multiple of pi/2) for the stabilizer simulators
                q4 = float(ins.operation.params[0]) / (np.pi / 2)
                if abs(q4 - round(q4)) > 1e-9 and stabilizer_only:
                    raise ValueError(f"non-Clifford rz({ins.operation.params[0]})")
                if abs(q4 - round(q4)) <= 1e-9:
                    self.ops.append(("gate", RZGate(round(q4) * np.pi / 2), qs))
                else:
                    self.ops.append(("gate", ins.operation, qs))
                continue
            self.ops.append(("gate", ins.operation, qs))
            order, exact, labels, probs = cal.gate_error(name, ph, typical)
            eq = qs if order is None or order == ph else qs[::-1]
            self.ops.append(("err", eq, labels, probs, exact, "2q" if len(qs) == 2 else "1q"))
            d = cal.duration(name, ph, typical)
            for i in qs:
                clock[i] = start + d
            self.n2q += len(qs) == 2
            self.n1q += len(qs) == 1
        t_end = max(clock.values())
        for q, _ in self.meas:  # everyone is read out together at the end
            idle_to(q, t_end)
        self.duration = t_end
        self.readout = {q: cal.readout_matrix(self.phys[q], typical) for q, _ in self.meas}

    def without(self, kinds):
        """A copy with every error of the given kinds removed (exact channels kept for the rest)."""
        import copy
        c = copy.copy(self)
        c.ops = [op for op in self.ops if not (op[0] == "err" and op[5] in kinds)]
        if "readout" in kinds:
            c.readout = {q: np.eye(2) for q in self.readout}
        return c

    def scaled(self, factor, kinds=("1q", "2q", "idle", "readout")):
        """A copy with the chosen error rates multiplied by factor (0 removes them). Storage is unchanged."""
        import copy
        c = copy.copy(self)
        c.ops = []
        for op in self.ops:
            if op[0] == "err" and op[5] in kinds:
                p = op[3] * factor
                p[0] = 1 - p[1:].sum()
                op = (*op[:3], p, None, op[5])
            c.ops.append(op)
        if "readout" in kinds:
            c.readout = {q: np.array([[1 - factor * r[0, 1], factor * r[0, 1]], [factor * r[1, 0], 1 - factor * r[1, 0]]])
                         for q, r in self.readout.items()}
        return c

    def storage_error(self, q, tau, exact=False):
        T1, T2 = self.cal.t1t2(self.phys[q], self.typical)
        return dev.idle_exact(T1, T2, tau) if exact else dev.idle_twirl(T1, T2, tau)


# ---------------------------------------------------------------- Aer --------------------------------


def aer_circuit(comp, tau, exact=False, measure=True):
    qc = QuantumCircuit(comp.m, comp.n)
    for op in comp.ops:
        if op[0] == "gate":
            qc.append(op[1], op[2])
        elif op[0] == "err":
            _, qs, labels, probs, ex, _ = op
            if exact:
                assert ex is not None, "exact channels are not available for a scaled copy"
                qc.append(dev.idle_exact(*ex[1:]) if isinstance(ex, tuple) else ex, qs)
            else:
                keep = probs > 1e-15
                qc.append(pauli_error([(l, float(p)) for l, p, k in zip(labels, probs, keep) if k]), qs)
        elif op[0] == "storage" and tau > 0:
            for q in range(comp.m):
                if exact:
                    qc.append(comp.storage_error(q, tau, True), [q])
                else:
                    labels, probs = comp.storage_error(q, tau)
                    qc.append(pauli_error(list(zip(labels, map(float, probs)))), [q])
    if measure:
        for q, c in comp.meas:
            qc.measure(q, c)
    return qc


def readout_model(comp):
    nm = NoiseModel()
    for q, _ in comp.meas:
        nm.add_readout_error(ReadoutError(comp.readout[q]), [q])
    return nm


def run_aer(comp, tau, shots, seed):
    """Measured strings (bit c = clbit c), Aer stabilizer method, twirled (Pauli) noise."""
    sim = AerSimulator(method="stabilizer")
    res = sim.run(aer_circuit(comp, tau), shots=shots, noise_model=readout_model(comp), seed_simulator=seed,
                  memory=True).result()
    return np.array([int(b, 2) for b in res.get_memory()], dtype=np.uint64)


# ---------------------------------------------------------------- Pauli frame -------------------------

_TAB = {}


def _tableau(operation):
    key = (operation.name, tuple(round(float(p), 9) for p in operation.params))
    if key not in _TAB:
        _TAB[key] = Clifford(operation).tableau[:, :-1].astype(np.int64)
    return _TAB[key]


_BITS = {}


def _paulibits(labels):
    key = tuple(labels)
    if key not in _BITS:
        P = [Pauli(l) for l in labels]
        _BITS[key] = np.array([p.x for p in P], bool), np.array([p.z for p in P], bool)
    return _BITS[key]


def _apply(op, X, Z, rng, storage_tau, comp):
    """Update the Pauli frame. X, Z have shape (qubits, shots): row q = qubit q over all shots.
    Native gates use their conjugation rules directly (phases do not matter for bit flips):
    S: X -> Y (z ^= x);  SX: Z -> Y (x ^= z);  X, Z: nothing;  CZ: X_a -> X_a Z_b."""
    if op[0] == "gate":
        g, qs = op[1], op[2]
        name = g.name
        if name == "rz":
            if round(float(g.params[0]) / (np.pi / 2)) % 2:
                Z[qs[0]] ^= X[qs[0]]
        elif name in ("sx", "sxdg"):
            X[qs[0]] ^= Z[qs[0]]
        elif name in ("x", "z", "y", "id"):
            pass
        elif name == "cz":
            a, b = qs
            Z[a] ^= X[b]
            Z[b] ^= X[a]
        else:  # anything else (e.g. ECR): use its Clifford tableau
            q = list(qs)
            T = _tableau(g)
            v = np.concatenate([X[q], Z[q]], axis=0).T.astype(np.int64)
            w = ((v @ T) & 1).astype(bool).T
            X[q], Z[q] = w[: len(q)], w[len(q):]
    elif op[0] == "err":
        _, qs, labels, probs = op[:4]
        hit = np.flatnonzero(rng.random(X.shape[1]) < 1 - probs[0])
        if len(hit):
            rest = probs[1:] / probs[1:].sum()
            idx = 1 + np.minimum(np.searchsorted(np.cumsum(rest), rng.random(len(hit))), len(rest) - 1)
            bx, bz = _paulibits(labels)
            for j, q in enumerate(qs):
                X[q, hit] ^= bx[idx, j]
                Z[q, hit] ^= bz[idx, j]
    elif op[0] == "storage" and storage_tau > 0:
        for q in range(comp.m):
            labels, probs = comp.storage_error(q, storage_tau)
            _apply(("err", (q,), labels, probs), X, Z, rng, 0, comp)


def frame_run(comp, taus, shots, rng, ideal, exact_storage=True):
    """Exact error patterns e = measured XOR ideal, for each storage time in taus.

    ideal: (shots,) uint64 noiseless outcomes (uniform on the coset); needed because readout
    errors (and amplitude damping) are asymmetric. The part before storage is simulated once.

    Storage. If nothing but measurement follows storage (sign 0), relaxation followed by a
    computational-basis measurement is exactly a classical channel: a 1 decays to 0 with
    probability 1 - exp(-tau/T1); dephasing does not matter. This is used when exact_storage.
    Otherwise (sign 1: H then measure, i.e. an X-basis measurement) the Pauli twirl is used, which
    gives exactly the same X-basis statistics as relaxation (both shrink X by e^{-tau/T2})."""
    X = np.zeros((comp.m, shots), bool)
    Z = np.zeros((comp.m, shots), bool)
    cut = next(i for i, op in enumerate(comp.ops) if op[0] == "storage")
    for op in comp.ops[:cut]:
        _apply(op, X, Z, rng, 0, comp)
    classical = exact_storage and not any(op[0] in ("gate", "err") for op in comp.ops[cut + 1:])
    out = {}
    for tau in taus:
        x, z = X.copy(), Z.copy()
        for op in comp.ops[cut:]:
            _apply(op, x, z, rng, 0 if classical else tau, comp)
        e = np.zeros(shots, np.uint64)
        for q, c in comp.meas:
            ib = ((ideal >> np.uint64(c)) & np.uint64(1)).astype(bool)
            seen = ib ^ x[q]
            if classical and tau > 0:
                T1, _ = comp.cal.t1t2(comp.phys[q], comp.typical)
                seen = seen & ~(rng.random(shots) < 1 - np.exp(-tau / T1))
            r = comp.readout[q]
            flip = rng.random(shots) < np.where(seen, r[1, 0], r[0, 1])
            e |= ((seen ^ ib) ^ flip).astype(np.uint64) << np.uint64(c)
        out[tau] = e
    return out


# ---------------------------------------------------------------- decoding ----------------------------


class Key:
    """One token key (A, s, s') and what the verifier needs for each sign."""

    def __init__(self, basis, n, s, s2):
        self.basis, self.n, self.s, self.s2 = basis, n, int(s), int(s2)
        self.perp = perp_basis(basis, n)

    def checks(self, sign):
        """Parity checks of the accepted coset: A+s is cut out by A-perp, A-perp+s' by A."""
        return self.perp if sign == 0 else np.asarray(self.basis, np.uint64)

    def shift(self, sign):
        return self.s if sign == 0 else self.s2

    def ideal(self, rng, sign, shots):
        R = np.repeat(np.asarray(self.basis, np.uint64)[None, :], shots, axis=0)
        if sign == 0:
            return f2.sample_span(rng, R) ^ np.uint64(self.s)
        return f2.sample_perp(rng, R, self.n) ^ np.uint64(self.s2)


def coset_distance(err_or_shifted, checks, n, wmax):
    """Distance from the coset, capped at wmax+1: smallest weight w with a weight-w string of the same
    syndrome. Input is either the error e or (measured XOR shift); both have the same syndrome."""
    syn = syndrome(np.asarray(err_or_shifted, np.uint64), checks)
    dist = np.full(len(syn), wmax + 1)
    for w in range(wmax, -1, -1):
        hit = np.isin(syn, np.unique(syndrome(ball(n, w), checks)))
        dist[hit] = w
    return dist


# ---------------------------------------------------------------- exact (density matrix), small n -----


def apply_readout(P, mats):
    """P: probabilities over n bits (bit c = clbit c); mats[c][true, read]. Returns read-out probabilities."""
    n = len(mats)
    T = P.reshape([2] * n)
    for c, M in enumerate(mats):
        ax = n - 1 - c
        T = np.moveaxis(np.tensordot(T, M, axes=([ax], [0])), -1, ax)
    return T.reshape(-1)


def exact_probs(qc, qubits):
    """Exact outcome probabilities of the listed qubits (qubits[0] = least significant bit)."""
    qc = qc.copy()
    qc.save_probabilities(qubits=list(qubits))
    res = AerSimulator(method="density_matrix").run(qc, shots=1).result()
    return np.asarray(res.data()["probabilities"])


def exact_token_probs(comp, tau, exact=True, readout=True):
    order = [q for q, c in sorted(comp.meas, key=lambda qc: qc[1])]
    P = exact_probs(aer_circuit(comp, tau, exact, measure=False), order)
    return apply_readout(P, [comp.readout[q] for q in order]) if readout else P


def accept_from_probs(P, key, sign, t):
    x = np.arange(len(P), dtype=np.uint64)
    d = coset_distance(x ^ np.uint64(key.shift(sign)), key.checks(sign), key.n, t)
    return float(P[d <= t].sum())
