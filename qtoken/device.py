"""Stage 6: device calibration and noise channels from OFFLINE fake backends.

The fake backends are calibration snapshots (JSON files) shipped inside qiskit-ibm-runtime.
Nothing here contacts IBM: no account, no network, no API key.

Noise channels, per operation:
  * gate errors: Aer's published device model (qiskit_aer.noise.device.basic_device_gate_errors,
    the same errors NoiseModel.from_backend uses: thermal relaxation during the gate, then
    depolarizing noise to match the calibrated gate error);
  * idle errors: thermal relaxation (amplitude damping + dephasing) with the qubit's T1, T2;
  * readout errors: the calibrated, asymmetric P(read 1 | 0) and P(read 0 | 1).
Thermal relaxation is not a Pauli channel. For the stabilizer simulator every channel is replaced by
its PAULI TWIRL (`twirl`): the Pauli channel with the same diagonal Pauli transfer matrix.
"""
import itertools
from functools import lru_cache
from math import exp

import numpy as np
from qiskit.quantum_info import Kraus, Pauli
from qiskit_aer.noise import thermal_relaxation_error
from qiskit_aer.noise.device.models import basic_device_gate_errors, basic_device_readout_errors

DEVICES = ("torino", "kingston", "sherbrooke")


def fake_backend(name):
    from qiskit_ibm_runtime import fake_provider as fp
    return {"torino": fp.FakeTorino, "kingston": fp.FakeKingston, "sherbrooke": fp.FakeSherbrooke}[name]()


def pauli_labels(m):
    return ["".join(p) for p in itertools.product("IXYZ", repeat=m)]


def twirl(error):
    """Pauli twirl of a channel: p(P) = sum over Kraus K of |tr(P K)|^2 / d^2.
    Returns (labels, probabilities); labels use Qiskit order (last character = first qubit)."""
    K = Kraus(error.to_quantumchannel()).data
    m = error.num_qubits
    d = 2**m
    labels = pauli_labels(m)
    p = np.array([sum(abs(np.trace(Pauli(l).to_matrix().conj().T @ k)) ** 2 for k in K) for l in labels]) / d**2
    p = np.clip(p.real, 0, None)
    return labels, p / p.sum()


def idle_twirl(T1, T2, t):
    """Pauli twirl of thermal relaxation for time t (zero temperature), labels I, X, Y, Z.
    px = py = (1 - e^{-t/T1})/4,  pz = (1 - 2 e^{-t/T2} + e^{-t/T1})/4.  T2 is capped at 2 T1."""
    T2 = min(T2, 2 * T1)
    px = (1 - exp(-t / T1)) / 4
    pz = (1 - 2 * exp(-t / T2) + exp(-t / T1)) / 4
    return ["I", "X", "Y", "Z"], np.array([1 - 2 * px - pz, px, px, pz])


def idle_exact(T1, T2, t):
    return thermal_relaxation_error(T1, min(T2, 2 * T1), t)


class Calibration:
    """Per-qubit and per-pair numbers of one fake backend, plus a 'typical qubit' (median) model."""

    def __init__(self, name):
        self.name = name
        self.backend = b = fake_backend(name)
        tgt = b.target
        props = b.properties()
        self.date = str(props.last_update_date)
        self.twoq = "cz" if "cz" in tgt.operation_names else "ecr"
        self.gates = ("sx", "x", self.twoq)
        self.exact = {(g, tuple(q)): e for g, q, e in basic_device_gate_errors(target=tgt) if g in self.gates}
        self.dur = {(g, q): tgt[g][q].duration for g in self.gates for q in tgt[g] if tgt[g][q] is not None}
        self.readout = {q[0]: np.asarray(e.probabilities) for q, e in basic_device_readout_errors(properties=props)}
        self.T1 = np.array([qp.t1 for qp in tgt.qubit_properties], float)
        self.T2 = np.array([qp.t2 for qp in tgt.qubit_properties], float)
        self.calerr = {(g, q): tgt[g][q].error for g in self.gates for q in tgt[g] if tgt[g][q] is not None}
        self._twirl = {}
        # the typical qubit / pair: the one whose calibrated error is the median of its kind
        self.median_key = {}
        for g in self.gates:
            ks = sorted((v, k) for (gg, k), v in self.calerr.items() if gg == g and v is not None and v < 1)
            self.median_key[g] = ks[len(ks) // 2][1]
        self.median_T1, self.median_T2 = float(np.nanmedian(self.T1)), float(np.nanmedian(self.T2))
        self.missing_T = int(np.sum(~np.isfinite(self.T1) | ~np.isfinite(self.T2)))
        ro = np.array([self.readout[q] for q in sorted(self.readout)])
        self.median_readout = np.array([[1 - np.median(ro[:, 0, 1]), np.median(ro[:, 0, 1])],
                                        [np.median(ro[:, 1, 0]), 1 - np.median(ro[:, 1, 0])]])

    def gate_error(self, g, qubits, typical=False):
        """(qubit order of the error, exact QuantumError, twirled labels, twirled probs)."""
        key = (g, self.median_key[g]) if typical else (g, tuple(qubits))
        if key not in self.exact and len(key[1]) == 2:
            key = (g, key[1][::-1])
        if key not in self._twirl:
            self._twirl[key] = twirl(self.exact[key])
        order = key[1] if not typical else None
        return order, self.exact[key], *self._twirl[key]

    def duration(self, g, qubits, typical=False):
        if g == "rz":
            return 0.0
        key = (g, self.median_key[g]) if typical else (g, tuple(qubits))
        if key not in self.dur and len(key[1]) == 2:
            key = (g, key[1][::-1])
        return self.dur[key]

    def t1t2(self, q, typical=False):
        """T1, T2 in seconds. A qubit with no calibrated value gets the device median (counted in summary)."""
        if typical or not (np.isfinite(self.T1[q]) and np.isfinite(self.T2[q])):
            return self.median_T1, self.median_T2
        return float(self.T1[q]), float(self.T2[q])

    def readout_matrix(self, q, typical=False):
        return self.median_readout if typical else self.readout[q]

    def summary(self):
        ro = np.array([self.readout[q] for q in sorted(self.readout)])
        e1 = [v for (g, _), v in self.calerr.items() if g == "sx" and v is not None]
        e2 = [v for (g, _), v in self.calerr.items() if g == self.twoq and v is not None and v < 1]
        d2 = [v for (g, _), v in self.dur.items() if g == self.twoq]
        return {
            "device": self.name, "calibration_date": self.date, "qubits": len(self.T1), "two_qubit_gate": self.twoq,
            "median_T1_us": 1e6 * self.median_T1, "median_T2_us": 1e6 * self.median_T2,
            "median_sx_error": float(np.median(e1)), "median_2q_error": float(np.median(e2)),
            "median_2q_duration_ns": 1e9 * float(np.median(d2)),
            "median_P(read1|0)": float(np.median(ro[:, 0, 1])), "median_P(read0|1)": float(np.median(ro[:, 1, 0])),
            "qubits_without_T1_T2": self.missing_T,
        }


@lru_cache(maxsize=None)
def calibration(name):
    return Calibration(name)
