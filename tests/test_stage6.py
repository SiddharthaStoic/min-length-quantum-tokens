"""Stage 6: circuits, noise channels and the two simulators (Aer stabilizer, Pauli frame)."""
import warnings

import numpy as np
import pytest

warnings.filterwarnings("ignore")
from qiskit_aer import AerSimulator  # noqa: E402
from qiskit_aer.noise import NoiseModel, depolarizing_error, pauli_error, thermal_relaxation_error  # noqa: E402

from qtoken import circuits as C  # noqa: E402
from qtoken import device as D  # noqa: E402
from qtoken import f2  # noqa: E402
from qtoken.formulas import coset_optimal_attack  # noqa: E402
from qtoken.optimal import optimal_fiducial  # noqa: E402

ALL = ("1q", "2q", "idle", "readout")


@pytest.fixture(scope="module")
def cal():
    return D.calibration("torino")


def random_key(rng, n):
    R = f2.random_subspaces(rng, 1, n, n // 2)[0]
    return C.Key(R, n, int(rng.integers(2**n)), int(rng.integers(2**n)))


def test_no_account_or_network_needed(cal):
    # the fake backend is a local snapshot; its calibration date is recorded
    assert cal.backend.name.startswith("fake") and cal.date.startswith("2025-02-26")


@pytest.mark.parametrize("n", [4, 6])
def test_noiseless_circuit_gives_uniform_coset(cal, n):
    rng = np.random.default_rng(n)
    key = random_key(rng, n)
    for b in (0, 1):
        comp = C.Compiled(cal, C.token_circuit(key.basis, n, key.s, key.s2, b), "device", seed=1).without(ALL)
        P = C.exact_token_probs(comp, 0.0, readout=False)
        x = np.arange(2**n, dtype=np.uint64)
        inside = C.coset_distance(x ^ np.uint64(key.shift(b)), key.checks(b), n, 0) == 0
        assert np.allclose(P[inside], 2.0 ** -(n // 2)) and P[~inside].sum() < 1e-12


def test_noiseless_stabilizer_at_34_qubits(cal):
    rng = np.random.default_rng(34)
    key = random_key(rng, 34)
    for b in (0, 1):
        comp = C.Compiled(cal, C.token_circuit(key.basis, 34, key.s, key.s2, b), "all-to-all", seed=1).without(ALL)
        obs = C.run_aer(comp, 0.0, 300, seed=1)
        assert np.all(C.coset_distance(obs ^ np.uint64(key.shift(b)), key.checks(b), 34, 0) == 0)
        assert len(np.unique(obs)) > 250  # spread over the 2^17 coset elements


def test_idle_twirl_formula_matches_numerical_twirl():
    for T1, T2, t in ((100e-6, 80e-6, 5e-6), (200e-6, 300e-6, 50e-6), (150e-6, 150e-6, 1e-3)):
        labels, p = D.twirl(thermal_relaxation_error(T1, T2, t))
        l2, p2 = D.idle_twirl(T1, T2, t)
        assert labels == l2 and np.allclose(p, p2, atol=1e-12)


def test_twirl_of_depolarizing():
    labels, p = D.twirl(depolarizing_error(0.04, 2))
    assert np.isclose(p[0], 1 - 0.04 * 15 / 16) and np.allclose(p[1:], 0.04 / 16)


def test_gate_errors_equal_published_noise_model(cal):
    # with idle errors removed, our circuit with exact channels = Aer's NoiseModel.from_backend
    rng = np.random.default_rng(4)
    key = random_key(rng, 4)
    nm = NoiseModel.from_backend(cal.backend)
    for b in (0, 1):
        comp = C.Compiled(cal, C.token_circuit(key.basis, 4, key.s, key.s2, b), "device", seed=1)
        mine = C.exact_token_probs(comp.without(("idle",)), 0.0, exact=True, readout=False)
        q2 = comp.tq.remove_final_measurements(inplace=False)
        q2.save_probabilities(qubits=[comp.phys[q] for q, c in sorted(comp.meas, key=lambda z: z[1])])
        theirs = AerSimulator(method="density_matrix", noise_model=nm).run(q2, shots=1).result().data()["probabilities"]
        assert np.abs(mine - np.asarray(theirs)).max() < 1e-12


@pytest.mark.parametrize("tau", [0.0, 1e-4])
def test_frame_sampler_matches_exact_density_matrix(cal, tau):
    rng = np.random.default_rng(6)
    key = random_key(rng, 6)
    shots = 100000
    for b in (0, 1):
        comp = C.Compiled(cal, C.token_circuit(key.basis, 6, key.s, key.s2, b), "device", seed=1)
        exact = C.accept_from_probs(C.exact_token_probs(comp, tau, exact=True), key, b, 0)
        e = C.frame_run(comp, [tau], shots, rng, key.ideal(rng, b, shots))[tau]
        est = np.mean(C.coset_distance(e, key.checks(b), 6, 0) == 0)
        assert abs(est - exact) < 5 * np.sqrt(exact * (1 - exact) / shots)


@pytest.mark.parametrize("device", ["torino", "sherbrooke"])  # CZ and ECR devices
def test_frame_propagation_matches_aer_for_fixed_errors(device):
    # put a certain (probability 1) Pauli at a random place; Aer and the frame must give the same syndrome
    cal = D.calibration(device)
    rng = np.random.default_rng(8)
    n = 8
    key = random_key(rng, n)
    for b in (0, 1):
        comp = C.Compiled(cal, C.token_circuit(key.basis, n, key.s, key.s2, b), "device", seed=1).without(ALL)
        gates = [j for j, op in enumerate(comp.ops) if op[0] == "gate"]
        for trial in range(6):
            j = gates[rng.integers(len(gates))]
            q = int(rng.integers(comp.m))
            P = "XYZ"[trial % 3]
            c = comp.without(())
            c.ops = comp.ops[: j + 1] + [("err", (q,), ["I", P], np.array([0.0, 1.0]), None, "1q")] + comp.ops[j + 1:]
            e = C.frame_run(c, [0.0], 4, rng, key.ideal(rng, b, 4))[0.0]
            obs = C.run_aer(c, 0.0, 50, seed=trial)
            sa = np.unique(C.syndrome(obs ^ np.uint64(key.shift(b)), key.checks(b)))
            sf = np.unique(C.syndrome(e, key.checks(b)))
            assert len(sa) == 1 and np.array_equal(sa, sf)


def test_scaled_zero_removes_all_noise(cal):
    rng = np.random.default_rng(9)
    key = random_key(rng, 8)
    comp = C.Compiled(cal, C.token_circuit(key.basis, 8, key.s, key.s2, 1), "device", seed=1).scaled(0.0)
    e = C.frame_run(comp, [0.0], 2000, rng, key.ideal(rng, 1, 2000))[0.0]
    assert np.all(e == 0)


@pytest.mark.parametrize("n", [2, 4])
def test_noiseless_attack_circuit_reaches_stage3_optimum(cal, n):
    from stages.stage6 import attack_success, perfect_attacker_probs
    fid = optimal_fiducial(n)
    vals = []
    for rows in f2.all_subspaces(n, n // 2):
        key = C.Key(np.array(rows, np.uint64), n, 1, 2)
        comp = C.Compiled(cal, C.token_circuit(key.basis, n, key.s, key.s2, 0), "all-to-all", seed=1).without(ALL)
        vals.append(attack_success(perfect_attacker_probs(comp, n, fid, 0.0, True), key, n, 0))
    assert np.isclose(np.mean(vals), coset_optimal_attack(n), atol=1e-9)


def test_pauli_error_label_order():
    # Qiskit labels: the last character acts on the first qubit of the instruction
    from qiskit import QuantumCircuit
    qc = QuantumCircuit(2, 2)
    qc.append(pauli_error([("XI", 1.0)]), [0, 1])
    qc.measure([0, 1], [0, 1])
    counts = AerSimulator(method="stabilizer").run(qc, shots=10).result().get_counts()
    assert counts == {"10": 10}


def test_layout_choice_never_worse_and_regions_connected():
    """The noise-aware choice (qtoken/layout.py) never scores below the compiler's own layout, its
    regions are connected, and a region-routed circuit uses only native-direction pairs."""
    from qtoken import layout as L
    cal = D.calibration("sherbrooke")
    rng = np.random.default_rng(7)
    R = f2.random_subspaces(rng, 1, 8, 4)[0]
    qc = C.token_circuit(R, 8, 0, 0, 1)
    base = C.Compiled(cal, qc, "device", seed=1)
    best = L.choose(cal, qc, "device", seed=1)
    assert best.score >= L.no_error_probability(base) - 1e-12
    adj = L._graph(cal)
    for reg in L.regions(cal, 8):
        seen, todo = {reg[0]}, [reg[0]]
        while todo:
            u = todo.pop()
            for v in adj[u]:
                if v in reg and v not in seen:
                    seen.add(v)
                    todo.append(v)
        assert seen == set(reg)
    tq = L.route_in_region(cal, qc, L.regions(cal, 8)[0], seed=1)
    for ins in tq.data:
        if ins.operation.name == cal.twoq:
            assert tuple(tq.find_bit(q).index for q in ins.qubits) in cal.backend.target[cal.twoq]
