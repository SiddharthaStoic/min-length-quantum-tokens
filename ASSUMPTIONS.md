# Assumptions

## The model (Stage 1)
1. `n` is even and `k = n/2`. A is chosen uniformly at random from all k-dimensional subspaces of F_2^n.
2. The token is prepared perfectly. The only noise is that each measured bit flips independently with probability `p`. Real gate, storage and readout noise comes in Stage 6.
3. Honest success is for **one** signature. It is the same for message 0 and message 1.
4. Honest success is an **average over random A**. An individual A can be slightly better or worse (see `worst_subspace` and `best_subspace` in `results/stage1_statevector.csv`).
5. The all-zero string is always rejected.
6. The attacker holds one token, does not know A, and submits one string per message. There is no "try again" and no way to test a guess first. The papers in PAPERS.md often allow the attacker to query a verifier, so their security statements cannot be copied over to this game, or the reverse.
7. The attacker wins only if **both** strings are valid.
8. In Stage 1 the attacker suffers the same bit-flip noise as the honest user. A better-equipped attacker might not, so later stages must also consider a noiseless attacker.

## What the Stage 1 attack numbers mean
- `(2^k-1)/(2^n-1)` is the chance that a *blind* nonzero guess is valid. The chance that the whole attack works is that number times the chance that the first signature is valid.
- The blind and informed attacks are **attacks found, not upper bounds**. Better attacks may exist (Stage 3).

## Statistics
- Fixed seed 20261228, 200,000 trials per setting, and a new random A in every trial. Intervals are 95% Wilson intervals.
- About 5% of 95% intervals should miss the true value even when everything is right.
- If a comparison has p-value below 0.01/300, it is repeated with fresh seeds and 10 times the trials. Both results are kept, in `results/stage1_followup.csv`. This rule was added **after** the first run raised one alarm. The original result was not removed.

## Stage 2
9. Coset token: |A_{s,s'}> = sum over a in A of (-1)^(a.s')|a+s>. A, s and s' are independent and uniformly random, and all three are secret. Message 0 is valid if the string is in A+s, and message 1 if it is in A-perp+s'. No string is rejected. The variant "coset, zero rejected" is included only to separate the two effects.
10. Bit-flip noise moves a string by the flip pattern, so shifting does not change honest success in this noise model. Under realistic noise (Stage 6) this may change, because the shifts need extra X and Z gates.
11. **Baseline simple attack from Stage 2 on:** sign one message honestly, then guess a nonzero string orthogonal to the result (the "informed" attack). For coset tokens every guess, orthogonal or not, succeeds with exactly 2^-k.
12. "Best guess after an honest measurement" (`results/stage2_best_guess.csv`) is **exact** but only for that class of attacks: noiseless, one honest measurement, then any classical guess. It is not an upper bound on all attacks.
13. Random streams: the Stage 1 code draws A and the guesses in order from one stream. Stage 2 code gives the key, the honest device and the attacker separate streams, created with `SeedSequence.spawn`.
14. The coset state-vector check covers every subspace and every shift pair for n <= 4. For n = 6 it uses pairs (j, j) for all 64 j. That is exact because message 0 depends only on s and message 1 only on s'.

## Stage 3
15. The attacker gets one token, has no noise and unlimited computing power and memory, makes no verification queries, and outputs two classical strings. They win if both are valid. Success is averaged over the random key (A, s, s').
16. This bound also covers a noisy attacker, and a token damaged by key-independent noise, because a noiseless attacker could add that noise themselves.
17. It does not cover several tokens with the same key, verification queries, or side channels (for example timing).
18. Every SDP number comes from the SCS solver and is then checked independently of it. The **upper bound** is the dual certificate's Tr(Y), plus a correction if Y - Q_xy dips below zero anywhere. The **lower bound** is the solver's measurement, cleaned up into a valid measurement and evaluated exactly.
19. For the subspace token the optimum was computed only for n = 2 and 4. Its threshold rows in `stage3_targets.csv` use the simple attack, so they may be too optimistic.
20. Threshold check: strict verification, honest success at least h, attack at most a. "Max bit-flip rate" is the largest p for which some even n meets both targets. It is solved exactly from the honest formula.

## Stage 4
21. Coset token: message 0 accepts x if d(x, A+s) <= t, and message 1 accepts y if d(y, A-perp+s') <= t. The verifier knows A, s and s', so it can check this. For t = 1 it has to test n + 1 candidate strings.
22. Subspace token (comparison only): accept x if d(x, A minus {0}) <= t. Accepting d(x, A) <= t would let anyone submit any string with at most t ones.
23. The attacker is the same as in Stage 3: noiseless, one token, no verification queries. Forgery does not depend on p.
24. "Exact" means every subspace was enumerated (n <= 8). "Proved bound" means it holds for every key distribution and every attack, as described in `qtoken/tolerant.py`. "Best found" for n >= 10 is a Monte Carlo average over random keys of an exact per-key value (150 keys, plus 40 separate keys used only to choose the attack direction), with a 95% normal interval.
25. A length "meets" the targets only if the proved honest lower bound is at least 90% **and** the proved forgery upper bound is at most 1%. It "fails" if a proved bound rules it out, or if the 95% interval of an attack we found lies above 1%.
26. Searched: even n from 2 to 64, t from 0 to 6. The Monte Carlo covers n from 10 to 40, and only cells where simple guessing does not already forge more than half the time.
27. The subspace optimum with t = 1 at n = 4 is not in the run: the SDP took about 5 minutes.

## Stage 5
28. Only proved bounds are used. Honest success is bounded below by P(Binomial(n, p) <= t); the lucky term is ignored. Forgery is bounded above by the Stage 4 bound for any attack.
29. The search covers even n from 2 to 512 and every t with V < 2^k (larger t cannot help). The noise grid runs from 0.1% to 5% in steps of 0.05%. "Shortest" means smallest n, then the smallest t that works.
30. The "highest tolerable p" depends on the largest length tested, and it was still rising at n = 512. The 11.0% long-key figure is a heuristic estimate, not a proved threshold. It is where h(t/n) = 1/2, and it is a limit of the rule "accept within distance t of a random coset" together with our bound, not of noise-tolerant tokens in general (see LEARN.md).
31. The honest target is per signature, with independent bit flips at rate p. Realistic noise comes in Stage 6.

## Stage 6
32. Simulator only. The devices are the offline fake backends FakeTorino and FakeSherbrooke (calibration of 2025-02-26) and FakeKingston (2026-04-15) from qiskit-ibm-runtime 0.47.0. Nothing contacts IBM; no account or API key is used. A fake backend is one past calibration of one device, not today's hardware.
33. Gate errors are Aer's published device model (`basic_device_gate_errors`, the errors `NoiseModel.from_backend` uses): thermal relaxation during the gate plus depolarizing noise matching the calibrated error. A test checks they agree exactly. Readout errors are the calibrated, asymmetric P(1|0) and P(0|1).
34. Idle qubits (waiting during preparation, and during storage) decay by thermal relaxation with their own T1 and T2 (T2 capped at 2 T1; a qubit with no calibrated T1/T2 gets the device median). A qubit starts decaying at its first gate (|0> does not decay). No dynamical decoupling, no error correction.
35. **Pauli twirl.** The stabilizer simulators need Pauli noise, so every non-Pauli channel (amplitude damping and dephasing inside gates and idles) is replaced by its Pauli twirl: the Pauli channel with the same Pauli-transfer diagonal. Storage is then handled exactly: for sign 0, relaxation followed by a computational-basis measurement is exactly the classical channel "a 1 becomes 0 with probability 1 - e^(-tau/T1)"; for sign 1 (H then measure) the twirl gives exactly the same statistics as relaxation. The size of the remaining approximation is measured against exact density matrices at n = 4, 6, 8 (`stage6_twirl_check.csv`).
36. Preparation circuit: H on the pivot qubits of A's reduced basis, CNOT fan-out in greedy parallel layers, then X^s Z^{s'}. It is compiled with Qiskit's transpiler, optimization level 1, fixed seed. Levels 2 and 3 were not used: they re-synthesise gate blocks into non-Clifford gates, which the stabilizer simulators cannot run (they saved only about 10-15% of the two-qubit gates). A smarter, hardware-aware preparation circuit could do better; we did not study one.
37. Two connectivity scenarios. "device": the real coupling map of the chip, with routing (SWAPs) and the calibration of the qubits and pairs the transpiler chose. "all-to-all": any pair can interact, as on some ion-trap or neutral-atom machines, using the chip's typical (median) qubit, pair, readout and T1/T2 numbers. The second is a what-if, not a real device.
38. Main numbers come from the Pauli-frame sampler (12 random keys x 20,000 shots per key and sign), which records exact error patterns. Aer's stabilizer method runs the same compiled circuits for one key per cell (1,000 to 4,000 shots) as a cross-check (`stage6_aer_check.csv`). Intervals are 95% Student-t over the 12 keys.
39. "Error factor" multiplies every gate, idle and readout error probability during preparation and measurement by the same number (1 = today's device, 0 = perfect). Storage always uses the device's own T1 and T2. This is a simple what-if for better hardware, not a model of any planned device.
40. The forgery bounds of Stages 4-5 are for an attacker who receives a noiseless token. Device noise turns the token into a mixture of coset states whose shifts are moved by the errors, and the error distribution depends on the circuit, so on A. We **assume** this does not help an attacker; we have not proved it. The gate-level attack at n = 2 and 4 is consistent with it: noise only lowered the attack's success. In ePrint 2026/2498 the channel noise is independent of the token (Section 2.4), and Remark 2.3 turns an adversary that succeeds over the noisy channel into one that succeeds over a noiseless channel by applying the channel itself. Our device noise depends on A, so that argument does not cover it.
41. Honest success is checked per signature (sign 0 and sign 1 separately); a design "meets" a target only if the lower end of the 95% interval is at or above it. Sweeps over the error factor and storage time use 6 keys x 5,000 shots and report the worse sign.

## BB84 comparison
42. The BB84 token is our own simplified model, in the style of arXiv 2105.05016, not that paper's exact scheme. Key bits x_i and bases θ_i are uniform. Sign b measures every qubit in basis b. The verifier checks only positions with θ_i = b and accepts at most t errors. There are no extra rules (for example on how many positions are checked).
43. BB84 forgery uses the same attacker as Stages 3-5: noiseless, one token, no verification queries. "Exact" means 2^n λmax(Q_00) computed for n ≤ 10. "Proved bound" is P(Binomial(n, sin²(π/8)) ≤ 2t), exact for the relaxed rule "at most 2t errors in total". "Best found" is the Breidbart attack.
44. BB84 honest success under independent flips is exactly P(Binomial(n, p/2) ≤ t). The design search covers every n from 1 to 512 (odd n allowed) on the same noise grid and targets as Stage 5.
45. On the simulated chips, the BB84 "real wiring" case uses the n qubits with the lowest mean readout error (among those with calibrated T1/T2). The compiler does not choose good qubits for a circuit with no two-qubit gates.
46. **Fair qubit choice for the coset token (real wiring).** At optimization level 1 Qiskit picks qubits by error rate only when the circuit fits the chip without SWAPs; our fan-out circuits do not, so it falls back to SABRE placement, which ignores error rates. So, for every coset circuit on real wiring, we also grow connected regions of the chip (n and n + 4 qubits, the 3 best each) from the qubits with the lowest readout error plus two-qubit gate error, route the circuit inside each region (2 SABRE seeds), and keep whichever candidate, the compiler's own included, has the highest estimated probability of no error at all (the product of 1 - error over every gate, idle and readout error). Every choice is logged in `stage6_layout.csv`. The twirl check and the gate-level attack (n ≤ 6) still use the compiler's layout; they test the noise model, not the designs.

## Stage 7 (figures)
47. Every figure is drawn by a script in `figures/` that reads only CSVs in `results/`; `python figures/make_all.py` redraws all four. Figure (a)'s numbers (the n = 4 example from LEARN.md) are computed exactly by its own script and written to `results/fig_a_coset_example.csv` first.
48. Figures are drawn at print size, 26 cm wide (one column of a three-column A0 poster), with no text below 24 pt. Colours are the Okabe-Ito colour-blind-safe palette; coset is always blue circles with solid lines, BB84 vermilion squares with dashed lines, measure-then-guess grey triangles with dotted lines. In figure (c), p up to 5% uses the full shortest-length search; beyond 5% the hollow points are the highest p reachable with keys up to 64, 128, 256 and 512 qubits.
