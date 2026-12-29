# On the Minimum Length of Self-Destructing Quantum Keys under Noise

**[Author name]** · [Affiliation] · [QR code: link to the code repository]

**Summary.** A quantum signing key can sign one message and then destroys itself, because measuring it to sign one message erases what is needed to sign the other. We computed how short such a key can be when each bit flips with probability p, while still proving that an honest user succeeds at least 90% of the time and a cheater forges at most 1% of the time: at p = 2% the entangled "coset" key needs 26 qubits, about a third of the 76 needed by a key made of separate BB84 qubits. In noisy simulations of three IBM chips, though, only the BB84 key reached 90%, because the coset key needs hundreds of two-qubit gates to prepare.

---

### (a) How it works · `figures/fig_a_schematic`
The key is a superposition of 2^k secret strings, each with a secret + or − sign (here n = 4). To sign message 0, measure it: you always get one of the accepted strings. To sign message 1, apply a Hadamard gate (H) to every qubit first, then measure. To sign both, you would have to measure twice, but the first measurement wipes out the signs, so the second signature is a guess that is accepted only 25% of the time here. A cleverer attack does better, 40% at n = 4 (see b).

### (b) The best possible cheat · `figures/fig_b_forgery`
With no noise, the best possible cheat against the coset key succeeds with probability exactly 2/(2^k + 1), where k = n/2. A semidefinite program confirms this at n = 2 and 4, and a symmetry argument gives it for every n. That is almost twice the simple "measure, then guess" attack, 2^−k. It falls below 1% at n = 16; the best cheat against BB84, cos²(π/8)^n, needs n = 30.

### (c) The main result: shortest proved key length · `figures/fig_c_shortest`
We let the verifier forgive up to t wrong bits, and proved bounds on honest success and on every possible attack. At every noise level from 0.1% to 5%, the shortest proved coset key is shorter than the BB84 key, by a factor of 1.15 to 2.9: (n, t) = (26, 1) against (76, 2) at p = 2%, and (26, 1) keeps working up to p = 2.06%. With keys of up to 512 qubits the coset key works up to p = 9.19%, and BB84 up to 8.83%. For very long keys, each verification rule has its own limit, about 11.0% for ours (where the binary entropy h(t/n) = 1/2) and 14.6% for BB84 (sin²(π/8)). These are limits of the rules and of our bounds, not of quantum keys in general.

### (d) Reality check on simulated IBM chips · `figures/fig_d_devices`
We compiled the keys for offline noise models of three IBM chips (Kingston, Torino, Sherbrooke; simulator only, no hardware). The BB84 key (76, 2) needs no two-qubit gates, and its honest success was 97.9–99.7% on the real wiring and 94.6–99.2% with all-to-all wiring, all above 90%. The coset keys need about 500 to 1,300 two-qubit gates on the real wiring, because of routing, and reached only 0.4–15%, even after choosing the best qubits for them as for BB84. Only in a what-if with all-to-all wiring and the newest chip's error rates does (34, 2) reach 90% (91.2%; (26, 1) gets 89.6%, too close to call). Even then, a stored key lasts only about 1.4 µs before honest success drops below 90%; BB84 lasts 2.6–3.6 µs on the real wiring. Device noise is also correlated (one gate error flips several bits), which the Stages 1–5 model ignores; the chip simulations include it.

---

> **What's new / what's known**
> - **Known:** one-shot signature tokens from hidden subspaces (Ben-David and Sattath [1]); coset states with random shifts (Coladangelo, Liu, Liu and Zhandry [2]); noise-tolerant tokens from BB84 states that tolerate up to 14% noise (Behera, Sattath and Shinar [3]; see also [4] and [6]); noise-tolerant public-key quantum money from subspace states (Yuen [8]); the BB84 single-qubit cheating value cos²(π/8) (credited in [3]). Forgiving a few errors in verification is the same basic idea as [3]. The value 2/(2^k + 1) also appears, written as a sum, as the optimum of a related coset-guessing game in which the key is split between two players who are told the subspace (Schleppy, Soljanin and Swanson [7]; the two formulas agree exactly for every k we checked, 1 to 12).
> - **What this poster adds:** a small numerical study at fixed, small n: the exact optimum 2/(2^k + 1) for a single holder of the key at every n, proved shortest (n, t) for each noise level, and a simulation on calibrated chip models. To our knowledge, this single-holder value and its closed form have not been reported. It follows from a short symmetry argument and may be known to experts. Our BB84 token is our own simplified model, not the exact scheme of [3].

### Limitations
- **Toy security level.** A 1% forgery target is far weaker than real cryptography (for comparison, [6] targets 2^−128 with 39,801 qubits).
- **Simple attacker.** The cheater has one key and no access to the verifier. Our proofs assume the cheater receives a noiseless key. In the model of [6] the channel noise is independent of the token (its Section 2.4), and its Remark 2.3 shows that a cheater who succeeds over the noisy channel can be turned into one who succeeds over a noiseless channel, by applying the channel itself. That argument does not cover noise that depends on the secret, like the device noise on our coset circuits, whose error pattern depends on the secret subspace.
- **Simple noise model.** Stages 1–5 assume independent bit flips. The chip results come from offline calibration snapshots with a Pauli-twirl approximation, not real hardware. Storage time on the chips is only microseconds.
- **Loose bounds.** The BB84 forgery bound is 1–3 times the best attack we found, and the 11% and 14.6% long-key limits are estimates.

### References
1. S. Ben-David, O. Sattath. *Quantum Tokens for Digital Signatures.* Quantum 7, 901 (2023). doi:10.22331/q-2023-01-19-901
2. A. Coladangelo, J. Liu, Q. Liu, M. Zhandry. *Hidden Cosets and Applications to Unclonable Cryptography.* Advances in Cryptology – CRYPTO 2021, pp. 556–584. doi:10.1007/978-3-030-84242-0_20
3. A. Behera, O. Sattath, U. Shinar. *Noise-Tolerant Quantum Tokens for MAC.* arXiv:2105.05016.
4. F. Pastawski, N. Y. Yao, L. Jiang, M. D. Lukin, J. I. Cirac. *Unforgeable Noise-Tolerant Quantum Tokens.* arXiv:1112.5456.
5. Muraleedharan et al. *A quantum algorithm for one-shot signatures.* arXiv:2606.23612.
6. P. Ananth, D. Bhardwaj. *Noise-Tolerant Quantum One-Time Programs Using Stateless Trusted Hardware, Revisited.* IACR ePrint 2026/2498.
7. M. Schleppy, E. Soljanin, N. Swanson. *Optimal Strategies for Winning Certain Coset-Guessing Quantum Games.* arXiv:2410.08160 (IEEE Journal on Selected Areas in Information Theory, vol. 6, 2025).
8. P. Yuen. *Noise-tolerant public-key quantum money from a classical oracle.* Quantum 9, 1691 (2025). doi:10.22331/q-2025-04-07-1691

Software: Qiskit 2.2.3, Qiskit Aer 0.18.4, qiskit-ibm-runtime 0.47.0 (offline fake backends), NumPy, SciPy, CVXPY, Matplotlib. Every number comes from `python run_all.py`; the assumptions are in ASSUMPTIONS.md.

**AI use.** Claude (Anthropic; Claude Opus 5.5 and 5.6) was used as a research assistant: to explore project ideas, search and summarise the literature, write and test the simulation code, run the numerical analysis, and draft figures and text. I chose the research question, directed and reviewed each stage, and checked the results and sources. I am responsible for the project's claims and conclusions.
