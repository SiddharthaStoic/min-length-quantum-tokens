# On the Minimum Length of Self-Destructing Quantum Keys under Noise

A quantum signing key can sign **one** message and then destroys itself: measuring it to sign "0" erases what is needed to sign "1". This project asks a practical question about such keys:

> **When every qubit is noisy, how short can the key be while honest users still succeed and cheaters still fail?**

We answer it with exact calculations, proved bounds and simulations of real IBM quantum chips, for two kinds of key: entangled **coset-state** keys and simple **BB84-style** keys made of separate qubits.

*Research poster, Quantum Summit, IISc Bengaluru, March 2027.*

---

## Key results

| | Result |
|---|---|
| **Best possible cheat (no noise)** | Exactly **2/(2^k + 1)** for a coset key of n = 2k qubits, against cos²(π/8)^n for a BB84 key. Below 1% at n = 16 (coset) and n = 30 (BB84). |
| **Noise breaks strict checking** | With 2% bit-flip noise, no key length gives both 90% honest success and at most 1% forgery if every bit must be correct. |
| **Forgiving a few errors fixes it** | Forgiving 1 wrong bit, a **26-qubit** coset key works at 2% noise (honest ≥ 90.5%, forgery ≤ 0.64%, both proved). A BB84 key needs **76 qubits**. |
| **Noise limits** | Longer keys (up to 512 qubits) work up to 9.2% noise. The verification rules cap this at about 11% (coset) and 14.6% (BB84). |
| **On simulated IBM chips** | Coset keys need 500 to 1,300 two-qubit gates on the real wiring, and honest success collapses to 0.4–15%. The 76-qubit BB84 key needs none and reaches 97.9–99.7%. |

**In one line:** entangled coset keys are about 3 times shorter on paper at 2% noise, but on today's chips only the simpler BB84 keys work.

---

## How it works

<img src="figures/fig_a_schematic.png" width="420" align="right" alt="How a coset key works">

The key is a superposition of secret bit strings, each with a secret + or − sign.

- **Sign 0:** measure the qubits. You always get a valid string.
- **Sign 1:** apply a Hadamard gate to every qubit, then measure. You always get a valid string of the other kind.
- **Sign both:** impossible to do reliably. The first measurement destroys the signs that the second signature needs, so it becomes a guess.

Real qubits make mistakes, so the verifier must forgive a few wrong bits. Forgiving too many lets cheaters in. The project finds the shortest key that balances the two.

<br clear="right">

---

## Figures

| Best possible cheat | Shortest proved key | Simulated IBM chips |
|---|---|---|
| <img src="figures/fig_b_forgery.png" alt="Forgery probability against key length"> | <img src="figures/fig_c_shortest.png" alt="Shortest key length against noise"> | <img src="figures/fig_d_devices.png" alt="Honest success on simulated chips"> |

SVG versions are in [`figures/`](figures/).

---

## What's new and what's known

**Known:** one-use signature tokens ([Ben-David & Sattath 2023](https://doi.org/10.22331/q-2023-01-19-901)), coset states ([Coladangelo et al. 2021](https://doi.org/10.1007/978-3-030-84242-0_20)), noise-tolerant BB84 tokens (Behera, Sattath & Shinar, arXiv 2105.05016; Ananth & Bhardwaj, IACR ePrint 2026/2498), and error-tolerant verification in general.

The value 2/(2^k + 1) also appears, written as a sum, for a related two-player coset-guessing game in arXiv 2410.08160. The two values agree exactly for every k we checked (1 to 12), and why they agree is an open question here.

**What this project adds:**
- the closed form 2/(2^k + 1) for the one-holder game, which, to our knowledge, has not been reported;
- proved shortest key lengths under noise, for coset and BB84 keys side by side;
- a simulation on calibrated chip models showing why entangled keys fail on today's hardware.

See [PAPERS.md](PAPERS.md) for what each paper says and how it was checked.

---

## Limitations

- **Toy security level.** A 1% forgery target is far weaker than real cryptography, which typically aims for 2^−128.
- **Simple attacker.** The cheater holds one key and cannot query the verifier.
- **Simulated chips.** Results use saved calibration data from three IBM chips (Kingston, Torino, Sherbrooke), not real hardware.
- **Short storage.** Keys survive only microseconds on these chips.

Full details are in [ASSUMPTIONS.md](ASSUMPTIONS.md).

---

## Reproduce everything

```bash
python -m pip install -r requirements.txt
python run_all.py
```

This runs all tests, recomputes every result into `results/` and redraws the figures. Written for Python 3.12. It takes about 25 minutes on 8 cores, needs about 1.5 GB of free memory and no internet or IBM account.

| Folder or file | Contents |
|---|---|
| `qtoken/` | Formulas, attacks and simulations |
| `stages/` | One script per step of the analysis |
| `tests/` | Checks of every result |
| `results/` | All numbers, as CSV files |
| `figures/` | Poster figures and the scripts that draw them |
| [LEARN.md](LEARN.md) | The whole project explained from zero, with worked examples |
| [ABSTRACT.md](ABSTRACT.md) | The submitted abstract |
| [POSTER.md](POSTER.md) | Poster text |

---

## Citation

If you use this work, please cite it using [CITATION.cff](CITATION.cff).

## AI use

Claude (Anthropic; Claude Opus 5.5 and 5.6) was used as a research assistant: to explore project ideas, search and summarise the literature, write and test the simulation code, run the numerical analysis, and draft figures and text. I chose the research question, directed and reviewed each stage, and checked the results and sources. I am responsible for the project's claims and conclusions.

## License

[MIT](LICENSE)
