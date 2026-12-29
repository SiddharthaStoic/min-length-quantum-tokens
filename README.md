# On the Minimum Length of Self-Destructing Quantum Keys under Noise

    python -m pip install -r requirements.txt
    python run_all.py

This runs the tests and every finished stage, and rewrites the CSV files in `results/`. Written for Python 3.12.

Finished: Stage 1 (baseline), Stage 2 (subspace vs coset tokens, and the recheck of the n=32 result), the noise-threshold check, Stage 3 (optimal attacks), Stage 4 (error-tolerant verification), Stage 5 (shortest useful key against noise, with the proof checks), Stage 6 (realistic device noise, simulator only: offline fake backends, no IBM account or API key), the BB84 comparison (on paper and on the simulated devices), and Stage 7 (the four poster figures in `figures/`, as PNG and SVG, redrawn from the CSVs by `python figures/make_all.py`; poster text in POSTER.md). The full run takes about 19 minutes on 8 cores (Stage 6 and its BB84 part about 15) and needs about 1.5 GB of free memory. Stage 6 needs no internet: the IBM "fake backends" are calibration files inside qiskit-ibm-runtime.

- `ABSTRACT.md`: the abstract as submitted to the summit
- `LEARN.md`: every step explained from zero, with judge questions
- `ASSUMPTIONS.md`: what the model assumes
- `PAPERS.md`: which papers were opened and what they say
- `qtoken/`: formulas and simulations; `stages/`: one script per stage; `tests/`: checks

## AI use

Claude (Anthropic) helped write the code and carry out the analysis. All numbers come from the code and CSVs in this project, and the papers were checked as described in PAPERS.md.
