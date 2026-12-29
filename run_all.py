"""Reproduce everything, tests, results and poster figures:  python run_all.py"""
import os
import subprocess
import sys

# (command, worker processes). Steps in one wave are independent and run side by side; the
# next wave starts when the previous ends, so the machine never runs much more than CPU jobs.
CPU = max(3, (os.cpu_count() or 4) - 2)
WAVES = [
    [(["-m", "pytest", "-q"], 1),
     (["-m", "stages.stage1"], max(1, CPU // 2)),
     (["-m", "stages.stage2"], max(1, CPU // 3)),
     (["-m", "stages.recheck_n32"], 1)],
    [(["-m", "stages.targets"], 1),
     (["-m", "stages.stage3"], 1),
     (["-m", "stages.stage4"], max(1, CPU - 3)),
     (["-m", "stages.bb84"], 1)],
    # third wave: proof_checks repeats the exact n = 8 enumeration; never alongside Stage 4 (memory)
    [(["-m", "stages.proof_checks"], 1),
     (["-m", "stages.stage5"], max(1, CPU - 1))],
    # fourth wave: Stage 6 (Qiskit Aer, offline fake backends). Each worker needs about 0.45 GB.
    [(["-m", "stages.stage6"], min(3, CPU))],
    # fifth wave: the BB84 comparison token on the same simulated devices
    [(["-m", "stages.stage6_bb84"], min(3, CPU))],
    # sixth wave: Stage 7, the poster figures, drawn only from the CSVs above
    [(["figures/make_all.py"], 1)],
]


def run_wave(steps):
    root = os.path.dirname(os.path.abspath(__file__))
    procs = [subprocess.Popen([sys.executable, *cmd], cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, env={**os.environ, "QTOKEN_WORKERS": str(w)})
             for cmd, w in steps]
    failed = False
    for (cmd, _), proc in zip(steps, procs):
        out, _ = proc.communicate()
        print(f"=== python {' '.join(cmd)}\n{out}", flush=True)
        failed |= proc.returncode != 0
    return failed


if __name__ == "__main__":
    failed = False
    for wave in WAVES:
        failed |= run_wave(wave)
    sys.exit(1 if failed else 0)
