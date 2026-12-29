import os


def workers():
    """Worker processes for one stage. run_all.py shares the CPU out between stages."""
    return int(os.environ.get("QTOKEN_WORKERS", max(1, min(6, (os.cpu_count() or 2) - 2))))
