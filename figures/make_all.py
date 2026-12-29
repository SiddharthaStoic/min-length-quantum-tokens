"""Stage 7: regenerate every poster figure from the CSVs in results/:  python figures/make_all.py
Each figure also has its own script (fig_a_schematic.py, ...) that can be run alone."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import fig_a_schematic
import fig_b_forgery
import fig_c_shortest
import fig_d_devices

if __name__ == "__main__":
    for m in (fig_a_schematic, fig_b_forgery, fig_c_shortest, fig_d_devices):
        print(m.__doc__.splitlines()[0])
        m.main()
