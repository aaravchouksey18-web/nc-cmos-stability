# Simulations

Needs `ngspice` (tested with 47) and Python 3 with numpy and scipy.

**Transistor models:** `ptm45.lib` is not in this repo because its terms do not say whether it can be redistributed. Download the 45 nm high-performance (HP) metal-gate/high-k cards from the [Predictive Technology Model page](https://mec.umn.edu/ptm) and save both cards in one file, `simulation/ptm45.lib`, with the NMOS card first and the models named `nmos` and `pmos`. The code expects lines such as `.model  nmos  nmos  level = 54` and `.model  pmos  pmos  level = 54`.

```
cd simulation
python exp.py         # all experiments, results/results.json and results/curves.npz
python vtc_sweep.py   # curves for the animation, results/vtc_sweep.npz
```

| File | What it does |
|---|---|
| `../model/ferroelectric.py` | Landau-Khalatnikov ferroelectric, sizing, and the matching number |
| `ncsim.py` | test benches: gate capacitance, hysteresis sweep, FO4 transient, subthreshold sweep, PVT corners |
| `exp.py` | the five experiments, with a fixed Monte Carlo seed |
| `results/` | saved output, so the figures can be redrawn without ngspice |

`exp.py` took about one minute on an M4 Pro and reproduced the saved `results.json` exactly.
