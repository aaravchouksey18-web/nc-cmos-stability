<h1 align="center">Stability-aware NC-CMOS logic</h1>
<p align="center">When does a negative-capacitance gate stay logic, and when does it turn into memory?</p>

![Simulated hysteresis window versus effective matching ratio, annotated at onset and the first stuck output.](figures/stability-atlas.svg)

*Each plotted sample comes from the [saved E2 sweep](simulation/results/results.json). The line stops at the last functioning inverter; a stuck output is not a zero-width hysteresis window.*

A thin ferroelectric layer in front of a transistor gate can act as a **negative capacitor** and boost the gate voltage. Size it wrong and the inverter's output starts to depend on its history: the rising and falling curves split, and logic becomes memory.

This repo has the simulations behind one simple check for that, tested on transistor-level circuits in ngspice.

## The rule
<p align="center"><img src="figures/circuit.png" alt="Driver, ferroelectric layer, inverter under test and a load of four inverters" width="760"></p>

The gate is free of hysteresis when

$$r_{\mathrm{eff}} = \max_Q\; C_{\mathrm{MOS}}(Q)\,\left(|a_1| - 3a_3Q^2\right) < 1$$

where $C_{\mathrm{MOS}}(Q)$ is the gate capacitance at charge $Q$, and $a_1$, $a_3$ describe the ferroelectric ($V = a_1Q + a_3Q^3$). A simpler, slightly stricter version is **peak gate capacitance ÷ ferroelectric capacitance < 1**.

## What we found

### 1. The gate breaks where the rule says

<p align="center"><img src="figures/hysteresis.gif" alt="As the matching number passes 1, the inverter's rising and falling curves separate, and past 1.87 the output sticks low" width="860"></p>

<img src="figures/onset.png" alt="Hysteresis window against the matching number" width="720">

Hysteresis starts at 1.00 to 1.02. Past 1.87 the output sticks.

### 2. Size for the switching peak, not the resting value
<img src="figures/gate_capacitance.png" alt="Gate capacitance against gate voltage" width="720">

While the gate switches, its capacitance is 2.8 times the resting value. Using the resting value would make an unstable design look safe.

### 3. A fixed 20 % margin fails in the cold
<img src="figures/yield.png" alt="Share of gates without hysteresis against design ratio" width="720">

At −40 °C a design with a 20 % margin fails in all nine corners in one case and three of nine in the other. The safe margin depends on how strongly the ferroelectric changes with temperature: 45 % to 80 % for the two cases we tested.

### 4. It only pays off at low voltage
<img src="figures/delay_power.png" alt="Delay times power against plain CMOS at 1 V and 0.5 V" width="800">

At 1 V the boosted gate costs more than it gains. At 0.5 V delay × power improves by 10 to 16 %, but only if the ferroelectric responds fast enough and starts from the right charge.

| At $r$ = 0.8 | Plain CMOS | With ferroelectric |
|---|---|---|
| Subthreshold slope | 90.9 mV/decade | 65.1 mV/decade |
| On-current | 1× | 1.51× |

## Limits
Simulation only; nothing was fabricated. The ferroelectric is a single-domain Landau-Khalatnikov model with assumed material values, without leakage or fatigue. Process corners are emulated by shifting threshold voltage and oxide thickness. Measured film data should replace `ALPHA0`, `BETA` and the damping before anyone designs with these numbers.

## Run it
```
pip install numpy scipy matplotlib pillow
python figures/make_figures.py      # redraw every figure from the saved results
```
To rerun the simulations you also need ngspice and the PTM 45 nm models: see [simulation/README.md](simulation/README.md).

Figure regeneration can use the saved results without ngspice or the model cards. For a fresh simulation, follow the model setup in the simulation README; the PTM cards are intentionally not redistributed. Use `simulation/results/results.json` and the saved curve files as the comparison baseline, not as measured fabrication data.

| Folder | Contents |
|---|---|
| [`model`](model) | ferroelectric model and the matching number |
| [`simulation`](simulation) | test benches, experiments and saved results |
| [`figures`](figures) | figures and the script that draws them |
| [`poster`](poster) | [poster](poster/nc_cmos_poster.pdf), MP Semi Summit 2026 |

## Paper
A. Chouksey, D. Joshi, A. Beohar, D. Jain, A. Rawat and K. Khare, "Stability-Aware NC-CMOS Logic Design Through Ferroelectric Capacitance Matching: A Landau–Khalatnikov-Based Parametric Study," accepted at the 2026 International Conference on Emerging Digital Intelligence and Generative Engineering (EDIGE). The paper is © 2026 IEEE and is not hosted here.

Code in this repo: Aarav Chouksey and Divyarth Jain.

This copy preserves the history of the [original collaborative project](https://github.com/divyarthjain/nc-cmos-stability) and the original paper and code credits.

**Transistor models:** W. Zhao and Y. Cao, "New generation of predictive technology model for sub-45 nm early design exploration," *IEEE Trans. Electron Devices*, vol. 53, no. 11, 2006.
