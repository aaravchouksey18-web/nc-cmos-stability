"""All figures in the README, drawn from simulation/results. python make_figures.py"""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.patches import Polygon, Circle, FancyBboxPatch

H = Path(__file__).resolve().parent
D = H.parent / "simulation" / "results"
R = json.loads((D / "results.json").read_text()); C = np.load(D / "curves.npz"); S = np.load(D / "vtc_sweep.npz")
INK, MUTE, GRID = "#1f2933", "#7b8794", "#e4e7eb"
OK, BAD, BLUE, GOLD = "#0f9d76", "#d64545", "#2b6cb0", "#c27803"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12, "axes.edgecolor": MUTE, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTE, "ytick.color": MUTE, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": GRID, "axes.axisbelow": True, "figure.facecolor": "white", "savefig.facecolor": "white", "axes.titlesize": 14,
                     "axes.titleweight": "bold", "axes.titlelocation": "left"})
e2 = sorted(R["E2"], key=lambda d: d["r_eff"]); fn = [d for d in e2 if d["functional"]]; latch = min(d["r_eff"] for d in e2 if not d["functional"])
XW = np.array([d["r_eff"] for d in fn]); YW = np.array([d["dvm"] for d in fn]) * 1e3


def save(f, n): f.savefig(H / n, dpi=170, bbox_inches="tight", pad_inches=.15); plt.close(f); print(n)


def window_axes(ax):
    ax.axvspan(.2, 1, color=OK, alpha=.07, lw=0); ax.axvspan(1, latch, color=GOLD, alpha=.09, lw=0); ax.axvspan(latch, 2.4, color=BAD, alpha=.10, lw=0)
    ax.axvline(1, color=INK, ls="--", lw=1.2); ax.set_yscale("log"); ax.set_xlim(.2, 2.4); ax.set_ylim(8e-3, 1e3)
    for x, s, c in ((.6, "works", OK), ((1 + latch) / 2, "hysteresis", GOLD), ((latch + 2.4) / 2, "latched", BAD)): ax.text(x, 380, s, ha="center", color=c, fontweight="bold")
    ax.set_xlabel(r"matching number  $r_{\rm eff}$"); ax.set_ylabel("hysteresis window (mV)")


def circuit():
    f, ax = plt.subplots(figsize=(11.5, 3.5)); ax.set_xlim(0, 23); ax.set_ylim(-.4, 6.6); ax.axis("off"); ax.set_aspect("equal")
    def inv(x, y, s, col): ax.add_patch(Polygon([(x, y - s), (x, y + s), (x + 1.7 * s, y)], fc=col, ec=INK, lw=1.8)); ax.add_patch(Circle((x + 1.7 * s + .16, y), .16, fc="white", ec=INK, lw=1.6)); return x + 1.7 * s + .32
    w = lambda *p: ax.plot(*zip(*p), color=INK, lw=1.8, solid_capstyle="round", zorder=0); y = 3
    w((.4, y), (1.6, y)); a = inv(1.6, y, .95, "#eef2f6"); w((a, y), (5.6, y))
    ax.add_patch(FancyBboxPatch((5.6, y - 1.35), 5.4, 2.7, boxstyle="round,pad=0,rounding_size=.25", fc="#fff7e6", ec=GOLD, lw=2))
    w((5.6, y), (7.1, y)); w((7.5, y), (8.6, y)); [ax.plot([x, x], [y - .75, y + .75], color=GOLD, lw=4) for x in (7.1, 7.5)]
    z = np.linspace(8.6, 10.2, 9); ax.plot(z, y + np.array([0, .28, -.28, .28, -.28, .28, -.28, .28, 0]), color=INK, lw=1.8); w((10.2, y), (12.9, y))
    b = inv(12.9, y, 1.15, "#e6f0fa"); w((b, y), (17.4, y)); w((17.4, .6), (17.4, 5.4))
    for q in (.6, 2.2, 3.8, 5.4): w((17.4, q), (18.6, q)); inv(18.6, q, .55, "#eef2f6")
    T = lambda x, yy, s, **k: ax.text(x, yy, s, ha="center", **k)
    T(2.5, 1.45, "driver", color=MUTE); T(8.3, 4.85, "ferroelectric layer", color=GOLD, fontweight="bold"); T(7.9, .95, "negative capacitance + damping", color=MUTE, fontsize=11)
    T(11.95, 3.35, r"$V_{\rm int}$"); T(4.6, 3.35, r"$V_{\rm in}$"); T(14.6, .95, "inverter under test", color=BLUE, fontweight="bold"); T(16.3, 3.35, r"$V_{\rm out}$"); ax.text(20.3, 3, "load of\n4 inverters", color=MUTE, va="center")
    save(f, "circuit.png")


def onset():
    f, ax = plt.subplots(figsize=(9.5, 4.8)); window_axes(ax); ax.plot(XW, YW, "o-", color=INK, ms=5, lw=2)
    ax.axhline(1, color=MUTE, ls=":", lw=1.2); ax.text(.24, 1.25, "1 mV criterion", color=MUTE, fontsize=10); ax.set_title("The gate breaks where the rule says: at 1"); save(f, "onset.png")


def miller():
    f, ax = plt.subplots(figsize=(9.5, 4.4)); v, c = C["cin_v"], C["cin_c"] * 1e15; ax.fill_between(v, c, color=BLUE, alpha=.12, lw=0); ax.plot(v, c, color=BLUE, lw=2.6)
    c0, cm = R["E1"]["c0"] * 1e15, R["E1"]["cmax"] * 1e15; vp = R["E1"]["vpk"]; ax.plot([vp], [cm], "o", color=BAD, ms=9)
    ax.annotate(f"peak {cm:.2f} fF\nwhile switching", (vp, cm), (vp + .13, cm - .12), color=BAD, fontweight="bold", va="center", arrowprops=dict(arrowstyle="-", color=BAD)); ax.text(.02, c0 + .1, f"{c0:.2f} fF at rest", color=INK)
    ax.set_xlim(0, 1); ax.set_ylim(0, 2.4); ax.set_xlabel("gate voltage (V)"); ax.set_ylabel("gate capacitance (fF)"); ax.set_title(f"Size for the peak: it is {cm / c0:.1f} times the resting value"); save(f, "gate_capacitance.png")


def yields():
    f, ax = plt.subplots(figsize=(9.5, 4.6)); e = R["E5"]
    for TC, col, n in ((700., BLUE, r"weak temperature shift ($T_C$ = 700 K)"), (450., BAD, r"strong temperature shift ($T_C$ = 450 K)")):
        rs = sorted({d["r_nom"] for d in e}); y = [100 * (1 - np.mean([d["fail"] for d in e if d["r_nom"] == r and d["TC"] == TC])) for r in rs]; ax.plot(rs, y, "o-", color=col, lw=2.6, ms=8, label=n)
        for r, v in zip(rs, y):
            if 0 < v < 100: ax.annotate(f"{v:g} %", (r, v), textcoords="offset points", xytext=(10, 4), color=col, fontweight="bold")
    ax.axvline(.8, color=MUTE, ls=":", lw=1.4); ax.text(.797, 78, "20 % margin", rotation=90, ha="right", va="center", color=MUTE); ax.set_ylim(-4, 108); ax.set_xlim(.38, .83); ax.legend(frameon=False, loc="lower left")
    ax.set_xlabel(r"design ratio $r_{\rm nom}$"); ax.set_ylabel("gates without hysteresis (%)"); c = R["E5_corner"]; ax.set_title(f"A fixed 20 % margin is not enough at {int(c[2])} °C"); save(f, "yield.png")


def pdp():
    f, axs = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True); e = R["E3"]
    for ax, v in zip(axs, (1.0, .5)):
        b = next(d for d in e if d["vdd"] == v and d["r"] is None); B = b["e_tot"] * b["tpd"]; rs = (.5, .7, .8, .9)
        y = [100 * (next(d for d in e if d["vdd"] == v and d["r"] == r and d["ref"] == "mid" and abs(d["rho"] - .01) < 1e-9)) ["e_tot"] * next(d for d in e if d["vdd"] == v and d["r"] == r and d["ref"] == "mid" and abs(d["rho"] - .01) < 1e-9)["tpd"] / B - 100 for r in rs]
        ax.bar([str(r) for r in rs], y, color=[BAD if q > 0 else OK for q in y], width=.62); ax.axhline(0, color=INK, lw=1.2); ax.set_xlabel(r"design ratio $r$"); ax.grid(axis="x", visible=False)
        for i, q in enumerate(y): ax.text(i, q + (1.2 if q > 0 else -1.2), f"{q:+.1f} %", ha="center", va="bottom" if q > 0 else "top", fontweight="bold", color=BAD if q > 0 else OK)
        ax.set_title(f"{v:g} V supply: " + ("worse" if v == 1 else "better")); ax.set_ylim(-22, 32)
    axs[0].set_ylabel("delay x power against plain CMOS"); f.tight_layout(); save(f, "delay_power.png")


def animation():
    f, (a, b) = plt.subplots(1, 2, figsize=(11.5, 4.8), gridspec_kw={"width_ratios": [1, 1.1]}); f.subplots_adjust(left=.07, right=.985, bottom=.14, top=.86, wspace=.24)
    v = S["vin"]; up, = a.plot([], [], color=BLUE, lw=3, label="input rising"); dn, = a.plot([], [], color=GOLD, lw=3, ls=(0, (4, 2)), label="input falling"); a.set_xlim(0, 1); a.set_ylim(-.05, 1.08)
    a.set_xlabel("input (V)"); a.set_ylabel("output (V)"); a.legend(frameon=False, loc="upper right", fontsize=11); t = a.set_title(""); window_axes(b); b.plot(XW, YW, color=MUTE, lw=2); dot, = b.plot([], [], "o", ms=13, mec="white", mew=2); b.set_title("Where that gate sits")
    n = len(S["r"]); order = [0] * 5 + list(range(n)) + [n - 1] * 12
    def step(i):
        k = order[i]; q = float(S["r_eff"][k]); w = S["window"][k] * 1e3; good = bool(S["works"][k]); up.set_data(v, S["up"][k]); dn.set_data(v, S["dn"][k]); c = OK if q < 1 else GOLD if good else BAD
        t.set_text(f"$r_{{\\rm eff}}$ = {q:.2f}:  " + ("one clean curve" if q < 1 else "two curves" if good else "stuck")); t.set_color(c); dot.set_data([q], [w if good else 200]); dot.set_color(c); return up, dn, t, dot
    FuncAnimation(f, step, frames=len(order)).save(H / "hysteresis.gif", writer=PillowWriter(fps=6), dpi=80); plt.close(f); print("hysteresis.gif", len(order))


if __name__ == "__main__":
    circuit(); onset(); miller(); yields(); pdp(); animation()
