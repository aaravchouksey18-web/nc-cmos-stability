"""Transistor-level NC-CMOS simulation harness (ngspice + PTM 45 nm HP + LK B-source FE).

Test benches: input capacitance, hysteresis sweep, FO4 transient, subthreshold sweep. Used by exp.py.
"""
import os, re, subprocess, sys, tempfile, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "model"))
from ferroelectric import *  # noqa: F401,F403  FE model, r_eff, sizing

LIB_FILE = os.path.join(HERE, "ptm45.lib")
if not os.path.exists(LIB_FILE):
    sys.exit("simulation/ptm45.lib is missing. See simulation/README.md for where to get it.")
LIB = open(LIB_FILE).read()

# ---- fixed parameters (Table II) -------------------------------------------
VDD0 = 1.0          # PTM 45 nm HP nominal supply
WN, WP, L = 0.2e-6, 0.4e-6, 45e-9
TR = 20e-12         # ideal-source edge time feeding the driver


def model_card(dvth=0.0, tox_scale=1.0):
    """PTM card with gate tunnelling off (floating internal node, see paper) and a
    global corner shift: dvth > 0 raises |Vth| of both devices (slow), tox_scale scales oxide."""
    s = LIB.replace("igcmod  = 1", "igcmod  = 0").replace("igbmod  = 1", "igbmod  = 0")
    def shift(block, sign):
        block = re.sub(r"vth0\s*=\s*(-?[\d.eE+-]+)", lambda m: f"vth0 = {float(m.group(1)) + sign*dvth:.5f}", block, count=1)
        for k in ("toxe", "toxm"):
            block = re.sub(rf"{k}\s*=\s*([\d.eE+-]+)", lambda m: f"{k} = {float(m.group(1))*tox_scale:.4e}", block, count=1)
        return block
    i = s.index(".model  pmos")
    return shift(s[:i], +1) + shift(s[i:], -1)


CORNERS = {"TT": (0.0, 1.0), "FF": (-0.03, 0.97), "SS": (+0.03, 1.03)}


def corner_of(c):
    return CORNERS[c] if isinstance(c, str) else c


def inv(name, a, y, vdd="vdd", wn=WN, wp=WP):
    return f"Mp{name} {y} {a} {vdd} {vdd} pmos W={wp} L={L}\nMn{name} {y} {a} 0 0 nmos W={wn} L={L}\n"


def fo4(y):
    return "".join(inv(f"L{k}", y, f"l{k}", vdd="vddl") + f"Cl{k} l{k} 0 0.5f\n" for k in range(4))


def run(net, outvars, tstop, tstep, T=27.0, extra=""):
    with tempfile.TemporaryDirectory() as d:
        dat = os.path.join(d, "o.dat")
        open(os.path.join(d, "m.lib"), "w").write(net["lib"])
        cir = f"""* auto
.include m.lib
.options reltol=1e-4 abstol=1e-15 chgtol=1e-19 method=gear maxord=2
.temp {T}
{net['body']}
.control
set wr_singlescale
tran {tstep} {tstop} 0 {tstep}
{extra}
wrdata {dat} {' '.join(outvars)}
.endc
.end
"""
        open(os.path.join(d, "c.cir"), "w").write(cir)
        r = subprocess.run(["ngspice", "-b", "c.cir"], cwd=d, capture_output=True, text=True, timeout=600)
        if not os.path.exists(dat):
            raise RuntimeError(r.stdout[-3000:] + r.stderr[-3000:])
        return np.loadtxt(dat)


# ---- 1. quasi-static input capacitance of the loaded DUT (baseline) -----------
def cin_curve(corner="TT", vdd=VDD0, T=27.0, tsw=1e-5):
    dv, ts = corner_of(corner)
    body = f"""Vdd vdd 0 {vdd}
Vddl vddl 0 {vdd}
Vg g 0 PWL(0 0 1n 0 {1e-9+tsw} {vdd} {2e-9+tsw} {vdd} {2e-9+2*tsw} 0)
{inv('D', 'g', 'out')}{fo4('out')}"""
    d = run({"lib": model_card(dv, ts), "body": body}, ["v(g)", "v(out)", "i(Vg)"], 2e-9 + 2*tsw, tsw/4000, T)
    t, vg, vo, ig = d[:, 0], d[:, 1], d[:, 2], d[:, 3]
    up = (t > 1.05e-9) & (t < 1e-9 + tsw)
    dn = (t > 2e-9 + tsw + 0.05e-9) & (t < 2e-9 + 2*tsw)
    slope = vdd / tsw
    c_up, c_dn = -ig[up] / slope, ig[dn] / slope
    # charge-vs-voltage (forward branch) for the exact r_eff criterion
    v = vg[up]; c = c_up
    q = np.concatenate([[0], np.cumsum(0.5*(c[1:]+c[:-1])*np.diff(v))])
    return dict(v=v, c=c, q=q, cmax=max(c_up.max(), c_dn.max()), c0=float(np.median(c_up[:20])),
                vout=vo[up])


# ---- 2. NC inverter testbench -------------------------------------------------
def dut_body(fe, vdd, stim, driver=True):
    """fe=None -> baseline. Stimulus into driver inverter (if driver) -> vin -> [FE] -> vint -> DUT -> out -> FO4."""
    s = f"Vdd vdd 0 {vdd}\nVddd vddd 0 {vdd}\nVddl vddl 0 {vdd}\nVs s 0 {stim}\n"
    if driver:
        s += inv("R", "s", "vin", vdd="vddd")
    else:
        s += "Vin_short s vin 0\n"
    if fe is None:
        s += "Vfe0 vin vint 0\n"
    else:
        s += fe_subckt(*fe) + "Xfe vin vint fe\n"
    s += inv("D", "vint", "out") + fo4("out")
    return s


def hysteresis(afe, corner="TT", vdd=VDD0, T=27.0, tfe=TFE, TC=TC_DEFAULT, tsw=1e-5):
    """Quasi-static bidirectional sweep, ideal source straight into the FE (no driver)."""
    dv, ts = corner_of(corner)
    a1, a3, reff, _ = fe_values(afe, T + 273.15, tfe, 1e-4, TC)
    stim = f"PWL(0 0 1n 0 {1e-9+tsw} {vdd} {2e-9+tsw} {vdd} {2e-9+2*tsw} 0)"
    d = run({"lib": model_card(dv, ts), "body": dut_body((a1, a3, reff), vdd, stim, driver=False)},
            ["v(vin)", "v(vint)", "v(out)"], 2e-9 + 2*tsw, tsw/4000, T)
    t, vi, vn, vo = d[:, 0], d[:, 1], d[:, 2], d[:, 3]
    up = (t > 1e-9) & (t < 1e-9 + tsw); dn = (t > 2e-9 + tsw) & (t < 2e-9 + 2*tsw)
    grid = np.linspace(0.02*vdd, 0.98*vdd, 400)
    fu = np.interp(grid, vi[up], vn[up]); fd = np.interp(grid, vi[dn][::-1], vn[dn][::-1])
    ou = np.interp(grid, vi[up], vo[up]); od = np.interp(grid, vi[dn][::-1], vo[dn][::-1])
    def vm_raw(sel):
        x, y = vi[sel], vo[sel]
        k = np.where(np.diff(np.sign(y - vdd/2)) != 0)[0]
        if len(k) == 0: return np.nan
        k = k[0]; return x[k] + (vdd/2 - y[k]) * (x[k+1]-x[k]) / (y[k+1]-y[k])
    vmu, vmd = vm_raw(up), vm_raw(dn)
    ok = (ou[0] > 0.9*vdd) and (od[0] > 0.9*vdd) and (ou[-1] < 0.1*vdd) and (od[-1] < 0.1*vdd)
    vm = lambda o: grid[np.argmin(abs(o - vdd/2))]
    return dict(hyst_vint=float(np.max(abs(fu - fd))), dvm=float(abs(vmu - vmd)) if ok else np.inf, functional=ok,
                vint0=float(fu[0]),
                vint_max=float(vn.max()), vm=float(vm(ou)), grid=grid, vint_up=fu, vint_dn=fd, vout_up=ou, vout_dn=od)


def perf(afe, rho, corner="TT", vdd=VDD0, T=27.0, tfe=TFE, TC=TC_DEFAULT, period=1e-9, ncyc=3, vs0=None):
    """Transient: pulse -> driver -> [FE] -> DUT -> FO4. Returns delay/energy/overdrive.
    vs0=None: DC point with driver output at 0 (P=0 at Vin=0, the paper's convention).
    vs0=v: DC point with driver input at v (P=0 at the resulting Vin, e.g. mid-rail)."""
    dv, ts = corner_of(corner)
    fe = None if afe is None else fe_values(afe, T + 273.15, tfe, rho, TC)[:3]
    if vs0 is None:
        stim = f"PULSE({vdd} 0 0.2n {TR} {TR} {period/2-TR} {period})"  # driver output starts at 0 -> P=0 at Vin=0
    else:
        pts = [(0, vs0), (0.15e-9, vs0), (0.2e-9, vdd)]
        for k in range(ncyc):
            t0 = 0.2e-9 + k*period
            pts += [(t0 + 1e-15, vdd), (t0 + TR, 0), (t0 + period/2, 0), (t0 + period/2 + TR, vdd), (t0 + period, vdd)]
        stim = "PWL(" + " ".join(f"{a:.6e} {b}" for a, b in pts) + ")"
    tstop = 0.2e-9 + ncyc*period
    d = run({"lib": model_card(dv, ts), "body": dut_body(fe, vdd, stim)},
            ["v(vin)", "v(vint)", "v(out)", "i(Vdd)", "i(Vddd)"], tstop, 0.5e-12, T)
    t, vi, vn, vo, idd, iddd = (d[:, k] for k in (0, 1, 2, 3, 4, 5))
    def cross(x, lvl, rising):
        s = np.sign(x - lvl); idx = np.where(np.diff(s) > 0)[0] if rising else np.where(np.diff(s) < 0)[0]
        return np.array([t[i] + (lvl - x[i]) * (t[i+1]-t[i]) / (x[i+1]-x[i]) for i in idx])
    h = vdd / 2
    # last full cycle only
    t0 = 0.2e-9 + (ncyc-1)*period
    vin_r = cross(vi, h, True); vin_f = cross(vi, h, False); out_r = cross(vo, h, True); out_f = cross(vo, h, False)
    pick = lambda a: a[a > t0][0]
    tin_r, tin_f = pick(vin_r), pick(vin_f)
    tphl = pick(out_f[out_f > tin_r] if len(out_f[out_f > tin_r]) else out_f) - tin_r
    tplh = out_r[out_r > tin_f][0] - tin_f
    m = (t >= t0) & (t <= t0 + period)
    e_dut = -np.trapezoid(idd[m], t[m]) * vdd
    e_drv = -np.trapezoid(iddd[m], t[m]) * vdd
    return dict(tphl=tphl, tplh=tplh, tpd=(tphl+tplh)/2, e_dut=e_dut, e_drv=e_drv, e_tot=e_dut+e_drv,
                vint_max=float(vn[m].max()), vint_min=float(vn[m].min()))


def ss_curve(afe, corner="TT", vdd=VDD0, T=27.0, tfe=TFE, TC=TC_DEFAULT, tsw=4e-6):
    """Pull-down current vs Vin with the output pinned at VDD (no Miller), for SS."""
    dv, ts = corner_of(corner)
    s = f"Vdd vdd 0 {vdd}\nVs vin 0 PWL(0 0 1n 0 {1e-9+tsw} {vdd})\nVo out 0 {vdd}\n"
    if afe is None:
        s += "Vfe0 vin vint 0\n"
    else:
        s += fe_subckt(*fe_values(afe, T + 273.15, tfe, 1e-4, TC)[:3]) + "Xfe vin vint fe\n"
    s += inv("D", "vint", "out")
    d = run({"lib": model_card(dv, ts), "body": s}, ["v(vin)", "v(vint)", "i(Vo)"], 1e-9 + tsw, tsw/4000, T)
    m = d[:, 0] > 1.02e-9
    vin, vint, idn = d[m, 1], d[m, 2], -d[m, 3]
    return vin, vint, idn


def ss_metrics(vin, idn):
    """SS averaged over the first two decades above Ioff, and minimum point SS."""
    lg = np.log10(np.maximum(idn, 1e-18)); i0 = lg[0]
    v1 = np.interp(i0 + 0.1, lg, vin); v2 = np.interp(i0 + 2.1, lg, vin)
    g = np.gradient(lg, vin); m = (vin > 0.01) & (lg < i0 + 3)
    return dict(ioff=float(idn[0]), ion=float(idn[-1]), ss_avg=float((v2 - v1) / 2 * 1e3), ss_min=float(1e3 / g[m].max()))


if __name__ == "__main__":
    cv = cin_curve()
    print(json.dumps({k: (v if np.isscalar(v) else None) for k, v in cv.items()}, indent=1))
