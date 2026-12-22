"""All experiments: input capacitance, stability sweep, delay and energy, 27 PVT corners, Monte Carlo.

Run: python exp.py   (about 4 minutes, writes results/results.json and results/curves.npz)"""
import json, itertools, time
from multiprocessing import Pool
import numpy as np
from scipy.optimize import brentq
from ncsim import *

RHO_MAIN = 1e-2          # ohm*m, main LK damping value (swept separately)
R_DESIGN = [0.5, 0.6, 0.7, 0.8, 0.9]
TCS = [450.0, 700.0]
HYST_TOL = 1e-3          # V: DeltaVM above this (10 us sweep) counts as hysteretic


def fails(h):
    return (not h["functional"]) or h["dvm"] > HYST_TOL


# ---------- E2: stability sweep at TT -----------------------------------------
def e2_point(args):
    r, cmax = args
    afe = afe_for_r(r, cmax)
    h = hysteresis(afe)
    return dict(r=r, dvm=h["dvm"], functional=h["functional"], vint_max=h["vint_max"], vm=h["vm"])


# ---------- E4: PVT corners ----------------------------------------------------
def e4_cin(args):
    pc, v, T = args
    cv = cin_curve(pc, v, T)
    return (pc, v, T), cv


def e4_point(args):
    (pc, v, T), r_nom, TC, cmax_nom, cv = args
    afe = afe_for_r(r_nom, cmax_nom)
    a1, a3, _, cfe = fe_values(afe, T + 273.15, TFE, 1e-4, TC)
    h = hysteresis(afe, pc, v, T, TFE, TC)
    return dict(pc=pc, vdd=v, T=T, r_nom=r_nom, TC=TC, r_simple=cv["cmax"] / cfe, r_eff=r_eff(cv, a1, a3),
                dvm=h["dvm"], functional=h["functional"], fail=fails(h))


# ---------- E5: Monte Carlo at the worst corner --------------------------------
def e5_cin(args):
    k, dv, ts, v, T = args
    return k, cin_curve((dv, ts), v, T)


def e5_point(args):
    k, (dv, ts), v, T, tfe, afe_scale, r_nom, TC, cmax_nom, cv = args
    afe = afe_for_r(r_nom, cmax_nom) * afe_scale
    a1, a3, _, _ = fe_values(afe, T + 273.15, tfe, 1e-4, TC)
    h = hysteresis(afe, (dv, ts), v, T, tfe, TC)
    return dict(k=k, r_nom=r_nom, TC=TC, r_eff=r_eff(cv, a1, a3), fail=fails(h), dvm=h["dvm"])


def mid_rail_input(vdd, corner="TT"):
    f = lambda x: run({"lib": model_card(*corner_of(corner)), "body": dut_body(None, vdd, f"DC {x}")},
                      ["v(vin)"], 1e-12, 1e-12)[0, 1] - vdd / 2
    return brentq(f, 0.2 * vdd, 0.8 * vdd, xtol=1e-5)


def e3_point(args):
    r, rho, vdd, ref, cmax = args
    per = 1e-9 if vdd >= 0.8 else 10e-9
    vs0 = None if ref == "zero" else mid_rail_input(vdd)
    p = perf(None if r is None else afe_for_r(r, cmax), rho, vdd=vdd, period=per, vs0=vs0)
    p.update(r=r, rho=rho, vdd=vdd, ref=ref, period=per)
    return p


if __name__ == "__main__":
    t0 = time.time()
    res = {}
    pool = Pool(8)
    # ---- E1
    cv = cin_curve()
    cmax = cv["cmax"]
    res["E1"] = dict(cmax=cmax, c0=cv["c0"], vpk=float(cv["v"][np.argmax(cv["c"])]))
    curves = dict(cin_v=cv["v"], cin_c=cv["c"], cin_q=cv["q"])
    print("E1", res["E1"], time.time() - t0, flush=True)

    # ---- E2
    rs = list(np.round(np.arange(0.3, 2.61, 0.05), 3))
    e2 = pool.map(e2_point, [(r, cmax) for r in rs])
    for d in e2:
        a1, a3, _, _ = fe_values(afe_for_r(d["r"], cmax), 300.15)
        d["r_eff"] = r_eff(cv, a1, a3)
    res["E2"] = e2
    for r in (0.8, 2.0):
        h = hysteresis(afe_for_r(r, cmax))
        curves.update({f"vtc_{r}_{k}": h[k] for k in ("grid", "vint_up", "vint_dn", "vout_up", "vout_dn")})
    print("E2 done", time.time() - t0, flush=True)

    # ---- E3: performance (TT)
    jobs = []
    for vdd in (1.0, 0.5):
        jobs.append((None, 0.0, vdd, "zero", cmax))
        for r in (0.5, 0.7, 0.8, 0.9):
            for ref in ("zero", "mid"):
                jobs.append((r, RHO_MAIN, vdd, ref, cmax))
        for rho in (1e-3, 1e-1):
            jobs.append((0.8, rho, vdd, "mid", cmax))
    res["E3"] = pool.map(e3_point, jobs)
    ss = {"base": ss_metrics(*ss_curve(None)[::2])}
    for r in (0.5, 0.7, 0.8, 0.9):
        ss[str(r)] = ss_metrics(*ss_curve(afe_for_r(r, cmax))[::2])
    res["SS"] = ss
    vin, vint, idn = ss_curve(None); curves.update(ss_vin=vin, ss_base=idn)
    vin, vint, idn = ss_curve(afe_for_r(0.8, cmax)); curves.update(ss_nc08=idn, ss_vin08=vin, ss_vint08=vint)
    print("E3 done", time.time() - t0, flush=True)

    # ---- E4: 27 PVT corners x r_nom x TC
    grid = list(itertools.product(["SS", "TT", "FF"], [0.9, 1.0, 1.1], [-40.0, 27.0, 125.0]))
    cins = dict(pool.map(e4_cin, grid))
    jobs = [(g, r, TC, cmax, cins[g]) for g in grid for r in R_DESIGN for TC in TCS]
    res["E4"] = pool.map(e4_point, jobs)
    res["E4_cmax"] = {f"{g[0]}/{g[1]}/{g[2]}": cins[g]["cmax"] for g in grid}
    print("E4 done", time.time() - t0, flush=True)

    # ---- E5: MC at the worst corner (max C_max at T_min)
    worst = max((g for g in grid if g[2] == -40.0), key=lambda g: cins[g]["cmax"])
    res["E5_corner"] = worst
    rng = np.random.default_rng(2381)
    N = 200
    dvs = rng.normal(0, 0.015, N); tss = rng.normal(1, 0.01, N)
    tfes = TFE * rng.normal(1, 0.03, N); ascs = rng.normal(1, 0.03, N)
    base_dv, base_ts = CORNERS[worst[0]]
    mc_cins = dict(pool.map(e5_cin, [(k, base_dv + dvs[k], base_ts * tss[k], worst[1], worst[2]) for k in range(N)]))
    jobs = [(k, (base_dv + dvs[k], base_ts * tss[k]), worst[1], worst[2], tfes[k], ascs[k], r, TC, cmax, mc_cins[k])
            for k in range(N) for r in [0.4, 0.5, 0.6, 0.7, 0.8] for TC in TCS]
    res["E5"] = pool.map(e5_point, jobs)
    print("E5 done", time.time() - t0, flush=True)

    json.dump(res, open("results/results.json", "w"), indent=1, default=float)
    np.savez("results/curves.npz", **curves)
    print("total", time.time() - t0)
