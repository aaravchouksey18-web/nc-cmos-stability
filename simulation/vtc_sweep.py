"""Transfer curves for a range of matching ratios, used by the animation. python vtc_sweep.py -> results/vtc_sweep.npz"""
from multiprocessing import Pool
import numpy as np
from ncsim import *

RATIOS = np.round(np.concatenate([np.arange(0.4, 1.0, 0.1), np.arange(1.0, 2.31, 0.05)]), 3)


def point(args):
    r, cmax = args
    h = hysteresis(afe_for_r(r, cmax))
    return h["grid"], h["vout_up"], h["vout_dn"], h["dvm"], h["functional"]


if __name__ == "__main__":
    cv = cin_curve()
    out = Pool(8).map(point, [(r, cv["cmax"]) for r in RATIOS])
    reff = [r_eff(cv, *fe_values(afe_for_r(r, cv["cmax"]), 300.15)[:2]) for r in RATIOS]
    np.savez_compressed("results/vtc_sweep.npz", r=RATIOS, r_eff=reff, vin=out[0][0], up=[o[1] for o in out], dn=[o[2] for o in out],
                        window=[o[3] for o in out], works=[o[4] for o in out])
    print(len(RATIOS), "curves")
