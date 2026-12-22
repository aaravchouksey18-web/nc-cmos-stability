"""Landau-Khalatnikov ferroelectric model and the matching condition.

Static law:   V_FE = a1 Q + a3 Q^3,   a1 = 2 alpha t / A,   a3 = 4 beta t / A^3
Dynamics:     V_FE += rho_eff dQ/dt,  rho_eff = rho t / A
Stable gate:  r_eff = max_Q C_MOS(Q) (|a1| - 3 a3 Q^2) < 1
"""
import numpy as np

# material values: generic HZO-like numbers, replace with measured data when available
ALPHA0 = -1.5e9     # m/F at 300 K
BETA = 6.0e10       # m^5/(F C^2)
TFE = 10e-9         # m
T0 = 300.0
TC_DEFAULT = 450.0  # K, Curie-Weiss temperature assumed for alpha(T)


def alpha_T(Tk, TC=TC_DEFAULT):
    return ALPHA0 * (TC - Tk) / (TC - T0)


def fe_values(afe, Tk, tfe=TFE, rho=1e-3, TC=TC_DEFAULT):
    a = alpha_T(Tk, TC)
    a1 = 2 * a * tfe / afe            # V/C
    a3 = 4 * BETA * tfe / afe**3      # V/C^3
    reff = rho * tfe / afe            # ohm
    cfe = afe / (2 * abs(a) * tfe)    # |C_FE|, F
    return a1, a3, reff, cfe


def fe_subckt(a1, a3, reff):
    # q node holds Q in fC (1 fF integrator), so scale coefficients accordingly
    return f"""
.subckt fe a b
Vs a x 0
Bfe x y V = {a1*1e-15:.6e}*V(q) + {a3*1e-45:.6e}*V(q)*V(q)*V(q)
Rr y b {reff:.6e}
Fq 0 q Vs 1
Cq q 0 1f
Rq q 0 1e15
.ends
"""


def r_eff(cv, a1, a3):
    """Exact quasi-static criterion: max_Q C(Q)(|a1| - 3 a3 Q^2) < 1."""
    return float(np.max(cv["c"] * (abs(a1) - 3*a3*cv["q"]**2)))


def afe_for_r(r, cmax, Tk=300.0, tfe=TFE):
    return 2 * abs(alpha_T(Tk)) * tfe * cmax / r
