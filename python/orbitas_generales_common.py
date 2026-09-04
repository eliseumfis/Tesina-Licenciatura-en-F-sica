#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Modulo comun (parametros, P5, Veff, r_U(K)/E_U(K), horizontes, sector
angular/azimutal) reusado por todas las figuras plot_orbitas_generales_*.py.
No genera figuras por si mismo."""
import numpy as np
from scipy import optimize
from scipy.integrate import cumulative_trapezoid

# Parametros de referencia OBLIGATORIOS del proyecto
M, Q, gam = 1.0, 0.8, 0.05
Qe, Qm = 0.48, 0.64
m, q = 1.0, 0.5
K, J = 4.0, 3.0

horiz = np.roots([-gam, 1, -2*M, Q**2])
r_minus, r_plus, r_pp = sorted(horiz[np.abs(horiz.imag) < 1e-9].real)

Jcal = np.sqrt(K**2 + q**2*Qm**2)
xi0 = -q*Qm*J/Jcal**2
Acal = K*np.sqrt(Jcal**2 - J**2)/Jcal**2
period_ang = 2*np.pi/Jcal


def B(r):
    return 1 - 2*M/r + Q**2/r**2 - gam*r


def Veff(r, Kv=K):
    f = B(r)*(m**2 + Kv**2/r**2)
    return q*Qe/r + np.sqrt(np.maximum(f, 0.0))


def P5_coeffs(E, Kv=K):
    a5 = m**2*gam
    a4 = E**2 - m**2
    a3 = 2*m**2*M + Kv**2*gam - 2*E*q*Qe
    a2 = q**2*Qe**2 - m**2*Q**2 - Kv**2
    a1 = 2*M*Kv**2
    a0 = -Kv**2*Q**2
    return [a5, a4, a3, a2, a1, a0]


def P5(r, E, Kv=K):
    a5, a4, a3, a2, a1, a0 = P5_coeffs(E, Kv)
    return a5*r**5 + a4*r**4 + a3*r**3 + a2*r**2 + a1*r + a0


def P5p(r, E, Kv=K):
    a5, a4, a3, a2, a1, a0 = P5_coeffs(E, Kv)
    return 5*a5*r**4 + 4*a4*r**3 + 3*a3*r**2 + 2*a2*r + a1


def r_U_E_U(Kv=K):
    res = optimize.minimize_scalar(lambda r: -Veff(r, Kv), bounds=(r_plus*1.0001, r_pp*0.9999),
                                    method="bounded", options={"xatol": 1e-14})
    return res.x, Veff(res.x, Kv)


R_U, E_U = r_U_E_U(K)


def real_roots(E, Kv=K):
    r_ = np.roots(P5_coeffs(E, Kv))
    return np.sort(r_[np.abs(r_.imag) < 1e-6].real)


def theta_of_lambda(lam, lam0=0.0):
    xi = xi0 + Acal*np.cos(Jcal*(lam - lam0))
    return np.arccos(np.clip(xi, -1, 1)), xi


def phi_of_lambda_quadrature(lam, lam0=0.0):
    """dphi/dlambda por cuadratura acumulada (robusto para lambda-rangos
    largos, evita el problema de rama de tan(psi/2) cada pi)."""
    th, xi = theta_of_lambda(lam, lam0)
    u = J + q*Qm*xi
    dphidlam = u/(1 - xi**2)
    phi = np.concatenate([[0.0], cumulative_trapezoid(dphidlam, lam)])
    return phi, dphidlam


def setup_fonts():
    import matplotlib.font_manager as fm
    for _path in ("/home/claude/.fonts/EBGaramond-Variable.ttf",
                  "/home/claude/.fonts/EBGaramond-Italic-Variable.ttf"):
        try:
            fm.fontManager.addfont(_path)
        except FileNotFoundError:
            pass
