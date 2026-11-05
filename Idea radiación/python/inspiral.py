# -*- coding: utf-8 -*-
"""Integracion de la orbita ecuatorial completa con la fuerza de Lorentz + Landau-Lifshitz
(+ termino de Ricci opcional), en tiempo propio tau. Estado y = (t, r, phi, u^t, u^r, u^phi).
Las aceleraciones vienen de ll_simbolico.py (Christoffel y f^mu construidos con sympy)."""
import numpy as np
from scipy.integrate import solve_ivp
from ll_simbolico import numerico
from radiacion_modelo import circular, Bf

fG, fL, fLL, fR = numerico()


def rhs_factory(k, Qh, G, eps, ricci=False):
    # q*Q = k: se usa Q = Qh en la metrica y q = k/Qh en el campo (si Qh = 0, Q chico)
    Qc = Qh if Qh != 0 else 1e-8
    qc = k/Qc

    def rhs(tau, y):
        _, r, _, ut, ur, uph = y
        args = (r, ut, ur, uph, 1., Qc, G, qc, eps)
        a = np.add(fG(*args), fL(*args))
        if eps:
            a = a + np.array(fLL(*args))
            if ricci:
                a = a + np.array(fR(*args))
        return [ut, ur, uph, a[0], a[1], a[2]]
    return rhs, Qc, qc


def energia(y, k, Qh, G):
    """E = B u^t + k/r (conservada sin radiacion), J = r^2 u^phi."""
    r, ut, uph = y[1], y[3], y[5]
    return Bf(r, Qh, G)*ut + k/r, r**2*uph


def integrar(r0, k, Qh=0., G=0., eps=1e-3, ricci=False, tau_max=None, r_stop=None, rtol=1e-11,
             max_step=np.inf):
    E0, J0, ut0, uph0, Om0 = circular(r0, k, Qh, G)
    rhs, _, _ = rhs_factory(k, Qh, G, eps, ricci)
    eventos = []
    if r_stop is not None:
        ev = lambda tau, y: y[1] - r_stop
        ev.terminal = True
        eventos.append(ev)
    return solve_ivp(rhs, (0, tau_max), [0., r0, 0., ut0, 0., uph0], method="DOP853",
                     rtol=rtol, atol=1e-13, events=eventos or None, dense_output=False,
                     max_step=max_step)
