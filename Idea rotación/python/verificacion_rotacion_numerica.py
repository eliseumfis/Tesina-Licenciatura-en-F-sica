#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verificacion numerica de rot_modelo.py (correr ANTES de cualquier figura, MCMC o notebook).

  1. Kerr: Omega_phi, Omega_r, Omega_th contra Okazaki et al. (1987) e ISCO contra Bardeen et al.
  2. Kerr-Newman neutro y con quintaesencia: Omega_K cerrada sqrt(r - Q^2 - gamma r^3/2)/(r^2 + a sqrt(.)),
     ISCO de Reissner-Nordstrom extremo (= 4M) y raiz triple R = R' = R'' = 0 resuelta aparte.
  3. Estatico (a = 0) cargado con quintaesencia: contra ../../Parte observacional (QPOs)/python/qpos_modelo.py,
     y Omega_th = Omega_phi exacto.
  4. E, L de la orbita circular contra fsolve de R = R' = 0 (sistema independiente).
  5. Integracion directa de las ecuaciones de Hamilton (metrica completa en (r, th)) de una orbita
     levemente perturbada con a, Q, q, gamma != 0: periodos radial y vertical en tiempo coordenado.
  6. Horizontes: Delta = 0 coincide con el polinomio estatico con Q^2 -> Q^2 + a^2.
"""
import os
import sys
import numpy as np
import sympy as sp
from scipy.optimize import fsolve
from scipy.integrate import solve_ivp
import rot_modelo as rm

AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(AQUI, "..", "..", "Parte observacional (QPOs)", "python"))
import qpos_modelo as qm   # noqa: E402

ok_total = []


def informa(nombre, err, tol):
    ok = bool(err < tol)
    ok_total.append(ok)
    print(f"{'OK   ' if ok else 'FALLA'} {nombre:70s} err = {err:.2e}")


# 1. Kerr ----------------------------------------------------------------------------------
err = 0.
for a in (0., 0.3, 0.7, 0.95, -0.5):
    for x in (6.5, 8., 12., 25.):
        if x < rm.kerr_isco(a) + 0.5 or (a < 0 and x < 8):
            continue
        f = rm.frecuencias_orbita(x, a)
        g = rm.kerr_frecuencias(x, a)
        err = max(err, max(abs(f[i]/g[i] - 1) for i in range(3)))
informa("Kerr: (Omega_phi, Omega_r, Omega_th) vs Okazaki et al. 1987", err, 1e-11)
err = max(abs(rm.isco(a)[0] - rm.kerr_isco(a)) for a in (0., 0.29, 0.5, 0.9, 0.99))
informa("Kerr: ISCO prograda vs Bardeen-Press-Teukolsky", err, 1e-8)
Z1 = 1 + 0.75**(1/3)*(1.5**(1/3) + 0.5**(1/3)); Z2 = np.sqrt(0.75 + Z1**2)
err = abs(rm.isco(0.5, prograda=False)[0] - (3 + Z2 + np.sqrt((3 - Z1)*(3 + Z1 + 2*Z2))))
informa("Kerr: ISCO retrograda a = 0.5 vs BPT (rama +)", err, 1e-8)

# 2. Kerr-Newman (+ quintaesencia), particula neutra ---------------------------------------
err = 0.
for a, Q, G in ((0.5, 0.6, 0.), (0.3, 0.3, 0.001), (0.8, 0.4, 0.003)):
    for x in (5., 7., 11.):
        s = np.sqrt(x - Q**2 - G*x**3/2)
        W = [w for w in rm.omegas_circulares(x, a, Q, 0., G) if w > 0][0]
        err = max(err, abs(W/(s/(x**2 + a*s)) - 1))
informa("Omega_K = sqrt(r - Q^2 - gamma r^3/2)/(r^2 + a sqrt(.)) (KN + Kiselev)", err, 1e-12)
informa("Reissner-Nordstrom extremo (Q = M): ISCO = 4M", abs(rm.isco(0., 1.)[0] - 4.), 1e-7)


def triple(a, Q, k, G, x0, E0, L0):
    """Resuelve R = R' = R'' = 0 en (x, E, L) con derivadas simbolicas (sistema independiente)."""
    xx, EE, LL = sp.symbols("x E L")
    R = ((xx**2 + a**2)*EE - a*LL - k*xx)**2 - (xx**2 - 2*xx + a**2 + Q**2 - G*xx**3)*(xx**2 + (LL - a*EE)**2)
    fs = sp.lambdify((xx, EE, LL), [R, sp.diff(R, xx), sp.diff(R, xx, 2)])
    return fsolve(lambda v: fs(*v), [x0, E0, L0], xtol=1e-14)


for a, Q, k, G in ((0.6, 0.5, 0., 0.), (0.4, 0.3, 0.15, 0.001), (0.7, 0.3, -0.6, 0.001)):
    xi, _ = rm.isco(a, Q, k, G)
    c = rm.circular(xi*1.0001, a, Q, k, G)
    sol = triple(a, Q, k, G, xi, c["E"], c["L"])
    informa(f"ISCO (a,Q,k,G)=({a},{Q},{k},{G}) vs R=R'=R''=0  [x={sol[0]:.6f}]", abs(sol[0] - xi), 1e-7)

# 3. Estatico cargado con quintaesencia ------------------------------------------------------
err = errt = 0.
for Q, k, G in ((0.3, 0.15, 0.001), (0.8, -1.5, 0.), (0.5, 0.4, 0.002)):
    for x in (7., 9., 14.):
        c0 = qm.circular(x, Q, k, G)
        f = rm.frecuencias_orbita(x, 0., Q, k, G)
        if c0 is None or f is None:
            continue
        err = max(err, abs(f[0]/c0[2] - 1), abs(f[1]/c0[3] - 1))
        errt = max(errt, abs(f[2]/f[0] - 1))
informa("a = 0: (Omega_phi, Omega_r) vs qpos_modelo (orbita cargada estatica)", err, 1e-10)
informa("a = 0: Omega_th = Omega_phi (sin precesion nodal)", errt, 1e-12)

# 4. E, L contra fsolve de R = R' = 0 ---------------------------------------------------------
err = 0.
for a, Q, k, G, x in ((0.5, 0.3, 0.15, 0.001, 8.), (0.9, 0.4, -0.8, 0.0, 6.), (-0.4, 0.3, 0.3, 0.002, 10.)):
    c = rm.circular(x, a, Q, k, G)
    D = rm.Delta(x, a, Q, G)

    def ec(v):
        E, L = v
        P = (x**2 + a**2)*E - a*L - k*x
        return [P**2 - D*(x**2 + (L - a*E)**2),
                2*P*(2*x*E - k) - (2*x - 2 - 3*G*x**2)*(x**2 + (L - a*E)**2) - 2*x*D]
    E, L = fsolve(ec, [c["E"]*1.01, c["L"]*0.99], xtol=1e-14)
    err = max(err, abs(E - c["E"]), abs(L - c["L"]))
informa("(E, L) de la cuartica en Omega vs fsolve(R = R' = 0)", err, 1e-10)

# 5. Integracion directa de Hamilton ----------------------------------------------------------
tt, rr, th = sp.symbols("t r theta")
pr, pth, EE, LL = sp.symbols("p_r p_th E L")
a, Q, Qe, q, G = 0.6, 0.3, 0.3, 0.5, 0.001          # k = q Qe = 0.15
k = q*Qe
Sig = rr**2 + a**2*sp.cos(th)**2
Dl = rr**2 - 2*rr + a**2 + Q**2 - G*rr**3
s2 = sp.sin(th)**2
gtt = -((rr**2 + a**2)**2 - a**2*Dl*s2)/(Sig*Dl)
gtp = -a*(rr**2 + a**2 - Dl)/(Sig*Dl)
gpp = (Dl - a**2*s2)/(Sig*Dl*s2)
At = -Qe*rr/Sig
Ap = Qe*rr*a*s2/Sig
Pt, Pp = -EE - q*At, LL - q*Ap
H = sp.Rational(1, 2)*(gtt*Pt**2 + 2*gtp*Pt*Pp + gpp*Pp**2 + Dl/Sig*pr**2 + pth**2/Sig)
vars_ = (rr, th, pr, pth, EE, LL)
rhs = sp.lambdify(vars_, [sp.diff(H, pr), sp.diff(H, pth), -sp.diff(H, rr), -sp.diff(H, th),
                          -sp.diff(H, EE)])        # dt/dtau = dH/dp_t = -dH/dE
Hf = sp.lambdify(vars_, H)
x0 = 9.0
c = rm.circular(x0, a, Q, k, G)
E0, L0 = c["E"], c["L"]
informa("H = -1/2 en la orbita circular", abs(Hf(x0, np.pi/2, 0, 0, E0, L0) + 0.5), 1e-12)
Op, Or, Ot = np.sqrt([c["Op"]**2, c["Or2"], c["Ot2"]])


def f_ivp(tau, y):
    r_, th_, pr_, pth_, _ = y
    return rhs(r_, th_, pr_, pth_, E0, L0)


eps = 1e-5
y0 = [x0, np.pi/2, eps, eps*x0, 0.]
T = 12*2*np.pi/min(Or, Ot)/c["ut"]
sol = solve_ivp(f_ivp, (0, T), y0, rtol=1e-12, atol=1e-14, dense_output=True, max_step=0.5)
tau = np.linspace(0, T, 400000)
r_, th_, pr_, pth_, t_ = sol.sol(tau)


def periodo(senal, tcoord):
    """Periodo medio en t de una senal casi armonica: cruces ascendentes por cero."""
    i = np.where((senal[:-1] < 0) & (senal[1:] >= 0))[0]
    tc = tcoord[i] - senal[i]*(tcoord[i + 1] - tcoord[i])/(senal[i + 1] - senal[i])
    return np.mean(np.diff(tc))


Or_num = 2*np.pi/periodo(pr_, t_)
Ot_num = 2*np.pi/periodo(pth_, t_)
print(f"      a={a}, Q={Q}, qQe={k}, gamma={G}, r0={x0}:  Omega_r {Or:.10f} vs {Or_num:.10f};"
      f"  Omega_th {Ot:.10f} vs {Ot_num:.10f}")
informa("Omega_r analitica vs integracion de Hamilton (perturbacion 1e-5)", abs(Or_num/Or - 1), 1e-6)
informa("Omega_th analitica vs integracion de Hamilton", abs(Ot_num/Ot - 1), 1e-6)

# 6. Horizontes -------------------------------------------------------------------------------
err = 0.
for a, Q, G in ((0.3, 0.8, 0.05), (0.5, 0.3, 0.001), (0.9, 0.0, 0.)):
    h1 = rm.horizontes(a, Q, G)
    h2 = qm.horizontes(np.sqrt(Q**2 + a**2), G)
    err = max(err, np.max(abs(h1 - h2)))
informa("horizontes(a, Q, gamma) = horizontes_estaticos(sqrt(Q^2 + a^2), gamma)", err, 1e-12)
h = rm.horizontes(0., 0.8, 0.05)
informa("a = 0, defaults (Q=0.8, gamma=0.05): (0.397391, 1.810343, 17.792266)",
        np.max(abs(h - [0.397391, 1.810343, 17.792266])), 1e-6)

print(f"\n{sum(ok_total)}/{len(ok_total)} chequeos OK")
sys.exit(0 if all(ok_total) else 1)
