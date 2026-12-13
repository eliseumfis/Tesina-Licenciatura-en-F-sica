#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Capitulo 9 (QPOs): verificacion numerica de todo lo nuevo y figuras.

Reutiliza (solo lectura) el modelo y las cadenas MCMC de `Parte observacional (QPOs)/`:
qpos_modelo.py (frecuencias), resultados/resumen_qpos.json y cadenas_qpos.npz.

Convenciones de la tesina (cap. 8): m = 1 (q carga especifica), A_t = -Q_e/r, Q_m = 0 salvo
donde se dice, Q = Q_e, B(r) = 1 - 2M/r + Q^2/r^2 - gamma r,
R(r) = (E - qQ/r)^2 - B (1 + J^2/r^2),  Omega_phi y Omega_r de la ec. eq:epi (8.4).

Partes:
 (A) orbitas circulares en forma cerrada (cuadratica en w) y R'' = ec. 8.5          [simbolico]
 (B) ventana ISCO-OSCO del cap. 8 (M=1, Q=0.3, gamma=0.001, q=0) y los DOS radios 3:2;
     aproximaciones de campo debil r_OSCO ~ sqrt(2M/(3 gamma)), r_3:2 ~ sqrt(8M/(13 gamma))
 (C) caso dionico con particula cargada: Omega_psi = (J_Poincare/K) Omega_phi, verificado con
     el Hamiltoniano completo con A_phi = -Q_m cos(theta)                                [4D]
 (D) campo del monopolo en el horizonte y en la ISCO, en gauss (Ghosh et al. 2021, Fig. 2),
     numero de Dirac n = Q_m/g_D, eficiencia eta = 1 - E_ISCO, escalas de carga
 (E) figuras: cap9_ventana, cap9_problema_masa, cap9_trazas, cap9_Q_k, cap9_corner_gro,
     cap9_campo_monopolo  ->  TesinaParte2/cap09_qpos/graficos/
Uso (desde la raiz del repo):  python TesinaParte2/cap09_qpos/python/cap9_qpos.py
"""
import io
import json
import os
import sys
import time

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.normpath(os.path.join(AQUI, "..", "..", ".."))
QPO = os.path.join(RAIZ, "Parte observacional (QPOs)")
OUT = os.path.normpath(os.path.join(AQUI, "..", "graficos"))
sys.path.insert(0, os.path.join(QPO, "python"))
from qpos_modelo import FUENTES, NU0, circular  # noqa: E402

RESUMEN = {}          # numeros clave que se imprimen al final (y que cita el .tex)


def titulo(s):
    print("\n" + "=" * 78 + "\n" + s + "\n" + "=" * 78)


# =====================================================================================
titulo("(A) Orbitas circulares en forma cerrada (A_t = -Q_e/r, Q_m = 0, m = 1)")
r, M, Q, g, q, E, J, w = sp.symbols('r M Q gamma q E J w', real=True)
B = 1 - 2*M/r + Q**2/r**2 - g*r
X = E - q*Q/r                          # E - q Q_e/r: p_t - q A_t = -E + qQ/r
R = X**2 - B*(1 + J**2/r**2)
sub = {E: sp.sqrt(B)*w + q*Q/r, J: r*sp.sqrt(w**2 - 1)}
a_ = sp.diff(B, r) - 2*B/r
b_ = -2*q*Q*sp.sqrt(B)/r**2
c_ = 2*B/r
assert sp.simplify(R.subs(sub)) == 0
assert sp.simplify(sp.expand(sp.diff(R, r).subs(sub) + (a_*w**2 + b_*w + c_))) == 0
R2 = (2*(2*M - 2*E*q*Q + g*J**2)/r**3 + 6*(q**2*Q**2 - J**2 - Q**2)/r**4
      + 24*M*J**2/r**5 - 20*Q**2*J**2/r**6)
assert sp.simplify(sp.expand(sp.diff(R, r, 2) - R2)) == 0
# a = B' - 2B/r en forma explicita
assert sp.simplify(a_ - (-2/r + 6*M/r**2 - 4*Q**2/r**3 + g)) == 0
print("R(w)=0 identico, R' = -(a w^2 + beta w + c), R'' = ec. 8.5 (m=1), a = -(2r^2-6Mr+4Q^2-g r^3)/r^3  OK")
# Schwarzschild: J^2 = M r^2/(r-3M), E^2 = (r-2M)^2/(r(r-3M))
for x in (6.5, 9.0, 14.0):
    Ev, Jv, Op, Or = circular(x, 0, 0, 0)
    assert abs(Jv**2 - x**2/(x - 3)) < 1e-12 and abs(Ev**2 - (x - 2)**2/(x*(x - 3))) < 1e-12
print("limite de Schwarzschild de J0, E0  OK")


# =====================================================================================
titulo("(B) Ventana ISCO-OSCO del cap. 8 y radios con nu_U/nu_L = 3/2")


def orbita(x, Qh=0.3, k=0.0, G=1e-3):
    """Orbita circular en x (M = 1) SIN exigir estabilidad: (E, J, Om_phi, R'') o None."""
    Bx = 1 - 2/x + Qh**2/x**2 - G*x
    if Bx <= 0:
        return None
    a = 2/x**2 - 2*Qh**2/x**3 - G - 2*Bx/x
    be = -2*k*np.sqrt(Bx)/x**2
    c = 2*Bx/x
    if a >= 0:
        return None
    ww = (-be - np.sqrt(be**2 - 4*a*c))/(2*a)
    if ww <= 1:
        return None
    Xv = np.sqrt(Bx)*ww
    Ev = Xv + k/x
    Jv = x*np.sqrt(ww**2 - 1)
    R2v = (2*(2 - 2*Ev*k + G*Jv**2)/x**3 + 6*(k**2 - Jv**2 - Qh**2)/x**4
           + 24*Jv**2/x**5 - 20*Qh**2*Jv**2/x**6)
    return Ev, Jv, Jv*Bx/(x**2*Xv), R2v


def ventana(Qh=0.3, k=0.0, G=1e-3, xmax=200.0):
    """(r_ISCO, r_OSCO): ceros de R'' a lo largo de la secuencia circular."""
    xs = np.linspace(3.2, xmax, 40000)
    v = np.array([np.nan if orbita(x, Qh, k, G) is None else orbita(x, Qh, k, G)[3] for x in xs])
    s = np.where(np.isfinite(v[:-1]) & np.isfinite(v[1:]) & (v[:-1]*v[1:] < 0))[0]
    ceros = [brentq(lambda x: orbita(x, Qh, k, G)[3], xs[i], xs[i+1], xtol=1e-13) for i in s]
    return ceros


def cociente(x, Qh=0.3, k=0.0, G=1e-3):
    """Omega_r/Omega_phi en la orbita circular estable de radio x."""
    c = circular(x, Qh, k, G)
    return np.nan if c is None else c[3]/c[2]


xI, xO = ventana()
JI, JO = orbita(xI)[1], orbita(xO)[1]
print(f"ISCO r0 = {xI:.4f} (J = {JI:.4f}),  OSCO r0 = {xO:.4f} (J = {JO:.4f})   [cap. 8: 5.973/3.400, 24.67/4.439]")
assert abs(xI - 5.973) < 1e-3 and abs(xO - 24.67) < 1e-2
RESUMEN.update(rISCO=xI, rOSCO=xO, JISCO=JI, JOSCO=JO)
# maximo de Omega_r/Omega_phi en la ventana y los dos radios 3:2
xs = np.linspace(xI + 1e-6, xO - 1e-6, 4000)
cs = np.array([cociente(x) for x in xs])
imax = np.nanargmax(cs)
x32 = [brentq(lambda x: cociente(x) - 1/3, xI + 1e-9, xs[imax]),
       brentq(lambda x: cociente(x) - 1/3, xs[imax], xO - 1e-9)]
print(f"max Omega_r/Omega_phi = {cs[imax]:.5f} en r0 = {xs[imax]:.3f}")
print(f"radios 3:2 (Omega_r/Omega_phi = 1/3):  r_in = {x32[0]:.4f},  r_out = {x32[1]:.4f}")
RESUMEN.update(x32_in=x32[0], x32_out=x32[1], cmax=cs[imax], xcmax=xs[imax])
Msol = 5.4
for x in x32:
    _, _, Op, Or = circular(x, 0.3, 0, 1e-3)
    print(f"   r0 = {x:.3f}: nu_U = {NU0*Op/Msol:7.2f} Hz, nu_L = {NU0*(Op-Or)/Msol:7.2f} Hz  (M = {Msol} Msun)")
    RESUMEN[f"nuU_{x:.1f}"] = NU0*Op/Msol
# en Schwarzschild (Q = gamma = 0) el radio 3:2 es 6.75 exacto
assert abs(brentq(lambda x: cociente(x, 0, 0, 0) - 1/3, 6.01, 20) - 6.75) < 1e-10
print("Schwarzschild: r_3:2 = 6.75 M exacto  OK")

# --- campo debil: Omega^2 = B'/(2r) ~ M/r^3 - gamma/(2r); kappa^2 = r^-3 d(r^4 Omega^2)/dr
rr, MM, gg = sp.symbols('r M gamma', positive=True)
Om2 = MM/rr**3 - gg/(2*rr)
kap2 = sp.diff(rr**4*Om2, rr)/rr**3
print("campo debil: kappa^2 =", sp.simplify(kap2), "  -> OSCO:", sp.solve(sp.Eq(kap2, 0), rr),
      " 3:2:", sp.solve(sp.Eq(9*kap2, Om2), rr))
assert sp.simplify(sp.solve(sp.Eq(kap2, 0), rr)[0] - sp.sqrt(2*MM/(3*gg))) == 0
assert sp.simplify(sp.solve(sp.Eq(9*kap2, Om2), rr)[0] - sp.sqrt(8*MM/(13*gg))) == 0
# exactitud de Omega_phi^2 = B'/(2r) (q = 0) frente a la formula de eq:epi
for x in (8.0, 15.0):
    Bx = 1 - 2/x + 0.09/x**2 - 1e-3*x
    dB = 2/x**2 - 0.18/x**3 - 1e-3
    assert abs(circular(x, 0.3, 0, 1e-3)[2]**2 - dB/(2*x)) < 1e-14
print("Omega_phi^2 = B'(r)/(2r) para q = 0  OK")
print(" gamma     r_OSCO exacto  sqrt(2M/3g)  cociente  | r_3:2,out  sqrt(8M/13g)  cociente")
for G in (1e-3, 1e-4, 1e-5, 1e-6):
    Is = ventana(0.3, 0, G, xmax=3*np.sqrt(2/(3*G)))
    xo = Is[-1]
    xr = brentq(lambda x: cociente(x, 0.3, 0, G) - 1/3, 0.5*np.sqrt(8/(13*G)), xo - 1e-9)
    print(f" {G:.0e}   {xo:12.4f}  {np.sqrt(2/(3*G)):11.4f}  {xo/np.sqrt(2/(3*G)):8.5f}  | {xr:10.4f}"
          f"  {np.sqrt(8/(13*G)):11.4f}  {xr/np.sqrt(8/(13*G)):8.5f}")
    RESUMEN[f"OSCO_{G:.0e}"] = (xo, np.sqrt(2/(3*G)), xr, np.sqrt(8/(13*G)))
assert abs(RESUMEN["OSCO_1e-06"][0]/RESUMEN["OSCO_1e-06"][1] - 1) < 2e-3


# =====================================================================================
titulo("(C) Caso dionico (Q_m != 0) con particula cargada: Omega_psi = (J/K) Omega_phi(K)")
# Con z || vector de Poincare, la orbita esta en el cono theta_c (cos theta_c = -qQm/J) y
# dpsi/dlambda = J (ec. 5.20); la ecuacion radial depende de K y de Q^2 = Qe^2 + Qm^2.
tt, th, ph, pt, pr, pth, pph = sp.symbols('t theta phi p_t p_r p_theta p_phi', real=True)
Qe, Qm = sp.symbols('Q_e Q_m', real=True)
Bd = 1 - 2*M/r + (Qe**2 + Qm**2)/r**2 - g*r
At, Aph = -Qe/r, -Qm*sp.cos(th)
H = sp.Rational(1, 2)*(-(pt - q*At)**2/Bd + Bd*pr**2 + pth**2/r**2
                       + (pph - q*Aph)**2/(r**2*sp.sin(th)**2))
coords, moms = [tt, r, th, ph], [pt, pr, pth, pph]
rhs = [sp.diff(H, p) for p in moms] + [-sp.diff(H, c) for c in coords]


def orbita_dionica(x, Qev, Qmv, qv, G):
    """Circular en r0 = x con la ecuacion radial de K: Q^2 = Qe^2+Qm^2 en B, qQe coulombiano."""
    Qt = np.hypot(Qev, Qmv)
    Bx = 1 - 2/x + Qt**2/x**2 - G*x
    a = 2/x**2 - 2*Qt**2/x**3 - G - 2*Bx/x
    be = -2*qv*Qev*np.sqrt(Bx)/x**2
    c = 2*Bx/x
    ww = (-be - np.sqrt(be**2 - 4*a*c))/(2*a)
    Xv = np.sqrt(Bx)*ww
    Kv = x*np.sqrt(ww**2 - 1)
    Ev = Xv + qv*Qev/x
    R2v = (2*(2 - 2*Ev*qv*Qev + G*Kv**2)/x**3 + 6*(qv**2*Qev**2 - Kv**2 - Qt**2)/x**4
           + 24*Kv**2/x**5 - 20*Qt**2*Kv**2/x**6)
    Jp = np.hypot(Kv, qv*Qmv)
    return Ev, Kv, Jp, Xv, Bx, R2v


def integra_dionica(x, Qev, Qmv, qv, G, dE=2e-7, dth=2e-5, ncyc=8):
    par = {M: 1, Qe: Qev, Qm: Qmv, q: qv, g: G}
    f = sp.lambdify([tt, r, th, ph, pt, pr, pth, pph], [e.subs(par) for e in rhs])
    Hn = sp.lambdify([tt, r, th, ph, pt, pr, pth, pph], H.subs(par))
    Ev, Kv, Jp, Xv, Bx, R2v = orbita_dionica(x, Qev, Qmv, qv, G)
    thc = np.arccos(-qv*Qmv/Jp)
    Opsi = Jp*Bx/(x**2*Xv)
    Orad = np.sqrt(-R2v/2)*Bx/Xv
    y0 = [0, x, thc, 0, -(Ev + dE), 0.0, dth*x, Jp]
    y0[5] = brentq(lambda p: Hn(*(y0[:5] + [p] + y0[6:])) + 0.5, 0, 1)
    T = ncyc*2*np.pi/Orad*np.sqrt(Bx)
    so = solve_ivp(lambda s, y: f(*y), [0, 3*T], y0, rtol=1e-12, atol=1e-13,
                   dense_output=True, max_step=0.5)
    s = np.linspace(0, so.t[-1], 300000)
    Y = so.sol(s)
    t, rr_, phh = Y[0], Y[1], Y[3]
    drds = np.gradient(rr_, s)
    i = np.where((drds[:-1] < 0) & (drds[1:] >= 0))[0]
    tc = t[i] - drds[i]*(t[i+1] - t[i])/(drds[i+1] - drds[i])
    Orn = 2*np.pi/np.mean(np.diff(tc))
    Opn = np.polyfit(t, phh, 1)[0]
    return Opsi, Opn, Orad, Orn, Jp/Kv, np.degrees(thc)


for (x, Qev, Qmv, qv, G) in [(9.0, 0.18, 0.24, 2.0, 1e-3), (12.0, 0.48, 0.64, -1.5, 1e-3)]:
    Opsi, Opn, Orad, Orn, fac, thd = integra_dionica(x, Qev, Qmv, qv, G)
    print(f" r0={x} Qe={Qev} Qm={Qmv} q={qv:+}: J/K = {fac:.5f}, theta_c = {thd:.3f} deg")
    print(f"    Omega_psi  formula {Opsi:.9f}  medida {Opn:.9f}  (rel {Opn/Opsi-1:+.1e})")
    print(f"    Omega_r    formula {Orad:.9f}  medida {Orn:.9f}  (rel {Orn/Orad-1:+.1e})")
    assert abs(Opn/Opsi - 1) < 1e-4 and abs(Orn/Orad - 1) < 2e-3
print("Omega_psi = J B/(r0^2 (E0 - qQe/r0)) y Omega_r de eq:epi con K  OK")


# =====================================================================================
titulo("(D) Campo del monopolo, numero de Dirac, eficiencia, escalas de carga (cgs gaussiano)")
c_ = 2.99792458e10                 # cm/s
G_ = 6.67430e-8                    # cm^3 g^-1 s^-2
GMsun = 1.32712440018e26           # cm^3 s^-2 (IAU)
Msun = GMsun/G_                    # g
e_ = 4.803204712570263e-10         # statC
mp = 1.67262192369e-24             # g
me = 9.1093837015e-28              # g
hbar = 1.054571817e-27             # erg s
B0 = c_**4/(np.sqrt(G_)*GMsun)     # gauss: B = B0 (Msun/M) (Qm/M)/x^2
QmSun = np.sqrt(G_)*Msun           # G cm^2: carga magnetica geometrica Qm = M (M = Msun)
gD = hbar*c_/(2*e_)                # carga magnetica de Dirac (n = 1), G cm^2
qp = e_/(mp*np.sqrt(G_))           # carga especifica geometrica del proton
qe_ = e_/(me*np.sqrt(G_))
print(f"B0 = c^4/(G^(3/2) Msun) = {B0:.4e} G = {B0*1e-4:.4e} T   (Ghosh et al. ec. 49: 2.34e15 T)")
print(f"Q_m(M = Msun) = sqrt(G) Msun = {QmSun:.4e} G cm^2 ; g_D = hbar c/2e = {gD:.4e} G cm^2")
print(f"q_p = e/(m_p sqrt G) = {qp:.4e} ; q_e = {qe_:.4e} ; Q_E/M <~ m_p sqrt(G)/e = {1/qp:.2e}")
RESUMEN.update(B0=B0, qp=qp, gD=gD, QmSun=QmSun)


def horizonte(Qh, G=0.0):
    rr_ = np.roots([-G, 1, -2, Qh**2]) if G > 0 else np.roots([1, -2, Qh**2])
    rr_ = np.sort(rr_[(abs(rr_.imag) < 1e-10) & (rr_.real > 0)].real)
    return rr_[-2] if G > 0 else rr_[-1]


def isco_rn(Qh):
    """ISCO de RN neutro: r^3 - 6 M r^2 + 9 Q^2 r - 4 Q^4/M = 0 (raiz mayor)."""
    rr_ = np.roots([1, -6, 9*Qh**2, -4*Qh**4])
    return np.max(rr_[abs(rr_.imag) < 1e-9].real)


# la cubica de la ISCO coincide con R'' = 0 en la secuencia circular (q = gamma = 0)
for Qh in (0.0, 0.3, 0.6, 0.8, 0.95):
    xi = isco_rn(Qh)
    x2 = ventana(Qh, 0, 0, xmax=40)[0]
    assert abs(xi - x2) < 1e-8, (Qh, xi, x2)
assert abs(isco_rn(1.0) - 4) < 1e-6        # Ghosh et al. ec. 37
# B(r_H) en forma cerrada (Ghosh ec. 49)
for Qh in (0.1, 0.8, 1.0):
    rh = horizonte(Qh)
    assert abs(Qh/rh**2 - Qh/(1 + np.sqrt(1 - Qh**2))**2) < 1e-12
print("ISCO de RN (cubica) = R''=0 ; extremo: r_ISCO = 4M ; B(r_H) = (Q/M)/(1+sqrt(1-Q^2/M^2))^2 /M  OK")


def E_isco(Qh, G=0.0):
    xi = isco_rn(Qh) if G == 0 else ventana(Qh, 0, G, xmax=40)[0]
    return orbita(xi, Qh, 0, G)[0], xi


print("\nEficiencia radiativa eta = 1 - E_ISCO (q = 0, gamma = 0):")
for Qh in (0.0, 0.3, 0.6, 0.8037827, 0.8736, 0.9, 1.0 - 1e-9):
    Ei, xi = E_isco(Qh)
    print(f"   Q/M = {Qh:.4f}: r_ISCO = {xi:.4f} M, E_ISCO = {Ei:.6f}, eta = {100*(1-Ei):.3f} %")
    RESUMEN[f"eta_{Qh:.3f}"] = (xi, Ei, 1 - Ei)
assert abs(E_isco(0)[0] - np.sqrt(8/9)) < 1e-12
assert abs(E_isco(1 - 1e-12)[0] - np.sqrt(8/9)) > 1e-3
Ei1 = E_isco(1 - 1e-12)[0]
print(f"   extremo: E_ISCO = {Ei1:.8f} ; 2 sqrt(6)/... ? comparar con sqrt(8/9) = {np.sqrt(8/9):.8f}")
Ei, xi = E_isco(0.3, 1e-3)
print(f"   cap. 8 (Q=0.3, gamma=1e-3): r_ISCO = {xi:.4f}, E_ISCO = {Ei:.6f}  (E no normalizada en el infinito)")
RESUMEN["E_isco_cap8"] = (xi, Ei)

# GRO J1655-40 con el modelo RN: posterior de M y Q/M
res = json.load(open(os.path.join(QPO, "resultados", "resumen_qpos.json"), encoding="utf-8"))
rn = res["GRO J1655-40"]["RN"]
Mg, Qg, xg = rn["M"]["mediana"], rn["Q"]["mediana"], rn["x"]["mediana"]
print(f"\nGRO J1655-40, modelo RN: M = {Mg:.3f} Msun, Q/M = {Qg:.4f} (+{rn['Q']['mas']:.3f} -{rn['Q']['menos']:.3f}),"
      f" r/M = {xg:.3f}")
RESUMEN.update(Mgro=Mg, Qgro=Qg, xgro=xg)
print(" Qm/M      r_H/M   r_ISCO/M   B(r_H) [G]   B(r_ISCO) [G]   B(r_3:2) [G]   n = Qm/g_D   qp Qm/K_ISCO")
tabla = []
for Qh in (1e-4, 0.1, 0.5, Qg, 0.9, 1.0):
    rh = horizonte(Qh)
    xi = isco_rn(Qh)
    BH = B0/Mg*Qh/rh**2
    BI = B0/Mg*Qh/xi**2
    B32 = B0/Mg*Qh/xg**2
    n = Qh*Mg*QmSun/gD
    KI = orbita(xi + 1e-9, Qh, 0, 0)[1]
    print(f" {Qh:<8.4g} {rh:7.4f}  {xi:8.4f}  {BH:11.3e}  {BI:13.3e}  {B32:12.3e}  {n:10.3e}  {qp*Qh/KI:10.2e}")
    tabla.append((Qh, rh, xi, BH, BI, B32, n))
RESUMEN["tabla_campo"] = tabla
# masa a la que el campo extremo en el horizonte cae a la banda de los magnetares
for Bm in (1e15, 1e14):
    print(f"  extremo: B(r_H) = {Bm:.0e} G para M = {B0/Bm:.3e} Msun ; con Qm/M = 1e-4: B(r_H) = "
          f"{B0*1e-4/(1+np.sqrt(1-1e-8))**2:.3e} (Msun/M) G")
# Qm/M maximo para que un proton pueda orbitar en disco (|q Qm| ~ K, con K ~ K_ISCO ~ 3.46)
Kmin = orbita(6.0 + 1e-9, 0, 0, 0)[1]
print(f"  disco de protones requiere |q_p Qm| <~ K ~ {Kmin:.3f} M  ->  Qm/M <~ {Kmin/qp:.1e}; "
      f"B(r_H) <~ {B0/Mg*(Kmin/qp)/4:.1f} G (M = {Mg:.2f})")
RESUMEN["Qm_disco"] = Kmin/qp
# carga eléctrica para qQ/M = -1.5 (modelo qQ) en culombios
QextC = np.sqrt(4*np.pi*8.8541878128e-12*6.67430e-11)*1.98841e30
print(f"  Q_ext = sqrt(4 pi eps0 G) Msun = {QextC:.3e} C ; |qQ/M| = 1.5 -> Q = {1.5/qp*QextC*Mg:.2e} C (protones),"
      f" {1.5/qe_*QextC*Mg:.2e} C (electrones), M = {Mg:.2f}")
# cotas de gamma (modelo K) en unidades fisicas
for s in FUENTES:
    p95 = res[s]["K"]["G"]["p95"]
    Mk = res[s]["K"]["M"]["mediana"]
    gfis = p95/(Mk*GMsun/c_**2*1e-2)
    print(f"  {s}: gamma M < {p95:.2e}  ->  gamma < {gfis:.1e} m^-1 ; r_OSCO > {np.sqrt(2/(3*p95)):.1f} M")
    RESUMEN[f"gamma_{s}"] = (p95, gfis, np.sqrt(2/(3*p95)))


# =====================================================================================
titulo("(E) Figuras")
import matplotlib as mpl  # noqa: E402
mpl.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import figuras_qpos as fq  # noqa: E402  (registra EB Garamond y fija el estilo)

os.makedirs(OUT, exist_ok=True)
NOMBRES = {"fig_qpos_problema_masa": "cap9_problema_masa", "fig_qpos_trazas": "cap9_trazas",
           "fig_qpos_Q_k": "cap9_Q_k", "fig_qpos_corner_groj165540": "cap9_corner_gro"}


def guarda(fig, nombre):
    """PDF + PNG en TesinaParte2/cap09_qpos/graficos, con reintentos (OSError 22 en Windows)."""
    nombre = NOMBRES.get(nombre, nombre)
    if nombre.startswith("fig_qpos_corner"):
        plt.close(fig)
        return
    for ext, kw in ((".pdf", {}), (".png", dict(dpi=200))):
        buf = io.BytesIO()
        fig.savefig(buf, format=ext[1:], bbox_inches="tight", **kw)
        for _ in range(20):
            try:
                with open(os.path.join(OUT, nombre + ext), "wb") as fh:
                    fh.write(buf.getvalue())
                break
            except OSError:
                time.sleep(0.5)
        else:
            raise OSError(nombre + ext)
    plt.close(fig)
    print("  ->", nombre)


fq.guarda = guarda
AZ, RO, NE, GR = "#1f5aa6", "#c0392b", "k", "0.45"


def fig_ventana():
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.1))
    xs = np.linspace(xI + 1e-4, xO - 1e-4, 1500)
    fr = np.array([circular(x, 0.3, 0, 1e-3) for x in xs], dtype=object)
    Op = np.array([f[2] for f in fr]); Or = np.array([f[3] for f in fr])
    ax = axs[0]
    ax.plot(xs, NU0*Op/Msol, color=NE, lw=1.6, label=r"$\nu_U=\nu_\phi$")
    ax.plot(xs, NU0*Or/Msol, color=AZ, lw=1.6, ls="--", label=r"$\nu_r$")
    ax.plot(xs, NU0*(Op - Or)/Msol, color=RO, lw=1.6, ls="-.", label=r"$\nu_L=\nu_\phi-\nu_r$")
    for x in x32:
        ax.axvline(x, color=GR, lw=0.8, ls=":")
    ax.set_yscale("log"); ax.set_xlim(4, 26.5)
    ax.set_xlabel(r"$r_0/M$"); ax.set_ylabel(r"frecuencia [Hz]  ($M=5.4\,M_\odot$)")
    ax.axvspan(3, xI, color="0.85", lw=0); ax.axvspan(xO, 27, color="0.85", lw=0)
    ax.text(4.9, 30, "inestable", rotation=90, color="0.35", fontsize=10, ha="center")
    ax.text(25.6, 30, "inestable", rotation=90, color="0.35", fontsize=10, ha="center")
    ax.legend(loc="lower center", fontsize=10.5)
    ax = axs[1]
    x2 = np.linspace(6.0001, 40, 1500)
    ax.plot(x2, [cociente(x, 0, 0, 0) for x in x2], color=GR, lw=1.3, ls=":", label=r"Schwarzschild")
    ax.plot(x2, [cociente(x, 0.3, 0, 0) for x in x2], color=GR, lw=1.3, ls="--", label=r"$Q=0.3,\ \gamma=0$")
    for k, col in ((-0.06, AZ), (0.0, NE), (0.06, RO)):
        ys = [cociente(x, 0.3, k, 1e-3) for x in x2]
        ax.plot(x2, ys, color=col, lw=1.6, label=rf"$Q=0.3,\ \gamma=10^{{-3}},\ q={k/0.3:+.1f}$".replace("+0.0", "0"))
    ax.axhline(1/3, color="0.3", lw=0.8)
    ax.text(38.5, 0.36, r"$\nu_U/\nu_L=3/2$", ha="right", va="bottom", fontsize=10.5, color="0.3")
    ax.plot(x32, [1/3, 1/3], "o", color=NE, ms=5)
    ax.set_xlim(5, 40); ax.set_ylim(0, 1.0)
    ax.set_xlabel(r"$r_0/M$"); ax.set_ylabel(r"$\Omega_r/\Omega_\phi$")
    ax.legend(loc="center right", bbox_to_anchor=(1.0, 0.6), fontsize=9)
    fig.tight_layout()
    guarda(fig, "cap9_ventana")


def fig_campo():
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.3))
    ax = axs[0]
    Ms = np.logspace(-2, 10.5, 300)
    casos = [(1.0, NE, "1"), (Qg, RO, f"{Qg:.2f}"), (0.1, AZ, "0.1"), (1e-4, "#2e8b57", r"10^{-4}")]
    for Qh, col, et in casos:
        rh, xi = horizonte(Qh), isco_rn(Qh)
        ax.loglog(Ms, B0/Ms*Qh/rh**2, color=col, lw=1.6, label=rf"$Q_m/M={et}$")
        ax.loglog(Ms, B0/Ms*Qh/xi**2, color=col, lw=1.2, ls="--")
    ax.axhspan(1e14, 1e15, color="0.75", alpha=0.6, lw=0)
    ax.text(3e7, 2.2e14, "magnetares", fontsize=10.5, color="0.25")
    for Mx, et in ((Mg, "GRO J1655$-$40"), (4.3e6, "Sgr A*"), (6.5e9, "M87*")):
        ax.axvline(Mx, color="0.5", lw=0.7, ls=":")
        ax.text(Mx*1.4, 3e5, et, rotation=90, fontsize=9.5, color="0.3", va="bottom")
    ax.plot([], [], color="0.3", lw=1.6, label=r"en $r_+$"); ax.plot([], [], color="0.3", lw=1.2, ls="--", label=r"en $r_{\rm ISCO}$")
    ax.set_xlabel(r"$M/M_\odot$"); ax.set_ylabel(r"$B$ [G]")
    ax.set_xlim(1e-2, 3e10); ax.set_ylim(1e5, 1e22)
    ax.legend(fontsize=9, loc="upper right", ncol=2)
    ax = axs[1]
    for Qh, col, et in casos[:3]:
        rh = horizonte(Qh)
        xs = np.linspace(rh, 30, 600)
        ax.semilogy(xs, B0/Mg*Qh/xs**2, color=col, lw=1.6, label=rf"$Q_m/M={et}$")
        xi = isco_rn(Qh)
        ax.plot(xi, B0/Mg*Qh/xi**2, "o", color=col, ms=5)
        ax.plot(rh, B0/Mg*Qh/rh**2, "s", color=col, ms=5)
    ax.axvline(xg, color="0.5", lw=0.8, ls=":")
    ax.text(xg + 0.4, 2e18, r"$r_{3:2}$ (RN)", fontsize=10, color="0.3")
    ax.axhspan(1e14, 1e15, color="0.75", alpha=0.6, lw=0)
    ax.set_xlabel(r"$r/M$"); ax.set_ylabel(r"$B=Q_m/r^2$ [G]   ($M=%.2f\,M_\odot$)" % Mg)
    ax.set_xlim(0, 30)
    ax.legend(fontsize=9.5, loc="upper right")
    fig.tight_layout()
    guarda(fig, "cap9_campo_monopolo")


fig_ventana()
fig_campo()
fq.fig_problema_masa()
cad = np.load(os.path.join(QPO, "resultados", "cadenas_qpos.npz"))
fq.fig_trazas(res)
fq.fig_corner(cad, res, "GRO J1655-40")
fq.fig_Q_k(cad, res)

titulo("Resumen")
for kk, vv in RESUMEN.items():
    if kk != "tabla_campo":
        print(f"  {kk}: {vv}")
print("\nTODO VERIFICADO")
