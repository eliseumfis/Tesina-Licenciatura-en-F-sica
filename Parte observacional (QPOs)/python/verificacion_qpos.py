#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verificacion de las frecuencias epiciclicas de una particula cargada (Qm = 0) en
orbita circular ecuatorial del agujero negro RN + quintaesencia (w = -2/3), base del
ajuste de QPOs (qpos_mcmc.py). Se corre antes de escribir el notebook de respaldo.

Convenciones (las del Cap. 8): m = 1 (q es la carga especifica), A_t = -Q/r,
B(r) = 1 - 2M/r + Q^2/r^2 - gamma r,  R(r) = (E - qQ/r)^2 - B (1 + J^2/r^2),
(dr/dtau)^2 = R,  dt/dtau = (E - qQ/r)/B,  dphi/dtau = J/r^2.

Resultados que se verifican:
 (Q1) orbitas circulares en forma cerrada: con w = sqrt(1 + J^2/r^2),
      a w^2 + beta w + c = 0,  a = B' - 2B/r,  beta = -2 qQ sqrt(B)/r^2,  c = 2B/r,
      E = sqrt(B) w + qQ/r,  J^2 = r^2 (w^2 - 1).
 (Q2) Omega_phi = J B/(r^2 X),  Omega_r = sqrt(-R''/2) B/X,  X = E - qQ/r
      (frecuencias respecto de t).
 (Q3) Omega_theta = Omega_phi exactamente (simetria esferica): no hay precesion nodal.
 (Q4) limites: Schwarzschild Omega_r = Omega_phi sqrt(1 - 6M/r), RN neutro
      Omega_phi^2 = (M r - Q^2)/r^4.
 (Q5) integracion completa (Hamilton, 4D) de una orbita perturbada en r y en theta:
      periodos medidos en t contra (Q2) y (Q3).
"""
import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp

r, M, Q, g, q, E, J, w = sp.symbols('r M Q gamma q E J w', real=True)
B = 1 - 2*M/r + Q**2/r**2 - g*r
X = E - q*Q/r
R = X**2 - B*(1 + J**2/r**2)

# ---------- Q1: la condicion R' = 0 con X = sqrt(B) w es la cuadratica en w
Rp = sp.diff(R, r)
sub = {E: sp.sqrt(B)*w + q*Q/r, J: r*sp.sqrt(w**2 - 1)}
a_ = sp.diff(B, r) - 2*B/r; be_ = -2*q*Q*sp.sqrt(B)/r**2; c_ = 2*B/r
assert sp.simplify(R.subs(sub)) == 0
assert sp.simplify(sp.expand(Rp.subs(sub) + (a_*w**2 + be_*w + c_))) == 0
print("Q1: R = 0 identico y R' = -(a w^2 + beta w + c)  OK")

# R'' cerrado (ec. 8.5 con m = 1)
R2 = 2*(2*M - 2*E*q*Q + g*J**2)/r**3 + 6*(q**2*Q**2 - J**2 - Q**2)/r**4 + 24*M*J**2/r**5 - 20*Q**2*J**2/r**6
assert sp.simplify(sp.expand(sp.diff(R, r, 2) - R2)) == 0
print("R'' = ec. 8.5 (m = 1)  OK")


def circular(x, Qh, k, G):
    """Orbita circular en unidades M = 1: x = r/M, Qh = Q/M, k = qQ/M, G = gamma M.
    Devuelve (E, J, Omega_phi, Omega_r) o None si no existe / no es estable."""
    Bx = 1 - 2/x + Qh**2/x**2 - G*x
    if Bx <= 0:
        return None
    dB = 2/x**2 - 2*Qh**2/x**3 - G
    a = dB - 2*Bx/x; be = -2*k*np.sqrt(Bx)/x**2; c = 2*Bx/x
    if a >= 0:
        return None
    ww = (-be - np.sqrt(be**2 - 4*a*c))/(2*a)      # unica raiz positiva (a < 0 < c)
    if ww <= 1:
        return None
    Xv = np.sqrt(Bx)*ww; Ev = Xv + k/x; Jv = x*np.sqrt(ww**2 - 1)
    R2v = 2*(2 - 2*Ev*k + G*Jv**2)/x**3 + 6*(k**2 - Jv**2 - Qh**2)/x**4 + 24*Jv**2/x**5 - 20*Qh**2*Jv**2/x**6
    if R2v >= 0:
        return None
    return Ev, Jv, Jv*Bx/(x**2*Xv), np.sqrt(-R2v/2)*Bx/Xv


# ---------- Q1 numerico: R = R' = 0 en la orbita construida
Rn = sp.lambdify((r, M, Q, g, q, E, J), R); Rpn = sp.lambdify((r, M, Q, g, q, E, J), Rp)
rng = np.random.default_rng(1)
for _ in range(6):
    x, Qh, k, G = rng.uniform(6, 15), rng.uniform(0, 0.7), rng.uniform(-0.8, 0.8), rng.uniform(0, 3e-3)
    Ev, Jv, *_ = circular(x, Qh, k, G)
    print(f"  x={x:.3f} Q={Qh:.3f} qQ={k:+.3f} g={G:.1e}:  R={Rn(x,1,Qh,G,k/Qh,Ev,Jv):.1e}  R'={Rpn(x,1,Qh,G,k/Qh,Ev,Jv):.1e}")
    assert abs(Rn(x, 1, Qh, G, k/Qh, Ev, Jv)) < 1e-13 and abs(Rpn(x, 1, Qh, G, k/Qh, Ev, Jv)) < 1e-13

# ---------- Q4: limites
for x in [6.5, 8.0, 12.0]:
    _, _, Op, Or = circular(x, 0, 0, 0)
    assert abs(Op - x**-1.5) < 1e-14 and abs(Or - Op*np.sqrt(1 - 6/x)) < 1e-14
    _, _, Op, _ = circular(x, 0.6, 0, 0)
    assert abs(Op**2 - (x - 0.36)/x**4) < 1e-14
print("Q4: Schwarzschild y RN neutro  OK")
# ISCO de Schwarzschild: Omega_r -> 0 en x = 6
assert circular(5.999, 0, 0, 0) is None and circular(6.001, 0, 0, 0) is not None
print("    ISCO Schwarzschild en x = 6  OK")

# ---------- Q5: Hamiltoniano completo 4D, H = 1/2 g^{mu nu}(p - qA)(p - qA), A_t = -Q/r
tt, th, ph, pt, pr, pth, pph = sp.symbols('t theta phi p_t p_r p_theta p_phi', real=True)
Bf = B
H = sp.Rational(1, 2)*(-(pt - q*(-Q/r))**2/Bf + Bf*pr**2 + pth**2/r**2 + pph**2/(r**2*sp.sin(th)**2))
coords = [tt, r, th, ph]; moms = [pt, pr, pth, pph]
rhs = [sp.diff(H, p) for p in moms] + [-sp.diff(H, c) for c in coords]


def integra(x, Qh, k, G, dE=1e-7, dth=1e-4, ncyc=6):
    qv = k/Qh
    par = {M: 1, Q: Qh, g: G, q: qv}
    f = sp.lambdify([tt, r, th, ph, pt, pr, pth, pph], [e.subs(par) for e in rhs])
    Hn = sp.lambdify([tt, r, th, ph, pt, pr, pth, pph], H.subs(par))
    Ev, Jv, Op, Or = circular(x, Qh, k, G)
    # perturbacion: E0 + dE y un pequeno p_theta en r0; p_r se fija con H = -1/2
    y0 = [0, x, np.pi/2, 0, -(Ev + dE), 0.0, dth*x, Jv]
    from scipy.optimize import brentq
    y0[5] = brentq(lambda p: Hn(*(y0[:5] + [p] + y0[6:])) + 0.5, 0, 1)
    T = ncyc*2*np.pi/Or*np.sqrt(1 - 2/x)  # cota en tau
    so = solve_ivp(lambda s, y: f(*y), [0, T*3], y0, rtol=1e-12, atol=1e-13, dense_output=True, max_step=0.5)
    s = np.linspace(0, so.t[-1], 400000); Y = so.sol(s)
    t, rr, thh, phh = Y[0], Y[1], Y[2], Y[3]

    def periodo(sig):
        i = np.where((sig[:-1] < 0) & (sig[1:] >= 0))[0]
        tc = t[i] - sig[i]*(t[i+1] - t[i])/(sig[i+1] - sig[i])
        return np.mean(np.diff(tc))
    Tr = periodo(-(np.gradient(rr, s)))            # entre minimos de r... via dr/ds = 0
    Tth = periodo(thh - np.pi/2)
    Tph = 2*np.pi/np.polyfit(t, phh, 1)[0]          # pendiente media de phi(t)
    return Op, Or, 2*np.pi/Tph, 2*np.pi/Tr, 2*np.pi/Tth, abs(Hn(*so.y[:, -1]) + 0.5)


print("Q5: integracion 4D (Omega formula vs medida en t)")
for x, Qh, k, G in [(8.0, 0.4, 0.3, 1e-3), (7.0, 0.6, -0.5, 2e-3), (10.0, 0.2, 0.8, 0.0)]:
    Op, Or, Opn, Orn, Othn, dH = integra(x, Qh, k, G)
    print(f"  x={x} Q={Qh} qQ={k:+} g={G}: Om_phi {Op:.8f} vs {Opn:.8f} | Om_r {Or:.8f} vs {Orn:.8f}"
          f" | Om_theta {Othn:.8f}  (|dH|={dH:.1e})")
    assert abs(Opn/Op - 1) < 1e-4 and abs(Orn/Or - 1) < 2e-3 and abs(Othn/Op - 1) < 2e-3

# ---------- conversion a Hz y la tension de masa del modelo RP en Schwarzschild
TSUN = 4.925490947e-6          # G M_sun / c^3 [s]
nu0 = 1/(2*np.pi*TSUN)         # Hz por unidad de Omega M, para M = 1 M_sun
print(f"nu0 = c^3/(2 pi G M_sun) = {nu0:.2f} Hz")
xs = 6.75                       # nu_phi/(nu_phi - nu_r) = 3/2  <=>  1 - 6/x = 1/9
_, _, Op, Or = circular(xs, 0, 0, 0)
assert abs(Op/(Op - Or) - 1.5) < 1e-12
for src, nuU, Mdyn in [("GRS 1915+105", 168, 12.4), ("XTE J1550-564", 276, 9.1), ("GRO J1655-40", 441, 5.4)]:
    print(f"  {src}: M_RP(Schw) = {nu0*Op/nuU:.2f} M_sun   (dinamica {Mdyn})")
print("\nTODO VERIFICADO")
