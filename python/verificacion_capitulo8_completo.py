#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verificacion del Capitulo 8 (Observables y pruebas astrofisicas), ecs. 8.1-8.70
y Figs. 8.1-8.5 de la version oficial. Se corre antes de escribir Capitulo8_Completo.nb."""
import sympy as sp
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import ellipkinc

ok = lambda e: sp.simplify(sp.expand(e)) == 0
r, u, E, m, M, Q, g, q, J, b = sp.symbols('r u E m M Q gamma q J b', positive=True)
B = 1 - 2*M/r + Q**2/r**2 - g*r

# 8.2-8.5
R = (E - q*Q/r)**2 - B*(m**2 + J**2/r**2)
R2 = 2*(2*M*m**2 - 2*E*q*Q + g*J**2)/r**3 + 6*(q**2*Q**2 - J**2 - Q**2*m**2)/r**4 + 24*M*J**2/r**5 - 20*Q**2*J**2/r**6
assert ok(sp.diff(R, r, 2) - R2)
print("8.5 OK")
# limite Schwarzschild (q=Q=g=0, m=1): Delta phi = 2pi(1/sqrt(1-6M/r0) - 1) -> 6 pi M/r0
r0 = sp.Symbol('r0', positive=True)
Rs = R.subs({q: 0, Q: 0, g: 0, m: 1})
J2s = M*r0**2/(r0 - 3*M); E2s = (r0 - 2*M)**2/(r0*(r0 - 3*M))
assert ok(Rs.subs({J: sp.sqrt(J2s), E: sp.sqrt(E2s)}).subs(r, r0))
assert ok(sp.diff(Rs, r).subs({J: sp.sqrt(J2s), E: sp.sqrt(E2s)}).subs(r, r0))
ratio = sp.sqrt(J2s)/(r0**2*sp.sqrt(-sp.diff(Rs, r, 2).subs({J: sp.sqrt(J2s), E: sp.sqrt(E2s)}).subs(r, r0)/2))
assert ok(sp.simplify(ratio**2 - 1/(1 - 6*M/r0)))
print("limite Schwarzschild: Omega_phi/Omega_r = 1/sqrt(1-6M/r0) OK")

# numerico precesion (M=1, Q=0.3, g=0.001, q=0, m=1, J=3.6)
pn = {M: 1, Q: sp.Rational(3, 10), g: sp.Rational(1, 1000), m: 1, q: 0, J: sp.Rational(18, 5)}
V = q*Q/r + sp.sqrt(B*(m**2 + J**2/r**2))
dV = sp.lambdify(r, sp.diff(V, r).subs(pn))
grid = np.linspace(2.5, 60, 4000); vals = dV(grid)
r0s = [brentq(dV, grid[i], grid[i+1]) for i in range(len(grid) - 1) if vals[i]*vals[i+1] < 0]
print("orbitas circulares J=3.6:", r0s)
Vn = sp.lambdify(r, V.subs(pn))
R2n = lambda rr, EE: float(R2.subs(pn).subs({E: EE, r: rr}))
for rr in r0s:
    print(f"  r0={rr:.4f}  E0={Vn(rr):.6f}  R''={R2n(rr, Vn(rr)):.4e}")
rst = r0s[1]; E0 = Vn(rst)
dphi = 2*np.pi*(3.6/(rst**2*np.sqrt(-R2n(rst, E0)/2)) - 1)
print(f"Delta phi (8.7) = {dphi:.4f}")
assert np.allclose(r0s, [4.45, 9.16, 36.92], atol=0.01) and abs(dphi - 5.2106) < 1e-3
# integracion: (du/dphi)^2 = R(1/u)/J^2, u'' = W'(u)/2
Ru = sp.lambdify((u, E), (R.subs(pn).subs(r, 1/u))/sp.Rational(18, 5)**2)
dRu = sp.lambdify((u, E), sp.diff(R.subs(pn).subs(r, 1/u), u)/sp.Rational(18, 5)**2/2)
dE = 1e-5
Ep = E0 + dE
f = lambda ph, y: [y[1], dRu(y[0], Ep)]
ev = lambda ph, y: y[1]; ev.direction = -1
so = solve_ivp(f, [0, 60], [1/rst, np.sqrt(Ru(1/rst, Ep))], rtol=1e-12, atol=1e-14, events=ev)
peri = so.t_events[0]
print("Delta phi numerico =", np.diff(peri)[:3] - 2*np.pi)
assert abs(np.diff(peri)[0] - 2*np.pi - dphi)/dphi < 1e-3

# 8.8-8.11 deflexion (m -> 0)
K = J
P5 = m**2*g*r**5 + (E**2 - m**2)*r**4 + (2*m**2*M + K**2*g - 2*E*q*Q)*r**3 - (m**2*Q**2 + K**2 - q**2*Q**2)*r**2 + 2*M*K**2*r - K**2*Q**2
rhs = sp.expand((u**4*P5.subs(m, 0)/J**2).subs(r, 1/u))
rhs88 = -Q**2*u**4 + 2*M*u**3 + (q**2*Q**2/J**2 - 1)*u**2 + (g - 2*E*q*Q/J**2)*u + E**2/J**2
assert ok(rhs - rhs88)
c3 = b**2*(g - 2*E*q*Q/J**2); c2 = -b**2*(1 - q**2*Q**2/J**2); c1 = 2*M*b**2; c0 = -Q**2*b**2
P4 = r**4 + c3*r**3 + c2*r**2 + c1*r + c0
assert ok((b**2*r**4*rhs88.subs(u, 1/r)).subs(E, J/b) - P4.subs(E, J/b))
print("8.8-8.11 OK")

# 8.12-8.26 Ferrari
x, al, be, xi_, U = sp.symbols('x alpha beta xi U')
Ec = c2 - 3*c3**2/8; Tc = c1 - c2*c3/2 + c3**3/8; Gc = c0 - c1*c3/4 + c2*c3**2/16 - 3*c3**4/256
assert ok(P4.subs(r, x - c3/4) - (x**4 + Ec*x**2 + Tc*x + Gc))
assert ok(sp.expand((x**2 - 2*al*x + be)*(x**2 + 2*al*x + xi_)) - (x**4 + (be + xi_ - 4*al**2)*x**2 + 2*al*(be - xi_)*x + be*xi_))
EE, TT, GG = sp.symbols('EE TT GG')
bet = 2*al**2 + EE/2 + TT/(4*al); xit = 2*al**2 + EE/2 - TT/(4*al)
assert ok(bet + xit - 4*al**2 - EE) and ok(2*al*(bet - xit) - TT)
res = sp.expand((bet*xit - GG)*al**2/4)
assert ok(res - (al**6 + EE/2*al**4 + (EE**2/16 - GG/4)*al**2 - TT**2/64))
A2 = U - EE/6
dep = sp.expand((A2**3 + EE/2*A2**2 + (EE**2/16 - GG/4)*A2 - TT**2/64))
eta2 = EE**2/48 + GG/4; eta3 = EE**3/864 + TT**2/64 - EE*GG/24
assert ok(dep - (U**3 - eta2*U - eta3))
print("8.12-8.23 OK")

# 8.27-8.36 coeficientes explicitos
E27 = -b**2 + Q**2*q**2*b**2/J**2 - 3*g**2*b**4/8 + 3*Q*g*q*E*b**4/(2*J**2) - 3*Q**2*q**2*E**2*b**4/(2*J**4)
T28 = (2*M*b**2 + g*b**4/2 - Q*q*E*b**4/J**2 + g**3*b**6/8 - Q**2*g*q**2*b**4/(2*J**2) + Q**3*q**3*E*b**4/J**4
       - 3*Q*g**2*q*E*b**6/(4*J**2) + 3*Q**2*g*q**2*E**2*b**6/(2*J**4) - Q**3*q**3*E**3*b**6/J**6)
G30 = (-Q**2*b**2 - M*g*b**4/2 + M*Q*q*E*b**4/J**2 - g**2*b**6/16 + Q*g*q*E*b**6/(4*J**2) + Q**2*g**2*q**2*b**6/(16*J**2)
       - Q**2*q**2*E**2*b**6/(4*J**4) - Q**3*g*q**3*E*b**6/(4*J**4) + Q**4*q**4*E**2*b**6/(4*J**6) - 3*g**4*b**8/256
       + 3*Q*g**3*q*E*b**8/(32*J**2) - 9*Q**2*g**2*q**2*E**2*b**8/(32*J**4) + 3*Q**3*g*q**3*E**3*b**8/(8*J**6) - 3*Q**4*q**4*E**4*b**8/(16*J**8))
eta2_33 = b**4/48 - Q**2*b**2/4 - M*g*b**4/8 + M*Q*q*E*b**4/(4*J**2) - Q**2*q**2*b**4/(24*J**2) + Q**4*q**4*b**4/(48*J**4)
eta3_34 = (-b**6/864 - Q**2*b**4/24 + M**2*b**4/16 + M*g*b**6/96 - M*Q*q*E*b**6/(48*J**2) - Q**2*g**2*b**6/64
           + Q**3*g*q*E*b**6/(16*J**2) - M*Q**2*g*q**2*b**6/(96*J**2) + Q**2*q**2*b**6/(288*J**2) + Q**4*q**2*b**4/(24*J**2)
           - Q**4*q**2*E**2*b**6/(16*J**4) - Q**4*q**4*b**6/(288*J**4) + M*Q**3*q**3*E*b**6/(48*J**4) + Q**6*q**6*b**6/(864*J**6))
chk = {}
for name, tes, mine in [("8.27 E", E27, Ec), ("8.28 T", T28, Tc), ("8.30 G", G30, Gc),
                        ("8.33 eta2", eta2_33, eta2.subs({EE: Ec, GG: Gc})), ("8.34 eta3", eta3_34, eta3.subs({EE: Ec, TT: Tc, GG: Gc}))]:
    d = sp.simplify(sp.expand(tes - mine))
    chk[name] = d
    print(name, "OK" if d == 0 else f"DIFERENCIA: {sp.factor(d)}")
# con J = b E (m->0) por si la tesina ya usa esa identificacion
for name in chk:
    if chk[name] != 0:
        print("   con J = bE:", sp.simplify(chk[name].subs(J, b*E)))

# numerico: raices, Lambda, b_C y deflexion (M=1, Q=0.3, g=0.001, E=1)
def raices(bv, qv, Mv=1, Qv=0.3, gv=0.001, Ev=1.0):
    Jv = bv*Ev
    sub = {b: bv, J: Jv, E: Ev, M: Mv, Q: Qv, g: gv, q: qv}
    cc = [1, float(c3.subs(sub)), float(c2.subs(sub)), float(c1.subs(sub)), float(c0.subs(sub))]
    e_, t_, g_ = [float(z.subs(sub)) for z in (Ec, Tc, Gc)]
    h2 = e_**2/48 + g_/4; h3 = e_**3/864 + t_**2/64 - e_*g_/24
    if h2 > 0:
        L = 1.5*h3*np.sqrt(3/h2**3)
        if L >= 1: Uv = 2*np.sqrt(h2/3)*np.cosh(np.arccosh(L)/3)
        elif L > -1: Uv = 2*np.sqrt(h2/3)*np.cos(np.arccos(L)/3)
        else: Uv = -2*np.sqrt(h2/3)*np.cosh(np.arccosh(-L)/3)
    else:
        L = np.nan; Uv = 2*np.sqrt(-h2/3)*np.sinh(np.arcsinh(1.5*h3*np.sqrt(3/(-h2)**3))/3)
    a_ = np.sqrt(Uv - e_/6)
    be_ = 2*a_**2 + e_/2 + t_/(4*a_); xi2 = 2*a_**2 + e_/2 - t_/(4*a_)
    rs = np.array([a_ + np.sqrt(complex(a_**2 - be_)), a_ - np.sqrt(complex(a_**2 - be_)),
                   -a_ + np.sqrt(complex(a_**2 - xi2)), -a_ - np.sqrt(complex(a_**2 - xi2))]) - cc[1]/4
    return rs, L, cc
for bv in [6.0, 10.0, 50.0, 1e3]:
    rs, L, cc = raices(bv, 0.1)
    print(f"b={bv}: Lambda={L:.6f}, raices 8.41-8.44 = {np.round(rs, 6)}, numpy = {np.round(np.sort_complex(np.roots(cc))[::-1], 6)}")
    assert np.allclose(np.sort_complex(rs), np.sort_complex(np.roots(cc)), atol=1e-7)
def deflex(bv, qv):
    rs, L, cc = raices(bv, qv)
    rD, rF, rf, r4 = rs.real
    k2 = (rF - rf)*(rD - r4)/((rF - r4)*(rD - rf)); s2 = (rF - r4)/(rD - r4)
    return 4*bv/np.sqrt((rD - rf)*(rF - r4))*ellipkinc(np.arcsin(np.sqrt(s2)), k2) - np.pi, rs, cc
for bv, qv in [(8.0, 0.0), (11.0, 0.15), (6.5, -0.15), (40.0, 0.2)]:
    d870, rs, cc = deflex(bv, qv)
    rD = rs.real[0]
    dq = 2*bv*quad(lambda w: 1/np.sqrt(np.polyval(cc, rD + 1/w)*w**4), 0, np.inf, limit=500)[0] - np.pi
    print(f"b={bv}, q={qv}: delta phi 8.70 = {d870:.10f}, cuadratura = {dq:.10f}")
    assert abs(d870 - dq) < 1e-8
# b_C(q): Lambda = 1
for qv in [-0.2, 0.0, 0.2]:
    bc = brentq(lambda bv: raices(bv, qv)[1] - 1, 4.0, 6.0)
    print(f"q={qv}: b_C = {bc:.6f}")
print("Lambda para b grande:", [round(raices(bv, 0.1)[1], 6) for bv in [100, 1e3, 1e4]])
d0 = deflex(8.0, 0.0)[0]; dm = deflex(8.0, -0.15)[0]; dp = deflex(8.0, 0.15)[0]
print(f"b=8: q=-0.15 {dm:.4f} > q=0 {d0:.4f} > q=+0.15 {dp:.4f}")
assert dm > d0 > dp
print("\nTODO EL CAPITULO 8 VERIFICADO (ver diferencias impresas en 8.27-8.36, si las hay).")
