#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verificacion del Capitulo 7 (Movimiento radial r), ecs. 7.1-7.57 y
Figs. 7.1-7.6. Se corre antes de escribir Capitulo7_Completo.nb."""
import sympy as sp
import numpy as np
import mpmath as mp

ok = lambda e: sp.simplify(e) == 0
r, E, m, M, Q, Qe, Qm, g, q, K = sp.symbols('r E m M Q Q_e Q_m gamma q K', positive=True)
B = 1 - 2*M/r + Q**2/r**2 - g*r

# 7.1-7.7
rdot2 = (E - q*Qe/r)**2 - B*(m**2 + K**2/r**2)
P5 = sp.expand(r**4*rdot2)
P5t = m**2*g*r**5 + (E**2 - m**2)*r**4 + (2*m**2*M + K**2*g - 2*E*q*Qe)*r**3 \
      - (m**2*Q**2 + K**2 - q**2*Qe**2)*r**2 + 2*M*K**2*r - K**2*Q**2
assert ok(P5 - P5t)
print("7.1-7.7 OK")

# 7.8-7.10
P3 = m**2*g*r**3 + (E**2 - m**2)*r**2 + (2*m**2*M - 2*E*q*Qe)*r - m**2*Q**2 + q**2*Qe**2
assert ok(P5t.subs(K, 0) - r**2*P3)
assert ok(sp.expand(r**2*((E - q*Qe/r)**2 - m**2*B)) - P3)
print("7.8-7.10 OK")

# 7.12-7.21 Weierstrass
a3, a2, a1, a0 = m**2*g, E**2 - m**2, 2*m**2*M - 2*E*q*Qe, -m**2*Q**2 + q**2*Qe**2
xi = sp.Symbol('xi')
dep = sp.expand(P3.subs(r, xi - a2/(3*a3)))
Y = a1 - a2**2/(3*a3); Z = a0 - a2*a1/(3*a3) + 2*a2**3/(27*a3**2)
assert ok(dep - (a3*xi**3 + Y*xi + Z))
assert ok(Y - (6*m**2*g*(m**2*M - E*q*Qe) - (E**2 - m**2)**2)/(3*m**2*g))                  # 7.16
assert ok(Z - (27*m**4*g**2*(q**2*Qe**2 - m**2*Q**2) - 18*m**2*g*(E**2 - m**2)*(m**2*M - E*q*Qe)
               + 2*(E**2 - m**2)**3)/(27*m**4*g**2))                                          # 7.17
k = (4/a3)**sp.Rational(1, 3)
x = sp.Symbol('x')
assert ok(sp.expand(dep.subs(xi, k*x) - (4*x**3 + Y*k*x + Z)))                                # 7.18
g2 = -Y*k; g3 = -Z
assert ok(g2 + (6*m**2*g*(m**2*M - E*q*Qe) - (E**2 - m**2)**2)/(3*m**2*g)*(4/(m**2*g))**sp.Rational(1, 3))  # 7.20
assert ok(g3 - (18*m**2*g*(E**2 - m**2)*(m**2*M - E*q*Qe) - 27*m**4*g**2*(q**2*Qe**2 - m**2*Q**2)
                - 2*(E**2 - m**2)**3)/(27*m**4*g**2))                                          # 7.21
print("7.11-7.21 OK")

# 7.25-7.33
Yp, Zp = Y/a3, Z/a3
Xi = (2*(E**2 - m**2)**2 - 12*m**2*g*(m**2*M - E*q*Qe))/3
chi = 18*m**2*g*(E**2 - m**2)*(m**2*M - E*q*Qe) - 2*(E**2 - m**2)**3 - 27*m**4*g**2*(q**2*Qe**2 - m**2*Q**2)
assert ok(-Yp/3 - Xi/(6*m**4*g**2))
assert ok(Zp + chi/(27*m**6*g**3))
# 3Z'/(2Y') sqrt(-3/Y') = sqrt6 chi/(9 Xi^(3/2)) (con Xi > 0)
lhs = 3*Zp/(2*Yp)*sp.sqrt(-3/Yp)
num = {m: 1, M: 1, Q: sp.Rational(4, 5), Qe: sp.Rational(12, 25), g: sp.Rational(1, 20), q: sp.Rational(1, 2)}
for Ev in [sp.Rational(3, 10), sp.Rational(6, 10)]:
    v = {**num, E: Ev}
    assert abs(float((lhs - sp.sqrt(6)*chi/(9*Xi**sp.Rational(3, 2))).subs(v))) < 1e-12
print("7.25-7.30 OK")

# numerico K = 0
mN, MN, QN, QeN, gN, qN = 1, 1, 0.8, 0.48, 0.05, 0.5
def rk_trig(Ev):
    XiN = (2*(Ev**2 - mN**2)**2 - 12*mN**2*gN*(mN**2*MN - Ev*qN*QeN))/3
    chN = 18*mN**2*gN*(Ev**2 - mN**2)*(mN**2*MN - Ev*qN*QeN) - 2*(Ev**2 - mN**2)**3 - 27*mN**4*gN**2*(qN**2*QeN**2 - mN**2*QN**2)
    return np.array([2/(mN**2*gN)*np.sqrt(XiN/6)*np.cos(np.arccos(np.sqrt(6)/9*chN/XiN**1.5)/3 - 2*np.pi*kk/3)
                     - (Ev**2 - mN**2)/(3*mN**2*gN) for kk in range(3)])
def P3c(Ev):
    return [mN**2*gN, Ev**2 - mN**2, 2*mN**2*MN - 2*Ev*qN*QeN, -mN**2*QN**2 + qN**2*QeN**2]
for Ev in [0.3, 0.6]:
    rt = np.sort(rk_trig(Ev)); rn = np.sort(np.roots(P3c(Ev)).real)
    print(f"E={Ev}: raices 7.33 {rt}  numpy {rn}")
    assert np.allclose(rt, rn, atol=1e-10)
def disc(Ev):
    a, b, c, d = P3c(Ev)
    return 18*a*b*c*d - 4*b**3*d + b**2*c**2 - 4*a*c**3 - 27*a**2*d**2
from scipy.optimize import brentq
E1 = brentq(disc, 0.6, 0.7); E2 = brentq(disc, 1.0, 1.5)
print(f"E1 = {E1:.6f}, E2 = {E2:.6f}, raices en E2: {np.roots(P3c(E2))}")
assert abs(E1 - 0.662166) < 1e-5 and abs(E2 - 1.244) < 1e-3

# Weierstrass: raices de 4x^3 - g2 x - g3 <-> raices de P3
Ev = 0.6
a3n, a2n, a1n, a0n = P3c(Ev)
Yn = a1n - a2n**2/(3*a3n); Zn = a0n - a2n*a1n/(3*a3n) + 2*a2n**3/(27*a3n**2)
kn = (4/a3n)**(1/3); g2n, g3n = -Yn*kn, -Zn
ex = np.sort(np.roots([4, 0, -g2n, -g3n]).real)
assert np.allclose(np.sort(kn*ex - a2n/(3*a3n)), np.sort(np.roots(P3c(Ev)).real))
print("Weierstrass: k e_i - a2/(3a3) = raices de P3 OK")

# 7.34-7.35 potencial y sextica
V = q*Qe/r + m*sp.sqrt(B)
sext = g**2*m**2*r**6 - 4*M*m**2*g*r**4 + 4*g*(Q**2*m**2 + q**2*Qe**2)*r**3 + 4*(M**2*m**2 - q**2*Qe**2)*r**2 \
       + 8*M*(q**2*Qe**2 - m**2*Q**2)*r + 4*Q**2*(Q**2*m**2 - q**2*Qe**2)
Bp = sp.diff(B, r)
assert ok(sp.expand(m**2*(Bp*r**3)**2 - 4*q**2*Qe**2*(r**2*B) - sext))
vn = {m: 1, M: 1, Q: 0.8, Qe: 0.48, g: 0.05, q: 0.5}
Vn = sp.lambdify(r, V.subs(vn)); dVn = sp.lambdify(r, sp.diff(V, r).subs(vn))
rU0 = brentq(dVn, 3, 10)
print(f"K=0: rU = {rU0:.6f}, V(rU) = {Vn(rU0):.6f}")
assert abs(rU0 - 5.416879) < 1e-5 and abs(Vn(rU0) - 0.662166) < 1e-6
assert abs(float(sext.subs(vn).subs(r, rU0))) < 1e-8
assert sp.diff(V, r, 2).subs(vn).subs(r, rU0) < 0
print("7.34-7.35 OK")

# 7.36 y Fig. 7.3 (K = 4)
vK = {**vn, K: 4}
Veff = q*Qe/r + sp.sqrt(B*(m**2 + K**2/r**2))
dVe = sp.lambdify(r, sp.diff(Veff, r).subs(vK)); Ve = sp.lambdify(r, Veff.subs(vK))
rU = brentq(dVe, 2.0, 5.0); EU = Ve(rU)
print(f"K=4: rU = {rU:.6f}, EU = {EU:.6f}")
assert abs(rU - 3.0012) < 1e-4 and abs(EU - 0.9207) < 1e-4
c85 = [float(c) for c in sp.Poly(P5t.subs({**vK, E: 0.85}), r).all_coeffs()]
rr85 = np.sort([z.real for z in np.roots(c85) if abs(z.imag) < 1e-9])
print("raices reales P5 (E=0.85):", rr85)
assert abs(rr85[1] - 2.3152) < 1e-3 and abs(rr85[2] - 4.6637) < 1e-3

# 7.37-7.57: lambda(r) con Lauricella vs cuadratura (E = 0.8, rama exterior y de rebote)
mp.mp.dps = 30
c8 = [mp.mpf(sp.Rational(x).p)/sp.Rational(x).q for x in sp.Poly(P5t.subs({m: 1, M: 1, Q: sp.Rational(4, 5), Qe: sp.Rational(12, 25),
                                                                            g: sp.Rational(1, 20), q: sp.Rational(1, 2), K: 4, E: sp.Rational(4, 5)}), r).all_coeffs()]
rts = mp.polyroots(c8, maxsteps=200, extraprec=200)
real = sorted([mp.re(z) for z in rts if abs(mp.im(z)) < 1e-20])
def FD(aa, bs, cc, xs):
    pref = mp.gamma(cc)/(mp.gamma(aa)*mp.gamma(cc - aa))
    return pref*mp.quad(lambda t: t**(aa - 1)*(1 - t)**(cc - aa - 1)*mp.fprod([(1 - xx*t)**(-bb) for bb, xx in zip(bs, xs)]), [0, 1])
for e1, rr in [(real[2], mp.mpf(8)), (real[1], mp.mpf(1)), (real[0], mp.mpf(1)), (real[1], real[0])]:
    others = [z for z in rts if abs(z - e1) > 1e-20]
    sg = 1 if rr > e1 else -1
    lam757 = sg*2/mp.sqrt(c8[0])*mp.sqrt((rr - e1)/mp.fprod([ej - e1 for ej in others]))*FD(0.5, [0.5]*4, 1.5, [(rr - e1)/(ej - e1) for ej in others])
    lamQ = mp.quad(lambda y: 1/mp.sqrt(mp.polyval(c8, y)), [e1, rr])
    print(f"e1={mp.nstr(e1, 8)} r={mp.nstr(rr, 8)}: 7.57 = {mp.nstr(mp.re(lam757), 15)}, cuadratura = {mp.nstr(mp.re(lamQ), 15)}")
    assert abs(lam757 - lamQ) < 1e-12
print("7.57 OK (incluido el semiperiodo de rebote e_b -> e_a)")
print("\nTODO EL CAPITULO 7 VERIFICADO.")
