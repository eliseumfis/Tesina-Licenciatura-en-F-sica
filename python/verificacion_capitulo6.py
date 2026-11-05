#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verificacion del Capitulo 6 (Movimiento azimutal phi y temporal t),
ecs. 6.1-6.51 y Figs. 6.1-6.2. Se corre antes de escribir Capitulo6_Completo.nb."""
import sympy as sp
import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp, quad

ok = lambda e: sp.simplify(e) == 0

# ---------------- 6.1-6.14 sector azimutal ----------------
K, qQ = sp.symbols('K qQ', positive=True)
J, xi, psi = sp.symbols('J xi psi', real=True)
Jm = sp.sqrt(K**2 + qQ**2)
u = J + qQ*xi
Ap = (J + qQ)/2; Bp = (J - qQ)/2
assert ok(u/(1 - xi**2) - (Ap/(1 - xi) + Bp/(1 + xi)))           # 6.2-6.4
x0 = -qQ*J/Jm**2; A = K*sp.sqrt(Jm**2 - J**2)/Jm**2
am, ap = 1 - x0, 1 + x0                                           # 6.5-6.6, 6.13
assert ok(sp.expand(am**2 - A**2 - (J + qQ)**2/Jm**2))            # 6.14
assert ok(sp.expand(ap**2 - A**2 - (J - qQ)**2/Jm**2))
xp, xm = x0 + A, x0 - A
assert ok(sp.expand(am**2 - A**2 - (1 - xp)*(1 - xm)))           # 6.7
assert ok(sp.expand(ap**2 - A**2 - (1 + xp)*(1 + xm)))           # 6.8
# 6.11 (derivada de la primitiva)
a, b = sp.symbols('a b', positive=True)   # a > b = A
for s in (+1, -1):
    prim = 2/sp.sqrt(a**2 - b**2)*sp.atan(sp.sqrt((a + s*b)/(a - s*b))*sp.tan(psi/2))
    d = sp.diff(prim, psi) - 1/(a - s*b*sp.cos(psi))
    for v in [(3, 1, 0.3), (2, 1.5, 2.0), (5, 0.2, -1.1)]:
        assert abs(float(d.subs({a: v[0], b: v[1], psi: v[2]}))) < 1e-12
print("6.1-6.14 OK")

# numerico 6.12 vs cuadratura
Kn, qn, Qmn, Jn = 4.0, 0.5, 0.64, 3.0
qQn = qn*Qmn; Jmn = np.hypot(Kn, qQn)
x0n = -qQn*Jn/Jmn**2; An = Kn*np.sqrt(Jmn**2 - Jn**2)/Jmn**2
def phi_closed(lam, Jv=Jn):
    x0v = -qQn*Jv/Jmn**2; Av = Kn*np.sqrt(Jmn**2 - Jv**2)/Jmn**2
    amv, apv = 1 - x0v, 1 + x0v
    ps = Jmn*lam
    # arctan(k tan x) continuado = x + arctan[(k-1) sin x cos x/(cos^2 x + k sin^2 x)], x = psi/2
    cont = lambda k, x: x + np.arctan((k - 1)*np.sin(x)*np.cos(x)/(np.cos(x)**2 + k*np.sin(x)**2))
    t1 = np.sign(Jv + qQn)*cont(np.sqrt((amv + Av)/(amv - Av)), ps/2)
    t2 = np.sign(Jv - qQn)*cont(np.sqrt((apv - Av)/(apv + Av)), ps/2)
    # misma cosa que la forma con rama (6.12) fuera de psi = pi (mod 2pi)
    pg = np.array([0.3, 2.0, 4.0, 7.5]); kk = 1.7
    assert np.allclose(cont(kk, pg/2), np.arctan(kk*np.tan(pg/2)) + np.pi*np.floor(pg/(2*np.pi) + 0.5))
    return t1 + t2
for Jv in [3.0, 0.2, -2.0]:
    x0v = -qQn*Jv/Jmn**2; Av = Kn*np.sqrt(Jmn**2 - Jv**2)/Jmn**2
    f = lambda l, y: [(Jv + qQn*(x0v + Av*np.cos(Jmn*l)))/(1 - (x0v + Av*np.cos(Jmn*l))**2)]
    T = 2*np.pi/Jmn
    so = solve_ivp(f, [0, 3*T], [0.0], rtol=1e-12, atol=1e-12, dense_output=True)
    ll = np.linspace(0, 3*T, 3001)
    err = np.max(np.abs(so.sol(ll)[0] - phi_closed(ll, Jv)))
    print(f"J={Jv}: max|phi_num - 6.12| = {err:.2e}, avance/periodo = {phi_closed(T, Jv):.6f}")
    assert err < 1e-8
print("6.12 OK (rama continuada)")

# ---------------- 6.15-6.39 sector temporal ----------------
r, E, qQe, rm, rp, rpp, g = sp.symbols('r E qQe r_m r_p r_pp gamma', positive=True)
rg = 1/(3*g)
D = (r - rm)*(r - rp)*(rpp - r)
S1, S2, S3 = rm + rp + rpp, rm*rp + rm*rpp + rp*rpp, rm*rp*rpp
assert ok(sp.expand(D - (-r**3 + S1*r**2 - S2*r + S3)))          # 6.19-6.20
Nr = 3*rg*r**2*(E*r**2 - qQe*r)                                   # 6.18
Dp = sp.diff(D, r)
assert ok(Dp - ((r - rp)*(rpp - r) + (r - rm)*(rpp - r) - (r - rm)*(r - rp)))   # 6.32
roots = [rm, rp, rpp]
sums = [sp.simplify(sum(ri**k/Dp.subs(r, ri) for ri in roots)) for k in range(5)]
assert ok(sums[0]) and ok(sums[1]) and ok(sums[2] + 1)            # 6.22
assert ok(sums[3] + S1) and ok(sums[4] - (-S1**2 + S2))           # 6.23
Qq, Rr = sp.div(sp.expand(Nr), sp.expand(D), r)
assert ok(Qq - (-3*rg*(E*r + E*S1 - qQe)))                        # 6.29
Rtes = -3*rg*((E*S2 - E*S1**2 + qQe*S1)*r**2 + (E*S2*S1 - S2*qQe - E*S3)*r + (qQe*S3 - E*S1*S3))
assert ok(sp.expand(Rr - Rtes))                                   # 6.30
Res = [Nr.subs(r, ri)/Dp.subs(r, ri) for ri in roots]
assert ok(Res[0] + 3*rg*rm**3*(E*rm - qQe)/((rp - rm)*(rpp - rm)))      # 6.36
assert ok(Res[1] - 3*rg*rp**3*(E*rp - qQe)/((rp - rm)*(rpp - rp)))      # 6.37
assert ok(Res[2] + 3*rg*rpp**3*(E*rpp - qQe)/((rpp - rm)*(rpp - rp)))   # 6.38
assert ok(sp.together(Nr/D - Qq - sum(Ri/(r - ri) for Ri, ri in zip(Res, roots))))   # 6.31/6.39
assert ok(Res[0] - rm**3*(E*rm - qQe)/(g*Dp.subs(r, rm)))         # 6.50
print("6.15-6.39 OK")

# ---------------- 6.40-6.51 Lauricella, numerico ----------------
mp.mp.dps = 30
M, Q, Qe, Qm, gam, m, q = 1, 0.8, 0.48, 0.64, 0.05, 1, 0.5
hor = sorted(np.roots([-gam, 1, -2*M, Q**2]).real)
rmn, rpn, rppn = hor
S1n = sum(hor)
assert abs(gam*S1n - 1) < 1e-12
Bf = lambda x: 1 - 2*M/x + Q**2/x**2 - gam*x
Dn = lambda x: (x - rmn)*(x - rpn)*(rppn - x)
Dpn = lambda x: (x - rpn)*(rppn - x) + (x - rmn)*(rppn - x) - (x - rmn)*(x - rpn)
assert abs(Bf(3.3) - Dn(3.3)*gam/3.3**2) < 1e-13                  # 6.16

def FD(aa, bs, cc, xs):
    pref = mp.gamma(cc)/(mp.gamma(aa)*mp.gamma(cc - aa))
    f = lambda t: t**(aa - 1)*(1 - t)**(cc - aa - 1)*mp.fprod([(1 - x*t)**(-bb) for bb, x in zip(bs, xs)])
    return pref*mp.quad(f, [0, 1])
# FD con n=1 -> 2F1, n=2 -> Appell F1
assert abs(FD(0.5, [0.5], 1.5, [0.3]) - mp.hyp2f1(0.5, 0.5, 1.5, 0.3)) < 1e-14
assert abs(FD(0.5, [0.5, 1], 1.5, [0.3, -0.7]) - mp.appellf1(0.5, 0.5, 1, 1.5, 0.3, -0.7)) < 1e-14

En = 0.8
coef = [m*m*gam, En**2 - m*m, 2*m*m*M + Kn**2*gam - 2*En*q*Qe, -(m*m*Q**2 + Kn**2 - q*q*Qe**2), 2*M*Kn**2, -Kn**2*Q**2]
P5 = lambda x: np.polyval(coef, x)
# 7.6 vs definicion
x_ = 3.7
assert abs(P5(x_) - (x_**4*(En - q*Qe/x_)**2 - x_**4*Bf(x_)*(m*m + Kn**2/x_**2))) < 1e-10
rts = mp.polyroots([mp.mpf(c) for c in coef], maxsteps=200, extraprec=200)   # raices con 30 cifras
real = sorted([mp.re(z) for z in rts if abs(mp.im(z)) < 1e-20])
cplx = [z for z in rts if abs(mp.im(z)) >= 1e-20]
print("raices P5 (E=0.8):", [mp.nstr(z, 10) for z in real], [mp.nstr(z, 10) for z in cplx])
resN = [3*(1/(3*gam))*ri**3*(En*ri - q*Qe)/Dpn(ri) for ri in hor]
for e1, rr in [(real[2], mp.mpf(8)), (real[1], mp.mpf(2))]:
    others = [z for z in rts if abs(z - e1) > 1e-9]
    prod = mp.fprod([ej - e1 for ej in others])
    sg = 1 if rr > e1 else -1          # signo de 6.48
    C = sg*mp.sqrt((rr - e1)/(m*m*gam*prod))
    xs = [(rr - e1)/(ej - e1) for ej in others]
    F1 = FD(0.5, [0.5]*4, 1.5, xs); F2 = FD(1.5, [0.5]*4, 2.5, xs)
    lamF = 2*C*F1
    I1F = e1*lamF + mp.mpf(2)/3*(rr - e1)*C*F2
    PiF = [2*C/(e1 - ri)*FD(0.5, [1] + [0.5]*4, 1.5, [(rr - e1)/(ri - e1)] + xs) for ri in hor]
    tF = -3*(1/(3*gam))*(En*I1F + (En*S1n - q*Qe)*lamF) + sum(R*P for R, P in zip(resN, PiF))
    t648 = 2*C*(-3*(1/(3*gam))*(En*(e1 + S1n) - q*Qe)*F1 - En*(1/(3*gam))*(rr - e1)*F2
                + sum(R/(e1 - ri)*FD(0.5, [1] + [0.5]*4, 1.5, [(rr - e1)/(ri - e1)] + xs) for R, ri in zip(resN, hor)))
    # cuadratura directa, integral con signo de e1 a r
    sq = lambda x: mp.sqrt(mp.polyval([mp.mpf(c) for c in coef], x))
    lamQ = mp.quad(lambda x: 1/sq(x), [e1, rr])
    I1Q = mp.quad(lambda x: x/sq(x), [e1, rr])
    tQ = mp.quad(lambda x: (x**2*(En - q*Qe/x)/Bf(x))/sq(x), [e1, rr])
    print(f"e1={float(e1):.5f}, r={float(rr)}: lambda {complex(lamF).real:.12f} vs {float(lamQ):.12f}; "
          f"t {complex(t648).real:.10f} vs {float(tQ):.10f}; imag {abs(complex(t648).imag):.1e}")
    assert abs(lamF - lamQ) < 1e-15 and abs(I1F - I1Q) < 1e-14
    assert abs(tF - tQ) < 1e-12 and abs(t648 - tQ) < 1e-12
print("6.40-6.51 OK (Lauricella = cuadratura en ambas ramas, signo de la integral e1 -> r)")
print("\nTODO EL CAPITULO 6 VERIFICADO.")
