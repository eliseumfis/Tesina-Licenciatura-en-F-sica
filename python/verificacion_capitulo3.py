#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verificacion simbolica/numerica de TODO el Capitulo 3 (Dinamica de particulas
cargadas), ecs. 3.1-3.40 y Figs. 3.1-3.2, con A_t = -Qe/r, A_phi = -Qm cos(theta).
Se corre antes de escribir el notebook Capitulo3_Completo.nb."""
import sympy as sp
import numpy as np
from scipy.optimize import brentq, minimize_scalar

tau = sp.symbols('tau')
r, th = sp.symbols('r theta', positive=True)
M, Q, Qe, Qm, gam, q, m, E, J, K = sp.symbols('M Q Q_e Q_m gamma q m E J K', real=True)
B = sp.Function('B')
ok = lambda e: sp.simplify(e) == 0

# coordenadas como funciones de tau
T, R, TH, PH = [sp.Function(n)(tau) for n in ('t', 'r', 'theta', 'phi')]
X = [T, R, TH, PH]
Xd = [sp.diff(x, tau) for x in X]
g = sp.diag(-B(R), 1/B(R), R**2, R**2*sp.sin(TH)**2)
A = [-Qe/R, 0, 0, -Qm*sp.cos(TH)]
L = sp.Rational(1, 2)*sum(g[i, i]*Xd[i]**2 for i in range(4)) + q*sum(A[i]*Xd[i] for i in range(4))
L32 = (sp.Rational(1, 2)*(-B(R)*Xd[0]**2 + Xd[1]**2/B(R) + R**2*Xd[2]**2 + R**2*sp.sin(TH)**2*Xd[3]**2)
       - q*Qe/R*Xd[0] - q*Qm*sp.cos(TH)*Xd[3])
assert ok(L - L32)
print("3.1-3.2 Lagrangiano: OK")

# momentos canonicos 3.5, 3.27, 3.28
Pi = [sp.diff(L, xd) for xd in Xd]
for i in range(4):
    assert ok(Pi[i] - (g[i, i]*Xd[i] + q*A[i]))
assert ok(Pi[0] - (-B(R)*Xd[0] - q*Qe/R))
assert ok(Pi[3] - (R**2*sp.sin(TH)**2*Xd[3] - q*Qm*sp.cos(TH)))
print("3.5, 3.27, 3.28 momentos canonicos: OK")

# --- Hamilton-Jacobi 3.8-3.15 (en variables estaticas) ---
St, Sr, Sth, Sph = sp.symbols('S_t S_r S_theta S_phi')   # derivadas parciales de S
gi = sp.diag(-1/B(r), B(r), 1/r**2, 1/(r**2*sp.sin(th)**2))
As = [-Qe/r, 0, 0, -Qm*sp.cos(th)]
dS = [St, Sr, Sth, Sph]
HJ = sum(gi[i, i]*(dS[i] - q*As[i])**2 for i in range(4)) + m**2
HJ39 = (-(St + q*Qe/r)**2/B(r) + B(r)*Sr**2 + Sth**2/r**2
        + (Sph + q*Qm*sp.cos(th))**2/(r**2*sp.sin(th)**2) + m**2)
assert ok(HJ - HJ39)
HJ311 = HJ39.subs({St: -E, Sph: J})
lhs = sp.expand(r**2*HJ311)
radial = -r**2/B(r)*(E - q*Qe/r)**2 + r**2*B(r)*Sr**2 + r**2*m**2
angular = Sth**2 + (J + q*Qm*sp.cos(th))**2/sp.sin(th)**2
assert ok(lhs - (radial + angular))                    # 3.12: radial = -angular
assert not radial.has(th) and not angular.has(r)
sol = sp.solve(sp.Eq(radial, -K**2), Sr**2)[0]
assert ok(sol - ((E - q*Qe/r)**2 - B(r)*(m**2 + K**2/r**2))/B(r)**2)   # 3.15
print("3.8-3.15 HJ, separacion, constante de Carter: OK")

# --- 3.16-3.26 ---
rdot2 = (E - q*Qe/r)**2 - B(r)*(m**2 + K**2/r**2)          # 3.16 (rdot = B dS_r/dr)
assert ok(B(r)**2*sol - rdot2)
W = B(r)*(m**2 + K**2/r**2) - q**2*Qe**2/r**2               # 3.19
assert ok(rdot2 - (E**2 - 2*q*Qe*E/r - W))                  # 3.18
Vp = q*Qe/r + sp.sqrt(q**2*Qe**2/r**2 + W)                  # 3.20
Vm = q*Qe/r - sp.sqrt(q**2*Qe**2/r**2 + W)
assert ok(sp.expand((E - Vp)*(E - Vm)) - sp.expand(rdot2))  # 3.17
assert ok(Vp - (q*Qe/r + sp.sqrt(B(r)*(m**2 + K**2/r**2)))) # 3.21
Theta = K**2 - (J + q*Qm*sp.cos(th))**2/sp.sin(th)**2       # 3.22/3.24
phidot = (J + q*Qm*sp.cos(th))/(r**2*sp.sin(th)**2)         # 3.25
tdot = (E - q*Qe/r)/B(r)                                     # 3.26
assert ok(gi[3, 3]*(J - q*As[3]) - phidot) and ok(gi[0, 0]*(-E - q*As[0]) - tdot)
print("3.16-3.26 rdot^2, W, V+-, Theta, phidot, tdot: OK")

# --- Euler-Lagrange 3.27-3.40 ---
EL = [sp.simplify(sp.diff(sp.diff(L, Xd[i]), tau) - sp.diff(L, X[i])) for i in range(4)]
# 3.30: d/dtau(r^2 thdot) = r^2 sin cos phidot^2 + q Qm sin phidot
assert ok(EL[2] - (sp.diff(R**2*Xd[2], tau) - R**2*sp.sin(TH)*sp.cos(TH)*Xd[3]**2
                   - q*Qm*sp.sin(TH)*Xd[3]))
# EL = geodesica + fuerza de Lorentz: d/dtau(u_mu) - 1/2 d_mu g u u = q F_{mu nu} u^nu
F = sp.Matrix(4, 4, lambda a, b: sp.diff(A[b], X[a]) - sp.diff(A[a], X[b]))
for mu in range(4):
    geo = sp.diff(g[mu, mu]*Xd[mu], tau) - sp.Rational(1, 2)*sum(sp.diff(g[i, i], X[mu])*Xd[i]**2 for i in range(4))
    # F_{mu nu}(x(tau)): las derivadas parciales respecto a funciones se toman de A con x simbolicos
    assert ok(EL[mu] - (geo - q*sum(F[mu, nu]*Xd[nu] for nu in range(4)))), mu
print("3.30 + EL = geodesica + Lorentz: OK")

# conservacion de K (3.31-3.37)
u = J + q*Qm*sp.cos(TH)
K2 = R**4*Xd[2]**2 + u**2/sp.sin(TH)**2                       # 3.31
dK2 = sp.diff(K2, tau)
thdd = sp.solve(EL[2], sp.diff(TH, tau, 2))[0]                # 3.34
dK2 = dK2.subs(sp.diff(TH, tau, 2), thdd).subs(Xd[3], u/(R**2*sp.sin(TH)**2))
assert ok(dK2)
# forma intermedia 3.33
d332 = (4*R**3*Xd[1]*Xd[2]**2 + 2*R**4*Xd[2]*sp.diff(TH, tau, 2)
        - 2*Xd[2]*u**2/sp.sin(TH)**2*sp.cot(TH) - 2*q*Qm*u*sp.sin(TH)/sp.sin(TH)**2*Xd[2])
assert ok(sp.diff(K2, tau) - d332)
d333 = 2*Xd[2]*(2*R**3*Xd[1]*Xd[2] + R**4*sp.diff(TH, tau, 2)
                - R**2*(u/(R**2*sp.sin(TH)**2))*(J*sp.cot(TH) + q*Qm/sp.sin(TH)))
assert ok(d332 - d333)
print("3.31-3.37 dK^2/dtau = 0: OK")

# 3.38-3.39: normalizacion
s = sp.sin(th)
ang = (Theta/r**2) + r**2*s**2*phidot**2      # r^2 thdot^2 + r^2 sin^2 phidot^2
assert ok(ang - K**2/r**2)
rd2 = sp.solve(sp.Eq(-B(r)*tdot**2 + sp.Symbol('rd2')/B(r) + K**2/r**2, -m**2), sp.Symbol('rd2'))[0]
assert ok(rd2 - rdot2)
print("3.38-3.40 normalizacion => rdot^2 identico a 3.16: OK")

# consistencia dinamica: d/dtau de 3.16 reproduce la ecuacion EL radial
rr = sp.Symbol('rr', positive=True)
Bfun = lambda x: 1 - 2*M/x + Q**2/x**2 - gam*x
rdd_from_316 = sp.diff(rdot2.subs(B(r), Bfun(r)).doit(), r)/2
# EL radial con tdot, thdot^2, phidot^2 de las integrales primeras, en el plano general
el_r = EL[1]
sub = {sp.diff(R, tau, 2): sp.Symbol('rdd')}
el_r = el_r.subs(sub)
rdd = sp.solve(el_r, sp.Symbol('rdd'))[0]
rdd = rdd.subs({Xd[0]: tdot.subs(r, R), Xd[3]: phidot.subs({r: R, th: TH})})
rdd = rdd.subs(Xd[2]**2, Theta.subs(th, TH)/R**4)
rdd = rdd.subs(Xd[1]**2, rdot2.subs(r, R))
rdd = rdd.subs(B(R), Bfun(R)).doit()
assert ok(rdd.subs(R, r) - rdd_from_316)
print("rddot (EL) = (1/2) d(rdot^2)/dr: OK")

# --- numerico Fig. 3.1 ---
par = dict(M=1.0, Q=0.8, Qe=0.48, Qm=0.64, g=0.05, m=1.0, q=0.5, K=4.0)
Bn = lambda x: 1 - 2*par['M']/x + par['Q']**2/x**2 - par['g']*x
Vpn = lambda x: par['q']*par['Qe']/x + np.sqrt(np.maximum(Bn(x), 0)*(par['m']**2 + par['K']**2/x**2))
hor = np.sort(np.roots([-par['g'], 1, -2*par['M'], par['Q']**2]).real)
rp, rpp = hor[1], hor[2]
res = minimize_scalar(lambda x: -Vpn(x), bounds=(rp + 0.01, rpp - 0.01), method='bounded')
rU, EU = res.x, Vpn(res.x)
print(f"Fig 3.1: r_+={rp:.6f} r_++={rpp:.6f}  r_U={rU:.4f}  E_U={EU:.4f}")
xs = np.linspace(rp + 1e-4, rpp - 1e-4, 200000)
dV = np.gradient(Vpn(xs), xs)
ext = xs[np.where(np.diff(np.sign(dV)))[0]]
print("  extremos de V+ en (r+, r++):", ext)
EI = 0.85
r1 = brentq(lambda x: Vpn(x) - EI, rp + 1e-6, rU)
r2 = brentq(lambda x: Vpn(x) - EI, rU, rpp - 1e-6)
print(f"  E=0.85 -> r1={r1:.4f}, r2={r2:.4f}")
assert abs(rU - 3.0012) < 2e-3 and abs(r1 - 2.3152) < 1e-3 and abs(r2 - 4.6637) < 1e-3
assert np.isclose(Vpn(rp), par['q']*par['Qe']/rp) and len(ext) == 1
print("  E=1.02 > E_U: sin punto de retorno en (r+, r_U):", bool(np.all(Vpn(xs[xs < rU]) < 1.02)))

# --- numerico Fig. 3.2 ---
qn, Qmn, Kn, Jn = 0.5, 0.64, 4.0, 3.0
Th = lambda t: Kn**2 - (Jn + qn*Qmn*np.cos(t))**2/np.sin(t)**2
a1 = brentq(Th, 0.3, np.pi/2); a2 = brentq(Th, np.pi/2, 3.0)
print(f"Fig 3.2: banda theta en [{np.degrees(a1):.1f}, {np.degrees(a2):.1f}] grados")
assert abs(np.degrees(a1) - 53.0) < 0.05 and abs(np.degrees(a2) - 136.2) < 0.05
tt = np.linspace(0.2, np.pi - 0.2, 1001)
assert np.all(Jn**2 - Jn**2/np.sin(tt)**2 <= 1e-12)          # q=0, K=J: -J^2 cot^2
print("\nTODO EL CAPITULO 3 VERIFICADO.")
