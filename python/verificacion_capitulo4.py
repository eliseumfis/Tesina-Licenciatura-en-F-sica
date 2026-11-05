#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verificacion del Capitulo 4 (Vector conservado de Poincare), ecs. 4.1-4.27 y
Figs. 4.1-4.2. Se corre antes de escribir Capitulo4_Completo.nb."""
import sympy as sp
import numpy as np

tau, q, Qm, J, K = sp.symbols('tau q Q_m J K', real=True)
R, TH, PH = [sp.Function(n)(tau) for n in ('r', 'theta', 'phi')]
ok = lambda e: (sp.simplify(e).is_zero_matrix if isinstance(e, sp.MatrixBase) else sp.simplify(e) == 0)
s, c = sp.sin(TH), sp.cos(TH)

rh = sp.Matrix([s*sp.cos(PH), s*sp.sin(PH), c])                 # 4.1
thh = sp.Matrix([c*sp.cos(PH), c*sp.sin(PH), -s])               # 4.2
phh = sp.Matrix([-sp.sin(PH), sp.cos(PH), 0])                   # 4.3
d = lambda v: v.diff(tau)
th1, ph1, r1 = TH.diff(tau), PH.diff(tau), R.diff(tau)
assert all(ok(x) for x in [rh.dot(thh), rh.dot(phh), thh.dot(phh), rh.dot(rh) - 1])
assert ok(d(rh) - (th1*thh + s*ph1*phh))                         # 4.4
assert ok(d(thh) - (-th1*rh + c*ph1*phh))                        # 4.5
assert ok(d(phh) - (-s*ph1*rh - c*ph1*thh))                      # 4.6
pos = R*rh
vel = d(pos)
Lv = pos.cross(vel)
assert ok(Lv - (R**2*th1*phh - R**2*s*ph1*thh))                  # 4.7
assert ok(Lv.dot(rh))
assert ok(Lv[2] - R**2*s**2*ph1)                                 # 4.8
print("4.1-4.8 OK")

# usar Pi_phi = J: phidot = (J + qQm cos)/(r^2 sin^2)
phid = (J + q*Qm*c)/(R**2*s**2)
assert ok(Lv[2].subs(ph1, phid) - (J + q*Qm*c))                  # 4.9
L2 = sp.simplify(Lv.dot(Lv))
K2 = R**4*th1**2 + (J + q*Qm*c)**2/s**2
assert ok(L2.subs(ph1, phid) - K2)                               # 4.10-4.12
print("4.9-4.12 OK  (|L| = K)")

# 4.13-4.15: dL/dtau = qQm d rhat/dtau usando EL theta (3.30) y Pi_phi = J
thdd = (-2*R*r1*th1 + R**2*s*c*ph1**2 + q*Qm*s*ph1)/R**2        # de 3.30
dL = d(Lv).subs(TH.diff(tau, 2), thdd)
# phi'' de d/dtau(Pi_phi) = 0
phdd = sp.solve(sp.diff(R**2*s**2*ph1 - q*Qm*c, tau), PH.diff(tau, 2))[0]
dL = dL.subs(PH.diff(tau, 2), phdd)
assert ok(dL - q*Qm*d(rh)), sp.simplify(dL - q*Qm*d(rh))
print("4.13-4.15 dL/dtau = qQm drhat/dtau OK")

Jv = Lv - q*Qm*rh                                                # 4.16
J2 = sp.simplify(Jv.dot(Jv).subs(ph1, phid))
assert ok(J2 - (K2 + q**2*Qm**2))                                # 4.17-4.18
assert ok(Jv[2].subs(ph1, phid) - J)                             # 4.19-4.20
assert ok(rh.dot(Jv) + q*Qm)                                     # 4.21
print("4.16-4.21 OK")

# 4.22-4.24 y doble raiz en el marco alineado (J -> |J|)
Kp, qQ = sp.symbols('K qQ', positive=True)
cc = sp.Symbol('c')
Jm = sp.sqrt(Kp**2 + qQ**2)
Theta = Kp**2 - (Jm + qQ*cc)**2/(1 - cc**2)
cth = -qQ/Jm
assert ok(Theta.subs(cc, cth)) and ok(sp.diff(Theta, cc).subs(cc, cth))
print("4.23 doble raiz Theta(theta_c) = Theta'(theta_c) = 0 OK")

# 4.25-4.27 series y forma cerrada
eps = sp.Symbol('epsilon', positive=True)
cs = -eps/sp.sqrt(1 + eps**2)
assert ok(sp.series(cs, eps, 0, 6).removeO() - (-eps + eps**3/2 - sp.Rational(3, 8)*eps**5))
thc = sp.acos(cs)
assert ok(sp.series(thc, eps, 0, 5).removeO() - (sp.pi/2 + eps - eps**3/3))
assert all(abs(float((thc - (sp.pi/2 + sp.atan(eps))).subs(eps, v))) < 1e-14 for v in [0.01, 0.3, 2, 10])
eta = sp.Symbol('eta', positive=True)
assert ok(sp.series(-1/sp.sqrt(1 + eta**2), eta, 0, 3).removeO() - (-(1 - eta**2/2)))
print("4.25-4.27 series OK; forma cerrada theta_c = pi/2 + arctan(qQm/K)")

# Fig 4.1/4.2 numerico
qn, Qmn, Kn, Jn = 0.5, 0.64, 4.0, 3.0
Jmod = np.hypot(Kn, qn*Qmn)
thc_n = np.degrees(np.arccos(-qn*Qmn/Jmod))
alpha = np.arccos(Jn/Jmod)
print(f"theta_c = {thc_n:.3f} deg, alpha = {np.degrees(alpha):.3f} deg, nutacion {thc_n-np.degrees(alpha):.2f}-{thc_n+np.degrees(alpha):.2f}")
assert abs(thc_n - 94.574) < 1e-3
assert abs(thc_n - np.degrees(alpha) - 52.96) < 0.01 and abs(thc_n + np.degrees(alpha) - 136.19) < 0.01

# cono rotado: rhat(lam) satisface (dtheta/dlam)^2 = Theta(theta) y dphi/dlam = u csc^2
lam = np.linspace(0, 2*np.pi/Jmod, 4001)
tc = np.radians(thc_n)
v = np.array([np.sin(tc)*np.cos(Jmod*lam), np.sin(tc)*np.sin(Jmod*lam), np.cos(tc)*np.ones_like(lam)])
Ry = np.array([[np.cos(alpha), 0, np.sin(alpha)], [0, 1, 0], [-np.sin(alpha), 0, np.cos(alpha)]])
w = Ry @ v
th = np.arccos(w[2]); ph = np.unwrap(np.arctan2(w[1], w[0]))
dth = np.gradient(th, lam); dph = np.gradient(ph, lam)
Th = Kn**2 - (Jn + qn*Qmn*np.cos(th))**2/np.sin(th)**2
u = (Jn + qn*Qmn*np.cos(th))/np.sin(th)**2
sl = slice(5, -5)
print("max |thdot^2 - Theta| =", np.max(np.abs(dth[sl]**2 - Th[sl])), " max |phidot - u csc^2| =", np.max(np.abs(dph[sl] - u[sl])))
assert np.max(np.abs(dth[sl]**2 - Th[sl])) < 1e-3 and np.max(np.abs(dph[sl] - u[sl])) < 1e-3
print("\nTODO EL CAPITULO 4 VERIFICADO.")
