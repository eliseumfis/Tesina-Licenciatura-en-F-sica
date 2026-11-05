#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verificacion del Capitulo 5 (Movimiento angular theta), ecs. 5.1-5.18 y
Fig. 5.1. Se corre antes de escribir Capitulo5_Completo.nb."""
import sympy as sp
import numpy as np
from scipy.integrate import solve_ivp

ok = lambda e: sp.simplify(e) == 0
K, qQ = sp.symbols('K qQ', positive=True)
J, xi, lam, lam0 = sp.symbols('J xi lambda lambda0', real=True)
Jm = sp.sqrt(K**2 + qQ**2)                                       # 4.18

# 5.1-5.5
th = sp.Symbol('theta')
u = J + qQ*sp.cos(th)
Theta = K**2 - u**2/sp.sin(th)**2                                # 5.1
Xi = K**2*(1 - xi**2) - (J + qQ*xi)**2                           # 5.3
assert ok(((1 - sp.cos(th)**2)*Theta - Xi.subs(xi, sp.cos(th))).rewrite(sp.cos))
assert ok(sp.expand(Xi) - (-(K**2 + qQ**2)*xi**2 - 2*qQ*J*xi + K**2 - J**2))   # 5.4
assert ok(sp.expand(Xi) - (-Jm**2*xi**2 - 2*qQ*J*xi + K**2 - J**2))            # 5.5
print("5.1-5.5 OK")

# 5.6-5.8 raices
xp = (-qQ*J + K*sp.sqrt(Jm**2 - J**2))/Jm**2
xm = (-qQ*J - K*sp.sqrt(Jm**2 - J**2))/Jm**2
assert ok(Xi.subs(xi, xp)) and ok(Xi.subs(xi, xm))
assert ok(xp.subs(J, Jm) + qQ/Jm) and ok(xp.subs(J, Jm) - xm.subs(J, Jm))      # 5.8
print("5.6-5.8 OK")

# 5.10-5.11
x0 = (xp + xm)/2; A = (xp - xm)/2
assert ok(x0 + qQ*J/Jm**2) and ok(A - K*sp.sqrt(Jm**2 - J**2)/Jm**2)
assert ok(sp.expand(Xi - Jm**2*(xp - xi)*(xi - xm)))
assert ok(sp.expand(Xi - Jm**2*(A**2 - (xi - x0)**2)))
print("5.10-5.11 OK")

# 5.13-5.16: xi(lam) = x0 + A cos(Jm(lam-lam0)) cumple (xi')^2 = Xi y xi'' = Xi'/2
xs = x0 + A*sp.cos(Jm*(lam - lam0))
assert ok(sp.diff(xs, lam)**2 - Xi.subs(xi, xs))
assert ok(sp.diff(xs, lam, 2) - sp.diff(Xi, xi).subs(xi, xs)/2)
assert ok(sp.diff(Xi, xi)/2 + Jm**2*(xi - x0))                   # oscilador lineal
print("5.12-5.16 OK  (xi'' = -Jm^2 (xi - xi0))")

# conexion con Cap. 4: xi_pm = cos(theta_c -+ alpha)
cthc, sthc = -qQ/Jm, K/Jm
ca, sa = J/Jm, sp.sqrt(Jm**2 - J**2)/Jm
assert ok(xp - (cthc*ca + sthc*sa)) and ok(xm - (cthc*ca - sthc*sa))
assert ok(x0 - cthc*ca) and ok(A - sthc*sa)
print("xi_+- = cos(theta_c -+ alpha), xi0 = cos thc cos a, A = sin thc sin a OK")

# numerico: parametros de la Fig. 5.1
Kn, qn, Qmn, Jn = 4.0, 0.5, 0.64, 3.0
qQn = qn*Qmn; Jmn = np.hypot(Kn, qQn)
xpn = (-qQn*Jn + Kn*np.sqrt(Jmn**2 - Jn**2))/Jmn**2
xmn = (-qQn*Jn - Kn*np.sqrt(Jmn**2 - Jn**2))/Jmn**2
th1, th2 = np.degrees(np.arccos(xpn)), np.degrees(np.arccos(xmn))
T = 2*np.pi/Jmn
print(f"Jmod={Jmn:.6f} theta1={th1:.4f} theta2={th2:.4f} T={T:.6f} xi0={(xpn+xmn)/2:.6f} A={(xpn-xmn)/2:.6f}")
assert abs(th1 - 52.96) < 0.01 and abs(th2 - 136.19) < 0.01

# integrar theta'' = Theta'(theta)/2, phi' = u/sin^2 en tiempo de Mino y comparar con 5.16
def rhs(l, y):
    t, v, p = y
    s, c = np.sin(t), np.cos(t)
    uu = Jn + qQn*c
    dTh = 2*uu*(qQn*s)/s**2 + 2*uu**2*c/s**3      # dTheta/dtheta
    return [v, dTh/2, uu/s**2]
# arrancar en theta1 (punto de retorno superior), lam0 = 0
sol = solve_ivp(rhs, [0, 3*T], [np.arccos(xpn), 0.0, 0.0], rtol=1e-12, atol=1e-12, dense_output=True)
ll = np.linspace(0, 3*T, 2000)
thnum = sol.sol(ll)[0]
thcl = np.arccos(-qQn*Jn/Jmn**2 + Kn*np.sqrt(Jmn**2 - Jn**2)/Jmn**2*np.cos(Jmn*ll))
print("max |theta_num - theta_5.16| =", np.max(np.abs(thnum - thcl)))
assert np.max(np.abs(thnum - thcl)) < 1e-8
dphi = sol.sol(T)[2] - sol.sol(0)[2]
print("avance de phi por periodo =", dphi, "(2 pi =", 2*np.pi, ")")
assert abs(dphi - 2*np.pi) < 1e-8

# isocronia: periodo no depende de J (amplitud)
for Jt in [0.0, 1.0, 2.0, 3.9]:
    x0t = -qQn*Jt/Jmn**2; At = Kn*np.sqrt(Jmn**2 - Jt**2)/Jmn**2
    s2 = solve_ivp(lambda l, y: [y[1], -Jmn**2*(y[0] - x0t)], [0, T], [x0t + At, 0], rtol=1e-12, atol=1e-12)
    assert abs(s2.y[0, -1] - (x0t + At)) < 1e-9
# caso J < qQm: avance de phi por periodo = 0
Js = 0.2
xp2 = (-qQn*Js + Kn*np.sqrt(Jmn**2 - Js**2))/Jmn**2
def rhs2(l, y):
    t, v, p = y
    s, c = np.sin(t), np.cos(t); uu = Js + qQn*c
    return [v, (2*uu*qQn*s/s**2 + 2*uu**2*c/s**3)/2, uu/s**2]
s3 = solve_ivp(rhs2, [0, T], [np.arccos(xp2), 0, 0], rtol=1e-12, atol=1e-12)
print("J=0.2<qQm: avance de phi por periodo =", s3.y[2, -1])
assert abs(s3.y[2, -1]) < 1e-7
print("isocronia y avance 2pi / 0 OK")

# orbita real (Cap. 3): theta(lambda) de la orbita completa = 5.16
M, Q, Qe, Qm, g, m, q = 1, 0.8, 0.48, 0.64, 0.05, 1, 0.5
B = lambda r: 1 - 2*M/r + Q**2/r**2 - g*r
dB = lambda r: 2*M/r**2 - 2*Q**2/r**3 - g
En = 0.92
def full(tau, y):
    t, r, th, ph, td, rd, thd, phd, lm = y
    s, c = np.sin(th), np.cos(th)
    # geodesica + Lorentz con A = (-Qe/r, 0, 0, -Qm cos th)
    tdd = -dB(r)/B(r)*rd*td + q*Qe/r**2*rd/B(r)
    rdd = (-0.5*B(r)*dB(r)*td**2 + 0.5*dB(r)/B(r)*rd**2 + B(r)*r*(thd**2 + s**2*phd**2)
           + q*B(r)*Qe/r**2*td)
    thdd = -2*rd*thd/r + s*c*phd**2 + q*Qm*s*phd/r**2
    phdd = -2*rd*phd/r - 2*c/s*thd*phd - q*Qm*thd/(r**2*s)
    return [td, rd, thd, phd, tdd, rdd, thdd, phdd, 1/r**2]
r0, th0 = 10.0, np.pi/2
y0 = [0, r0, th0, 0, (En - q*Qe/r0)/B(r0), -np.sqrt((En - q*Qe/r0)**2 - B(r0)*(m**2 + Kn**2/r0**2)),
      np.sqrt(Kn**2 - (Jn + q*Qm*np.cos(th0))**2/np.sin(th0)**2)/r0**2, (Jn + q*Qm*np.cos(th0))/(r0**2*np.sin(th0)**2), 0]
ev = lambda tau, y: y[1] - 12.0; ev.terminal = True; ev.direction = 1
so = solve_ivp(full, [0, 2000], y0, rtol=1e-12, atol=1e-12, events=ev, dense_output=True)
lamF = so.y[8, -1]
print(f"orbita E={En}: tau_final={so.t[-1]:.3f}, rmin={so.y[1].min():.4f}, lambda_final={lamF:.4f}, periodos={lamF/T:.3f}")
# fase inicial: xi(0)=0, xi'(0) = -sin th0 * r0^2 thdot0 < 0
x0n = -qQn*Jn/Jmn**2; An = Kn*np.sqrt(Jmn**2 - Jn**2)/Jmn**2
psi0 = np.arccos((np.cos(th0) - x0n)/An)   # xi decrece => psi creciente desde psi0 in (0,pi)
xi_cl = x0n + An*np.cos(Jmn*so.y[8] + psi0)
print("max |cos theta(orbita) - 5.15| =", np.max(np.abs(np.cos(so.y[2]) - xi_cl)))
assert np.max(np.abs(np.cos(so.y[2]) - xi_cl)) < 1e-7
print("\nTODO EL CAPITULO 5 VERIFICADO.")
