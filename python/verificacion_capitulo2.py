#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verificacion simbolica/numerica de TODO el Capitulo 2 (Geometria de Fondo).
Cubre ecs. 2.4-2.43: Christoffel, Ricci, Einstein, T^EM, conservacion de
T^q, m(r), B(r), caso wq=-2/3, horizontes de Cardano, factorizacion 2.40,
casos extremos y valores criticos de la Fig. 2.5.
Se corre antes de escribir el notebook Capitulo2_Completo.nb."""
import sympy as sp
import numpy as np
from scipy.integrate import quad

t, th, ph = sp.symbols('t theta phi', real=True)
r = sp.symbols('r', positive=True)
M, Q, Qe, Qm, gam, Nq, wq = sp.symbols('M Q Q_e Q_m gamma N_q w_q', real=True)
B = sp.Function('B')(r)
X = [t, r, th, ph]
g = sp.diag(-B, 1/B, r**2, r**2*sp.sin(th)**2)          # ec. 2.4
gi = g.inv()
n = 4
ok = lambda e: sp.simplify(sp.powsimp(sp.expand(e), force=True)) == 0

# --- Christoffel (2.5-2.7) ---
Gam = [[[sp.simplify(sum(gi[a, d]*(sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b])
        - sp.diff(g[b, c], X[d])) for d in range(n))/2) for c in range(n)]
        for b in range(n)] for a in range(n)]
Bp, Bpp = sp.diff(B, r), sp.diff(B, r, 2)
esperados = {(0, 0, 1): Bp/(2*B), (1, 0, 0): B*Bp/2, (1, 1, 1): -Bp/(2*B),
             (1, 2, 2): -r*B, (1, 3, 3): -r*B*sp.sin(th)**2, (2, 1, 2): 1/r,
             (2, 3, 3): -sp.sin(th)*sp.cos(th), (3, 1, 3): 1/r, (3, 2, 3): sp.cot(th)}
for (a, b, c), v in esperados.items():
    assert ok(Gam[a][b][c] - v), (a, b, c)
nz = {(a, min(b, c), max(b, c)) for a in range(n) for b in range(n) for c in range(n)
      if Gam[a][b][c] != 0}
assert nz == set(esperados), nz
print("2.5-2.7 Christoffel: OK (9 no nulos, ninguno extra)")

# --- Ricci (2.8-2.10) ---
def Ric(b, c):
    return sp.simplify(sum(sp.diff(Gam[a][b][c], X[a]) - sp.diff(Gam[a][b][a], X[c])
        + sum(Gam[a][a][d]*Gam[d][b][c] - Gam[a][c][d]*Gam[d][b][a] for d in range(n))
        for a in range(n)))
R = sp.Matrix(n, n, lambda b, c: Ric(b, c))
assert ok(R[0, 0] - (B*Bpp/2 + B*Bp/r))
assert ok(R[1, 1] - (-Bpp/(2*B) - Bp/(r*B)))
assert ok(R[2, 2] - (1 - B - r*Bp))
assert ok(R[3, 3] - (1 - B - r*Bp)*sp.sin(th)**2)
Rmix = gi*R
assert ok(Rmix[0, 0] - Rmix[1, 1])                       # R^t_t = R^r_r
Rs = sp.simplify(Rmix.trace())
assert ok(Rs - (-Bpp - 2*Bp/r + 2*(1 - B - r*Bp)/r**2))  # 2.11
G = sp.simplify(Rmix - sp.eye(n)*Rs/2)
assert ok(G[0, 0] - (B + r*Bp - 1)/r**2) and ok(G[0, 0] - G[1, 1])   # 2.12
assert ok(G[2, 2] - (Bpp/2 + Bp/r)) and ok(G[2, 2] - G[3, 3])         # 2.13
m = sp.Function('m')(r)
assert ok(G[0, 0].subs(B, 1 - 2*m/r).doit() + 2*sp.diff(m, r)/r**2)
print("2.8-2.13 Ricci, R, Einstein, G^t_t=-2m'/r^2: OK")

# --- Tensor EM (2.14-2.19), A_t=-Qe/r, A_phi=-Qm cos(theta) ---
A = [-Qe/r, 0, 0, -Qm*sp.cos(th)]
F = sp.Matrix(n, n, lambda a, b: sp.diff(A[b], X[a]) - sp.diff(A[a], X[b]))
assert ok(F[0, 1] + Qe/r**2) and ok(F[2, 3] - Qm*sp.sin(th))
Fup = gi*F*gi
F2 = sp.simplify(sum(F[a, b]*Fup[a, b] for a in range(n) for b in range(n)))
assert ok(F2 - 2*(Qm**2 - Qe**2)/r**4)                   # 2.17
TEM = sp.simplify((Fup*F.T - sp.eye(n)*F2/4)/(4*sp.pi))  # T^mu_nu = F^{mu a}F_{nu a}-...
TEM = sp.simplify(TEM.subs(B, sp.Function('B')(r)))
assert ok(TEM[0, 0] + (Qe**2 + Qm**2)/(8*sp.pi*r**4))    # 2.18
assert ok(TEM[1, 1] - TEM[0, 0])
assert ok(TEM[2, 2] + TEM[0, 0]) and ok(TEM[3, 3] - TEM[2, 2])  # 2.19
assert all(TEM[a, b] == 0 for a in range(n) for b in range(n) if a != b)
# Maxwell 2.3: d_mu(sqrt(-g) F^{mu nu}) = 0 para r>0
sg = r**2*sp.sin(th)
for nu in range(n):
    assert ok(sum(sp.diff(sg*Fup[mu, nu], X[mu]) for mu in range(n)))
print("2.14-2.19 F, F^2, T^EM (y Maxwell 2.3): OK")

# --- Quintaesencia (2.20-2.24) ---
rho = sp.Function('rho')(r)
pr, pth = -rho, (1 + 3*wq)*rho/2
assert ok((pr + 2*pth)/3 - wq*rho)                       # 2.21-2.22
cons = sp.diff(pr, r) + Bp/(2*B)*(rho + pr) + 2/r*(pr - pth)    # 2.23
sol = sp.dsolve(sp.Eq(cons, 0), rho)
assert ok(sol.rhs.subs('C1', Nq) - Nq*r**(-3*(1 + wq)))  # 2.24
# 2.23 = componente radial de nabla_mu T^mu_nu con T = diag(-rho,-rho,pth,pth)
T = sp.diag(-rho, pr, pth, pth)
divr = sp.simplify(sum(sp.diff(T[a, 1], X[a]) for a in range(n))
       + sum(Gam[a][a][d]*T[d, 1] for a in range(n) for d in range(n))
       - sum(Gam[d][a][1]*T[a, d] for a in range(n) for d in range(n)))
assert ok(divr - cons)
print("2.20-2.24 Kiselev rho_q = N_q r^{-3(1+w)}: OK")

# --- m(r), B(r) generales (2.25-2.31) ---
mr = M - Q**2/(2*r) - 4*sp.pi*Nq/(3*wq)*r**(-3*wq)       # 2.28
rhoq = Nq*r**(-3*(1 + wq))
assert ok(-2*sp.diff(mr, r)/r**2 - 8*sp.pi*(-Q**2/(8*sp.pi*r**4) - rhoq))   # 2.25
Bg = 1 - 2*mr/r
gw = sp.symbols('gamma_w')
Bg31 = Bg.subs(Nq, -3*wq*gw/(8*sp.pi))
assert ok(Bg31 - (1 - 2*M/r + Q**2/r**2 - gw/r**(3*wq + 1)))              # 2.31
# Ecuacion theta-theta (no usada en el texto): debe cumplirse sola
Gthth = (sp.diff(Bg, r, 2)/2 + sp.diff(Bg, r)/r)
rhs = 8*sp.pi*(Q**2/(8*sp.pi*r**4) + (1 + 3*wq)*rhoq/2)
assert ok(Gthth - rhs)
print("2.25-2.31 m(r), B(r) general (+ ec. theta-theta consistente): OK")

# --- wq = -2/3 (2.32-2.35) ---
B32 = sp.simplify(Bg31.subs({wq: sp.Rational(-2, 3), gw: gam}))
assert ok(B32 - (1 - 2*M/r + Q**2/r**2 - gam*r))
rq = (-3*wq*gw/(8*sp.pi)*r**(-3*(1 + wq))).subs({wq: sp.Rational(-2, 3), gw: gam})
assert ok(rq - gam/(4*sp.pi*r))
assert ok((1 + 3*sp.Rational(-2, 3))*rq/2 + gam/(8*sp.pi*r))
mq = (-4*sp.pi*Nq/(3*wq)*r**(-3*wq)).subs(Nq, -3*wq*gam/(8*sp.pi)).subs(wq, sp.Rational(-2, 3))
assert ok(mq - gam*r**2/2)
print("2.32-2.35 B=1-2M/r+Q^2/r^2-gamma r, rho_q, p_r, p_theta, m_q=gamma r^2/2: OK")

# --- Horizontes (2.36-2.40) simbolico: reduccion a cubica deprimida ---
Rr, y = sp.symbols('R y')
rg = 1/(3*gam)
cub = sp.expand((-gam*r**3 + r**2 - 2*M*r + Q**2).subs(r, rg*Rr)*(-3/rg**2))
mon = sp.expand(cub)
assert ok(mon - (Rr**3 - 3*Rr**2 + 6*M/rg*Rr - 3*Q**2/rg**2))
dep = sp.expand(mon.subs(Rr, 1 + y))
p_, q_ = dep.coeff(y, 1), dep.coeff(y, 0)
assert dep.coeff(y, 2) == 0
chi2 = 1 - 2*M/rg
assert ok(p_ + 3*chi2)
arg = -q_/(2*chi2**sp.Rational(3, 2))
assert ok(arg - (rg**2 - 3*M*rg + sp.Rational(3, 2)*Q**2)/(rg**2*chi2**sp.Rational(3, 2)))
print("2.36-2.39 cubica deprimida y argumento de Xi_0: OK (simbolico)")

def horizontes_cardano(Mv, Qv, gv):
    rgv = 1/(3*gv); chi = np.sqrt(1 - 2*Mv/rgv)
    Xi = np.arccos((rgv**2 - 3*Mv*rgv + 1.5*Qv**2)/(rgv**2*chi**3))/3
    return rgv*np.array([1 - np.sqrt(3)*chi*np.sin(Xi) - chi*np.cos(Xi),
                         1 + np.sqrt(3)*chi*np.sin(Xi) - chi*np.cos(Xi),
                         1 + 2*chi*np.cos(Xi)])

def horizontes_np(Mv, Qv, gv):
    z = np.roots([-gv, 1, -2*Mv, Qv**2])
    return np.sort(z[np.abs(z.imag) < 1e-12].real)

Mv, Qv, gv = 1.0, 0.8, 0.05
hc, hn = horizontes_cardano(Mv, Qv, gv), horizontes_np(Mv, Qv, gv)
print("  Cardano :", hc, "\n  np.roots:", hn)
assert np.allclose(hc, hn, atol=1e-12)
assert np.allclose(hc, [0.397391, 1.810343, 17.792266], atol=1e-6)
rv = np.linspace(0.1, 30, 500)
Bf = lambda x: 1 - 2*Mv/x + Qv**2/x**2 - gv*x
B40 = (rv - hc[0])*(rv - hc[1])*(hc[2] - rv)/(3*(1/(3*gv))*rv**2)
assert np.allclose(B40, Bf(rv), atol=1e-12)
for _ in range(200):     # barrido aleatorio
    Qr, gr = np.random.uniform(0.05, 1.0), np.random.uniform(0.005, 0.13)
    if len(horizontes_np(1, Qr, gr)) == 3 and horizontes_np(1, Qr, gr)[0] > 0:
        assert np.allclose(horizontes_cardano(1, Qr, gr), horizontes_np(1, Qr, gr), atol=1e-9)
print("2.36-2.40 horizontes + factorizacion: OK")

# Vieta (relaciones usadas implicitamente en 2.40)
assert np.isclose(hc.sum(), 1/gv) and np.isclose(np.prod(hc), Qv**2/gv)
assert np.isclose(hc[0]*hc[1] + hc[0]*hc[2] + hc[1]*hc[2], 2*Mv/gv)

# --- Extremos (2.41-2.43) ---
Q1, g1 = 2*sp.sqrt(3)*M/3, 1/(6*M)
assert ok(sp.expand(-g1*r**3 + r**2 - 2*M*r + Q1**2 + g1*(r - 2*M)**3))
disc = sp.discriminant(-gam*r**3 + r**2 - 2*M*r + Q**2, r)
g2 = sp.Rational(2, 27)/Q**4*(9*M*Q**2 - 8*M**3 + (4*M**2 - 3*Q**2)**sp.Rational(3, 2))
g2m = sp.Rational(2, 27)/Q**4*(9*M*Q**2 - 8*M**3 - (4*M**2 - 3*Q**2)**sp.Rational(3, 2))
for Qn in [0.3, 0.8, 1.05, 1.1]:
    assert abs(float(disc.subs({M: 1, Q: Qn, gam: g2.subs({M: 1, Q: Qn})}))) < 1e-10
    assert abs(float(disc.subs({M: 1, Q: Qn, gam: g2m.subs({M: 1, Q: Qn})}))) < 1e-10
g2v = float(g2.subs({M: 1, Q: 0.8}))
hh = np.roots([-g2v, 1, -2, 0.64]).real
print(f"2.43 gamma_2(Q=0.8) = {g2v:.6f}, raices = {np.sort(hh)}")
assert abs(g2v - 0.137) < 1e-3
# Q critico (r- = r+) a gamma=0.05: rama '-' de 2.43 con Q>M
from scipy.optimize import brentq
Qc = brentq(lambda x: float(g2m.subs({M: 1, Q: x})) - 0.05, 1.0001, 1.15)
print(f"Fig 2.5b: Q_c(gamma=0.05) = {Qc:.6f}")
assert abs(Qc - 1.028) < 1e-3
print("2.41-2.43 extremos y valores criticos de la Fig. 2.5: OK")

# --- Embedding (Fig 2.4): z(r) finito en ambos horizontes ---
zf = lambda x: np.sqrt(1/Bf(x) - 1)
zmax, err = quad(zf, hc[1], hc[2], limit=200)
print(f"Fig 2.4: z(r_++) - z(r_+) = {zmax:.6f} (err {err:.1e}); B<1 en (r+,r++): "
      f"{bool(np.all(Bf(np.linspace(hc[1]+1e-6, hc[2]-1e-6, 2000)) < 1))}")
print("\nTODO EL CAPITULO 2 VERIFICADO.")
