# -*- coding: utf-8 -*-
"""Fuerza de autointeraccion local (Landau-Lifshitz + termino de Ricci) en el agujero negro
RN + quintaesencia, B(r) = 1 - 2M/r + Q^2/r^2 - gamma r, A_t = -Q/r, Q_m = 0, signatura (-+++).

Todo en unidades G = c = 1, m = 1: q es la carga especifica y la intensidad de la
autofuerza es eps = q_fis^2/(m M) = q^2 (m/M). Por unidad de masa:

  f^mu = eps M [ (2/3) q  grad_l F^mu_n u^n u^l
               + (2/3) q^2 ( F^mu_n F^n_l u^l - (F_nl u^l)(F^n_k u^k) u^mu )
               + (1/3) h^mu_n R^n_l u^l ]

Este modulo construye f^mu simbolicamente para una velocidad ecuatorial arbitraria
u = (ut, ur, 0, uph) y exporta funciones numericas (lambdify) para el integrador.
"""
import sympy as sp

t, r, th, ph = sp.symbols("t r theta phi")
M, Q, G, q, eps = sp.symbols("M Q gamma q epsilon", real=True)
ut, ur, uph = sp.symbols("u_t u_r u_phi", real=True)
X = [t, r, th, ph]

B = 1 - 2*M/r + Q**2/r**2 - G*r
g = sp.diag(-B, 1/B, r**2, r**2*sp.sin(th)**2)
gi = g.inv()

# Christoffel Gam[a][b][c] = Gamma^a_{bc}
Gam = [[[sp.simplify(sum(gi[a, d]*(sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                         for d in range(4))/2) for c in range(4)] for b in range(4)] for a in range(4)]

# Ricci R_{bd} = d_a Gam^a_{bd} - d_d Gam^a_{ba} + Gam^a_{ae} Gam^e_{bd} - Gam^a_{de} Gam^e_{ba}
def ricci(b, d):
    s = 0
    for a in range(4):
        s += sp.diff(Gam[a][b][d], X[a]) - sp.diff(Gam[a][b][a], X[d])
        for e in range(4):
            s += Gam[a][a][e]*Gam[e][b][d] - Gam[a][d][e]*Gam[e][b][a]
    return sp.simplify(s)

Ric = sp.Matrix(4, 4, lambda b, d: ricci(b, d))
Rmix = sp.simplify(gi*Ric)                     # R^a_b

# Campo: A_t = -Q/r  ->  F_{ab} = d_a A_b - d_b A_a
A = [-Q/r, 0, 0, 0]
Fdn = sp.Matrix(4, 4, lambda a, b: sp.diff(A[b], X[a]) - sp.diff(A[a], X[b]))
Fmix = sp.simplify(gi*Fdn)                     # F^a_b

# grad_l F^a_b = d_l F^a_b + Gam^a_{ls} F^s_b - Gam^s_{lb} F^a_s
def dF(l, a, b):
    s = sp.diff(Fmix[a, b], X[l])
    for c in range(4):
        s += Gam[a][l][c]*Fmix[c, b] - Gam[c][l][b]*Fmix[a, c]
    return s

u = [ut, ur, 0, uph]
ecu = {th: sp.pi/2}

T1 = [sp.simplify(sum(dF(l, a, b)*u[b]*u[l] for l in range(4) for b in range(4)).subs(ecu)) for a in range(4)]
Fu = [sp.simplify(sum(Fmix[a, b]*u[b] for b in range(4)).subs(ecu)) for a in range(4)]
FFu = [sp.simplify(sum(Fmix[a, b]*Fu[b] for b in range(4)).subs(ecu)) for a in range(4)]
gq = g.subs(ecu)
Fu2 = sp.simplify(sum(gq[a, a]*Fu[a]**2 for a in range(4)))          # (F u)^2 >= 0
Ru = [sp.simplify(sum(Rmix[a, b]*u[b] for b in range(4)).subs(ecu)) for a in range(4)]
uRu = sp.simplify(sum(gq[a, a]*u[a]*Ru[a] for a in range(4)))

f_LL = [sp.simplify(eps*M*(sp.Rational(2, 3)*q*T1[a] + sp.Rational(2, 3)*q**2*(FFu[a] - Fu2*u[a])))
        for a in range(4)]
f_Ric = [sp.simplify(eps*M*sp.Rational(1, 3)*(Ru[a] + u[a]*uRu)) for a in range(4)]

# Lorentz por unidad de masa: a^mu = q F^mu_n u^n
a_L = [q*Fu[a] for a in range(4)]

ARGS = (r, ut, ur, uph, M, Q, G, q, eps)
GamE = [[[Gam[a][b][c].subs(ecu) for c in range(4)] for b in range(4)] for a in range(4)]


def numerico():
    """Funciones numericas para el integrador (componentes t, r, phi)."""
    idx = (0, 1, 3)
    acc_geo = [-sum(GamE[a][b][c]*u[b]*u[c] for b in range(4) for c in range(4)) for a in idx]
    fL = sp.lambdify(ARGS, [a_L[a] for a in idx], "numpy")
    fLL = sp.lambdify(ARGS, [f_LL[a] for a in idx], "numpy")
    fR = sp.lambdify(ARGS, [f_Ric[a] for a in idx], "numpy")
    fG = sp.lambdify(ARGS, acc_geo, "numpy")
    return fG, fL, fLL, fR


if __name__ == "__main__":
    sp.init_printing(use_unicode=True)
    print("R^t_t =", sp.simplify(Rmix[0, 0]), "  R^r_r =", sp.simplify(Rmix[1, 1]))
    print("R^th_th =", sp.simplify(Rmix[2, 2]), "  R^ph_ph =", sp.simplify(Rmix[3, 3]))
    print("F^r_t =", Fmix[1, 0], "  F^t_r =", Fmix[0, 1])
    for nom, v in (("T1", T1), ("FFu", FFu), ("Ru", Ru)):
        print(nom, [sp.factor(x) for x in v])
    print("(Fu)^2 =", sp.factor(Fu2), "   u.R.u =", sp.factor(uRu))
    for nom, v in (("f_LL", f_LL), ("f_Ric", f_Ric)):
        print(nom, [sp.factor(x) for x in v])
