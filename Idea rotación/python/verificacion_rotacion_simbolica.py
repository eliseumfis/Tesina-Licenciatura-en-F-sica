#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Verificacion simbolica (SymPy) de la parte analitica de la idea de rotacion:
Kerr-Newman dionico rodeado de quintaesencia (w = -2/3), metrica de Newman-Janis
en la version de Toshmatov et al. (2017) / Azreg-Ainou (2014):

    ds^2 = -(Delta - a^2 s^2)/Sigma dt^2 + Sigma/Delta dr^2 + Sigma dth^2
           - 2 a s^2 (r^2 + a^2 - Delta)/Sigma dt dphi
           + s^2 [(r^2 + a^2)^2 - a^2 Delta s^2]/Sigma dphi^2,
    Sigma = r^2 + a^2 cos^2 th,  Delta = r^2 B(r) + a^2 = r^2 - 2 M r + a^2 + Q^2 - gamma r^3,
    A = -(Qe r/Sigma)(dt - a s^2 dphi) + (Qm cos th/Sigma)(a dt - (r^2 + a^2) dphi).

Cada chequeo imprime OK/FALLA. Convencion de la tesina: L = 1/2 g xdot xdot + q A xdot,
A_t(a=0) = -Qe/r, A_phi(a=0) = -Qm cos th.
"""
import sympy as sp

t, r, th, ph = sp.symbols("t r theta phi", real=True)
M, a, Q, Qe, Qm, g, q, m = sp.symbols("M a Q Q_e Q_m gamma q m", real=True)
E, L, K = sp.symbols("E L K", real=True)
X = [t, r, th, ph]
s, c = sp.sin(th), sp.cos(th)

Sig = r**2 + a**2*c**2
Bst = 1 - 2*M/r + Q**2/r**2 - g*r
Del = sp.expand(r**2*Bst + a**2)

gmat = sp.zeros(4)
gmat[0, 0] = -(Del - a**2*s**2)/Sig
gmat[0, 3] = gmat[3, 0] = -a*s**2*(r**2 + a**2 - Del)/Sig
gmat[1, 1] = Sig/Del
gmat[2, 2] = Sig
gmat[3, 3] = s**2*((r**2 + a**2)**2 - a**2*Del*s**2)/Sig
A = sp.Matrix([(-Qe*r + a*Qm*c)/Sig, 0, 0, (Qe*r*a*s**2 - Qm*c*(r**2 + a**2))/Sig])

res = []


SS, CC = sp.symbols("S C")


def cero(expr):
    """Igualdad exacta a cero de una expresion racional en (r, sin th, cos th, ...):
    numerador expandido, sin th -> S, cos th -> C, y resto modulo S^2 + C^2 - 1."""
    expr = sp.sympify(expr)
    if expr.has(sp.oo, sp.zoo, sp.nan):
        return False
    num = sp.numer(sp.together(sp.expand(expr)))
    num = sp.expand(num.subs({sp.sin(th): SS, sp.cos(th): CC}))
    if num.has(th):
        return sp.simplify(num) == 0
    return sp.expand(sp.rem(num, SS**2 + CC**2 - 1, SS)) == 0


def chk(nombre, expr):
    ok = cero(expr)
    res.append(ok)
    print(("OK    " if ok else "FALLA ") + nombre)


# ---------------------------------------------------------------- 1. limites de la metrica
chk("Delta = r^2 - 2Mr + a^2 + Q^2 - gamma r^3", Del - (r**2 - 2*M*r + a**2 + Q**2 - g*r**3))
est = {a: 0}
chk("a=0: g_tt = -B(r)", gmat[0, 0].subs(est) + Bst)
chk("a=0: g_rr = 1/B(r)", gmat[1, 1].subs(est) - 1/Bst)
chk("a=0: g_phph = r^2 sin^2", gmat[3, 3].subs(est) - r**2*s**2)
chk("a=0: g_tph = 0", gmat[0, 3].subs(est))
chk("a=0: A_t = -Qe/r (convencion de la tesina)", A[0].subs(est) + Qe/r)
chk("a=0: A_phi = -Qm cos th", A[3].subs(est) + Qm*c)
# Kerr-Newman (gamma = 0) en la forma de Boyer-Lindquist de los libros
DKN = r**2 - 2*M*r + a**2 + Q**2
gKN_tt = -(1 - (2*M*r - Q**2)/Sig)
gKN_tph = -a*s**2*(2*M*r - Q**2)/Sig
gKN_phph = (r**2 + a**2 + a**2*s**2*(2*M*r - Q**2)/Sig)*s**2
chk("gamma=0: g_tt de Kerr-Newman", gmat[0, 0].subs(g, 0) - gKN_tt)
chk("gamma=0: g_tph de Kerr-Newman", gmat[0, 3].subs(g, 0) - gKN_tph)
chk("gamma=0: g_phph de Kerr-Newman", gmat[3, 3].subs(g, 0) - gKN_phph)
chk("gamma=0: g_rr de Kerr-Newman", gmat[1, 1].subs(g, 0) - Sig/DKN)
chk("Q=gamma=0: g_tt de Kerr = -(1 - 2Mr/Sigma)", gmat[0, 0].subs({Q: 0, g: 0}) + 1 - 2*M*r/Sig)
# forma 'masa efectiva': Delta = r^2 - 2 m(r) r + a^2 con 2 m(r) = 2M - Q^2/r + gamma r^2
mr = M - Q**2/(2*r) + g*r**2/2
chk("Delta = r^2 + a^2 - 2 m(r) r,  m(r) = M - Q^2/2r + gamma r^2/2", Del - (r**2 + a**2 - 2*mr*r))
chk("g_tt = -(1 - 2 m(r) r/Sigma)", gmat[0, 0] + 1 - 2*mr*r/Sig)

# ---------------------------------------------------------------- 2. determinante e inversa
detg = gmat.det(method="berkowitz")
chk("det g = -Sigma^2 sin^2 th", detg + Sig**2*s**2)
ginv = sp.zeros(4)
ginv[0, 0] = -((r**2 + a**2)**2 - a**2*Del*s**2)/(Sig*Del)
ginv[0, 3] = ginv[3, 0] = -a*(r**2 + a**2 - Del)/(Sig*Del)
ginv[3, 3] = (Del - a**2*s**2)/(Sig*Del*s**2)
ginv[1, 1] = Del/Sig
ginv[2, 2] = 1/Sig
for i in range(4):
    for j in range(4):
        chk(f"(g g^-1 - 1)[{i}{j}] = 0", (gmat*ginv - sp.eye(4))[i, j])

# ---------------------------------------------------------------- 3. Maxwell y campos
F = sp.Matrix(4, 4, lambda i, j: sp.diff(A[j], X[i]) - sp.diff(A[i], X[j]))
Fup = ginv*F*ginv
sqg = Sig*s
for nu in range(4):
    div = sum(sp.diff(sqg*Fup[mu, nu], X[mu]) for mu in range(4))
    chk(f"Maxwell en vacio d_mu(sqrt(-g) F^(mu {nu})) = 0 para todo Delta(r)", div)
# Cargas por la ley de Gauss en el infinito
Er_inf = sp.limit(sp.simplify(F[1, 0]*r**2).subs(th, sp.pi/3), r, sp.oo)
chk("F_rt r^2 -> Qe (carga electrica, r -> oo)", sp.simplify(Er_inf - Qe))   # F_rt = d_r A_t = Qe/r^2
Fthph = sp.simplify(F[2, 3])
chk("F_th ph -> Qm sin th (r -> oo): carga magnetica", sp.limit(Fthph.subs(th, sp.pi/3), r, sp.oo) - Qm*sp.sin(sp.pi/3))

# ---------------------------------------------------------------- 4. Separabilidad de H-J
# P_mu = p_mu - q A_mu,  p_t = -E,  p_phi = L.   H = 1/2 g^{mu nu} P P = -m^2/2
Pt = -E - q*A[0]
Pph = L - q*A[3]
chk("(r^2+a^2) A_t + a A_phi = -Qe r   (solo r)", (r**2 + a**2)*A[0] + a*A[3] + Qe*r)
chk("A_phi + a sin^2 A_t = -Qm cos th  (solo th)", A[3] + a*s**2*A[0] + Qm*c)
pr, pth = sp.symbols("p_r p_th")
Hsig = sp.expand(Sig*(ginv[0, 0]*Pt**2 + 2*ginv[0, 3]*Pt*Pph + ginv[3, 3]*Pph**2
                      + ginv[1, 1]*pr**2 + ginv[2, 2]*pth**2) + m**2*Sig)
Rr = ((r**2 + a**2)*E - a*L - q*Qe*r)**2
Th = (L - a*E*s**2 + q*Qm*c)**2/s**2
forma = -Rr/Del + Th + Del*pr**2 + pth**2 + m**2*(r**2 + a**2*c**2)
chk("Sigma(2H + m^2) = -R(r)/Delta + Theta(th) + Delta p_r^2 + p_th^2  (separable)", Hsig - forma)
# Constante de Carter: K = p_th^2 + (L - aE s^2 + qQm c)^2/s^2 + m^2 a^2 c^2 = R/Delta - Delta p_r^2 - m^2 r^2
chk("Sigma(2H+m^2) sin derivada cruzada r-th (sin p's)", sp.diff(Hsig.subs({pr: 0, pth: 0}), r, th))
# Caso NO separable: potencial estatico sin rotar en la metrica rotante
Anr = sp.Matrix([-Qe/r, 0, 0, -Qm*c])
Ptn, Pphn = -E - q*Anr[0], L - q*Anr[3]
Hn = sp.expand(Sig*(ginv[0, 0]*Ptn**2 + 2*ginv[0, 3]*Ptn*Pphn + ginv[3, 3]*Pphn**2))
cruz = sp.factor(sp.together(sp.diff(Hn, r, th)))
print("      A estatico sin rotar: d_r d_th[Sigma H] =", sp.factor(cruz))
nz = not cero(cruz)
res.append(nz)
print(("OK    " if nz else "FALLA ") + "con A sin rotar la separabilidad se pierde (termino cruzado ~ a q Qm)")
cruz0 = sp.factor(sp.together(cruz.subs(Qm, 0)))
print("      ... y con Qm = 0 queda:", sp.factor(cruz0))
# Plano ecuatorial: dTheta/dth en th = pi/2
Thfull = -(L - a*E*s**2 + q*Qm*c)**2/s**2 - m**2*a**2*c**2
dTh = sp.simplify(sp.diff(Thfull, th).subs(th, sp.pi/2))
chk("dTheta/dth(pi/2) = 2 q Qm (L - aE): ecuatorial solo si q Qm = 0", dTh - 2*q*Qm*(L - a*E))

# ---------------------------------------------------------------- 5. Horizontes y ergorregion
chk("Delta = r^2 B_est(r; Q^2 -> Q^2 + a^2) (horizontes = estaticos con Q^2+a^2)",
    Del - (r**2*Bst).subs(Q**2, Q**2 + a**2))
chk("g_tt = 0  <=>  r^2 B_est(r; Q^2 -> Q^2 + a^2 cos^2) = 0 (ergosuperficie)",
    sp.numer(sp.together(gmat[0, 0]))*(-1) - (r**2*Bst).subs(Q**2, Q**2 + a**2*c**2))
chk("en el ecuador la ergosuperficie es el horizonte estatico con carga Q",
    (Del - a**2).subs(th, sp.pi/2) - r**2*Bst)
# Velocidad angular del horizonte
Om = -gmat[0, 3]/gmat[3, 3]
rh = sp.symbols("r_h", positive=True)
OmH = sp.simplify((-gmat[0, 3]/gmat[3, 3]).subs(g, (rh**2 - 2*M*rh + a**2 + Q**2)/rh**3).subs(r, rh))
chk("Omega_H = a/(r_h^2 + a^2)", OmH - a/(rh**2 + a**2))

# ---------------------------------------------------------------- 6. Plano ecuatorial
eq = {th: sp.pi/2}
geq = gmat.subs(eq)
chk("ecuador: g_tt = -(1 - 2M/r + Q^2/r^2 - gamma r) = -B_est", geq[0, 0] + Bst)
chk("ecuador: g_tph = -a(2M/r - Q^2/r^2 + gamma r)", geq[0, 3] + a*(2*M/r - Q**2/r**2 + g*r))
chk("ecuador: A_t = -Qe/r, A_phi = a Qe/r", (A[0].subs(eq) + Qe/r) + (A[3].subs(eq) - a*Qe/r))
# Velocidad angular kepleriana neutra en el ecuador (q = 0)
Op = sp.symbols("Omega")
f = sp.diff(geq[0, 0], r) + 2*sp.diff(geq[0, 3], r)*Op + sp.diff(geq[3, 3], r)*Op**2
# forma cerrada: Omega_K = +- sqrt(Mr - Q^2 - gamma r^3/2) / (r^2 +- a sqrt(...))
sq = sp.sqrt(M*r - Q**2 - g*r**3/2)
cand = [sq/(r**2 + a*sq), -sq/(r**2 - a*sq)]
for cnd in cand:
    ok = sp.simplify(sp.expand(f.subs(Op, cnd)*(r**2 + a*sq)**2*(r**2 - a*sq)**2)) == 0
    res.append(ok)
    print(("OK    " if ok else "FALLA ") + f"Omega_K = {cnd}")

print("\nTotal:", sum(res), "/", len(res), "chequeos OK")
