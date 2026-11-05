# -*- coding: utf-8 -*-
"""Verificacion numerica (correr ANTES que todo lo demas) de las formulas de la Idea radiacion.
Cada chequeo imprime OK / FALLA con el error. Ver latex/radiacion.tex para la derivacion."""
import numpy as np
import sympy as sp
import ll_simbolico as L
import radiacion_modelo as R

fallas = 0


def chk(nombre, err, tol):
    global fallas
    ok = abs(err) < tol
    fallas += not ok
    print(f"[{'OK' if ok else 'FALLA'}] {nombre}:  err = {float(err):.3e}")


r, M, Q, G, q, eps = L.r, L.M, L.Q, L.G, L.q, L.eps
ut, ur, uph = L.ut, L.ur, L.uph
B = L.B
k = sp.Symbol("k", real=True)
J = sp.Symbol("J", positive=True)

# ---- 1. Ricci de la metrica (ecs. R.14) -------------------------------------------------
chk("R^t_t = R^r_r = -Q^2/r^4 + gamma/r", sp.simplify(L.Rmix[0, 0] - (-Q**2/r**4 + G/r)) != 0, 0.5)
chk("R^ph_ph = Q^2/r^4 + 2 gamma/r", sp.simplify(L.Rmix[3, 3].subs(L.th, sp.pi/2) - (Q**2/r**4 + 2*G/r)) != 0, 0.5)

# ---- 2. Ortogonalidad u.f = 0 con u normalizada (u^t despejada de u.u = -1) ---------------
utn = sp.sqrt((1 + ur**2/B + r**2*uph**2)/B)
for nom, f in (("f_LL", L.f_LL), ("f_Ric", L.f_Ric)):
    uf = -B*utn*f[0].subs(ut, utn) + ur/B*f[1].subs(ut, utn) + r**2*uph*f[3].subs(ut, utn)
    val = sp.lambdify((r, ur, uph, M, Q, G, q, eps), uf)(7.3, 0.21, 0.051, 1., 0.3, 1e-3, -2.2, 1.)
    chk(f"u.{nom} = 0 (orbita generica)", val, 1e-14)

# ---- 3. Formas cerradas para la orbita circular (ecs. R.17-R.19, R.21) --------------------
circ = {ur: 0}
utc = sp.Symbol("U", positive=True)
fLLt = sp.Rational(2, 3)*eps*M*k*J**2/r**5*(1 - k*utc/r)
fLLph = sp.Rational(2, 3)*eps*M*k*B*utc*J/r**5*(1 - k*utc/r)
fRicph = eps*M/3*(J/r**2)*(2*Q**2/r**4 + G/r)*B*utc**2
fRict = eps*M/3*utc*(J**2/r**2)*(2*Q**2/r**4 + G/r)
sus = {ut: utc, uph: J/r**2, q: k/Q}
chk("f^r_LL = 0 en orbita circular", sp.simplify(L.f_LL[1].subs(circ)), 1e-30)
# f^t usa (u^t)^2 B = 1 + J^2/r^2 (normalizacion): se evalua numericamente sobre la orbita
num = dict(r=6.9, M=1., Q=0.3, G=1e-3, k=-1.46)
cc = R.circular(num["r"], num["k"], num["Q"], num["G"])
vals = {r: num["r"], M: 1, Q: num["Q"], G: num["G"], k: num["k"], eps: 1, J: cc[1], utc: cc[2]}
for nom, a, b in (("f^t_LL", L.f_LL[0], fLLt), ("f^ph_LL", L.f_LL[3], fLLph),
                  ("f^t_Ric", L.f_Ric[0], fRict), ("f^ph_Ric", L.f_Ric[3], fRicph)):
    va = float(a.subs(circ).subs(sus).subs(vals)); vb = float(b.subs(vals))
    chk(f"{nom} forma cerrada ({va:.6e})", (va - vb)/vb, 1e-12)

# ---- 4. Orbita circular cerrada: R(r) = R'(r) = 0 -----------------------------------------
En = sp.Symbol("En")
Rr = (En - k/r)**2 - B*(1 + J**2/r**2)
for (rr_, kk, Qh, GG) in ((6.9, -1.46, 0.3, 1e-3), (12., 0.5, 0.3, 1e-3), (8., 0., 0., 0.)):
    E0, J0, ut0, uph0, Om0 = R.circular(rr_, kk, Qh, GG)
    s = {r: rr_, k: kk, Q: Qh, G: GG, M: 1, En: E0, J: J0}
    chk(f"R=0, R'=0 (r={rr_}, k={kk})", max(abs(float(Rr.subs(s))), abs(float(sp.diff(Rr, r).subs(s)))), 1e-13)

# ---- 5. dE/dtau = -f_t = (u^phi/u^t) f_phi  vs ec. R.20 ---------------------------------
fG_, fL_, fLL_, fR_ = L.numerico()
for (rr_, kk, Qh, GG) in ((6.9, -1.46, 0.3, 1e-3), (15., 0.3, 0.8, 0.), (9., -0.2, 0.3, 1e-3)):
    E0, J0, ut0, uph0, Om0 = R.circular(rr_, kk, Qh, GG)
    ft = fLL_(rr_, ut0, 0., uph0, 1., Qh, GG, kk/Qh, 1.)[0]
    dE_sym = R.Bf(rr_, Qh, GG)*ft          # -f_t = B f^t
    chk(f"dE/dtau LL simb. vs R.20 (r={rr_}, k={kk})", (dE_sym - R.dEdtau_LL(rr_, kk, Qh, GG))/dE_sym, 1e-12)
    fph = fLL_(rr_, ut0, 0., uph0, 1., Qh, GG, kk/Qh, 1.)[2]
    chk("   dE = Omega dJ  (f_t = -Omega f_phi)", (R.Bf(rr_, Qh, GG)*ft - Om0*rr_**2*fph)/dE_sym, 1e-12)
    fR0 = fR_(rr_, ut0, 0., uph0, 1., Qh, GG, kk/Qh, 1.)[0]
    chk("   dE/dtau Ricci vs R.22", (R.Bf(rr_, Qh, GG)*fR0 - R.dEdtau_Ric(rr_, kk, Qh, GG))/(R.Bf(rr_, Qh, GG)*fR0), 1e-12)

# ---- 6. Limite plano (M = Q_metrica = gamma = 0): Lienard exacto -------------------------
# en espacio plano con Coulomb atractivo: J^2 = -k u^t r y dE/dt_LL = -(2/3) eps a.a con a.a = k^2 (u^t)^2/r^4
for rr_, kk in ((3., -0.4), (10., -2.), (1.5, -0.9)):
    # orbita circular plana: (u^t)^2 - 1 = J^2/r^2 = -k u^t / r
    U = (-kk/rr_ + np.sqrt(kk**2/rr_**2 + 4))/2
    J0 = np.sqrt(-kk*U*rr_)
    dEdt_LL = 2/3*kk*J0**2/rr_**5*(1 - kk*U/rr_)/U
    lienard = -2/3*kk**2*U**2/rr_**4
    chk(f"Lienard plano r={rr_}, k={kk}  (v = {np.sqrt(1 - 1/U**2):.3f})", (dEdt_LL - lienard)/lienard, 1e-13)

# ---- 7. Campo debil: dE/dt_LL / dE/dt_dip -> k/(k - M) (ec. R.30) --------------------------
for kk in (-1.46, -0.3, 0.4, -5.):
    rr_ = 2e4
    rat = R.dEdt(rr_, kk, 0., 0., 1., "LL")/R.dEdt(rr_, kk, 0., 0., 1., "dip")
    chk(f"campo debil k={kk}: LL/dip = {rat:.6f} vs k/(k-1) = {kk/(kk - 1):.6f}", rat - kk/(kk - 1), 5e-4)

# ---- 8. ISCO: Schwarzschild neutro = 6, y con k -------------------------------------------
chk("ISCO(k=0, Q=0, gamma=0) = 6", R.isco(0., 0., 0.) - 6, 1e-9)
ri = R.isco(-1.46, 0., 0.)
chk(f"dE_c/dr(ISCO) = 0 con k=-1.46 (r_ISCO = {ri:.6f})", R.dEc_dr(ri, -1.46), 1e-6)

# ---- 9. Tiempo de inspiral: campo debil analitico (ecs. R.33-R.34) ------------------------
# dipolar: T = (r0^3 - r_i^3)/(4 eps (1-k));  LL: T = (r0^3 - r_i^3)/(4 eps (-k)) (M = 1)
# Para comprobar el integrador se usa el regimen r >> 1 con r_isco -> se integra solo [r1, r0]
def T_tramo(r1, r0, kk, modelo):
    s = np.linspace(r1, r0, 20001)
    f = [-R.dEc_dr(x, kk)/R.dEdt(x, kk, 0., 0., 1., modelo) for x in s]
    return np.trapezoid(f, s)


for modelo, fac in (("dip", lambda kk: 1 - kk), ("LL", lambda kk: -kk)):
    kk = -1.46; r1, r0 = 2000., 3000.
    Tn = T_tramo(r1, r0, kk, modelo); Ta = (r0**3 - r1**3)/(4*fac(kk))
    chk(f"T campo debil {modelo}: {Tn:.5e} vs {Ta:.5e}", (Tn - Ta)/Ta, 3e-3)

# ---- 10. Orbita integrada con LL vs adiabatico, y balance de energia --------------------
from inspiral import integrar, energia
kk, Qh, GG, epsn, r0 = -1.46, 0.3, 1e-3, 2e-3, 9.0
sol = integrar(r0, kk, Qh, GG, eps=epsn, tau_max=5.0e3, max_step=2.)
E, Jv = energia(sol.y, kk, Qh, GG)
# balance exacto: E(tau) - E0 = int dE/dtau, con dE/dtau = B f^t a lo largo de la orbita real
_, fL_, fLL_, _ = L.numerico()
Qc, qc = Qh, kk/Qh
dEd = np.array([R.Bf(sol.y[1, i], Qh, GG)*fLL_(sol.y[1, i], sol.y[3, i], sol.y[4, i], sol.y[5, i], 1., Qc, GG, qc, epsn)[0]
                for i in range(sol.y.shape[1])])
intg = np.concatenate([[0.], np.cumsum(0.5*(dEd[1:] + dEd[:-1])*np.diff(sol.t))])
chk("balance E(tau) - E0 = int (-f_t) dtau (integrador)", np.max(np.abs(E - E[0] - intg))/abs(E[-1] - E[0]), 2e-3)
# normalizacion u.u = -1 se conserva (f ortogonal a u)
uu = -R.Bf(sol.y[1], Qh, GG)*sol.y[3]**2 + sol.y[4]**2/R.Bf(sol.y[1], Qh, GG) + sol.y[1]**2*sol.y[5]**2
chk("u.u = -1 a lo largo del inspiral", np.max(np.abs(uu + 1)), 1e-8)
# secular: radio medio en el ultimo tramo vs ODE adiabatica dr/dt
from scipy.integrate import solve_ivp
tfin = sol.y[0, -1]
ad = solve_ivp(lambda tt, y: [R.drdt(y[0], kk, Qh, GG, epsn, "LL")], (0, tfin), [r0], rtol=1e-10)
r_ad = ad.y[0, -1]
sel = sol.y[0] > tfin - 2*np.pi/R.circular(r_ad, kk, Qh, GG)[4]
r_num = np.mean(sol.y[1, sel])
chk(f"inspiral integrado vs adiabatico: r = {r_num:.5f} vs {r_ad:.5f} (dr = {r0 - r_ad:.4f})",
    (r_num - r_ad)/(r0 - r_ad), 2e-2)

# tiempo hasta la ISCO: orbita completa (hasta cruzar r_isco - 0.5) vs T adiabatico (ec. R.32)
T_ad, ri = R.t_inspiral(r0, kk, Qh, GG, epsn, "LL")
sol2 = integrar(r0, kk, Qh, GG, eps=epsn, tau_max=1e5, r_stop=ri - 0.5, max_step=2.)
chk(f"tiempo de inspiral integrado {sol2.y[0, -1]:.1f} vs adiabatico {T_ad:.1f} (+ caida)",
    (sol2.y[0, -1] - T_ad)/T_ad, 5e-2)

print("\nTOTAL FALLAS:", fallas)
