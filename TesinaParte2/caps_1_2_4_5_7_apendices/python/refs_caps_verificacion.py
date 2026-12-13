# -*- coding: utf-8 -*-
"""Verificacion numerica de los bloques de refs_caps_1_2_4_5_7_apendices.tex.

  V1  Cap. 2: termino de Rindler 2ar <-> -gamma r (a = -gamma/2) y deflexion 4M/b + gamma b.
  V2  Cap. 5: cono desarrollado (Lynden-Bell y Nouri-Zonoz) con los parametros de la Fig. 4.2.
  V3  Cap. 7: ergoesfera generalizada (estados de energia negativa con qQe < 0).
  V4  Cap. 7: fuerzas de marea en caida radial (neutra y cargada).

Uso (desde la raiz del repositorio):
    python TesinaParte2/caps_1_2_4_5_7_apendices/python/refs_caps_verificacion.py
Escribe refs_caps_resultados.json en esta misma carpeta.
"""
import json
import pathlib
import sys

import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from refs_caps_comun import (B, d2B, dB, DEF, FIG42, horizontes, orbita_circular, P5, R,
                             periodo_radial_mino, turning_points, Vmas)

RES = {}
FALLAS = []


def chequeo(nombre, ok, detalle=""):
    print(("  [ok]  " if ok else "  [FALLA] ") + nombre + ("  " + detalle if detalle else ""))
    if not ok:
        FALLAS.append(nombre)


# ---------------------------------------------------------------------------
print("V1. Rindler <-> quintaesencia w = -2/3")
M_, g_, r0_ = sp.symbols("M gamma r_0", positive=True)
a_ = sp.Symbol("a", real=True)
# Carloni, Grumiller y Preis (2011), ec. (2) y (13): K^2 = 1 - 2M/r + 2 a r ; dphi = 4M/r0 (1 - a r0^2/2M)
B_grum = 1 - 2 * M_ / r0_ + 2 * a_ * r0_
B_tes = 1 - 2 * M_ / r0_ - g_ * r0_
sol_a = sp.solve(sp.Eq(B_grum, B_tes), a_)[0]
chequeo("a = -gamma/2 (c = 1)", sp.simplify(sol_a + g_ / 2) == 0, str(sol_a))
defl_grum = (4 * M_ / r0_ * (1 - a_ * r0_**2 / (2 * M_))).subs(a_, sol_a)
chequeo("4M/r0 (1 - a r0^2/2M) = 4M/r0 + gamma r0", sp.simplify(defl_grum - (4 * M_ / r0_ + g_ * r0_)) == 0)
# Unidades fisicas: a = -gamma c^2 / 2. Cota |a| < 3 nm/s^2 (radar) => |gamma| < 2|a|/c^2
c_SI = 299792458.0
RES["gamma_cota_radar_m-1"] = 2 * 3e-9 / c_SI**2
print("     |a| < 3 nm/s^2  =>  |gamma| <", "%.2e m^-1" % RES["gamma_cota_radar_m-1"], "(la cota fina la hace el cap. 8)")


def deflexion_foton(M, gam, b):
    """delta phi = 2 int_0^{uD} du / sqrt(1/b^2 - u^2 + 2Mu^3 + gamma u) - pi  (Q = 0)."""
    F = lambda u: 1 / b**2 - u**2 + 2 * M * u**3 + gam * u
    uD = brentq(F, 1e-12, 3 / b)                       # primera raiz positiva
    # u = uD (1 - s^2): elimina la singularidad de raiz cuadrada
    f = lambda s: 2 * uD * s / np.sqrt(F(uD * (1 - s**2)))
    val, _ = quad(f, 0, 1, epsabs=1e-14, epsrel=1e-13, limit=200)
    return 2 * val - np.pi


for M, gam, b in [(1.0, 1e-6, 1e3), (1.0, 1e-8, 1e4), (1.0, 0.0, 1e4)]:
    ex = deflexion_foton(M, gam, b)
    lin = 4 * M / b + gam * b
    # segundo orden conocido (Schwarzschild): 15 pi M^2 / 4 b^2
    chequeo("deflexion M=%g gamma=%g b=%g" % (M, gam, b),
            abs(ex - lin) < 5 * (15 * np.pi / 4 * M**2 / b**2 + (gam * b)**2 + 4 * M * gam),
            "exacta=%.6e  4M/b+gamma b=%.6e" % (ex, lin))
RES["deflexion_b1e3"] = [deflexion_foton(1.0, 1e-6, 1e3), 4e-3 + 1e-3]

# ---------------------------------------------------------------------------
print("V2. Cono desarrollado, parametros de la Fig. 4.2")
p = dict(FIG42)
q, Qm, K, E = p["q"], p["Qm"], p["K"], p["E"]
Jcal = np.hypot(K, q * Qm)
cth = -q * Qm / Jcal
sth = K / Jcal
thc = np.degrees(np.arccos(cth))
chequeo("theta_c = 69.0 grados", abs(thc - 69.0) < 0.05, "%.4f" % thc)
RES["thetac_deg"], RES["sin_thetac"], RES["Jcal"] = thc, sth, Jcal

# Orbita circular estable para K = 10 (la de la sec. 8.2.1)
rh = horizontes(p["M"], p["Q"], p["gam"])
circ = orbita_circular(p, K, rh[1] * 1.01, rh[2] * 0.9)
r0, E0, _ = [c for c in circ if c[2]][0]          # minimo de V+ (c[2] = True)
chequeo("r0 = 23.687 (orbita circular estable)", abs(r0 - 23.687) < 1e-3, "r0=%.5f E0=%.6f" % (r0, E0))
# Epiciclica: Delta psi = 2 pi (Jcal / (r0^2 sqrt(-R''/2)) - 1)
rs_, Es_ = sp.symbols("r E")
R_s = (Es_ - q * p["Qe"] / rs_)**2 - (1 - 2 * p["M"] / rs_ + p["Q"]**2 / rs_**2 - p["gam"] * rs_) * (p["m"]**2 + K**2 / rs_**2)
sol0 = sp.nsolve([R_s, sp.diff(R_s, rs_)], [rs_, Es_], [r0, E0], prec=30)   # refina r0, E0
r0, E0 = float(sol0[0]), float(sol0[1])
Rpp = float(sp.diff(R_s, rs_, 2).subs({rs_: sol0[0], Es_: sol0[1]}))
w_lam = r0**2 * np.sqrt(-Rpp / 2)
dpsi_epi = 2 * np.pi * (Jcal / w_lam - 1)
dpsit_epi = 2 * np.pi * (K / w_lam - 1)
chequeo("Delta psi epiciclico = 2.84137 (ec. 8.8)", abs(dpsi_epi - 2.84137) < 2e-5, "%.6f" % dpsi_epi)
RES["r0"], RES["E0"], RES["dpsi_epi"], RES["dpsitilde_epi"] = r0, E0, dpsi_epi, dpsit_epi

# Orbita ligada E = 0.9056
tps = turning_points(p, E, K, 15.0, 40.0)
rp, ra = tps[0], tps[1]
chequeo("rp = 20.21, ra = 28.59", abs(rp - 20.21) < 0.01 and abs(ra - 28.59) < 0.01, "rp=%.4f ra=%.4f" % (rp, ra))
Lr = periodo_radial_mino(p, E, K, rp, ra)
dpsi = Jcal * Lr - 2 * np.pi          # avance del azimut alrededor de Jcal, por periodo radial
dpsit = K * Lr - 2 * np.pi            # avance en el plano desarrollado (psi~ = psi sin theta_c)
gap = 2 * np.pi * (1 - sth)
chequeo("(Delta psi + 2pi) sin theta_c = Delta psi~ + 2pi", abs((dpsi + 2 * np.pi) * sth - (dpsit + 2 * np.pi)) < 1e-12)
RES.update(rp=rp, ra=ra, Lambda_r=Lr, dpsi=dpsi, dpsitilde=dpsit, brecha=gap,
           brecha_deg=np.degrees(gap), dpsi_geom=2 * np.pi * (1 / sth - 1))
print("     Lambda_r=%.6f  Delta psi=%.5f  Delta psi~=%.5f  brecha=%.5f rad (%.2f grados)"
      % (Lr, dpsi, dpsit, gap, np.degrees(gap)))
print("     una elipse cerrada en el plano (Delta psi~=0) daria Delta psi = 2pi(1/sin theta_c - 1) = %.5f"
      % RES["dpsi_geom"])

# Chequeo independiente: ecuaciones angulares de Euler-Lagrange en tiempo de Mino en un marco
# inclinado (J != Jcal):  theta'' = sin cos phi'^2 + qQm sin phi',  phi' = (J + qQm cos)/sin^2.
J = 6.0
def rhs(lam, y):
    th, ph, thp = y
    php = (J + q * Qm * np.cos(th)) / np.sin(th)**2
    return [thp, php, np.sin(th) * np.cos(th) * php**2 + q * Qm * np.sin(th) * php]
th0 = 1.2
Theta0 = K**2 - (J + q * Qm * np.cos(th0))**2 / np.sin(th0)**2
sol = solve_ivp(rhs, [0, 3.0], [th0, 0.3, np.sqrt(Theta0)], rtol=1e-12, atol=1e-13, dense_output=True)
lam = np.linspace(0, 3.0, 2001)
th, ph, thp = sol.sol(lam)
php = (J + q * Qm * np.cos(th)) / np.sin(th)**2
rhat = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
dr = (np.array([np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)]) * thp
      + np.array([-np.sin(ph), np.cos(ph), 0 * ph]) * np.sin(th) * php)
L = np.cross(rhat.T, dr.T).T                     # L = rhat x drhat/dlambda  (ec. 5.19)
Jv = L - q * Qm * rhat
chequeo("vector de Poincare constante", np.max(np.ptp(Jv, axis=1)) < 1e-9, "dispersion %.1e" % np.max(np.ptp(Jv, axis=1)))
chequeo("|Jcal| = sqrt(K^2+q^2Qm^2), Jz = J", abs(np.linalg.norm(Jv[:, 0]) - Jcal) < 1e-9 and abs(Jv[2, 0] - J) < 1e-9)
chequeo("rhat . Jcal = -qQm (cono)", np.max(np.abs(rhat.T @ Jv[:, 0] + q * Qm * 0 - (-q * Qm))) < 1e-9)
# Azimut alrededor de Jcal
e3 = Jv[:, 0] / Jcal
e1 = np.cross(e3, [0, 0, 1.0]); e1 /= np.linalg.norm(e1); e2 = np.cross(e3, e1)
psi = np.unwrap(np.arctan2(rhat.T @ e2, rhat.T @ e1))
tasa = np.polyfit(lam, psi, 1)[0]
chequeo("d psi/d lambda = Jcal", abs(tasa - Jcal) < 1e-8, "%.10f vs %.10f" % (tasa, Jcal))
chequeo("d psi~/d lambda = K (psi~ = psi sin theta_c)", abs(tasa * sth - K) < 1e-8)

# ---------------------------------------------------------------------------
print("V3. Ergoesfera generalizada (K = 0, parametros por defecto, q < 0)")
pd = dict(DEF)
rm, rpl, rpp = horizontes(pd["M"], pd["Q"], pd["gam"])
RES["horizontes_def"] = [rm, rpl, rpp]


def r_ergo(qv, Kv=0.0, p=pd):
    """Borde exterior de {V+ < 0}: B (m^2 r^2 + K^2) = q^2 Qe^2."""
    f = lambda r: B(r, p["M"], p["Q"], p["gam"]) * (p["m"]**2 * r**2 + Kv**2) - (qv * p["Qe"])**2
    rs = np.linspace(rpl * (1 + 1e-9), rpp * (1 - 1e-9), 4000)
    v = f(rs)
    i = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]
    return brentq(f, rs[i[0]], rs[i[0] + 1], xtol=1e-13) if len(i) else np.nan


ergo = {}
for qv in [-0.5, -1.0, -2.0, -4.0]:
    pq = dict(pd, q=qv)
    re = r_ergo(qv)
    ok = Vmas(re * 0.999, pq) < 0 < Vmas(re * 1.001, pq) if np.isfinite(re) else True
    ergo[qv] = re
    chequeo("q=%g: V+(r+)=qQe/r+=%.4f y V+ cambia de signo en r_e=%.4f" % (qv, qv * pd["Qe"] / rpl, re), ok)
RES["r_ergo_K0"] = {str(k): v for k, v in ergo.items()}
# Valor maximo de r^2 B en (r+, r++): si q^2 Qe^2 lo supera, toda la region estatica es ergorregion
rs = np.linspace(rpl, rpp, 200001)
w = rs**2 * B(rs, pd["M"], pd["Q"], pd["gam"])
RES["max_r2B"], RES["r_max_r2B"] = float(w.max()), float(rs[w.argmax()])
RES["q_toda_region"] = float(np.sqrt(w.max()) / pd["Qe"])
print("     max r^2 B = %.4f en r = %.4f  =>  para |q| > %.3f toda la region r+<r<r++ admite E<0"
      % (w.max(), rs[w.argmax()], RES["q_toda_region"]))
# K > 0 reduce la region: r_e(q=-1, K=4)
RES["r_ergo_q-1_K4"] = r_ergo(-1.0, 4.0)
chequeo("K = 4 achica la ergorregion (q=-1)", RES["r_ergo_q-1_K4"] < ergo[-1.0], "%.4f < %.4f" % (RES["r_ergo_q-1_K4"], ergo[-1.0]))

# ---------------------------------------------------------------------------
print("V4. Fuerzas de marea")
t, r, th_, ph_ = sp.symbols("t r theta phi")
Ms, Qs, gs = sp.symbols("M Q gamma", positive=True)
f = 1 - 2 * Ms / r + Qs**2 / r**2 - gs * r
x = [t, r, th_, ph_]
g = sp.diag(-f, 1 / f, r**2, r**2 * sp.sin(th_)**2)
gi = g.inv()
Gam = [[[sp.simplify(sum(gi[a, d] * (sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d]))
                         for d in range(4)) / 2) for c in range(4)] for b in range(4)] for a in range(4)]


def Riem(a, b, c, d):    # R^a_{bcd}
    e = sp.diff(Gam[a][b][d], x[c]) - sp.diff(Gam[a][b][c], x[d])
    e += sum(Gam[a][c][k] * Gam[k][b][d] - Gam[a][d][k] * Gam[k][b][c] for k in range(4))
    return sp.simplify(e)


# Componentes de marea en el marco estatico ortonormal: E_rr = R^r_{t r t} / (-g_tt) y E_thth = R^th_{t th t}/(-g_tt)
Err = sp.simplify(Riem(1, 0, 1, 0) / f)
Ethth = sp.simplify(Riem(2, 0, 2, 0) / f)
chequeo("E_rr = B''/2  (aceleracion de marea radial -B''/2)", sp.simplify(Err - sp.diff(f, r, 2) / 2) == 0)
chequeo("E_thth = B'/(2r) (transversal -B'/2r)", sp.simplify(Ethth - sp.diff(f, r) / (2 * r)) == 0)
Ar = sp.expand(-sp.diff(f, r, 2) / 2)
At = sp.expand(-sp.diff(f, r) / (2 * r))
chequeo("-B''/2 no depende de gamma (w = -2/3)", sp.diff(Ar, gs) == 0, str(Ar))
# Uniyal et al. (2014), ecs. (4.4a)-(4.4c) con eps = w = -2/3, alpha = gamma, Q = 0
eps = sp.Rational(-2, 3)
uni_r = gs * (2 + 9 * eps + 9 * eps**2) / (2 * r**(3 * eps + 3)) + 2 * Ms / r**3
uni_t = -(gs * (1 + 3 * eps) / (2 * r**(3 * eps + 3)) + Ms / r**3)
chequeo("coincide con Uniyal et al. (Q=0)", sp.simplify(Ar.subs(Qs, 0) - uni_r) == 0 and sp.simplify(At.subs(Qs, 0) - uni_t) == 0)
rr0 = 3 * DEF["Q"]**2 / (2 * DEF["M"])
raices_t = np.roots([DEF["gam"], 0, -2 * DEF["M"], 2 * DEF["Q"]**2])
raices_t = np.sort(raices_t[(np.abs(raices_t.imag) < 1e-12) & (raices_t.real > 0)].real)
RES["marea_r_cero"], RES["marea_t_ceros"] = rr0, raices_t.tolist()
print("     radial: cambia de signo en r = 3Q^2/2M = %.4f (r- = %.4f < r < r+ = %.4f)" % (rr0, rm, rpl))
print("     transversal: gamma r^3 - 2 M r + 2 Q^2 = 0 en r =", np.round(raices_t, 5))
# Caso Q = 0 (Schwarzschild-quintaesencia): transversal cambia de signo en r = sqrt(2M/gamma)
RES["marea_t_cero_Q0"] = np.sqrt(2 * DEF["M"] / DEF["gam"])

# Particula cargada en caida radial: familia de Killing (traslaciones en t y rotaciones).
#   A_r = (1/2) d^2/dr^2 [(E - qQe/r)^2 - B],   A_perp = rddot / r
Es, qs, Qes = sp.symbols("E q Q_e")
Wr = ((Es - qs * Qes / r)**2 - f) / 2           # rdot^2 / 2 (m = 1, K = 0)
rdd = sp.diff(Wr, r)                             # rddot
Ar_c = sp.expand(sp.diff(rdd, r))
At_c = sp.expand(rdd / r)
chequeo("A_r cargada = -B''/2 - 2EqQe/r^3 + 3q^2Qe^2/r^4",
        sp.simplify(Ar_c - (Ar - 2 * Es * qs * Qes / r**3 + 3 * qs**2 * Qes**2 / r**4)) == 0)
chequeo("A_perp cargada = -B'/2r + (E - qQe/r) qQe/r^3",
        sp.simplify(At_c - (At + (Es - qs * Qes / r) * qs * Qes / r**3)) == 0)
# Chequeo numerico: eta = |rdot| obedece d^2 eta/dtau^2 = A_r eta a lo largo de una caida real
Ev, qv = 0.95, -0.5
fr = sp.lambdify(r, rdd.subs({Ms: 1, Qs: 0.8, gs: 0.05, Es: Ev, qs: qv, Qes: 0.48}))
fA = sp.lambdify(r, Ar_c.subs({Ms: 1, Qs: 0.8, gs: 0.05, Es: Ev, qs: qv, Qes: 0.48}))
sol = solve_ivp(lambda tau, y: [y[1], fr(y[0])], [0, 6], [12.0, -np.sqrt(2 * float(Wr.subs(
    {Ms: 1, Qs: 0.8, gs: 0.05, Es: Ev, qs: qv, Qes: 0.48, r: 12.0})))], rtol=1e-12, atol=1e-12, dense_output=True)
tau = np.linspace(0.5, 5.5, 11)
hh = 1e-3
eta = lambda tt: np.abs(sol.sol(tt)[1])
d2 = (eta(tau + hh) - 2 * eta(tau) + eta(tau - hh)) / hh**2
chequeo("d^2|rdot|/dtau^2 = A_r |rdot| (caida cargada)", np.max(np.abs(d2 - fA(sol.sol(tau)[0]) * eta(tau))) < 1e-5)

# ---------------------------------------------------------------------------
salida = pathlib.Path(__file__).with_name("refs_caps_resultados.json")
salida.write_text(json.dumps(RES, indent=1, default=float), encoding="utf-8")
print("\nResultados en", salida.name, "| fallas:", len(FALLAS), FALLAS)
sys.exit(1 if FALLAS else 0)
