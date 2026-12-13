#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Capitulo 9: verificacion INDEPENDIENTE de cada numero escrito en cap9_qpos.tex.

No usa nada de cap9_qpos.py ni de qpos_modelo.py. Los caminos son otros:
  * orbitas circulares: se resuelve R = R' = 0 en (E, J) con mpmath.findroot (30 cifras),
    partiendo del potencial efectivo, en vez de la cuadratica en w;
  * R'' por diferencias finitas de alta precision (no la ec. 8.5);
  * ISCO/OSCO: extremos de J^2(r) sobre la secuencia circular (dJ/dr = 0), no ceros de R'';
  * constantes fisicas: astropy (CODATA 2018 / IAU 2015);
  * MCMC: se leen resultados/resumen_qpos.json y cadenas_qpos.npz (solo lectura).
Cada valor se compara con el que aparece en el .tex (a la cifra escrita).
Uso (desde la raiz):  python TesinaParte2/cap09_qpos/python/cap9_verificacion_independiente.py
"""
import json
import os

import mpmath as mp
import numpy as np
from astropy import constants as C
from astropy import units as u

mp.mp.dps = 30
AQUI = os.path.dirname(os.path.abspath(__file__))
QPO = os.path.normpath(os.path.join(AQUI, "..", "..", "..", "Parte observacional (QPOs)"))
FALLAS = []


def compara(nombre, calculado, escrito, tol):
    ok = abs(float(calculado) - float(escrito)) <= tol
    print(f"  [{'OK' if ok else 'FALLA'}] {nombre}: calculado {float(calculado):.6g}  |  en el .tex {escrito}")
    if not ok:
        FALLAS.append(nombre)


# ---------------------------------------------------------------- geometria (M = 1)
def Bf(r, Q, g):
    return 1 - 2/r + Q**2/r**2 - g*r


def Rf(r, E, J, Q, k, g):          # k = qQ
    return (E - k/r)**2 - Bf(r, Q, g)*(1 + J**2/r**2)


def circ(r0, Q, k, g, guess=None):
    """(E, J) con R = R' = 0 en r0, por Newton en 2D."""
    r0 = mp.mpf(r0)
    if guess is None:
        V = lambda r, J: k/r + mp.sqrt(Bf(r, Q, g)*(1 + J**2/r**2))
        Jg = mp.sqrt(r0**3*mp.diff(lambda r: Bf(r, Q, g), r0)/(2*Bf(r0, Q, g) - r0*mp.diff(lambda r: Bf(r, Q, g), r0)))
        guess = (V(r0, Jg), Jg)
    f = lambda E, J: [Rf(r0, E, J, Q, k, g), mp.diff(lambda r: Rf(r, E, J, Q, k, g), r0)]
    E, J = mp.findroot(f, guess)
    return E, abs(J)


def omegas(r0, Q, k, g):
    E, J = circ(r0, Q, k, g)
    r0 = mp.mpf(r0)
    X = E - k/r0
    R2 = mp.diff(lambda r: Rf(r, E, J, Q, k, g), r0, 2)
    Op = J*Bf(r0, Q, g)/(r0**2*X)
    Or = Bf(r0, Q, g)/X*mp.sqrt(-R2/2) if (mp.im(R2) == 0 and mp.re(R2) < 0) else mp.mpf(0)
    return Op, Or, R2, E, J


def J2circ(r, Q, g):               # q = 0: J^2 = r^3 B'/(2B - r B')
    dB = mp.diff(lambda x: Bf(x, Q, g), r)
    return r**3*dB/(2*Bf(r, Q, g) - r*dB)


print("== (1) Ventana ISCO-OSCO del cap. 8 (M=1, Q=0.3, gamma=1e-3, q=0): extremos de J^2(r)")
Q8, g8 = mp.mpf("0.3"), mp.mpf("0.001")
dJ2 = lambda r: mp.diff(lambda x: J2circ(x, Q8, g8), r)
rI = mp.findroot(dJ2, 6)
rO = mp.findroot(dJ2, 24)
compara("r_ISCO", rI, "5.973", 5e-4); compara("J_ISCO", mp.sqrt(J2circ(rI, Q8, g8)), "3.400", 5e-4)
compara("r_OSCO", rO, "24.674", 5e-4); compara("J_OSCO", mp.sqrt(J2circ(rO, Q8, g8)), "4.439", 5e-4)
coc = lambda r, Q=Q8, k=0, g=g8: (lambda o: o[1]/o[0])(omegas(r, Q, k, g))
r_in = mp.findroot(lambda r: coc(r) - mp.mpf(1)/3, 6.8)
r_out = mp.findroot(lambda r: coc(r) - mp.mpf(1)/3, 23.2)
compara("r_3:2 interior", r_in, "6.808", 5e-4); compara("r_3:2 exterior", r_out, "23.194", 5e-4)
rmax = mp.findroot(lambda r: mp.diff(coc, r), 14)
compara("r del maximo de Om_r/Om_phi", rmax, "13.98", 5e-3); compara("maximo", coc(rmax), "0.640", 5e-4)
NU0 = (C.c**3/(2*np.pi*C.G*C.M_sun)).to(u.Hz).value
compara("c^3/(2 pi G Msun) [Hz]", NU0, "32312.5", 0.05)
for rr, nU, nL in ((r_in, "330.7", "220.4"), (r_out, "45.7", "30.5")):
    Op, Or, *_ = omegas(rr, Q8, 0, g8)
    compara(f"nu_U(r0={float(rr):.3f}, M=5.4)", NU0*Op/5.4, nU, 0.05)
    compara(f"nu_L(r0={float(rr):.3f}, M=5.4)", NU0*(Op - Or)/5.4, nL, 0.05)

print("== (2) Formulas de la seccion 9.2 contra la solucion de Newton")
for (r0, Q, k, g) in ((7.3, 0.4, -0.5, 2e-3), (11.0, 0.2, 0.7, 5e-4)):
    E, J = circ(r0, Q, k, g)
    B = Bf(mp.mpf(r0), Q, g); dB = mp.diff(lambda x: Bf(x, Q, g), r0)
    a, be, c = dB - 2*B/r0, -2*k*mp.sqrt(B)/r0**2, 2*B/r0
    w0 = (-be - mp.sqrt(be**2 - 4*a*c))/(2*a)
    compara(f"E0 cerrada (r0={r0})", mp.sqrt(B)*w0 + k/r0 - E, "0", 1e-12)
    compara(f"J0^2 cerrada (r0={r0})", r0**2*(w0**2 - 1) - J**2, "0", 1e-12)
    compara(f"a explicita (r0={r0})", a + (2*r0**2 - 6*r0 + 4*Q**2 - g*r0**3)/r0**3, "0", 1e-12)
    R2a = (2*(2 - 2*E*k + g*J**2)/r0**3 + 6*(k**2 - J**2 - Q**2)/r0**4 + 24*J**2/r0**5 - 20*Q**2*J**2/r0**6)
    compara(f"R'' ec. 8.5 vs diferencias (r0={r0})", R2a - mp.diff(lambda r: Rf(r, E, J, Q, k, g), r0, 2), "0", 1e-15)
for r0 in (8.0, 15.0):
    Op, *_ = omegas(r0, Q8, 0, g8)
    compara(f"Om_phi^2 = B'/(2r) (r0={r0})", Op**2 - mp.diff(lambda x: Bf(x, Q8, g8), r0)/(2*r0), "0", 1e-20)

print("== (3) Tabla 9.1: OSCO y radio 3:2 exterior frente a las formulas de campo debil")
tab = {1e-3: ("24.674", "25.820", "0.9556", "23.194", "24.807", "0.9350"),
       1e-4: ("80.696", "81.650", "0.9883", "77.158", "78.446", "0.9836"),
       1e-5: ("257.29", "258.20", "0.9965", "246.85", "248.07", "0.9951"),
       1e-6: ("815.60", "816.50", "0.9989", "783.27", "784.46", "0.9985")}
for G, fila in tab.items():
    g = mp.mpf(G)
    ro = mp.findroot(lambda r: mp.diff(lambda x: J2circ(x, Q8, g), r), mp.sqrt(2/(3*g)))
    rx = mp.findroot(lambda r: coc(r, Q8, 0, g) - mp.mpf(1)/3, 0.95*mp.sqrt(8/(13*g)))
    a1, a2 = mp.sqrt(2/(3*g)), mp.sqrt(8/(13*g))
    for nom, val, esc in (("r_OSCO", ro, fila[0]), ("sqrt(2M/3g)", a1, fila[1]), ("cociente", ro/a1, fila[2]),
                          ("r_3:2 ext", rx, fila[3]), ("sqrt(8M/13g)", a2, fila[4]), ("cociente", rx/a2, fila[5])):
        dec = len(esc.split(".")[1])
        compara(f"g={G:.0e} {nom}", val, esc, 0.51*10**-dec)

print("== (4) Schwarzschild: radio 3:2, nu_U M y masas RP")
rs = mp.findroot(lambda r: coc(r, 0, 0, 0) - mp.mpf(1)/3, 6.7)
compara("r_3:2 Schwarzschild", rs, "6.75", 1e-12)
nuM = NU0*omegas(rs, 0, 0, 0)[0]
compara("nu_U M [Hz Msun]", nuM, "1842.5", 0.05)
for nu, esc in ((441, "4.18"), (276, "6.68"), (168, "10.97")):
    compara(f"M_RP(nu_U={nu})", nuM/nu, esc, 0.005)

print("== (5) Tabla 9.3 (MCMC) contra resumen_qpos.json")
res = json.load(open(os.path.join(QPO, "resultados", "resumen_qpos.json"), encoding="utf-8"))
chk = [("GRO J1655-40", "S", "chi2", "15.00"), ("GRO J1655-40", "S", "M", "4.26", "0.05", "0.05"),
       ("GRO J1655-40", "S", "x", "6.68", "0.05", "0.04"), ("GRO J1655-40", "RN", "M", "5.32", "0.30", "0.30"),
       ("GRO J1655-40", "RN", "Q", "0.80", "0.07", "0.09"), ("GRO J1655-40", "qQ", "k", "-1.46", "0.48", "0.37"),
       ("XTE J1550-564", "S", "chi2", "14.91"), ("XTE J1550-564", "S", "M", "6.88", "0.17", "0.18"),
       ("XTE J1550-564", "S", "x", "6.65", "0.09", "0.08"), ("XTE J1550-564", "RN", "M", "8.92", "0.58", "0.61"),
       ("XTE J1550-564", "RN", "Q", "0.87", "0.07", "0.10"), ("XTE J1550-564", "qQ", "chi2", "0.82"),
       ("XTE J1550-564", "qQ", "k", "-1.53", "0.48", "0.33"),
       ("GRS 1915+105", "S", "chi2", "0.53"), ("GRS 1915+105", "S", "M", "11.10", "0.47", "0.48"),
       ("GRS 1915+105", "S", "x", "6.71", "0.16", "0.14"), ("GRS 1915+105", "RN", "Q", "0.49", "0.28", "0.32"),
       ("GRS 1915+105", "qQ", "k", "-0.93", "0.71", "0.73")]
for c in chk:
    d = res[c[0]][c[1]]
    if c[2] == "chi2":
        compara(f"{c[0]} {c[1]} chi2_min", d["chi2_min"], c[3], 0.005)
        continue
    p = d[c[2]]
    compara(f"{c[0]} {c[1]} {c[2]} mediana", p["mediana"], c[3], 0.005)
    compara(f"{c[0]} {c[1]} {c[2]} +", p["mas"], c[4], 0.0051)
    compara(f"{c[0]} {c[1]} {c[2]} -", p["menos"], c[5], 0.0051)
for s, esc in (("GRO J1655-40", "8.5e-4"), ("XTE J1550-564", "1.1e-3"), ("GRS 1915+105", "3.1e-3")):
    compara(f"{s} K gamma M (p95)", res[s]["K"]["G"]["p95"], esc, 0.05*float(esc))
    compara(f"{s} K chi2 = S chi2 (a 2 decimales)", res[s]["K"]["chi2_min"] - res[s]["S"]["chi2_min"], "0", 0.005)
for s, esc in (("GRO J1655-40", "0.63"), ("XTE J1550-564", "0.69")):
    compara(f"{s} RN Q/M (p5, cota 95%)", res[s]["RN"]["Q"]["p5"], esc, 0.005)
for s, esc in (("GRO J1655-40", "-0.70"), ("XTE J1550-564", "-0.75")):
    compara(f"{s} qQ k (p95, cota 95%)", res[s]["qQ"]["k"]["p95"], esc, 0.005)
for s, esc in (("GRO J1655-40", "0.96"), ("XTE J1550-564", "0.98"), ("GRS 1915+105", "0.95")):
    compara(f"{s} P(qQ<0) completo", res[s]["Full"]["P(k<0)"], esc, 0.005)
    compara(f"{s} completo chi2_min ~ 0", res[s]["Full"]["chi2_min"], "0", 1e-6)
for s in res:
    compara(f"{s} completo gamma M p95 en (6-9)e-3", 6e-3 <= res[s]["Full"]["G"]["p95"] <= 9e-3, "1", 0)
mn = min(res[s][m]["pasos_sobre_tau"] for s in res for m in res[s])
compara("min(pasos/tau) > 50", mn > 50, "1", 0)
from scipy.stats import chi2 as chi2d, norm
p = chi2d.sf(15.0, 1)
compara("p(chi2=15, 1 gl)", p, "1e-4", 0.2e-4); compara("sigmas", norm.isf(p/2), "3.9", 0.05)
# rangos del prior y walkers: se leen del codigo del MCMC
src = open(os.path.join(QPO, "python", "qpos_mcmc.py"), encoding="utf-8").read()
print("   qpos_mcmc.py, lineas con priors/walkers/pasos:")
for li in src.splitlines():
    if any(t in li for t in ("nw", "NW", "walk", "pasos", "PASOS", "LIM", "lim", "30000", "100000", "0.02")):
        print("     |", li.strip()[:110])

print("== (6) Campo del monopolo, Dirac, eficiencia, escalas de carga (astropy)")
G_, c_ = C.G.cgs.value, C.c.cgs.value
GMs = (C.G*C.M_sun).cgs.value
B0 = c_**4/(np.sqrt(G_)*GMs)
compara("B0 [G] /1e19", B0/1e19, "2.356", 5e-4)
Mg = res["GRO J1655-40"]["RN"]["M"]["mediana"]


def rH_num(Q):          # mayor raiz de r^2 - 2r + Q^2 por mpmath
    return max(mp.polyroots([1, -2, Q**2], extraprec=60), key=lambda z: mp.re(z)).real


def isco_num(Q):        # minimo de J^2(r) sobre la secuencia circular (gamma = 0)
    Q = mp.mpf(Q)
    rph = (3 + mp.sqrt(9 - 8*Q**2))/2
    return mp.findroot(lambda r: mp.diff(lambda x: J2circ(x, Q, 0), r), rph + 2.5)


filas = [(1e-4, "2.0000", "6.0000", "1.1e14", "1.2e13", "8.3e33"), (0.1, "1.9950", "5.9850", "1.1e17", "1.2e16", "8.3e36"),
         (0.5, "1.8660", "5.6066", "6.4e17", "7.0e16", "4.2e37"), (0.8037827, "1.5949", "4.8782", "1.4e18", "1.5e17", "6.7e37"),
         (0.9, "1.4359", "4.5137", "1.9e18", "2.0e17", "7.5e37")]
QmSun = np.sqrt(G_)*C.M_sun.cgs.value
gD = (C.hbar*C.c/(2*C.e.gauss)).cgs.value
for Qh, eh, ei, ebh, ebi, en in filas:
    rh, ri = rH_num(Qh), isco_num(Qh)
    compara(f"Qm={Qh} r+", rh, eh, 5e-5); compara(f"Qm={Qh} r_ISCO", ri, ei, 5e-5)
    for nom, val, esc in (("B(r+)", B0/Mg*Qh/rh**2, ebh), ("B(ISCO)", B0/Mg*Qh/ri**2, ebi), ("n Dirac", Qh*Mg*QmSun/gD, en)):
        compara(f"Qm={Qh} {nom}", float(val)/float(esc), "1", 0.051*1)
compara("extremo r_ISCO = 4", mp.findroot(lambda r: mp.diff(lambda x: J2circ(x, 1, 0), r), 4.3), "4", 1e-6)
compara("extremo B(r+) /1e18", B0/Mg/1e18, "4.4", 0.05); compara("extremo B(ISCO) /1e17", B0/Mg/16/1e17, "2.8", 0.05)
compara("B(r_3:2=5.51) Q=0.80 /1e17", B0/Mg*0.8037827/res["GRO J1655-40"]["RN"]["x"]["mediana"]**2/1e17, "1.2", 0.05)
compara("x_3:2 RN GRO", res["GRO J1655-40"]["RN"]["x"]["mediana"], "5.51", 0.005)
for Bm, esc in ((1e15, 2e4), (1e14, 2e5)):
    compara(f"M extremo con B(r+)={Bm:.0e} (/esc)", B0/Bm/esc, "1.18", 0.01)
compara("B(r+)*M con Qm/M=1e-4 /1e14", B0*1e-4/(1 + np.sqrt(1 - 1e-8))**2/1e14, "5.9", 0.05)
qp = (C.e.gauss/(C.m_p*np.sqrt(C.G))).cgs.value
qe = (C.e.gauss/(C.m_e*np.sqrt(C.G))).cgs.value
compara("q_p /1e18", qp/1e18, "1.11", 0.005); compara("q_e /1e21", qe/1e21, "2.04", 0.005)
compara("m_p sqrt(G)/e /1e-19", 1/qp/1e-19, "9", 0.05)
KI = mp.sqrt(J2circ(mp.mpf(6), 0, 0))
compara("K_ISCO Schw = 2 sqrt3", KI, "3.4641016", 1e-7)
compara("Qm/M disco /1e-18", 2*np.sqrt(3)/qp/1e-18, "3", 0.15)
compara("B(r+) disco [G]", B0/Mg*(2*np.sqrt(3)/qp)/4, "3", 0.5)
compara("q_p Qm/K con 0.80 /1e17", qp*0.8037827/float(mp.sqrt(J2circ(isco_num(0.8037827), mp.mpf("0.8037827"), 0)))/1e17, "3", 0.25)
Qext = (np.sqrt(4*np.pi*C.eps0*C.G)*C.M_sun).to(u.C).value
compara("Q_ext /1e20 C", Qext/1e20, "1.71", 0.005)
compara("Q(protones) [C] /1e3", 1.5/qp*Qext*Mg/1e3, "1.2", 0.05)
compara("Q(electrones) [C]", 1.5/qe*Qext*Mg, "0.7", 0.05)
print(f"   Q/M con |qQ/M|=1.5: protones {1.5/qp:.1e}, electrones {1.5/qe:.1e}  (texto: 1e-18 a 1e-21)")
for Qh, esc in ((0, "5.72"), (0.8037827, "6.89"), (0.8736, "7.22")):
    ri = isco_num(Qh) if Qh > 0 else mp.mpf(6)
    E = mp.sqrt(Bf(ri, Qh, 0)*(1 + J2circ(ri, Qh, 0)/ri**2))      # E = V(r_ISCO)
    compara(f"eta(Q/M={Qh}) [%]", 100*(1 - E), esc, 0.005)
    if Qh == 0.8037827:
        compara("r_ISCO(0.80)", ri, "4.878", 5e-4)
compara("eta extremo [%]", 100*(1 - mp.sqrt(mp.mpf(27)/32)), "8.14", 0.005)
Ee = mp.sqrt(Bf(4, 1, 0)*(1 + J2circ(mp.mpf(4), 1, 0)/16))
compara("E_ISCO extremo = sqrt(27/32)", Ee - mp.sqrt(mp.mpf(27)/32), "0", 1e-20)
ri = isco_num(0.6); E = mp.sqrt(Bf(ri, 0.6, 0)*(1 + J2circ(ri, 0.6, 0)/ri**2))
compara("E0 formula RN cerrada", (ri**2 - 2*ri + 0.36)/(ri*mp.sqrt(ri**2 - 3*ri + 0.72)) - E, "0", 1e-20)
for s, (lo, hi) in (("GRO J1655-40", (1.0, 2.0)), ("XTE J1550-564", (1.0, 2.0)), ("GRS 1915+105", (1.0, 2.0))):
    gfis = res[s]["K"]["G"]["p95"]/(res[s]["K"]["M"]["mediana"]*(GMs/c_**2)/100)
    print(f"   {s}: gamma < {gfis:.2e} m^-1")
    compara(f"{s} gamma fisico en (1-2)e-7", lo <= gfis/1e-7 <= hi + 0.05, "1", 0)
compara("r_OSCO >~ 27 M con gamma M = 8.5e-4 (exacta)",
        mp.findroot(lambda r: mp.diff(lambda x: J2circ(x, 0, mp.mpf(res['GRO J1655-40']['K']['G']['p95'])), r), 28), "27", 1.0)

print("== (7) Afirmaciones de la figura 9.3 (barridos de un parametro)")
def nuM32(Q, k, g):
    try:
        r = mp.findroot(lambda r: coc(r, Q, k, g) - mp.mpf(1)/3, 6.9)
        return NU0*omegas(r, Q, k, g)[0]
    except Exception:
        return None
for Qh in (0.80, 0.85, 0.90):
    print(f"   Q/M={Qh}: nu_U M = {float(nuM32(Qh, 0, 0)):.0f} Hz Msun   (GRO 441*5.4={441*5.4:.0f}, XTE 276*9.1={276*9.1:.0f})")
for k in (-1.0, -1.5, -2.0):
    print(f"   qQ/M={k}: nu_U M = {float(nuM32(0, k, 0)):.0f}")
compara("nu_U M (qQ/M=-1.5) /2312", nuM32(0, -1.5, 0)/2312, "1", 5e-4)
compara("nu_U M (qQ/M=-2) /2351", nuM32(0, -2.0, 0)/2351, "1", 5e-4)


# umbral de gamma: el maximo de Om_r/Om_phi en la ventana cae a 1/3 (q = Q = 0); barrido + biseccion
def maxcoc(g):
    best = 0.0
    for r in np.linspace(6.05, 14, 80):
        try:
            Op, Or, R2, *_ = omegas(r, 0, 0, g)
            if mp.im(R2) == 0 and R2 < 0:
                best = max(best, float(Or/Op))
        except Exception:
            pass
    return best


lo, hi = 3.0e-3, 4.0e-3
for _ in range(14):
    mid = (lo + hi)/2
    lo, hi = (mid, hi) if maxcoc(mid) > 1/3 else (lo, mid)
gth = (lo + hi)/2
compara("gamma M umbral sin orbita 3:2", gth*1e3, "3.61", 0.01)

print("\nFALLAS:", FALLAS if FALLAS else "ninguna")
