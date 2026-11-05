#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ajuste MCMC (emcee) del modelo de precesion relativista CON SPIN:

    nu_U = nu_phi,   nu_L = nu_phi - nu_r (periastro),   nu_C = nu_phi - nu_th (nodal, Lense-Thirring)

a los tres QPOs simultaneos de GRO J1655-40 (Motta et al. 2014, MNRAS 437, 2554):
nu_C = 17.3 +- 0.1 Hz, nu_L = 298 +- 4 Hz, nu_U = 441 +- 2 Hz; prior de masa dinamica 5.4 +- 0.3
(Beer & Podsiadlowski 2002; el mismo de Parte observacional (QPOs)/).

Modelos (parametros libres; el resto fijo en 0):
  Kerr    : M, x, a                      (Motta et al. 2014: M = 5.31, a = 0.290, r = 5.68 M)
  KN      : M, x, a, Q/M                 Kerr-Newman, particula neutra
  Kq      : M, x, a, qQ/M                particula cargada, Q^2/M^2 -> 0 en la metrica
  KK      : M, x, a, gamma M             Kerr + quintaesencia
  Full    : M, x, a, Q/M, qQ/M, gamma M  modelo completo (Qm = 0 o q Qm = 0)
y dos controles:
  Kerr_C28 : Kerr con nu_C = 28.3 +- 0.1 Hz (valor que figuraba en el encargo; no es el de Motta 2014)
  Kerr2_<fuente> : Kerr con solo los QPOs gemelos (nu_U, nu_L) + prior de masa, para las tres fuentes
                   de Parte observacional (QPOs)/: muestra que el spin elimina la tension de Schwarzschild.

Salida: ../resultados/cadenas_rot.npz, ../resultados/resumen_rot.json
"""
import json
import os
import sys
import numpy as np
import emcee
from scipy.optimize import minimize
from rot_modelo import frecuencias, kerr_frecuencias, NU0

AQUI = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(AQUI, "..", "resultados")
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, os.path.join(AQUI, "..", "..", "Parte observacional (QPOs)", "python"))
from qpos_modelo import FUENTES   # noqa: E402

GRO3 = dict(nuU=441., snuU=2., nuL=298., snuL=4., nuC=17.3, snuC=0.1, M=5.4, sMm=0.3, sMp=0.3)
MODELOS = {
    "Kerr": ["M", "x", "a"],
    "KN":   ["M", "x", "a", "Q"],
    "Kq":   ["M", "x", "a", "k"],
    "KK":   ["M", "x", "a", "G"],
    "Full": ["M", "x", "a", "Q", "k", "G"],
}
LIM = {"M": (1., 30.), "x": (1.5, 30.), "a": (-1., 1.), "Q": (0., 1.), "k": (-2., 2.), "G": (0., 0.02)}


def desempaca(th, nombres):
    p = dict(a=0., Q=0., k=0., G=0.)
    p.update(zip(nombres, th))
    return p


def logpost(th, nombres, d):
    p = desempaca(th, nombres)
    for n in nombres:
        if not LIM[n][0] <= p[n] <= LIM[n][1]:
            return -np.inf
    f = frecuencias(p["M"], p["x"], p["a"], p["Q"], p["k"], p["G"])
    if f is None:
        return -np.inf
    sM = d["sMp"] if p["M"] > d["M"] else d["sMm"]
    chi2 = ((f[0] - d["nuU"])/d["snuU"])**2 + ((f[1] - d["nuL"])/d["snuL"])**2 + ((p["M"] - d["M"])/sM)**2
    if "nuC" in d:
        chi2 += ((f[2] - d["nuC"])/d["snuC"])**2
    return -0.5*chi2


def inicio(nombres, d, rng, nw):
    """Punto inicial: Kerr de Motta (a = 0.29, x = 5.68) con la masa que da nu_U."""
    Op = kerr_frecuencias(5.68, 0.29)[0]
    base = dict(M=NU0*Op/d["nuU"], x=5.68, a=0.29, Q=0.1, k=0., G=1e-5)
    th0 = np.array([base[n] for n in nombres])
    fobj = lambda t: -logpost(t, nombres, d) if np.isfinite(logpost(t, nombres, d)) else 1e10
    res = minimize(fobj, th0, method="Nelder-Mead", options=dict(maxiter=40000, xatol=1e-9, fatol=1e-11))
    res = minimize(fobj, res.x, method="Nelder-Mead", options=dict(maxiter=40000, xatol=1e-10, fatol=1e-12))
    p0 = []
    while len(p0) < nw:
        t = res.x + 1e-4*rng.standard_normal(len(nombres))*np.maximum(abs(res.x), 1e-2)
        if np.isfinite(logpost(t, nombres, d)):
            p0.append(t)
    return np.array(p0), res


def corre(tarea, nw=48):
    etiqueta, nombres, d, semilla, nsteps, burn, thin = tarea
    np.random.seed(semilla)
    rng = np.random.default_rng(semilla)
    p0, res = inicio(nombres, d, rng, nw)
    s = emcee.EnsembleSampler(nw, len(nombres), logpost, args=(nombres, d),
                              moves=[(emcee.moves.DEMove(), 0.8), (emcee.moves.DESnookerMove(), 0.2)])
    s.run_mcmc(p0, nsteps, progress=False)
    ch = s.get_chain(discard=burn, thin=thin, flat=True)
    lp = s.get_log_prob(discard=burn, thin=thin, flat=True)
    ibest = np.argmax(lp)
    best = ch[ibest] if lp[ibest] > -res.fun else res.x
    chi2 = -2*max(lp[ibest], -res.fun)
    tau = float(np.max(s.get_autocorr_time(discard=burn, quiet=True)))
    pb = desempaca(best, nombres)
    fb = frecuencias(pb["M"], pb["x"], pb["a"], pb["Q"], pb["k"], pb["G"])
    info = dict(parametros=nombres, chi2_min=chi2, mejor=dict(zip(nombres, map(float, best))),
                nu_mejor=dict(nuU=fb[0], nuL=fb[1], nuC=fb[2]) if fb else None,
                datos=d, aceptacion=float(np.mean(s.acceptance_fraction)), tau_max=tau,
                pasos_sobre_tau=float((nsteps - burn)/tau))
    for j, n in enumerate(nombres):
        lo, me, hi = np.percentile(ch[:, j], [16, 50, 84])
        info[n] = dict(mediana=float(me), menos=float(me - lo), mas=float(hi - me),
                       p95=float(np.percentile(ch[:, j], 95)), p5=float(np.percentile(ch[:, j], 5)))
    if "k" in nombres:
        info["P(k<0)"] = float(np.mean(ch[:, nombres.index("k")] < 0))
    txt = "  ".join(f"{n}={info[n]['mediana']:.4g}(+{info[n]['mas']:.2g}/-{info[n]['menos']:.2g})" for n in nombres)
    linea = (f"{etiqueta:22s} chi2_min={chi2:7.3f} acc={info['aceptacion']:.2f} "
             f"N/tau={info['pasos_sobre_tau']:5.0f}  {txt}")
    return etiqueta, ch, info, linea


def tareas():
    out = []
    for j, (mod, nombres) in enumerate(MODELOS.items()):
        largo = len(nombres) > 4
        out.append((f"GRO3|{mod}", nombres, GRO3, 3000 + j,
                    120000 if largo else 40000, 20000 if largo else 8000, 60 if largo else 20))
    d28 = dict(GRO3, nuC=28.3)
    out.append(("GRO3|Kerr_C28", MODELOS["Kerr"], d28, 3100, 40000, 8000, 20))
    for i, (f, d) in enumerate(FUENTES.items()):
        out.append((f"{f}|Kerr2", MODELOS["Kerr"], d, 3200 + i, 40000, 8000, 20))
    return out


def main():
    from multiprocessing import Pool
    ts = tareas()
    with Pool(min(len(ts), os.cpu_count() or 1)) as pool:
        salidas = pool.map(corre, ts)
    cadenas, resumen = {}, {}
    for etiqueta, ch, info, linea in salidas:
        print(linea)
        cadenas[etiqueta] = ch
        resumen[etiqueta] = info
    np.savez_compressed(os.path.join(OUT, "cadenas_rot.npz"), **cadenas)
    with open(os.path.join(OUT, "resumen_rot.json"), "w", encoding="utf-8") as fh:
        json.dump(resumen, fh, indent=1, ensure_ascii=False, default=float)


if __name__ == "__main__":
    main()
