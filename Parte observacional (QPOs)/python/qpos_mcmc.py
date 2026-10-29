#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Ajuste MCMC (emcee) del modelo de precesion relativista a los QPOs gemelos 3:2 de
GRO J1655-40, XTE J1550-564 y GRS 1915+105, con la masa dinamica como prior.

Modelos (parametros libres, el resto fijo en 0):
  S    : M, x                      Schwarzschild
  RN   : M, x, Q/M                 RN neutro (q = 0)
  qQ   : M, x, qQ/M                particula cargada, Q^2/M^2 -> 0 en la metrica
  K    : M, x, gamma M             Schwarzschild + quintaesencia
  Full : M, x, Q/M, qQ/M, gamma M  modelo completo de la tesina (Qm = 0)

Salida: ../resultados/cadenas_qpos.npz y ../resultados/resumen_qpos.json
"""
import json
import os
import numpy as np
import emcee
from scipy.optimize import minimize
from qpos_modelo import FUENTES, frecuencias, NU0, circular

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "resultados")
os.makedirs(OUT, exist_ok=True)

MODELOS = {
    "S":    ["M", "x"],
    "RN":   ["M", "x", "Q"],
    "qQ":   ["M", "x", "k"],
    "K":    ["M", "x", "G"],
    "Full": ["M", "x", "Q", "k", "G"],
}
LIM = {"M": (1., 30.), "x": (2., 30.), "Q": (0., 1.), "k": (-2., 2.), "G": (0., 0.02)}


def desempaca(th, nombres):
    p = dict(Q=0., k=0., G=0.)
    p.update(zip(nombres, th))
    return p


def logpost(th, nombres, d):
    p = desempaca(th, nombres)
    for n in nombres:
        if not LIM[n][0] <= p[n] <= LIM[n][1]:
            return -np.inf
    f = frecuencias(p["M"], p["x"], p["Q"], p["k"], p["G"])
    if f is None:
        return -np.inf
    sM = d["sMp"] if p["M"] > d["M"] else d["sMm"]
    return -0.5*(((f[0] - d["nuU"])/d["snuU"])**2 + ((f[1] - d["nuL"])/d["snuL"])**2
                 + ((p["M"] - d["M"])/sM)**2)


def inicio(nombres, d, rng, nw):
    """Punto inicial: Schwarzschild con nu_U/nu_L = 3/2 (x = 6.75) y la masa que da nu_U."""
    _, _, Op, _ = circular(6.75, 0, 0, 0)
    base = desempaca([NU0*Op/d["nuU"], 6.75], ["M", "x"])
    th0 = np.array([base.get(n, 0.) for n in nombres])
    th0 = np.where(np.array(nombres) == "Q", 0.3, th0)
    th0 = np.where(np.array(nombres) == "G", 1e-4, th0)
    res = minimize(lambda t: -logpost(t, nombres, d) if np.isfinite(logpost(t, nombres, d)) else 1e10,
                   th0, method="Nelder-Mead", options=dict(maxiter=20000, xatol=1e-8, fatol=1e-10))
    p0 = []
    while len(p0) < nw:
        t = res.x + 1e-3*rng.standard_normal(len(nombres))*np.maximum(abs(res.x), 1e-2)
        if np.isfinite(logpost(t, nombres, d)):
            p0.append(t)
    return np.array(p0), res


def corre(tarea, nw=40, nsteps=30000, burn=5000, thin=20):
    """Una corrida (fuente, modelo). La semilla fija los caminantes iniciales; emcee usa el
    generador global de numpy, asi que al repetir los resultados cambian en la 3a cifra."""
    fuente, mod, semilla = tarea
    d, nombres = FUENTES[fuente], MODELOS[mod]
    if mod == "Full":   # 5 parametros y degeneraciones: tau ~ 300, hace falta una cadena mas larga
        nsteps, burn, thin = 100000, 10000, 60
    rng = np.random.default_rng(semilla)
    p0, res = inicio(nombres, d, rng, nw)
    s = emcee.EnsembleSampler(nw, len(nombres), logpost, args=(nombres, d))
    s.run_mcmc(p0, nsteps, progress=False)
    ch = s.get_chain(discard=burn, thin=thin, flat=True)
    lp = s.get_log_prob(discard=burn, thin=thin, flat=True)
    ibest = np.argmax(lp)
    best = ch[ibest] if lp[ibest] > -res.fun else res.x
    chi2 = -2*max(lp[ibest], -res.fun)
    tau = float(np.max(s.get_autocorr_time(discard=burn, quiet=True)))
    info = dict(parametros=nombres, chi2_min=chi2, mejor=dict(zip(nombres, map(float, best))),
                aceptacion=float(np.mean(s.acceptance_fraction)), tau_max=tau,
                pasos_sobre_tau=float((nsteps - burn)/tau))
    for j, n in enumerate(nombres):
        lo, me, hi = np.percentile(ch[:, j], [16, 50, 84])
        info[n] = dict(mediana=float(me), menos=float(me - lo), mas=float(hi - me),
                       p95=float(np.percentile(ch[:, j], 95)), p5=float(np.percentile(ch[:, j], 5)))
    # probabilidad posterior de qQ < 0 (Coulomb atractivo)
    if "k" in nombres:
        info["P(k<0)"] = float(np.mean(ch[:, nombres.index("k")] < 0))
    txt = "  ".join(f"{n}={info[n]['mediana']:.4g}(+{info[n]['mas']:.2g}/-{info[n]['menos']:.2g})" for n in nombres)
    linea = f"{fuente:14s} {mod:5s} chi2_min={chi2:6.2f} acc={info['aceptacion']:.2f} N/tau={info['pasos_sobre_tau']:5.0f}  {txt}"
    return fuente, mod, ch, info, linea


def main():
    from multiprocessing import Pool
    tareas = [(f, m, 2026 + 10*i + j) for i, f in enumerate(FUENTES) for j, m in enumerate(MODELOS)]
    with Pool(min(len(tareas), os.cpu_count() or 1)) as pool:
        salidas = pool.map(corre, tareas)
    cadenas, resumen = {}, {f: {} for f in FUENTES}
    for fuente, mod, ch, info, linea in salidas:
        print(linea)
        cadenas[f"{fuente}|{mod}"] = ch
        resumen[fuente][mod] = info
    np.savez_compressed(os.path.join(OUT, "cadenas_qpos.npz"), **cadenas)
    with open(os.path.join(OUT, "resumen_qpos.json"), "w", encoding="utf-8") as fh:
        json.dump(resumen, fh, indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
