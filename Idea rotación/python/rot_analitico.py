#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Numeros de referencia de la parte analitica (los cita el LaTeX y el notebook):

  * spin extremo: Delta = Delta' = 0  ->  r_e = (1 - sqrt(1 - 6 gamma M))/(3 gamma),
    (a^2 + Q^2)_max = 2 M r_e - r_e^2 + gamma r_e^3  (forma cerrada; se compara con la busqueda numerica)
  * horizontes (r_-, r_+, r_c) para varios a con los defaults (Q = 0.8, gamma = 0.05)
  * ergorregion: radios ecuatoriales y polares, interior y cosmologica
  * ISCO/OSCO prograda y retrograda vs a con los parametros del Cap. 8 (Q = 0.3, gamma = 0.001; q = 0, 0.5)
  * frecuencias en Hz para M = 5.4 M_sun (GRO J1655-40) en la ISCO y en r = 8M

Salida: ../resultados/analitico_rot.json
"""
import json
import os
import numpy as np
from scipy.optimize import brentq
import rot_modelo as rm

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "resultados")
os.makedirs(OUT, exist_ok=True)


def c0_ext(G):
    """(a^2 + Q^2) maximo con horizonte de eventos (raiz doble interior de Delta), M = 1."""
    if G == 0:
        return 1.
    re = (1 - np.sqrt(1 - 6*G))/(3*G)
    return 2*re - re**2 + G*re**3


def a_max(Q, G):
    c = c0_ext(G) - Q**2
    return np.sqrt(c) if c > 0 else 0.


if __name__ == "__main__":
    res = {}
    Q, G = 0.8, 0.05
    # chequeo de la forma cerrada contra la busqueda numerica de la desaparicion de r_- y r_+
    an = brentq(lambda a: len(rm.horizontes(a, Q, G)) - 2.5, 0.5, 0.7, xtol=1e-12)
    res["defaults"] = dict(Q=Q, gamma=G, c0_ext=c0_ext(G), a_max=a_max(Q, G), a_max_numerico=an,
                           r_ext=(1 - np.sqrt(1 - 6*G))/(3*G))
    print(f"defaults Q=0.8 gamma=0.05: (a^2+Q^2)_max = {c0_ext(G):.6f}, a_max = {a_max(Q, G):.6f} "
          f"(busqueda numerica {an:.6f}), r_ext = {res['defaults']['r_ext']:.6f}")
    tabla = []
    for a in (0., 0.2, 0.4, 0.6, a_max(Q, G)*0.999):
        h = rm.horizontes(a, Q, G)
        eq = rm.ergo(np.pi/2, a, Q, G)
        tabla.append(dict(a=a, r_menos=h[0], r_mas=h[1], r_c=h[2], OmegaH=a/(h[1]**2 + a**2),
                          ergo_ecuador_int=eq[1], ergo_ecuador_cosm=eq[2]))
        print(f"  a={a:.4f}: r-={h[0]:.6f} r+={h[1]:.6f} rc={h[2]:.6f}  OmegaH={a/(h[1]**2+a**2):.6f}  "
              f"ergo ecuador: {eq[1]:.6f} (int), {eq[2]:.6f} (cosm)")
    res["horizontes_defaults"] = tabla

    Q8, G8 = 0.3, 0.001
    res["cap8"] = dict(Q=Q8, gamma=G8, c0_ext=c0_ext(G8), a_max=a_max(Q8, G8))
    print(f"\nCap. 8 (Q=0.3, gamma=0.001): a_max = {a_max(Q8, G8):.6f}")
    filas = []
    for q in (0., 0.5):
        k = q*Q8
        for a in (0., 0.29, 0.5, 0.7, 0.9):
            if a > a_max(Q8, G8):
                continue
            xi, xo = rm.isco(a, Q8, k, G8, xmax=200, n=3000)
            xr, xro = rm.isco(a, Q8, k, G8, xmax=200, n=3000, prograda=False)
            fI = rm.frecuencias(5.4, xi*(1 + 1e-6), a, Q8, k, G8)
            f8 = rm.frecuencias(5.4, 8., a, Q8, k, G8)
            filas.append(dict(q=q, a=a, isco_pro=xi, osco_pro=xo, isco_retro=xr, osco_retro=xro,
                              nu_isco=fI, nu_r8=f8))
            print(f"  q={q} a={a:.2f}: ISCO pro={xi:.5f} OSCO pro={xo:.4f} | ISCO retro={xr:.5f} OSCO retro={xro:.4f}"
                  f" | nu(r=8M, M=5.4) = {tuple(round(v, 2) for v in f8)}")
    res["isco_cap8"] = filas
    # Kerr de referencia
    res["kerr_isco"] = {str(a): rm.kerr_isco(a) for a in (0., 0.29, 0.5, 0.7, 0.9)}
    with open(os.path.join(OUT, "analitico_rot.json"), "w", encoding="utf-8") as fh:
        json.dump(res, fh, indent=1, default=lambda v: None if v is None else float(v))
