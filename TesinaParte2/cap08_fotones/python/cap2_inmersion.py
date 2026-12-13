#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Capítulo 2, §2.3 (horizontes): diagrama de inmersión del corte ecuatorial t = cte,
theta = pi/2 del agujero negro diónico con quintaesencia, con las ISCO y OSCO de
partículas cargadas del capítulo 8 dibujadas sobre la superficie
(formato de la Fig. 1 de Kumaran y Övgün 2022).

Métrica espacial del corte:  dl^2 = dr^2/B(r) + r^2 dphi^2.
Superficie de revolución en E^3:  dl^2 = (1 + z'(r)^2) dr^2 + r^2 dphi^2
    =>  z'(r) = sqrt(1/B - 1)  (requiere 0 < B < 1).

Verifica:
  [1] Identidad de la métrica inducida (SymPy).
  [2] 1/B - 1 > 0 en todo r_+ < r < r_++: B - 1 = -(gamma r^3 + 2Mr - Q^2)/r^2 < 0 si r > Q^2/(2M),
      y r_+ > M >= Q^2/(2M) porque B(M) = -(1 - Q^2/M^2) - gamma M < 0. Además, chequeo numérico.
  [3] z(r) finito en los dos horizontes con pendiente infinita ("garganta doble"):
      cerca de r_h, z ~ 2 sqrt((r - r_h)/|B'(r_h)|) * sqrt(1 - B) -> 0, dz/dr -> infinito.
      Cuadratura con peso de Jacobi (scipy, weight='alg') contra cuadratura mpmath con r = r_h + s^2.
  [4] Límite de Schwarzschild (Q = gamma = 0): paraboloide de Flamm z = sqrt(8M(r - 2M)).
  [5] ISCO y OSCO de cap8_fuera_ecuador.isco_osco(q) contra un cálculo independiente:
      V+' = V+'' = 0 resuelto con mpmath.findroot sobre (r, K) a partir de V+ completo.

Parámetros del cap. 8: M = 1, Q_e = 0.18, Q_m = 0.24 (Q = 0.3), gamma = 0.001, m = 1.
Salida: TesinaParte2/cap08_fotones/graficos/cap2_inmersion.{pdf,png}
"""
import os
import sys
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import quad
import matplotlib.pyplot as plt
from matplotlib import cm, colors

from fotones_comun import B, Bp, horizontes, estilo, guardar, RAIZ

sys.path.insert(0, os.path.join(RAIZ, "TesinaParte2", "cap08_observables", "python"))
import cap8_fuera_ecuador as FE                                   # noqa: E402  (ISCO/OSCO de la §8)

M, QE, QM, GAM = 1.0, 0.18, 0.24, 0.001
Q = float(np.hypot(QE, QM))                                       # 0.3
QS = [-5.0, -2.0, 0.0, 2.0]
COL = {-5.0: "#1f4fbf", -2.0: "#6a9be0", 0.0: "black", 2.0: "#c8202b"}


# ----------------------------------------------------------------------------
# [1] Identidad de la métrica inducida
# ----------------------------------------------------------------------------
def verificacion_simbolica():
    r, Ms, Qs, g = sp.symbols("r M Q gamma", positive=True)
    Bs = 1 - 2*Ms/r + Qs**2/r**2 - g*r
    zp = sp.sqrt(1/Bs - 1)
    print("[1] 1 + z'^2 - 1/B =", sp.simplify(1 + zp**2 - 1/Bs))
    print("    B - 1 + (gamma r^3 + 2Mr - Q^2)/r^2 =", sp.simplify(Bs - 1 + (g*r**3 + 2*Ms*r - Qs**2)/r**2))
    print("    B(M) + (1 - Q^2/M^2) + gamma M =", sp.simplify(Bs.subs(r, Ms) + (1 - Qs**2/Ms**2) + g*Ms))
    # factorización de r^2 B con los tres horizontes
    rm, rp, rpp = sp.symbols("r_m r_p r_pp", positive=True)
    print("    r^2 B = -gamma (r - r_-)(r - r_+)(r - r_++)  (forma usada en la cuadratura)")


# ----------------------------------------------------------------------------
# [2]-[4] Perfil z(r)
# ----------------------------------------------------------------------------
def perfil(M=M, Q=Q, g=GAM):
    """Devuelve (rm, rp, rpp, zfun, ztot). zfun(r) = int_{r_+}^r sqrt(1/B - 1) dr."""
    rm, rp, rpp = horizontes(M, Q, g)
    if g > 0:
        # 1/B = r^2 / (g (r - rm)(r - rp)(rpp - r)) ; parte suave:
        lisa = lambda r: np.sqrt((1 - B(r, M, Q, g))*r**2/(g*(r - rm)))
        def zfun(r):
            if r <= rp:
                return 0.0
            r = min(r, rpp)
            # peso (r-rp)^(-1/2) (rpp - r)^(-1/2) exacto en [rp, rpp]; para r < rpp se integra
            # con peso (x-rp)^(-1/2) y se deja (rpp - x)^(-1/2) en la parte suave
            f = lambda x: lisa(x)/np.sqrt(rpp - x) if x < rpp else 0.0
            if r < rpp - 1e-9*rpp:
                return quad(f, rp, r, weight="alg", wvar=(-0.5, 0.0), limit=400)[0]
            return quad(lisa, rp, rpp, weight="alg", wvar=(-0.5, -0.5), limit=400)[0]
        ztot = zfun(rpp)
    else:
        lisa = lambda r: np.sqrt((1 - B(r, M, Q, 0))*r**2/(r - rm))
        def zfun(r):
            return quad(lisa, rp, r, weight="alg", wvar=(-0.5, 0.0), limit=400)[0] if r > rp else 0.0
        ztot = np.inf
    return rm, rp, rpp, zfun, ztot


def z_mpmath(r_fin, M=M, Q=Q, g=GAM):
    """Cálculo independiente: r = r_+ + s^2 (o r = r_++ - s^2 cerca del exterior), mpmath.quad."""
    mp.mp.dps = 30
    # horizontes recalculados a 30 cifras (independiente de fotones_comun.horizontes)
    rr_ = sorted(mp.re(x) for x in mp.polyroots([-mp.mpf(g), 1, -2*mp.mpf(M), mp.mpf(Q)**2],
                                                 maxsteps=300, extraprec=100) if abs(mp.im(x)) < 1e-25)
    rm, rp, rpp = rr_ if g > 0 else (None, M + mp.sqrt(M**2 - Q**2), None)
    M, Q, g = mp.mpf(M), mp.mpf(Q), mp.mpf(g)
    Bm = lambda r: 1 - 2*M/r + Q**2/r**2 - g*r
    if g == 0:
        integ = lambda s: 2*mp.sqrt((1 - Bm(rp + s**2))*(rp + s**2)**2/(rp + s**2 - (M - mp.sqrt(M**2 - Q**2))))
        return float(mp.quad(integ, [0, mp.sqrt(r_fin - rp)]))
    # con r = r_+ + s^2:  2 s sqrt(1/B - 1) = 2 sqrt((1 - B) r^2 / (g (r - r_-)(r_++ - r)))  (el s se cancela)
    integ = lambda s: 2*mp.sqrt((1 - Bm(rp + s**2))*(rp + s**2)**2/(g*(rp + s**2 - rm)*(rpp - rp - s**2)))
    if r_fin >= rpp:
        rmed = (rp + rpp)/2
        z1 = mp.quad(integ, [0, mp.sqrt(rmed - rp)])
        integ2 = lambda s: 2*mp.sqrt((1 - Bm(rpp - s**2))*(rpp - s**2)**2/(g*(rpp - s**2 - rm)*(rpp - s**2 - rp)))
        z2 = mp.quad(integ2, [0, mp.sqrt(rpp - rmed)])
        return float(z1 + z2)
    return float(mp.quad(integ, [0, mp.sqrt(r_fin - rp)]))


def verificaciones_perfil():
    print("\n[2] Signo de 1/B - 1 en (r_+, r_++)")
    rm, rp, rpp, zfun, ztot = perfil()
    print(f"    M={M}, Q={Q:.3f}, gamma={GAM}: r_-={rm:.6f}, r_+={rp:.6f}, r_++={rpp:.6f}")
    print(f"    Q^2/(2M) = {Q**2/(2*M):.4f} < M = {M} < r_+ = {rp:.4f}")
    rs = np.concatenate([rp + np.logspace(-10, np.log10(rpp - rp) - 1e-12, 200000)])
    rs = rs[rs < rpp]
    v = 1/B(rs) - 1
    print(f"    min(1/B - 1) en {len(rs)} puntos = {v.min():.6e} (en r = {rs[v.argmin()]:.4f});  todos > 0: {bool((v > 0).all())}")
    print("\n[3] z(r) finito en los horizontes, pendiente infinita")
    for rr_ in (rp + 1e-6, rp + 0.5, 6.0, 30.0, 300.0):
        z1, z2 = zfun(rr_), z_mpmath(rr_)
        print(f"    z({rr_:.6g}) scipy = {z1:.10f}   mpmath = {z2:.10f}   dif = {abs(z1 - z2):.1e}")
    zt2 = z_mpmath(rpp)
    print(f"    z(r_++) scipy = {ztot:.8f}   mpmath = {zt2:.8f}   dif = {abs(ztot - zt2):.1e}")
    for rh in (rp, rpp):
        eps = 1e-8
        rr_ = rh + eps if rh == rp else rh - eps
        pend = np.sqrt(1/B(rr_) - 1)
        aprox = np.sqrt((1 - 0)/(abs(Bp(rh))*eps))
        print(f"    dz/dr a {eps:g} de r = {rh:.4f}: {pend:.4e}  (asintótica 1/sqrt(|B'| eps) = {aprox:.4e})")
    print("\n[4] Schwarzschild (Q = gamma = 0): z = sqrt(8M(r - 2M))")
    _, _, _, z0, _ = perfil(M, 0.0, 0.0)
    for rr_ in (2.5, 6.0, 40.0):
        print(f"    r={rr_}: z = {z0(rr_):.10f}   Flamm = {np.sqrt(8*M*(rr_ - 2*M)):.10f}")
    return rm, rp, rpp, zfun, ztot


# ----------------------------------------------------------------------------
# [5] ISCO/OSCO: módulo del cap. 8 contra un cálculo independiente
# ----------------------------------------------------------------------------
def isco_osco_indep(q, r0, K0, m=1.0):
    """Resuelve dV+/dr = d2V+/dr2 = 0 en (r, K) con V+ = qQe/r + sqrt(B(m^2 + K^2/r^2))."""
    mp.mp.dps = 30
    Vp = lambda r, K: q*QE/r + mp.sqrt((1 - 2*M/r + Q**2/r**2 - GAM*r)*(m**2 + K**2/r**2))
    d1 = lambda r, K: mp.diff(lambda x: Vp(x, K), r, 1)
    d2 = lambda r, K: mp.diff(lambda x: Vp(x, K), r, 2)
    sol = mp.findroot(lambda r, K: [d1(r, K), d2(r, K)], (r0, K0))
    return float(sol[0]), float(sol[1]), float(Vp(sol[0], sol[1]))


def tabla_isco_osco():
    print("\n[5] ISCO y OSCO (M=1, Qe=0.18, Qm=0.24, gamma=0.001, m=1)")
    res = {}
    for q in QS:
        rf, rst, ceros = FE.isco_osco(q)
        fila = []
        for nombre, rc in zip(("ISCO", "OSCO"), ceros):
            E, K2, td = FE.familia(rc, q)
            ri, Ki, Ei = isco_osco_indep(q, rc*1.01, np.sqrt(K2)*1.01)
            print(f"    q={q:+.0f} {nombre}: r={rc:.6f} (indep {ri:.6f})  K={np.sqrt(K2):.6f} (indep {Ki:.6f})"
                  f"  E={E:.6f} (indep {Ei:.6f})  delta={np.degrees(np.arctan(td)):+.3f} deg")
            fila.append(rc)
        res[q] = fila
    return res


# ----------------------------------------------------------------------------
# Figura
# ----------------------------------------------------------------------------
def figura(perf, res):
    estilo()
    rm, rp, rpp, zfun, ztot = perf
    RZ = 40.0                                                  # radio de la ventana de zoom
    rr = np.concatenate([rp + (RZ - rp)*np.linspace(0, 1, 160)**2])
    zz = np.array([zfun(x) for x in rr])
    zc = lambda r: float(np.interp(r, rr, zz))
    ph = np.linspace(0, 2*np.pi, 181)
    R, P = np.meshgrid(rr, ph)
    X, Y, Z = R*np.cos(P), R*np.sin(P), np.tile(zz, (len(ph), 1))
    norma = colors.Normalize(vmin=0, vmax=zz.max())
    mapa = cm.get_cmap("bone_r") if hasattr(cm, "get_cmap") else plt.colormaps["bone_r"]
    cmap = colors.LinearSegmentedColormap.from_list("sup", mapa(np.linspace(0.08, 0.55, 256)))

    fig = plt.figure(figsize=(12.0, 10.2))
    # (a) vista superior
    a = fig.add_subplot(2, 2, 1)
    a.pcolormesh(X, Y, Z, cmap=cmap, norm=norma, shading="gouraud", rasterized=True)
    for rk in np.arange(5, RZ + 0.1, 5):
        a.plot(rk*np.cos(ph), rk*np.sin(ph), color="0.35", lw=0.35)
    for t in np.linspace(0, 2*np.pi, 25)[:-1]:
        a.plot([rp*np.cos(t), RZ*np.cos(t)], [rp*np.sin(t), RZ*np.sin(t)], color="0.35", lw=0.35)
    a.add_patch(plt.Circle((0, 0), rp, color="black", zorder=3))
    for q in QS:
        ri, ro = res[q]
        a.plot(ri*np.cos(ph), ri*np.sin(ph), color=COL[q], lw=1.8, zorder=4)
        a.plot(ro*np.cos(ph), ro*np.sin(ph), "--", color=COL[q], lw=1.6, zorder=4)
    a.set_aspect("equal")
    a.set_xlim(-RZ, RZ)
    a.set_ylim(-RZ, RZ)
    a.set_xlabel(r"$x/M$")
    a.set_ylabel(r"$y/M$")
    a.set_title("(a) vista superior", fontsize=12.5)
    # recuadro: las ISCO (r ~ 6M) casi coinciden
    ins = a.inset_axes([0.665, 0.665, 0.33, 0.33])
    ins.pcolormesh(X, Y, Z, cmap=cmap, norm=norma, shading="gouraud", rasterized=True)
    ins.add_patch(plt.Circle((0, 0), rp, color="black", zorder=3))
    for q in QS:
        ri = res[q][0]
        ins.plot(ri*np.cos(ph), ri*np.sin(ph), color=COL[q], lw=1.3, zorder=4)
    ins.set_xlim(4.6, 6.5)
    ins.set_ylim(-0.95, 0.95)
    ins.set_aspect("equal")
    ins.tick_params(labelsize=8)
    ins.set_title("ISCO", fontsize=9.5, pad=2)

    # (b) vista oblicua de la misma región
    b = fig.add_subplot(2, 2, 2, projection="3d", computed_zorder=False)
    b.plot_surface(X, Y, Z, cmap=cmap, norm=norma, rstride=4, cstride=4, linewidth=0.15,
                   edgecolor=(0.25, 0.25, 0.3, 0.5), antialiased=True, shade=False, zorder=1)
    for q in QS:
        ri, ro = res[q]
        b.plot(ri*np.cos(ph), ri*np.sin(ph), np.full_like(ph, zc(ri)) + 0.3, color=COL[q], lw=1.8, zorder=5,
               label=(fr"$q={q:+.0f}$" if q else r"$q=0$"))
        b.plot(ro*np.cos(ph), ro*np.sin(ph), np.full_like(ph, zc(ro)) + 0.3, "--", color=COL[q], lw=1.6, zorder=5)
    b.grid(False)
    b.view_init(elev=24, azim=-58)
    b.set_box_aspect((1, 1, zz.max()/RZ))
    b.set_xlabel(r"$x/M$", labelpad=-2)
    b.set_ylabel(r"$y/M$", labelpad=-2)
    b.set_zlabel(r"$z/M$", labelpad=-4)
    b.tick_params(labelsize=8.5, pad=-1)
    b.xaxis.pane.fill = b.yaxis.pane.fill = b.zaxis.pane.fill = False
    b.legend(loc="upper left", frameon=False, ncol=2, fontsize=10)
    b.set_title("(b) vista oblicua", fontsize=12.5)

    # (c) vista oblicua de toda la región estática, con su reflexión: garganta doble
    c = fig.add_subplot(2, 2, 3, projection="3d", computed_zorder=False)
    s = np.linspace(0, 1, 220)
    rfull = rp + (rpp - rp)*(0.5 - 0.5*np.cos(np.pi*s))      # densifica cerca de ambos horizontes
    zfull = np.array([zfun(x) for x in rfull])
    ph2 = np.linspace(0, 2*np.pi, 97)
    # media superficie r_+ -> r_++ (z de 0 a z_++) y su reflexión z -> 2 z_++ - z (de r_++ a r_+)
    rdob = np.concatenate([rfull, rfull[::-1]])
    zdob = np.concatenate([zfull, 2*ztot - zfull[::-1]])
    R2, P2 = np.meshgrid(rdob, ph2)
    c.plot_surface(R2*np.cos(P2), R2*np.sin(P2), np.tile(zdob, (len(ph2), 1)), cmap=cmap,
                   norm=colors.Normalize(0, 2*ztot), rstride=3, cstride=6, linewidth=0.12,
                   edgecolor=(0.25, 0.25, 0.3, 0.45), shade=False, alpha=0.92, zorder=1)
    for zt, et in ((0, r"$r_+$"), (ztot, r"$r_{++}$"), (2*ztot, r"$r_+$")):
        rr_ = rp if et == r"$r_+$" else rpp
        c.plot(rr_*np.cos(ph2), rr_*np.sin(ph2), np.full_like(ph2, zt), color="#c8202b", lw=1.5, zorder=5)
    c.text(rpp*0.75, -rpp*0.75, ztot*1.06, r"$r_{++}$", color="#c8202b", fontsize=13, zorder=6)
    c.text(120, -120, -230, r"$r_+$", color="#c8202b", fontsize=13, zorder=6)
    c.text(120, -120, 2*ztot + 90, r"$r_+$", color="#c8202b", fontsize=13, zorder=6)
    c.grid(False)
    c.set_xticks([-1000, 0, 1000])
    c.set_yticks([-1000, 0, 1000])
    c.set_zticks([0, 1000, 2000, 3000])
    c.view_init(elev=14, azim=-58)
    c.set_box_aspect((1, 1, 2*ztot/(2*rpp)))
    c.set_xlabel(r"$x/M$", labelpad=0)
    c.set_ylabel(r"$y/M$", labelpad=0)
    c.set_zlabel(r"$z/M$", labelpad=2)
    c.tick_params(labelsize=8, pad=0)
    c.xaxis.pane.fill = c.yaxis.pane.fill = c.zaxis.pane.fill = False
    c.set_title(r"(c) región estática completa, $r_+<r<r_{++}$, y su reflexión", fontsize=12.5)

    # (d) perfil z(r) en escala logarítmica
    d = fig.add_subplot(2, 2, 4)
    rl = rp + (rpp - rp)*(0.5 - 0.5*np.cos(np.pi*np.linspace(0, 1, 600)))
    d.plot(rl, [zfun(x) for x in rl], color="black", lw=2.0, label=r"$\gamma=0.001$")
    d.plot(rl, 2*ztot - np.array([zfun(x) for x in rl]), color="black", lw=1.0, ls=(0, (4, 2)))
    _, rp0, _, z0, _ = perfil(M, Q, 0.0)
    rl0 = np.geomspace(rp0, 1e4, 500)
    d.plot(rl0, [z0(x) for x in rl0], color="0.5", lw=1.4, ls=":", label=r"$\gamma=0$ (Reissner–Nordström)")
    for rh, et in ((rp, r"$r_+$"), (rpp, r"$r_{++}$")):
        d.axvline(rh, color="#c8202b", lw=0.8)
        d.text(rh*1.08, 1350 if rh == rpp else 30, et, color="#c8202b", fontsize=12)
    d.axhline(ztot, color="0.75", lw=0.6)
    d.set_xscale("log")
    d.set_xlim(1.5, 1.3e4)
    d.set_ylim(0, 2*ztot*1.05)
    d.set_xlabel(r"$r/M$")
    d.set_ylabel(r"$z/M$")
    d.legend(loc=(0.03, 0.6), frameon=False)
    d.set_title(r"(d) perfil $z(r)$: pendiente infinita en $r_+$ y en $r_{++}$", fontsize=12.5)
    fig.tight_layout(h_pad=2.0, w_pad=1.0)
    guardar(fig, "cap2_inmersion")


if __name__ == "__main__":
    verificacion_simbolica()
    perf = verificaciones_perfil()
    res = tabla_isco_osco()
    figura(perf, res)
