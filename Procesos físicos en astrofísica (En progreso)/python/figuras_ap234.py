# -*- coding: utf-8 -*-
"""Figuras y numeros de los documentos AP2 (invariantes y transformaciones), AP3 (Larmor covariante)
y AP4 (ciclo-sincrotron en el campo del monopolo)."""
import json
import numpy as np
import mpmath as mp
from scipy import integrate, special
import comun as C
C.estilo()
import matplotlib.pyplot as plt

AZ, RO, VE, NA, GR = "#1f5aa6", "#c0392b", "#2e8b57", "#d68910", "0.45"
JUEGOS = (("Parámetros por defecto", C.DEF), (r"Juego Cap. 8 ($Q=0.3$, $\gamma=0.001$)", C.CAP8))
res = {}


def A2(F, p):
    """a^2 M^2 (m = 1): (q)^2 [Qe^2/r^4 + Q^2 K^2 / r^6]  y sus tres partes."""
    q = p["q"]
    e1 = q**2 * p["Qe"]**2 / F["r"]**4
    e2 = q**2 * p["Qe"]**2 * F["K"]**2 / F["r"]**6
    m2 = q**2 * p["Qm"]**2 * F["K"]**2 / F["r"]**6
    return e1 + e2 + m2, e1, e2, m2


from matplotlib.ticker import ScalarFormatter, NullFormatter


def plano(ax):
    """Etiquetas de eje x en notacion decimal simple (ejes log de rango corto)."""
    for f in (ax.xaxis.set_major_formatter,):
        sf = ScalarFormatter(); sf.set_scientific(False); f(sf)
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xticks([t for t in (3, 4, 5, 6, 8, 10, 15, 20, 30, 40) if ax.get_xlim()[0] <= t <= ax.get_xlim()[1]])


def marca_ventana(ax, p):
    b = C.isco_osco(p)
    if b:
        ax.axvspan(b[0], b[1], color=VE, alpha=0.08, lw=0)


# =====================================================================  AP2
# 2.1 plano de dualidad
fig, ax = plt.subplots(figsize=(5.6, 5.2))
p = C.DEF
th = np.linspace(0, np.pi / 2, 200)
ax.plot(p["Q"] * np.cos(th), p["Q"] * np.sin(th), color=GR, lw=1, ls="--")
ax.annotate("", xy=(p["Qe"], p["Qm"]), xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=AZ, lw=2.2))
ax.annotate("", xy=(p["q"], 0), xytext=(0, 0), arrowprops=dict(arrowstyle="-|>", color=RO, lw=2.2))
ax.plot([p["Qe"], p["Qe"]], [0, p["Qm"]], color=AZ, ls=":", lw=1)
beta = np.arctan2(p["Qm"], p["Qe"])
aa = np.linspace(0, beta, 50); ax.plot(0.18 * np.cos(aa), 0.18 * np.sin(aa), color="k", lw=1)
ax.text(0.2, 0.07, r"$\beta_d=53.13^\circ$", fontsize=11)
ax.text(p["Qe"] + 0.02, p["Qm"] + 0.02, r"$(Q_e,Q_m)=(0.48,\,0.64)$", color=AZ, fontsize=11)
ax.text(p["q"] - 0.06, -0.06, r"$(q_e,q_m)=(0.5,\,0)$", color=RO, fontsize=11)
ax.text(0.03, 0.74, r"$|Q|=0.8$", color=GR)
ax.text(0.02, -0.17, r"$k=q_eQ_e+q_mQ_m=0.24$  (producto escalar)" + "\n" + r"$\mu=q_eQ_m-q_mQ_e=0.32$  (producto cruz)", fontsize=10.5)
ax.set_xlim(-0.05, 0.9); ax.set_ylim(-0.25, 0.9); ax.set_aspect("equal")
ax.set_xlabel("carga eléctrica"); ax.set_ylabel("carga magnética")
ax.set_title("Plano de dualidad: agujero negro y partícula de prueba", fontsize=11.5)
fig.tight_layout(); C.guarda(fig, "fig_ap2_dualidad"); plt.close(fig)

# 2.2 campos en el sistema en reposo de la particula (orbitas circulares)
fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.3))
for ax, (nm, p) in zip(axs, JUEGOS):
    F = C.familia(p, 800)
    r, g, v = F["r"], F["gL"], F["v"]
    E0, B0 = p["Qe"] / r**2, p["Qm"] / r**2
    sc = r**2
    ax.plot(r, g * E0 * sc, color=RO, lw=2, label=r"$E'_{\hat r}=\gamma E$")
    ax.plot(r, g * v * B0 * sc, color=RO, lw=2, ls="--", label=r"$E'_{\hat\theta}=\gamma vB$")
    ax.plot(r, g * B0 * sc, color=AZ, lw=2, label=r"$B'_{\hat r}=\gamma B$")
    ax.plot(r, -g * v * E0 * sc, color=AZ, lw=2, ls="--", label=r"$B'_{\hat\theta}=-\gamma vE$")
    ax.axhline(p["Qe"], color=RO, lw=0.8, ls=":"); ax.axhline(p["Qm"], color=AZ, lw=0.8, ls=":")
    marca_ventana(ax, p)
    ax.set_xscale("log"); ax.set_xlabel(r"$r/M$ (radio de la órbita circular)"); plano(ax)
    ax.set_title(nm, fontsize=12); ax.set_ylim(-1.6, 2.6)
    # chequeo de invariantes a lo largo de la familia
    I1 = (g * E0)**2 + (g * v * B0)**2 - (g * B0)**2 - (g * v * E0)**2 - (E0**2 - B0**2)
    I2 = (g * E0) * (g * B0) - (g * v * B0) * (g * v * E0) - E0 * B0
    res[f"AP2_invariantes_err_{p['Q']}"] = float(max(abs(I1 / E0**2).max(), abs(I2 / E0**2).max()))
axs[0].set_ylabel(r"$r^2\times$ componente (marco de la partícula)")
axs[0].legend(fontsize=9.5, loc="upper left", ncol=2)
fig.tight_layout(); C.guarda(fig, "fig_ap2_campos_reposo"); plt.close(fig)

# 2.3 factor de corrimiento g(psi) hacia el observador estatico en r_s
fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.3))
for ax, (nm, p) in zip(axs, JUEGOS):
    F = C.familia(p, 800)
    r, g, v = F["r"], F["gL"], F["v"]
    Bs = C.B(C.r_estatico(p), p)
    grav = np.sqrt(F["B"] / Bs)
    gp = grav * np.sqrt((1 + v) / (1 - v)); gm = grav * np.sqrt((1 - v) / (1 + v)); g0 = grav / g
    ax.semilogy(r, gp, color=AZ, lw=2, label=r"$g_+$ (emisión hacia adelante)")
    ax.semilogy(r, gm, color=RO, lw=2, label=r"$g_-$ (hacia atrás)")
    ax.semilogy(r, g0, color="k", lw=1.6, ls="--", label=r"$g_\perp=\sqrt{B/B_s}/\gamma$ (transversal)")
    ax.semilogy(r, grav, color=GR, lw=1.2, ls=":", label=r"solo gravitacional $\sqrt{B/B_s}$")
    ax.axhline(1, color="k", lw=0.5)
    marca_ventana(ax, p)
    ax.set_xscale("log"); ax.set_xlabel(r"$r/M$"); ax.set_title(nm, fontsize=12); plano(ax)
    res[f"AP2_rs_{p['Q']}"] = [float(C.r_estatico(p)), float(Bs)]
axs[0].set_ylabel(r"$g=\nu_{\rm obs}/\nu_{\rm em}$"); axs[0].legend(fontsize=9.5)
fig.tight_layout(); C.guarda(fig, "fig_ap2_corrimiento"); plt.close(fig)

# 2.4 invariantes en funcion del angulo de dualidad
fig, ax = plt.subplots(figsize=(6.2, 4.0))
bd = np.linspace(0, np.pi / 2, 300)
ax.plot(np.degrees(bd), -np.cos(2 * bd), color=AZ, lw=2, label=r"$\frac{r^4}{2Q^2}F_{\mu\nu}F^{\mu\nu}=\frac{Q_m^2-Q_e^2}{Q^2}=-\cos2\beta_d$")
ax.plot(np.degrees(bd), np.sin(2 * bd), color=RO, lw=2, label=r"$\frac{r^4}{2Q^2}F_{\mu\nu}{}^\star F^{\mu\nu}=\frac{2Q_eQ_m}{Q^2}=\sin2\beta_d$")
ax.axvline(np.degrees(np.arctan2(0.64, 0.48)), color=GR, ls=":"); ax.text(55, -0.9, "tesina", color=GR)
ax.axhline(0, color="k", lw=0.5)
ax.set_xlabel(r"ángulo de dualidad $\beta_d=\arctan(Q_m/Q_e)$ [grados]"); ax.legend(fontsize=9.5, loc="lower right")
ax.set_title("Los dos invariantes de Lorentz del campo del dión", fontsize=11.5)
fig.tight_layout(); C.guarda(fig, "fig_ap2_invariantes"); plt.close(fig)

# =====================================================================  AP3
# 3.1 descomposicion de a^2
fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.3))
for ax, (nm, p) in zip(axs, JUEGOS):
    F = C.familia(p, 800)
    a2, e1, e2, m2 = A2(F, p)
    r = F["r"]
    ax.loglog(r, a2, color="k", lw=2.2, label=r"$a^2M^2$ total")
    ax.loglog(r, e1, color=RO, lw=1.6, label=r"$k^2/r^4$ (Coulomb)")
    ax.loglog(r, e2, color=NA, lw=1.6, label=r"$k^2K^2/r^6$ (eléctrico, $\propto v^2\gamma^2$)")
    ax.loglog(r, m2, color=AZ, lw=1.6, label=r"$\mu^2K^2/r^6$ (monopolo)")
    marca_ventana(ax, p)
    ax.set_xlabel(r"$r/M$"); ax.set_title(nm, fontsize=12); plano(ax)
axs[0].set_ylabel(r"$a_\mu a^\mu\,M^2$"); axs[0].legend(fontsize=9.5)
fig.tight_layout(); C.guarda(fig, "fig_ap3_a2"); plt.close(fig)

# 3.2 potencia: local, en el infinito de Killing y recibida en r_s; dion vs RN puro electrico de igual Q
fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.3))
for ax, (nm, p) in zip(axs, JUEGOS):
    pRN = dict(p); pRN["Qe"], pRN["Qm"] = p["Q"], 0.0
    for pp, ls, et in ((p, "-", "dión"), (pRN, "--", r"RN eléctrico ($Q_e=Q$)")):
        F = C.familia(pp, 800)
        a2 = A2(F, pp)[0]
        P = 2 / 3 * a2                         # en unidades eps/M: (1/m) dE/dtau = (2/3) eps a^2 M^2
        Bs = C.B(C.r_estatico(pp), pp)
        ax.loglog(F["r"], P, color="k", ls=ls, lw=1.8, label=r"$\hat P$ (propia) " + et)
        ax.loglog(F["r"], P * F["B"] / Bs, color=AZ, ls=ls, lw=1.8, label=r"$\hat P\,B/B_s$ (en $r_s$) " + et)
    marca_ventana(ax, p)
    ax.set_xlabel(r"$r/M$"); ax.set_title(nm, fontsize=12); plano(ax)
axs[0].set_ylabel(r"potencia $/\,(\epsilon\, m/M)$"); axs[0].legend(fontsize=8.6)
fig.tight_layout(); C.guarda(fig, "fig_ap3_potencia"); plt.close(fig)

# 3.3 diagrama de radiacion (a perpendicular a v), marco estatico local
def dPdO(th, ph, b):
    g2 = 1 / (1 - b**2)
    den = (1 - b * np.cos(th))
    return ((den**2 - (1 - b**2) * np.sin(th)**2 * np.cos(ph)**2) / den**5)

fig, axs = plt.subplots(1, 2, figsize=(10.5, 4.8), subplot_kw=dict(projection="polar"))
p = C.CAP8
ths = np.linspace(0, 2 * np.pi, 1000)
rsel = [C.isco_osco(p)[0], 4.2, 3.3]
cols = [VE, AZ, RO]
for rv, col in zip(rsel, cols):
    c = C.circular(rv, p); b = c["v"]
    for ax, ph in zip(axs, (0.0, np.pi / 2)):
        val = dPdO(ths, ph, b)
        ax.plot(ths, val / val.max(), color=col, lw=1.8, label=fr"$r={rv:.2f}$, $v={b:.2f}$")
    res[f"AP3_beam_r{rv:.2f}"] = float(b)
for ax, t in zip(axs, (r"plano $(\vec v,\vec a)$", r"plano $(\vec v,\ \vec v\times\vec a)$")):
    ax.set_theta_zero_location("E"); ax.set_yticklabels([]); ax.set_title(t, fontsize=11.5, pad=12)
    ax.text(0, 1.12, r"$\vec v$", fontsize=13)
axs[0].legend(fontsize=9.5, loc="lower left", bbox_to_anchor=(-0.25, -0.18))
fig.suptitle("Diagrama de radiación (normalizado) en el marco estático local, juego Cap. 8", fontsize=12)
fig.tight_layout(); C.guarda(fig, "fig_ap3_diagrama"); plt.close(fig)

# 3.4 orbita acotada no circular: r(tau) y P(tau)
p = C.CAP8
rc = 12.0; c = C.circular(rc, p)
E0, K0 = c["E"] + 0.004, c["K"]
k = p["q"] * p["Qe"]
Rf = lambda r: (E0 - k / r)**2 - C.B(r, p) * (1 + K0**2 / r**2)
dRf = lambda r, h=1e-6: (Rf(r + h) - Rf(r - h)) / (2 * h)
sol = integrate.solve_ivp(lambda t, y: [y[1], dRf(y[0]) / 2], (0, 3000), [rc, np.sqrt(max(Rf(rc), 0))],
                          rtol=1e-11, atol=1e-12, dense_output=True, max_step=1.0)
tau = np.linspace(0, 3000, 6000); rt = sol.sol(tau)[0]
a2t = p["q"]**2 * (p["Qe"]**2 / rt**4 + p["Q"]**2 * K0**2 / rt**6)
fig, axs = plt.subplots(2, 1, figsize=(8, 5.2), sharex=True)
axs[0].plot(tau, rt, color="k", lw=1.5); axs[0].set_ylabel(r"$r(\tau)/M$")
axs[1].plot(tau, 2 / 3 * a2t * 1e5, color=RO, lw=1.5); axs[1].set_ylabel(r"$\hat P(\tau)\times10^5$")
axs[1].set_xlabel(r"$\tau/M$")
axs[0].set_title(fr"Órbita ligada excéntrica (juego Cap. 8, $E={E0:.5f}$, $K={K0:.4f}$): emisión pulsada en el periastro", fontsize=11)
fig.tight_layout(); C.guarda(fig, "fig_ap3_orbita_excentrica"); plt.close(fig)
res["AP3_excentrica"] = dict(E=E0, K=K0, rmin=float(rt.min()), rmax=float(rt.max()),
                             Pmax_Pmin=float(a2t.max() / a2t.min()))

# 3.5 perdida fraccional por vuelta para electron y proton (M = 10 Msun)
fig, ax = plt.subplots(figsize=(7.0, 4.3))
for nm, p, ls in (("defecto", C.DEF, "--"), ("Cap. 8", C.CAP8, "-")):
    F = C.familia(p, 800)
    a2 = A2(F, p)[0]
    T = 2 * np.pi / F["Om"]                    # periodo en t (unidades M)
    dEdt = 2 / 3 * a2 * F["B"]                 # (1/m) dE/dt por eps
    frac = dEdt * T / F["E"]
    for part, mk, col in (("electrón", C.M_E, AZ), ("protón", C.M_P, RO)):
        eps, qh = C.epsilon(mk, 10)
        ax.loglog(F["r"], eps * frac, color=col, ls=ls, lw=1.8, label=f"{part}, {nm}")
        res[f"AP3_frac_{part}_{nm}"] = [float((eps * frac).min()), float((eps * frac).max())]
ax.set_xlabel(r"$r/M$"); ax.set_ylabel(r"$\Delta E_{\rm vuelta}/E$"); plano(ax)
ax.set_title(r"Energía radiada por vuelta (Larmor), $M=10\,M_\odot$", fontsize=11.5)
ax.legend(fontsize=9.5, ncol=2)
fig.tight_layout(); C.guarda(fig, "fig_ap3_por_vuelta"); plt.close(fig)

# =====================================================================  AP4
# 4.1 cinematica de la familia circular
fig, axs = plt.subplots(2, 2, figsize=(11, 7))
for nm, p, col in (("defecto", C.DEF, RO), ("Cap. 8", C.CAP8, AZ)):
    F = C.familia(p, 800)
    r = F["r"]
    axs[0, 0].loglog(r, F["gL"] - 1, color=col, lw=2, label=nm)
    axs[0, 1].semilogx(r, F["v"], color=col, lw=2, label=nm)
    axs[1, 0].semilogx(r, np.degrees(np.arccos(F["cth"])), color=col, lw=2, label=nm)
    axs[1, 1].loglog(r, 1 / abs(F["cth"]), color=col, lw=2, label=nm)
    for ax in axs.flat:
        marca_ventana(ax, p)
axs[0, 0].set_ylabel(r"$\gamma-1$"); axs[0, 1].set_ylabel(r"$v$ (observador estático)")
axs[1, 0].set_ylabel(r"$\theta_c$ [grados]"); axs[1, 1].set_ylabel(r"$\Omega_{\rm loc}/\omega_B=1/|\cos\theta_c|$")
for ax in axs[1]:
    ax.set_xlabel(r"$r/M$"); plano(ax)
axs[0, 0].legend()
fig.suptitle("Cinemática de las órbitas circulares sobre el cono de Poincaré", fontsize=12)
fig.tight_layout(); C.guarda(fig, "fig_ap4_cinematica"); plt.close(fig)


# 4.2 espectros de Schott
def schott(nmax, beta):
    """Formula de Schott con scipy. Usa int_0^x J_nu = 2 sum_k J_{nu+2k+1}(x) (serie exacta,
    converge rapido porque x = 2 n beta < 2n < orden)."""
    n = np.arange(1, nmax + 1, dtype=float)
    x = 2 * n * beta
    Jp = special.jvp(2 * n, x)
    I = np.zeros_like(x)
    for kk in range(0, 4000):
        term = special.jv(2 * n + 2 * kk + 1, x)
        I += term
        if np.all(np.abs(term) < 1e-17 * np.maximum(np.abs(I), 1e-300)) and kk > 5:
            break
    I *= 2
    return n / beta * (2 * beta**2 * Jp - (1 - beta**2) * I)


def Fsync(x):
    return x * integrate.quad(lambda s: special.kv(5 / 3, s), x, np.inf, limit=200)[0]


def Gsync(x):
    return x * special.kv(2 / 3, x)


fig, ax = plt.subplots(figsize=(7.6, 4.6))
for beta, col, nmax in ((0.3, VE, 15), (0.6, AZ, 40), (0.9, NA, 300), (0.99, RO, 900)):
    g = 1 / np.sqrt(1 - beta**2)
    Pn = schott(nmax, beta)
    tot = 2 / 3 * g**4 * beta**2
    n = np.arange(1, nmax + 1)
    ax.loglog(n, Pn / tot, "o-" if nmax < 50 else "-", ms=3, color=col, lw=1.2, label=fr"$\beta={beta}$ ($\gamma={g:.2f}$)")
    if beta >= 0.9:
        xx = n / (1.5 * g**3)
        ax.loglog(n, np.sqrt(3) / (2 * np.pi) * g * np.array([Fsync(x) for x in xx]) / tot, color=col, ls=":", lw=1.6)
    res[f"AP4_P1_frac_beta{beta}"] = float(Pn[0] / tot)
ax.plot([], [], "k:", label=r"envolvente sincrotrón $\frac{\sqrt{3}}{2\pi}\gamma F(n\omega_0/\omega_c)$")
ax.set_xlabel(r"armónico $n$"); ax.set_ylabel(r"$P_n/P_{\rm total}$"); ax.set_ylim(1e-6, 1.5)
ax.set_title("Espectro de armónicos (fórmula de Schott) del ciclotrón al sincrotrón", fontsize=11.5)
ax.legend(fontsize=9.5, loc="lower left")
fig.tight_layout(); C.guarda(fig, "fig_ap4_schott"); plt.close(fig)

# 4.3 funciones sincrotron y polarizacion
xs = np.geomspace(1e-3, 8, 300)
Fv = np.array([Fsync(x) for x in xs]); Gv = Gsync(xs)
fig, ax = plt.subplots(figsize=(7, 4.2))
ax.semilogx(xs, Fv, color="k", lw=2, label=r"$F(x)=x\int_x^\infty K_{5/3}$")
ax.semilogx(xs, Gv, color=AZ, lw=2, label=r"$G(x)=xK_{2/3}(x)$")
ax.semilogx(xs, Gv / Fv, color=RO, lw=2, ls="--", label=r"$\Pi(x)=G/F$ (polarización lineal)")
ax.axvline(0.29, color=GR, ls=":"); ax.text(0.31, 0.05, r"máx. de $F$ en $x\simeq0.29$", color=GR)
ax.set_xlabel(r"$x=\omega/\omega_c$"); ax.set_ylim(0, 1.05); ax.legend(fontsize=10)
ax.set_title("Funciones del sincrotrón (una partícula)", fontsize=11.5)
fig.tight_layout(); C.guarda(fig, "fig_ap4_FG"); plt.close(fig)
i = np.argmax(Fv); res["AP4_xmaxF"] = float(xs[i]); res["AP4_Fmax"] = float(Fv[i])

# 4.4 frecuencias observadas (M = 10 Msun)
tM = C.t_M(10)
fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.3))
for ax, (nm, p) in zip(axs, JUEGOS):
    pRN = dict(p); pRN["Qe"], pRN["Qm"] = p["Q"], 0.0
    for pp, ls, et in ((p, "-", "dión"), (pRN, "--", "RN eléctrico")):
        F = C.familia(pp, 800)
        Bs = C.B(C.r_estatico(pp), pp)
        nu1 = F["Om"] / (2 * np.pi * np.sqrt(Bs)) / tM
        nuc = 1.5 * F["gL"]**3 * nu1
        ax.loglog(F["r"], nu1, color="k", ls=ls, lw=1.8, label=r"$\nu_1$ fundamental " + et)
        ax.loglog(F["r"], nuc, color=RO, ls=ls, lw=1.8, label=r"$\nu_c=\frac{3}{2}\gamma^3\nu_1$ " + et)
        if pp is p:
            b = C.isco_osco(p)
            if b:
                cI = C.circular(b[0], p)
                res[f"AP4_nu1_ISCO_{p['Q']}"] = float(cI["Om"] / (2 * np.pi * np.sqrt(Bs)) / tM)
    marca_ventana(ax, p)
    ax.set_xlabel(r"$r/M$"); ax.set_title(nm, fontsize=12); plano(ax)
axs[0].set_ylabel(r"frecuencia en $r_s$ [Hz]  ($M=10\,M_\odot$)"); axs[0].legend(fontsize=8.8)
fig.tight_layout(); C.guarda(fig, "fig_ap4_frecuencias"); plt.close(fig)

# 4.5 espectros de lineas observados para tres orbitas (juego Cap. 8)
p = C.CAP8
Bs = C.B(C.r_estatico(p), p)
fig, ax = plt.subplots(figsize=(8, 4.6))
for rv, col in ((C.isco_osco(p)[0], VE), (3.6, AZ), (3.02, RO)):
    c = C.circular(rv, p)
    beta = c["v"]; g = c["gL"]
    nmax = int(min(max(30, 8 * 1.5 * g**3), 1500))
    Pn = schott(nmax, beta); tot = 2 / 3 * g**4 * beta**2
    a2 = p["q"]**2 * (p["Qe"]**2 / rv**4 + p["Q"]**2 * c["K"]**2 / rv**6)
    Pcov = 2 / 3 * a2 * c["B"] / Bs                         # recibido en r_s, por eps
    nu1 = c["Om"] / (2 * np.pi * np.sqrt(Bs)) / tM
    n = np.arange(1, nmax + 1)
    ax.vlines(n * nu1, 1e-30, Pn / tot * Pcov, color=col, lw=1.0 if nmax < 60 else 0.4)
    ax.plot(n * nu1, Pn / tot * Pcov, ".", color=col, ms=3, label=fr"$r={rv:.3f}$: $\gamma={g:.2f}$, $\nu_1={nu1:.0f}$ Hz")
    res[f"AP4_linea_r{rv:.3f}"] = dict(gamma=float(g), v=float(beta), nu1=float(nu1), Pcov=float(Pcov), nmax=nmax)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(1e-9, 1e-1)
ax.set_xlabel(r"$\nu$ en $r_s$ [Hz]  ($M=10\,M_\odot$)"); ax.set_ylabel(r"$P_n$ recibida $/\,(\epsilon\,m/M)$")
ax.set_title("Espectro de líneas de una carga en órbita circular (modelo local, juego Cap. 8)", fontsize=11.5)
ax.legend(fontsize=9.5)
fig.tight_layout(); C.guarda(fig, "fig_ap4_lineas"); plt.close(fig)

# 4.6 fraccion magnetica de a^2
fig, ax = plt.subplots(figsize=(7, 4.2))
for nm, p, col in (("defecto", C.DEF, RO), ("Cap. 8", C.CAP8, AZ)):
    F = C.familia(p, 800)
    a2, e1, e2, m2 = A2(F, p)
    ax.semilogx(F["r"], m2 / a2, color=col, lw=2, label=nm)
    ax.axhline(p["Qm"]**2 / p["Q"]**2, color=col, ls=":", lw=1)
    res[f"AP4_fB_max_{nm}"] = float((m2 / a2).max())
ax.text(3.2, 0.66, r"$Q_m^2/Q^2=0.64$ (límite $\gamma\to\infty$)", color=GR)
ax.set_xlabel(r"$r/M$"); ax.set_ylabel(r"$f_B=\mu^2K^2/r^2\,/\,(a^2M^2r^4)$"); ax.set_ylim(0, 0.75); plano(ax)
ax.set_title("Fracción de la potencia debida al monopolo magnético", fontsize=11.5)
ax.legend()
fig.tight_layout(); C.guarda(fig, "fig_ap4_fraccion_magnetica"); plt.close(fig)

# numeros de referencia
for nm, p in (("DEF", C.DEF), ("CAP8", C.CAP8)):
    res[f"radios_{nm}"] = dict(horizontes=[float(x) for x in C.horizontes(p)], r_ph=C.r_fotones(p),
                               r_eq=C.r_equilibrio(p), r_s=float(C.r_estatico(p)), ventana=C.isco_osco(p))
    for rv in ((6.0, 10.0, 20.0) if nm == "CAP8" else (3.0, 4.0, 5.0)):
        c = C.circular(rv, p)
        a2 = p["q"]**2 * (p["Qe"]**2 / rv**4 + p["Q"]**2 * c["K"]**2 / rv**6)
        res[f"orb_{nm}_r{rv}"] = dict(E=c["E"], K=c["K"], w=c["w"], v=c["v"], thc=float(np.degrees(np.arccos(c["cth"]))),
                                     Om=c["Om"], a2=a2, P=2 / 3 * a2, fB=p["q"]**2 * p["Qm"]**2 * c["K"]**2 / rv**6 / a2)
for part, mk in (("e", C.M_E), ("p", C.M_P)):
    eps, qh = C.epsilon(mk, 10)
    res[f"eps_{part}"] = [eps, qh]
res["tM10"] = tM
json.dump(res, open(C.os.path.join(C.RES, "ap234.json"), "w"), indent=1, default=float)
print(json.dumps(res, indent=1, default=float))
