# -*- coding: utf-8 -*-
"""Dos figuras del cap. 5, verificadas con un integrador independiente.

  cap5_proyeccion_cono  la orbita de la Fig. 4.2 en 3D y su proyeccion (rho, z) en el marco z || Jcal:
                        toda la orbita cae sobre la recta del cono (formato de Hackmann y Xu 2013, Fig. 12)
  cap5_cuatro_vistas    tres orbitas ligadas (q = -6, 0, +1) en cuatro vistas: (x, y), (x, z), curvas de
                        velocidad cero en el plano meridional y 3D (formato de Shaymatov et al. 2021, Figs. 5-6)

Verificacion independiente: las orbitas NO se obtienen de la separacion de variables. Se integran las
ecuaciones de Hamilton del superhamiltoniano completo, en tiempo propio y en el marco original (J_z != Jcal):
    H = 1/2 [ -(E - qQe/r)^2/B + B p_r^2 + p_th^2/r^2 + (J + qQm cos th)^2/(r^2 sin^2 th) ] = -m^2/2
(A_t = -Qe/r, A_phi = -Qm cos th). Despues se comprueba:
  * conservacion de H y de K^2 = p_th^2 + (J + qQm cos th)^2/sin^2 th;
  * que el vector de Poincare Jcal = L - qQm rhat es constante, con |Jcal| = sqrt(K^2 + q^2Qm^2) y J_z = J;
  * que en el marco z || Jcal todos los puntos cumplen z/r = cos(theta_c) (la recta del cono);
  * que los puntos de retorno y el avance del periastro coinciden con los de la separacion (P5, Mino);
  * que la orbita nunca sale de la region permitida E >= V_eff(r, th).
q = +2 no tiene orbitas ligadas con estos parametros (Qe = 0.48, gamma = 0.001): se usa q = +1.

Uso (desde la raiz del repositorio):
    python TesinaParte2/caps_1_2_4_5_7_apendices/python/cap5_proyeccion_vistas.py
"""
import json
import pathlib
import sys

import numpy as np
import sympy as sp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.integrate import quad, solve_ivp

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from refs_caps_comun import (B, GRAFICOS, horizontes, orbita_circular, P5, periodo_radial_mino,
                             registrar_fuentes, turning_points)

registrar_fuentes()
FALLAS = []
RES = {}


def chequeo(nombre, ok, detalle=""):
    print(("  [ok]  " if ok else "  [FALLA] ") + nombre + ("  " + detalle if detalle else ""))
    if not ok:
        FALLAS.append(nombre)


BASE = dict(M=1.0, Q=0.8, Qe=0.48, Qm=0.64, gam=0.001, m=1.0)
RH = horizontes(BASE["M"], BASE["Q"], BASE["gam"])

# --- Superhamiltoniano y ecuaciones de Hamilton (sympy -> numpy) -------------------------------
r, th, pr, pth = sp.symbols("r theta p_r p_theta")
Es, Js, qs = sp.symbols("E J q")
M, Q, Qe, Qm, gam, m = (sp.nsimplify(BASE[k]) for k in ("M", "Q", "Qe", "Qm", "gam", "m"))
Bs = 1 - 2 * M / r + Q**2 / r**2 - gam * r
H = sp.Rational(1, 2) * (-(Es - qs * Qe / r)**2 / Bs + Bs * pr**2 + pth**2 / r**2
                         + (Js + qs * Qm * sp.cos(th))**2 / (r**2 * sp.sin(th)**2))
args = (r, th, pr, pth, Es, Js, qs)
f_H = sp.lambdify(args, H)
f_dt = sp.lambdify(args, -sp.diff(H, Es))                 # dt/dtau = dH/dp_t, p_t = -E
f_dr = sp.lambdify(args, sp.diff(H, pr))
f_dth = sp.lambdify(args, sp.diff(H, pth))
f_dph = sp.lambdify(args, (Js + qs * Qm * sp.cos(th)) / (r**2 * sp.sin(th)**2))
f_dpr = sp.lambdify(args, -sp.diff(H, r))
f_dpth = sp.lambdify(args, -sp.diff(H, th))


def pozo(p, E, K, rc):
    """Los dos puntos de retorno que encierran el minimo rc de V+ (el pozo de la orbita ligada)."""
    raices = np.array(turning_points(p, E, K, RH[1] * 1.02, 0.5 * RH[2]))
    return raices[raices < rc].max(), raices[raices > rc].min()


def integrar(q, K, E, J, th0, n_rad, rc):
    """Integra n_rad periodos radiales desde el periastro (p_r = 0)."""
    p = dict(BASE, q=q)
    Kpth2 = K**2 - (J + q * BASE["Qm"] * np.cos(th0))**2 / np.sin(th0)**2
    assert Kpth2 >= 0, "theta0 fuera de la banda de libracion"
    # periodo radial en tiempo propio (de la separacion, solo para fijar la duracion)
    rp, ra = pozo(p, E, K, rc)
    r0 = rp
    c, d = (ra + rp) / 2, (ra - rp) / 2
    Ttau = 2 * quad(lambda x: (c + d * np.cos(x))**2 /
                    np.sqrt(P5(c + d * np.cos(x), p, E, K) / (d**2 * np.sin(x)**2) if 1e-9 < x < np.pi - 1e-9
                            else P5(c + d * np.cos(x + 1e-7 * (1 if x < 1 else -1)), p, E, K)
                            / (d**2 * np.sin(x + 1e-7 * (1 if x < 1 else -1))**2)),
                    0, np.pi, limit=400)[0]

    def rhs(tau, y):
        t, rr, tt, ph, ppr, ppt = y
        a = (rr, tt, ppr, ppt, E, J, q)
        return [f_dt(*a), f_dr(*a), f_dth(*a), f_dph(*a), f_dpr(*a), f_dpth(*a)]

    tau = np.linspace(0, n_rad * Ttau, 40000)
    sol = solve_ivp(rhs, [0, tau[-1]], [0, r0, th0, 0.0, 0.0, np.sqrt(Kpth2)], t_eval=tau,
                    method="DOP853", rtol=1e-12, atol=1e-12)
    return dict(tau=sol.t, t=sol.y[0], r=sol.y[1], th=sol.y[2], ph=sol.y[3], pr=sol.y[4], pth=sol.y[5],
                q=q, K=K, E=E, J=J, rp=rp, ra=ra, Ttau=Ttau, p=p, th0=th0, r0=r0)


def verificar(o, nombre):
    q, K, E, J = o["q"], o["K"], o["E"], o["J"]
    a = (o["r"], o["th"], o["pr"], o["pth"], E, J, q)
    Hv = f_H(*a)
    chequeo(nombre + ": H = -m^2/2", np.max(np.abs(Hv + 0.5)) < 1e-9, "max|H+1/2| = %.1e" % np.max(np.abs(Hv + 0.5)))
    K2 = o["pth"]**2 + (J + q * BASE["Qm"] * np.cos(o["th"]))**2 / np.sin(o["th"])**2
    chequeo(nombre + ": K constante", np.max(np.abs(K2 - K**2)) < 1e-8 * K**2)
    # vector de Poincare: L = p_th phihat - (J + qQm cos)/sin thetahat  (por unidad de masa, Mino)
    th, ph = o["th"], o["ph"]
    rh = np.array([np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)])
    thh = np.array([np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)])
    phh = np.array([-np.sin(ph), np.cos(ph), 0 * ph])
    L = o["pth"] * phh - ((J + q * BASE["Qm"] * np.cos(th)) / np.sin(th)) * thh
    Jv = L - q * BASE["Qm"] * rh
    Jcal = np.hypot(K, q * BASE["Qm"])
    chequeo(nombre + ": vector de Poincare constante", np.max(np.ptp(Jv, axis=1)) < 1e-8,
            "dispersion %.1e" % np.max(np.ptp(Jv, axis=1)))
    chequeo(nombre + ": |Jcal| y J_z", abs(np.linalg.norm(Jv[:, 0]) - Jcal) < 1e-9 and abs(Jv[2, 0] - J) < 1e-9)
    # region permitida: E >= V_eff(r, th) a lo largo de toda la orbita
    Veff = q * BASE["Qe"] / o["r"] + np.sqrt(B(o["r"], BASE["M"], BASE["Q"], BASE["gam"]) *
                                            (1 + (J + q * BASE["Qm"] * np.cos(th))**2 / (o["r"]**2 * np.sin(th)**2)))
    chequeo(nombre + ": la orbita no sale de E >= V_eff", np.min(E - Veff) > -1e-9, "min(E - V_eff) = %.1e" % np.min(E - Veff))
    chequeo(nombre + ": r entre rp y ra", o["r"].min() > o["rp"] - 1e-7 and o["r"].max() < o["ra"] + 1e-7,
            "r in [%.5f, %.5f], rp=%.5f ra=%.5f" % (o["r"].min(), o["r"].max(), o["rp"], o["ra"]))
    o.update(rhat=rh, Jv=Jv[:, 0], Jcal=Jcal, Veff=Veff)
    return o


def marco_J(o):
    """Coordenadas cartesianas en el marco con z || Jcal."""
    e3 = o["Jv"] / np.linalg.norm(o["Jv"])
    e1 = np.cross(e3, [0, 0, 1.0]); e1 /= np.linalg.norm(e1); e2 = np.cross(e3, e1)
    X = o["r"] * o["rhat"]
    return X.T @ e1, X.T @ e2, X.T @ e3


# =============================================================================================
print("Figura 1: orbita de la Fig. 4.2, proyeccion en el marco z || Jcal")
q, K, E = -6.0, 10.0, 0.905558
Jcal = np.hypot(K, q * BASE["Qm"])
cthc = -q * BASE["Qm"] / Jcal
thc = np.arccos(cthc)
J = 5.0                                    # marco original inclinado (alpha = arccos(J/Jcal) = 62.2 grados)
alpha = np.arccos(J / Jcal)
th0 = thc                                  # dentro de la banda [|thc - alpha|, thc + alpha]
p = dict(BASE, q=q)
rc1 = [c for c in orbita_circular(p, K, RH[1] * 1.01, 300, n=4000) if c[2]][0][0]
o1 = verificar(integrar(q, K, E, J, th0, 4, rc1), "Fig. 4.2")
x1, y1, z1 = marco_J(o1)
rho1 = np.hypot(x1, y1)
dev = np.max(np.abs(z1 / o1["r"] - cthc))
chequeo("todos los puntos sobre la recta z = rho cot(theta_c)", dev < 1e-8, "max|z/r - cos thc| = %.1e" % dev)
# periastros en el marco J: avance del azimut por periodo radial vs separacion (P5, Mino)
ip = [i for i in range(1, len(o1["r"]) - 1) if o1["r"][i] < o1["r"][i - 1] and o1["r"][i] <= o1["r"][i + 1]]
psi = np.unwrap(np.arctan2(y1, x1))
avance = np.diff(psi[ip]) - 2 * np.pi
Lr = periodo_radial_mino(p, E, K, o1["rp"], o1["ra"])
dpsi_sep = Jcal * Lr - 2 * np.pi
chequeo("avance del periastro = Delta psi de la separacion", np.max(np.abs(avance - dpsi_sep)) < 2e-3,
        "integrado %s vs %.5f (resolucion de la malla en tau)" % (np.round(avance, 4), dpsi_sep))
RES["fig1"] = dict(q=q, K=K, E=E, J_original=J, thetac_deg=np.degrees(thc), alpha_deg=np.degrees(alpha),
                   rp=o1["rp"], ra=o1["ra"], dev_recta=dev, avance=avance.tolist(), dpsi_separacion=dpsi_sep)

fig = plt.figure(figsize=(11.4, 5.0))
ax = fig.add_subplot(1, 2, 1, projection="3d")
ax.plot(x1, y1, z1, color="C0", lw=0.9)
uu, vv = np.meshgrid(np.linspace(0, 2 * np.pi, 40), np.linspace(0, np.pi, 20))
rplus = RH[1]
ax.plot_surface(rplus * np.cos(uu) * np.sin(vv), rplus * np.sin(uu) * np.sin(vv), rplus * np.cos(vv), color="k")
ax.plot([0, 0], [0, 0], [0, 18], color="k", lw=1.0)
ax.text(0, 0, 19, r"$\vec{\mathcal{J}}$")
ax.set_xlabel(r"$x$"); ax.set_ylabel(r"$y$"); ax.set_zlabel(r"$z$")
ax.set_box_aspect((1, 1, 0.6)); ax.grid(False)
ax.xaxis.pane.fill = ax.yaxis.pane.fill = ax.zaxis.pane.fill = False
ax.view_init(elev=20, azim=-55)
ax.set_title(r"(a) Órbita ligada en el marco $\hat z\parallel\vec{\mathcal{J}}$")

ax2 = fig.add_subplot(1, 2, 2)
s = np.linspace(0, 32, 2)
ax2.plot(s * np.sin(thc), s * np.cos(thc), color="k", ls=":", lw=1.4,
         label=r"cono $z=\rho\cot\theta_c$, $\theta_c=%.1f^\circ$" % np.degrees(thc))
ax2.plot(rho1, z1, color="C0", lw=2.2, solid_capstyle="round", label="órbita integrada")
ax2.add_patch(plt.Circle((0, 0), rplus, color="k"))
for rr_, lab in ((o1["rp"], r"$r_p$"), (o1["ra"], r"$r_a$")):
    tt = np.linspace(0, np.pi, 200)
    ax2.plot(rr_ * np.sin(tt), rr_ * np.cos(tt), color="0.6", lw=0.7, ls="--")
    ax2.text(rr_ * np.sin(1.64) - 0.4, rr_ * np.cos(1.64), lab, color="0.4", ha="right", va="top")
ax2.set_xlim(0, 32); ax2.set_ylim(-4, 30); ax2.set_aspect("equal")
ax2.set_xlabel(r"$\rho=\sqrt{x^2+y^2}$"); ax2.set_ylabel(r"$z$")
ax2.set_title(r"(b) Proyección $(\rho,z)$: toda la órbita cae sobre una recta")
ax2.legend(frameon=False, loc="upper left")
fig.text(0.5, -0.01, "Con rotación, esta recta se abre en una banda (ver cap. 10).", ha="center",
         fontsize=11, style="italic")
fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(GRAFICOS / f"cap5_proyeccion_cono.{ext}", bbox_inches="tight")
plt.close(fig)
print("escrita cap5_proyeccion_cono")

# =============================================================================================
print("Figura 2: cuatro vistas para q = -6, 0, +1")
casos = []
for q, K, E, nrad in ((-6.0, 10.0, 0.905558, 4), (0.0, 3.7, 0.9535, 5), (1.0, 2.6, 0.9700, 5)):
    p = dict(BASE, q=q)
    circ = [c for c in orbita_circular(p, K, RH[1] * 1.01, 300, n=4000) if c[2]][0]
    Jcal = np.hypot(K, q * BASE["Qm"])
    J = 0.55 * Jcal
    thc = np.arccos(-q * BASE["Qm"] / Jcal)
    th0 = thc                                   # centro de la banda de libracion
    o = verificar(integrar(q, K, E, J, th0, nrad, circ[0]), "q=%g" % q)
    o["rc"], o["Ec"] = circ[0], circ[1]
    chequeo("q=%g: E entre E_c y la barrera, orbita ligada" % q, circ[1] < E and o["ra"] < 100)
    al = np.arccos(J / Jcal)
    o["th12"] = (abs(thc - al), min(thc + al, np.pi))
    chequeo("q=%g: theta dentro de la banda [th1, th2]" % q,
            o["th"].min() > o["th12"][0] - 1e-7 and o["th"].max() < o["th12"][1] + 1e-7,
            "theta in [%.3f, %.3f] grados, banda [%.3f, %.3f]" % tuple(np.degrees([o["th"].min(), o["th"].max(), *o["th12"]])))
    # extension de la componente de {E >= V_eff(r, th)} que contiene a la orbita (puede llegar a r_++)
    rg = np.geomspace(RH[1] * 1.001, RH[2] * 0.999, 3000); tg = np.linspace(1e-3, np.pi - 1e-3, 600)
    Rg, Tg = np.meshgrid(rg, tg)
    Vg = q * BASE["Qe"] / Rg + np.sqrt(B(Rg, BASE["M"], BASE["Q"], BASE["gam"]) *
                                      (1 + (J + q * BASE["Qm"] * np.cos(Tg))**2 / (Rg**2 * np.sin(Tg)**2)))
    from scipy import ndimage
    lab_, _ = ndimage.label(Vg <= E)
    comp = lab_[np.argmin(abs(tg - thc)), np.argmin(abs(rg - 0.5 * (o["rp"] + o["ra"])))]
    o["r_bolsillo"] = Rg[lab_ == comp].max()
    print("     region E >= V_eff de q=%g: llega hasta r = %.1f (r_++ = %.1f)" % (q, o["r_bolsillo"], RH[2]))
    casos.append(o)
    RES["vistas_q%g" % q] = dict(q=q, K=K, E=E, J=J, r0=o["r0"], theta0_deg=np.degrees(th0), rp=o["rp"], ra=o["ra"],
                                rc=circ[0], Ec=circ[1], min_E_menos_Veff=float(np.min(E - o["Veff"])),
                                theta_banda_deg=np.degrees(o["th12"]).tolist(), region_Veff_hasta_r=o["r_bolsillo"])

fig = plt.figure(figsize=(15.5, 11.6))
for i, o in enumerate(casos):
    X = o["r"] * o["rhat"]
    x, y, z = X
    R = 1.15 * o["ra"]
    lab = (r"$q=%g$, $K=%g$, $E=%.5g$" "\n" r"$r_0=%.3f$, $\theta_0=%.1f^\circ$"
           % (o["q"], o["K"], o["E"], o["r0"], np.degrees(o["th0"])))
    a1 = fig.add_subplot(3, 4, 4 * i + 1)
    a1.plot(x, y, color="C0", lw=0.7); a1.add_patch(plt.Circle((0, 0), RH[1], color="k"))
    a1.set_aspect("equal"); a1.set_xlim(-R, R); a1.set_ylim(-R, R)
    a1.set_xlabel(r"$x$"); a1.set_ylabel(r"$y$")
    a1.text(0.02, 0.98, lab, transform=a1.transAxes, va="top", fontsize=9.5,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.85))
    a2 = fig.add_subplot(3, 4, 4 * i + 2)
    a2.plot(x, z, color="C0", lw=0.7); a2.add_patch(plt.Circle((0, 0), RH[1], color="k"))
    a2.set_aspect("equal"); a2.set_xlim(-R, R); a2.set_ylim(-R, R)
    a2.set_xlabel(r"$x$"); a2.set_ylabel(r"$z$")
    # curvas de velocidad cero en el plano meridional (rho, z), marco original
    a3 = fig.add_subplot(3, 4, 4 * i + 3)
    R3 = 1.1 * min(o["r_bolsillo"], 2.5 * o["ra"])
    rr_ = np.linspace(RH[1] * 1.0005, 1.5 * R3, 700)
    tt_ = np.linspace(1e-3, np.pi - 1e-3, 700)
    RR, TT = np.meshgrid(rr_, tt_)
    Vm = o["q"] * BASE["Qe"] / RR + np.sqrt(B(RR, BASE["M"], BASE["Q"], BASE["gam"]) *
                                            (1 + (o["J"] + o["q"] * BASE["Qm"] * np.cos(TT))**2 / (RR**2 * np.sin(TT)**2)))
    a3.contourf(RR * np.sin(TT), RR * np.cos(TT), (Vm <= o["E"]).astype(float), levels=[0.5, 1.5], colors=["#dce9f5"])
    a3.contour(RR * np.sin(TT), RR * np.cos(TT), Vm, levels=[o["E"]], colors="k", linewidths=1.0)
    a3.plot(o["r"] * np.sin(o["th"]), o["r"] * np.cos(o["th"]), color="C0", lw=0.5)
    a3.add_patch(plt.Circle((0, 0), RH[1], color="k"))
    # region que permite la separacion (K): rp <= r <= ra, th1 <= th <= th2
    t1, t2 = o["th12"]; tb = np.linspace(t1, t2, 200)
    caja = np.concatenate([np.c_[o["rp"] * np.sin(tb), o["rp"] * np.cos(tb)],
                           np.c_[o["ra"] * np.sin(tb[::-1]), o["ra"] * np.cos(tb[::-1])]])
    a3.plot(*np.vstack([caja, caja[:1]]).T, color="C3", ls=":", lw=1.1)
    a3.set_aspect("equal"); a3.set_xlim(0, R3); a3.set_ylim(-R3, R3)
    a3.set_xlabel(r"$\rho=r\sin\theta$"); a3.set_ylabel(r"$z=r\cos\theta$")
    a4 = fig.add_subplot(3, 4, 4 * i + 4, projection="3d")
    a4.plot(x, y, z, color="C0", lw=0.6)
    a4.plot_surface(RH[1] * np.cos(uu) * np.sin(vv), RH[1] * np.sin(uu) * np.sin(vv), RH[1] * np.cos(vv), color="k")
    e3 = o["Jv"] / o["Jcal"]
    a4.plot([0, 0.9 * R * e3[0]], [0, 0.9 * R * e3[1]], [0, 0.9 * R * e3[2]], color="k", lw=1.0)
    a4.set_xlim(-R, R); a4.set_ylim(-R, R); a4.set_zlim(-R, R); a4.set_box_aspect((1, 1, 1), zoom=1.15)
    a4.grid(False); a4.xaxis.pane.fill = a4.yaxis.pane.fill = a4.zaxis.pane.fill = False
    a4.set_xlabel(r"$x$"); a4.set_ylabel(r"$y$"); a4.set_zlabel(r"$z$")
    if i == 0:
        a1.set_title(r"$(x,y)$"); a2.set_title(r"$(x,z)$")
        a3.set_title(r"Velocidad cero: $V_{\rm eff}(r,\theta)=E$")
        a4.set_title("3D")
leg = [Line2D([], [], color="k", lw=1.0, label=r"$V_{\rm eff}(r,\theta)=E$"),
       Line2D([], [], color="C3", ls=":", lw=1.0, label=r"$r_p\leq r\leq r_a$, $\theta_1\leq\theta\leq\theta_2$ (región que permite $K$)"),
       Line2D([], [], color="C0", lw=1.0, label="órbita integrada")]
fig.legend(handles=leg, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.005))
fig.tight_layout(rect=(0, 0.025, 1, 1))
for ext in ("pdf", "png"):
    fig.savefig(GRAFICOS / f"cap5_cuatro_vistas.{ext}", bbox_inches="tight")
plt.close(fig)
print("escrita cap5_cuatro_vistas")

salida = pathlib.Path(__file__).with_name("cap5_proyeccion_vistas_resultados.json")
salida.write_text(json.dumps(RES, indent=1, default=float), encoding="utf-8")
print("fallas:", len(FALLAS), FALLAS)
sys.exit(1 if FALLAS else 0)
