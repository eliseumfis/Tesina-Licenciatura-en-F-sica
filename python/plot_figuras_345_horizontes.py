#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figuras 3, 4 y 5 de "procedimiento_orbitas_generales_3" -- CON LOS
HORIZONTES DIBUJADOS -- en un solo script pedagogico, autocontenido
(no depende de orbitas_generales_common.py: todas las formulas que usa
estan aca mismo, comentadas).

QUE HACE ESTE SCRIPT
---------------------
Genera 3 figuras (PNG + PDF) del movimiento de una particula cargada
masiva alrededor de un agujero negro de Reissner-Nordstrom dionico
rodeado de quintaesencia:

  Figura 3 (trayectorias_xy):  las 4 trayectorias proyectadas (x,y) para
      los 4 regimenes de orbita radial: (a) rebote/ligada, (b) dispersion,
      (c) marginal/critica, (d) captura.
  Figura 4 (cono_3d):          la trayectoria 3D completa (x,y,z) del
      regimen marginal, mostrando la nutacion en theta sobre el cono de
      Poincare mientras r(lambda) merodea cerca de r_U.
  Figura 5 (ofk_osk_cofk_cosk): los 4 analogos fotonicos OFK/OSK/COFK/COSK
      (Cap. 7.2 de la tesina, limite m->0), en 4 paneles (x,y).

En TODOS los paneles de las 3 figuras se dibuja, como minimo, el
horizonte de Cauchy r_- (linea punteada) y el horizonte de eventos r_+
(linea a trazos). El horizonte cosmologico r_++ (linea guion-punto) se
agrega automaticamente SOLO en los paneles cuyo rango visible en r llega
lo bastante lejos como para que se vea con sentido (paneles zoomeados
cerca de r_U, como el regimen marginal o COFK/COSK, lo omiten porque
r_++ queda muy por fuera de esa escala) -- ver la funcion
'draw_horizons_2d' y el parametro 'show_cosmological' de cada llamada,
que podes forzar a True/False a mano si preferis otro criterio.

COMO USARLO
-----------
    python3 plot_figuras_345_horizontes.py

No requiere argumentos. Escribe 6 archivos (3 figuras x {.png,.pdf}) en
la carpeta 'gráficos/' del proyecto (hermana de 'python/'), CON LOS
MISMOS NOMBRES que las figuras originales -- las reemplaza. Cambia
OUT_DIR (Seccion 1) si preferis otra carpeta de salida.

COMO CAMBIAR LOS PARAMETROS
----------------------------
Todos los parametros fisicos (masa y cargas del agujero negro, parametro
de quintaesencia, masa/carga de la particula, constantes de movimiento
K y J) estan agrupados en la Seccion 1, mas abajo, con un comentario al
lado de cada uno. Los valores de energia E usados para cada regimen de
cada figura estan agrupados justo despues, en la Seccion 1b, tambien
comentados; podes cambiarlos ahi sin tocar el resto del codigo.

Si cambias K o J, revisa que E_U(K) (calculada automaticamente en la
Seccion 3) siga dentro de un rango fisico razonable para los E que
elegiste en la Seccion 1b (E<E_U para (a)/(b)/OFK/OSK, E=E_U para (c)/
COFK/COSK, E>E_U para (d)); el script no valida esto por vos.

CONVENCION NUMERICA (por que se resuelve una EDO de 2do orden)
-----------------------------------------------------------------
La ecuacion radial es (dr/dlambda)^2 = P5(r) (lambda = tiempo de Mino).
En vez de integrar r' = +-sqrt(P5(r)) (que tiene un signo ambiguo justo
en los puntos de retorno, donde P5(r)=0), se deriva una vez mas y se
integra la EDO de 2do orden equivalente r'' = P5'(r)/2, que no tiene esa
ambiguedad y es el patron numerico ya validado en todo este proyecto.

Todas las formulas (P5(r), Veff(r,K), r_U(K)/E_U(K), theta(lambda),
phi(lambda) por cuadratura) fueron verificadas numericamente en
python/verificacion_orbitas_generales.py antes de usarse aqui; este
script solo las reutiliza y les agrega los horizontes.
"""
import os
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy import optimize
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401  (habilita projection="3d")

# ======================================================================
# SECCION 1 -- parametros fisicos (cambialos aca)
# ======================================================================
M   = 1.0    # masa del agujero negro
Q   = 0.8    # carga total del agujero negro: Q^2 = Qe^2 + Qm^2
gam = 0.05   # parametro de quintaesencia (densidad de quintaesencia, w_q=-2/3)
Qe  = 0.48   # carga electrica del agujero negro
Qm  = 0.64   # carga magnetica del agujero negro
m   = 1.0    # masa de la particula de prueba
q   = 0.5    # carga electrica de la particula de prueba
K   = 4.0    # constante de Carter generalizada (magnitud del momento angular |L|)
J   = 3.0    # momento angular azimutal canonico, Pi_phi

assert abs(Qe**2 + Qm**2 - Q**2) < 1e-12, "Qe^2+Qm^2 debe ser igual a Q^2"

# ------------------------------------------------------------------
# SECCION 1b -- energias de referencia por regimen (cambialas aca)
# ------------------------------------------------------------------
E_REBOTE_DISPERSION = 0.80    # (a) rebote/ligada  y  (b) dispersion: mismo E, dos ramas de P5
E_CAPTURA           = 0.96    # (d) captura (debe ser mayor que E_U(K), ver Seccion 3)
EPS_MARGINAL        = 1e-9    # (c)/COFK/COSK: E = E_U*(1-EPS_MARGINAL), que tan cerca de E_U
E_LIST_OFK_OSK      = [0.70, 0.78, 0.83, 0.86]      # curva de energias para los paneles OFK/OSK
EPS_LIST_COFK_COSK  = [1e-4, 1e-6, 1e-8, 1e-10]     # curva de epsilons para los paneles COFK/COSK

# carpeta de salida: la carpeta "graficos/" del proyecto (hermana de
# "python/", un nivel arriba de este script), con los MISMOS nombres de
# archivo que las figuras originales -- las reemplaza por la version con
# horizontes. Cambia esta linea si preferis otra carpeta de salida.
OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "gráficos")

# ======================================================================
# SECCION 2 -- estilo grafico del proyecto (fuente EB Garamond, sin
# grillas, mathtext sin tocar)
# ======================================================================
def setup_fonts():
    import matplotlib.font_manager as fm
    _here = os.path.dirname(os.path.abspath(__file__))
    _candidates = (
        # fuentes empaquetadas junto al script (funciona en cualquier
        # maquina donde este repo se clone/copie, PC del usuario incluida)
        os.path.join(_here, "fonts", "EBGaramond-Regular.ttf"),
        os.path.join(_here, "fonts", "EBGaramond-Italic.ttf"),
        os.path.join(_here, "fonts", "EBGaramond-Bold.ttf"),
        # fallback: entorno cloud de Claude, si existe
        "/home/claude/.fonts/EBGaramond-Variable.ttf",
        "/home/claude/.fonts/EBGaramond-Italic-Variable.ttf",
    )
    found_any = False
    for _path in _candidates:
        try:
            fm.fontManager.addfont(_path)
            found_any = True
        except FileNotFoundError:
            pass
    if not found_any:
        print("[aviso] No se encontro la fuente EB Garamond (se busco en "
              f"'{os.path.join(_here, 'fonts')}' y en el entorno cloud). "
              "Las figuras se generaran con la fuente por defecto de "
              "matplotlib. Para usar Garamond: copia los .ttf de EB "
              "Garamond a la carpeta 'fonts/' junto a este script.")


setup_fonts()
mpl.rcParams.update({"font.size": 11.5, "figure.dpi": 150, "font.family": "EB Garamond"})

# ======================================================================
# SECCION 3 -- fisica: B(r), horizontes, P5(r), Veff(r,K), r_U(K)/E_U(K),
# theta(lambda), phi(lambda) por cuadratura. Ya verificadas en
# python/verificacion_orbitas_generales.py; aca solo se reutilizan.
# ======================================================================
def B(r):
    """Funcion metrica B(r) = 1 - 2M/r + Q^2/r^2 - gamma r."""
    return 1 - 2*M/r + Q**2/r**2 - gam*r


# Horizontes: raices de B(r)=0, equivalentemente de -gamma r^3+r^2-2Mr+Q^2=0.
# Hay hasta 3 raices reales positivas: r_- (Cauchy), r_+ (eventos),
# r_++ (cosmologico de quintaesencia), con r_- < r_+ < r_++.
_horiz = np.roots([-gam, 1, -2*M, Q**2])
r_minus, r_plus, r_pp = sorted(_horiz[np.abs(_horiz.imag) < 1e-9].real)
print(f"Horizontes: r_- (Cauchy) = {r_minus:.6f}   r_+ (eventos) = {r_plus:.6f}   "
      f"r_++ (cosmologico) = {r_pp:.6f}")


def P5_coeffs(E, Kv=K):
    """Coeficientes [a5..a0] del polinomio radial P5(r), con
    (dr/dlambda)^2 = P5(r) (ec. 7.7/7.71-7.77 de la tesina)."""
    a5 = m**2*gam
    a4 = E**2 - m**2
    a3 = 2*m**2*M + Kv**2*gam - 2*E*q*Qe
    a2 = q**2*Qe**2 - m**2*Q**2 - Kv**2
    a1 = 2*M*Kv**2
    a0 = -Kv**2*Q**2
    return [a5, a4, a3, a2, a1, a0]


def P5(r, E, Kv=K):
    a5, a4, a3, a2, a1, a0 = P5_coeffs(E, Kv)
    return a5*r**5 + a4*r**4 + a3*r**3 + a2*r**2 + a1*r + a0


def P5p(r, E, Kv=K):
    """Derivada P5'(r); se usa en la EDO de 2do orden r''=P5'(r)/2."""
    a5, a4, a3, a2, a1, a0 = P5_coeffs(E, Kv)
    return 5*a5*r**4 + 4*a4*r**3 + 3*a3*r**2 + 2*a2*r + a1


def real_roots(E, Kv=K):
    r_ = np.roots(P5_coeffs(E, Kv))
    return np.sort(r_[np.abs(r_.imag) < 1e-6].real)


def Veff(r, Kv=K):
    """Potencial efectivo generalizado V_eff(r,K) = qQe/r + sqrt(B(r)(m^2+K^2/r^2))."""
    f = B(r)*(m**2 + Kv**2/r**2)
    return q*Qe/r + np.sqrt(np.maximum(f, 0.0))


def r_U_E_U(Kv=K):
    """Maximo de V_eff en (r_+, r_++): la barrera r_U(K), E_U(K)."""
    res = optimize.minimize_scalar(lambda r: -Veff(r, Kv), bounds=(r_plus*1.0001, r_pp*0.9999),
                                    method="bounded", options={"xatol": 1e-14})
    return res.x, Veff(res.x, Kv)


R_U, E_U = r_U_E_U(K)
print(f"Barrera del potencial efectivo: r_U(K={K:.0f}) = {R_U:.6f}   E_U(K={K:.0f}) = {E_U:.6f}")

# Cono de Poincare: theta(lambda) (ec. 5.16) y phi(lambda) por cuadratura
# acumulada de dphi/dlambda (robusto en lambda-rangos largos; evita el
# problema de rama de tan(psi/2) cada pi de la forma cerrada ec. 6.14).
Jcal = np.sqrt(K**2 + q**2*Qm**2)
xi0 = -q*Qm*J/Jcal**2
Acal = K*np.sqrt(Jcal**2 - J**2)/Jcal**2


def theta_of_lambda(lam, lam0=0.0):
    xi = xi0 + Acal*np.cos(Jcal*(lam - lam0))
    return np.arccos(np.clip(xi, -1, 1)), xi


def phi_of_lambda_quadrature(lam, lam0=0.0):
    th, xi = theta_of_lambda(lam, lam0)
    u = J + q*Qm*xi
    dphidlam = u/(1 - xi**2)
    phi = np.concatenate([[0.0], cumulative_trapezoid(dphidlam, lam)])
    return phi, dphidlam


def integrate_case(E, r0, rdot0, lam_max, event=None, max_step=0.008, n=9000):
    """Integra la EDO de 2do orden r''=P5'(r)/2 con condicion inicial
    (r0, rdot0), opcionalmente cortando en un evento (StopIntegration-like)."""
    def rhs(lam, y):
        return [y[1], 0.5*P5p(y[0], E)]
    kw = {"events": event} if event is not None else {}
    sol = solve_ivp(rhs, [0, lam_max], [r0, rdot0], max_step=max_step, rtol=1e-12,
                     atol=1e-14, dense_output=True, **kw)
    t_end = sol.t_events[0][0] if (event is not None and len(sol.t_events[0])) else sol.t[-1]
    lam = np.linspace(0, t_end, n)
    y = sol.sol(lam)
    return lam, y[0]


# ======================================================================
# SECCION 4 -- horizontes: helper 2D (circulos) y helper 3D (esferas)
# ======================================================================
# Estilos fijos para que las 3 figuras usen siempre la misma convencion
# visual de horizontes (asi se leen igual en todo el documento):
_HORIZON_STYLE = {
    "r_minus": dict(color="0.45", ls=":",   lw=1.0, label=r"$r_-$ (Cauchy)"),
    "r_plus":  dict(color="0.45", ls="--",  lw=1.0, label=r"$r_+$ (eventos)"),
    "r_pp":    dict(color="0.45", ls="-.",  lw=1.0, label=r"$r_{++}$ (cosmológico)"),
}


def draw_horizons_2d(ax, r_lim, show_cosmological=None):
    """Dibuja los horizontes como circulos centrados en el origen sobre
    el plano de proyeccion (x,y). SIEMPRE dibuja r_- (Cauchy) y r_+
    (eventos). r_++ (cosmologico) se dibuja solo si:
      - show_cosmological=True (forzado), o
      - show_cosmological=None (por defecto) Y r_++ entra en el rango
        visible del panel (r_lim) con margen -- si el panel esta
        zoomeado cerca de r_U, r_++ quedaria muy lejos y se omite.
    Tambien fija aspecto 1:1 y los limites (-r_lim,r_lim) en x e y.
    """
    if show_cosmological is None:
        show_cosmological = r_pp <= 1.05*r_lim
    th = np.linspace(0, 2*np.pi, 300)
    ax.plot(r_minus*np.cos(th), r_minus*np.sin(th), zorder=1, **_HORIZON_STYLE["r_minus"])
    ax.plot(r_plus*np.cos(th), r_plus*np.sin(th), zorder=1, **_HORIZON_STYLE["r_plus"])
    if show_cosmological:
        ax.plot(r_pp*np.cos(th), r_pp*np.sin(th), zorder=1, **_HORIZON_STYLE["r_pp"])
    ax.set_aspect("equal")
    ax.set_xlim(-r_lim, r_lim)
    ax.set_ylim(-r_lim, r_lim)


def draw_horizon_sphere(ax, radius, color, alpha=0.10, n=40):
    """Dibuja una esfera de radio 'radius' centrada en el origen (para
    los horizontes en la figura 3D). Se usa una superficie translucida
    en vez de una linea, porque en 3D un circulo no comunica bien que es
    una superficie esferica completa."""
    u = np.linspace(0, 2*np.pi, n)
    v = np.linspace(0, np.pi, n)
    xs = radius*np.outer(np.cos(u), np.sin(v))
    ys = radius*np.outer(np.sin(u), np.sin(v))
    zs = radius*np.outer(np.ones_like(u), np.cos(v))
    ax.plot_surface(xs, ys, zs, color=color, alpha=alpha, linewidth=0, shade=True, zorder=0)


def add_horizon_legend(fig, keys=("r_minus", "r_plus", "r_pp"), **kwargs):
    """Agrega al pie de la figura una leyenda comun con los estilos de
    linea de cada horizonte (en vez de repetirla en cada panel)."""
    handles = [Line2D([0], [0], **_HORIZON_STYLE[k]) for k in keys]
    labels = [_HORIZON_STYLE[k]["label"] for k in keys]
    fig.legend(handles, labels, loc="lower center", ncol=len(keys), frameon=False,
               fontsize=10.5, **kwargs)


os.makedirs(OUT_DIR, exist_ok=True)


def _save(fig, name):
    png = os.path.join(OUT_DIR, f"{name}.png")
    pdf = os.path.join(OUT_DIR, f"{name}.pdf")
    fig.savefig(png, bbox_inches="tight")
    fig.savefig(pdf, bbox_inches="tight")
    print("guardado:", png)
    print("guardado:", pdf)


# ======================================================================
# FIGURA 3 -- trayectorias proyectadas (x,y) para los 4 regimenes
# ======================================================================
def make_figura3():
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 12.4))

    # (a) rebote/ligada: rama interior de P5 (dos raices menores)
    E_a = E_REBOTE_DISPERSION
    roots_a = real_roots(E_a)
    lam_a, r_a = integrate_case(E_a, roots_a[0], 0.0, 60.0)
    phi_a, _ = phi_of_lambda_quadrature(lam_a)
    x_a, y_a = r_a*np.cos(phi_a), r_a*np.sin(phi_a)
    ax = axes[0, 0]
    ax.plot(x_a, y_a, color="#1f77b4", lw=0.85)
    draw_horizons_2d(ax, 1.15*roots_a[1])
    ax.set_title(rf"(a) Rebote/ligada ($E={E_a}$)" "\n" r"varios ciclos radiales + precesión",
                 fontsize=11.8)

    # (b) dispersion/flyby: rama exterior, llega hasta cerca de r_++ y vuelve
    r_ret = roots_a[2]
    r_far = 0.97*r_pp
    lam_half, r_half = integrate_case(E_a, r_ret, 0.0, 40.0,
                                       event=(lambda lam, y: y[0]-r_far), n=6000)
    lam_b = np.concatenate([-lam_half[::-1], lam_half[1:]])
    r_b = np.concatenate([r_half[::-1], r_half[1:]])
    phi_b, _ = phi_of_lambda_quadrature(lam_b, lam0=lam_b[0])
    x_b, y_b = r_b*np.cos(phi_b), r_b*np.sin(phi_b)
    ax = axes[0, 1]
    ax.plot(x_b, y_b, color="#9467bd", lw=1.0)
    draw_horizons_2d(ax, 1.05*r_pp)
    ax.set_title(rf"(b) Dispersión/flyby ($E={E_a}$, rama exterior)" "\n"
                 r"llega desde $r_{++}$, rebota en $e_1$, regresa", fontsize=11.8)

    # (c) marginal/critica: E muy cerca de E_U, espiral con varias vueltas cerca de r_U
    E_c = E_U*(1 - EPS_MARGINAL)
    roots_c = real_roots(E_c)
    r_in_c = roots_c[roots_c > r_plus][0]
    lam_c, r_c = integrate_case(E_c, r_in_c, 0.0, 25.0, max_step=0.003, n=12000)
    phi_c, _ = phi_of_lambda_quadrature(lam_c)
    x_c, y_c = r_c*np.cos(phi_c), r_c*np.sin(phi_c)
    ax = axes[1, 0]
    ax.plot(x_c, y_c, color="#d62728", lw=0.55)
    circ = np.linspace(0, 2*np.pi, 200)
    ax.plot(R_U*np.cos(circ), R_U*np.sin(circ), color="0.55", lw=0.9, ls=(0, (1, 1)),
            label=r"$r_U$")
    draw_horizons_2d(ax, 3.6, show_cosmological=False)  # r_++ queda muy lejos de esta escala
    ax.set_title(rf"(c) Marginal/crítica ($E\approx E_U={E_U:.4f}$)" "\n"
                 r"espiral con varias vueltas cerca de $r_U$", fontsize=11.8)
    ax.legend(fontsize=8.5, loc="upper right", framealpha=0.9)

    # (d) captura: arranca justo fuera de r_+ y cruza hasta r_++
    E_d = E_CAPTURA
    r0_d = r_plus*1.0005
    rdot0_d = np.sqrt(P5(r0_d, E_d))
    lam_d, r_d = integrate_case(E_d, r0_d, rdot0_d, 200.0,
                                 event=(lambda lam, y: y[0]-r_pp*0.999), n=9000)
    phi_d, _ = phi_of_lambda_quadrature(lam_d)
    x_d, y_d = r_d*np.cos(phi_d), r_d*np.sin(phi_d)
    ax = axes[1, 1]
    ax.plot(x_d, y_d, color="#2ca02c", lw=0.85)
    draw_horizons_2d(ax, 1.05*r_pp)
    ax.set_title(rf"(d) Captura ($E={E_d}$)" "\n" r"cruce $r_+\to r_{++}$ con precesión",
                 fontsize=11.8)

    for ax in axes.flat:
        ax.set_xlabel("x")
        ax.set_ylabel("y")

    fig.suptitle(
        r"Trayectorias proyectadas $(x,y)=(r\cos\varphi,r\sin\varphi)$ — $\varphi(\lambda)$"
        " por cuadratura acumulada"
        "\n" rf"($M={M},Q={Q},\gamma={gam},m={m},q={q},K={K:.0f},J={J:.0f}$)",
        fontsize=14.2, y=1.01)
    add_horizon_legend(fig, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=[0, 0.03, 1, 0.965])
    _save(fig, "orbitas_generales_trayectorias_xy")
    plt.close(fig)


# ======================================================================
# FIGURA 4 -- trayectoria 3D completa (regimen marginal)
# ======================================================================
def make_figura4():
    E_c = E_U*(1 - EPS_MARGINAL)
    roots_c = real_roots(E_c)
    r_in_c = roots_c[roots_c > r_plus][0]

    def rhs(lam, y):
        return [y[1], 0.5*P5p(y[0], E_c)]

    sol = solve_ivp(rhs, [0, 25.0], [r_in_c, 0.0], max_step=0.003, rtol=1e-12, atol=1e-14,
                     dense_output=True)
    lam = np.linspace(0, sol.t[-1], 20000)
    r_lam = sol.sol(lam)[0]
    diff = np.max(np.abs(sol.sol(lam)[1]**2 - P5(r_lam, E_c)))
    print(f"[Figura 4] verificacion (dr/dlambda)^2=P5(r): diff max = {diff:.3e}")

    th_lam, xi_lam = theta_of_lambda(lam)
    phi_lam, _ = phi_of_lambda_quadrature(lam)
    print(f"[Figura 4] theta oscila entre {th_lam.min()*180/np.pi:.4f} y "
          f"{th_lam.max()*180/np.pi:.4f} grados")

    x_ = r_lam*np.sin(th_lam)*np.cos(phi_lam)
    y_ = r_lam*np.sin(th_lam)*np.sin(phi_lam)
    z_ = r_lam*np.cos(th_lam)

    fig = plt.figure(figsize=(9.8, 9.2))
    ax = fig.add_subplot(111, projection="3d")

    # conos limite theta_min, theta_max de la nutacion (alrededor de z)
    hcone = 1.05*r_lam.max()
    u = np.linspace(0, 2*np.pi, 220)
    for th_lim, col, ls in [(th_lam.min(), "#9ecae1", "-"), (th_lam.max(), "#fdae6b", "--")]:
        rim = np.stack([hcone*np.sin(th_lim)*np.cos(u), hcone*np.sin(th_lim)*np.sin(u),
                         hcone*np.cos(th_lim)*np.ones_like(u)], axis=1)
        ax.plot(rim[:, 0], rim[:, 1], rim[:, 2], color=col, lw=1.2, alpha=0.85, ls=ls)
        for uu in np.linspace(0, 2*np.pi, 16, endpoint=False):
            p = np.array([hcone*np.sin(th_lim)*np.cos(uu), hcone*np.sin(th_lim)*np.sin(uu),
                          hcone*np.cos(th_lim)])
            ax.plot([0, p[0]], [0, p[1]], [0, p[2]], color=col, lw=0.4, alpha=0.4)

    # --- horizontes, como esferas translucidas: SIEMPRE r_- y r_+. El
    # horizonte cosmologico r_++ (~17.8) queda muy por fuera de la
    # escala de este regimen (que merodea cerca de r_U~3), asi que se
    # omite por defecto -- cambia SHOW_R_PP_SPHERE a True si tu propio
    # regimen (otros K/J/E) llega a explorar radios mas grandes.
    SHOW_R_PP_SPHERE = False
    draw_horizon_sphere(ax, r_minus, color="#8c564b", alpha=0.20)
    draw_horizon_sphere(ax, r_plus, color="#7f7f7f", alpha=0.14)
    if SHOW_R_PP_SPHERE:
        draw_horizon_sphere(ax, r_pp, color="#bcbd22", alpha=0.06)

    ax.plot(x_, y_, z_, color="#d62728", lw=0.6, alpha=0.9)
    ax.scatter([x_[0]], [y_[0]], [z_[0]], color="black", s=25, zorder=6)
    ax.plot([0, 0], [0, 0], [0, hcone*1.1], color="0.4", lw=1.0, ls=":")
    ax.text(0, 0, hcone*1.16, r"$\hat z$", color="0.3", fontsize=11, ha="center")

    ax.set_box_aspect((1, 1, 1))
    lim = hcone*1.05
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(-lim, lim)
    ax.set_axis_off()
    ax.view_init(elev=20, azim=42)

    legend_handles = [
        Line2D([0], [0], color="#9ecae1", lw=1.2, label=r"cono $\theta_{\min}$"),
        Line2D([0], [0], color="#fdae6b", lw=1.2, ls="--", label=r"cono $\theta_{\max}$"),
        Line2D([0], [0], marker="o", color="#8c564b", lw=0, alpha=0.5, markersize=9,
               label=r"$r_-$ (Cauchy)"),
        Line2D([0], [0], marker="o", color="#7f7f7f", lw=0, alpha=0.4, markersize=9,
               label=r"$r_+$ (eventos)"),
    ]
    ax.legend(handles=legend_handles, loc="upper left", fontsize=9.5, framealpha=0.85)

    ax.set_title(
        r"Trayectoria 3D sobre la envolvente cónica de Poincaré (régimen marginal, $E\approx E_U$)"
        "\n" rf"nutación entre $\theta_{{\min}}={np.degrees(th_lam.min()):.2f}^\circ$ y "
        rf"$\theta_{{\max}}={np.degrees(th_lam.max()):.2f}^\circ$"
        "\n" rf"mientras $r(\lambda)$ merodea cerca de $r_U={R_U:.3f}$ ($K={K:.0f}$, $J={J:.0f}$); "
        rf"horizontes $r_-={r_minus:.3f}$, $r_+={r_plus:.3f}$ (esferas)",
        fontsize=12.0)

    fig.tight_layout()
    _save(fig, "orbitas_generales_cono_3d")
    plt.close(fig)


# ======================================================================
# FIGURA 5 -- analogos fotonicos OFK/OSK/COFK/COSK (4 paneles)
# ======================================================================
def make_figura5():
    cmap = plt.get_cmap("viridis")
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 13.2))
    r_far = 0.97*r_pp

    # ---------------- OFK: dispersion, varias energias -----------------
    axOFK = axes[0, 0]
    colors = [cmap(t) for t in np.linspace(0.05, 0.85, len(E_LIST_OFK_OSK))]
    for E_, col in zip(E_LIST_OFK_OSK, colors):
        rts = real_roots(E_)
        e1 = rts[-1]
        lam_h, r_h = integrate_case(E_, e1, 0.0, 40.0, event=(lambda lam, y: y[0]-r_far))
        lam_full = np.concatenate([-lam_h[::-1], lam_h[1:]])
        r_full = np.concatenate([r_h[::-1], r_h[1:]])
        phi_full, _ = phi_of_lambda_quadrature(lam_full, lam0=lam_full[0])
        x, y = r_full*np.cos(phi_full), r_full*np.sin(phi_full)
        axOFK.plot(x, y, color=col, lw=1.5, label=rf"$E={E_:.2f}$")
    draw_horizons_2d(axOFK, 1.05*r_pp)
    axOFK.set_xlabel("x")
    axOFK.set_ylabel("y")
    axOFK.set_title("OFK-análogo: dispersión (rama exterior)", fontsize=13)
    axOFK.legend(fontsize=8.6, loc="upper right", framealpha=0.9)

    # ---------------- OSK: primer tramo infalling de la rama rebote ----
    axOSK = axes[0, 1]
    for E_, col in zip(E_LIST_OFK_OSK, colors):
        rts = real_roots(E_)
        r_lo, r_hi = rts[0], rts[1]
        lam_h, r_h = integrate_case(E_, r_hi, 0.0, 40.0,
                                     event=(lambda lam, y: y[0]-(r_lo+1e-4)))
        lam_full = -lam_h
        phi_full, _ = phi_of_lambda_quadrature(lam_full, lam0=lam_full[0])
        x, y = r_h*np.cos(phi_full[::-1]), r_h*np.sin(phi_full[::-1])
        axOSK.plot(x, y, color=col, lw=1.5, label=rf"$E={E_:.2f}$")
    draw_horizons_2d(axOSK, 1.15*real_roots(E_LIST_OFK_OSK[-1])[1])
    axOSK.set_xlabel("x")
    axOSK.set_ylabel("y")
    axOSK.set_title("OSK-análogo: primer tramo infalling (rama rebote)", fontsize=13)
    axOSK.legend(fontsize=8.6, loc="upper right", framealpha=0.9)

    # ---------------- COFK: aproximacion a r_U desde AFUERA ------------
    axCOFK = axes[1, 0]
    colorsC = [cmap(t) for t in np.linspace(0.05, 0.85, len(EPS_LIST_COFK_COSK))]
    for eps_, col in zip(EPS_LIST_COFK_COSK, colorsC):
        E_ = E_U*(1 - eps_)
        rts = real_roots(E_)
        close = rts[rts > r_plus]
        r_out = close[1]
        lam_h, r_h = integrate_case(E_, r_out, 0.0, 200.0,
                                     event=(lambda lam, y: y[0]-r_far), n=8000)
        phi_h, _ = phi_of_lambda_quadrature(lam_h)
        x, y = r_h*np.cos(phi_h), r_h*np.sin(phi_h)
        axCOFK.plot(x, y, color=col, lw=1.1, label=rf"$\varepsilon=10^{{{int(np.log10(eps_))}}}$")
    circ = np.linspace(0, 2*np.pi, 200)
    axCOFK.plot(R_U*np.cos(circ), R_U*np.sin(circ), color="0.4", lw=1.0, ls=(0, (1, 1)),
                label=r"$r_U$")
    lim_cofk = 1.15*max(4.0, R_U*1.3)
    draw_horizons_2d(axCOFK, lim_cofk, show_cosmological=False)  # r_++ fuera de esta escala
    axCOFK.set_xlabel("x")
    axCOFK.set_ylabel("y")
    axCOFK.set_title(r"COFK-análogo: aproximación a $r_U$ desde AFUERA", fontsize=13)
    axCOFK.legend(fontsize=8.6, loc="upper right", framealpha=0.9)

    # ---------------- COSK: aproximacion a r_U desde ADENTRO -----------
    axCOSK = axes[1, 1]
    for eps_, col in zip(EPS_LIST_COFK_COSK, colorsC):
        E_ = E_U*(1 - eps_)
        rts = real_roots(E_)
        close = rts[rts > r_plus]
        r_in = close[0]
        lam_h, r_h = integrate_case(E_, r_in, 0.0, 25.0, max_step=0.003, n=8000)
        phi_h, _ = phi_of_lambda_quadrature(lam_h)
        x, y = r_h*np.cos(phi_h), r_h*np.sin(phi_h)
        axCOSK.plot(x, y, color=col, lw=0.9, label=rf"$\varepsilon=10^{{{int(np.log10(eps_))}}}$")
    axCOSK.plot(R_U*np.cos(circ), R_U*np.sin(circ), color="0.4", lw=1.0, ls=(0, (1, 1)),
                label=r"$r_U$")
    lim_cosk = 1.1*R_U
    draw_horizons_2d(axCOSK, lim_cosk, show_cosmological=False)  # r_++ fuera de esta escala
    axCOSK.set_xlabel("x")
    axCOSK.set_ylabel("y")
    axCOSK.set_title(r"COSK-análogo: aproximación a $r_U$ desde ADENTRO", fontsize=13)
    axCOSK.legend(fontsize=8.0, loc="upper right", framealpha=0.9)

    fig.suptitle(
        r"Correspondencia con las órbitas fotónicas OFK/OSK/COFK/COSK (Sección 7.2, límite $m\to0$)"
        "\n" rf"$M={M},\ Q={Q},\ \gamma={gam},\ m={m},\ q={q},\ K={K:.0f},\ J={J:.0f}$   "
        rf"($E_U={E_U:.4f}$, $r_U={R_U:.4f}$)", fontsize=13.6)
    add_horizon_legend(fig, bbox_to_anchor=(0.5, -0.005))
    fig.tight_layout(rect=[0, 0.03, 1, 0.94])
    _save(fig, "orbitas_generales_ofk_osk_cofk_cosk")
    plt.close(fig)


# ======================================================================
# MAIN
# ======================================================================
if __name__ == "__main__":
    print("\n=== Figura 3: trayectorias proyectadas (x,y), 4 regimenes ===")
    make_figura3()
    print("\n=== Figura 4: trayectoria 3D, regimen marginal ===")
    make_figura4()
    print("\n=== Figura 5: analogos OFK/OSK/COFK/COSK ===")
    make_figura5()
    print(f"\nListo. Las 6 figuras (3 x {{.png,.pdf}}) quedaron en: {OUT_DIR}")
