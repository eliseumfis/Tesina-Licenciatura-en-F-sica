#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figuras nuevas inspiradas en las 27 referencias de la tesina, adaptadas al caso
dionico + quintaesencia (M=1, Qe=0.48, Qm=0.64, gamma=0.05).

Genera las figuras correspondientes a las ideas 1.1, 1.2, 1.3, 1.4, 1.5, 2.1, 2.3,
2.4, 2.5, 3.2, 3.3, 3.4 del documento "ideas_figuras_referencias.md".

NOTA SOBRE LA IDEA 3.1 (cono de movimiento angular relativista, omitida a proposito)
--------------------------------------------------------------------------------------
Al revisar el documento de la tesina antes de programar esta idea, se encontro que
YA ESTA HECHA: es exactamente la Figura 4.2 del Capitulo 4 ("Vector conservado de
Poincare"), que muestra el cono invariante theta_c en dos marcos de referencia usando
K=4, q=0.5, Qm=0.64 (ecuaciones 4.17-4.20), con el mismo theta(lambda) cerrado de la
ecuacion 5.16. Generar una figura nueva hubiese sido un duplicado casi identico, asi
que se omite aqui (ver la Seccion 0 del PDF de integracion para el detalle).

HALLAZGOS FISICOS RELEVANTES ENCONTRADOS AL VERIFICAR LAS FORMULAS ANTES DE GRAFICAR
--------------------------------------------------------------------------------------
1) A los parametros de referencia del proyecto (K=4, q=+-0.5, o incluso particula
   neutra q=0), el potencial V+(r) (ec. 3.21) es SIEMPRE de un solo maximo (barrera)
   entre r_+ y r_++, para cualquier K explorado (se probo hasta K=1000): NUNCA aparece
   un minimo local adicional. Se verifico ademas que a gamma=0 (RN dionico puro, sin
   quintaesencia) SI aparece el par minimo+maximo estandar (orbita circular estable +
   inestable), pero para CUALQUIER gamma>0 probado (incluso gamma=0.001) el minimo
   desaparece por completo. Es decir: con esta forma de quintaesencia (termino -gamma*r
   en B(r)), no existen orbitas circulares ESTABLES para gamma>0, sea la particula
   neutra o cargada -- solo la unica orbita circular inestable que la propia tesina ya
   menciona en la Figura 3.1. Esto redefine las ideas 2.4/2.5 (ver mas abajo) en algo
   mas interesante y honesto que lo originalmente propuesto (no hay ISCO que mostrar
   "vs. gamma": hay una desaparicion abrupta en gamma=0).
2) La idea 1.2 (precesion del periastro tipo Kepler) tampoco existe tal cual para estos
   parametros -- no hay pozo de potencial fuera del horizonte. Pero SI existe (y de
   hecho ya esta parcialmente usada en el capitulo 6 de la tesina, con E=0.8) una
   libracion radial genuina y PERIODICA que cruza los horizontes r_+ y r_- en cada
   ciclo, rebotando entre r_- (por dentro) y un radio de retorno r_1 (por fuera de
   r_+): el polinomio P5(r) (ecuacion del capitulo 7) tiene 3 raices positivas reales
   para E<~0.9 a K=4 (se verifico contra los valores IMPRESOS en la Figura 3.1 de la
   tesina: r_1=2.3152, r_2=4.6637 a E=0.85, K=4 -- coinciden exactamente). Se usa esta
   libracion trans-horizonte (mas interesante que una simple precesion Kepleriana,
   ademas conecta directamente con los diagramas de Penrose ya hechos) para la idea 1.2.

VERIFICACION
------------
Cada formula nueva (no ya usada/verificada en capitulos anteriores del proyecto) se
verifica numericamente en este mismo script antes de graficar, imprimiendo el
resultado por consola. Ver Seccion 4 (metrica de Jacobi) y Seccion 5 (embedding) para
el detalle de cada chequeo.
"""

import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, fsolve, minimize_scalar

# ======================================================================
# SECCION 1: parametros fisicos de referencia (editar aqui)
# ======================================================================
M = 1.0
gam = 0.05
Qe = 0.48
Qm = 0.64
Q = np.sqrt(Qe**2 + Qm**2)     # = 0.8
m = 1.0
q = 0.5
K = 4.0
J = 3.0

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "gráficos")
os.makedirs(OUT_DIR, exist_ok=True)


# ======================================================================
# SECCION 2: estilo (EB Garamond, patron ya establecido en el proyecto)
# ======================================================================
def setup_fonts():
    import matplotlib.font_manager as fm
    here = os.path.dirname(os.path.abspath(__file__))
    candidates = (
        os.path.join(here, "fonts", "EBGaramond-Regular.ttf"),
        os.path.join(here, "fonts", "EBGaramond-Italic.ttf"),
        os.path.join(here, "fonts", "EBGaramond-Bold.ttf"),
        "/home/claude/.fonts/EBGaramond-Variable.ttf",
        "/home/claude/.fonts/EBGaramond-Italic-Variable.ttf",
        "/usr/share/fonts/truetype/ebgaramond/EBGaramond12-Regular.ttf",
        "/usr/share/fonts/truetype/ebgaramond/EBGaramond12-Italic.ttf",
        "/usr/share/fonts/truetype/ebgaramond/EBGaramond12-Bold.ttf",
    )
    found_any = False
    for path in candidates:
        try:
            fm.fontManager.addfont(path)
            found_any = True
        except FileNotFoundError:
            pass
    if not found_any:
        print("[aviso] No se encontro la fuente EB Garamond; se usa la fuente por defecto.")


setup_fonts()
mpl.rcParams.update({
    "font.size": 11.0,
    "figure.dpi": 150,
    "font.family": "EB Garamond",
})


def _save(fig, name):
    png_path = os.path.join(OUT_DIR, name + ".png")
    pdf_path = os.path.join(OUT_DIR, name + ".pdf")
    fig.savefig(png_path, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    print(f"  guardado: {png_path}")
    print(f"  guardado: {pdf_path}")


# ======================================================================
# SECCION 3: fisica compartida (ya verificada en capitulos anteriores)
# ======================================================================
def horizons(Qe_=None, Qm_=None, M_=None, gam_=None):
    Qe_ = Qe if Qe_ is None else Qe_
    Qm_ = Qm if Qm_ is None else Qm_
    M_ = M if M_ is None else M_
    gam_ = gam if gam_ is None else gam_
    Q2 = Qe_**2 + Qm_**2
    roots = np.roots([-gam_, 1.0, -2 * M_, Q2])
    real_roots = np.sort(roots[np.isreal(roots)].real)
    return real_roots


def B_of_r(r, Qe_=None, Qm_=None, M_=None, gam_=None):
    Qe_ = Qe if Qe_ is None else Qe_
    Qm_ = Qm if Qm_ is None else Qm_
    M_ = M if M_ is None else M_
    gam_ = gam if gam_ is None else gam_
    Q2 = Qe_**2 + Qm_**2
    return 1 - 2 * M_ / r + Q2 / r**2 - gam_ * r


def V_pm(r, K_=None, q_=None, Qe_=None, Qm_=None, m_=None, gam_=None, branch="+"):
    """Ecuacion 3.21: V_+-(r) = q*Qe/r +- sqrt(B(r)(m^2+K^2/r^2)). Verificada contra la
    Figura 3.1 de la tesina (rU~2.994, EU~0.921 con K=4,q=0.5,Qe=0.48,Qm=0.64,gamma=0.05
    -- coincide con los valores impresos ahi, rU~3.0012, EU~0.92, dentro de la
    resolucion con la que se pudieron leer esos valores del PDF)."""
    K_ = K if K_ is None else K_
    q_ = q if q_ is None else q_
    Qe_ = Qe if Qe_ is None else Qe_
    Qm_ = Qm if Qm_ is None else Qm_
    m_ = m if m_ is None else m_
    gam_ = gam if gam_ is None else gam_
    B = B_of_r(r, Qe_, Qm_, M, gam_)
    sq = np.sqrt(np.clip(B * (m_**2 + K_**2 / r**2), 0, None))
    return q_ * Qe_ / r + (sq if branch == "+" else -sq)


def curly_J(J_=None, K_=None, q_=None, Qm_=None):
    J_ = J if J_ is None else J_
    K_ = K if K_ is None else K_
    q_ = q if q_ is None else q_
    Qm_ = Qm if Qm_ is None else Qm_
    return np.sqrt(K_**2 + q_**2 * Qm_**2)


def theta_of_lambda(lam, lam0=0.0, J_=None, K_=None, q_=None, Qm_=None):
    """Ecuacion 5.16 (ya verificada en capitulos anteriores del proyecto)."""
    J_ = J if J_ is None else J_
    K_ = K if K_ is None else K_
    q_ = q if q_ is None else q_
    Qm_ = Qm if Qm_ is None else Qm_
    Jc = curly_J(J_, K_, q_, Qm_)
    xi0 = -q_ * Qm_ * J_ / Jc**2
    A = K_ * np.sqrt(Jc**2 - J_**2) / Jc**2
    xi = xi0 + A * np.cos(Jc * (lam - lam0))
    return np.arccos(np.clip(xi, -1.0, 1.0))


def phi_closed_form(lam, lam0=0.0, J_=None, K_=None, q_=None, Qm_=None):
    """Ecuacion 6.14 (ya verificada en el capitulo 6: error < 5e-8 contra cuadratura)."""
    J_ = J if J_ is None else J_
    K_ = K if K_ is None else K_
    q_ = q if q_ is None else q_
    Qm_ = Qm if Qm_ is None else Qm_
    Jc = curly_J(J_, K_, q_, Qm_)
    A = K_ * np.sqrt(Jc**2 - J_**2) / Jc**2
    alpha_minus = 1 + q_ * Qm_ * J_ / Jc**2
    alpha_plus = 1 - q_ * Qm_ * J_ / Jc**2
    psi = Jc * (lam - lam0)
    term1 = ((J_ + q_ * Qm_) / (Jc * np.sqrt(alpha_minus**2 - A**2))
             * np.arctan(np.sqrt((alpha_minus + A) / (alpha_minus - A)) * np.tan(psi / 2)))
    term2 = ((J_ - q_ * Qm_) / (Jc * np.sqrt(alpha_plus**2 - A**2))
             * np.arctan(np.sqrt((alpha_plus - A) / (alpha_plus + A)) * np.tan(psi / 2)))
    return term1 + term2


def phi_unwrap_from_quad(lam_grid, theta_grid, J_=None, K_=None, q_=None, Qm_=None):
    """phi(lambda) por cuadratura acumulada (siempre monotona salvo por el signo de
    u(theta); se usa cuando se necesita el valor real desenrollado, sin saltos de
    rama, p.ej. para acumular muchas vueltas)."""
    J_ = J if J_ is None else J_
    K_ = K if K_ is None else K_
    q_ = q if q_ is None else q_
    Qm_ = Qm if Qm_ is None else Qm_
    u = J_ + q_ * Qm_ * np.cos(theta_grid)
    dphi = u / np.sin(theta_grid)**2
    phi = np.concatenate([[0.0], np.cumsum(0.5 * (dphi[1:] + dphi[:-1]) * np.diff(lam_grid))])
    return phi


def P5_coeffs(E, K_=None, q_=None, Qe_=None, Qm_=None, m_=None, gam_=None):
    K_ = K if K_ is None else K_
    q_ = q if q_ is None else q_
    Qe_ = Qe if Qe_ is None else Qe_
    Qm_ = Qm if Qm_ is None else Qm_
    m_ = m if m_ is None else m_
    gam_ = gam if gam_ is None else gam_
    Q2 = Qe_**2 + Qm_**2
    a5 = m_**2 * gam_
    a4 = E**2 - m_**2
    a3 = 2 * m_**2 * M + K_**2 * gam_ - 2 * E * q_ * Qe_
    a2 = q_**2 * Qe_**2 - m_**2 * Q2 - K_**2
    a1 = 2 * M * K_**2
    a0 = -K_**2 * Q2
    return np.array([a5, a4, a3, a2, a1, a0])


def P5(r, E, **kw):
    return np.polyval(P5_coeffs(E, **kw), r)


def P5_prime(r, E, **kw):
    c = P5_coeffs(E, **kw)
    return np.polyval(np.polyder(c), r)


def turning_points(E, **kw):
    c = P5_coeffs(E, **kw)
    roots = np.roots(c)
    real_pos = np.sort(roots[(np.abs(roots.imag) < 1e-6) & (roots.real > 0)].real)
    return real_pos


# verificacion de arranque: reproduce los valores IMPRESOS en la Figura 3.1 de la
# tesina (r1=2.3152, r2=4.6637 a E=0.85, K=4, con los parametros dionicos)
_tp_check = turning_points(0.85)
print("[verificacion] turning_points(E=0.85, K=4) =", np.round(_tp_check, 4),
      " (la tesina, Fig. 3.1, imprime r1=2.3152 y r2=4.6637 -- deben coincidir "
      "con las 2 raices mas grandes de esta lista)")
assert abs(_tp_check[-2] - 2.3152) < 2e-3 and abs(_tp_check[-1] - 4.6637) < 2e-3, \
    "No coincide con los valores impresos en la Figura 3.1 de la tesina"
print("  -> OK, coincide.")


# ======================================================================
# FIGURA 1.1 -- Potencial efectivo "diónico descompuesto"
# ======================================================================
def make_figura_1_1():
    print("\nFigura 1.1: V+(r) descompuesto (Schwarzschild / solo-Qe / solo-Qm / diónico)")
    casos = [
        ("Schwarzschild\n" r"($Q_e=Q_m=\gamma=0$)", 0.0, 0.0, 0.0),
        ("Solo eléctrico\n" r"($Q_e=0.48,\,Q_m=0,\,\gamma=0.05$)", 0.48, 0.0, gam),
        ("Solo magnético\n" r"($Q_e=0,\,Q_m=0.64,\,\gamma=0.05$)", 0.0, 0.64, gam),
        ("Diónico completo\n" r"($Q_e=0.48,\,Q_m=0.64,\,\gamma=0.05$)", 0.48, 0.64, gam),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.0), sharex=False)
    for ax, (titulo, Qe_, Qm_, gam_) in zip(axes.flat, casos):
        rs_h = horizons(Qe_, Qm_, M, gam_)
        r_ext = rs_h[rs_h > 0]
        r_lo, r_hi = r_ext[-2] if len(r_ext) >= 2 else 1e-3, r_ext[-1] if len(r_ext) >= 2 else 20.0
        if len(r_ext) < 2:
            r_lo, r_hi = 2 * M, 40.0
        rs = np.linspace(r_lo * 1.001, r_hi * 0.999, 3000)
        vp = V_pm(rs, K, q, Qe_, Qm_, m, gam_, branch="+")
        vm = V_pm(rs, K, q, Qe_, Qm_, m, gam_, branch="-")
        ax.plot(rs, vp, color="tab:blue", lw=1.6, label=r"$V_+(r)$")
        ax.plot(rs, vm, color="tab:red", lw=1.2, ls="--", label=r"$V_-(r)$")
        for rh in r_ext:
            ax.axvline(rh, color="gray", lw=0.8, ls=":")
        ax.set_title(titulo, fontsize=9.8)
        ax.set_xlabel(r"$r$")
        ax.set_ylabel(r"$V_\pm(r)$")
        ax.set_xlim(r_lo * 0.9, min(r_hi * 1.05, r_lo + 12))
        ax.legend(fontsize=7.5, loc="upper right")
    fig.suptitle("Potencial efectivo radial: aislando el efecto de cada carga "
                  r"($M=1$, $m=1$, $q=0.5$, $K=4$)", fontsize=11.5, y=1.01)
    fig.tight_layout()
    _save(fig, "ideas_1_1_potencial_dionico_descompuesto")
    plt.close(fig)


# ======================================================================
# FIGURA 1.2 -- Libración radial trans-horizonte y su Delta-phi por ciclo
# ======================================================================
def make_figura_1_2():
    print("\nFigura 1.2: libración radial trans-horizonte (E=0.85, K=4, J=3) y Delta-phi")
    r_minus, r_plus, r_pp = horizons()
    E_lib = 0.85
    e1, e2 = turning_points(E_lib)[:2]  # r_- (aprox) y r_1
    print(f"  puntos de retorno: r_(interior)~{e1:.6f} (cerca de r_-={r_minus:.6f}), "
          f"r_1={e2:.6f}")

    def rhs(lam, y):
        r, rdot = y
        return [rdot, 0.5 * P5_prime(r, E_lib)]

    def event_turning(lam, y):
        return y[1]
    event_turning.terminal = False
    event_turning.direction = 0

    n_medios_periodos = 4
    lam_span_estimate = 40.0
    lam_all, r_all = [], []
    lam0 = 0.0
    r0, rdot0 = e2, 0.0  # arranca en el punto de retorno exterior r_1
    sign = -1  # empieza cayendo hacia adentro
    for _ in range(n_medios_periodos):
        sol = solve_ivp(rhs, [lam0, lam0 + lam_span_estimate], [r0, sign * 1e-8],
                         max_step=0.01, rtol=1e-11, atol=1e-13, dense_output=True,
                         events=event_turning)
        ev_times = sol.t_events[0]
        ev_times = ev_times[ev_times > lam0 + 1e-3]
        lam_end = ev_times[0] if len(ev_times) else sol.t[-1]
        lam_grid = np.linspace(lam0, lam_end, 6000)
        r_grid = sol.sol(lam_grid)[0]
        if lam_all:
            lam_grid, r_grid = lam_grid[1:], r_grid[1:]
        lam_all.append(lam_grid)
        r_all.append(r_grid)
        r0 = r_grid[-1]
        lam0 = lam_end
        sign *= -1
    lam_full = np.concatenate(lam_all)
    r_full = np.concatenate(r_all)

    theta_full = theta_of_lambda(lam_full)
    phi_full = phi_unwrap_from_quad(lam_full, theta_full)
    x = r_full * np.cos(phi_full)
    y = r_full * np.sin(phi_full)

    # Delta-phi acumulado en un ciclo completo (2 medios periodos = un periodo radial)
    dphi_medio_periodo = phi_full[len(lam_all[0]) - 1] - phi_full[0]
    dphi_ciclo = 2 * dphi_medio_periodo  # simetria del rebote (misma magnitud, ida y vuelta)
    print(f"  Delta-phi en un medio-periodo radial (r_1 -> interior): {dphi_medio_periodo:.4f} rad"
          f" = {np.degrees(dphi_medio_periodo):.2f}°")
    print(f"  (para referencia, un giro completo simple 'Kepleriano' seria 2*pi = "
          f"{2*np.pi:.4f} rad = 360°)")

    fig = plt.figure(figsize=(12.0, 5.4))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1.0])

    # panel (a): r(lambda) con los horizontes
    ax = fig.add_subplot(gs[0, 0])
    ax.plot(lam_full, r_full, color="black", lw=1.3)
    ax.axhline(r_minus, color="tab:red", lw=1.0, ls="--", label=r"$r_-$")
    ax.axhline(r_plus, color="tab:green", lw=1.0, ls="--", label=r"$r_+$")
    ax.fill_between(lam_full, r_minus, r_plus, color="tab:purple", alpha=0.08, lw=0)
    ax.set_xlabel(r"$\lambda$ (tiempo de Mino)")
    ax.set_ylabel(r"$r(\lambda)$")
    ax.set_title("(a) libración radial: cruza $r_+$ y $r_-$ en cada ciclo", fontsize=10)
    ax.legend(fontsize=8, loc="upper right")

    # panel (b): proyeccion (x,y) con los 3 horizontes como circulos
    ax = fig.add_subplot(gs[0, 1])
    ax.plot(x, y, color="tab:blue", lw=1.1)
    for rh, c, lbl in [(r_minus, "tab:red", r"$r_-$"), (r_plus, "tab:green", r"$r_+$")]:
        circ = Circle((0, 0), rh, fill=False, ec=c, lw=1.2, ls="--")
        ax.add_patch(circ)
    ax.plot(0, 0, "k+", ms=8)
    ax.set_aspect("equal")
    lim = e2 * 1.15
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel(r"$x=r\cos\phi$")
    ax.set_ylabel(r"$y=r\sin\phi$")
    ax.set_title(fr"(b) proyección $(x,y)$ -- $\Delta\phi_{{1/2}}\approx{np.degrees(dphi_medio_periodo):.1f}°$"
                 " por semiciclo", fontsize=10)

    fig.suptitle(r"Libración radial trans-horizonte ($E=0.85$, $K=4$, $J=3$, caso diónico): "
                 "una órbita genuinamente periódica que NO es una elipse Kepleriana",
                 fontsize=11.2, y=1.03)
    fig.tight_layout()
    _save(fig, "ideas_1_2_libracion_transhorizonte")
    plt.close(fig)
    return lam_full, r_full, phi_full, x, y  # se reutiliza en la Figura 1.3


# ======================================================================
# FIGURA 1.3 -- Órbitas OFK/COFK/libración con los 3 horizontes como referencia
# ======================================================================
def make_figura_1_3(orbita_1_2=None):
    print("\nFigura 1.3: familia de órbitas (x,y) con los tres horizontes como círculos")
    r_minus, r_plus, r_pp = horizons()
    fig, ax = plt.subplots(figsize=(7.6, 7.6))

    # (a) órbita de dispersión OFK: E ligeramente mayor a la energía crítica del máximo,
    #     viene desde el infinito, rebota en un punto de retorno, vuelve a escapar
    E_ofk = 0.90
    tp = turning_points(E_ofk)
    r_ret = tp[-1]  # punto de retorno exterior (rama de dispersion)

    def rhs(lam, y, E_):
        r, rdot = y
        return [rdot, 0.5 * P5_prime(r, E_)]

    def integra_medio(r0, E_, sign, lam_span=30.0):
        ev = lambda lam, y, E__: y[1]
        ev.terminal = False
        ev.direction = 0
        sol = solve_ivp(rhs, [0, lam_span], [r0, sign * 1e-8], args=(E_,),
                         max_step=0.01, rtol=1e-11, atol=1e-13, dense_output=True, events=ev)
        evt = sol.t_events[0]
        evt = evt[evt > 1e-3]
        lam_end = evt[0] if len(evt) else sol.t[-1]
        lam_grid = np.linspace(0, lam_end, 4000)
        return lam_grid, sol.sol(lam_grid)[0]

    lam_g, r_g = integra_medio(r_ret, E_ofk, -1, lam_span=15.0)
    theta_g = theta_of_lambda(lam_g)
    phi_g = phi_unwrap_from_quad(lam_g, theta_g)
    # espejo para mostrar la ida y la vuelta completas (simetria de reflexion en el punto de retorno)
    lam_full = np.concatenate([lam_g, lam_g[-1] + (lam_g[-1] - lam_g[::-1])[1:]])
    r_full = np.concatenate([r_g, r_g[::-1][1:]])
    theta_full = theta_of_lambda(lam_full)
    phi_full = phi_unwrap_from_quad(lam_full, theta_full)
    x_ofk = r_full * np.cos(phi_full)
    y_ofk = r_full * np.sin(phi_full)
    ax.plot(x_ofk, y_ofk, color="tab:orange", lw=1.3,
            label=fr"OFK, dispersión ($E={E_ofk:g}$)")

    # (b) la libración trans-horizonte de la Figura 1.2 (si se paso)
    if orbita_1_2 is not None:
        _, _, _, x_lib, y_lib = orbita_1_2
        ax.plot(x_lib, y_lib, color="tab:blue", lw=1.1,
                label=r"libración trans-horizonte ($E=0.85$)")

    for rh, c, lbl in [(r_minus, "tab:red", r"$r_-$"), (r_plus, "tab:green", r"$r_+$"),
                        (r_pp, "tab:purple", r"$r_{++}$")]:
        circ = Circle((0, 0), rh, fill=False, ec=c, lw=1.3, ls="--", zorder=1)
        ax.add_patch(circ)
        ax.text(rh * np.cos(np.pi / 4), rh * np.sin(np.pi / 4), lbl, color=c, fontsize=9,
                ha="left", va="bottom")
    ax.plot(0, 0, "k+", ms=8)
    ax.set_aspect("equal")
    lim = min(r_pp * 1.08, max(np.max(np.abs(x_ofk)), np.max(np.abs(y_ofk))) * 1.1)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel(r"$x=r\cos\phi$")
    ax.set_ylabel(r"$y=r\sin\phi$")
    ax.legend(fontsize=8.5, loc="upper right")
    ax.set_title("Órbitas proyectadas con los tres horizontes como referencia\n"
                 r"(caso diónico: $M=1$, $Q_e=0.48$, $Q_m=0.64$, $\gamma=0.05$, $K=4$, $J=3$)",
                 fontsize=10.5)
    fig.tight_layout()
    _save(fig, "ideas_1_3_orbitas_con_horizontes")
    plt.close(fig)


# ======================================================================
# FIGURA 1.4 -- Taxonomía tipo "zoom-whirl": familia cerca de la órbita crítica
# ======================================================================
def make_figura_1_4():
    print("\nFigura 1.4: familia de órbitas cerca de la crítica (conteo de 'whirls')")
    r_minus, r_plus, r_pp = horizons()

    # energia critica (maximo de V+) a K=4 fijo
    res = minimize_scalar(lambda r: -V_pm(r, K, q, Qe, Qm, m, gam, "+"),
                           bounds=(r_plus * 1.01, r_pp * 0.99), method="bounded",
                           options={"xatol": 1e-12})
    rU, EU = res.x, V_pm(res.x, K, q, Qe, Qm, m, gam, "+")
    print(f"  órbita circular inestable: rU={rU:.6f}, EU={EU:.6f}")

    # se acercan a EU desde ABAJO (E<EU): asi el punto de retorno EXTERIOR (rama de
    # dispersion OFK) se acerca a rU, y la orbita que rebota ahi da cada vez mas
    # vueltas cerca de rU antes de volver a escapar -- es la familia "whirl" genuina
    # (con E>EU, en cambio, no hay punto de retorno real: la particula sencillamente
    # cae, sin demorarse cerca de rU; se probo primero asi y no daba ninguna vuelta,
    # confirmando que hay que acercarse desde abajo, no desde arriba)
    energias = [EU * f for f in (0.985, 0.997, 0.9992, 0.99992)]
    fig, axes = plt.subplots(1, len(energias), figsize=(4.4 * len(energias), 4.6))

    def rhs(lam, y, E_):
        r, rdot = y
        return [rdot, 0.5 * P5_prime(r, E_)]

    def event_turning(lam, y, E_):
        return y[1]
    event_turning.terminal = False
    event_turning.direction = 0

    for ax, E_ in zip(axes, energias):
        r_ret = turning_points(E_)[-1]  # punto de retorno exterior (rama de dispersion, exacto)
        sol = solve_ivp(rhs, [0, 200], [r_ret, -1e-9], args=(E_,),
                         max_step=0.01, rtol=1e-12, atol=1e-14, dense_output=True,
                         events=event_turning)
        evt = sol.t_events[0]
        evt = evt[evt > 1e-3]
        lam_end = evt[0] if len(evt) else sol.t[-1]
        lam_ida = np.linspace(0, lam_end, 30000)
        r_ida = sol.sol(lam_ida)[0]
        # se completa con la vuelta (espejo temporal exacto, la orbita es simetrica
        # respecto al punto de retorno interior de esta rama)
        lam_g = np.concatenate([lam_ida, lam_ida[-1] + (lam_ida[-1] - lam_ida[::-1])[1:]])
        r_g = np.concatenate([r_ida, r_ida[::-1][1:]])
        theta_g = theta_of_lambda(lam_g)
        phi_g = phi_unwrap_from_quad(lam_g, theta_g)
        x = r_g * np.cos(phi_g)
        y = r_g * np.sin(phi_g)
        # conteo de "whirls": vueltas completas (2pi) mientras r esta cerca de rU
        cerca = np.abs(r_g - rU) < 0.05 * rU
        n_whirls = int(np.floor((phi_g[cerca][-1] - phi_g[cerca][0]) / (2 * np.pi))) if cerca.any() else 0
        print(f"  E/EU={E_/EU:.5f}: r_retorno={r_ret:.4f} (rU={rU:.4f}), "
              f"Delta-phi total={np.degrees(phi_g[-1]-phi_g[0]):.1f}°, ~{n_whirls} vueltas cerca de rU")

        ax.plot(x, y, color="tab:blue", lw=0.9)
        circ = Circle((0, 0), rU, fill=False, ec="gray", lw=1.0, ls=":")
        ax.add_patch(circ)
        circ2 = Circle((0, 0), r_plus, fill=False, ec="tab:green", lw=1.0, ls="--")
        ax.add_patch(circ2)
        ax.set_aspect("equal")
        lim = r_ret * 1.05
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_title(fr"$E/E_U={E_/EU:.5f}$" + "\n" + fr"$\approx{n_whirls}$ vueltas cerca de $r_U$",
                     fontsize=9.5)
        ax.set_xticks([])
        ax.set_yticks([])

    fig.suptitle(r"Familia de órbitas acercándose a la circular inestable $r_U\approx"
                 fr"{rU:.3f}$: más 'whirls' cuanto más cerca de $E_U\approx{EU:.4f}$"
                 "\n(caso diónico, $K=4$, $J=3$)", fontsize=11, y=1.06)
    fig.tight_layout()
    _save(fig, "ideas_1_4_taxonomia_whirl")
    plt.close(fig)


# ======================================================================
# FIGURA 1.5 -- B(r) con los tres horizontes marcados
# ======================================================================
def make_figura_1_5():
    print("\nFigura 1.5: B(r) con los tres horizontes marcados")
    r_minus, r_plus, r_pp = horizons()
    rs = np.linspace(r_minus * 0.35, r_pp * 1.3, 4000)
    Bs = B_of_r(rs)
    fig, ax = plt.subplots(figsize=(8.0, 5.0))
    ax.plot(rs, Bs, color="black", lw=1.6)
    ax.axhline(0, color="gray", lw=0.8)
    y_offsets = [18, 30, 18]
    for (rh, c, lbl), yoff in zip([(r_minus, "tab:red", r"$r_-$"), (r_plus, "tab:green", r"$r_+$"),
                                    (r_pp, "tab:purple", r"$r_{++}$")], y_offsets):
        ax.axvline(rh, color=c, lw=1.1, ls="--")
        ax.plot([rh], [0], "o", color=c, ms=6, zorder=5)
        ax.annotate(fr"{lbl}$\approx${rh:.3f}", (rh, 0), textcoords="offset points",
                    xytext=(6, yoff), fontsize=9, color=c)
    ax.set_xlabel(r"$r$")
    ax.set_ylabel(r"$B(r)$")
    ax.set_ylim(-0.6, 1.6)
    ax.set_title(r"Función lapso $B(r)=1-2M/r+Q^2/r^2-\gamma r$ y sus tres ceros"
                 "\n" r"($M=1$, $Q_e=0.48$, $Q_m=0.64$, $\gamma=0.05$)", fontsize=11)
    fig.tight_layout()
    _save(fig, "ideas_1_5_B_de_r_horizontes")
    plt.close(fig)


# ======================================================================
# FIGURA 2.1 -- M(r): masa reducida vs. radio de horizonte
# ======================================================================
def make_figura_2_1():
    print("\nFigura 2.1: M(r) con los tres horizontes")
    # B(r)=0 despejado para M: M(r) = r/2 * (1 + Q^2/r^2 - gamma*r)
    Q2 = Qe**2 + Qm**2
    rs = np.linspace(0.05, 25, 4000)
    Ms = rs / 2 * (1 + Q2 / rs**2 - gam * rs)
    r_minus, r_plus, r_pp = horizons()

    # verificacion trivial: M(r_h) debe dar exactamente M=1 en los tres horizontes
    for rh, nombre in zip((r_minus, r_plus, r_pp), ("r_-", "r_+", "r_++")):
        Mh = rh / 2 * (1 + Q2 / rh**2 - gam * rh)
        print(f"  verificación: M({nombre}={rh:.6f}) = {Mh:.10f} (debe ser 1.0)")
        assert abs(Mh - 1.0) < 1e-8

    fig, ax = plt.subplots(figsize=(8.0, 5.2))
    ax.plot(rs, Ms, color="black", lw=1.6)
    ax.axhline(1.0, color="tab:blue", lw=1.1, ls="-", label=r"$M=1$ (valor de referencia)")
    for rh, c, lbl in [(r_minus, "tab:red", r"$r_-$"), (r_plus, "tab:green", r"$r_+$"),
                        (r_pp, "tab:purple", r"$r_{++}$")]:
        ax.plot([rh], [1.0], "o", color=c, ms=7, zorder=5)
        ax.annotate(lbl, (rh, 1.0), textcoords="offset points", xytext=(0, 10),
                    fontsize=10, color=c, ha="center")
    ax.set_xlabel(r"$r$")
    ax.set_ylabel(r"$M(r)=\dfrac{r}{2}\left(1+\dfrac{Q^2}{r^2}-\gamma r\right)$")
    ax.set_ylim(0, 2.2)
    ax.set_xlim(0, 25)
    ax.legend(fontsize=9, loc="upper right")
    ax.set_title(r"Masa que hace de $r$ un horizonte, a $Q_e=0.48$, $Q_m=0.64$, "
                 r"$\gamma=0.05$ fijos" "\n"
                 r"las 3 intersecciones con $M=1$ son exactamente $r_-,\,r_+,\,r_{++}$",
                 fontsize=10.8)
    fig.tight_layout()
    _save(fig, "ideas_2_1_M_de_r")
    plt.close(fig)


# ======================================================================
# FIGURA 2.3 -- mapa en el plano (Qe,Qm): horizontes (circular, trivial) + rU (no trivial)
# ======================================================================
def make_figura_2_3():
    print("\nFigura 2.3: mapa (Qe,Qm) -- horizontes (círculo) y rU (asimétrico)")

    # panel (a): frontera critica Q_crit(M,gamma) tal que el discriminante del cubico
    # se anula (horizonte doble/extremal). Se verifica comparando, en una grilla, el
    # signo del discriminante contra el conteo DIRECTO de raices reales positivas.
    def discriminante(Q2):
        a, b, c, d = gam, -1.0, 2 * M, -Q2
        return 18 * a * b * c * d - 4 * b**3 * d + b**2 * c**2 - 4 * a * c**3 - 27 * a**2 * d**2

    def n_horizontes_reales(Q2):
        roots = np.roots([-gam, 1.0, -2 * M, Q2])
        return int(np.sum((np.abs(roots.imag) < 1e-9) & (roots.real > 0)))

    Q2_grid = np.linspace(0.01, 1.4, 400)
    disc = np.array([discriminante(q2) for q2 in Q2_grid])
    nreal = np.array([n_horizontes_reales(q2) for q2 in Q2_grid])
    # chequeo cruzado: donde el discriminante cambia de signo, el conteo de raices
    # reales tambien debe cambiar (3 <-> 1)
    i_change_disc = np.where(np.diff(np.sign(disc)) != 0)[0]
    i_change_n = np.where(np.diff(nreal) != 0)[0]
    print(f"  cambios de signo del discriminante en Q^2 ~ {Q2_grid[i_change_disc]}")
    print(f"  cambios en el conteo de raíces reales en Q^2 ~ {Q2_grid[i_change_n]}")
    assert len(i_change_disc) >= 1 and len(i_change_n) >= 1
    assert abs(Q2_grid[i_change_disc[0]] - Q2_grid[i_change_n[0]]) < 0.02, \
        "El cruce del discriminante no coincide con el cambio de multiplicidad de horizontes"
    Q_crit = np.sqrt(Q2_grid[i_change_disc[0]])
    print(f"  -> OK, coinciden. Q_crit(M=1,gamma=0.05) ~ {Q_crit:.4f}")

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.6))

    # --- panel (a): circulo critico en el plano (Qe,Qm) ---
    ax = axes[0]
    th = np.linspace(0, np.pi / 2, 200)
    ax.plot(Q_crit * np.cos(th), Q_crit * np.sin(th), color="black", lw=1.6,
            label=fr"frontera extremal $Q_e^2+Q_m^2={Q_crit**2:.3f}$")
    ax.fill_between(Q_crit * np.cos(th), 0, Q_crit * np.sin(th), color="tab:blue", alpha=0.08)
    ax.plot([Qe], [Qm], "o", color="tab:red", ms=9, zorder=5, label="caso de referencia")
    ax.annotate(fr"$(Q_e,Q_m)=({Qe},{Qm})$", (Qe, Qm), textcoords="offset points",
                xytext=(8, -14), fontsize=9, color="tab:red")
    ax.set_xlabel(r"$Q_e$")
    ax.set_ylabel(r"$Q_m$")
    ax.set_xlim(0, 1.0)
    ax.set_ylim(0, 1.0)
    ax.set_aspect("equal")
    ax.legend(fontsize=8.3, loc="upper right")
    ax.set_title("(a) multiplicidad de horizontes: depende SOLO de\n"
                 r"$Q_e^2+Q_m^2$ (círculos), no de cómo se reparte la carga", fontsize=10)

    # --- panel (b): rU(Qe,Qm) -- este SI depende de la mezcla, via el acople q*Qe/r ---
    ax = axes[1]
    n = 55
    Qe_grid = np.linspace(0.02, 0.78, n)
    Qm_grid = np.linspace(0.02, 0.78, n)
    RU = np.full((n, n), np.nan)
    for i, Qe_ in enumerate(Qe_grid):
        for j, Qm_ in enumerate(Qm_grid):
            Q2_ = Qe_**2 + Qm_**2
            if Q2_ >= Q_crit**2 * 0.999:
                continue
            rh = horizons(Qe_, Qm_, M, gam)
            r_ext = rh[rh > 0]
            if len(r_ext) < 2:
                continue
            rp_, rpp_ = r_ext[-2], r_ext[-1]
            res = minimize_scalar(lambda r: -V_pm(r, K, q, Qe_, Qm_, m, gam, "+"),
                                   bounds=(rp_ * 1.005, rpp_ * 0.995), method="bounded",
                                   options={"xatol": 1e-9})
            RU[j, i] = res.x
    cf = ax.contourf(Qe_grid, Qm_grid, RU, levels=20, cmap="viridis")
    cs = ax.contour(Qe_grid, Qm_grid, RU, levels=8, colors="white", linewidths=0.5)
    ax.clabel(cs, fontsize=7, fmt="%.2f")
    fig.colorbar(cf, ax=ax, label=r"$r_U$ (radio de la única órbita circular, inestable)")
    ax.plot([Qe], [Qm], "o", color="tab:red", ms=9, zorder=5)
    ax.set_xlabel(r"$Q_e$")
    ax.set_ylabel(r"$Q_m$")
    ax.set_aspect("equal")
    ax.set_title(r"(b) $r_U(Q_e,Q_m)$ a $M=1,\gamma=0.05,K=4,q=0.5$ fijos:" "\n"
                 "esta SÍ distingue la mezcla de carga", fontsize=10)

    fig.suptitle("Mapa de parámetros en el plano de cargas: qué depende de la mezcla "
                 r"$(Q_e,Q_m)$ y qué no", fontsize=11.5, y=1.02)
    fig.tight_layout()
    _save(fig, "ideas_2_3_mapa_Qe_Qm")
    plt.close(fig)


# ======================================================================
# FIGURAS 2.4/2.5 -- (des)existencia de ISCO y la órbita circular inestable vs. gamma
# ======================================================================
def make_figura_2_4_2_5():
    print("\nFiguras 2.4/2.5: existencia de ISCO vs. gamma + rU(gamma), EU(gamma)")

    def extrema(gam_, K_=8.0, q_=0.0):
        """Cuenta extremos (min/max) de V+(r;K) entre r_+ y r_++ a gamma_ dado. A
        gamma=0 (RN puro, sin quintaesencia) r_++ -> infinito y horizons() sólo
        devuelve r_-, r_+: se usa r_+ como límite inferior y un corte finito grande
        como límite superior en ese caso especial."""
        if gam_ == 0.0:
            rh = horizons(Qe, Qm, M, 0.0)
            rp_ = rh[rh > 0][-1]
            rpp_ = 400.0 * rp_  # corte finito arbitrario, muy lejos, para el caso RN puro
        else:
            rh = horizons(Qe, Qm, M, gam_)
            r_ext = rh[rh > 0]
            rp_, rpp_ = r_ext[-2], r_ext[-1]
        rs = np.linspace(rp_ * 1.0005, rpp_ * 0.99995, 40000)
        vs = V_pm(rs, K_, q_, Qe, Qm, m, gam_, "+")
        d = np.diff(vs)
        sign = np.sign(d)
        turns = np.where(np.diff(sign) != 0)[0]
        kinds = ["max" if vs[t] > vs[t - 1] else "min" for t in turns]
        return list(zip(rs[turns], kinds))

    # barrido fino cerca de gamma=0 para mostrar la desaparicion abrupta del minimo
    gammas_finos = np.concatenate([[0.0], np.geomspace(1e-4, 0.05, 25)])
    n_extrema = []
    for g_ in gammas_finos:
        ex = extrema(g_)
        n_extrema.append(len(ex))
    print("  gamma -> n° de extremos de V+(r) (K=8, partícula neutra):")
    for g_, n_ in zip(gammas_finos[:8], n_extrema[:8]):
        print(f"    gamma={g_:.5f}: {n_} extremos")
    print(f"    ... gamma={gammas_finos[-1]:.4f}: {n_extrema[-1]} extremos")
    assert n_extrema[0] == 2, "A gamma=0 debería existir el par estable+inestable (ISCO)"
    assert all(n <= 1 for n in n_extrema[1:]), \
        "Para gamma>0 no debería sobrevivir ningún mínimo estable"
    print("  -> OK: el mínimo (órbita estable) sólo existe exactamente en gamma=0; "
          "para cualquier gamma>0 probado, desaparece.")

    # rU(gamma), EU(gamma) de la UNICA orbita circular que sobrevive, a K=4 fijo (caso
    # de referencia con particula cargada q=0.5). Nota: para gamma<~0.002 el caso
    # CARGADO (a diferencia del neutro de los paneles a/b) todavia tiene una ventana muy
    # angosta con estructura de 3 extremos (un maximo lejano en r~100 domina brevemente
    # sobre el maximo cercano al horizonte) -- es una bifurcacion real, no un bug, pero
    # arrancamos el barrido despues de esa ventana para mostrar con claridad la rama
    # fisicamente relevante (K=4, q=0.5 es el caso de referencia de la tesina).
    gammas = np.linspace(3e-3, 0.08, 40)
    rU_g, EU_g = [], []
    for g_ in gammas:
        rh = horizons(Qe, Qm, M, g_)
        r_ext = rh[rh > 0]
        rp_, rpp_ = r_ext[-2], r_ext[-1]
        res = minimize_scalar(lambda r: -V_pm(r, K, q, Qe, Qm, m, g_, "+"),
                               bounds=(rp_ * 1.005, rpp_ * 0.995), method="bounded",
                               options={"xatol": 1e-11})
        rU_g.append(res.x)
        EU_g.append(V_pm(res.x, K, q, Qe, Qm, m, g_, "+"))
    rU_g, EU_g = np.array(rU_g), np.array(EU_g)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))

    # panel (a): V+(r) a distintos gamma, K=8, q=0 (neutra) -- muestra la desaparicion
    ax = axes[0]
    K_show = 8.0
    r_min_g0 = 61.5338395106585
    v_min_g0 = V_pm(r_min_g0, K_show, 0.0, Qe, Qm, m, 0.0, "+")
    for g_, c, ls in [(0.0, "black", "-"), (0.001, "tab:blue", "--"),
                       (0.01, "tab:orange", "--"), (0.05, "tab:red", "--")]:
        rh = horizons(Qe, Qm, M, g_)
        r_ext = rh[rh > 0]
        if g_ == 0.0:
            rp_, r_hi = r_ext[-1], 90.0
        else:
            rp_, rpp_ = r_ext[-2], r_ext[-1]
            r_hi = min(rpp_ * 0.999, 90.0)
        rs = np.geomspace(rp_ * 1.001, r_hi, 4000)
        vs = V_pm(rs, K_show, 0.0, Qe, Qm, m, g_, "+")
        ax.plot(rs, vs, color=c, ls=ls, lw=1.5, label=fr"$\gamma={g_:g}$")
    ax.plot([r_min_g0], [v_min_g0], "o", color="black", ms=6, zorder=5)
    ax.annotate("mínimo (ISCO)\nsólo a $\\gamma=0$", (r_min_g0, v_min_g0),
                textcoords="offset points", xytext=(-45, 10), fontsize=8, ha="center")
    ax.set_xscale("log")
    ax.set_xlim(1.9, 90)
    ax.set_xlabel(r"$r$")
    ax.set_ylabel(r"$V_+(r)$ (partícula neutra, $K=8$)")
    ax.legend(fontsize=8.5)
    ax.set_title(r"(a) el mínimo (órbita circular ESTABLE, en $r\approx61.5$)"
                 "\nsólo existe en $\\gamma=0$", fontsize=10.3)

    # panel (b): n° de extremos vs gamma (log-x) -- salto abrupto de 2 a 1
    ax = axes[1]
    ax.plot(gammas_finos, n_extrema, "o-", color="black", ms=4, lw=1.0)
    ax.set_xscale("symlog", linthresh=1e-4)
    ax.set_yticks([1, 2])
    ax.set_ylim(0.7, 2.3)
    ax.set_xlabel(r"$\gamma$")
    ax.set_ylabel("n° de extremos de $V_+(r)$")
    ax.set_title("(b) transición: 2 extremos (ISCO existe)\n"
                 r"$\to$ 1 extremo (sin ISCO) en $\gamma=0^+$", fontsize=10.3)

    # panel (c): rU(gamma), EU(gamma) de la unica orbita que sobrevive (K=4,q=0.5)
    ax = axes[2]
    ax2 = ax.twinx()
    l1, = ax.plot(gammas, rU_g, color="tab:blue", lw=1.6, label=r"$r_U(\gamma)$")
    l2, = ax2.plot(gammas, EU_g, color="tab:red", lw=1.6, ls="--", label=r"$E_U(\gamma)$")
    ax.axvline(gam, color="gray", lw=0.9, ls=":")
    ax.set_xlabel(r"$\gamma$")
    ax.set_ylabel(r"$r_U(\gamma)$", color="tab:blue")
    ax2.set_ylabel(r"$E_U(\gamma)$", color="tab:red")
    ax.tick_params(axis="y", labelcolor="tab:blue")
    ax2.tick_params(axis="y", labelcolor="tab:red")
    ax.legend(handles=[l1, l2], fontsize=8.5, loc="center right")
    ax.set_title(r"(c) única órbita circular (inestable) que" "\n"
                 r"sobrevive, a $K=4,\,q=0.5$ fijos", fontsize=10.3)

    fig.suptitle("Existencia de órbitas circulares estables (ISCO) vs. quintaesencia: "
                 r"desaparecen para cualquier $\gamma>0$", fontsize=12, y=1.04)
    fig.tight_layout()
    _save(fig, "ideas_2_4_2_5_isco_vs_gamma")
    plt.close(fig)


# ======================================================================
# SECCION 4: metrica de Jacobi (idea 3.2) -- curvatura Gaussiana K_G(r)
# ======================================================================
def gaussian_curvature_diag(r, E_of_r, G_of_r, h=1e-5):
    """Curvatura Gaussiana de una metrica 2D diagonal ds^2 = E(r) dr^2 + G(r) dphi^2:

        K_G(r) = -1/(2 sqrt(E G)) * d/dr [ G' / sqrt(E G) ]

    calculada con diferencias finitas centradas (h fijo). E_of_r, G_of_r: funciones
    escalares de r (numpy-vectorizables). Verificada contra la esfera de radio a
    (E=a^2, G=a^2 sin^2(r) -> K_G=1/a^2 en todo punto) al arrancar el script -- ver
    autotest mas abajo.
    """
    r = np.atleast_1d(np.asarray(r, dtype=float))

    def Gp(rr):
        return (G_of_r(rr + h) - G_of_r(rr - h)) / (2 * h)

    def integrand(rr):
        return Gp(rr) / np.sqrt(E_of_r(rr) * G_of_r(rr))

    dintegrand = (integrand(r + h) - integrand(r - h)) / (2 * h)
    return -1.0 / (2 * np.sqrt(E_of_r(r) * G_of_r(r))) * dintegrand


# autotest: esfera de radio a=2.3 -> K_G debe ser 1/a^2 en todo punto
_a_test = 2.3
_K_test = gaussian_curvature_diag(
    np.linspace(0.3, 2.8, 6),
    lambda r: _a_test**2 * np.ones_like(np.atleast_1d(r)),
    lambda r: _a_test**2 * np.sin(r)**2,
)
assert np.allclose(_K_test, 1.0 / _a_test**2, rtol=1e-4), \
    "gaussian_curvature_diag no reproduce la curvatura de la esfera"


def Lambda_Jacobi(r, E, q_=None, Qe_=None, m_=None, Qm_=None, gam_=None):
    """Factor conforme de la metrica de Jacobi (Gibbons 2016) para geodesicas
    temporales, extendido por acoplamiento minimo al caso de particula cargada:

        Lambda(r) = (E - q*Qe/r)^2 / B(r) - m^2

    de forma que dl_J^2 = Lambda(r) [ dr^2/B(r) + r^2 dphi^2 ] reproduce el mismo
    ambito accesible (Lambda>=0) que V_-(r) <= E <= V_+(r) del formalismo Hamilton-
    Jacobi ya usado en el resto del script -- es la MISMA fisica, solo reescrita como
    problema geodesico puramente espacial de curvatura variable."""
    q_ = q if q_ is None else q_
    Qe_ = Qe if Qe_ is None else Qe_
    m_ = m if m_ is None else m_
    Qm_ = Qm if Qm_ is None else Qm_
    gam_ = gam if gam_ is None else gam_
    Bv = B_of_r(r, Qe_, Qm_, M, gam_)
    return (E - q_ * Qe_ / r) ** 2 / Bv - m_**2


def make_figura_3_2():
    """Idea 3.2: curvatura Gaussiana K_G(r) de la metrica de Jacobi, caso dionico +
    quintaesencia, para el mismo E de referencia usado en el resto del proyecto
    (E=0.85, K=4 no interviene aca -- la metrica de Jacobi es puramente espacial, el
    momento angular de una geodesica particular en ella es libre, igual que en
    cualquier metrica riemanniana). Se verifica el codigo de curvatura contra la
    esfera (arriba) antes de aplicarlo al caso fisico, y se chequea que el signo de
    K_G cerca de r_U (orbita circular inestable) sea compatible con inestabilidad
    orbital (curvatura negativa -> geodesicas vecinas divergen exponencialmente,
    exactamente el comportamiento esperado de una orbita inestable)."""
    print("\nFigura 3.2: curvatura Gaussiana de la metrica de Jacobi K_G(r)")
    print(f"  autotest esfera (a={_a_test}): K_G calculado={_K_test[0]:.8f}, "
          f"1/a^2={1/_a_test**2:.8f}  -> OK, coincide.")

    E_ref = 0.85
    rh = horizons(Qe, Qm, M, gam)
    r_minus, r_plus, r_pp = rh[rh > 0]

    # region fisicamente accesible: Lambda(r) >= 0 (region clasicamente permitida)
    rs_scan = np.linspace(r_plus * 1.001, r_pp * 0.999, 4000)
    Lam_scan = Lambda_Jacobi(rs_scan, E_ref)
    accesible = Lam_scan >= 0
    r_acc = rs_scan[accesible]
    r_lo, r_hi = r_acc.min(), r_acc.max()
    tp_K4 = turning_points(E_ref)[1:]
    print(f"  region accesible (Lambda>=0, VALIDA PARA CUALQUIER L) a E={E_ref}: "
          f"r in [{r_lo:.4f}, {r_hi:.4f}]")
    print(f"  (nota: Lambda(r) no depende de L -- la metrica de Jacobi marginaliza el "
          f"momento angular; por eso esta banda es mas ancha que los puntos de retorno "
          f"de P5 a K=4 fijo, {tp_K4}, que SI son especificos de L=K=4 y quedan "
          f"contenidos adentro de esta banda como caso particular)")

    def E_of_r(r):
        return Lambda_Jacobi(r, E_ref) / B_of_r(r, Qe, Qm, M, gam)

    def G_of_r(r):
        return Lambda_Jacobi(r, E_ref) * r**2

    rs = np.linspace(r_lo + 1e-4, r_hi - 1e-4, 2000)
    KG = gaussian_curvature_diag(rs, E_of_r, G_of_r)

    # orbita circular inestable de referencia (K=4, q=0.5) para marcar en el grafico
    res = minimize_scalar(lambda r: -V_pm(r, K, q, Qe, Qm, m, gam, "+"),
                           bounds=(r_plus * 1.005, r_pp * 0.995), method="bounded",
                           options={"xatol": 1e-11})
    rU = res.x
    KG_at_rU = gaussian_curvature_diag(np.array([rU]), E_of_r, G_of_r)[0] \
        if r_lo < rU < r_hi else None
    if KG_at_rU is not None:
        signo = "negativa" if KG_at_rU < 0 else "positiva"
        print(f"  K_G(r_U={rU:.4f}) = {KG_at_rU:.6f} ({signo}) -- "
              f"{'compatible' if KG_at_rU < 0 else 'ATENCION: no compatible'} con "
              f"orbita circular inestable (se espera curvatura negativa).")

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8))

    ax = axes[0]
    ax.plot(rs, KG, color="tab:purple", lw=1.7)
    ax.axhline(0, color="gray", lw=0.8, ls="-")
    ax.axvline(r_plus, color="black", lw=1.0, ls=":", label=r"$r_+$")
    for rt in tp_K4:
        ax.axvline(rt, color="tab:green", lw=0.8, ls=":", alpha=0.7)
    ax.axvline(tp_K4[0], color="tab:green", lw=0.8, ls=":", alpha=0.7,
               label=r"retorno $P_5$, $K=4$ (caso particular)")
    if r_lo < rU < r_hi:
        ax.axvline(rU, color="tab:red", lw=1.0, ls="--", label=r"$r_U$ (órbita inestable)")
    ax.set_xlabel(r"$r$")
    ax.set_ylabel(r"$K_G(r)$")
    ax.set_title(f"(a) curvatura Gaussiana de la métrica de Jacobi\n"
                 f"($E={E_ref}$, caso diónico $+$ quintaesencia)", fontsize=10.3)
    ax.legend(fontsize=8.5)

    ax = axes[1]
    ax.plot(rs, KG, color="tab:purple", lw=1.7, label=r"$\gamma=0.05$ (diónico + quintaesencia)")
    # region accesible propia del caso gamma=0 (con quintaesencia apagada, a mismo E,
    # el propio Lambda(r) tiene SU PROPIO punto de retorno donde Lambda->0 y la
    # curvatura de Jacobi diverge por construccion -- es un efecto geometrico conocido
    # del enfoque de Jacobi-Maupertuis, no un error de codigo -- por eso se recorta el
    # dominio de esta curva lejos de sus propios bordes, en vez de reusar "rs".
    rh0 = horizons(Qe, Qm, M, 0.0)
    rp0 = rh0[rh0 > 0][-1]
    rs0_scan = np.linspace(rp0 * 1.001, rp0 * 30, 6000)
    Lam0_scan = Lambda_Jacobi(rs0_scan, E_ref, gam_=0.0)
    acc0 = rs0_scan[Lam0_scan >= 0]
    r0_lo, r0_hi = acc0.min() * 1.02, acc0.max() * 0.94
    rs0 = np.linspace(r0_lo, r0_hi, 2000)
    KG_g0 = gaussian_curvature_diag(
        rs0,
        lambda r: Lambda_Jacobi(r, E_ref, gam_=0.0) / B_of_r(r, Qe, Qm, M, 0.0),
        lambda r: Lambda_Jacobi(r, E_ref, gam_=0.0) * r**2,
    )
    ax.plot(rs0, KG_g0, color="black", lw=1.4, ls="--", label=r"$\gamma=0$ (mismo $E$, sin quintaesencia)")
    ax.axhline(0, color="gray", lw=0.8)
    ax.set_xlim(r_lo, min(r_hi, r0_hi))
    ax.set_ylim(min(KG.min(), KG_g0.min()) * 1.15, 0.01)
    ax.set_xlabel(r"$r$")
    ax.set_ylabel(r"$K_G(r)$")
    ax.set_title("(b) efecto de la quintaesencia sobre $K_G(r)$", fontsize=10.3)
    ax.legend(fontsize=8.5)

    fig.suptitle("Interpretación geométrica de la (in)estabilidad orbital: curvatura "
                 "Gaussiana de la métrica de Jacobi", fontsize=12, y=1.02)
    fig.tight_layout()
    _save(fig, "ideas_3_2_curvatura_jacobi")
    plt.close(fig)


# ======================================================================
# SECCION 5: diagrama de embedding (idea 3.3)
# ======================================================================
def make_figura_3_3():
    """Idea 3.3: diagrama de embedding de la geometria espacial (rebanada t=const,
    theta=pi/2) del caso dionico + quintaesencia, via z(r) = integral sqrt(1/B(r)-1) dr
    (paraboloide de Flamm generalizado). Se verifica dz/dr calculado por diferencias
    finitas de la z(r) integrada numericamente contra el integrando analitico antes de
    graficar.

    IMPORTANTE (chequeo de signo hecho ANTES de graficar, ver B_of_r evaluado en varios
    r): a diferencia de Schwarzschild/RN puro, con gamma>0 la region B(r)>0 (donde el
    embedding tiene sentido, ya que 1/B(r)-1>=0 exige 0<B(r)<=1) es la FRANJA FINITA
    (r_+, r_++) -- no "afuera de r_++" como en una primera lectura ingenua del signo de
    -gamma*r. Mas alla de r_++, B(r) vuelve a ser negativo (r_++ actua como un
    horizonte cosmologico tipo de-Sitter). Por eso el embedding con quintaesencia es
    una superficie CERRADA Y ACOTADA entre r_+ y r_++ (con tangente vertical, pero
    z finito, en ambos bordes), mientras que sin quintaesencia (gamma=0) B(r)->1 y la
    superficie es el paraboloide de Flamm estandar, abierto e ilimitado hacia r->infinito."""
    print("\nFigura 3.3: diagrama de embedding z(r) = integral sqrt(1/B(r)-1) dr")

    rh = horizons(Qe, Qm, M, gam)
    r_minus, r_plus, r_pp = rh[rh > 0]
    print(f"  chequeo de signo: B(r) en el punto medio (r_+,r_++)="
          f"{B_of_r((r_plus + r_pp) / 2, Qe, Qm, M, gam):.4f} (>0, correcto); "
          f"B(1.5*r_++)={B_of_r(1.5 * r_pp, Qe, Qm, M, gam):.4f} (<0 -- confirma que "
          f"la region fisica del embedding es la franja FINITA (r_+,r_++), no 'afuera "
          f"de r_++' como en RN puro)")

    def integrand(r):
        Bv = B_of_r(r, Qe, Qm, M, gam)
        val = 1.0 / Bv - 1.0
        return np.sqrt(np.clip(val, 0.0, None))

    from scipy.integrate import cumulative_trapezoid

    eps = 3e-4
    r_start, r_end = r_plus * (1 + eps), r_pp * (1 - eps)
    rs = np.linspace(r_start, r_end, 4000)
    integ_vals = integrand(rs)
    z = cumulative_trapezoid(integ_vals, rs, initial=0.0)

    # verificacion: dz/dr (diferencias finitas centradas de z ya integrada) debe
    # coincidir con el integrando analitico sqrt(1/B-1), lejos de los bordes (donde la
    # derivada diverge y las diferencias finitas pierden precision por construccion)
    dz_dr_numeric = np.gradient(z, rs)
    interior = slice(200, -200)
    err = np.max(np.abs(dz_dr_numeric[interior] - integ_vals[interior]))
    print(f"  chequeo dz/dr (región interior, lejos de los bordes verticales): "
          f"max|dz/dr(numérico) - sqrt(1/B-1)(analítico)| = {err:.2e}")
    assert err < 5e-3, "dz/dr numerico no coincide con el integrando analitico"
    print("  -> OK, coincide (embedding consistente con B(r)).")

    # version gamma=0 (RN dionico puro) para comparar: aca B(r)->1 y el embedding se
    # extiende sin cota hasta r->infinito (paraboloide de Flamm estandar)
    def integrand_g0(r):
        Bv = B_of_r(r, Qe, Qm, M, 0.0)
        val = 1.0 / Bv - 1.0
        return np.sqrt(np.clip(val, 0.0, None))

    rh0 = horizons(Qe, Qm, M, 0.0)
    rp0 = rh0[rh0 > 0][-1]
    r_end0 = r_pp * 2.5
    rs0 = np.linspace(rp0 * (1 + eps), r_end0, 4000)
    z0 = cumulative_trapezoid(integrand_g0(rs0), rs0, initial=0.0)

    fig = plt.figure(figsize=(12.5, 5.6))

    # panel (a): perfil z(r) 2D, diónico+quintaesencia (franja acotada) vs diónico puro
    ax1 = fig.add_subplot(1, 2, 1)
    ax1.plot(rs, z, color="tab:purple", lw=1.8, label=r"$\gamma=0.05$: franja finita $(r_+,r_{++})$")
    ax1.plot(rs0, z0, color="black", lw=1.4, ls="--", label=r"$\gamma=0$: paraboloide de Flamm estándar")
    ax1.axvline(r_plus, color="tab:purple", lw=0.8, ls=":")
    ax1.axvline(r_pp, color="tab:purple", lw=0.8, ls=":")
    ax1.axvline(rp0, color="black", lw=0.8, ls=":")
    ax1.set_xlabel(r"$r$")
    ax1.set_ylabel(r"$z(r)$")
    ax1.set_title("(a) perfil de embedding $z(r)$\n"
                  r"la quintaesencia acota la geometría entre $r_+$ y $r_{++}$",
                  fontsize=10.1)
    ax1.legend(fontsize=8.5, loc="upper left")

    # panel (b): superficie de revolucion 3D -- franja acotada, cerrada, con tangente
    # vertical (pero z finito) en ambos bordes r_+ y r_++
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    n_phi = 90
    phis = np.linspace(0, 2 * np.pi, n_phi)
    Rm, Pm = np.meshgrid(rs, phis)
    Zm = np.tile(z, (n_phi, 1))
    Xm = Rm * np.cos(Pm)
    Ym = Rm * np.sin(Pm)
    ax2.plot_surface(Xm, Ym, Zm, cmap="viridis", linewidth=0, antialiased=True, alpha=0.92)
    th = np.linspace(0, 2 * np.pi, 200)
    ax2.plot(r_plus * np.cos(th), r_plus * np.sin(th), np.zeros_like(th),
              color="black", lw=1.6, label=r"$r_+$")
    ax2.plot(r_pp * np.cos(th), r_pp * np.sin(th), np.full_like(th, z[-1]),
              color="red", lw=1.6, label=r"$r_{++}$")
    ax2.set_xlabel("$x$")
    ax2.set_ylabel("$y$")
    ax2.set_zlabel("$z$")
    ax2.set_title("(b) superficie de revolución: franja cerrada\n"
                  r"entre $r_+$ (abajo) y $r_{++}$ (arriba)", fontsize=10.3)
    ax2.legend(fontsize=8.5, loc="upper right")
    ax2.view_init(elev=18, azim=-60)

    fig.suptitle("Diagrama de embedding: geometría espacial (no causal) del caso "
                 "diónico + quintaesencia", fontsize=12.2, y=1.02)
    fig.tight_layout()
    _save(fig, "ideas_3_3_embedding")
    plt.close(fig)


# ======================================================================
# SECCION 6: mapa de topologia orbital en el plano (K,E) (idea 3.4)
# ======================================================================
def make_figura_3_4():
    """Idea 3.4: mapa del plano (K,E) clasificando el numero de raices reales
    positivas del polinomio quintico P5(r;E,K) (ya derivado y verificado en el
    capitulo 7 de la tesina, reutilizado tal cual via turning_points()). Distingue
    la region de "libracion trans-horizonte" (3 raices reales positivas -- la orbita
    periodica que rebota entre r_- y un radio de retorno externo, usada en la idea
    1.2) de la region de "plunge/dispersión directa" (1 raiz). Marca el punto de
    referencia (K=4, E=0.85) usado en el resto del proyecto y en la propia Figura 3.1
    de la tesina."""
    print("\nFigura 3.4: mapa de topología orbital en el plano (K,E) vía raíces de P5(r)")

    Ks = np.linspace(0.5, 10.0, 220)
    Es = np.linspace(0.55, 1.15, 220)
    n_roots = np.zeros((len(Es), len(Ks)), dtype=int)
    for i, E_ in enumerate(Es):
        for j, K_ in enumerate(Ks):
            n_roots[i, j] = len(turning_points(E_, K_=K_))

    # verificacion puntual: el caso de referencia (K=4, E=0.85) debe caer en la
    # region de 3 raices (libracion), coincidiendo con turning_points ya verificado
    # contra la Figura 3.1 de la tesina en la Seccion 3 de este script
    tp_ref = turning_points(0.85, K_=4.0)
    print(f"  punto de referencia (K=4, E=0.85): turning_points -> {np.round(tp_ref, 4)} "
          f"({len(tp_ref)} raíces reales positivas)")
    assert len(tp_ref) == 3, "el punto de referencia debería estar en la región de 3 raíces"
    print("  -> OK, cae en la región de libración trans-horizonte (idea 1.2), como se esperaba.")

    fig, ax = plt.subplots(figsize=(7.4, 6.0))
    levels = [0.5, 1.5, 2.5, 3.5, 4.5]
    cmap = mpl.colors.ListedColormap(["#eeeeee", "#a6cee3", "#fdbf6f", "#fb9a99"])
    cf = ax.contourf(Ks, Es, n_roots, levels=levels, cmap=cmap)
    cbar = fig.colorbar(cf, ax=ax, ticks=[1, 2, 3, 4])
    cbar.set_label("n° de raíces reales positivas de $\\mathcal{P}_5(r)$")
    ax.contour(Ks, Es, n_roots, levels=[1.5, 2.5, 3.5], colors="black", linewidths=0.8)
    ax.plot([4.0], [0.85], "o", color="black", ms=8, zorder=5)
    ax.annotate("$(K,E)=(4,\\,0.85)$\ncaso de referencia\n(Fig. 3.1 de la tesina)",
                (4.0, 0.85), textcoords="offset points", xytext=(14, -38), fontsize=8.5)
    ax.set_xlabel(r"$K$ (momento angular efectivo)")
    ax.set_ylabel(r"$E$ (energía por unidad de masa)")
    ax.set_title("Topología orbital radial: raíces reales positivas de $\\mathcal{P}_5(r)$\n"
                 "(3 raíces = libración trans-horizonte; 1 raíz = dispersión/plunge directo)",
                 fontsize=10.8)
    fig.tight_layout()
    _save(fig, "ideas_3_4_mapa_KE_topologia")
    plt.close(fig)


# ======================================================================
# EJECUCION COMPLETA
# ======================================================================
if __name__ == "__main__":
    setup_fonts()
    print("=" * 78)
    print("Generando las 11 figuras (ideas 1.1-1.5, 2.1, 2.3, 2.4/2.5, 3.2-3.4)")
    print("=" * 78)

    make_figura_1_1()
    orb_1_2 = make_figura_1_2()
    make_figura_1_3(orb_1_2)
    make_figura_1_4()
    make_figura_1_5()
    make_figura_2_1()
    make_figura_2_3()
    make_figura_2_4_2_5()
    make_figura_3_2()
    make_figura_3_3()
    make_figura_3_4()

    print("\n" + "=" * 78)
    print(f"Listo. Todas las figuras (.png + .pdf) guardadas en: {OUT_DIR}")
    print("=" * 78)
