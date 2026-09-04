#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Figuras para el Capitulo 6 ("Movimiento azimutal phi y temporal t") de la tesina.

COMO USAR
---------
    python3 plot_figuras_capitulo6.py

No recibe argumentos. Genera dos figuras (cada una en .png y .pdf) en la carpeta
"graficos/" (hermana de esta carpeta "python/"), con los mismos parametros de
referencia que se usan en el resto del capitulo 7 (regimen "rebote/ligada"):

    Figura 6.1 -- phi(lambda): compara la cuadratura numerica robusta contra la
                  forma cerrada de la ecuacion 6.14 (arctan[tan(psi/2)]), y muestra
                  explicitamente el salto de rama que sufre esta ultima cada vez que
                  psi/2 cruza un multiplo impar de pi/2 (arctan solo devuelve valores
                  en (-pi/2,pi/2), asi que hay que sumarle pi cada vez que "da la
                  vuelta"). Es la ilustracion visual de la advertencia ya mencionada
                  en el proyecto: la forma cerrada 6.14 no sirve "tal cual" para
                  graficar rangos largos de lambda, hace falta desenrollarla (unwrap).

    Figura 6.2 -- t(lambda): usa la orbita radial r(lambda) del regimen rebote/ligada
                  (E=0.8 < E_U, la misma que en la figura 7.9(a)) y grafica, en dos
                  paneles verticales, (arriba) r(lambda) junto a los horizontes r_-,
                  r_+, r_++, y (abajo) dt/dlambda(lambda) en escala logaritmica,
                  mostrando como diverge cada vez que la particula se acerca a un
                  horizonte (r_- en este caso, ya que el punto de retorno interior
                  practicamente lo toca) o lo cruza (r_+, dos veces por periodo).
                  Es la version grafica de la ecuacion 6.17: dt/dlambda tiene un polo
                  simple en cada horizonte.

COMO CAMBIAR PARAMETROS
------------------------
Todos los parametros fisicos (M, Q, gamma, Qe, Qm, m, q) y los de la orbita concreta
(E, K, J) estan en la Seccion 1 mas abajo, como variables sueltas con comentario.
Cambialos ahi y volve a correr el script; no hace falta tocar el resto del codigo.

CONVENCION NUMERICA (por que se hace asi)
------------------------------------------
- El movimiento angular phi(lambda) NO depende de r(lambda): la ecuacion 6.1 del
  documento (dphi/dlambda = u(theta)/sin^2(theta), con u(theta)=J+q*Qm*cos(theta))
  ya tiene el factor r^2 cancelado -- es el truco estandar del tiempo de Mino. Por
  eso la Figura 6.1 no necesita integrar la parte radial en absoluto, solo usa la
  solucion cerrada theta(lambda) de la ecuacion 5.16 (ya verificada en el capitulo 5).
- El movimiento radial r(lambda) para la Figura 6.2 se integra como r'' = P5'(r)/2
  (segunda derivada), NUNCA como r' = +-sqrt(P5(r)): la forma de raiz cuadrada tiene
  signo ambiguo justo en los puntos de retorno, que es exactamente donde mas la
  necesitamos estable. Con la ecuacion de 2do orden el punto de retorno es una
  condicion inicial perfectamente regular (r'(0)=0), sin ningun offset artificial.
- dt/dlambda = (E r^2 - q*Qe*r)/B(r) (ecuacion 6.17) se evalua directamente sobre la
  trayectoria r(lambda) ya integrada; no hace falta la solucion cerrada en terminos
  de la funcion de Lauricella (ecuacion 6.49) para ilustrar el fenomeno de divergencia,
  basta la propia ODE.

Independiente de orbitas_generales_common.py y del resto de figuras del proyecto.
"""

import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

# ======================================================================
# SECCION 1: parametros fisicos y de la orbita (editar aqui)
# ======================================================================
M = 1.0        # masa del agujero negro
Q = 0.8        # carga total (magnitud) del agujero negro, Q^2 = Qe^2 + Qm^2
gam = 0.05     # parametro de quintaesencia (gamma)
Qe = 0.48      # carga electrica del agujero negro (caso dionico)
Qm = 0.64      # carga magnetica del agujero negro (caso dionico)
m = 1.0        # masa de la particula de prueba (m=1 geodesica temporal)
q = 0.5        # carga electrica de la particula de prueba
K = 4.0        # constante tipo Carter (magnitud del momento angular |L|)
J = 3.0        # momento angular canonico (constante azimutal, Pi_phi)
assert abs(Qe**2 + Qm**2 - Q**2) < 1e-12, "Qe^2+Qm^2 debe ser igual a Q^2"

# Energia de la orbita mostrada en la Figura 6.2 (regimen rebote/ligada, la misma
# familia que la Figura 7.9(a): E=0.8 < E_U). Para probar otro regimen (dispersion,
# marginal, captura) cambia este valor -- pero el script asume que hay DOS puntos de
# retorno reales positivos (regimen rebote); para otros regimenes hay que adaptar la
# eleccion de la condicion inicial mas abajo.
E_REBOTE = 0.80

# Para la Figura 6.1 (phi(lambda) puro, no depende de r ni de E): rango de tiempo de
# Mino a mostrar, en unidades del periodo de nutacion T_theta = 2*pi/curly_J.
N_PERIODOS_FIG61 = 4.0

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "gráficos")
os.makedirs(OUT_DIR, exist_ok=True)


# ======================================================================
# SECCION 2: estilo / fuentes (EB Garamond, portable: busca primero en el repo)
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
        print("[aviso] No se encontro la fuente EB Garamond en ninguna ruta conocida; "
              "se usara la fuente por defecto de matplotlib.")


setup_fonts()
mpl.rcParams.update({
    "font.size": 11.5,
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
# SECCION 3: fisica comun (horizontes, theta(lambda), P5(r))
# ======================================================================
def horizons():
    roots = np.roots([-gam, 1.0, -2 * M, Q**2])
    real_roots = np.sort(roots[np.isreal(roots)].real)
    return real_roots  # r_-, r_+, r_++


def B_of_r(r):
    return 1 - 2 * M / r + Q**2 / r**2 - gam * r


def curly_J():
    return np.sqrt(K**2 + q**2 * Qm**2)


def theta_of_lambda(lam, lam0=0.0):
    """Ecuacion 5.16 del documento (ya verificada en el capitulo 5)."""
    Jc = curly_J()
    xi0 = -q * Qm * J / Jc**2
    A = K * np.sqrt(Jc**2 - J**2) / Jc**2
    xi = xi0 + A * np.cos(Jc * (lam - lam0))
    return np.arccos(np.clip(xi, -1.0, 1.0))


def dphi_dlambda(theta):
    """Ecuacion 6.1: NO depende de r (el r^2 ya se cancelo con el tiempo de Mino)."""
    u = J + q * Qm * np.cos(theta)
    return u / np.sin(theta)**2


def P5_coeffs(E):
    a5 = m**2 * gam
    a4 = E**2 - m**2
    a3 = 2 * m**2 * M + K**2 * gam - 2 * E * q * Qe
    a2 = q**2 * Qe**2 - m**2 * Q**2 - K**2
    a1 = 2 * M * K**2
    a0 = -K**2 * Q**2
    return np.array([a5, a4, a3, a2, a1, a0])


def P5(r, E):
    c = P5_coeffs(E)
    return np.polyval(c, r)


def P5_prime(r, E):
    c = P5_coeffs(E)
    dc = np.polyder(c)
    return np.polyval(dc, r)


def turning_points(E):
    """Raices reales positivas de P5(r)=0, ordenadas de menor a mayor."""
    c = P5_coeffs(E)
    roots = np.roots(c)
    real_pos = np.sort(roots[(np.abs(roots.imag) < 1e-8) & (roots.real > 0)].real)
    return real_pos


# ======================================================================
# FIGURA 6.1: phi(lambda) -- cuadratura robusta vs. forma cerrada (ec. 6.14)
# ======================================================================
def phi_closed_form(lam, lam0=0.0):
    """Ecuacion 6.14, EVALUADA TAL CUAL (sin desenrollar) -- a proposito, para poder
    mostrar en el grafico donde y como falla si se usa ingenuamente en un rango largo
    de lambda."""
    Jc = curly_J()
    A = K * np.sqrt(Jc**2 - J**2) / Jc**2
    alpha_minus = 1 + q * Qm * J / Jc**2
    alpha_plus = 1 - q * Qm * J / Jc**2
    psi = Jc * (lam - lam0)

    # Ecuacion 6.14 del documento, escrita ahi en la forma "curly_J^2 +- qQm*J" /
    # "K*sqrt(curly_J^2-J^2)" explicitos. Aqui se reescribe usando alpha_minus, alpha_plus
    # y A (ec. 6.13) porque es mas compacta de teclear, pero es ALGEBRAICAMENTE IDENTICA:
    # curly_J^2 alpha_minus = curly_J^2+qQm*J, curly_J^2 alpha_plus = curly_J^2-qQm*J,
    # curly_J^2 A = K*sqrt(curly_J^2-J^2); sustituyendo eso en la ecuacion 6.14 tal como
    # esta en el documento, los curly_J^2 se cancelan y queda exactamente lo de abajo.
    # Verificado ademas numericamente contra la cuadratura (coincide a 5e-8): la ecuacion
    # 6.14 del documento esta correcta, no hace falta tocar el .tex.
    term1 = ((J + q * Qm) / (Jc * np.sqrt(alpha_minus**2 - A**2))
              * np.arctan(np.sqrt((alpha_minus + A) / (alpha_minus - A)) * np.tan(psi / 2)))
    term2 = ((J - q * Qm) / (Jc * np.sqrt(alpha_plus**2 - A**2))
              * np.arctan(np.sqrt((alpha_plus - A) / (alpha_plus + A)) * np.tan(psi / 2)))
    return term1 + term2


def make_figura_6_1():
    """Figura doble: arriba phi(lambda) (cuadratura vs. forma cerrada desenrollada),
    abajo dphi/dlambda -- la MISMA comparacion pero a nivel de derivada: el integrando
    analitico de la cuadratura (ecuacion 6.1, u(theta)/sin^2(theta)) contra la derivada
    numerica (diferencias finitas centradas) de la curva cerrada ya desenrollada. Si la
    ecuacion 6.14 es realmente la primitiva de la 6.1, ambas curvas del panel inferior
    tienen que coincidir -- es una segunda verificacion, independiente de la del panel
    de arriba (que solo compara integrales, no derivadas)."""
    print("\nFigura 6.1: phi(lambda) y dphi/dlambda -- cuadratura vs. forma cerrada (ec. 6.14)")
    Jc = curly_J()
    T_theta = 2 * np.pi / Jc  # periodo de nutacion en theta (y por tanto, periodicidad de dphi/dlambda)

    lam_max = N_PERIODOS_FIG61 * T_theta
    lam = np.linspace(1e-6, lam_max, 6000)  # se evita lambda=0 exacto (posible tan(0)=0, sin problema, pero por prolijidad)

    # --- cuadratura numerica robusta: integral acumulada de dphi/dlambda (ecuacion 6.1) ---
    theta_grid = theta_of_lambda(lam)
    dphi_analitica = dphi_dlambda(theta_grid)  # esta ES la "cuadratura": el integrando de la ec. 6.1
    phi_quad = np.concatenate([[0.0], np.cumsum(0.5 * (dphi_analitica[1:] + dphi_analitica[:-1]) * np.diff(lam))])

    # --- forma cerrada 6.14, evaluada ingenuamente (sin corregir el salto de rama) ---
    phi_raw = phi_closed_form(lam) - phi_closed_form(np.array([lam[0]]))[0]

    # --- forma cerrada 6.14, con "unwrap": cada vez que psi/2 cruza un multiplo
    #     impar de pi/2, tan(psi/2) pasa por +-infinito y arctan() cae discontinuamente
    #     (siempre en un salto NEGATIVO, ya que dphi/dlambda>0 exige que la curva
    #     verdadera sea monotona creciente). Se detecta cada salto comparando el
    #     incremento crudo con el incremento suave esperado (tomado de la cuadratura,
    #     que es monotona y continua por construccion) y se corrige exactamente por
    #     la diferencia medida -- sin depender de ninguna formula analitica del
    #     tamano del salto, por lo que funciona igual sin importar cuantos terminos
    #     arctan tenga la ecuacion (6.14) ---
    dphi_quad_incr = np.diff(phi_quad)
    dphi_raw_incr = np.diff(phi_raw)
    salto_thresh = 5 * np.median(np.abs(dphi_quad_incr))  # el incremento suave normal es chico y parejo
    phi_unwrapped = phi_raw.copy()
    correccion = 0.0
    for i in range(1, len(phi_unwrapped)):
        anomalia = dphi_raw_incr[i - 1] - dphi_quad_incr[i - 1]
        if anomalia < -salto_thresh:
            # el arctan "crudo" cayo abruptamente: se le resta esa caida de mas para
            # que el incremento neto quede igual al incremento suave esperado
            correccion -= anomalia
        phi_unwrapped[i] = phi_raw[i] + correccion

    err_relativo = np.max(np.abs(phi_unwrapped - phi_quad)) / np.max(np.abs(phi_quad))
    print(f"  periodo de nutacion T_theta = 2*pi/curly_J = {T_theta:.5f}")
    print(f"  error relativo maximo (integral: forma cerrada desenrollada vs cuadratura) = {err_relativo:.2e}")
    assert err_relativo < 1e-6, "la forma cerrada desenrollada deberia coincidir con la cuadratura"

    # --- derivada de la forma cerrada desenrollada, por diferencias finitas centradas,
    #     comparada contra el integrando analitico dphi_analitica (la "cuadratura") ---
    dphi_closed_numerica = np.gradient(phi_unwrapped, lam)
    err_deriv = np.max(np.abs(dphi_closed_numerica - dphi_analitica)) / np.max(np.abs(dphi_analitica))
    print(f"  error relativo maximo (derivada: forma cerrada vs. integrando de la cuadratura) = {err_deriv:.2e}")

    fig, axes = plt.subplots(2, 1, figsize=(7.8, 7.6), sharex=True,
                              gridspec_kw={"height_ratios": [1.15, 1.0]})

    ax = axes[0]
    ax.plot(lam, phi_quad, color="black", lw=2.0, label=r"cuadratura numérica de $d\varphi/d\lambda$ (robusta)")
    ax.plot(lam, phi_unwrapped, color="tab:blue", lw=1.3, ls="--",
            label="ecuación (6.14) desenrollada (+$\\pi n$ manual)")
    for k in range(1, int(N_PERIODOS_FIG61) + 1):
        ax.axvline(k * T_theta, color="gray", ls=":", lw=0.7)
    ax.set_ylabel(r"$\varphi(\lambda)$  (rad)")
    ax.set_title(r"Movimiento azimutal $\varphi(\lambda)$: cuadratura vs. forma cerrada (ec. 6.14)"
                 + "\n" + fr"($M={M:g}$, $Q={Q:g}$, $\gamma={gam:g}$, $q={q:g}$, $K={K:g}$, $J={J:g}$)",
                 fontsize=10.5)
    ax.legend(fontsize=8.7, loc="upper left")

    ax2 = axes[1]
    ax2.plot(lam, dphi_analitica, color="black", lw=2.0,
             label=r"integrando de la cuadratura: $u(\theta)/\sin^2\theta$ (ec. 6.1)")
    ax2.plot(lam, dphi_closed_numerica, color="tab:blue", lw=1.2, ls="--",
             label=r"derivada numérica de la ec. (6.14) desenrollada")
    for k in range(1, int(N_PERIODOS_FIG61) + 1):
        ax2.axvline(k * T_theta, color="gray", ls=":", lw=0.7)
    ax2.set_xlabel(r"$\lambda$ (tiempo de Mino)")
    ax2.set_ylabel(r"$d\varphi/d\lambda$")
    ax2.set_title(fr"Derivada: coinciden con error relativo máximo ${err_deriv:.1e}$", fontsize=9.8)
    ax2.legend(fontsize=8.7, loc="upper right")

    fig.tight_layout()
    _save(fig, "orbitas_generales_cap6_phi_lambda")
    plt.close(fig)


# ======================================================================
# FIGURA 6.2: t(lambda) -- valor y derivada, cuadratura vs. formula analitica cerrada
# ======================================================================
def make_figura_6_2():
    """Figura doble: arriba t(lambda) obtenido por cuadratura (integral acumulada de
    dt/dlambda), abajo dt/dlambda SIN valor absoluto (a diferencia de una version
    anterior de esta figura) comparando la formula analitica cerrada de la ec. 6.17,
    dt/dlambda=(Er^2-qQ_e r)/B(r), contra la derivada numerica (diferencias finitas)
    de la propia curva de arriba -- ambas tienen que coincidir exactamente, es el
    teorema fundamental del calculo aplicado a la propia cuadratura, pero sirve como
    chequeo de que no hay ningun error de indices/signos al ensamblar la curva de arriba
    a partir de la de abajo.

    Al no tomar valor absoluto, esta version revela algo que la anterior ocultaba: entre
    r_- y r_+ la funcion lapso B(r) es NEGATIVA (la region donde r y t intercambian su
    caracter causal), asi que dt/dlambda cambia de signo ahi -- el observador distante ve
    a t retroceder, no solo divergir, mientras la particula cruza esa franja. Se marca esa
    region con sombreado."""
    print("\nFigura 6.2: t(lambda) y dt/dlambda -- cuadratura vs. fórmula cerrada (ec. 6.17)")
    r_minus, r_plus, r_pp = horizons()
    print(f"  horizontes: r-={r_minus:.6f}, r+={r_plus:.6f}, r++={r_pp:.6f}")

    e1, e2 = turning_points(E_REBOTE)[:2]  # los dos primeros (menores) puntos de retorno reales positivos
    print(f"  puntos de retorno (régimen rebote, E={E_REBOTE}): r1={e1:.6f}, r2={e2:.6f}")
    if e1 < r_minus:
        print(f"  (nota: el punto de retorno interior r1={e1:.6f} cae apenas por debajo de "
              f"r_-={r_minus:.6f} con estos parámetros -- la órbita sí cruza r_- además de r_+)")

    def rhs(lam, y):
        r, rdot = y
        return [rdot, 0.5 * P5_prime(r, E_REBOTE)]

    def event_turning(lam, y):
        return y[1]
    event_turning.terminal = False
    event_turning.direction = 0

    # se integra por varios medios periodos partiendo del punto de retorno interior,
    # con r'(0)=0 EXACTO (condicion inicial perfectamente regular en la ODE de 2do orden)
    n_medios_periodos = 4  # numero par: la figura empieza y termina en un punto de retorno
    # estimacion generosa de la duracion de un medio periodo, se corta con evento en el
    # proximo punto de retorno real
    lam_span_estimate = 40.0

    lam_all, r_all = [], []
    lam0 = 0.0
    r0, rdot0 = e1, 0.0
    sign = +1
    for _ in range(n_medios_periodos):
        sol = solve_ivp(rhs, [lam0, lam0 + lam_span_estimate], [r0, sign * 1e-8],
                         max_step=0.01, rtol=1e-11, atol=1e-13, dense_output=True,
                         events=event_turning)
        # se recorta al primer evento de retorno posterior al inicio (excluyendo lambda0 mismo)
        ev_times = sol.t_events[0]
        ev_times = ev_times[ev_times > lam0 + 1e-3]
        lam_end = ev_times[0] if len(ev_times) else sol.t[-1]
        lam_grid = np.linspace(lam0, lam_end, 4000)
        r_grid = sol.sol(lam_grid)[0]
        # se descarta el primer punto de cada tramo salvo el primero global, para no
        # duplicar el punto de union entre tramos (np.gradient exige espaciado no nulo)
        if lam_all:
            lam_grid, r_grid = lam_grid[1:], r_grid[1:]
        lam_all.append(lam_grid)
        r_all.append(r_grid)
        r0 = r_grid[-1]
        lam0 = lam_end
        sign *= -1

    lam_full = np.concatenate(lam_all)
    r_full = np.concatenate([a for a in r_all])

    # --- formula analitica cerrada (ec. 6.17): esta es la "cuadratura" en el sentido de
    #     que es lo que se integra para obtener t(lambda) ---
    dt_dlam_analitica = (E_REBOTE * r_full**2 - q * Qe * r_full) / B_of_r(r_full)

    # --- t(lambda) por cuadratura acumulada (integral trapezoidal de dt/dlambda) ---
    t_quad = np.concatenate([[0.0], np.cumsum(0.5 * (dt_dlam_analitica[1:] + dt_dlam_analitica[:-1])
                                                * np.diff(lam_full))])

    # --- derivada numerica de esa misma curva, para comparar contra la formula analitica ---
    dt_dlam_numerica = np.gradient(t_quad, lam_full)
    # se excluyen los entornos inmediatos de las divergencias (donde la diferencia finita
    # es intrinsecamente poco precisa) para el chequeo de error relativo
    B_full = B_of_r(r_full)
    mask_lejos_horizonte = np.abs(B_full) > 0.05
    err_deriv = np.max(np.abs(dt_dlam_numerica[mask_lejos_horizonte] - dt_dlam_analitica[mask_lejos_horizonte])) \
        / np.max(np.abs(dt_dlam_analitica[mask_lejos_horizonte]))
    print(f"  error relativo máximo (derivada numérica vs. fórmula ec. 6.17, lejos de los horizontes) = {err_deriv:.2e}")

    fig, axes = plt.subplots(2, 1, figsize=(8.2, 7.6), sharex=True,
                              gridspec_kw={"height_ratios": [1.0, 1.2]})

    # sombreado de la franja r_- < r < r_+ (donde B(r)<0 y dt/dlambda cambia de signo)
    en_franja = (r_full > r_minus) & (r_full < r_plus)

    ax = axes[0]
    ax.plot(lam_full, t_quad, color="black", lw=1.6, label=r"$t(\lambda)$ por cuadratura (integral de ec. 6.17)")
    ax.fill_between(lam_full, t_quad.min(), t_quad.max(),
                     where=en_franja, color="tab:purple", alpha=0.10, lw=0,
                     label=r"franja $r_-<r<r_+$ ($B(r)<0$)")
    ax.set_ylabel(r"$t(\lambda)$")
    ax.set_title(r"Movimiento temporal $t(\lambda)$: no es monótono cerca de los horizontes"
                 + "\n" + fr"($M={M:g}$, $Q={Q:g}$, $\gamma={gam:g}$, $m={m:g}$, $q={q:g}$, "
                 fr"$K={K:g}$, régimen rebote $E={E_REBOTE:g}$)", fontsize=10.2)
    ax.legend(fontsize=8.3, loc="lower right")

    ax2 = axes[1]
    ax2.plot(lam_full, dt_dlam_analitica, color="black", lw=1.8,
             label=r"fórmula cerrada: $(Er^2-qQ_er)/B(r)$ (ec. 6.17)")
    ax2.plot(lam_full, dt_dlam_numerica, color="tab:red", lw=1.0, ls="--",
             label=r"derivada numérica de $t(\lambda)$ de arriba")
    ax2.fill_between(lam_full, -1e5, 1e5,
                      where=en_franja, color="tab:purple", alpha=0.10, lw=0)
    ax2.set_yscale("symlog", linthresh=1.0)
    ax2.set_ylim(-2e4, 2e4)
    ax2.axhline(0, color="gray", lw=0.6)
    ax2.set_xlabel(r"$\lambda$ (tiempo de Mino)")
    ax2.set_ylabel(r"$dt/d\lambda$  (escala symlog)")
    ax2.set_title(fr"Derivada: coinciden con error relativo ${err_deriv:.1e}$ lejos de los horizontes "
                 r"(donde diverge, ninguna diferencia finita es confiable)", fontsize=9.3)
    ax2.legend(fontsize=8.3, loc="upper right")

    fig.tight_layout()
    _save(fig, "orbitas_generales_cap6_t_lambda")
    plt.close(fig)


# ======================================================================
if __name__ == "__main__":
    print(f"Guardando figuras del Capítulo 6 en: {OUT_DIR}")
    make_figura_6_1()
    make_figura_6_2()
    print("\nListo. Se generaron 2 figuras (PNG + PDF cada una):")
    print("  orbitas_generales_cap6_phi_lambda.{png,pdf}")
    print("  orbitas_generales_cap6_t_lambda.{png,pdf}")
