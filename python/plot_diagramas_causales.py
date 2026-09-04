#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Diagramas de Penrose (causales) para la tesina, adaptados de las Figuras 11, 12 y 13
del documento de termodinamica de tu companero ("Thermodynamics of a Magnetically
Charged Black Hole Immersed in Quintessence"), pero con TUS parametros (caso dionico
Qe, Qm en vez de una sola Q magnetica, y gamma=0.05 en vez de 0.08).

La fisica de fondo es identica en ambos casos: B(r) = 1 - 2M/r + Q^2/r^2 - gamma*r,
con Q^2 = Qe^2 + Qm^2 en tu convencion dionica (ver capitulo 2 de tu tesina, ecuacion
2.32/2.38). Como el diagrama causal solo depende de que B(r) tenga tres raices reales
positivas (los tres horizontes), la construccion es exactamente la misma, solo cambian
los valores numericos de r_-, r_+, r_++.

COMO USAR
---------
    python3 plot_diagramas_causales.py

No recibe argumentos. Genera tres figuras (cada una en .png y .pdf) en "graficos/":

    Figura A -- orbitas_generales_cap2_construccion_penrose
                (adaptacion de la Figura 11 del companero): construccion paso a paso
                del diagrama conforme sobre el bloque estatico I (r_+ < r < r_++):
                (a) plano (r,t) con rayos nulos entrantes/salientes acumulandose
                    logaritmicamente contra los horizontes,
                (b) plano (r_*,t) con coordenada tortuga: los mismos rayos son ahora
                    rectas a 45 grados, pero el dominio es infinito,
                (c) compactificacion U=arctan(u), V=arctan(v) (con X=U+V, Y=V-U para
                    dibujar con el eje temporal vertical, la convencion estandar):
                    el bloque se convierte en un rombo con los cuatro horizontes en
                    sus cuatro aristas.

    Figura B -- orbitas_generales_cap2_cuatro_bloques
                (adaptacion de la Figura 12): los cuatro bloques causales de tu propia
                geometria (III: 0<r<r_-, II: r_-<r<r_+, I: r_+<r<r_++, IV: r>r_++),
                coloreados segun el signo de B(r) y con el caracter (espacial/temporal)
                de r indicado con una flecha.

    Figura C -- orbitas_generales_cap2_extension_maximal
                (adaptacion de la Figura 13): el mosaico periodico de bloques que
                resulta de pegar copias de I, II, III, IV a lo largo de sus horizontes
                compartidos, con TUS valores de r_-, r_+, r_++ etiquetados.

COMO CAMBIAR PARAMETROS
------------------------
Los parametros fisicos (M, Qe, Qm, gamma) estan en la Seccion 1 mas abajo. Cambialos
ahi y volve a correr el script.

NOTA IMPORTANTE
----------------
Las Figuras B y C son diagramas ESQUEMATICOS (topologicos): la forma de "rombo" de
cada bloque y su disposicion en el mosaico no salen de ninguna formula (son una
convencion de dibujo estandar para diagramas de Penrose), asi que estan construidas
directamente con parches de matplotlib, no integrando ninguna trayectoria. Lo unico
que sale de tus parametros son los VALORES de r_-, r_+, r_++ escritos en las etiquetas.
La Figura A si es cuantitativa: los rayos nulos y la coordenada tortuga se calculan a
partir de la formula analitica de r_*(r) (particion en fracciones parciales de 1/B(r),
identica en forma a la ecuacion 35 del documento del companero).
"""

import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch
from matplotlib.lines import Line2D

# ======================================================================
# SECCION 1: parametros fisicos (editar aqui)
# ======================================================================
M = 1.0
Qe = 0.48
Qm = 0.64
Q = np.sqrt(Qe**2 + Qm**2)
gam = 0.05

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "gráficos")
os.makedirs(OUT_DIR, exist_ok=True)


# ======================================================================
# SECCION 2: estilo / fuentes (EB Garamond, portable)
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
mpl.rcParams.update({"font.size": 11.0, "figure.dpi": 150, "font.family": "EB Garamond"})


def _save(fig, name):
    png_path = os.path.join(OUT_DIR, name + ".png")
    pdf_path = os.path.join(OUT_DIR, name + ".pdf")
    fig.savefig(png_path, bbox_inches="tight")
    fig.savefig(pdf_path, bbox_inches="tight")
    print(f"  guardado: {png_path}")
    print(f"  guardado: {pdf_path}")


# ======================================================================
# SECCION 3: fisica de fondo (horizontes, B(r), coordenada tortuga)
# ======================================================================
def horizons():
    roots = np.roots([-gam, 1.0, -2 * M, Q**2])
    real_roots = np.sort(roots[np.isreal(roots)].real)
    return real_roots  # r_-, r_+, r_++


def B_of_r(r):
    return 1 - 2 * M / r + Q**2 / r**2 - gam * r


R_MINUS, R_PLUS, R_PP = horizons()
_RS = {"-": R_MINUS, "+": R_PLUS, "++": R_PP}


def A_weights():
    """Ecuacion 35 del documento del companero: A_i = r_i^2 / prod_{j!=i}(r_i-r_j),
    con la identidad de verificacion suma_i A_i = 1 (viene de que r^2/prod(r-r_i) -> 1/r
    quando r->infinito, y expandiendo en fracciones parciales)."""
    A = {}
    for key, ri in _RS.items():
        otros = [rj for k, rj in _RS.items() if k != key]
        A[key] = ri**2 / np.prod([ri - rj for rj in otros])
    return A


A_I = A_weights()
assert abs(sum(A_I.values()) - 1.0) < 1e-10, "suma_i A_i debe ser exactamente 1"


def r_star(r):
    """Ecuacion 35: r_*(r) = -(1/gamma) * suma_i A_i * ln|r-r_i|."""
    r = np.asarray(r, dtype=float)
    s = np.zeros_like(r)
    for key, ri in _RS.items():
        s = s + A_I[key] * np.log(np.abs(r - ri))
    return -s / gam


def kappa_and_T():
    out = {}
    for key, ri in _RS.items():
        kappa = gam / (2 * abs(A_I[key]))
        out[key] = (kappa, kappa / (2 * np.pi))
    return out


print("Horizontes (tus parámetros dionicos): "
      f"r-={R_MINUS:.6f}, r+={R_PLUS:.6f}, r++={R_PP:.6f}")
print("Pesos A_i (verificación suma=1):", {k: round(v, 6) for k, v in A_I.items()},
      " suma =", round(sum(A_I.values()), 10))
for key, (kappa, T) in kappa_and_T().items():
    print(f"  horizonte {key}: kappa={kappa:.6f}, T={T:.6f}")


# ======================================================================
# FIGURA A (adaptacion de la Fig. 11): construccion del diagrama, bloque I
# ======================================================================
def make_figura_A():
    print("\nFigura A: construcción del diagrama conforme sobre el bloque I (r_+<r<r_++)")

    # grid de r con acumulacion exponencial cerca de ambos horizontes (necesaria porque
    # r_*(r) diverge logaritmicamente ahi): x en (-L,L), r = r_+ + (r_++-r_+)*sigmoide(x)
    L = 9.0
    x = np.linspace(-L, L, 2000)
    frac = 1 / (1 + np.exp(-x))
    r_grid = R_PLUS + (R_PP - R_PLUS) * frac
    rst_grid = r_star(r_grid)

    # familias de rayos nulos: salientes (u=cte, t=r_*+u0) y entrantes (v=cte, t=-r_*+v0)
    rst_span = rst_grid[-1] - rst_grid[0]
    offsets = np.linspace(-0.85, 0.85, 5) * rst_span

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 5.0))

    # --- panel (a): plano (r,t) ---
    ax = axes[0]
    for u0 in offsets:
        t = rst_grid + u0
        ax.plot(r_grid, t, color="tab:blue", lw=1.0)
    for v0 in offsets:
        t = -rst_grid + v0
        ax.plot(r_grid, t, color="tab:red", lw=1.0)
    ax.axvline(R_PLUS, color="black", lw=1.2)
    ax.axvline(R_PP, color="black", lw=1.2)
    ax.set_xlim(R_PLUS * 0.7, R_PP * 1.05)
    tspan = np.nanmax(np.abs(rst_grid)) * 1.15
    ax.set_ylim(-tspan, tspan)
    ax.set_xlabel(r"$r$")
    ax.set_ylabel(r"$t$")
    ax.set_title("(a) plano $(r,t)$\nlos rayos nulos se acumulan en los horizontes", fontsize=9.5)

    # --- panel (b): plano (r_*,t) ---
    ax = axes[1]
    for u0 in offsets:
        ax.plot(rst_grid, rst_grid + u0, color="tab:blue", lw=1.0)
    for v0 in offsets:
        ax.plot(rst_grid, -rst_grid + v0, color="tab:red", lw=1.0)
    ax.set_xlabel(r"$r_*$")
    ax.set_ylabel(r"$t$")
    ax.set_title(r"(b) plano $(r_*,t)$, $dr_*=dr/B$"
                 "\nrectas a 45°, pero dominio infinito", fontsize=9.5)

    # --- panel (c): compactificacion U=arctan(u), V=arctan(v), dibujado con
    #     X=U+V (horizontal, ~ r_*), Y=V-U (vertical, ~ t) -- la convencion estandar
    #     con el eje temporal vertical ---
    # NOTA: U,V viven cada uno en (-pi/2,pi/2) por construccion (son arctan de algo), asi
    # que ya estan automaticamente adentro del bloque -- no hace falta recortar nada, el
    # problema del primer intento no era falta de recorte sino que el rombo dibujado
    # (con vertices en +-pi/2) era la MITAD del tamano real: X=U+V, Y=V-U con U,V en
    # (-pi/2,pi/2) caen dentro del rombo de vertices (0,+-pi) y (+-pi,0), no (+-pi/2,0).
    # NOTA: los mismos "offsets" de (a)/(b) son demasiado grandes para el panel (c) --
    # arctan(u0) satura a +-pi/2 casi de inmediato para |u0| ~ O(rst_span), y las 5 curvas
    # colapsan visualmente sobre el borde. Para panel (c) se usa un juego de offsets mucho
    # mas chico (misma familia geometrica, solo reescalada) para que arctan quede en su
    # zona no saturada y las 5+5 curvas se distingan dentro del rombo.
    offsets_c = np.linspace(-0.003, 0.003, 5) * rst_span
    ax = axes[2]
    for u0 in offsets_c:
        v = 2 * rst_grid + u0
        U, V = np.arctan(u0), np.arctan(v)
        X, Y = U + V, V - U
        ax.plot(X, Y, color="tab:blue", lw=1.2)
    for v0 in offsets_c:
        u = -2 * rst_grid + v0
        U, V = np.arctan(u), np.arctan(v0)
        X, Y = U + V, V - U
        ax.plot(X, Y, color="tab:red", lw=1.2)
    # las 4 aristas del rombo (cada horizonte es una de las cuatro aristas)
    diamond = np.array([[0, np.pi], [np.pi, 0], [0, -np.pi], [-np.pi, 0], [0, np.pi]])
    ax.plot(diamond[:, 0], diamond[:, 1], color="black", lw=1.6)
    ax.text(0, np.pi + 0.20, r"$i^+$", ha="center", fontsize=10)
    ax.text(0, -np.pi - 0.30, r"$i^-$", ha="center", fontsize=10)
    ax.text(np.pi * 0.62, np.pi * 0.30, r"$r_{++}$", ha="center", fontsize=9.5)
    ax.text(-np.pi * 0.62, np.pi * 0.30, r"$r_+$", ha="center", fontsize=9.5)
    ax.set_xlim(-3.55, 3.55)
    ax.set_ylim(-3.75, 3.75)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("(c) $U=\\arctan u$, $V=\\arctan v$\nel infinito queda a distancia finita: ROMBO",
                 fontsize=9.5)

    fig.suptitle(r"Construcción del diagrama conforme sobre el bloque estático I "
                 fr"($M={M:g}$, $Q_e={Qe:g}$, $Q_m={Qm:g}$, $\gamma={gam:g}$: "
                 fr"$r_+={R_PLUS:.4f}$, $r_{{++}}={R_PP:.4f}$)", fontsize=11, y=1.03)
    fig.tight_layout()
    _save(fig, "orbitas_generales_cap2_construccion_penrose")
    plt.close(fig)


# ======================================================================
# FIGURA B (adaptacion de la Fig. 12): los cuatro bloques causales
# ======================================================================
def _diamond(cx, cy, w, h):
    return np.array([[cx, cy + h], [cx + w, cy], [cx, cy - h], [cx - w, cy], [cx, cy + h]])


def make_figura_B():
    print("\nFigura B: los cuatro bloques causales")
    fig, ax = plt.subplots(figsize=(13.0, 4.6))

    w, h = 1.1, 1.6
    centers = {"III": -4.5, "II": -1.5, "I": 1.5, "IV": 4.5}
    colors = {"III": "#fff2cc", "II": "#f8cfcf", "I": "#cfe2f3", "IV": "#d9ead3"}
    labels = {
        "III": (r"$0<r<r_-$", "estático, $B>0$\n$r$ espacial"),
        "II": (fr"$r_-<r<r_+$", "dinámico, $B<0$\n$r$ temporal (atrapado)"),
        "I": (fr"$r_+<r<r_{{++}}$", "estático, $B>0$\n$r$ espacial"),
        "IV": (fr"$r>r_{{++}}$", "dinámico, $B<0$\n$r$ temporal (expandiéndose)"),
    }

    for key, cx in centers.items():
        diam = _diamond(cx, 0, w, h)
        if key == "III":
            # bloque III es un triangulo (limitado por la singularidad r=0, no por otro horizonte)
            diam = np.array([[cx, h], [cx + w, 0], [cx, -h], [cx, h]])
        if key == "IV":
            # solo relleno aca -- los 4 bordes se dibujan a mano mas abajo (izquierdos solidos,
            # derechos punteados = infinito conforme) para que el trazo discontinuo sea visible
            # (superponer un trazo punteado sobre un borde solido ya dibujado no se distingue)
            ax.add_patch(Polygon(diam[:, :2], closed=True, facecolor=colors[key],
                                  edgecolor="none", zorder=2))
            ax.plot([cx - w, cx], [0, h], color="black", lw=1.3, zorder=2)
            ax.plot([cx - w, cx], [0, -h], color="black", lw=1.3, zorder=2)
            ax.plot([cx, cx + w], [h, 0], color="black", lw=1.4, ls=(0, (4, 2)), zorder=4)
            ax.plot([cx, cx + w], [-h, 0], color="black", lw=1.4, ls=(0, (4, 2)), zorder=4)
        else:
            ax.add_patch(Polygon(diam[:, :2], closed=True, facecolor=colors[key],
                                  edgecolor="black", lw=1.3, zorder=2))
        rango, caracter = labels[key]
        ax.text(cx, 0, key, ha="center", va="center", fontsize=15, fontweight="bold", zorder=3)
        # rango (negro) y caracter (gris, 2 lineas) apilados con va="top" desde un mismo
        # punto de partida para que el espaciado sea automatico y no se superpongan
        ax.text(cx, -h - 0.28, rango, ha="center", va="top", fontsize=9.5)
        ax.text(cx, -h - 0.62, caracter, ha="center", va="top", fontsize=8.3, color="#444444",
                linespacing=1.5)

        # flecha indicando el caracter de r: horizontal (espacial) para bloques estaticos,
        # vertical (temporal) para bloques dinamicos -- desplazada del centro para no pisar
        # la letra grande del bloque (I/II/III/IV)
        if key in ("I", "III"):
            y_arrow = 0.55
            x0 = cx - 0.5 if key == "I" else cx + 0.25
            x1 = cx + 0.5 if key == "I" else cx + 0.75
            ax.annotate("", xy=(x1, y_arrow), xytext=(x0, y_arrow),
                        arrowprops=dict(arrowstyle="->", color="#333333", lw=1.3))
            ax.text((x0 + x1) / 2, y_arrow + 0.16, r"$r$", fontsize=7, ha="center")
        else:
            x_arrow = cx - 0.7
            ax.annotate("", xy=(x_arrow, 0.85), xytext=(x_arrow, -0.85),
                        arrowprops=dict(arrowstyle="->", color="#333333", lw=1.3))
            ax.text(x_arrow - 0.22, 0, r"$r$", fontsize=7, ha="center", va="center", rotation=90)

        if key == "III":
            # singularidad r=0: linea ondulada en el borde izquierdo
            yy = np.linspace(-h, h, 200)
            xx = cx + 0.06 * np.sin(yy * 14)
            ax.plot(xx, yy, color="tab:red", lw=1.8, zorder=4)

    ax.set_xlim(-6.2, 6.2)
    ax.set_ylim(-2.9, 2.3)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(r"Los cuatro bloques causales "
                 fr"($M={M:g}$, $Q_e={Qe:g}$, $Q_m={Qm:g}$, $\gamma={gam:g}$: "
                 fr"$r_-={R_MINUS:.4f}$, $r_+={R_PLUS:.4f}$, $r_{{++}}={R_PP:.4f}$)",
                 fontsize=11.5)

    legend_elems = [
        Line2D([0], [0], color="tab:red", lw=2, label=r"singularidad $r=0$ (temporal)"),
        Line2D([0], [0], color="black", lw=1.4, ls=(0, (4, 2)), label=r"infinito conforme $\mathscr{I}^\pm$"),
    ]
    ax.legend(handles=legend_elems, loc="lower center", bbox_to_anchor=(0.5, -0.30),
              ncol=2, fontsize=8.5, frameon=False)

    fig.tight_layout()
    _save(fig, "orbitas_generales_cap2_cuatro_bloques")
    plt.close(fig)


# ======================================================================
# FIGURA C (adaptacion de la Fig. 13): extension analitica maximal
# ======================================================================
def make_figura_C():
    print("\nFigura C: extensión analítica maximal (mosaico periódico)")
    fig, ax = plt.subplots(figsize=(9.0, 11.0))

    s = 1.0  # "radio" (semi-diagonal) de cada bloque en el mosaico
    colors = {"I": "#cfe2f3", "II": "#f8cfcf", "III": "#fff2cc", "IV": "#d9ead3"}

    # el patron se repite con periodo 4 en la direccion vertical (I -> II -> III -> II(t-invertido) -> I)
    # y con periodo 2 en la horizontal (I <-> IV cruzando r_++), tal como en la Fig. 13 del companero
    n_rows = 9  # filas de bloques "romboidales" (cada fila intercalada)
    n_cols = 3  # columnas de celdas fundamentales

    def diamond_at(cx, cy):
        return np.array([[cx, cy + s], [cx + s, cy], [cx, cy - s], [cx - s, cy], [cx, cy + s]])

    # secuencia vertical de tipos de bloque (columna central, atravesando r_-, r_+ repetidamente)
    seq = ["I", "II", "III", "II", "I", "II", "III", "II", "I", "II", "III", "II", "I"]

    for row in range(len(seq)):
        cy = row * s
        block = seq[row]
        for col_index, cx0 in enumerate([-2 * s, 0.0, 2 * s]):
            # las columnas laterales representan las regiones IV (cosmologicas) que se
            # abren hacia los lados cada vez que se cruza r_++ desde un bloque I
            btype = block if col_index == 1 else ("IV" if block == "I" else None)
            if btype is None:
                continue
            cx = cx0
            diam = diamond_at(cx, cy)
            if btype == "III":
                diam_draw = np.array([[cx, cy + s], [cx + s, cy], [cx, cy - s], [cx - s, cy], [cx, cy + s]])
            else:
                diam_draw = diam
            ax.add_patch(Polygon(diam_draw[:, :2], closed=True, facecolor=colors[btype],
                                  edgecolor="black", lw=0.9, zorder=2))
            if btype == "III":
                yy = np.linspace(cy - s * 0.92, cy + s * 0.92, 120)
                xx = cx - s * 0.75 + 0.05 * np.sin((yy - cy) * 20)
                ax.plot(xx, yy, color="tab:red", lw=1.4, zorder=4)
            if btype == "IV":
                ax.plot([cx, cx + (s if col_index == 2 else -s)], [cy + s, cy], color="black", lw=1.0,
                        ls=(0, (3, 2)), zorder=4)
                ax.plot([cx, cx + (s if col_index == 2 else -s)], [cy - s, cy], color="black", lw=1.0,
                        ls=(0, (3, 2)), zorder=4)
            if col_index == 1:
                # OJO: (cx,cy) coincide exactamente con un vertice del rombo vecino (arriba o
                # abajo, segun toque -- asi es el mosaico de Kruskal: los rombos se tocan en un
                # punto). Si la etiqueta se pone justo en (cx,cy), las aristas del vecino que
                # convergen ahi atraviesan la letra y la desfiguran (se ve como "H"/"M"). Se
                # desplaza levemente para que quede lejos de ese punto de cruce.
                ax.text(cx, cy + 0.16 * s, btype, ha="center", va="center", fontsize=10,
                        fontweight="bold", zorder=5)

    # etiquetas de horizontes en las aristas centrales (entre columna central y laterales)
    for row in range(1, len(seq), 2):
        cy = row * s
        ax.text(0.55 * s, cy + 0.5, "", fontsize=1)  # placeholder de layout
    ax.text(s, s * 0.5, r"$r_{++}$", fontsize=9, ha="left", color="#333333")
    ax.text(-s, s * 4.5, r"$r_-$", fontsize=9, ha="right", color="#333333")
    ax.text(-s * 0.15, s * 2.5, r"$r_+$", fontsize=9, ha="right", color="#333333")

    ax.set_xlim(-3.3 * s, 3.3 * s)
    # margen extra abajo para que la leyenda no quede pisada por el ultimo romboide (fila 0)
    ax.set_ylim(-1.9 * s, (len(seq) - 0.5) * s)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(r"Extensión analítica maximal "
                 fr"($M={M:g}$, $Q_e={Qe:g}$, $Q_m={Qm:g}$, $\gamma={gam:g}$: "
                 fr"$r_-={R_MINUS:.4f}$, $r_+={R_PLUS:.4f}$, $r_{{++}}={R_PP:.4f}$)"
                 "\nel patrón se repite indefinidamente en ambas direcciones", fontsize=10.5)

    legend_elems = [
        Polygon([[0, 0]], facecolor=colors["I"], edgecolor="black", label=r"I: $r_+<r<r_{++}$ (estático)"),
        Polygon([[0, 0]], facecolor=colors["II"], edgecolor="black", label=r"II: $r_-<r<r_+$ (atrapado)"),
        Polygon([[0, 0]], facecolor=colors["III"], edgecolor="black", label=r"III: $0<r<r_-$ (estático)"),
        Polygon([[0, 0]], facecolor=colors["IV"], edgecolor="black", label=r"IV: $r>r_{++}$ (cosmológico)"),
    ]
    ax.legend(handles=legend_elems, loc="upper center", bbox_to_anchor=(0.5, -0.02),
              ncol=4, fontsize=8.3, frameon=False)

    fig.tight_layout()
    _save(fig, "orbitas_generales_cap2_extension_maximal")
    plt.close(fig)


# ======================================================================
if __name__ == "__main__":
    print(f"Guardando diagramas causales en: {OUT_DIR}")
    make_figura_A()
    make_figura_B()
    make_figura_C()
    print("\nListo. Se generaron 3 figuras (PNG + PDF cada una):")
    print("  orbitas_generales_cap2_construccion_penrose.{png,pdf}")
    print("  orbitas_generales_cap2_cuatro_bloques.{png,pdf}")
    print("  orbitas_generales_cap2_extension_maximal.{png,pdf}")
