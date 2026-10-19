"""
Estilo compartido para las figuras del Capítulo 8 (tesina de Mauro Jelvez).

Convenciones (ver memoria de proyecto `tesis_estilo_graficos.md` y skill
`thesis-figure-generator`):
  - EB Garamond para todo el texto plano (títulos, ejes, leyendas, anotaciones).
  - El contenido matemático ($...$) se deja en mathtext por defecto (sin usetex).
  - Sin grillas (`ax.grid()` nunca se llama).
  - `\\mathcal{P}_5(r)` siempre con llaves explícitas.
  - Nunca el glifo unicode 𝒥 — se usa `J` plano.
"""
import numpy as np
import matplotlib as mpl
import matplotlib.font_manager as fm

# EB Garamond fue instalado a nivel de sistema (paquete fonts-ebgaramond) en este
# entorno; fontconfig ya la conoce, así que basta con fijar el nombre de familia.
_FONT_NAME = "EB Garamond"


def setup_style():
    """Configura matplotlib para todas las figuras del capítulo: fuente EB Garamond
    en texto plano, mathtext por defecto para fórmulas, sin grillas, tamaños
    consistentes para una tesina en formato carta/A4."""
    try:
        available = {f.name for f in fm.fontManager.ttflist}
        if _FONT_NAME not in available:
            # Reintentar registrando explícitamente los .ttf del paquete del sistema
            import glob
            for path in glob.glob("/usr/share/fonts/truetype/ebgaramond/EBGaramond12-*.ttf"):
                fm.fontManager.addfont(path)
    except Exception:
        pass

    mpl.rcParams["font.family"] = _FONT_NAME
    mpl.rcParams["mathtext.fontset"] = "cm"  # mathtext clásico, independiente de la fuente de texto
    # EB Garamond no tiene el glifo Unicode U+2212 (MINUS SIGN); usar el guion ASCII
    # normal para los signos negativos en ticks/anotaciones de texto plano.
    mpl.rcParams["axes.unicode_minus"] = False
    mpl.rcParams["figure.dpi"] = 140
    mpl.rcParams["savefig.dpi"] = 200
    mpl.rcParams["axes.titlesize"] = 13
    mpl.rcParams["axes.labelsize"] = 12
    mpl.rcParams["legend.fontsize"] = 10
    mpl.rcParams["xtick.labelsize"] = 10
    mpl.rcParams["ytick.labelsize"] = 10
    mpl.rcParams["axes.linewidth"] = 0.9
    mpl.rcParams["lines.linewidth"] = 1.8


def fix_log_minus(ax, axis="y"):
    """El formateador científico por defecto de un eje log usa \\mathdefault{...},
    que en mathtext resuelve al signo menos Unicode (U+2212) en la fuente de texto
    plano (EB Garamond) -- y esa fuente no lo tiene, lo que produce un glifo roto.
    Reemplaza el formateador por uno de texto plano (sin mathtext) que usa el
    guion ASCII normal, que sí existe en EB Garamond."""
    from matplotlib.ticker import FuncFormatter

    def _fmt(v, _pos):
        if v == 0:
            return "0"
        return f"{v:.0e}".replace("e-0", "e-").replace("e+0", "e")

    target = ax.yaxis if axis == "y" else ax.xaxis
    target.set_major_formatter(FuncFormatter(_fmt))
    target.set_minor_formatter(FuncFormatter(_fmt))


def save_fig(fig, base_path):
    """Guarda la figura en .pdf (vectorial, para editar trazos en Illustrator -- pedido
    explícito del usuario) y también en .png (solo para vista previa rápida en el chat).
    base_path va SIN extensión, p.ej. '/mnt/user-data/outputs/cap8_figuras/fig1_potencial'."""
    import os
    os.makedirs(os.path.dirname(base_path), exist_ok=True)
    pdf_path = base_path + ".pdf"
    png_path = base_path + ".png"
    fig.savefig(pdf_path)
    fig.savefig(png_path)
    return pdf_path, png_path


def no_grid(ax):
    """Nunca llamar ax.grid() -- esta función solo documenta la convención y
    asegura explícitamente que las grillas queden apagadas incluso si el estilo
    por defecto de matplotlib las hubiera activado."""
    ax.grid(False)
