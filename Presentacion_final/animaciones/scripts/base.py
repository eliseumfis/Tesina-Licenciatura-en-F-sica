"""Base común de las animaciones de la defensa (una por figura de la tesina).

Parámetros por defecto: M=1, Q=0.8 (Qe=0.48, Qm=0.64), gamma=0.05, m=1, q=0.5.
Capítulo 8: M=1, Q=0.3, gamma=0.001 (con Qe=0.18, Qm=0.24 en las órbitas fuera del ecuador).
Estilo: EB Garamond para el texto, mathtext para la matemática, sin grillas, fondo blanco.
Convención: A_t = -Qe/r.
"""
import os
import io
import sys
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

AQUI = os.path.dirname(os.path.abspath(__file__))
RAIZ = os.path.abspath(os.path.join(AQUI, "..", "..", ".."))
SALIDA = os.path.join(os.path.dirname(AQUI), "gifs")
PREVIEW = os.path.join(os.path.dirname(AQUI), "_preview")
os.makedirs(SALIDA, exist_ok=True)
os.makedirs(PREVIEW, exist_ok=True)

for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf", "EBGaramond-Bold.ttf"):
    p = os.path.join(RAIZ, "python", "fonts", f)
    if os.path.exists(p):
        font_manager.fontManager.addfont(p)

mpl.rcParams.update({
    "font.family": "EB Garamond",
    "font.size": 14,
    "axes.titlesize": 15,
    "axes.labelsize": 15,
    "legend.fontsize": 11,
    "legend.frameon": False,
    "axes.grid": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.direction": "in",
    "ytick.direction": "in",
})

# rutas de los scripts originales de las figuras nuevas (se reutilizan sus funciones)
for sub in ("TesinaParte2/cap08_observables/python", "TesinaParte2/cap08_fotones/python",
            "TesinaParte2/caps_1_2_4_5_7_apendices/python"):
    sys.path.insert(0, os.path.join(RAIZ, sub))

AZUL = "#1f4e9c"
CELESTE = "#6a9be0"
ROJO = "#c0392b"
VERDE = "#1e8449"
MORADO = "#7d3c98"
NARANJA = "#d68910"
GRIS = "#7f7f7f"
NEGRO = "#1a1a1a"

FIGSIZE = (10.0, 5.625)     # 16:9
DPI = 100

M, Q, Qe, Qm, GAMMA, m, q = 1.0, 0.8, 0.48, 0.64, 0.05, 1.0, 0.5


# ---------------------------------------------------------------------------
# geometría y dinámica
# ---------------------------------------------------------------------------
def B(r, M=M, Q=Q, g=GAMMA):
    return 1 - 2*M/r + Q**2/r**2 - g*r


def horizontes(M=M, Q=Q, g=GAMMA):
    if g == 0:
        d = M**2 - Q**2
        return [] if d < 0 else sorted([M - np.sqrt(d), M + np.sqrt(d)])
    rr = np.roots([-g, 1, -2*M, Q**2])
    return sorted(x.real for x in rr if abs(x.imag) < 1e-9 and x.real > 0)


def Vpm(r, K, q=q, Qe=Qe, M=M, Q=Q, g=GAMMA, m=m):
    s = np.sqrt(np.clip(B(r, M, Q, g)*(m**2 + K**2/r**2), 0, None))
    return q*Qe/r + s, q*Qe/r - s


def P5coef(E, K, q=q, Qe=Qe, M=M, Q=Q, g=GAMMA, m=m):
    """(dr/dlambda)^2 = P5(r), tiempo de Mino dlambda = dtau/r^2."""
    return [m**2*g, E**2 - m**2, 2*m**2*M + K**2*g - 2*E*q*Qe,
            -(m**2*Q**2 + K**2 - q**2*Qe**2), 2*M*K**2, -K**2*Q**2]


def raices_reales(coef):
    rr = np.roots(coef)
    return sorted(x.real for x in rr if abs(x.imag) < 1e-7)


def integra_radial(E, K, r0, lam_max, sgn=+1, npts=4000, rmin=None, rmax=None, **p):
    c = np.array(P5coef(E, K, **p))
    dc = np.polyder(c)
    v0 = sgn*np.sqrt(max(np.polyval(c, r0), 0.0))

    def f(l, y):
        return [y[1], 0.5*np.polyval(dc, y[0])]
    evs = []
    if rmin is not None:
        e1 = lambda l, y: y[0] - rmin
        e1.terminal = True
        evs.append(e1)
    if rmax is not None:
        e2 = lambda l, y: y[0] - rmax
        e2.terminal = True
        evs.append(e2)
    sol = solve_ivp(f, (0, lam_max), [r0, v0], t_eval=np.linspace(0, lam_max, npts),
                    rtol=1e-11, atol=1e-12, events=evs or None, method="DOP853")
    return sol.t, sol.y[0]


def theta_lambda(lam, K, J, q=q, Qm=Qm, lam0=0.0):
    """Solución cerrada: cos(theta) = xi0 + A cos(Jcal (lam - lam0))."""
    Jc = np.hypot(K, q*Qm)
    xi0 = -q*Qm*J/Jc**2
    A = K*np.sqrt(max(Jc**2 - J**2, 0))/Jc**2
    return np.arccos(np.clip(xi0 + A*np.cos(Jc*(lam - lam0)), -1, 1))


def phi_lambda(lam, K, J, q=q, Qm=Qm, lam0=0.0):
    th = theta_lambda(lam, K, J, q, Qm, lam0)
    f = (J + q*Qm*np.cos(th))/np.sin(th)**2
    return np.concatenate([[0], np.cumsum(0.5*(f[1:] + f[:-1])*np.diff(lam))])


def cono_xyz(r, psi, thc):
    """Órbita en el marco z || J: theta = theta_c, azimut psi."""
    return r*np.sin(thc)*np.cos(psi), r*np.sin(thc)*np.sin(psi), r*np.cos(thc)


# ---------------------------------------------------------------------------
# utilidades gráficas
# ---------------------------------------------------------------------------
def nueva_figura(nrows=1, ncols=1, **kw):
    kw.setdefault("figsize", FIGSIZE)
    fig, ax = plt.subplots(nrows, ncols, **kw)
    return fig, ax


def nota_parametros(fig, texto, y=0.015):
    fig.text(0.99, y, texto, ha="right", va="bottom", fontsize=10.5, color=GRIS)


def suave(x):
    """Rampa suave 0 -> 1 (para movimientos de cámara y barridos)."""
    x = np.clip(x, 0, 1)
    return 0.5 - 0.5*np.cos(np.pi*x)


def guarda_gif(fig, frames_func, nframes, nombre, fps=15, dpi=DPI, pausa_final=1.5,
               pausa_inicial=0.0, colores=200):
    """Renderiza los cuadros y guarda un GIF en bucle (paleta común, sin tramado)."""
    from PIL import Image
    imgs = []
    for i in range(nframes):
        frames_func(i)
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=dpi)
        buf.seek(0)
        imgs.append(Image.open(buf).convert("RGB"))
    plt.close(fig)
    idx = sorted(set(np.linspace(0, len(imgs) - 1, 6).astype(int)))
    w, h = imgs[0].size
    mont = Image.new("RGB", (w, h*len(idx)))
    for k, i in enumerate(idx):
        mont.paste(imgs[i], (0, h*k))
    pal = mont.quantize(colors=colores, method=Image.Quantize.MEDIANCUT)
    q_imgs = [im.quantize(palette=pal, dither=Image.Dither.NONE) for im in imgs]
    dur = [int(1000/fps)]*len(q_imgs)
    dur[0] += int(1000*pausa_inicial)
    dur[-1] += int(1000*pausa_final)
    ruta = os.path.join(SALIDA, nombre + ".gif")
    q_imgs[0].save(ruta, save_all=True, append_images=q_imgs[1:], duration=dur,
                   loop=0, optimize=True, disposal=1)
    imgs[-1].save(os.path.join(PREVIEW, nombre + "_final.png"))
    imgs[len(imgs)//2].save(os.path.join(PREVIEW, nombre + "_medio.png"))
    print(f"{nombre}.gif  {os.path.getsize(ruta)/1e6:.2f} MB  {nframes} cuadros", flush=True)
    return ruta


def ejecutar(tabla):
    """tabla: dict nombre -> función. Argumentos de línea de comandos filtran por prefijo."""
    import time
    sel = sys.argv[1:]
    for nombre, fun in tabla.items():
        if sel and not any(nombre.startswith(s) for s in sel):
            continue
        t0 = time.time()
        try:
            fun()
        except Exception as e:      # se informa y se sigue con las demás
            import traceback
            traceback.print_exc()
            print(f"ERROR en {nombre}: {e}", flush=True)
        print(f"   ({time.time() - t0:.0f} s)", flush=True)


# ---------------------------------------------------------------------------
# cuadraturas por tramos para (dx/dp)^2 = poly(x)  (p = lambda o phi)
# ---------------------------------------------------------------------------
def tramo_poly(c, xt, x_end, n=3000):
    """p(x) desde el punto de retorno xt (p = 0) hasta x_end, con x = xt +- s^2 y poly factorizado."""
    c = np.asarray(c, dtype=float)
    d = 1.0 if x_end > xt else -1.0
    S = np.sqrt(abs(x_end - xt))
    raices = np.roots(c)
    otras = np.delete(raices, np.argmin(np.abs(raices - xt)))

    def f(s, y):
        x = xt + d*s*s
        return [2/np.sqrt(max((d*c[0]*np.prod(x - otras)).real, 1e-300))]
    ss = np.concatenate([np.linspace(0, S*0.02, 300)[:-1], np.linspace(S*0.02, S, n)])
    sol = solve_ivp(f, (0, S), [0.0], t_eval=ss, rtol=1e-10, atol=1e-13, method="DOP853", max_step=S/200)
    return xt + d*ss**2, sol.y[0]


def directo_poly(c, x0, x1, n=3000):
    """p(x) = int_{x0}^{x} dx/sqrt(poly) sin puntos de retorno en el camino (signo de dx fijo)."""
    c = np.asarray(c, dtype=float)
    raices = np.roots(c)

    def f(x, y):
        return [1/np.sqrt(max((c[0]*np.prod(x - raices)).real, 1e-300))]
    xs = np.linspace(x0, x1, n)
    sol = solve_ivp(f, (x0, x1), [0.0], t_eval=xs, rtol=1e-10, atol=1e-13, method="DOP853",
                    max_step=abs(x1 - x0)/300)
    return xs[:len(sol.y[0])], np.abs(sol.y[0])
