"""Módulo común para los GIF de la defensa de la tesina.

Parámetros por defecto del proyecto: M=1, Q=0.8 (Qe=0.48, Qm=0.64), gamma=0.05, m=1, q=0.5.
Estilo: texto en EB Garamond, matemática con mathtext, sin grillas, fondo blanco.
"""
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy.integrate import solve_ivp
import os

for f in ("EBGaramond-Variable.ttf", "EBGaramond-Italic-Variable.ttf"):
    p = os.path.join(os.path.expanduser("~/.fonts"), f)
    if not os.path.exists(p):
        p = os.path.join("/home/claude/.fonts", f)
    if os.path.exists(p):
        font_manager.fontManager.addfont(p)

mpl.rcParams.update({
    "font.family": "EB Garamond",
    "font.size": 15,
    "axes.titlesize": 17,
    "axes.labelsize": 16,
    "legend.fontsize": 12,
    "axes.grid": False,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "axes.spines.top": False,
    "axes.spines.right": False,
})

# Paleta (consistente en todos los GIF)
AZUL = "#1f4e9c"
ROJO = "#c0392b"
VERDE = "#1e8449"
MORADO = "#7d3c98"
NARANJA = "#d68910"
GRIS = "#7f7f7f"
NEGRO = "#1a1a1a"

# Parámetros por defecto
M, Q, Qe, Qm, GAMMA, m, q = 1.0, 0.8, 0.48, 0.64, 0.05, 1.0, 0.5


def B(r, M=M, Q=Q, g=GAMMA):
    return 1 - 2*M/r + Q**2/r**2 - g*r


def horizontes(M=M, Q=Q, g=GAMMA):
    """Raíces reales positivas de r^2 B(r) = -g r^3 + r^2 - 2M r + Q^2, ordenadas."""
    if g == 0:
        d = M**2 - Q**2
        if d < 0:
            return []
        return sorted([M - np.sqrt(d), M + np.sqrt(d)])
    rr = np.roots([-g, 1, -2*M, Q**2])
    return sorted(x.real for x in rr if abs(x.imag) < 1e-9 and x.real > 0)


def Vpm(r, K, q=q, Qe=Qe, M=M, Q=Q, g=GAMMA, m=m):
    s = np.sqrt(np.clip(B(r, M, Q, g)*(m**2 + K**2/r**2), 0, None))
    return q*Qe/r + s, q*Qe/r - s


def P5coef(E, K, q=q, Qe=Qe, M=M, Q=Q, g=GAMMA, m=m):
    return [m**2*g, E**2 - m**2, 2*m**2*M + K**2*g - 2*E*q*Qe,
            -(m**2*Q**2 + K**2 - q**2*Qe**2), 2*M*K**2, -K**2*Q**2]


def integra_radial(E, K, r0, lam_max, sgn=+1, npts=4000, q=q, Qe=Qe, M=M, Q=Q,
                   g=GAMMA, m=m, rmin=None, rmax=None):
    """Integra (dr/dlam)^2 = P5(r) en tiempo de Mino usando r'' = P5'(r)/2
    (forma de segundo orden, robusta en los puntos de retorno)."""
    c = np.array(P5coef(E, K, q, Qe, M, Q, g, m))
    dc = np.polyder(c)
    P0 = np.polyval(c, r0)
    v0 = sgn*np.sqrt(max(P0, 0.0))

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
                    rtol=1e-10, atol=1e-12, events=evs or None, method="DOP853")
    return sol.t, sol.y[0]


def theta_lambda(lam, K, J, q=q, Qm=Qm, lam0=0.0):
    """Solución cerrada (5.16): cos theta = xi0 + A cos(Jcal (lam - lam0))."""
    Jc = np.hypot(K, q*Qm)
    xi0 = -q*Qm*J/Jc**2
    A = K*np.sqrt(max(Jc**2 - J**2, 0))/Jc**2
    return np.arccos(xi0 + A*np.cos(Jc*(lam - lam0)))


def phi_lambda(lam, K, J, q=q, Qm=Qm, lam0=0.0):
    """Integra dphi/dlam = (J + qQm cos th)/sin^2 th numéricamente (sin ramas)."""
    th = theta_lambda(lam, K, J, q, Qm, lam0)
    f = (J + q*Qm*np.cos(th))/np.sin(th)**2
    out = np.concatenate([[0], np.cumsum(0.5*(f[1:] + f[:-1])*np.diff(lam))])
    return out


def guarda_gif(fig, frames_func, nframes, ruta, fps=18, dpi=100):
    """Renderiza los cuadros con matplotlib y guarda un GIF optimizado con PIL."""
    from PIL import Image
    import io
    imgs = []
    for i in range(nframes):
        frames_func(i)
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=dpi)
        buf.seek(0)
        imgs.append(Image.open(buf).convert("RGB"))
    idx = sorted(set([0, len(imgs)//4, len(imgs)//2, 3*len(imgs)//4, len(imgs)-1]))
    w, h = imgs[0].size
    mont = Image.new("RGB", (w, h*len(idx)))
    for k, i in enumerate(idx):
        mont.paste(imgs[i], (0, h*k))
    pal = mont.quantize(colors=160, method=Image.MEDIANCUT)
    qimgs = [im.quantize(palette=pal, dither=Image.Dither.NONE) for im in imgs]
    qimgs[0].save(ruta, save_all=True, append_images=qimgs[1:], duration=int(1000/fps),
                  loop=0, optimize=True, disposal=1)
    plt.close(fig)
    print(ruta, f"{os.path.getsize(ruta)/1e6:.2f} MB", nframes, "cuadros")
