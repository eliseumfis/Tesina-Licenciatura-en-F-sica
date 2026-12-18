"""Animaciones del capítulo 8 (observables) y del apéndice A (geodésicas nulas)."""
from base import *
from scipy.integrate import quad
from scipy.interpolate import interp1d

import cap8_critica_shapiro as CS
import cap8_fuera_ecuador as FE

M8, Q8, G8 = 1.0, 0.3, 0.001          # parámetros del capítulo 8 (Q_m = 0 en 8.1-8.7)
QS5 = [-0.2, -0.1, 0.0, 0.1, 0.2]
C5 = {-0.2: AZUL, -0.1: CELESTE, 0.0: NEGRO, 0.1: NARANJA, 0.2: ROJO}
B8 = lambda r: B(r, M8, Q8, G8)
RP8 = horizontes(M8, Q8, G8)[1]


# ---------------------------------------------------------------------------
# órbitas circulares ecuatoriales (Q_m = 0, K = J)
# ---------------------------------------------------------------------------
def Vplus8(r, J, qq):
    return qq*Q8/r + np.sqrt(np.clip(B8(r)*(1 + J**2/r**2), 0, None))


def circular_estable(J, qq):
    rs = np.linspace(2.5, 80, 6000)
    dV = lambda r: (Vplus8(r + 1e-6, J, qq) - Vplus8(r - 1e-6, J, qq))/2e-6
    d = dV(rs)
    for i in range(len(rs) - 1):
        if d[i] < 0 < d[i + 1]:
            return brentq(dV, rs[i], rs[i + 1], xtol=1e-12)
    return np.nan


def frecuencias(r0, J, qq):
    """Omega_phi, Omega_r respecto de t para la órbita circular de radio r0."""
    E = Vplus8(r0, J, qq)
    F = lambda r: (E - qq*Q8/r)**2 - B8(r)*(1 + J**2/r**2)       # (dr/dtau)^2
    h = 1e-4*r0
    F2 = (F(r0 + h) - 2*F(r0) + F(r0 - h))/h**2
    tdot = (E - qq*Q8/r0)/B8(r0)
    Wphi = (J/r0**2)/tdot
    Wr = np.sqrt(-F2/2)/tdot if F2 < 0 else np.nan
    return Wphi, Wr, E


def fig8_1():
    Js = np.linspace(2.4, 6.0, 240)
    tab = {}
    for qq in QS5:
        rows = []
        for J in Js:
            r0 = circular_estable(J, qq)
            rows.append((r0,) + (frecuencias(r0, J, qq)[:2] if np.isfinite(r0) else (np.nan, np.nan)))
        tab[qq] = np.array(rows)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=FIGSIZE)
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.13, top=0.86, wspace=0.28)
    arts = []
    for qq in QS5:
        T = tab[qq]
        a1.plot(T[:, 0], T[:, 1], color=C5[qq], lw=0.8, alpha=0.25)
        a2.plot(T[:, 0], T[:, 2], color=C5[qq], lw=0.8, alpha=0.25)
        arts.append((a1.plot([], [], color=C5[qq], lw=2, label=rf"$q={qq:+.1f}$" if qq else r"$q=0$")[0],
                     a2.plot([], [], color=C5[qq], lw=2)[0],
                     a1.plot([], [], "o", color=C5[qq], ms=6)[0], a2.plot([], [], "o", color=C5[qq], ms=6)[0], T))
    a1.set_xlabel(r"$r_0$"); a1.set_ylabel(r"$\Omega_\phi$"); a1.set_xlim(4, 40); a1.set_ylim(0, 0.075)
    a2.set_xlabel(r"$r_0$"); a2.set_ylabel(r"$\Omega_r$"); a2.set_xlim(4, 40); a2.set_ylim(0, 0.016)
    a1.set_title("orbital", fontsize=13); a2.set_title("radial (solo en la ventana estable)", fontsize=13)
    a1.legend(loc="upper right")
    txt = fig.text(0.5, 0.92, "", ha="center", fontsize=15)
    nota_parametros(fig, r"$M=1,\ Q=0.3,\ \gamma=0.001$;  rama estable $R''(r_0)<0$")
    N = 100

    def frame(i):
        k = max(int(len(Js)*suave((i + 1)/(N - 10))), 1)
        for l1, l2, p1, p2, T in arts:
            l1.set_data(T[:k, 0], T[:k, 1]); l2.set_data(T[:k, 0], T[:k, 2])
            p1.set_data([T[k - 1, 0]], [T[k - 1, 1]]); p2.set_data([T[k - 1, 0]], [T[k - 1, 2]])
        txt.set_text(rf"Frecuencias epicíclicas al variar $J$:  $J={Js[k - 1]:.2f}$")
    guarda_gif(fig, frame, N, "fig8_1_frecuencias_epiciclicas")


# ---------------------------------------------------------------------------
def fig8_2():
    r = np.linspace(2.2, 60, 3000)
    fig, ax = nueva_figura()
    fig.subplots_adjust(left=0.1, right=0.97, bottom=0.13, top=0.9)
    ln, = ax.plot([], [], color=NEGRO, lw=2.2)
    pmax, = ax.plot([], [], "o", color=ROJO, ms=9, label="máximo (inestable)")
    pmin, = ax.plot([], [], "o", color=AZUL, ms=9, label="mínimo (estable)")
    ref, = ax.plot(r, Vplus8(r, 3.6, 0), color=GRIS, lw=1, ls="--", label=r"$J=3.6$ (figura 8.2)")
    fill = [None]
    ax.set_xlim(2, 60); ax.set_ylim(0.9, 1.06)
    ax.set_xlabel(r"$r/M$"); ax.set_ylabel(r"$V_+(r)$, $q=0$")
    ax.legend(loc="lower right")
    ax.set_title("Ventana de estabilidad: ISCO y OSCO", fontsize=15)
    txt = ax.text(0.03, 0.9, "", transform=ax.transAxes, fontsize=15)
    t2 = ax.text(0.03, 0.81, "", transform=ax.transAxes, fontsize=12, color=GRIS)
    nota_parametros(fig, r"$M=1,\ Q=0.3,\ \gamma=0.001$;  órbitas estables solo en $5.973<r_0<24.67$ ($3.400<J<4.439$)")
    N = 110

    def frame(i):
        J = 3.2 + 1.45*(0.5 - 0.5*np.cos(2*np.pi*i/N))
        V = Vplus8(r, J, 0)
        ln.set_data(r, V)
        d = np.diff(V)
        mx = [r[k + 1] for k in range(len(d) - 1) if d[k] > 0 >= d[k + 1]]
        mn = [r[k + 1] for k in range(len(d) - 1) if d[k] < 0 <= d[k + 1]]
        pmax.set_data(mx, Vplus8(np.array(mx), J, 0)); pmin.set_data(mn, Vplus8(np.array(mn), J, 0))
        if fill[0] is not None:
            fill[0].remove(); fill[0] = None
        if mn and len(mx) >= 2:
            lo = min(Vplus8(np.array(mx), J, 0))
            fill[0] = ax.fill_between(r, V, lo, where=(r > mx[0]) & (r < mx[-1]) & (V < lo), color=AZUL, alpha=0.15)
        txt.set_text(rf"$J={J:.3f}$")
        t2.set_text("hay órbita circular estable" if mn else ("sin mínimo: $J$ < ISCO" if J < 3.4 else "sin mínimo: $J$ > OSCO"))
    guarda_gif(fig, frame, N, "fig8_2_ventana_ISCO_OSCO")


# ---------------------------------------------------------------------------
def delta_phi_epiciclico(r0):
    """Delta phi = 2 pi (Omega_phi/Omega_r - 1) para q = 0 (ec. 8.7 en forma de frecuencias)."""
    # J de la órbita circular de radio r0 (q = 0):  J^2 = r^3 B'/(2B - r B')
    Bp = (B8(r0 + 1e-6) - B8(r0 - 1e-6))/2e-6
    J2 = r0**3*Bp/(2*B8(r0) - r0*Bp)
    if J2 <= 0:
        return np.nan, np.nan
    J = np.sqrt(J2)
    Wp, Wr, _ = frecuencias(r0, J, 0.0)
    return 2*np.pi*(Wp/Wr - 1), J


def orbita_excentrica(r0, J, e=0.08, nrad=3):
    """Órbita con el mismo J que parte del reposo radial en r0(1+e)."""
    ra = r0*(1 + e)
    E = np.sqrt(B8(ra)*(1 + J**2/ra**2))
    F = lambda r: E**2 - B8(r)*(1 + J**2/r**2)
    dF = lambda r: (F(r + 1e-6) - F(r - 1e-6))/2e-6

    def rhs(t, y):
        return [y[1], 0.5*dF(y[0]), J/y[0]**2]
    ev = lambda t, y: y[1]
    ev.direction = 1
    T = 2*np.pi*r0**1.5*3
    sol = solve_ivp(rhs, (0, nrad*T), [ra, 0, 0], rtol=1e-11, atol=1e-12, max_step=T/400, events=ev, dense_output=True)
    return sol


def fig8_3():
    r0s = np.linspace(6.1, 24.0, 300)
    D = np.array([delta_phi_epiciclico(x)[0] for x in r0s])
    # chequeo: integración con perturbación pequeña en tres radios
    chk = []
    for r0 in (9.2, 12.5, 16.7):
        dphi, J = delta_phi_epiciclico(r0)
        s = orbita_excentrica(r0, J, e=2e-3, nrad=3)
        # paso por el apoastro: dr/dtau = 0 con aceleración negativa -> usar sucesivos máximos de r
        tt = np.linspace(0, s.t[-1], 400000)
        y = s.sol(tt)
        imax = [k for k in range(1, len(tt) - 1) if y[0, k] > y[0, k - 1] and y[0, k] >= y[0, k + 1]]
        num = y[2, imax[1]] - y[2, imax[0]] - 2*np.pi
        chk.append((r0, num))
        print(f"   fig 8.3: r0={r0}: epicíclico {dphi:.5f}  integrado {num:.5f}  ({100*(num/dphi - 1):+.3f} %)")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=FIGSIZE, gridspec_kw=dict(width_ratios=[1, 1.25]))
    fig.subplots_adjust(left=0.03, right=0.97, bottom=0.13, top=0.88, wspace=0.18)
    a2.plot(r0s, D, color=NEGRO, lw=2, label="fórmula epicíclica")
    a2.plot([c[0] for c in chk], [c[1] for c in chk], "o", color=ROJO, ms=7, label="integración numérica")
    mk, = a2.plot([], [], "o", color="gold", mec=NEGRO, ms=11)
    a2.set_yscale("log"); a2.set_xlim(5.5, 24.5); a2.set_ylim(0.3, 300)
    a2.set_xlabel(r"$r_0$"); a2.set_ylabel(r"$\Delta\phi$ (rad)"); a2.legend(loc="upper center")
    a2.axvline(5.973, color=GRIS, ls="--", lw=1); a2.axvline(24.67, color=GRIS, ls=":", lw=1)
    a2.text(6.2, 150, "ISCO", color=GRIS); a2.text(24.3, 150, "OSCO", color=GRIS, ha="right")
    a1.set_aspect("equal"); a1.set_xticks([]); a1.set_yticks([])
    for s_ in a1.spines.values():
        s_.set_visible(False)
    ln, = a1.plot([], [], color=MORADO, lw=1.1)
    pp, = a1.plot([], [], "o", color=ROJO, ms=5)
    a1.add_patch(plt.Circle((0, 0), RP8, color="k"))
    tt_ = a1.set_title("", fontsize=13)
    fig.text(0.5, 0.93, r"Precesión del periastro en la ventana estable ($q=0$)", ha="center", fontsize=15)
    nota_parametros(fig, r"$M=1,\ Q=0.3,\ \gamma=0.001$;  órbita ilustrativa con $e\approx0.08$")
    N = 90
    r_anim = 6.4 + (23.5 - 6.4)*(0.5 - 0.5*np.cos(np.pi*np.arange(N)/(N - 1)))
    cache = {}

    def frame(i):
        r0 = r_anim[i]
        dphi, J = delta_phi_epiciclico(r0)
        s = orbita_excentrica(r0, J, e=0.08, nrad=4)
        tt = np.linspace(0, s.t[-1], 4000)
        y = s.sol(tt)
        x, yy = y[0]*np.cos(y[2]), y[0]*np.sin(y[2])
        ln.set_data(x, yy)
        imin = [k for k in range(1, len(tt) - 1) if y[0, k] < y[0, k - 1] and y[0, k] <= y[0, k + 1]]
        pp.set_data(x[imin], yy[imin])
        L = 1.15*r0*1.08
        a1.set_xlim(-L, L); a1.set_ylim(-L, L)
        tt_.set_text(rf"$r_0={r0:.2f}$:  $\Delta\phi={dphi:.2f}$ rad por vuelta radial")
        mk.set_data([r0], [dphi])
    guarda_gif(fig, frame, N, "fig8_3_precesion_periastro")


# ---------------------------------------------------------------------------
# partícula ultrarrelativista: (du/dphi)^2 = F(u)
# ---------------------------------------------------------------------------
def Fcoef(b, s, M_=M8, Q_=Q8, g=G8):
    """F(u) = 1/b^2 + (g - 2s/b^2) u - (1 - s^2/b^2) u^2 + 2M u^3 - Q^2 u^4 (potencias descendentes)."""
    return [-Q_**2, 2*M_, -(1 - s**2/b**2), g - 2*s/b**2, 1/b**2]


def u_retorno(b, s, **k):
    rr = np.roots(Fcoef(b, s, **k))
    pos = sorted(x.real for x in rr if abs(x.imag) < 1e-9 and x.real > 0)
    return pos[0] if pos else None


def deflexion(b, s, **k):
    c = Fcoef(b, s, **k)
    u0 = u_retorno(b, s, **k)
    raices = np.roots(c)
    otras = np.delete(raices, np.argmin(np.abs(raices - u0)))
    # u = u0 (1 - t^2):  dphi = 2 sqrt(u0) dt / sqrt(-c0 prod_{j != 0}(u - u_j))
    f = lambda t: 2*np.sqrt(u0)/np.sqrt((-c[0]*np.prod(u0*(1 - t*t) - otras)).real)
    return 2*quad(f, 0, 1, limit=400)[0] - np.pi


def trayectoria_dispersion(b, s, rmax=40.0, n=1500, **k):
    """(x, y) entrando desde la izquierda (y -> b) y saliendo deflectada."""
    c = Fcoef(b, s, **k)
    u0 = u_retorno(b, s, **k)
    u, ph = tramo_poly(c, u0, 1/rmax, n=n)
    Phi = 2*ph[-1]
    al = np.pi - np.arcsin(min(b*u[-1], 1)) - ph[-1]      # entra por (x, y) ~ (-r_max, b)
    ang = np.concatenate([al + ph[::-1], al - ph[1:]])
    uu = np.concatenate([u[::-1], u[1:]])
    return np.cos(ang)/uu, np.sin(ang)/uu, Phi - np.pi


def trayectoria_captura(b, s, rmax=40.0, rmin=None, n=1500, **k):
    c = Fcoef(b, s, **k)
    rmin = rmin or 0.6*RP8
    u, ph = directo_poly(c, 1/rmax, 1/rmin, n=n)
    ang = np.pi - np.arcsin(min(b/rmax, 1)) - ph
    return np.cos(ang)/u, np.sin(ang)/u


def fig8_4():
    tab = {}
    for qq in QS5:
        s = qq*Q8
        bc = CS.orbita_critica(s)[1]
        bs = bc + np.geomspace(1e-4, 25 - bc, 120)
        tab[qq] = (bc, bs, np.array([deflexion(b, s) for b in bs]))
    for b in (6.0, 25.0):
        d0 = deflexion(b, 0)
        print(f"   fig 8.4: b={b}: q=-0.2 {100*(deflexion(b, -0.06)/d0 - 1):+.1f} %, q=+0.2 {100*(deflexion(b, 0.06)/d0 - 1):+.1f} %")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=FIGSIZE, gridspec_kw=dict(width_ratios=[1, 1.2]))
    fig.subplots_adjust(left=0.02, right=0.97, bottom=0.13, top=0.88, wspace=0.2)
    for qq in QS5:
        bc, bs, d = tab[qq]
        a2.plot(bs, d, color=C5[qq], lw=1.6, label=rf"$q={qq:+.1f}$" if qq else r"$q=0$")
        a2.axvline(bc, color=C5[qq], ls=":", lw=0.8)
    bb = np.linspace(5, 25, 100)
    a2.plot(bb, 4/bb, "--", color=GRIS, lw=1.2, label=r"$4M/b$")
    a2.set_yscale("log"); a2.set_xlim(4.8, 25); a2.set_ylim(0.1, 20)
    a2.set_xlabel(r"$b$"); a2.set_ylabel(r"$\delta\phi$ (rad)"); a2.legend(loc="upper right", fontsize=10)
    vb = a2.axvline(25, color=MORADO, lw=1.6)
    a1.set_aspect("equal"); a1.set_xticks([]); a1.set_yticks([])
    for s_ in a1.spines.values():
        s_.set_visible(False)
    a1.add_patch(plt.Circle((0, 0), RP8, color="k"))
    a1.set_xlim(-30, 30); a1.set_ylim(-30, 30)
    lns = {qq: a1.plot([], [], color=C5[qq], lw=1.4)[0] for qq in (-0.2, 0.0, 0.2)}
    tt = a1.set_title("", fontsize=13)
    fig.text(0.5, 0.93, r"Deflexión de una partícula ultrarrelativista cargada ($E=1$, $\sigma=qQ/E$)", ha="center", fontsize=15)
    nota_parametros(fig, r"$M=1,\ Q=0.3,\ \gamma=0.001$;  $b_C=5.244$ ($q=-0.2$), $5.140$ ($q=0$), $5.035$ ($q=+0.2$)")
    N = 100
    bmin = 5.30
    b_anim = 25 - (25 - bmin)*suave(np.arange(N)/(N - 10))

    def frame(i):
        b = b_anim[i]
        for qq, l in lns.items():
            x, y, _ = trayectoria_dispersion(b, qq*Q8, rmax=45)
            l.set_data(x, y)
        vb.set_xdata([b, b])
        tt.set_text(rf"$b={b:.2f}$")
    guarda_gif(fig, frame, N, "fig8_4_deflexion_vs_b")


# ---------------------------------------------------------------------------
def fig8_5():
    curvas = []
    for b in (6.0, 8.0, 12.0):
        for qq, c in ((-0.15, AZUL), (0.0, NEGRO), (0.15, ROJO)):
            x, y, d = trayectoria_dispersion(b, qq*Q8, rmax=30, n=2500)
            curvas.append((x, y, c, "-"))
            if b == 6.0:
                print(f"   fig 8.5: b=6 q={qq:+.2f}: delta phi = {deflexion(6.0, qq*Q8):.3f} rad (pie: 1.792/1.692/1.601)")
    xc, yc = trayectoria_captura(4.6, 0.0, rmax=30, rmin=RP8*0.9, n=2500)
    curvas.append((xc, yc, NEGRO, "--"))
    fig, ax = nueva_figura()
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.04, top=0.9)
    ax.add_patch(plt.Circle((0, 0), RP8, color="k"))
    ax.set_xlim(-30, 30); ax.set_ylim(-14, 18); ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for s_ in ax.spines.values():
        s_.set_visible(False)
    arts = [(ax.plot([], [], color=c, ls=ls, lw=1.6)[0], ax.plot([], [], "o", color=c, ms=5)[0], x, y)
            for (x, y, c, ls) in curvas]
    ax.set_title(r"$b=6,\ 8,\ 12$:  $q=-0.15$ (azul), $0$ (negro), $+0.15$ (rojo);  - - $b=4.6<b_C$ (capturada)", fontsize=13)
    nota_parametros(fig, r"$M=1,\ Q=0.3,\ \gamma=0.001,\ E=1$;  en $b=6$: $\delta\phi=1.792,\ 1.692,\ 1.601$ rad")
    N = 100

    def frame(i):
        s = suave((i + 1)/(N - 12))
        for ln, hd, x, y in arts:
            k = max(int(s*len(x)), 2)
            ln.set_data(x[:k], y[:k]); hd.set_data([x[k - 1]], [y[k - 1]])
    guarda_gif(fig, frame, N, "fig8_5_trayectorias_deflectadas")


# ---------------------------------------------------------------------------
def fig8_6():
    r = np.linspace(RP8 + 0.05, 30, 3000)
    sig = np.linspace(-0.1, 0.1, 81)
    bcs = np.array([CS.orbita_critica(s)[1] for s in sig])
    rc0, bc0 = CS.orbita_critica(0.0)
    lin = bc0 - sig/np.sqrt(B8(rc0))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=FIGSIZE)
    fig.subplots_adjust(left=0.08, right=0.97, bottom=0.13, top=0.88, wspace=0.28)
    for qq in (-0.2, 0.0, 0.2):
        a1.plot(r, (r - qq*Q8)/np.sqrt(B8(r)), color=C5[qq], lw=0.9, alpha=0.3)
    ln, = a1.plot([], [], color=MORADO, lw=2.2)
    mn, = a1.plot([], [], "o", color=MORADO, ms=8)
    a1.set_xlim(2, 14); a1.set_ylim(4.5, 15)
    a1.set_xlabel(r"$r$"); a1.set_ylabel(r"$b(r)=(r-\sigma)/\sqrt{B(r)}$")
    a1.set_title(r"mínimo de $b(r)$: órbita crítica $r_c$", fontsize=13)
    a2.plot(sig, bcs, color=NEGRO, lw=2, label="ecuación crítica exacta")
    a2.plot(sig, lin, "--", color=GRIS, lw=1.4, label="aproximación lineal")
    a2.plot([q_*Q8 for q_ in QS5], [CS.orbita_critica(q_*Q8)[1] for q_ in QS5], "o", color=ROJO, ms=6, label="umbrales de la fig. 8.4")
    mk, = a2.plot([], [], "o", color="gold", mec=NEGRO, ms=11)
    a2.set_xlabel(r"$\sigma=qQ/E$"); a2.set_ylabel(r"$b_C$"); a2.legend(loc="upper right", fontsize=10)
    a2.set_title(r"umbral de captura $b_C(\sigma)$", fontsize=13)
    txt = fig.text(0.5, 0.93, "", ha="center", fontsize=15)
    nota_parametros(fig, r"$M=1,\ Q=0.3,\ \gamma=0.001,\ E=1$")
    N = 90

    def frame(i):
        s = 0.1*np.sin(2*np.pi*i/N)
        bb = (r - s)/np.sqrt(B8(r))
        ln.set_data(r, bb)
        rc, bc = CS.orbita_critica(s)
        mn.set_data([rc], [bc]); mk.set_data([s], [bc])
        txt.set_text(rf"$\sigma={s:+.3f}$:  $r_c={rc:.3f},\ b_C={bc:.3f}$")
    guarda_gif(fig, frame, N, "fig8_6_orbita_critica_bC")


# ---------------------------------------------------------------------------
def fig8_7():
    R = 100.0
    r0s = np.linspace(3.4, 60, 70)
    ex = {qq: np.array([CS.retardo_cuadratura(qq*Q8, x, R) for x in r0s]) for qq in (-0.2, 0.0, 0.2)}
    ex_g0 = np.array([CS.retardo_cuadratura(0.0, x, R, g=0.0) for x in r0s])
    weak = np.array([CS.retardo_primer_orden(0.0, x, R) for x in r0s])
    print(f"   fig 8.7: contribución de gamma en r0=10: {np.interp(10, r0s, ex[0.0] - ex_g0):.2f} M (pie: ~6M)")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=FIGSIZE)
    fig.subplots_adjust(left=0.08, right=0.97, bottom=0.13, top=0.86, wspace=0.28)
    a1.set_xlim(0, 62); a1.set_ylim(min(ex_g0.min(), weak.min()) - 1, max(ex[-0.2].max(), weak.max()) + 1)
    a1.set_xlabel(r"$r_0$"); a1.set_ylabel(r"$\Delta t_S(r_0)$")
    a2.set_xlim(0, 62)
    dif = {qq: ex[qq] - ex[0.0] for qq in (-0.2, 0.2)}
    fo = {qq: -qq*Q8*np.sqrt((R - r0s)/(R + r0s)) for qq in (-0.2, 0.2)}
    a2.set_ylim(-0.09, 0.09); a2.axhline(0, color=GRIS, lw=0.8)
    a2.set_xlabel(r"$r_0$"); a2.set_ylabel(r"$\Delta t_S(q)-\Delta t_S(0)$")
    a1.set_title(r"retardo $r_0\to R=100M$", fontsize=13); a2.set_title("efecto de la carga", fontsize=13)
    L1 = {qq: a1.plot([], [], color=C5[qq], lw=2, label=rf"$q={qq:+.1f}$" if qq else r"$q=0$")[0] for qq in ex}
    Lw, = a1.plot([], [], "--", color=NEGRO, lw=1.2, label="campo débil, $q=0$")
    Lg, = a1.plot([], [], ":", color=NEGRO, lw=1.6, label=r"exacto, $\gamma=0$")
    a1.legend(loc="upper right", fontsize=10)
    L2 = {qq: (a2.plot([], [], color=C5[qq], lw=2)[0], a2.plot([], [], "--", color=C5[qq], lw=1.2)[0]) for qq in dif}
    nota_parametros(fig, r"$M=1,\ Q=0.3,\ \gamma=0.001,\ E=1$;  la quintaesencia aporta $\approx\gamma R^2/2+\gamma r_0^2/4$")
    fig.text(0.5, 0.93, "Retardo de Shapiro de una partícula cargada ultrarrelativista", ha="center", fontsize=15)
    N = 90

    def frame(i):
        k = max(int(len(r0s)*suave((i + 1)/(N - 12))), 2)
        for qq, l in L1.items():
            l.set_data(r0s[:k], ex[qq][:k])
        Lw.set_data(r0s[:k], weak[:k]); Lg.set_data(r0s[:k], ex_g0[:k])
        for qq, (l, lf) in L2.items():
            l.set_data(r0s[:k], dif[qq][:k]); lf.set_data(r0s[:k], fo[qq][:k])
    guarda_gif(fig, frame, N, "fig8_7_retardo_shapiro")


# ---------------------------------------------------------------------------
def fig8_8():
    cq = {-5.0: AZUL, -2.0: CELESTE, 0.0: NEGRO, 2.0: ROJO}
    fam = {}
    for qv in FE.QS:
        rf, rst, ce = FE.isco_osco(qv)
        rs = np.linspace(rf + 0.05, min(rst - 0.05, 60), 600)
        E, K2, td = FE.familia(rs, qv)
        ok = K2 > 0
        fam[qv] = (rs[ok], np.degrees(np.arctan(td[ok])), ce[0], ce[1])
    fig = plt.figure(figsize=FIGSIZE)
    ax = fig.add_axes([0.0, 0.02, 0.55, 0.9], projection="3d")
    a2 = fig.add_axes([0.62, 0.14, 0.35, 0.72])
    for qv, (rs, dl, ri, ro) in fam.items():
        st = (rs >= ri) & (rs <= ro)
        a2.plot(rs[st], dl[st], color=cq[qv], lw=2, label=rf"$q={qv:+.0f}$" if qv else r"$q=0$")
        a2.plot(np.where(st, np.nan, rs), dl, "--", color=cq[qv], lw=1)
        a2.plot([ri], [np.interp(ri, rs, dl)], "o", color=cq[qv], ms=7)
    a2.set_xlim(2.5, 40); a2.set_ylim(-16, 8); a2.set_xlabel(r"$r_0$"); a2.set_ylabel(r"$\delta$ (grados)")
    a2.legend(loc="lower right", fontsize=10); a2.set_title(r"desviación $\tan\delta=qQ_m/K$", fontsize=13)
    mks = {qv: a2.plot([], [], "o", color="gold", mec=cq[qv], ms=9)[0] for qv in fam}
    ax.computed_zorder = False
    rings = {qv: ax.plot([], [], [], color=cq[qv], lw=2.2, zorder=5)[0] for qv in fam}
    dots = {qv: ax.plot([], [], [], "o", color=cq[qv], ms=7, mec=NEGRO, zorder=6)[0] for qv in fam}
    ax.plot([0, 0], [0, 0], [-8, 10], color=NEGRO, lw=1.5)
    ax.text(0, 0, 11, r"$\vec{\mathcal{J}}$", fontsize=15)
    ax.scatter([0], [0], [0], color="k", s=60)
    ax.set_xlim(-25, 25); ax.set_ylim(-25, 25); ax.set_zlim(-8, 10); ax.set_box_aspect((1, 1, 0.45))
    ax.set_axis_off()
    fig.text(0.02, 0.93, "Órbitas circulares estables fuera del plano ecuatorial", fontsize=15)
    tt = fig.text(0.02, 0.87, "", fontsize=12, color=GRIS)
    nota_parametros(fig, r"$M=1,\ Q_e=0.18,\ Q_m=0.24,\ \gamma=0.001,\ m=1$")
    N = 110
    ph = np.linspace(0, 2*np.pi, 120)

    def frame(i):
        s = 0.5 - 0.5*np.cos(2*np.pi*i/N)
        for qv, (rs, dl, ri, ro) in fam.items():
            r0 = ri + (min(ro, 24) - ri)*s
            d = np.radians(np.interp(r0, rs, dl))
            rho, z = r0*np.cos(d), -r0*np.sin(d)
            rings[qv].set_data_3d(rho*np.cos(ph), rho*np.sin(ph), z + 0*ph)
            a = 2*np.pi*i/N*3 + {-5.0: 0, -2.0: 1.5, 0.0: 3, 2.0: 4.5}[qv]
            dots[qv].set_data_3d([rho*np.cos(a)], [rho*np.sin(a)], [z])
            mks[qv].set_data([r0], [np.degrees(d)])
        tt.set_text("cada anillo es una órbita circular completa; recorre la ventana ISCO → OSCO")
        ax.view_init(elev=10, azim=-60 + 40*np.sin(2*np.pi*i/N))
    guarda_gif(fig, frame, N, "fig8_8_orbitas_fuera_ecuador")


# ---------------------------------------------------------------------------
# Apéndice A: fotones con M = 1, Q = 0.8, gamma = 0.05, K = 10
# ---------------------------------------------------------------------------
KA = 10.0
RMa, RPa, RPPa = horizontes()


def VA(r):
    return KA**2*B(r)/r**2


def picoA():
    rU = brentq(lambda r: (VA(r + 1e-6) - VA(r - 1e-6))/2e-6, 2.2, 3.5)
    return rU, VA(rU)


RUa, EU2a = picoA()
bUa = KA/np.sqrt(EU2a)


def FA(b):
    return Fcoef(b, 0.0, M_=1.0, Q_=Q, g=GAMMA)


def figA_1():
    r = np.linspace(0.3, 18, 3000)
    fig, ax = nueva_figura()
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.13, top=0.9)
    ax.plot(r, VA(r), color=NEGRO, lw=2.2, label=r"$V(r)=K^2B(r)/r^2$")
    for h in (RMa, RPa, RPPa):
        ax.axvline(h, color=GRIS, ls=":", lw=1)
    ax.plot([RUa], [EU2a], "o", color=ROJO, ms=8)
    ax.text(RUa + 0.3, EU2a + 0.12, rf"$r_U\approx{RUa:.3f},\ E_U^2\approx{EU2a:.3f}$", color=ROJO, fontsize=13)
    lE = ax.axhline(2.4, color=AZUL, lw=1.6)
    pts, = ax.plot([], [], "o", color=AZUL, ms=8)
    ax.set_xlim(0, 18); ax.set_ylim(-1.5, 5)
    ax.set_xlabel(r"$r/M$"); ax.set_ylabel(r"$V(r)$"); ax.legend(loc="upper right")
    ax.set_title(r"Fotones: barrera de potencial ($K=10$)", fontsize=15)
    txt = ax.text(0.03, 0.9, "", transform=ax.transAxes, fontsize=15)
    t2 = ax.text(0.03, 0.81, "", transform=ax.transAxes, fontsize=12, color=GRIS)
    nota_parametros(fig, r"$M=1,\ Q=0.8,\ \gamma=0.05$")
    N = 100

    def frame(i):
        E2 = 1.2 + 2.4*(0.5 - 0.5*np.cos(2*np.pi*i/N))
        lE.set_ydata([E2, E2])
        b = KA/np.sqrt(E2)
        u = [x.real for x in np.roots(FA(b)) if abs(x.imag) < 1e-9 and x.real > 0]
        rr = [1/x for x in u if 1.5 < 1/x < 18]
        pts.set_data(rr, [E2]*len(rr))
        txt.set_text(rf"$E^2={E2:.3f}$")
        if E2 < EU2a:
            t2.set_text(rf"$r_F={min(rr):.3f}$ (OSK),  $r_D={max(rr):.3f}$ (OFK)" if len(rr) >= 2 else "")
        else:
            t2.set_text("sin barrera: todo fotón incidente es capturado")
    guarda_gif(fig, frame, N, "figA_1_potencial_fotones")


def _marco_polar(ax, lim, rU=True):
    t = np.linspace(0, 2*np.pi, 300)
    for h, c in zip((RMa, RPa, RPPa), (VERDE, ROJO, AZUL)):
        ax.plot(h*np.cos(t), h*np.sin(t), ":", color=c, lw=1)
    if rU:
        ax.plot(RUa*np.cos(t), RUa*np.sin(t), "--", color=GRIS, lw=0.8)
    ax.add_patch(plt.Circle((0, 0), RPa, color=GRIS, alpha=0.15))
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])


def figA_2():
    grupos = [[bUa*f for f in (1.6, 2.0, 2.6)], [bUa*(1 + e) for e in (1e-2, 1e-4, 1e-6)]]
    cols = [AZUL, VERDE, NARANJA]
    fig, axs = plt.subplots(1, 2, figsize=FIGSIZE)
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.06, top=0.86, wspace=0.08)
    arts = []
    for ax, bs, tit in zip(axs, grupos, ("(a) lejos del crítico: deflexión débil", r"(b) $b\to b_U^+$: deflexión fuerte")):
        _marco_polar(ax, 18.5)
        for b, c in zip(bs, cols):
            x, y, d = trayectoria_dispersion(b, 0.0, rmax=RPPa - 0.05, n=3000, M_=1.0, Q_=Q, g=GAMMA)
            arts.append((ax.plot([], [], color=c, lw=1.5)[0], ax.plot([], [], "o", color=c, ms=5)[0], x, y))
        ax.set_title(tit, fontsize=13)
    fig.text(0.5, 0.93, rf"Fotones OFK ($K=10$, $b_U=K/E_U\approx{bUa:.3f}$)", ha="center", fontsize=15)
    nota_parametros(fig, r"$M=1,\ Q=0.8,\ \gamma=0.05$;  círculos: $r_-,\ r_+,\ r_{++}$ y $r_U$ (- -)", y=0.005)
    N = 110

    def frame(i):
        s = suave((i + 1)/(N - 12))
        for ln, hd, x, y in arts:
            k = max(int(s*len(x)), 2)
            ln.set_data(x[:k], y[:k]); hd.set_data([x[k - 1]], [y[k - 1]])
    guarda_gif(fig, frame, N, "figA_2_fotones_OFK")


def osk_foton(b, nsemi=8, n=1500):
    c = FA(b)
    u = sorted(x.real for x in np.roots(c) if abs(x.imag) < 1e-9 and x.real > 0)
    uF = [x for x in u if 1/x < RUa][0]                # r_F (retorno interior de la barrera)
    uf = [x for x in u if x > uF][0]                   # r_f <~ r_-
    mid = 0.5*(uF + uf)
    u1, p1 = tramo_poly(c, uF, mid, n=n)
    u2, p2 = tramo_poly(c, uf, mid, n=n)
    Th = p1[-1] + p2[-1]
    uh = np.concatenate([u1, u2[::-1][1:]]); ph = np.concatenate([p1, Th - p2[::-1][1:]])
    U, P = [uh], [ph]
    for k in range(1, nsemi):
        U.append(uh[::-1][1:] if k % 2 else uh[1:]); P.append(k*Th + (Th - ph[::-1][1:] if k % 2 else ph[1:]))
    U, P = np.concatenate(U), np.concatenate(P)
    return np.cos(P)/U, np.sin(P)/U, 1/uF, 1/uf


def figA_3():
    fig, axs = plt.subplots(1, 3, figsize=FIGSIZE)
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.06, top=0.84, wspace=0.05)
    arts = []
    for ax, E2, c in zip(axs, (2.4, 2.8, 2.9), (AZUL, VERDE, NARANJA)):
        x, y, rF, rf = osk_foton(KA/np.sqrt(E2), nsemi=10)
        _marco_polar(ax, 3.0)
        ax.set_title(rf"$E^2={E2}$: $r_F={rF:.3f}$, $r_f={rf:.4f}$", fontsize=12)
        arts.append((ax.plot([], [], color=c, lw=1.2)[0], ax.plot([], [], "o", color=MORADO, ms=5)[0], x, y))
    fig.text(0.5, 0.92, r"Fotones OSK: rosetas entre $r_F$ y $r_f\lesssim r_-$ (extensión analítica máxima)", ha="center", fontsize=15)
    nota_parametros(fig, r"$M=1,\ Q=0.8,\ \gamma=0.05,\ K=10$;  círculos: $r_-,\ r_+$ y $r_U$ (- -)", y=0.005)
    N = 110

    def frame(i):
        s = (i + 1)/(N - 10)
        for ln, hd, x, y in arts:
            k = max(int(min(s, 1)*len(x)), 2)
            ln.set_data(x[:k], y[:k]); hd.set_data([x[k - 1]], [y[k - 1]])
    guarda_gif(fig, frame, N, "figA_3_fotones_OSK")


def figA_4():
    c = FA(bUa)
    uU = 1/RUa
    u = sorted(x.real for x in np.roots(c) if abs(x.imag) < 1e-6 and x.real > 0)
    uf = max(u)
    # COFK: desde r = 17.5 hacia r_U
    u1, p1 = directo_poly(c, 1/17.5, uU*(1 - 1e-7), n=4000)
    # COSK: desde r_f hacia r_U (desde adentro)
    u2, p2 = tramo_poly(c, uf, uU*(1 + 1e-7), n=4000)
    print(f"   fig A.4: r_U={RUa:.4f}, r_f={1/uf:.4f}; vueltas COFK {p1[-1]/(2*np.pi):.1f}, COSK {p2[-1]/(2*np.pi):.1f}")
    # remuestreo uniforme en phi (cerca de r_U, phi crece logarítmicamente en u)
    P1 = np.linspace(0, p1[-1], 5000); u1 = np.interp(P1, p1, u1); p1 = P1
    P2 = np.linspace(0, p2[-1], 5000); u2 = np.interp(P2, p2, u2); p2 = P2
    curvas = []
    for k in range(3):
        a0 = 2*np.pi*k/3
        curvas.append((np.cos(np.pi + a0 - p1)/u1, np.sin(np.pi + a0 - p1)/u1, AZUL))
        curvas.append((np.cos(a0 + p2)/u2, np.sin(a0 + p2)/u2, ROJO))
    fig, axs = plt.subplots(1, 2, figsize=FIGSIZE)
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.06, top=0.86, wspace=0.08)
    _marco_polar(axs[0], 18.5); _marco_polar(axs[1], 3.3)
    axs[0].set_title("vista completa", fontsize=13); axs[1].set_title(r"detalle junto a $r_U$", fontsize=13)
    arts = []
    for x, y, col in curvas:
        for ax in axs:
            arts.append((ax.plot([], [], color=col, lw=1.3)[0], x, y))
    fig.text(0.5, 0.93, rf"Órbitas críticas de fotones ($E=E_U$): COFK (azul) y COSK (rojo) tienden a $r_U\approx{RUa:.2f}$",
             ha="center", fontsize=14)
    nota_parametros(fig, r"$M=1,\ Q=0.8,\ \gamma=0.05,\ K=10$", y=0.005)
    N = 110

    def frame(i):
        s = suave((i + 1)/(N - 12))
        for ln, x, y in arts:
            k = max(int(s*len(x)), 2)
            ln.set_data(x[:k], y[:k])
    guarda_gif(fig, frame, N, "figA_4_fotones_criticos")


def figA_5():
    curvas = []
    for f, c in zip((0.9, 0.7, 0.5, 0.3), (AZUL, VERDE, NARANJA, MORADO)):
        b = f*bUa
        cc = FA(b)
        # entrante desde r = 17.5 hasta r = 1.2 (cruza r_+)
        u1, p1 = directo_poly(cc, 1/17.5, 1/1.2, n=2000)
        ang = np.pi - np.arcsin(min(b/17.5, 1)) - p1
        curvas.append((np.cos(ang)/u1, np.sin(ang)/u1, c, "-"))
        # saliente desde r = 2.3 hasta r++
        u2, p2 = directo_poly(cc, 1/2.3, 1/(RPPa - 0.05), n=2000)
        ang2 = -np.pi/2 + p2
        curvas.append((np.cos(ang2)/u2, np.sin(ang2)/u2, c, "--"))
    fig, ax = nueva_figura()
    fig.subplots_adjust(left=0.02, right=0.98, bottom=0.04, top=0.9)
    _marco_polar(ax, 18.5)
    ax.set_ylim(-11, 11); ax.set_xlim(-19, 19)
    arts = [(ax.plot([], [], color=c, ls=ls, lw=1.6)[0], ax.plot([], [], "o", color=c, ms=5)[0], x, y)
            for (x, y, c, ls) in curvas]
    ax.set_title(r"Zona de captura $b<b_U$: entrantes (—) capturados, salientes (- -) escapan hacia $r_{++}$", fontsize=13)
    nota_parametros(fig, r"$b/b_U=0.9,\ 0.7,\ 0.5,\ 0.3$;  $M=1,\ Q=0.8,\ \gamma=0.05,\ K=10$", y=0.005)
    N = 100

    def frame(i):
        s = suave((i + 1)/(N - 12))
        for ln, hd, x, y in arts:
            k = max(int(s*len(x)), 2)
            ln.set_data(x[:k], y[:k]); hd.set_data([x[k - 1]], [y[k - 1]])
    guarda_gif(fig, frame, N, "figA_5_zona_captura")


if __name__ == "__main__":
    print(f"Apéndice A: r_U={RUa:.4f}, E_U^2={EU2a:.4f}, b_U={bUa:.4f}")
    ejecutar({"fig8_1": fig8_1, "fig8_2": fig8_2, "fig8_3": fig8_3, "fig8_4": fig8_4, "fig8_5": fig8_5,
              "fig8_6": fig8_6, "fig8_7": fig8_7, "fig8_8": fig8_8,
              "figA_1": figA_1, "figA_2": figA_2, "figA_3": figA_3, "figA_4": figA_4, "figA_5": figA_5})
