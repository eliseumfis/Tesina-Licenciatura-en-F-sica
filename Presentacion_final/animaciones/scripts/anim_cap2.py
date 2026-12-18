"""Animaciones del capítulo 2 (geometría de fondo): figuras 2.1 a 2.7."""
from base import *
from matplotlib import cm, colors

import cap2_inmersion as CI          # perfil z(r) del encaje (TesinaParte2/cap08_fotones/python)
import cap8_fuera_ecuador as FE      # ISCO/OSCO del cap. 8


# ---------------------------------------------------------------------------
def fig2_1():
    """m(r) = M + m_EM + m_q se construye de izquierda a derecha."""
    r = np.linspace(0.25, 16, 800)
    mEM = -Q**2/(2*r)
    mq = GAMMA*r**2/2
    curvas = [(M + mEM, AZUL, r"$M+m_{\rm EM}(r)$", "-"),
              (mq, VERDE, r"$m_q(r)=\gamma r^2/2$", "-"),
              (M + mEM + mq, NEGRO, r"$m(r)$", "-"),
              (M + mEM, ROJO, r"$m(r)-m_q(r)$", (0, (5, 3)))]
    fig, ax = nueva_figura()
    fig.subplots_adjust(left=0.08, right=0.97, bottom=0.13, top=0.9)
    ax.axhline(M, color=GRIS, lw=0.8, ls=":")
    ax.text(15.8, M + 0.08, r"$M$", ha="right", color=GRIS)
    lines = [ax.plot([], [], color=c, lw=2.2 if k == 2 else 1.6, ls=ls, label=lab)[0]
             for k, (y, c, lab, ls) in enumerate(curvas)]
    pts = [ax.plot([], [], "o", color=c, ms=6)[0] for (_, c, _, _) in curvas]
    ax.set_xlim(0, 16); ax.set_ylim(-0.6, 5)
    ax.set_xlabel(r"$r/M$"); ax.set_ylabel(r"$m(r)$")
    ax.legend(loc="upper left")
    ax.set_title("Función de masa: la quintaesencia domina a grandes r")
    nota_parametros(fig, r"$M=1,\ Q=0.8,\ \gamma=0.05,\ w_q=-2/3$")
    N = 70

    def frame(i):
        k = int(len(r)*suave((i + 1)/N))
        k = max(k, 2)
        for ln, pt, (y, *_) in zip(lines, pts, curvas):
            ln.set_data(r[:k], y[:k])
            pt.set_data([r[k - 1]], [y[k - 1]])
    guarda_gif(fig, frame, N, "fig2_1_funcion_masa")


# ---------------------------------------------------------------------------
def fig2_2():
    """Densidad y presiones de quintaesencia al variar gamma."""
    r = np.linspace(0.4, 6, 500)
    fig, ax = nueva_figura()
    fig.subplots_adjust(left=0.1, right=0.97, bottom=0.13, top=0.9)
    l1, = ax.plot([], [], color=AZUL, lw=2, label=r"$\rho_q=\gamma/(4\pi r)$")
    l2, = ax.plot([], [], color=ROJO, lw=2, label=r"$p_r=-\rho_q$")
    l3, = ax.plot([], [], color=VERDE, lw=2, label=r"$p_\theta=-\rho_q/2$")
    ax.axhline(0, color=GRIS, lw=0.8)
    ax.set_xlim(0.4, 6); ax.set_ylim(-0.035, 0.035)
    ax.set_xlabel(r"$r/M$"); ax.set_ylabel("densidad, presión")
    ax.legend(loc="lower right")
    ax.set_title(r"Fluido de quintaesencia anisótropo ($w_q=-2/3$)")
    txt = ax.text(0.97, 0.93, "", transform=ax.transAxes, ha="right", fontsize=15)
    chk = ax.text(0.97, 0.84, "", transform=ax.transAxes, ha="right", fontsize=12, color=GRIS)
    N = 80

    def frame(i):
        g = 0.01 + 0.09*(0.5 - 0.5*np.cos(2*np.pi*i/N))
        rho = g/(4*np.pi*r)
        l1.set_data(r, rho); l2.set_data(r, -rho); l3.set_data(r, -rho/2)
        txt.set_text(rf"$\gamma={g:.3f}$")
        res = np.max(np.abs(-rho + 2*(-rho/2) - 3*(-2/3)*rho))
        chk.set_text(rf"$\max|p_r+2p_\theta-3w_q\rho_q| = {res:.1e}$")
    guarda_gif(fig, frame, N, "fig2_2_densidad_presiones")


# ---------------------------------------------------------------------------
def fig2_3():
    """B(r) mientras gamma crece de 0 a 0.1: aparece el horizonte cosmológico."""
    r = np.linspace(0.15, 26, 1500)
    fig, ax = nueva_figura()
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.13, top=0.9)
    ax.plot(r, B(r, g=0), ":", color=NEGRO, lw=1.4, label=r"$(Q,\gamma)=(0.8,0)$ RN")
    ax.plot(r, B(r, g=0.05), color=ROJO, lw=1, alpha=0.35, label=r"$(0.8,0.05)$")
    ax.plot(r, B(r, g=0.1), color=AZUL, lw=1, alpha=0.35, label=r"$(0.8,0.1)$")
    ax.axhline(0, color=GRIS, lw=0.8)
    ln, = ax.plot([], [], color=NEGRO, lw=2.4)
    pts, = ax.plot([], [], "o", color=MORADO, ms=8, zorder=5)
    lab = [ax.text(0, 0, "", fontsize=12, color=MORADO, ha="center") for _ in range(3)]
    ax.set_xlim(0, 26); ax.set_ylim(-2.0, 1.3)
    ax.set_xlabel(r"$r/M$"); ax.set_ylabel(r"$B(r)$")
    ax.legend(loc="lower left")
    txt = ax.text(0.97, 0.9, "", transform=ax.transAxes, ha="right", fontsize=16)
    ax.set_title(r"Función lapso $B(r)=1-2M/r+Q^2/r^2-\gamma r$")
    N = 90
    nombres = [r"$r_-$", r"$r_+$", r"$r_{++}$"]

    def frame(i):
        g = 0.1*suave(i/(N - 15))
        ln.set_data(r, B(r, g=g))
        h = horizontes(g=g)
        h = [x for x in h if x < 26]
        pts.set_data(h, np.zeros(len(h)))
        for k in range(3):
            if k < len(h):
                lab[k].set_position((h[k], 0.12)); lab[k].set_text(nombres[k])
            else:
                lab[k].set_text("")
        txt.set_text(rf"$\gamma={g:.3f}$")
    guarda_gif(fig, frame, N, "fig2_3_funcion_lapso")


# ---------------------------------------------------------------------------
def _superficie_encaje(M_=1.0, Q_=0.8, g_=0.05, n=160, rmax=None):
    rm, rp, rpp, zfun, ztot = CI.perfil(M_, Q_, g_)
    rtop = rpp if rmax is None else rmax
    u = np.linspace(0, 1, n)
    rr = rp + (rtop - rp)*(0.5 - 0.5*np.cos(np.pi*u))      # densifica cerca de los horizontes
    zz = np.array([zfun(x) for x in rr])
    return rp, rpp, rr, zz, zfun


def fig2_4():
    """Diagrama de encaje (vasija) entre r_+ y r_++: se construye girando y luego rota."""
    rp, rpp, rr, zz, _ = _superficie_encaje()
    fig = plt.figure(figsize=FIGSIZE)
    ax = fig.add_axes([0.0, 0.0, 0.62, 1.0], projection="3d")
    ax2 = fig.add_axes([0.66, 0.16, 0.31, 0.7])
    ax2.plot(rr, zz, color=NEGRO, lw=1.8)
    ax2.axvline(rp, color=ROJO, ls="--", lw=1); ax2.axvline(rpp, color=AZUL, ls="--", lw=1)
    ax2.text(rp + 0.3, zz.max()*0.05, r"$r_+$", color=ROJO); ax2.text(rpp - 0.3, zz.max()*0.05, r"$r_{++}$", color=AZUL, ha="right")
    ax2.set_xlabel(r"$r/M$"); ax2.set_ylabel(r"$z(r)$")
    ax2.set_title(r"$z'(r)=\sqrt{1/B-1}$", fontsize=13)
    cur, = ax2.plot([], [], "o", color=MORADO, ms=7)
    N1, N2 = 50, 60
    PH = np.linspace(0, 2*np.pi, 90)
    Rg, Pg = np.meshgrid(rr, PH)
    Zg = np.tile(zz, (len(PH), 1))
    norm = colors.Normalize(zz.min(), zz.max())
    lim = rpp*1.02
    fig.text(0.02, 0.93, "Encaje de la tajada ecuatorial", fontsize=15)
    nota_parametros(fig, r"$M=1,\ Q=0.8,\ \gamma=0.05$")

    def frame(i):
        ax.cla()
        ax.set_axis_off()
        if i < N1:
            k = max(int(len(PH)*suave((i + 1)/N1)), 2)
            az = -60
        else:
            k = len(PH)
            az = -60 + 360*(i - N1)/N2
        X, Y = Rg[:k]*np.cos(Pg[:k]), Rg[:k]*np.sin(Pg[:k])
        ax.plot_surface(X, Y, Zg[:k], facecolors=cm.viridis(norm(Zg[:k])), rstride=2, cstride=3,
                        linewidth=0.1, edgecolor=(0, 0, 0, 0.15), shade=False, antialiased=False)
        ax.plot(rp*np.cos(PH), rp*np.sin(PH), 0*PH + zz[0], color=ROJO, lw=2.2)
        ax.plot(rpp*np.cos(PH), rpp*np.sin(PH), 0*PH + zz[-1], color=AZUL, lw=2.2)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_zlim(zz.min(), zz.max())
        ax.set_box_aspect((1, 1, 0.75))
        ax.view_init(elev=24, azim=az)
        j = int((len(rr) - 1)*((i % 25)/24))
        cur.set_data([rr[j]], [zz[j]])
    guarda_gif(fig, frame, N1 + N2, "fig2_4_encaje_vasija")


# ---------------------------------------------------------------------------
def fig2_5():
    """Horizontes como función de gamma (arriba) y de Q (abajo), con B(r) a la derecha."""
    gs_ = np.linspace(0.005, 0.18, 400)
    Qs_ = np.linspace(0.0, 1.2, 400)

    def tres(g, Qv):
        h = horizontes(Q=Qv, g=g)
        return h if len(h) == 3 else (h + [np.nan]*3)[:3] if len(h) else [np.nan]*3

    def clasif(g, Qv):
        h = horizontes(Q=Qv, g=g)
        out = [np.nan]*3
        if len(h) == 3:
            return h
        if len(h) == 1:          # sobrevive r_- (en (a)) o r_++ (en (b))
            if h[0] < 2:
                out[0] = h[0]
            else:
                out[2] = h[0]
        return out
    HG = np.array([clasif(g, 0.8) for g in gs_])
    HQ = np.array([clasif(0.05, Qv) for Qv in Qs_])
    fig, axs = plt.subplots(2, 2, figsize=FIGSIZE, gridspec_kw=dict(width_ratios=[1.1, 1]))
    fig.subplots_adjust(left=0.08, right=0.98, bottom=0.1, top=0.93, hspace=0.45, wspace=0.25)
    cols = [VERDE, ROJO, AZUL]
    rr = np.linspace(0.1, 40, 2000)
    for fila, (xs, H, xl, xc) in enumerate([(gs_, HG, r"$\gamma$", 0.1374), (Qs_, HQ, r"$Q$", 1.0279)]):
        a = axs[fila, 0]
        for k in range(3):
            a.plot(xs, H[:, k], color=cols[k], lw=1, alpha=0.3)
        a.axvspan(xc, xs[-1], color=GRIS, alpha=0.12)
        a.set_yscale("log"); a.set_ylim(0.2, 60); a.set_xlim(xs[0], xs[-1])
        a.set_xlabel(xl); a.set_ylabel(r"$r_h$")
        b = axs[fila, 1]
        b.axhline(0, color=GRIS, lw=0.8)
        b.set_xlim(0, 25); b.set_ylim(-1.5, 1.2); b.set_ylabel(r"$B(r)$")
        b.set_xlabel(r"$r/M$")
    axs[0, 0].set_title(r"(a) $Q=0.8$ fijo", fontsize=13)
    axs[1, 0].set_title(r"(b) $\gamma=0.05$ fijo", fontsize=13)
    dyn = {}
    for fila in range(2):
        dyn[fila] = dict(
            tr=[axs[fila, 0].plot([], [], color=cols[k], lw=2.2)[0] for k in range(3)],
            mk=[axs[fila, 0].plot([], [], "o", color=cols[k], ms=6)[0] for k in range(3)],
            bl=axs[fila, 1].plot([], [], color=NEGRO, lw=2)[0],
            br=axs[fila, 1].plot([], [], "o", color=MORADO, ms=7)[0],
            tx=axs[fila, 1].text(0.97, 0.85, "", transform=axs[fila, 1].transAxes, ha="right", fontsize=13))
    N1 = 60

    def frame(i):
        fila = 0 if i < N1 else 1
        s = suave((i if fila == 0 else i - N1)/(N1 - 1))
        xs, H = (gs_, HG) if fila == 0 else (Qs_, HQ)
        k = max(int(s*(len(xs) - 1)), 1)
        d = dyn[fila]
        for j in range(3):
            d["tr"][j].set_data(xs[:k + 1], H[:k + 1, j])
            d["mk"][j].set_data([xs[k]], [H[k, j]])
        if fila == 0:
            Bv = B(rr, Q=0.8, g=xs[k]); d["tx"].set_text(rf"$\gamma={xs[k]:.3f}$")
            h = horizontes(Q=0.8, g=xs[k])
        else:
            Bv = B(rr, Q=xs[k], g=0.05); d["tx"].set_text(rf"$Q={xs[k]:.3f}$")
            h = horizontes(Q=xs[k], g=0.05)
        d["bl"].set_data(rr, Bv)
        d["br"].set_data(h, np.zeros(len(h)))
    guarda_gif(fig, frame, 2*N1, "fig2_5_horizontes_gamma_Q")


# ---------------------------------------------------------------------------
def fig2_6():
    """Superficies r_-(gamma,Q), r_+(gamma,Q), r_++(gamma,Q) con vista giratoria."""
    G = np.linspace(0.02, 0.2, 120)
    Qv = np.linspace(0.0, 1.2, 120)
    GG, QQ = np.meshgrid(G, Qv)
    H = np.full(GG.shape + (3,), np.nan)
    for i in range(GG.shape[0]):
        for j in range(GG.shape[1]):
            h = horizontes(Q=QQ[i, j], g=GG[i, j])
            if len(h) == 3:
                H[i, j] = h
    H[H > 12] = np.nan
    rd1 = np.linspace(1.0, 2.0, 200)       # r_- = r_+
    rd2 = np.linspace(2.0, 4.0, 200)       # r_+ = r_++
    curva = lambda rd: (2*(rd - 1)/(3*rd**2), np.sqrt(np.clip((4*rd - rd**2)/3, 0, None)), rd)
    fig = plt.figure(figsize=FIGSIZE)
    ax = fig.add_axes([0.02, 0.0, 0.96, 1.0], projection="3d")
    for k, c in enumerate([VERDE, ROJO, AZUL]):
        ax.plot_surface(GG, QQ, H[:, :, k], color=c, alpha=0.55, linewidth=0, antialiased=False, shade=True)
    g1, q1, z1 = curva(rd1); g2, q2, z2 = curva(rd2)
    ax.plot(g1, q1, z1, "--", color=NEGRO, lw=2)
    ax.plot(g2, q2, z2, "-", color=NEGRO, lw=2)
    ax.scatter([1/6], [2/np.sqrt(3)], [2], marker="*", s=220, color="gold", edgecolor=NEGRO, zorder=10)
    ax.scatter([0.05], [0.8], [horizontes()[1]], s=30, color=NEGRO)
    ax.set_xlabel(r"$\gamma$", labelpad=8); ax.set_ylabel(r"$Q$", labelpad=8); ax.set_zlabel(r"$r_h$", labelpad=6)
    ax.set_zlim(0, 12)
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.pane.fill = False
    fig.text(0.03, 0.93, r"Estructura de horizontes en $(\gamma,Q)$", fontsize=15)
    fig.text(0.03, 0.87, r"verde $r_-$, rojo $r_+$, azul $r_{++}$;  $\star$: $r_-=r_+=r_{++}=2M$", fontsize=12, color=GRIS)
    N = 90

    def frame(i):
        ax.view_init(elev=22 + 8*np.sin(2*np.pi*i/N), azim=-130 + 360*i/N)
    guarda_gif(fig, frame, N, "fig2_6_estructura_horizontes_3D")


# ---------------------------------------------------------------------------
def fig2_7():
    """Encaje del cap. 8 (Q=0.3, gamma=0.001) con las ISCO/OSCO de partículas cargadas."""
    Mx, Qx, gx = 1.0, 0.3, 0.001
    rp, rpp, rr, zz, zfun = _superficie_encaje(Mx, Qx, gx, n=140, rmax=40.0)
    PH = np.linspace(0, 2*np.pi, 100)
    Rg, Pg = np.meshgrid(rr, PH)
    Zg = np.tile(zz, (len(PH), 1))
    norm = colors.Normalize(zz.min(), zz.max())
    cq = {-5.0: AZUL, -2.0: CELESTE, 0.0: NEGRO, 2.0: ROJO}
    anillos = []
    for qv in FE.QS:
        ce = FE.isco_osco(qv)[2]
        anillos.append((ce[0], zfun(ce[0]), cq[qv], "-"))
        if ce[1] < 40:
            anillos.append((ce[1], zfun(ce[1]), cq[qv], "--"))
    fig = plt.figure(figsize=FIGSIZE)
    ax = fig.add_axes([0.0, 0.0, 0.75, 1.0], projection="3d")
    ax.computed_zorder = False
    ax.plot_surface(Rg*np.cos(Pg), Rg*np.sin(Pg), Zg, facecolors=cm.viridis(norm(Zg)), rstride=2, cstride=2,
                    linewidth=0.1, edgecolor=(0, 0, 0, 0.12), shade=False, antialiased=False, alpha=0.75, zorder=1)
    for (ra, za, c, ls) in anillos:
        ax.plot(ra*np.cos(PH), ra*np.sin(PH), 0*PH + za + 0.1, color=c, ls=ls, lw=2.6, zorder=5)
    ax.set_axis_off()
    ax.set_xlim(-40, 40); ax.set_ylim(-40, 40); ax.set_box_aspect((1, 1, 0.55))
    fig.text(0.02, 0.93, r"Encaje con ISCO (—) y OSCO (- -)", fontsize=15)
    for k, (qv, c) in enumerate(cq.items()):
        fig.text(0.78, 0.7 - 0.07*k, rf"$q={qv:+.0f}$" if qv else r"$q=0$", color=c, fontsize=15)
    nota_parametros(fig, r"$M=1,\ Q=0.3,\ \gamma=0.001,\ m=1$")
    N = 90

    def frame(i):
        ax.view_init(elev=60 - 38*suave(i/(N/2)) if i < N/2 else 22 + 38*suave((i - N/2)/(N/2)),
                     azim=-60 + 360*i/N)
    guarda_gif(fig, frame, N, "fig2_7_encaje_ISCO_OSCO")


if __name__ == "__main__":
    ejecutar({"fig2_1": fig2_1, "fig2_2": fig2_2, "fig2_3": fig2_3, "fig2_4": fig2_4,
              "fig2_5": fig2_5, "fig2_6": fig2_6, "fig2_7": fig2_7})
