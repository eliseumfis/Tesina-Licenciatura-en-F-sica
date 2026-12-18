"""Animaciones de los capítulos 3 a 6: figuras 3.1-3.2, 4.1-4.2, 5.1-5.4, 6.1-6.2."""
from base import *
from scipy.integrate import quad, cumulative_trapezoid

K0, J0 = 4.0, 3.0          # valores de los caps. 3, 5 y 6


def periodo_mino(E, K, rp, ra, **p):
    c = P5coef(E, K, **p)
    f = lambda chi: ((ra - rp)/2*np.sin(chi))/np.sqrt(max(np.polyval(c, (rp + ra)/2 - (ra - rp)/2*np.cos(chi)), 1e-300))
    return 2*quad(f, 0, np.pi, limit=400)[0]


def orbita_ligada(E, K, qq, nper, g=0.001, npts=6000, **extra):
    """Órbita ligada exterior en el marco z || J: r(lambda) desde el periastro."""
    p = dict(q=qq, g=g, **extra)
    rr = raices_reales(P5coef(E, K, **p))
    rp, ra = rr[-3], rr[-2]
    T = periodo_mino(E, K, rp, ra, **p)
    lam, r = integra_radial(E, K, rp*(1 + 1e-10), nper*T, sgn=+1, npts=npts, **p)
    return lam, r, rp, ra, T


# ---------------------------------------------------------------------------
def fig3_1():
    r = np.linspace(0.2, 19, 3000)
    Vp, Vm = Vpm(r, K0)
    rm, rpH, rpp = horizontes()
    EU = 0.920708
    fig, ax = nueva_figura()
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.13, top=0.9)
    ax.plot(r, Vp, color=ROJO, lw=2, label=r"$V_+(r)$")
    ax.plot(r, Vm, color=AZUL, lw=1.5, label=r"$V_-(r)$")
    for h in (rpH, rpp):
        ax.axvline(h, color=GRIS, ls="--", lw=1)
    ax.text(rpH + 0.15, -1.4, r"$r_+$", color=GRIS); ax.text(rpp - 0.15, -1.4, r"$r_{++}$", color=GRIS, ha="right")
    ax.plot([3.0012], [EU], "o", color=NEGRO, ms=6, zorder=6)
    ax.text(3.2, EU + 0.06, r"$(r_U,E_U)$", fontsize=12)
    ax.set_xlim(0, 19); ax.set_ylim(-1.6, 2.0)
    ax.set_xlabel(r"$r/M$"); ax.set_ylabel(r"$V_\pm(r)$")
    ax.legend(loc="upper right")
    ax.set_title(r"Potencial efectivo y puntos de retorno ($K=4$)")
    lE = ax.axhline(0.5, color=VERDE, lw=1.8)
    pts, = ax.plot([], [], "o", color=VERDE, ms=8, zorder=7)
    fill = [None]
    txt = ax.text(0.03, 0.92, "", transform=ax.transAxes, fontsize=15)
    reg = ax.text(0.03, 0.83, "", transform=ax.transAxes, fontsize=13, color=GRIS)
    nota_parametros(fig, r"$M=1,\ Q_e=0.48,\ Q_m=0.64,\ \gamma=0.05,\ m=1,\ q=0.5$")
    N = 100

    def frame(i):
        E = 0.6 + 0.46*(0.5 - 0.5*np.cos(2*np.pi*i/N))
        lE.set_ydata([E, E])
        raiz = [x for x in raices_reales(P5coef(E, K0)) if 0.3 < x < 19]
        pts.set_data(raiz, [E]*len(raiz))
        if fill[0] is not None:
            fill[0].remove()
        fill[0] = ax.fill_between(r, Vp, E, where=(Vp <= E) & (r > rpH) & (r < rpp), color=VERDE, alpha=0.15)
        txt.set_text(rf"$E={E:.3f}$")
        reg.set_text("ligada interior + dispersión exterior" if E < EU else "sin barrera: captura")
    guarda_gif(fig, frame, N, "fig3_1_potencial_efectivo")


# ---------------------------------------------------------------------------
def fig3_2():
    th = np.linspace(0.01, np.pi - 0.01, 2000)
    Theta = lambda qq, K, J: K**2 - (J + qq*Qm*np.cos(th))**2/np.sin(th)**2
    fig, ax = nueva_figura()
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.14, top=0.9)
    deg = np.degrees(th)
    ax.plot(deg, Theta(0, K0, J0), color=ROJO, lw=1.6, label=r"neutra $q=0$")
    ax.plot(deg, -J0**2/np.tan(th)**2, "--", color=GRIS, lw=1.2, label=r"$q=0,\ K=|J|$")
    ln, = ax.plot([], [], color=AZUL, lw=2.4, label="cargada")
    ax.axhline(0, color=NEGRO, lw=0.8)
    ax.axvline(90, color=GRIS, lw=0.6, ls=":")
    b0 = np.degrees(np.arcsin(J0/K0))
    ax.plot([b0, 180 - b0], [-3.2, -3.2], color=ROJO, lw=5, solid_capstyle="butt")
    bar, = ax.plot([], [], color=AZUL, lw=5, solid_capstyle="butt")
    cen, = ax.plot([], [], "v", color=AZUL, ms=9)
    ax.set_xlim(0, 180); ax.set_ylim(-6, 18)
    ax.set_xlabel(r"$\theta$ (grados)"); ax.set_ylabel(r"$\Theta(\theta)=K^2-\dfrac{(J+qQ_m\cos\theta)^2}{\sin^2\theta}$")
    ax.legend(loc="upper right")
    ax.set_title(r"Potencial polar: el monopolo desplaza la banda ($K=4,\ J=3$)")
    txt = ax.text(0.03, 0.9, "", transform=ax.transAxes, fontsize=15)
    tb = ax.text(0.03, 0.8, "", transform=ax.transAxes, fontsize=13, color=AZUL)
    N = 100

    def frame(i):
        qq = 1.5*np.sin(2*np.pi*i/N)
        if i < 8:
            qq = 0.0
        ln.set_data(deg, Theta(qq, K0, J0))
        a = qq*Qm
        c = np.roots([K0**2 + a**2, 2*a*J0, J0**2 - K0**2]).real
        t1, t2 = sorted(np.degrees(np.arccos(c)))
        bar.set_data([t1, t2], [-4.6, -4.6])
        xi0 = -a*J0/(K0**2 + a**2)
        cen.set_data([np.degrees(np.arccos(xi0))], [-4.0])
        txt.set_text(rf"$q={qq:+.2f}$")
        tb.set_text(rf"banda $[{t1:.1f}^\circ,\ {t2:.1f}^\circ]$")
    guarda_gif(fig, frame, N, "fig3_2_potencial_polar")


# ---------------------------------------------------------------------------
def _cono(ax, thc, R=1.0, color=AZUL, alpha=0.18, n=40):
    rr = np.linspace(0, R, 12)
    ps = np.linspace(0, 2*np.pi, n)
    RR, PP = np.meshgrid(rr, ps)
    ax.plot_surface(RR*np.sin(thc)*np.cos(PP), RR*np.sin(thc)*np.sin(PP), RR*np.cos(thc),
                    color=color, alpha=alpha, linewidth=0, antialiased=False, shade=False)


def fig4_1():
    qs = np.linspace(-6, 6, 300)
    Ks = np.linspace(0.2, 10, 300)
    QQ, KK = np.meshgrid(qs, Ks)
    TH = np.degrees(np.pi/2 + np.arctan(QQ*Qm/KK))
    fig = plt.figure(figsize=FIGSIZE)
    ax = fig.add_axes([0.08, 0.13, 0.42, 0.75])
    cf = ax.contourf(QQ, KK, TH, levels=np.arange(10, 171, 10), cmap="coolwarm")
    ax.contour(QQ, KK, TH, levels=np.arange(10, 171, 10), colors="k", linewidths=0.4)
    cb = fig.colorbar(cf, ax=ax, pad=0.02); cb.set_label(r"$\theta_c$ (grados)")
    ax.plot([0.5], [4], "o", mfc="white", mec=NEGRO, ms=8)
    ax.set_xlabel(r"$q$"); ax.set_ylabel(r"$K$")
    ax.set_title(r"$\cos\theta_c=-qQ_m/\sqrt{K^2+q^2Q_m^2}$", fontsize=14)
    mk, = ax.plot([], [], "o", color="gold", mec=NEGRO, ms=11, zorder=8)
    tr, = ax.plot([], [], color=NEGRO, lw=1)
    ax3 = fig.add_axes([0.55, 0.02, 0.45, 0.92], projection="3d")
    N = 100
    tt = np.arange(N)/N
    qpath = 5.0*np.sin(2*np.pi*tt)
    Kpath = 5.0 + 3.6*np.cos(2*np.pi*tt)

    def frame(i):
        qq, K = qpath[i], Kpath[i]
        mk.set_data([qq], [K]); tr.set_data(qpath[:i + 1], Kpath[:i + 1])
        thc = np.pi/2 + np.arctan(qq*Qm/K)
        ax3.cla(); ax3.set_axis_off()
        _cono(ax3, thc, color=ROJO if qq > 0 else AZUL, alpha=0.25)
        ps = np.linspace(0, 2*np.pi, 100)
        ax3.plot(np.sin(thc)*np.cos(ps), np.sin(thc)*np.sin(ps), np.cos(thc) + 0*ps, color=NEGRO, lw=1.5)
        ax3.quiver(0, 0, 0, 0, 0, 1.15, color=NEGRO, lw=2, arrow_length_ratio=0.12)
        ax3.text(0, 0, 1.25, r"$\vec{\mathcal{J}}$", fontsize=16)
        ax3.plot([-1, 1], [0, 0], [0, 0], color=GRIS, lw=0.6, ls=":")
        ax3.set_xlim(-1, 1); ax3.set_ylim(-1, 1); ax3.set_zlim(-1, 1.2)
        ax3.set_box_aspect((1, 1, 1.1))
        ax3.view_init(elev=12, azim=-60)
        ax3.set_title(rf"$q={qq:+.2f},\ K={K:.2f}:\ \theta_c={np.degrees(thc):.1f}^\circ$", fontsize=14)
    guarda_gif(fig, frame, N, "fig4_1_angulo_cono")


# ---------------------------------------------------------------------------
QC, KC, EC = -6.0, 10.0, 0.90556            # órbita ligada de la fig. 4.2 (gamma = 0.001)


def _orbita_cono(nper=6):
    lam, r, rp, ra, T = orbita_ligada(EC, KC, QC, nper, npts=8000)
    Jc = np.hypot(KC, QC*Qm)
    thc = np.arccos(-QC*Qm/Jc)
    psi = Jc*lam
    return lam, r, psi, thc, rp, ra, T, Jc


def fig4_2():
    lam, r, psi, thc, rp, ra, T, Jc = _orbita_cono(6)
    print(f"   fig 4.2: rp={rp:.3f} ra={ra:.3f} theta_c={np.degrees(thc):.2f} T_lambda={T:.4f}")
    x, y, z = cono_xyz(r, psi, thc)
    # periastros
    ip = [0] + [k for k in range(1, len(r) - 1) if r[k] < r[k - 1] and r[k] <= r[k + 1]]
    fig = plt.figure(figsize=FIGSIZE)
    ax = fig.add_axes([0.0, 0.03, 0.55, 0.92], projection="3d")
    ax2 = fig.add_axes([0.6, 0.12, 0.36, 0.74])
    ax.computed_zorder = False
    _cono(ax, thc, R=31, alpha=0.12)
    u, v = np.mgrid[0:2*np.pi:30j, 0:np.pi:15j]
    ax.plot_surface(1.6*np.cos(u)*np.sin(v), 1.6*np.sin(u)*np.sin(v), 1.6*np.cos(v), color="k", zorder=2)
    ps = np.linspace(0, 2*np.pi, 200)
    for rr_ in (rp, ra):
        ax.plot(*cono_xyz(rr_, ps, thc), color=GRIS, ls=":", lw=1, zorder=3)
    ax.plot([0, 0], [0, 0], [0, 19], color=NEGRO, lw=1.5, zorder=4)
    ax.text(0, 0, 20, r"$\vec{\mathcal{J}}$", fontsize=15)
    ln3, = ax.plot([], [], [], color=MORADO, lw=1.6, zorder=6)
    hd3, = ax.plot([], [], [], "o", color=NARANJA, ms=6, zorder=7)
    ax.set_xlim(-28, 28); ax.set_ylim(-28, 28); ax.set_zlim(0, 20)
    ax.set_box_aspect((1, 1, 0.42)); ax.set_axis_off()
    ax.set_title(r"(a) marco $\hat z\parallel\vec{\mathcal{J}}$, $\theta_c=69.0^\circ$", fontsize=13)
    for rr_ in (rp, ra):
        ax2.plot(rr_*np.sin(thc)*np.cos(ps), rr_*np.sin(thc)*np.sin(ps), color=GRIS, ls=":", lw=1)
    ax2.add_patch(plt.Circle((0, 0), 1.6, color="k"))
    ln2, = ax2.plot([], [], color=MORADO, lw=1.3)
    hd2, = ax2.plot([], [], "o", color=NARANJA, ms=6)
    peri = [ax2.text(0, 0, "", fontsize=12, color=ROJO, ha="center", va="center") for _ in ip]
    perip, = ax2.plot([], [], "o", color=ROJO, ms=5)
    lim = ra*np.sin(thc)*1.12
    ax2.set_xlim(-lim, lim); ax2.set_ylim(-lim, lim); ax2.set_aspect("equal")
    ax2.set_xticks([]); ax2.set_yticks([])
    for s in ax2.spines.values():
        s.set_visible(False)
    ax2.set_title(r"(b) vista a lo largo de $\vec{\mathcal{J}}$: roseta", fontsize=13)
    nota_parametros(fig, r"$q=-6,\ K=10,\ E\simeq0.9056,\ \gamma=0.001,\ Q_e=0.48,\ Q_m=0.64$")
    N = 120

    def frame(i):
        k = max(int(len(r)*suave((i + 1)/(N - 10))), 2)
        ln3.set_data_3d(x[:k], y[:k], z[:k]); hd3.set_data_3d([x[k - 1]], [y[k - 1]], [z[k - 1]])
        ln2.set_data(x[:k], y[:k]); hd2.set_data([x[k - 1]], [y[k - 1]])
        vis = [j for j in ip if j < k]
        perip.set_data(x[vis], y[vis])
        for n_, j in enumerate(ip):
            if j < k:
                peri[n_].set_position((1.12*x[j], 1.12*y[j])); peri[n_].set_text(str(n_ + 1))
        ax.view_init(elev=14, azim=-60 + 60*i/N)
    guarda_gif(fig, frame, N, "fig4_2_orbita_cono_roseta")


# ---------------------------------------------------------------------------
def fig5_1():
    Jc = np.hypot(K0, q*Qm)
    lam = np.linspace(0, 2*np.pi/Jc, 600)
    th = theta_lambda(lam, K0, J0)
    ph = phi_lambda(lam, K0, J0)
    th1, th2 = th.max(), th.min()
    X, Y, Z = np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)
    cosi = J0/Jc
    jv = np.array([0, -np.sqrt(1 - cosi**2), cosi])     # dirección de J (eje del círculo)
    # orientar jv: el centro del círculo es el promedio de los puntos
    cen = np.array([X.mean(), Y.mean(), Z.mean()])
    jv = cen/np.linalg.norm(cen)
    fig = plt.figure(figsize=FIGSIZE)
    ax = fig.add_axes([0.0, 0.0, 0.5, 1.0], projection="3d")
    ax2 = fig.add_axes([0.58, 0.14, 0.39, 0.72])
    ax.computed_zorder = False
    u, v = np.mgrid[0:2*np.pi:40j, 0:np.pi:20j]
    ax.plot_wireframe(np.cos(u)*np.sin(v), np.sin(u)*np.sin(v), np.cos(v), color=GRIS, lw=0.3, alpha=0.5, zorder=1)
    ax.quiver(0, 0, 0, *(1.35*jv), color=NEGRO, lw=2, arrow_length_ratio=0.1, zorder=3)
    ax.text(*(1.45*jv), r"$\vec{\mathcal{J}}$", fontsize=15)
    ax.plot([0, 0], [0, 0], [-1.3, 1.3], color=GRIS, lw=0.8, ls="--")
    ax.text(0, 0, 1.38, r"$z$", fontsize=13, color=GRIS)
    ln, = ax.plot([], [], [], color=ROJO, lw=2.2, zorder=5)
    hd, = ax.plot([], [], [], "o", color=NARANJA, ms=8, zorder=6)
    ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_zlim(-1, 1); ax.set_box_aspect((1, 1, 1))
    ax.set_axis_off()
    ax2.axhspan(np.degrees(th2), np.degrees(th1), color=AZUL, alpha=0.1)
    ax2.axhline(np.degrees(th1), color=AZUL, ls="--", lw=1); ax2.axhline(np.degrees(th2), color=AZUL, ls="--", lw=1)
    ax2.text(0.02, np.degrees(th1) + 2, rf"$\theta_1\simeq{np.degrees(th1):.1f}^\circ$", fontsize=12)
    ax2.text(0.02, np.degrees(th2) - 7, rf"$\theta_2\simeq{np.degrees(th2):.1f}^\circ$", fontsize=12)
    l2, = ax2.plot([], [], color=ROJO, lw=2)
    h2, = ax2.plot([], [], "o", color=NARANJA, ms=7)
    ax2.set_xlim(0, lam[-1]); ax2.set_ylim(40, 150)
    ax2.set_xlabel(r"$\lambda$ (tiempo de Mino)"); ax2.set_ylabel(r"$\theta(\lambda)$ (grados)")
    ax2.set_title(r"Un período $2\pi/\mathcal{J}$", fontsize=13)
    fig.text(0.02, 0.93, r"Movimiento angular: círculo alrededor de $\vec{\mathcal{J}}$", fontsize=15)
    nota_parametros(fig, r"$q=0.5,\ Q_m=0.64,\ K=4,\ J=3$")
    N = 100

    def frame(i):
        k = max(int(len(lam)*min((i + 1)/80, 1)), 2)
        ln.set_data_3d(X[:k], Y[:k], Z[:k]); hd.set_data_3d([X[k - 1]], [Y[k - 1]], [Z[k - 1]])
        l2.set_data(lam[:k], np.degrees(th[:k])); h2.set_data([lam[k - 1]], [np.degrees(th[k - 1])])
        ax.view_init(elev=18, azim=-50 + 90*i/N)
    guarda_gif(fig, frame, N, "fig5_1_movimiento_angular")


# ---------------------------------------------------------------------------
def fig5_2():
    """El cono se desenrolla isométricamente sobre el plano (r, psi~)."""
    lam, r, psi, thc, rp, ra, T, Jc = _orbita_cono(4)
    s_c = np.sin(thc)
    pt = psi*s_c                                   # psi~ = psi sin(theta_c)
    Tot = 2*np.pi*s_c
    fig = plt.figure(figsize=FIGSIZE)
    ax = fig.add_axes([0.0, 0.0, 0.7, 1.0], projection="3d")
    info = fig.text(0.72, 0.6, "", fontsize=14)
    fig.text(0.72, 0.8, "El cono desarrollado", fontsize=17)
    fig.text(0.72, 0.45, rf"brecha $2\pi(1-\sin\theta_c)={np.degrees(2*np.pi*(1 - s_c)):.1f}^\circ$", fontsize=13, color=GRIS)
    fig.text(0.72, 0.38, r"$d\tilde\psi/d\lambda=K$", fontsize=14, color=GRIS)
    nota_parametros(fig, r"$q=-6,\ K=10,\ E\simeq0.90556,\ \gamma=0.001$")
    N1, N2, N3 = 25, 70, 25
    w = np.mod(pt, Tot)
    cortes = np.where(np.diff(w) < 0)[0] + 1

    def emb(rr, ang_t, alpha):
        """Punto (r, psi~) sobre el cono de semiángulo alpha (isometría, corte en psi~ = 0)."""
        sa = np.sin(alpha)
        a = ang_t/sa
        return rr*sa*np.cos(a), rr*sa*np.sin(a), rr*np.cos(alpha)

    def frame(i):
        ax.cla(); ax.set_axis_off()
        if i < N1:
            sm, el = 0.0, 22
        elif i < N1 + N2:
            sm = suave((i - N1)/(N2 - 1)); el = 22 + 68*sm
        else:
            sm, el = 1.0, 90
        alpha = thc + (np.pi/2 - 1e-4 - thc)*sm
        RR, AA = np.meshgrid(np.linspace(0, 31, 10), np.linspace(0, Tot, 60))
        X, Y, Z = emb(RR, AA, alpha)
        ax.plot_surface(X, Y, Z, color=AZUL, alpha=0.12, linewidth=0, shade=False)
        for a_ in (0.0, Tot):
            xe, ye, ze = emb(np.array([0, 31]), np.array([a_, a_]), alpha)
            ax.plot(xe, ye, ze, "--", color=NEGRO, lw=1.2)
        xo, yo, zo = emb(r, w, alpha)
        xo, yo, zo = [np.insert(c.astype(float), cortes, np.nan) for c in (xo, yo, zo)]
        ax.plot(xo, yo, zo, color=MORADO, lw=1.3)
        ip = [0] + [k for k in range(1, len(r) - 1) if r[k] < r[k - 1] and r[k] <= r[k + 1]]
        xp, yp, zp = emb(r[ip], w[ip], alpha)
        ax.plot(xp, yp, zp, "o", color=ROJO, ms=5)
        aa = np.linspace(0, Tot, 200)
        for rr_ in (rp, ra):
            ax.plot(*emb(rr_ + 0*aa, aa, alpha), color=GRIS, ls=":", lw=1)
        ax.set_xlim(-30, 30); ax.set_ylim(-30, 30); ax.set_zlim(-5, 30)
        ax.set_box_aspect((1, 1, 0.6))
        ax.view_init(elev=el, azim=-60)
        info.set_text(rf"semiángulo: ${np.degrees(alpha):.1f}^\circ$")
    guarda_gif(fig, frame, N1 + N2 + N3, "fig5_2_cono_desarrollado")


# ---------------------------------------------------------------------------
def fig5_3():
    lam, r, psi, thc, rp, ra, T, Jc = _orbita_cono(4)
    x, y, z = cono_xyz(r, psi, thc)
    rho = np.hypot(x, y)
    fig = plt.figure(figsize=FIGSIZE)
    ax = fig.add_axes([0.0, 0.03, 0.55, 0.92], projection="3d")
    ax2 = fig.add_axes([0.62, 0.14, 0.34, 0.72])
    ax.computed_zorder = False
    _cono(ax, thc, R=31, alpha=0.1)
    u, v = np.mgrid[0:2*np.pi:30j, 0:np.pi:15j]
    ax.plot_surface(1.6*np.cos(u)*np.sin(v), 1.6*np.sin(u)*np.sin(v), 1.6*np.cos(v), color="k", zorder=2)
    ln, = ax.plot([], [], [], color=MORADO, lw=1.5, zorder=5)
    hd, = ax.plot([], [], [], "o", color=NARANJA, ms=6, zorder=6)
    ax.set_xlim(-28, 28); ax.set_ylim(-28, 28); ax.set_zlim(0, 20); ax.set_box_aspect((1, 1, 0.42))
    ax.set_axis_off()
    ax.set_title(r"(a) órbita 3D, marco $\hat z\parallel\vec{\mathcal{J}}$", fontsize=13)
    rl = np.linspace(0, 31, 10)
    ax2.plot(rl*np.sin(thc), rl*np.cos(thc), ":", color=NEGRO, lw=1.2, label=rf"cono $\theta_c={np.degrees(thc):.1f}^\circ$")
    for rr_ in (rp, ra):
        a = np.linspace(0, np.pi/2, 100)
        ax2.plot(rr_*np.sin(a), rr_*np.cos(a), color=GRIS, lw=0.6, ls="--")
    l2, = ax2.plot([], [], color=MORADO, lw=3)
    h2, = ax2.plot([], [], "o", color=NARANJA, ms=7)
    ax2.set_xlim(0, 30); ax2.set_ylim(0, 30); ax2.set_aspect("equal")
    ax2.set_xlabel(r"$\rho=\sqrt{x^2+y^2}$"); ax2.set_ylabel(r"$z$")
    ax2.legend(loc="upper right"); ax2.set_title("(b) proyección $(\\rho,z)$", fontsize=13)
    nota_parametros(fig, r"$q=-6,\ K=10,\ E\simeq0.90556,\ \gamma=0.001,\ r_p=20.21,\ r_a=28.60$")
    N = 110

    def frame(i):
        k = max(int(len(r)*suave((i + 1)/(N - 10))), 2)
        ln.set_data_3d(x[:k], y[:k], z[:k]); hd.set_data_3d([x[k - 1]], [y[k - 1]], [z[k - 1]])
        l2.set_data(rho[:k], z[:k]); h2.set_data([rho[k - 1]], [z[k - 1]])
        ax.view_init(elev=12, azim=-70 + 70*i/N)
    guarda_gif(fig, frame, N, "fig5_3_orbita_cuatro_periodos")


# ---------------------------------------------------------------------------
def fig5_4():
    casos = [(-6.0, 10.0, 0.905558, MORADO), (0.0, 3.7, 0.9535, AZUL), (1.0, 2.6, 0.97, ROJO)]
    datos = []
    for qq, K, E, c in casos:
        lam, r, rp, ra, T = orbita_ligada(E, K, qq, 5, npts=6000)
        Jc = np.hypot(K, qq*Qm)
        thc = np.arccos(-qq*Qm/Jc)
        x, y, z = cono_xyz(r, Jc*lam, thc)
        ci = 0.55                            # J = 0.55 Jcal  ->  cos(iota) = 0.55
        si = np.sqrt(1 - ci**2)
        X, Y, Z = x, y*ci - z*si, y*si + z*ci     # rotación: el eje J queda inclinado respecto de z
        jdir = np.array([0, -si, ci])
        datos.append((X, Y, Z, jdir, ra, c, qq, K, E, rp))
        print(f"   fig 5.4 q={qq}: rp={rp:.3f} ra={ra:.3f} theta_c={np.degrees(thc):.1f}")
    fig = plt.figure(figsize=FIGSIZE)
    axs = [fig.add_axes([0.0 + 0.33*k, 0.02, 0.34, 0.85], projection="3d") for k in range(3)]
    lns, hds = [], []
    for ax, (X, Y, Z, jdir, ra, c, qq, K, E, rp) in zip(axs, datos):
        ax.plot([0, 1.1*ra*jdir[0]], [0, 1.1*ra*jdir[1]], [0, 1.1*ra*jdir[2]], color=NEGRO, lw=2)
        ax.plot([0, 0], [0, 0], [-ra, ra], color=GRIS, lw=0.7, ls="--")
        ax.scatter([0], [0], [0], color="k", s=30)
        lns.append(ax.plot([], [], [], color=c, lw=1.2)[0])
        hds.append(ax.plot([], [], [], "o", color=NARANJA, ms=5)[0])
        L = ra*1.05
        ax.set_xlim(-L, L); ax.set_ylim(-L, L); ax.set_zlim(-L, L); ax.set_box_aspect((1, 1, 1))
        ax.set_axis_off()
        ax.set_title(rf"$q={qq:+.0f},\ K={K},\ E={E}$", fontsize=13)
    fig.text(0.02, 0.93, r"Órbitas ligadas en el marco original ($J=0.55\,\mathcal{J}$; segmento negro: $\vec{\mathcal{J}}$)", fontsize=14)
    nota_parametros(fig, r"$M=1,\ Q_e=0.48,\ Q_m=0.64,\ \gamma=0.001,\ m=1$")
    N = 110

    def frame(i):
        for ax, ln, hd, d in zip(axs, lns, hds, datos):
            X, Y, Z = d[:3]
            k = max(int(len(X)*suave((i + 1)/(N - 10))), 2)
            ln.set_data_3d(X[:k], Y[:k], Z[:k]); hd.set_data_3d([X[k - 1]], [Y[k - 1]], [Z[k - 1]])
            ax.view_init(elev=15, azim=-60 + 90*i/N)
    guarda_gif(fig, frame, N, "fig5_4_tres_orbitas_marco_original")


# ---------------------------------------------------------------------------
def fig6_1():
    Jc = np.hypot(K0, q*Qm)
    lam = np.linspace(0, 3*2*np.pi/Jc, 1500)
    ph_num = phi_lambda(lam, K0, J0)                     # cuadratura de dphi/dlambda
    # forma cerrada: rotación del círculo uniforme sobre el cono alrededor de J
    thc = np.arccos(-q*Qm/Jc)
    ci = J0/Jc; si = np.sqrt(1 - ci**2)
    # fase: theta(0) = theta_lambda(0) (máximo de cos theta)  ->  psi0 = pi/2
    psi = Jc*lam + np.pi/2
    x, y, z = np.sin(thc)*np.cos(psi), np.sin(thc)*np.sin(psi), np.cos(thc)
    X, Y, Z = x, y*ci - z*si, y*si + z*ci
    ph_cf = np.unwrap(np.arctan2(Y, X)); ph_cf -= ph_cf[0]
    chk_th = np.max(np.abs(np.arccos(np.clip(Z, -1, 1)) - theta_lambda(lam, K0, J0)))
    if np.mean(np.diff(ph_cf)) < 0:          # misma orientación que la cuadratura
        X = -X; ph_cf = -ph_cf
    print(f"   fig 6.1: max|theta_rot - theta_cerrada|={chk_th:.2e}  max|phi_rot - phi_cuad|={np.max(np.abs(ph_cf - ph_num)):.2e}")
    th = theta_lambda(lam, K0, J0)
    dph = (J0 + q*Qm*np.cos(th))/np.sin(th)**2
    dph_cf = np.gradient(ph_cf, lam)
    fig, (a1, a2) = plt.subplots(2, 1, figsize=FIGSIZE, sharex=True)
    fig.subplots_adjust(left=0.1, right=0.97, bottom=0.12, top=0.9, hspace=0.12)
    for k in range(1, 4):
        a1.axvline(2*np.pi/Jc*k, color=GRIS, lw=0.6, ls=":")
        a2.axvline(2*np.pi/Jc*k, color=GRIS, lw=0.6, ls=":")
    a1.set_xlim(0, lam[-1]); a1.set_ylim(-0.3, 6*np.pi + 0.5)
    a1.set_yticks(np.arange(0, 7)*np.pi); a1.set_yticklabels(["0"] + [rf"${k}\pi$" for k in range(1, 7)])
    a1.set_ylabel(r"$\phi(\lambda)$")
    a2.set_xlim(0, lam[-1]); a2.set_ylim(dph.min() - 0.5, dph.max() + 0.5)
    a2.set_ylabel(r"$d\phi/d\lambda$"); a2.set_xlabel(r"$\lambda$")
    l1, = a1.plot([], [], color=AZUL, lw=2.4, label="forma cerrada")
    p1, = a1.plot([], [], "o", color=ROJO, ms=3.5, label="cuadratura numérica")
    l2, = a2.plot([], [], color=AZUL, lw=2.4, label=r"derivada de la forma cerrada")
    p2, = a2.plot([], [], "o", color=ROJO, ms=3.5, label=r"$(J+qQ_m\cos\theta)/\sin^2\theta$")
    a1.legend(loc="upper left"); a2.legend(loc="upper right", fontsize=10)
    a1.set_title(r"Movimiento azimutal: $\phi$ avanza $2\pi$ por período $2\pi/\mathcal{J}$", fontsize=14)
    nota_parametros(fig, r"$q=0.5,\ Q_m=0.64,\ K=4,\ J=3$")
    N = 90
    sub = slice(None, None, 20)

    def frame(i):
        k = max(int(len(lam)*suave((i + 1)/(N - 10))), 2)
        l1.set_data(lam[:k], ph_cf[:k]); p1.set_data(lam[:k][sub], ph_num[:k][sub])
        l2.set_data(lam[:k], dph_cf[:k]); p2.set_data(lam[:k][sub], dph[:k][sub])
    guarda_gif(fig, frame, N, "fig6_1_movimiento_azimutal")


# ---------------------------------------------------------------------------
def fig6_2():
    E, K = 0.8, K0
    rm, rpH, rpp = horizontes()
    rr = raices_reales(P5coef(E, K))
    r1, r2 = rr[0], rr[1]
    T = periodo_mino(E, K, r1, r2)
    lam, r = integra_radial(E, K, r1*(1 + 1e-12), 2*T, sgn=+1, npts=200001)
    dt = (E*r**2 - q*Qe*r)/B(r)
    sB = np.sign(B(r))
    cruces = np.where(np.diff(sB) != 0)[0]
    t = np.full_like(r, np.nan)
    bordes = [0] + list(cruces + 1) + [len(r)]
    for a, b in zip(bordes[:-1], bordes[1:]):
        if b - a < 3:
            continue
        seg = cumulative_trapezoid(dt[a:b], lam[a:b], initial=0)
        mid = (b - a)//2
        t[a:b] = seg - seg[mid]
    t[np.abs(B(r)) < 2e-3] = np.nan
    print(f"   fig 6.2: r1={r1:.5f} r2={r2:.4f} T_lambda={T:.4f}; cruces en lambda={np.round(lam[cruces], 3)}")
    fig, (a1, a2) = plt.subplots(2, 1, figsize=FIGSIZE, sharex=True, gridspec_kw=dict(height_ratios=[1.6, 1]))
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.12, top=0.9, hspace=0.1)
    for a in (a1, a2):
        ins = B(r) < 0
        a.fill_between(lam, 0, 1, where=ins, transform=a.get_xaxis_transform(), color=GRIS, alpha=0.12, lw=0)
        for c in cruces:
            a.axvline(lam[c], color=GRIS, ls=":", lw=0.8)
    a1.set_xlim(0, lam[-1]); a1.set_ylim(-15, 15); a1.set_ylabel(r"$t(\lambda)$")
    a2.set_ylim(0, 2.4); a2.set_ylabel(r"$r(\lambda)$"); a2.set_xlabel(r"$\lambda$")
    for h, nm in ((rm, r"$r_-$"), (rpH, r"$r_+$")):
        a2.axhline(h, color=ROJO if nm == r"$r_+$" else VERDE, lw=0.9, ls="--")
        a2.text(lam[-1]*0.995, h + 0.05, nm, ha="right", fontsize=12)
    l1, = a1.plot([], [], color=AZUL, lw=2)
    h1, = a1.plot([], [], "o", color=NARANJA, ms=7)
    l2, = a2.plot([], [], color=NEGRO, lw=1.8)
    h2, = a2.plot([], [], "o", color=NARANJA, ms=7)
    a1.set_title(r"Coordenada $t(\lambda)$ en el rebote: diverge en cada cruce de horizonte", fontsize=14)
    a1.text(0.01, 0.9, r"franjas grises: $r<r_+$ ($t$ es espacial)", transform=a1.transAxes, fontsize=11, color=GRIS)
    nota_parametros(fig, r"$E=0.8,\ K=4,\ q=0.5,\ Q_e=0.48,\ Q_m=0.64,\ \gamma=0.05$")
    N = 110
    idx = np.linspace(2, len(r) - 1, N - 10).astype(int)

    def frame(i):
        k = idx[min(i, len(idx) - 1)]
        l1.set_data(lam[:k], t[:k]); l2.set_data(lam[:k], r[:k])
        tk = t[k - 1] if np.isfinite(t[k - 1]) else np.nan
        h1.set_data([lam[k - 1]], [np.clip(tk, -15, 15)]); h2.set_data([lam[k - 1]], [r[k - 1]])
    guarda_gif(fig, frame, N, "fig6_2_coordenada_t")


if __name__ == "__main__":
    ejecutar({"fig3_1": fig3_1, "fig3_2": fig3_2, "fig4_1": fig4_1, "fig4_2": fig4_2,
              "fig5_1": fig5_1, "fig5_2": fig5_2, "fig5_3": fig5_3, "fig5_4": fig5_4,
              "fig6_1": fig6_1, "fig6_2": fig6_2})
