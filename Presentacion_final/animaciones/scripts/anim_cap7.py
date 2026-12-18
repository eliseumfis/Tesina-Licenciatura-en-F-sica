"""Animaciones del capítulo 7 (movimiento radial): figuras 7.1 a 7.11.

Las trayectorias radiales se construyen invirtiendo lambda(r) = int dr/sqrt(P5(r)) tramo a tramo
(cambio r = r_t +- s^2 en cada punto de retorno), igual que la solución cerrada del capítulo:
así las órbitas casi críticas no dependen de integrar a través de un equilibrio inestable.
"""
from base import *
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.interpolate import interp1d

K0, J0 = 4.0, 3.0
RM, RP, RPP = horizontes()


def barrera(K=K0, **p):
    dV = lambda r: (Vpm(r + 1e-6, K, **p)[0] - Vpm(r - 1e-6, K, **p)[0])/2e-6
    rU = brentq(dV, 2.2, 4.5)
    return rU, Vpm(rU, K, **p)[0]


RU, EU = barrera()


# ---------------------------------------------------------------------------
# tramos r(lambda) por cuadratura
# ---------------------------------------------------------------------------
def tramo(E, K, rt, r_end, n=3000, **p):
    """lambda(r) desde el punto de retorno rt (lambda = 0) hasta r_end (monótono)."""
    c = np.array(P5coef(E, K, **p))
    d = 1.0 if r_end > rt else -1.0
    S = np.sqrt(abs(r_end - rt))
    # forma factorizada: P5(rt + d s^2) = d s^2 c0 prod_{j != t}(rt + d s^2 - r_j)  (sin cancelaciones)
    raices = np.roots(c)
    jt = np.argmin(np.abs(raices - rt))
    otras = np.delete(raices, jt)

    def f(s, y):
        x = rt + d*s*s
        resto = (d*c[0]*np.prod(x - otras)).real
        return [2/np.sqrt(max(resto, 1e-300))]
    ss = np.concatenate([np.linspace(0, S*0.02, 300)[:-1], np.linspace(S*0.02, S, n)])
    sol = solve_ivp(f, (0, S), [0.0], t_eval=ss, rtol=1e-10, atol=1e-13, method="DOP853", max_step=S/200)
    return rt + d*ss**2, sol.y[0]


def semi(E, K, ra, rb, **p):
    """Medio período entre dos puntos de retorno ra -> rb: (r, lambda) con lambda de 0 a T/2."""
    mid = 0.5*(ra + rb)
    r1, l1 = tramo(E, K, ra, mid, **p)
    r2, l2 = tramo(E, K, rb, mid, **p)
    Th = l1[-1] + l2[-1]
    r = np.concatenate([r1, r2[::-1][1:]])
    lam = np.concatenate([l1, Th - l2[::-1][1:]])
    return r, lam


def uniforme(r, lam, n):
    f = interp1d(lam, r)
    L = np.linspace(lam[0], lam[-1], n)
    return L, f(L)


def periodica(E, K, ra, rb, nsemi, n=4000, **p):
    r, lam = semi(E, K, ra, rb, **p)
    Th = lam[-1]
    R, Lm = [r], [lam]
    for k in range(1, nsemi):
        R.append(r[::-1][1:] if k % 2 else r[1:])
        Lm.append(k*Th + (Th - lam[::-1][1:] if k % 2 else lam[1:]))
    return uniforme(np.concatenate(R), np.concatenate(Lm), n)


def ida_vuelta(E, K, rt, r_far, n=3000, **p):
    """Llega desde r_far, rebota en rt y vuelve a r_far."""
    r, lam = tramo(E, K, rt, r_far, **p)
    R = np.concatenate([r[::-1], r[1:]])
    L = np.concatenate([-lam[::-1], lam[1:]]) + lam[-1]
    return uniforme(R, L, n)


def xy(lam, r, J=J0, K=K0):
    ph = phi_lambda(lam, K, J)
    return r*np.cos(ph), r*np.sin(ph), ph


def horiz_circ(ax, lista=("m", "p", "pp"), lw=1):
    t = np.linspace(0, 2*np.pi, 300)
    for h, c in zip((RM, RP, RPP), (VERDE, ROJO, AZUL)):
        ax.plot(h*np.cos(t), h*np.sin(t), ":", color=c, lw=lw)


# ---------------------------------------------------------------------------
def fig7_1():
    r = np.linspace(0, 20, 1500)
    P3 = lambda E: GAMMA*r**3 + (E**2 - 1)*r**2 + (2*M - 2*E*q*Qe)*r + q**2*Qe**2 - Q**2
    E2 = 1.24458
    fig, ax = nueva_figura()
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.13, top=0.9)
    rU0, EU0 = 5.416879, 0.662166
    for E, c, ls in ((0.3, AZUL, "-"), (0.6, ROJO, "-"), (EU0, NEGRO, "--"), (E2, VERDE, "-")):
        ax.plot(r, P3(E), color=c, ls=ls, lw=1, alpha=0.35)
    ax.plot([rU0], [0], "o", color=NEGRO, ms=6)
    ax.axhline(0, color=GRIS, lw=0.8)
    for h in (RM, RP, RPP):
        ax.axvline(h, color=GRIS, lw=0.7, ls=":")
    ln, = ax.plot([], [], color=MORADO, lw=2.4)
    pts, = ax.plot([], [], "o", color=MORADO, ms=8)
    fill = [None]
    ax.set_xlim(0, 20); ax.set_ylim(-8, 8)
    ax.set_xlabel(r"$r/M$"); ax.set_ylabel(r"$P_3(r)$")
    ax.set_title(r"Caída radial pura ($K=0$): raíces de $P_3(r)$; región permitida $P_3\geq0$", fontsize=14)
    txt = ax.text(0.03, 0.9, "", transform=ax.transAxes, fontsize=15)
    ax.text(0.03, 0.08, r"tenues: $E=0.3,\ 0.6,\ E_U\approx0.662,\ E_2\approx1.244$", transform=ax.transAxes,
            fontsize=11, color=GRIS)
    nota_parametros(fig, r"$M=1,\ Q=0.8,\ \gamma=0.05,\ m=1,\ q=0.5$")
    N = 110

    def frame(i):
        E = 0.25 + 1.1*(0.5 - 0.5*np.cos(2*np.pi*i/N))
        y = P3(E)
        ln.set_data(r, y)
        rr = [x for x in raices_reales([GAMMA, E**2 - 1, 2*M - 2*E*q*Qe, q**2*Qe**2 - Q**2]) if 0 < x < 20]
        pts.set_data(rr, np.zeros(len(rr)))
        if fill[0] is not None:
            fill[0].remove()
        fill[0] = ax.fill_between(r, 0, y, where=y >= 0, color=MORADO, alpha=0.12)
        txt.set_text(rf"$E={E:.3f}$")
    guarda_gif(fig, frame, N, "fig7_1_polinomio_cubico")


# ---------------------------------------------------------------------------
def fig7_2():
    r = np.linspace(RP + 1e-4, RPP - 1e-4, 2000)
    V = Vpm(r, 0.0)[0]
    rU0, EU0 = 5.416879, 0.662166
    fig, ax = nueva_figura()
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.13, top=0.9)
    ax.plot(r, V, color=NEGRO, lw=2.2, label=r"$V_+(r)$, $K=0$")
    for h in (RP, RPP):
        ax.axvline(h, color=GRIS, lw=1)
    ax.axvline(rU0, color=ROJO, lw=1, ls="--"); ax.axhline(EU0, color=ROJO, lw=0.8, ls="--")
    ax.text(rU0 + 0.2, 0.08, r"$r_U\approx5.417$", color=ROJO); ax.text(16.5, EU0 + 0.015, r"$V_+(r_U)\approx0.662$", color=ROJO, ha="right")
    ax.text(RP + 0.15, 0.05, r"$r_+$", color=GRIS); ax.text(RPP - 0.15, 0.05, r"$r_{++}$", color=GRIS, ha="right")
    lE = ax.axhline(0.6, color=AZUL, lw=1.6)
    pts, = ax.plot([], [], "o", color=AZUL, ms=8)
    ball, = ax.plot([], [], "o", color=NARANJA, ms=12, mec=NEGRO, zorder=8)
    ax.set_xlim(0, 19); ax.set_ylim(0, 0.9)
    ax.set_xlabel(r"$r/M$"); ax.set_ylabel(r"$V_+(r)$")
    ax.set_title(r"Equilibrio radial inestable: gravedad vs. Coulomb + quintaesencia", fontsize=14)
    txt = ax.text(0.03, 0.9, "", transform=ax.transAxes, fontsize=15)
    nota_parametros(fig, r"$M=1,\ Q_e=0.48,\ Q_m=0.64,\ \gamma=0.05,\ m=1,\ q=0.5$")
    # fase 1: partícula en reposo en r_U, perturbada; fase 2: barrido de energía
    N1, N2 = 40, 70

    def frame(i):
        if i < N1:
            E = EU0
            lE.set_ydata([E, E])
            x = rU0 + (0.0 if i < 12 else 0.004*np.exp(0.16*(i - 12)))
            x = min(x, 16)
            ball.set_data([x], [Vpm(x, 0.0)[0]])
            pts.set_data([], [])
            txt.set_text(r"en reposo en $r_U$ (perturbada)")
        else:
            ball.set_data([], [])
            E = 0.35 + 0.42*(0.5 - 0.5*np.cos(2*np.pi*(i - N1)/N2))
            lE.set_ydata([E, E])
            raiz = [x for x in raices_reales([GAMMA, E**2 - 1, 2*M - 2*E*q*Qe, q**2*Qe**2 - Q**2]) if RP < x < RPP]
            pts.set_data(raiz, [E]*len(raiz))
            txt.set_text(rf"$E={E:.3f}$" + ("  (bajo la barrera)" if E < EU0 else "  (sobre la barrera)"))
    guarda_gif(fig, frame, N1 + N2, "fig7_2_potencial_radial_puro")


# ---------------------------------------------------------------------------
def fig7_3():
    r = np.linspace(RP + 1e-5, RPP - 1e-5, 2000)
    qs = np.linspace(-14, 1, 300)
    RR, QQ = np.meshgrid(r, qs)
    Vmap = QQ*Qe/RR + np.sqrt(np.clip(B(RR), 0, None))
    qlim = -np.max(r*np.sqrt(B(r)))/Qe
    print(f"   fig 7.3: |q|Qe = max(r sqrt B)  ->  q = {qlim:.2f}")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=FIGSIZE)
    fig.subplots_adjust(left=0.08, right=0.97, bottom=0.13, top=0.88, wspace=0.28)
    a1.axhline(0, color=GRIS, lw=0.8)
    for qq, c in ((0, NEGRO), (-1, AZUL), (-2, VERDE), (-4, ROJO)):
        a1.plot(r, Vpm(r, 0, q=qq)[0], color=c, lw=0.9, alpha=0.35)
    ln, = a1.plot([], [], color=MORADO, lw=2.4)
    fill = [None]
    a1.set_xlim(0, 19); a1.set_ylim(-1.5, 1.2)
    a1.set_xlabel(r"$r/M$"); a1.set_ylabel(r"$V_+(r)$, $K=0$")
    a1.set_title("(a) estados de energía negativa", fontsize=13)
    txt = a1.text(0.04, 0.9, "", transform=a1.transAxes, fontsize=15)
    a2.contourf(RR, QQ, Vmap, levels=[-50, 0], colors=[ROJO], alpha=0.18)
    a2.contour(RR, QQ, Vmap, levels=[0], colors=[NEGRO], linewidths=1.6)
    VK4 = QQ*Qe/RR + np.sqrt(np.clip(B(RR)*(1 + 16/RR**2), 0, None))
    a2.contour(RR, QQ, VK4, levels=[0], colors=[NEGRO], linewidths=1.2, linestyles="--")
    a2.axhline(qlim, color=NEGRO, ls=":", lw=1)
    a2.text(9.5, qlim - 0.9, rf"$q\simeq{qlim:.1f}$", fontsize=12, ha="center")
    hq = a2.axhline(0, color=MORADO, lw=2)
    a2.set_xlim(RP, RPP); a2.set_ylim(-14, 1)
    a2.set_xlabel(r"$r/M$"); a2.set_ylabel(r"$q$")
    a2.set_title(r"(b) ergoesfera generalizada ($V_+<0$)", fontsize=13)
    nota_parametros(fig, r"$M=1,\ Q=0.8\ (Q_e=0.48),\ \gamma=0.05,\ m=1$;  — $K=0$,  - - $K=4$")
    N = 100

    def frame(i):
        qq = -13.5*(0.5 - 0.5*np.cos(2*np.pi*i/N))
        V = Vpm(r, 0, q=qq)[0]
        ln.set_data(r, V)
        if fill[0] is not None:
            fill[0].remove()
        fill[0] = a1.fill_between(r, V, 0, where=V < 0, color=ROJO, alpha=0.25)
        hq.set_ydata([qq, qq])
        txt.set_text(rf"$q={qq:.2f}$")
    guarda_gif(fig, frame, N, "fig7_3_ergoesfera")


# ---------------------------------------------------------------------------
def fig7_4():
    r = np.linspace(0.05, 25, 2000)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=FIGSIZE)
    fig.subplots_adjust(left=0.08, right=0.97, bottom=0.13, top=0.88, wspace=0.28)
    a1.axhline(0, color=GRIS, lw=0.8); a2.axhline(0, color=GRIS, lw=0.8)
    a1.axhline(2, color=NEGRO, ls="--", lw=1.2, label="Schwarzschild")
    a2.axhline(-1, color=NEGRO, ls="--", lw=1.2, label="Schwarzschild")
    for h in (RP, RPP):
        a2.axvline(h, color=GRIS, ls=":", lw=1)
    l1, = a1.plot([], [], color=ROJO, lw=2.4)
    p1, = a1.plot([], [], "o", color=ROJO, ms=8)
    l2, = a2.plot([], [], color=AZUL, lw=2.4)
    p2, = a2.plot([], [], "o", color=AZUL, ms=8)
    a1.set_xlim(0, 4); a1.set_ylim(-4, 3); a1.set_xlabel(r"$r/M$"); a1.set_ylabel(r"$r^3A_r=2M-3Q^2/r$")
    a2.set_xlim(0, 25); a2.set_ylim(-1.5, 3); a2.set_xlabel(r"$r/M$")
    a2.set_ylabel(r"$r^3A_\perp=-M+Q^2/r+\gamma r^2/2$")
    a1.set_title("(a) radial: no depende de γ", fontsize=13); a2.set_title(r"(b) transversal ($Q=0.8$)", fontsize=13)
    a1.legend(loc="lower right"); a2.legend(loc="upper left")
    t1 = a1.text(0.05, 0.9, "", transform=a1.transAxes, fontsize=14)
    t2 = a2.text(0.05, 0.78, "", transform=a2.transAxes, fontsize=14)
    a2.text(0.97, 0.05, "compresión (<0) / estiramiento (>0)", transform=a2.transAxes, ha="right", fontsize=11, color=GRIS)
    nota_parametros(fig, r"$M=1$; partícula neutra en caída radial")
    N = 100

    def frame(i):
        s = 0.5 - 0.5*np.cos(2*np.pi*i/N)
        Qv = 1.0*s
        l1.set_data(r, 2 - 3*Qv**2/r)
        p1.set_data([1.5*Qv**2], [0]) if Qv > 0.05 else p1.set_data([], [])
        t1.set_text(rf"$Q={Qv:.2f}$")
        g = 0.1*s
        l2.set_data(r, -1 + 0.64/r + g*r**2/2)
        rr = [x for x in (raices_reales([g, 0, -2, 2*0.64]) if g > 0 else [0.64]) if 0 < x < 25]
        p2.set_data(rr, np.zeros(len(rr)))
        t2.set_text(rf"$\gamma={g:.3f}$")
    guarda_gif(fig, frame, N, "fig7_4_fuerzas_marea")


# ---------------------------------------------------------------------------
def fig7_5():
    import cap7_bini as CB
    fig, axs = plt.subplots(1, 4, figsize=FIGSIZE)
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.08, top=0.8, wspace=0.04)
    tit = ["(a) total, no extremo", "(b) total, extremo", "(c) solo la partícula", "(d) Meissner (extremo)"]
    conf = [((1.0, 0.48, 0.64), True), ((1.0, 0.60, 0.80), True), ((1.0, 0.48, 0.64), False), ((1.0, 0.60, 0.80), False)]
    txt = fig.text(0.5, 0.92, "", ha="center", fontsize=16)
    nota_parametros(fig, r"$q=0.1\,Q_e,\ \gamma=0$; no extremo $r_+=1.6M$, extremo $Q=M$", y=0.01)
    N = 60

    def frame(i):
        b = 2.1 + 3.9*(0.5 + 0.5*np.cos(2*np.pi*i/N))
        for ax, (pars, total), t in zip(axs, conf, tit):
            ax.cla()
            Mx, Qe_, Qm_ = pars
            R, TH, Psi, rp = CB.psi_malla(Mx, Qe_, Qm_, b, 0.1*Qe_, total, nr=260, nth=900, rmax=10.0)
            X, Z = R*np.sin(TH), R*np.cos(TH)
            flujo = 2*(Qe_ + 0.1*Qe_) if total else 2*0.1*Qe_
            nl = 26 if total else 22
            niv = flujo/nl*(np.arange(nl) + 0.5)
            for sg in (1, -1):
                ax.contour(sg*X, Z, Psi, levels=np.sort(niv), colors="k", linewidths=0.6)
            ax.add_patch(plt.Circle((0, 0), rp, color="k", zorder=5))
            ax.plot([0], [b], "o", color=ROJO, ms=5, zorder=6)
            ax.set_xlim(-6, 6); ax.set_ylim(-6, 6); ax.set_aspect("equal")
            ax.set_xticks([]); ax.set_yticks([])
            ax.set_title(t, fontsize=12)
        txt.set_text(rf"Carga de prueba en reposo sobre el eje, $b={b:.2f}\,M$")
    guarda_gif(fig, frame, N, "fig7_5_lineas_campo_meissner", fps=12)


# ---------------------------------------------------------------------------
def fig7_6():
    """Partículas reales sobre la recta E = 0.85: rebote interior y dispersión exterior."""
    E = 0.85
    rr = raices_reales(P5coef(E, K0))
    rf, r1, r2 = rr[0], rr[1], rr[2]
    Li, Ri = periodica(E, K0, rf, r1, 4, n=3000)
    Lo, Ro = ida_vuelta(E, K0, r2, 9.5, n=3000)
    r = np.linspace(0.3, 10, 2000)
    V = Vpm(r, K0)[0]
    fig, ax = nueva_figura()
    fig.subplots_adjust(left=0.09, right=0.97, bottom=0.13, top=0.9)
    ax.plot(r, V, color=NEGRO, lw=2.2, label=r"$V_+(r)$, $K=4$")
    ax.axhline(E, color=AZUL, lw=1.5)
    ax.plot([RU], [EU], "o", color=ROJO, ms=9, zorder=6)
    ax.text(RU, EU + 0.06, rf"$r_U\approx{RU:.4f},\ E_U\approx{EU:.4f}$", color=ROJO, ha="center", fontsize=13)
    for x, nm in ((r1, r"$r_1$"), (r2, r"$r_2$")):
        ax.plot([x], [E], "o", color=AZUL, ms=7); ax.text(x, E - 0.12, nm + rf"$\approx{x:.2f}$", ha="center", color=AZUL, fontsize=12)
    for h, nm in ((RM, r"$r_-$"), (RP, r"$r_+$")):
        ax.axvline(h, color=GRIS, ls=":", lw=1); ax.text(h + 0.05, -0.85, nm, color=GRIS, fontsize=12)
    bi, = ax.plot([], [], "o", color=NARANJA, ms=13, mec=NEGRO, zorder=8)
    bo, = ax.plot([], [], "o", color=VERDE, ms=13, mec=NEGRO, zorder=8)
    ax.set_xlim(0, 10); ax.set_ylim(-1.0, 1.9)
    ax.set_xlabel(r"$r/M$"); ax.set_ylabel(r"$V_+(r)$")
    ax.set_title(r"Potencial generalizado: dos regiones separadas por la barrera ($E=0.85$)", fontsize=14)
    ax.text(0.98, 0.9, "naranja: órbita ligada interior (cruza $r_+$ y $r_-$)\nverde: dispersión exterior",
            transform=ax.transAxes, ha="right", va="top", fontsize=12)
    nota_parametros(fig, r"$M=1,\ Q=0.8,\ \gamma=0.05,\ m=1,\ q=0.5$")
    N = 120

    def frame(i):
        s = i/(N - 1)
        x1 = Ri[int(s*(len(Ri) - 1))]
        x2 = Ro[int(s*(len(Ro) - 1))]
        bi.set_data([x1], [E]); bo.set_data([x2], [E])
    guarda_gif(fig, frame, N, "fig7_6_potencial_generalizado")


# ---------------------------------------------------------------------------
def _cuatro_regimenes(nsemi_a=4):
    E = 0.8
    rr = raices_reales(P5coef(E, K0))
    La, Ra = periodica(E, K0, rr[0], rr[1], nsemi_a, n=4000)
    Lb, Rb = ida_vuelta(E, K0, rr[2], RPP - 0.02, n=3000)
    Ec = EU*(1 - 1e-9)
    rc = raices_reales(P5coef(Ec, K0))
    rin = max(x for x in rc if x < RU)
    rfondo = min(x for x in rc if x > 0.3)
    Lc, Rc = periodica(Ec, K0, rin, rfondo, 3, n=6000)
    Ed = 0.96
    # E = 0.96: sin puntos de retorno entre r+ y r++  ->  cuadratura directa
    c = P5coef(Ed, K0)
    rs = np.linspace(RP + 1e-3, RPP - 0.02, 4000)
    ld = cumulative_trapezoid(1/np.sqrt(np.polyval(c, rs)), rs, initial=0)
    Ld, Rd = uniforme(rs, ld, 3000)
    return [(La, Ra, "(a) rebote, $E=0.8$"), (Lb, Rb, "(b) dispersión, $E=0.8$"),
            (Lc, Rc, r"(c) casi crítica, $E=E_U(1-10^{-9})$"), (Ld, Rd, r"(d) $E=0.96>E_U$")]


def fig7_7():
    regs = _cuatro_regimenes(4)
    fig, axs = plt.subplots(2, 2, figsize=FIGSIZE)
    fig.subplots_adjust(left=0.08, right=0.98, bottom=0.1, top=0.92, hspace=0.45, wspace=0.2)
    arts = []
    for ax, (L, R, t) in zip(axs.flat, regs):
        for h, c in ((RM, VERDE), (RP, ROJO), (RPP, AZUL), (RU, NEGRO)):
            if h < R.max()*1.1:
                ax.axhline(h, color=c, ls=":" if h != RU else "--", lw=0.9)
        ax.set_xlim(L[0], L[-1]); ax.set_ylim(0, R.max()*1.08)
        ax.set_title(t, fontsize=12); ax.set_xlabel(r"$\lambda$", labelpad=-2); ax.set_ylabel(r"$r$")
        arts.append((ax.plot([], [], color=MORADO, lw=1.8)[0], ax.plot([], [], "o", color=NARANJA, ms=6)[0]))
    nota_parametros(fig, r"$K=4,\ q=0.5,\ Q=0.8,\ \gamma=0.05$;  líneas: $r_-$ (verde), $r_+$ (rojo), $r_{++}$ (azul), $r_U$ (- -)")
    N = 110

    def frame(i):
        s = suave((i + 1)/(N - 10))
        for (ln, hd), (L, R, _) in zip(arts, regs):
            k = max(int(s*len(L)), 2)
            ln.set_data(L[:k], R[:k]); hd.set_data([L[k - 1]], [R[k - 1]])
    guarda_gif(fig, frame, N, "fig7_7_r_lambda_cuatro_regimenes")


def fig7_8():
    regs = _cuatro_regimenes(16)
    fig, axs = plt.subplots(1, 4, figsize=FIGSIZE)
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.08, top=0.85, wspace=0.05)
    arts, datos = [], []
    lims = [2.6, 19, 3.6, 19]
    for ax, (L, R, t), lim in zip(axs, regs, lims):
        X, Y, _ = xy(L, R)
        datos.append((X, Y))
        horiz_circ(ax)
        tt = np.linspace(0, 2*np.pi, 200)
        if lim < 5:
            ax.plot(RU*np.cos(tt), RU*np.sin(tt), "--", color=NEGRO, lw=0.8)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_title(t.split(",")[0], fontsize=12)
        arts.append((ax.plot([], [], color=MORADO, lw=1.1)[0], ax.plot([], [], "o", color=NARANJA, ms=5)[0]))
    fig.text(0.5, 0.93, r"Proyección $(x,y)=(r\cos\phi,\ r\sin\phi)$ con $\phi(\lambda)$ cerrada ($J=3$)", ha="center", fontsize=15)
    nota_parametros(fig, r"$K=4,\ q=0.5,\ Q=0.8,\ \gamma=0.05$;  círculos: $r_-,\ r_+,\ r_{++}$", y=0.01)
    N = 120

    def frame(i):
        s = suave((i + 1)/(N - 10))
        for (ln, hd), (X, Y) in zip(arts, datos):
            k = max(int(s*len(X)), 2)
            ln.set_data(X[:k], Y[:k]); hd.set_data([X[k - 1]], [Y[k - 1]])
    guarda_gif(fig, frame, N, "fig7_8_proyecciones_xy")


# ---------------------------------------------------------------------------
def fig7_9():
    Es = [0.70, 0.78, 0.83, 0.86]
    eps = [1e-4, 1e-6, 1e-8, 1e-10]
    cols = [AZUL, VERDE, NARANJA, ROJO]
    fams = {"OFK": [], "OSK": [], "COFK": [], "COSK": []}
    for E in Es:
        rr = raices_reales(P5coef(E, K0))
        r1 = max(x for x in rr if x < RU); r2 = min(x for x in rr if x > RU)
        fams["OFK"].append(ida_vuelta(E, K0, r2, 16.0, n=2500))
        r_, l_ = tramo(E, K0, r1, RP + 1e-3)
        fams["OSK"].append(uniforme(r_, l_, 2500))
    for e in eps:
        Ec = EU*(1 - e)
        rr = raices_reales(P5coef(Ec, K0))
        r1 = max(x for x in rr if x < RU); r2 = min(x for x in rr if x > RU)
        fams["COFK"].append(ida_vuelta(Ec, K0, r2, 16.0, n=4000))
        r_, l_ = tramo(Ec, K0, r1, RP + 1e-3)
        fams["COSK"].append(uniforme(r_, l_, 4000))
    fig, axs = plt.subplots(1, 4, figsize=FIGSIZE)
    fig.subplots_adjust(left=0.01, right=0.99, bottom=0.08, top=0.82, wspace=0.05)
    arts = []
    lims = {"OFK": 17, "OSK": 3.6, "COFK": 17, "COSK": 3.6}
    for ax, (nom, lst) in zip(axs, fams.items()):
        horiz_circ(ax)
        tt = np.linspace(0, 2*np.pi, 200)
        ax.plot(RU*np.cos(tt), RU*np.sin(tt), "--", color=GRIS, lw=0.8)
        a_ = []
        for (L, R), c in zip(lst, cols):
            X, Y, _ = xy(L, R)
            a_.append((ax.plot([], [], color=c, lw=1.2)[0], X, Y))
        arts.append(a_)
        lim = lims[nom]
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([]); ax.set_title(nom, fontsize=15)
    fig.text(0.25, 0.9, r"$E=0.70,\ 0.78,\ 0.83,\ 0.86<E_U$", ha="center", fontsize=13)
    fig.text(0.75, 0.9, r"$E=E_U(1-\varepsilon),\ \varepsilon=10^{-4},10^{-6},10^{-8},10^{-10}$", ha="center", fontsize=13)
    nota_parametros(fig, r"$K=4,\ J=3,\ q=0.5,\ Q=0.8,\ \gamma=0.05$;  $E_U\approx0.9207,\ r_U\approx3.0012$ (- -)", y=0.01)
    N = 120

    def frame(i):
        s = suave((i + 1)/(N - 10))
        for a_ in arts:
            for ln, X, Y in a_:
                k = max(int(s*len(X)), 2)
                ln.set_data(X[:k], Y[:k])
    guarda_gif(fig, frame, N, "fig7_9_OFK_OSK_COFK_COSK")


# ---------------------------------------------------------------------------
def fig7_10():
    casos = []
    # (a) órbita planetaria del cap. 8
    pa = dict(q=-5.0, Qe=0.18, Q=0.3, g=0.001)
    Ea, Ka, Qma = 0.93690, 6.0, 0.24
    rr = raices_reales(P5coef(Ea, Ka, **pa))
    L, R = periodica(Ea, Ka, rr[-3], rr[-2], 10, n=5000, **pa)
    Jc = np.hypot(Ka, -5*Qma); thc = np.arccos(5*Qma/Jc)
    casos.append((L, R, Jc, thc, f"(a) planetaria: $q=-5,\\ K=6$; $r\\in[{rr[-3]:.3f},{rr[-2]:.3f}]$", 27, None))
    print(f"   fig 7.10a: rp={rr[-3]:.3f} ra={rr[-2]:.3f} delta={90 - np.degrees(thc):.2f} grados")
    # (b) rebote de la fig. 7.7(a)
    rr = raices_reales(P5coef(0.8, K0))
    L, R = periodica(0.8, K0, rr[0], rr[1], 8, n=5000)
    Jc = np.hypot(K0, q*Qm); thc = np.arccos(-q*Qm/Jc)
    casos.append((L, R, Jc, thc, r"(b) segunda especie: $q=0.5,\ K=4,\ E=0.8$", 2.4, (RM, RP)))
    fig = plt.figure(figsize=FIGSIZE)
    pos = [[0.0, 0.05, 0.3, 0.8], [0.29, 0.2, 0.19, 0.55], [0.5, 0.05, 0.3, 0.8], [0.79, 0.2, 0.19, 0.55]]
    arts = []
    for k, (L, R, Jc, thc, tit, lim, esf) in enumerate(casos):
        x, y, z = cono_xyz(R, Jc*L, thc)
        a3 = fig.add_axes(pos[2*k], projection="3d"); a3.computed_zorder = False
        a2 = fig.add_axes(pos[2*k + 1])
        rl = np.linspace(-lim, lim, 3)
        a2.plot(np.abs(rl)*np.sin(thc)*np.sign(rl), np.abs(rl)*np.cos(thc), ":", color=NEGRO, lw=1)
        if esf:
            tt = np.linspace(0, 2*np.pi, 100)
            u, v = np.mgrid[0:2*np.pi:24j, 0:np.pi:12j]
            for h, c in zip(esf, (VERDE, ROJO)):
                a3.plot_wireframe(h*np.cos(u)*np.sin(v), h*np.sin(u)*np.sin(v), h*np.cos(v), color=c, lw=0.3, alpha=0.6, zorder=1)
                a2.plot(h*np.cos(tt), h*np.sin(tt), color=c, lw=0.8)
        else:
            a3.scatter([0], [0], [0], color="k", s=40)
            a2.plot([0], [0], "ko", ms=4)
        a3.plot([0, 0], [0, 0], [-lim*0.2, lim*0.8], color=NEGRO, lw=1.2)
        a3.set_xlim(-lim, lim); a3.set_ylim(-lim, lim); a3.set_zlim(-lim*0.6, lim*0.6)
        a3.set_box_aspect((1, 1, 0.6)); a3.set_axis_off()
        a2.set_xlim(-lim, lim); a2.set_ylim(-lim, lim); a2.set_aspect("equal")
        a2.set_xlabel(r"$x$"); a2.set_ylabel(r"$z$", labelpad=-4); a2.tick_params(labelsize=9)
        fig.text(pos[2*k][0] + 0.02, 0.92, tit, fontsize=12)
        arts.append((a3, a3.plot([], [], [], color=MORADO, lw=1)[0], a2.plot([], [], color=MORADO, lw=0.8)[0], x, y, z))
    fig.text(0.5, 0.01, r"marco $\hat z\parallel\vec{\mathcal{J}}$; cono de Poincaré punteado", ha="center", fontsize=12, color=GRIS)
    N = 110

    def frame(i):
        s = suave((i + 1)/(N - 10))
        for a3, l3, l2, x, y, z in arts:
            k = max(int(s*len(x)), 2)
            l3.set_data_3d(x[:k], y[:k], z[:k]); l2.set_data(x[:k], z[:k])
            a3.view_init(elev=14, azim=-60 + 80*i/N)
    guarda_gif(fig, frame, N, "fig7_10_orbitas_ligadas_marco_J")


# ---------------------------------------------------------------------------
def fig7_11():
    Ec = EU*(1 - 1e-9)
    rr = raices_reales(P5coef(Ec, K0))
    r1 = max(x for x in rr if x < RU); r2 = min(x for x in rr if x > RU)
    Lc, Rc = ida_vuelta(Ec, K0, r2, 15.0, n=6000)
    r_, l_ = tramo(Ec, K0, r1, RP - 0.3)
    Ld, Rd = uniforme(r_, l_, 6000)
    Xc, Yc, phc = xy(Lc, Rc); Xd, Yd, phd = xy(Ld, Rd)
    # vueltas alrededor de r_U: tramo con |r - r_U| < 0.1 r_U
    vc = np.ptp(phc)/(2*np.pi)
    vd = np.ptp(phd[Rd >= RP])/(2*np.pi)
    print(f"   fig 7.11: E_U={EU:.6f} r_U={RU:.6f}; vueltas: COFK {vc:.1f} (pie: 4.4), COSK hasta r_+ {vd:.1f} (pie: 2.2)")
    fig, axs = plt.subplots(1, 2, figsize=FIGSIZE)
    fig.subplots_adjust(left=0.03, right=0.97, bottom=0.08, top=0.86, wspace=0.1)
    arts = []
    tt = np.linspace(0, 2*np.pi, 300)
    for ax, (X, Y), t, lim in zip(axs, ((Xc, Yc), (Xd, Yd)), (r"(c) COFK: llega desde $r=15$ y vuelve",
                                                          r"(d) COSK: parte junto a $r_U$ y cruza $r_+$"), (15.5, 4.2)):
        horiz_circ(ax)
        ax.plot(RU*np.cos(tt), RU*np.sin(tt), "--", color=NEGRO, lw=1.2)
        ax.add_patch(plt.Circle((0, 0), RP, color=GRIS, alpha=0.15))
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([]); ax.set_title(t, fontsize=13)
        arts.append((ax.plot([], [], color=MORADO, lw=1.6)[0], ax.plot([], [], "o", color=NARANJA, ms=7)[0], X, Y))
    fig.text(0.5, 0.93, rf"Órbitas críticas: $E=E_U(1-10^{{-9}})$, $E_U={EU:.6f}$, $r_U={RU:.6f}$", ha="center", fontsize=15)
    nota_parametros(fig, r"$K=4,\ J=3,\ q=0.5,\ Q=0.8,\ \gamma=0.05$", y=0.01)
    N = 120

    def frame(i):
        s = (i + 1)/(N - 10)
        for ln, hd, X, Y in arts:
            k = max(int(min(s, 1)*len(X)), 2)
            ln.set_data(X[:k], Y[:k]); hd.set_data([X[k - 1]], [Y[k - 1]])
    guarda_gif(fig, frame, N, "fig7_11_orbitas_criticas")


if __name__ == "__main__":
    print(f"r_U = {RU:.6f}, E_U = {EU:.6f}")
    ejecutar({"fig7_1": fig7_1, "fig7_2": fig7_2, "fig7_3": fig7_3, "fig7_4": fig7_4, "fig7_5": fig7_5,
              "fig7_6": fig7_6, "fig7_7": fig7_7, "fig7_8": fig7_8, "fig7_9": fig7_9,
              "fig7_10": fig7_10, "fig7_11": fig7_11})
