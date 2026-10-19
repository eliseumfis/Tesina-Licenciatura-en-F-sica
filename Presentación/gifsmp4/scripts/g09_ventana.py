from comun import *

Qv, Jv, qv = 0.3, 3.6, 0.0
rr = np.linspace(2.2, 80, 6000)
seq = np.concatenate([np.linspace(0, 0.0016, 90), np.full(10, 0.0016), np.linspace(0.0016, 0, 50)])

def extremos(g):
    V = Vpm(rr, Jv, q=qv, Qe=Qv, Q=Qv, g=g)[0]
    d = np.gradient(V, rr)
    out = []
    for i in range(len(rr) - 1):
        if np.isfinite(d[i]) and np.isfinite(d[i+1]) and d[i]*d[i+1] < 0:
            out.append((rr[i], V[i], "max" if d[i] > 0 else "min"))
    return V, out

fig, ax = plt.subplots(figsize=(10, 5.6))
fig.subplots_adjust(left=0.09, right=0.97, bottom=0.13, top=0.80)
fig.suptitle(r"$\mathcal{R}(r_0)=\mathcal{R}'(r_0)=0,\qquad \mathrm{estable\ si}\ \ \mathcal{R}''(r_0)<0$", fontsize=20, y=0.96)

def frame(i):
    g = seq[i]
    ax.cla()
    V0 = Vpm(rr, Jv, q=qv, Qe=Qv, Q=Qv, g=0)[0]
    ax.plot(rr, V0, ":", color=GRIS, lw=1.4, label=r"$\gamma=0$ (sin quintaesencia)")
    V, ex = extremos(g)
    ax.plot(rr, V, color=NEGRO, lw=2.3, label=rf"$\gamma={g:.5f}$")
    maxs = [e for e in ex if e[2] == "max"]
    mins = [e for e in ex if e[2] == "min"]
    if len(maxs) >= 2:
        ax.axvspan(maxs[0][0], maxs[1][0], color=AZUL, alpha=0.08, lw=0)
        ax.text((maxs[0][0] + maxs[1][0])/2, 0.9215, "ventana de estabilidad", ha="center", color=AZUL, fontsize=14)
    elif maxs:
        ax.axvspan(maxs[0][0], 80, color=AZUL, alpha=0.08, lw=0)
        msg = (r"$\gamma=0$: estable para todo $r_0$ exterior" if g == 0
               else r"el segundo radio inestable está más allá de $r=80M$")
        ax.text(45, 0.9215, msg, ha="center", color=AZUL, fontsize=14)
    for x, v, t in ex:
        c = ROJO if t == "max" else VERDE
        ax.plot(x, v, "o", color=c, ms=8, zorder=5)
        ax.annotate(f"{x:.1f}", (x, v), xytext=(0, 9), textcoords="offset points", ha="center", color=c, fontsize=12)
    ax.set_xlim(2.2, 80); ax.set_ylim(0.92, 1.0)
    ax.set_xlabel(r"$r/M$"); ax.set_ylabel(r"$V_+(r)$")
    ax.legend(loc="upper right", frameon=False)
    ax.text(0.99, 0.62, r"$Q=0.3,\ J=3.6,\ q=0$" + "\n" + r"rojo: inestable · verde: estable",
            transform=ax.transAxes, ha="right", fontsize=12)

guarda_gif(fig, frame, len(seq), "G09_ventana_estabilidad_quintaesencia.gif", fps=18, dpi=95)
