from comun import *

# ---------- G01: barrido en gamma (Q = 0.8) ----------
gs = np.linspace(0, 0.15, 400)
H = [horizontes(Q=Q, g=g) for g in gs]

def ramas(H, xs):
    rm, rp, rpp = [], [], []
    for x, h in zip(xs, H):
        if len(h) == 3:
            rm.append((x, h[0])); rp.append((x, h[1])); rpp.append((x, h[2]))
        elif len(h) == 2:
            rm.append((x, h[0])); rp.append((x, h[1]))
        elif len(h) == 1:
            rm.append((x, h[0]))
    return [np.array(a) if a else np.zeros((0, 2)) for a in (rm, rp, rpp)]

rm, rp, rpp = ramas(H, gs)
r = np.linspace(0.05, 30, 1500)

fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 5), gridspec_kw={"width_ratios": [1.3, 1]})
fig.subplots_adjust(left=0.07, right=0.97, bottom=0.14, top=0.83, wspace=0.28)
fig.suptitle(r"$B(r)=1-\dfrac{2M}{r}+\dfrac{Q^2}{r^2}-\gamma r$", fontsize=21, y=0.97)

seq = np.concatenate([np.linspace(0, 0.15, 70), np.full(10, 0.15), np.linspace(0.15, 0, 50)])

def frame1(i):
    g = seq[i]
    a1.cla(); a2.cla()
    a1.axhline(0, color=GRIS, lw=0.8)
    a1.plot(r, B(r, g=0), ":", color=GRIS, lw=1.4, label=r"Reissner–Nordström ($\gamma=0$)")
    a1.plot(r, B(r, g=g), color=AZUL, lw=2.4, label=rf"$\gamma={g:.3f}$")
    hs = horizontes(Q=Q, g=g)
    cols = [VERDE, ROJO, AZUL]
    noms = [r"$r_-$", r"$r_+$", r"$r_{++}$"]
    if len(hs) == 3:
        for h, c, n in zip(hs, cols, noms):
            a1.plot(h, 0, "o", color=c, ms=8, zorder=5)
            dx = {r"$r_-$": -12, r"$r_+$": 12}.get(n, 0)
            a1.annotate(n, (h, 0), xytext=(dx, 12), textcoords="offset points", ha="center", color=c, fontsize=15)
    elif len(hs) >= 1:
        a1.plot(hs[0], 0, "o", color=VERDE, ms=8)
        a1.annotate(r"$r_-$", (hs[0], 0), xytext=(0, 12), textcoords="offset points", ha="center", color=VERDE)
    a1.set_xlim(0, 30); a1.set_ylim(-1.6, 1.4)
    a1.set_xlabel(r"$r/M$"); a1.set_ylabel(r"$B(r)$")
    a1.legend(loc="lower left", frameon=False)
    a1.text(0.97, 0.95, r"$Q=0.8\,M$", transform=a1.transAxes, ha="right", va="top", fontsize=15)
    # diagrama de horizontes
    for arr, c, n in zip((rm, rp, rpp), cols, noms):
        if len(arr):
            a2.plot(arr[:, 0], arr[:, 1], color=c, lw=2, label=n)
    a2.axvline(g, color=NEGRO, lw=1, ls="--")
    for h, c in zip(hs, cols if len(hs) == 3 else [VERDE]):
        a2.plot(g, h, "o", color=c, ms=7)
    a2.plot(0.13741, 3.442, "*", color=NEGRO, ms=12)
    a2.annotate(r"$r_+=r_{++}$", (0.13741, 3.442), xytext=(-75, 25), textcoords="offset points", fontsize=13)
    a2.set_xlim(0, 0.15); a2.set_ylim(0, 30)
    a2.set_xlabel(r"$\gamma$"); a2.set_ylabel(r"horizontes  $r_i/M$")
    a2.legend(loc="upper right", frameon=False)
    txt = "tres horizontes" if len(hs) == 3 else "sin horizonte de eventos"
    a2.set_title(txt, fontsize=15, color=NEGRO if len(hs) == 3 else ROJO)

guarda_gif(fig, frame1, len(seq), "G01_horizontes_vs_gamma.gif")

# ---------- G02: barrido en Q (gamma = 0.05) ----------
Qs = np.linspace(0, 1.12, 400)
H2 = [horizontes(Q=x, g=GAMMA) for x in Qs]
rm2, rp2, rpp2 = [], [], []
for x, h in zip(Qs, H2):
    if len(h) == 3:
        rm2.append((x, h[0])); rp2.append((x, h[1])); rpp2.append((x, h[2]))
    else:
        rpp2.append((x, h[-1]))
rm2, rp2, rpp2 = map(np.array, (rm2, rp2, rpp2))

fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 5), gridspec_kw={"width_ratios": [1.3, 1]})
fig.subplots_adjust(left=0.07, right=0.97, bottom=0.14, top=0.83, wspace=0.28)
fig.suptitle(r"$r^2B(r)=-\gamma\,(r-r_-)(r-r_+)(r-r_{++})$", fontsize=21, y=0.97)
seq2 = np.concatenate([np.linspace(0.05, 1.12, 70), np.full(10, 1.12), np.linspace(1.12, 0.05, 50)])
r2 = np.linspace(0.05, 5, 1200)

def frame2(i):
    Qv = seq2[i]
    a1.cla(); a2.cla()
    a1.axhline(0, color=GRIS, lw=0.8)
    a1.plot(r2, B(r2, Q=Qv, g=GAMMA), color=AZUL, lw=2.4, label=rf"$Q={Qv:.3f}\,M$")
    hs = horizontes(Q=Qv, g=GAMMA)
    if len(hs) == 3:
        for h, c, n in zip(hs[:2], [VERDE, ROJO], [r"$r_-$", r"$r_+$"]):
            a1.plot(h, 0, "o", color=c, ms=8, zorder=5)
            a1.annotate(n, (h, 0), xytext=(-12 if n == r"$r_-$" else 12, 12), textcoords="offset points", ha="center", color=c)
    a1.set_xlim(0, 5); a1.set_ylim(-3, 1.2)
    a1.set_xlabel(r"$r/M$"); a1.set_ylabel(r"$B(r)$")
    a1.legend(loc="lower right", frameon=False)
    a1.text(0.97, 0.95, r"$\gamma=0.05$  (zona interior)", transform=a1.transAxes, ha="right", va="top", fontsize=15)
    a2.plot(rm2[:, 0], rm2[:, 1], color=VERDE, lw=2, label=r"$r_-$")
    a2.plot(rp2[:, 0], rp2[:, 1], color=ROJO, lw=2, label=r"$r_+$")
    a2.axvline(Qv, color=NEGRO, lw=1, ls="--")
    if len(hs) == 3:
        a2.plot([Qv, Qv], hs[:2], "o", color=NEGRO, ms=6)
    a2.plot(1.028, 1.088, "*", color=NEGRO, ms=12)
    a2.annotate(r"$r_-=r_+$", (1.028, 1.088), xytext=(-80, 30), textcoords="offset points", fontsize=13)
    a2.set_xlim(0, 1.12); a2.set_ylim(0, 2.2)
    a2.set_xlabel(r"$Q/M$"); a2.set_ylabel(r"$r_i/M$")
    a2.legend(loc="lower left", frameon=False)
    a2.set_title("agujero negro" if len(hs) == 3 else "sin horizonte de eventos",
                 fontsize=15, color=NEGRO if len(hs) == 3 else ROJO)

guarda_gif(fig, frame2, len(seq2), "G02_horizontes_vs_Q.gif")
