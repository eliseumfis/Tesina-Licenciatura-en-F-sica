from comun import *

Mv, Qv, gv, E = 1.0, 0.3, 0.001, 1.0
b = 6.5
qs = [-0.15, 0.0, 0.15]
cols = [AZUL, NEGRO, ROJO]
rh = horizontes(M=Mv, Q=Qv, g=gv)[1]

def traza(qv, b, u0=1e-4):
    J = b*E
    a4, a3, a2, a1, a0 = -Qv**2, 2*Mv, qv**2*Qv**2/J**2 - 1, gv - 2*E*qv*Qv/J**2, 1/b**2
    F = lambda u: a4*u**4 + a3*u**3 + a2*u**2 + a1*u + a0
    def f(s, y):
        u = y[0]
        return [y[1], 0.5*(4*a4*u**3 + 3*a3*u**2 + 2*a2*u + a1)]
    ev = lambda s, y: y[0] - u0*0.999
    ev.terminal = True; ev.direction = -1
    cap = lambda s, y: y[0] - 1/rh
    cap.terminal = True
    sol = solve_ivp(f, (0, 20), [u0, np.sqrt(F(u0))], events=[ev, cap], rtol=1e-11, atol=1e-13,
                    max_step=0.01, method="DOP853")
    s, u = sol.t, sol.y[0]
    dphi = s[-1] - np.pi
    phi0 = np.pi - np.arcsin(b*u0)
    ph = phi0 - s
    r = 1/u
    return r*np.cos(ph), r*np.sin(ph), dphi

tr = [traza(qv, b) for qv in qs]
for qv, t in zip(qs, tr):
    print(f"q={qv:+.2f}  delta_phi={t[2]:.3f} rad")
print("4M/b =", 4/b)

from scipy.integrate import quad
def dphi_cuad(qv, b):
    J = b*E
    a = [-Qv**2, 2*Mv, qv**2*Qv**2/J**2 - 1, gv - 2*E*qv*Qv/J**2, 1/b**2]
    c = [1, b**2*(gv - 2*E*qv*Qv/J**2), -b**2*(1 - qv**2*Qv**2/J**2), 2*Mv*b**2, -Qv**2*b**2]
    rr_ = np.roots(c); rr_ = rr_[np.abs(rr_.imag) < 1e-9].real
    if len(rr_) < 4: return np.nan
    uD = 1/rr_.max(); F = lambda u: np.polyval(a, u)
    I = quad(lambda t: 2*t*uD/np.sqrt(max(F(uD*(1 - t*t)), 1e-300)), 0, 1, limit=200)[0]
    return 2*I - np.pi
bs = np.linspace(5.6, 25, 120)
curvas = [[dphi_cuad(qv, x) for x in bs] for qv in qs]

fig = plt.figure(figsize=(12, 5.8))
ax = fig.add_axes([0.01, 0.04, 0.55, 0.74])
a2 = fig.add_axes([0.64, 0.14, 0.34, 0.62])
fig.suptitle(r"$\left(\dfrac{du}{d\varphi}\right)^{2}=-Q^2u^4+2Mu^3+\left(\dfrac{q^2Q^2}{J^2}-1\right)u^2+\left(\gamma-\dfrac{2EqQ}{J^2}\right)u+\dfrac{1}{b^2}$",
             fontsize=17, y=0.97)
L = 28
nfr = 140
masks = []
for X, Y, _ in tr:
    keep = (np.abs(X) < 1.5*L) & (np.abs(Y) < 1.5*L)
    masks.append(np.where(keep)[0])

def frame(i):
    ax.cla(); a2.cla()
    ax.axhline(b, color=GRIS, lw=0.8, ls=":")
    ax.text(-L + 0.5, b + 0.9, r"recta sin deflexión ($y=b$)", color=GRIS, fontsize=11)
    a_ = np.linspace(0, 2*np.pi, 100)
    ax.fill(rh*np.cos(a_), rh*np.sin(a_), color="k")
    for (X, Y, d), qv, c, mk in zip(tr, qs, cols, masks):
        n = max(2, int((i + 1)/nfr*len(mk)))
        idx = mk[:n]
        ax.plot(X[idx], Y[idx], color=c, lw=2, label=rf"$q={qv:+.2f}$:  $\delta\varphi={d:.3f}$ rad")
        ax.plot(X[idx[-1]], Y[idx[-1]], "o", color=c, ms=6)
    ax.set_xlim(-L, 0.75*L); ax.set_ylim(-0.75*L, 0.55*L); ax.set_aspect("equal"); ax.set_axis_off()
    ax.legend(loc="lower left", frameon=False, fontsize=13)
    ax.text(-L, 0.53*L, r"$Q=0.3,\ \gamma=0.001,\ E=1,\ b=6.5\,M$", fontsize=12, va="top")
    for cv, qv, c in zip(curvas, qs, cols):
        a2.plot(bs, cv, color=c, lw=1.8)
        a2.plot(b, dphi_cuad(qv, b), "o", color=c, ms=6)
    a2.plot(bs, 4/bs, "--", color=GRIS, lw=1.4, label=r"$4M/b$")
    a2.set_xlim(5.5, 25); a2.set_ylim(0, 2.6)
    a2.set_xlabel(r"parámetro de impacto $b/M$"); a2.set_ylabel(r"$\delta\varphi$  (rad)")
    a2.legend(loc="upper right", frameon=False)
    a2.text(0.97, 0.60, "atracción ($qQ<0$): más deflexión\nrepulsión ($qQ>0$): menos", transform=a2.transAxes,
            ha="right", fontsize=12)

guarda_gif(fig, frame, nfr, "G10_deflexion_ultrarrelativista.gif", fps=18, dpi=95)
