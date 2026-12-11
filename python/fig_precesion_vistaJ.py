"""
Vista a lo largo de J de la órbita ligada de la Fig. 4.2 (cono invariante),
para usar en la tesina como figura propia junto a la Fig. 4.2.
Misma física y parámetros que fig_precesion_cono.py (q=-6, K=10, gamma=0.001,
Qm=0.64, theta_c=69.0 deg); solo cambia el formato: un panel cuadrado, órbita
en el rojo de la Fig. 4.2, sin barra de color.
Salida: Póster/figs_nuevo/fig4_3_vista_J.{pdf,png}
"""
import os
import numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

AQUI = os.path.dirname(os.path.abspath(__file__))
for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf"):
    fm.fontManager.addfont(os.path.join(AQUI, "fonts", f))
mpl.rcParams.update({"font.family": "EB Garamond", "font.size": 14})
AZ, RO, ORB = "#1f4e9c", "#d62728", "#c4262e"

# ---- parámetros y dinámica: idénticos a fig_precesion_cono.py ----
M, Q, Qe, Qm, m = 1, 0.8, 0.48, 0.64, 1
g, q, K = 0.001, -6.0, 10.0
Jc = np.sqrt(K**2 + q**2*Qm**2); thc = np.arccos(-q*Qm/Jc)
B = lambda r: 1 - 2*M/r + Q**2/r**2 - g*r
V = lambda r: q*Qe/r + np.sqrt(B(r)*(m**2 + K**2/r**2))
r0 = minimize_scalar(V, bounds=(12, 40), method='bounded').x; E0 = V(r0)
Vt = V(minimize_scalar(lambda r: -V(r), bounds=(r0, 200), method='bounded').x)
E = E0 + 0.1*(Vt - E0)
c = np.array([m**2*g, E**2-m**2, 2*m**2*M+K**2*g-2*E*q*Qe, -(m**2*Q**2+K**2-q**2*Qe**2), 2*M*K**2, -K**2*Q**2])
rt = np.sort(np.roots(c).real); rp = max(x for x in rt if x < r0); ra = min(x for x in rt if x > r0)
dP = np.polyder(c); ev = lambda l, y: y[1]; ev.direction = 1
N = 5
sol = solve_ivp(lambda l, y: [y[1], 0.5*np.polyval(dP, y[0])], [0, 200], [rp, 0], events=ev,
                rtol=1e-12, atol=1e-13, max_step=2e-3)
tper = np.concatenate([[0], sol.t_events[0][sol.t_events[0] > 1e-3]])[:N+1]
k = sol.t <= tper[N]; lam = sol.t[k]; r = sol.y[0][k]; phi = Jc*lam
ph_p = Jc*tper
rH = np.sort(np.roots([-g, 1, -2*M, Q**2]).real)[1]
print(f"theta_c={np.degrees(thc):.2f} deg  r in [{rp:.3f},{ra:.3f}]  Dphi={Jc*tper[1]-2*np.pi:.4f} rad")

fig, b = plt.subplots(figsize=(5.2, 5.2))
b.plot(r*np.cos(phi), r*np.sin(phi), c=ORB, lw=1.3)
pp = np.linspace(0, 2*np.pi, 300)
for rc in (rp, ra):
    b.plot(rc*np.cos(pp), rc*np.sin(pp), c=AZ, lw=0.8, ls="--", alpha=0.8)
b.fill(rH*np.cos(pp), rH*np.sin(pp), color="k")
for i in range(N+1):
    b.plot([0, rp*np.cos(ph_p[i])], [0, rp*np.sin(ph_p[i])], c="k", lw=0.8, ls=":")
    b.plot(rp*np.cos(ph_p[i]), rp*np.sin(ph_p[i]), "o", c="k", ms=5)
    b.text(rp*np.cos(ph_p[i])*0.72, rp*np.sin(ph_p[i])*0.72, str(i+1), fontsize=15, ha="center", va="center",
           bbox=dict(boxstyle="circle,pad=0.12", fc="w", ec="none"))
a0, a1 = ph_p[0] % (2*np.pi), ph_p[1] % (2*np.pi)
aa = np.linspace(a0, a1 if a1 > a0 else a1+2*np.pi, 80)
b.plot(0.35*rp*np.cos(aa), 0.35*rp*np.sin(aa), c=RO, lw=1.8)
am = 0.5*(aa[0]+aa[-1])
b.text(0.48*rp*np.cos(am), 0.48*rp*np.sin(am), r"$\Delta\varphi$", color=RO, fontsize=20, ha="center", va="center")
b.set_aspect("equal"); lb = ra*1.03; b.set_xlim(-lb, lb); b.set_ylim(-lb, lb); b.axis("off")
fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
out = os.path.join(AQUI, "..", "Póster", "figs_nuevo", "fig4_3_vista_J")
fig.savefig(out + ".pdf"); fig.savefig(out + ".png", dpi=150)
print("guardado:", os.path.normpath(out) + ".{pdf,png}")
