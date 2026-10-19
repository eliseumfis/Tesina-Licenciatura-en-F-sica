from comun import *
from mpl_toolkits.mplot3d import Axes3D  # noqa

K, J = 4.0, 3.0
Jc = np.hypot(K, q*Qm)
T = 2*np.pi/Jc
lam = np.linspace(0, 2*T, 2000)
th = theta_lambda(lam, K, J)
ph = phi_lambda(lam, K, J)
rx, ry, rz = np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)
# vector de Poincare: J = L - qQm r_hat, con L = th' phi_hat - sin(th) ph' theta_hat (tiempo de Mino, r^2 se cancela)
thp, php = np.gradient(th, lam), np.gradient(ph, lam)
thh = np.stack([np.cos(th)*np.cos(ph), np.cos(th)*np.sin(ph), -np.sin(th)])
phh = np.stack([-np.sin(ph), np.cos(ph), 0*ph])
L = thp*phh - np.sin(th)*php*thh
Jv = L - q*Qm*np.stack([rx, ry, rz])
Jm = Jv[:, 50:-50].mean(axis=1)
print("J vector", Jm, "|J|", np.linalg.norm(Jm), "esperado", Jc, "Jz esperado", J,
      "desv. max", np.abs(Jv[:, 50:-50] - Jm[:, None]).max())
th1, th2 = np.degrees(th.max()), np.degrees(th.min())
print("theta2, theta1 =", th2, th1)
Ju = Jm/np.linalg.norm(Jm)

fig = plt.figure(figsize=(11, 5.4))
ax = fig.add_axes([0.0, 0.02, 0.46, 0.80], projection="3d")
a2 = fig.add_axes([0.55, 0.14, 0.42, 0.66])
fig.suptitle(r"$\cos\theta(\lambda)=-\dfrac{qQ_mJ}{\mathcal{J}^{2}}+\dfrac{K\sqrt{\mathcal{J}^{2}-J^{2}}}{\mathcal{J}^{2}}\cos\left[\mathcal{J}(\lambda-\lambda_0)\right],\quad T_\theta=\dfrac{2\pi}{\mathcal{J}}$",
             fontsize=17, y=0.97)
u, v = np.mgrid[0:2*np.pi:40j, 0:np.pi:20j]
nfr = 120
idx = np.linspace(5, len(lam) - 1, nfr).astype(int)

def paralelo(ax, t, c):
    a = np.linspace(0, 2*np.pi, 100)
    ax.plot(np.sin(t)*np.cos(a), np.sin(t)*np.sin(a), np.cos(t)*np.ones_like(a), color=c, ls="--", lw=1.2)

def frame(i):
    j = idx[i]
    ax.cla(); a2.cla()
    ax.plot_wireframe(np.cos(u)*np.sin(v), np.sin(u)*np.sin(v), np.cos(v), color=GRIS, lw=0.25, alpha=0.4)
    paralelo(ax, np.radians(th1), ROJO); paralelo(ax, np.radians(th2), AZUL)
    ax.quiver(0, 0, 0, 0, 0, 1.25, color=NEGRO, lw=1, arrow_length_ratio=0.08)
    ax.text(0.08, 0, 1.2, r"$z$", fontsize=15)
    ax.quiver(0, 0, 0, *(1.45*Ju), color=VERDE, lw=2, arrow_length_ratio=0.1)
    ax.text(*(1.6*Ju), r"$\vec{\mathcal{J}}$", color=VERDE, fontsize=18)
    ax.plot(rx[:j], ry[:j], rz[:j], color=NEGRO, lw=1.8)
    ax.plot([rx[j]], [ry[j]], [rz[j]], "o", color=NARANJA, ms=8)
    ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_zlim(-1, 1)
    ax.set_box_aspect((1, 1, 1), zoom=1.15)
    ax.view_init(elev=15, azim=-50 + 40*np.sin(2*np.pi*i/nfr))
    ax.set_axis_off()
    ax.text2D(0.5, 0.0, r"$\hat r(\lambda)$ sobre la esfera unitaria", transform=ax.transAxes, ha="center", fontsize=15)
    a2.axhline(th1, color=ROJO, ls="--", lw=1.2); a2.axhline(th2, color=AZUL, ls="--", lw=1.2)
    a2.text(2*T, th1 + 2, rf"$\theta_1={th1:.2f}^\circ$", color=ROJO, ha="right", fontsize=13)
    a2.text(2*T, th2 - 6, rf"$\theta_2={th2:.2f}^\circ$", color=AZUL, ha="right", fontsize=13)
    a2.plot(lam[:j], np.degrees(th[:j]), color=NEGRO, lw=2.2)
    a2.plot(lam[j], np.degrees(th[j]), "o", color=NARANJA, ms=8)
    a2.set_xlim(0, 2*T); a2.set_ylim(40, 150)
    a2.set_xlabel(r"$\lambda$  (tiempo de Mino)"); a2.set_ylabel(r"$\theta$  (grados)")
    a2.text(0.02, 0.97, r"$K=4,\ J=3,\ q=0.5,\ Q_m=0.64$", transform=a2.transAxes, va="top", fontsize=13)

guarda_gif(fig, frame, nfr, "G05_nutacion_theta_lambda.gif", fps=18, dpi=95)
