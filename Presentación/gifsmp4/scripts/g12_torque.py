from comun import *
from mpl_toolkits.mplot3d import Axes3D  # noqa

K, J, qv = 4.0, 3.0, 3.0           # q grande para que qQm r_hat se vea (ilustrativo)
Jc = np.hypot(K, qv*Qm)
T = 2*np.pi/Jc
lam = np.linspace(0, T, 1500)
th = theta_lambda(lam, K, J, q=qv)
ph = phi_lambda(lam, K, J, q=qv)
rh = np.stack([np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)])
thp, php = np.gradient(th, lam), np.gradient(ph, lam)
thh = np.stack([np.cos(th)*np.cos(ph), np.cos(th)*np.sin(ph), -np.sin(th)])
phh = np.stack([-np.sin(ph), np.cos(ph), 0*ph])
L = thp*phh - np.sin(th)*php*thh
Jv = L - qv*Qm*rh
Jm = Jv[:, 20:-20].mean(axis=1)
print("|L| min/max", np.linalg.norm(L, axis=0)[20:-20].min(), np.linalg.norm(L, axis=0)[20:-20].max(), "K=", K)
# rotar el marco para que J apunte a +z (más legible)
ju = Jm/np.linalg.norm(Jm); ez = np.array([0, 0, 1.0])
ax_ = np.cross(ju, ez); sa = np.linalg.norm(ax_); ca = ju @ ez; ax_ = ax_/sa
Kx = np.array([[0, -ax_[2], ax_[1]], [ax_[2], 0, -ax_[0]], [-ax_[1], ax_[0], 0]])
R = np.eye(3) + sa*Kx + (1 - ca)*Kx @ Kx
rh, L, Jm = R @ rh, R @ L, R @ Jm
print("J const:", Jm, np.abs(Jv[:, 20:-20] - Jm[:, None]).max(), "|J|=", np.linalg.norm(Jm), Jc)

fig = plt.figure(figsize=(10, 7))
ax = fig.add_axes([0.0, 0.0, 1.0, 0.86], projection="3d")
fig.suptitle(r"$\dfrac{d\vec L}{d\tau}=qQ_m\dfrac{d\hat r}{d\tau}\ \Rightarrow\ \vec{\mathcal{J}}=\vec L-qQ_m\hat r=\mathrm{cte},\qquad |\vec L|=K$",
             fontsize=19, y=0.97)
nfr = 120
idx = np.linspace(20, len(lam) - 21, nfr).astype(int)

def frame(i):
    j = idx[i]
    ax.cla()
    s = 3.2
    ax.plot(*(s*rh[:, :j]), color=GRIS, lw=1)            # huella de r_hat (escalada)
    ax.plot(*L[:, 20:j], color=AZUL, lw=1.2, alpha=0.6)   # cono que barre L
    ax.quiver(0, 0, 0, *Jm, color=NEGRO, lw=3, arrow_length_ratio=0.07)
    ax.quiver(0, 0, 0, *L[:, j], color=AZUL, lw=2.5, arrow_length_ratio=0.07)
    v = -qv*Qm*rh[:, j]
    ax.quiver(*L[:, j], *v, color=ROJO, lw=2.5, arrow_length_ratio=0.15)
    ax.quiver(0, 0, 0, *(s*rh[:, j]), color=GRIS, lw=1, arrow_length_ratio=0.05)
    ax.text(*(1.08*Jm), r"$\vec{\mathcal{J}}$", fontsize=20)
    ax.text(*(0.5*L[:, j] - np.array([0.5, 0.5, 0])), r"$\vec L$", fontsize=18, color=AZUL)
    ax.text(*(L[:, j] + 0.5*v + np.array([0.3, 0, -0.5])), r"$-qQ_m\hat r$", fontsize=15, color=ROJO)
    ax.text(*(1.05*s*rh[:, j]), r"$\hat r$", fontsize=15, color=GRIS)
    ax.plot([0], [0], [0], "o", color="k", ms=10)
    ax.set_xlim(-3.5, 3.5); ax.set_ylim(-3.5, 3.5); ax.set_zlim(-3.2, 5)
    ax.set_box_aspect((1, 1, 1.17), zoom=1.3)
    ax.view_init(elev=22, azim=-60 + 40*np.sin(2*np.pi*i/nfr))
    ax.set_axis_off()
    ax.text2D(0.02, 0.04, r"$K=4,\ J=3,\ Q_m=0.64,\ q=3$  (carga grande para que se vea el término $qQ_m\hat r$)",
              transform=ax.transAxes, fontsize=12)
    ax.text2D(0.98, 0.90, r"$\vec L$ precesa (no se conserva)" + "\n" + r"$\vec{\mathcal{J}}$ queda fijo",
              transform=ax.transAxes, ha="right", fontsize=14)

guarda_gif(fig, frame, nfr, "G12_torque_monopolo_vector_Poincare.gif", fps=18, dpi=90)
