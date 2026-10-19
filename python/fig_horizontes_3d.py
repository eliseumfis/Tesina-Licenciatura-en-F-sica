"""
Superficie 3D de horizontes r_i(Q, gamma) — B(r) = 1 - 2M/r + Q^2/r^2 - gamma r,  M = 1
Las tres hojas r_-, r_+, r_++ son las raíces de -gamma r^3 + r^2 - 2M r + Q^2 = 0.
Se pegan a lo largo de las curvas extremas (discriminante nulo):
   gamma_+(Q): r_+ = r_++ (ec. 2.43)      gamma_-(Q): r_- = r_+ (solo Q > M)
y las tres convergen en el punto triple (Q_1, gamma_1) = (2 sqrt(3) M/3, 1/6M), r = 2M.
"""
import numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy.optimize import brentq

for f in ["/home/claude/.fonts/EBGaramond-Variable.ttf","/home/claude/.fonts/EBGaramond-Italic-Variable.ttf"]:
    fm.fontManager.addfont(f)
mpl.rcParams.update({"font.family":"EB Garamond","font.size":13,"axes.labelsize":15,"figure.dpi":110})

M=1.0; Q0,g0=0.8,0.05
Q1=2*np.sqrt(3)*M/3; g1=1/(6*M)
CM,CP,CPP="#1a9850","#d62728","#1f4e9c"
gmin=0.045                                   # r_++ ~ 1/gamma: se acota para que la hoja sea legible

def gam(Q,s): return 2/(27*Q**4)*(9*M*Q**2-8*M**3+s*np.maximum(4*M**2-3*Q**2,0)**1.5)
def Q_de_gam(g,s,a,b): return brentq(lambda Q: gam(Q,s)-g,a,b)

# Límites de la región de tres horizontes para cada gamma
def Qlim(g):
    Qhi=Q_de_gam(g,-1,M*(1+1e-12),Q1)                     # borde r_- = r_+
    Qlo=0.0 if g<=gam(0.02,+1) else Q_de_gam(g,+1,0.02,Q1) # borde r_+ = r_++ (para gamma > 1/8M)
    return Qlo,Qhi

ng,nu=160,160
gs=np.linspace(gmin,g1*(1-1e-6),ng); us=np.linspace(0,1,nu)
QQ=np.zeros((ng,nu)); GG=np.zeros((ng,nu)); R=np.zeros((3,ng,nu))
for i,g in enumerate(gs):
    lo,hi=Qlim(g)
    for j,u in enumerate(us):
        Q=lo+u*(hi-lo); Q=max(Q,1e-4)
        rr=np.sort(np.roots([-g,1,-2*M,Q**2]).real)       # en los bordes el par doble puede ser complejo ~1e-8
        QQ[i,j],GG[i,j]=Q,g; R[:,i,j]=rr

# Curvas extremas (líneas de pliegue) evaluadas sobre la superficie
def raiz_doble(Q,g):
    r=np.sort(np.roots([-g,1,-2*M,Q**2]).real); k=np.argmin(np.diff(r)); return 0.5*(r[k]+r[k+1])
Qp=np.linspace(0.02,Q1*(1-1e-7),250)
Qm=np.array([Q_de_gam(g,-1,M*(1+1e-12),Q1) for g in np.linspace(gmin,g1*(1-1e-6),200)])
foldP=np.array([[Q,gam(Q,+1),raiz_doble(Q,gam(Q,+1))] for Q in Qp])
foldM=np.array([[Q,gam(Q,-1),raiz_doble(Q,gam(Q,-1))] for Q in Qm])

def dibujar(ax,elev,azim,titulo,zmax=22):
    Rm=np.where(R>zmax,np.nan,R)
    kw=dict(rstride=2,cstride=2,linewidth=0,antialiased=True,shade=True)
    ax.plot_surface(QQ,GG,Rm[2],color=CPP,alpha=0.55,**kw)
    ax.plot_surface(QQ,GG,Rm[1],color=CP,alpha=0.75,**kw)
    ax.plot_surface(QQ,GG,Rm[0],color=CM,alpha=0.85,**kw)
    ax.plot(*foldP.T,c="k",lw=2.6); ax.plot(*foldM.T,c="k",lw=2.6,ls="--")
    # proyección de las líneas extremas y de la región sobre el piso
    ax.plot(foldP[:,0],foldP[:,1],0*foldP[:,2],c=CPP,lw=1.5); ax.plot(foldM[:,0],foldM[:,1],0*foldM[:,2],c=CM,lw=1.5)
    ax.scatter([Q1],[g1],[2*M],c="k",marker="*",s=260,depthshade=False,zorder=10)
    ax.scatter([Q0]*3,[g0]*3,np.sort(np.roots([-g0,1,-2*M,Q0**2]).real),c="w",edgecolors="k",s=45,depthshade=False)
    ax.plot([Q1,Q1],[g1,g1],[0,2*M],c="k",lw=0.8,ls=":")
    ax.set_xlabel(r"$Q$",labelpad=10); ax.set_ylabel(r"$\gamma$",labelpad=12); ax.set_zlabel(r"$r$",labelpad=8)
    ax.set_xlim(0,1.2); ax.set_ylim(gmin,0.17); ax.set_zlim(0,zmax)
    ax.grid(False)
    for a in (ax.xaxis,ax.yaxis,ax.zaxis): a.pane.set_alpha(0.0)
    ax.view_init(elev=elev,azim=azim); ax.set_title(titulo,y=0.98)

fig=plt.figure(figsize=(15,7.2))
a1=fig.add_subplot(1,2,1,projection="3d"); dibujar(a1,20,-60,"(a) Vista general de las tres hojas")
a2=fig.add_subplot(1,2,2,projection="3d"); dibujar(a2,14,-150,"(b) Detalle: pliegues y punto triple ($r\\leq 7$)",zmax=7)
from matplotlib.lines import Line2D
h=[Line2D([],[],c=CM,lw=8,alpha=.85,label=r"$r_-$ (Cauchy)"),Line2D([],[],c=CP,lw=8,alpha=.75,label=r"$r_+$ (eventos)"),
   Line2D([],[],c=CPP,lw=8,alpha=.55,label=r"$r_{++}$ (cosmológico)"),
   Line2D([],[],c="k",lw=2.6,label=r"$r_+=r_{++}$  [$\gamma=\gamma_+(Q)$]"),
   Line2D([],[],c="k",lw=2.6,ls="--",label=r"$r_-=r_+$  [$\gamma=\gamma_-(Q)$]"),
   Line2D([],[],c="k",marker="*",ms=16,ls="",label=r"punto triple $r_-=r_+=r_{++}=2M$"),
   Line2D([],[],c="k",marker="o",mfc="w",ms=7,ls="",label=r"$(Q,\gamma)=(0.8,\,0.05)$")]
fig.legend(handles=h,loc="lower center",ncol=4,frameon=False,fontsize=12.5)
fig.suptitle(r"Horizontes $r_i(Q,\gamma)$ y su fusión en los agujeros negros extremos  ($M=1$)",fontsize=17,y=0.985)
fig.subplots_adjust(left=0.0,right=0.98,top=0.90,bottom=0.14,wspace=0.02)
fig.savefig("horizontes_3d.pdf"); fig.savefig("horizontes_3d.png",dpi=200)
print("check triple:",np.roots([-g1,1,-2*M,Q1**2]).real)
