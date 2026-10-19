import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
M,Q,g,E=1.0,0.3,0.001,1.0
RH=np.sort(np.roots([-g,1,-2*M,Q**2]).real)[1]
def coefs(q,b):
    J=b*E
    return np.array([-Q**2,2*M,q**2*Q**2/J**2-1,g-2*E*q*Q/J**2,1/b**2])  # F(u)=(du/dphi)^2, poly in u (deg 4)
def uturn(q,b):
    r=np.roots(coefs(q,b)); r=np.sort(r[(abs(r.imag)<1e-10)&(r.real>0)].real)
    r=r[r<1/RH]
    return r[0] if len(r) else None      # smallest positive root = turning point (largest r_D)
def dphi(q,b):
    c=coefs(q,b); ut=uturn(q,b)
    if ut is None: return np.nan
    # 2*int_0^ut du/sqrt(F) - pi ; substitution u=ut(1-s^2) removes the endpoint singularity
    f=lambda s: 2*ut*s/np.sqrt(max(np.polyval(c,ut*(1-s**2)),1e-300))
    val,_=quad(f,0,1,limit=400,epsabs=1e-12,epsrel=1e-12)
    return 2*val-np.pi
def bC(q):
    # capture threshold: turning point disappears (double root)
    f=lambda b: np.min(np.abs(np.diff(np.sort(np.roots(coefs(q,b)).real)))) if uturn(q,b) is not None else -1
    lo,hi=3.0,8.0
    for _ in range(80):
        mid=0.5*(lo+hi)
        if uturn(q,mid) is None: lo=mid
        else: hi=mid
    return hi
if __name__=="__main__":
    for q in [-0.2,-0.1,0,0.1,0.2]: print("q=%+.1f bC=%.3f"%(q,bC(q)))
    for q in [-0.15,0,0.15]: print("q=%+.2f  b=6.5 dphi=%.3f  b=8 %.3f b=11 %.3f b=16 %.3f"%(q,dphi(q,6.5),dphi(q,8),dphi(q,11),dphi(q,16)))
"""Figuras nuevas de deflexión ultrarrelativista (Ec. 8.8 / 8.70). M=1, Q=0.3, gamma=0.001, E=1."""
import numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy.integrate import solve_ivp
from core import coefs, dphi, bC, RH, M, Q, g
for f in ["/home/claude/.fonts/EBGaramond-Variable.ttf","/home/claude/.fonts/EBGaramond-Italic-Variable.ttf"]:
    fm.fontManager.addfont(f)
mpl.rcParams.update({"font.family":"EB Garamond","font.size":14,"axes.labelsize":16,"legend.fontsize":12.5})
qs=[-0.2,-0.1,0.0,0.1,0.2]
cmap=plt.get_cmap("RdBu_r"); col=lambda q: "k" if q==0 else cmap(0.5+q/0.5)
# ---------------- Fig 1: delta phi(b) + desplazamiento relativo
bs=np.linspace(5.02,25,700)
D={q:np.array([dphi(q,b) if b>bC(q)*1.0005 else np.nan for b in bs]) for q in qs}
fig,(a,c)=plt.subplots(2,1,figsize=(7.2,7.4),sharex=True,gridspec_kw=dict(height_ratios=[1.6,1],hspace=0.06))
for q in qs:
    a.plot(bs,D[q],c=col(q),lw=2.0 if q==0 else 1.6,label=(r"$q=%+.1f$"%q).replace("+0.0","0"))
    a.axvline(bC(q),c=col(q),lw=0.8,ls=":")
a.plot(bs,4*M/bs,c="0.45",ls="--",lw=1.5,label=r"$4M/b$ (Schwarzschild)")
a.set_yscale("log"); a.set_ylim(0.15,8); a.set_ylabel(r"$\delta\varphi$ (rad)")
a.set_yticks([0.2,0.5,1,2,5]); a.set_yticklabels(["0.2","0.5","1","2","5"])
a.legend(loc="upper right",frameon=False,ncol=2)
a.annotate(r"$b\to b_C^+$: captura",(5.25,5.5),(7.2,5.0),arrowprops=dict(arrowstyle="->",lw=0.8),fontsize=13)
for q in qs:
    if q==0: continue
    c.plot(bs,100*(D[q]/D[0]-1),c=col(q),lw=1.6)
c.axhline(0,c="k",lw=1.2)
c.set_ylabel(r"$\delta\varphi_q/\delta\varphi_0-1$ (%)"); c.set_xlabel(r"$b/M$"); c.set_xlim(5,25); c.set_ylim(-9,9)
c.text(24.6,6.0,"atracción coulombiana ($qQ<0$)",ha="right",fontsize=12.5,color=cmap(0.12))
c.text(24.6,-7.0,"repulsión coulombiana ($qQ>0$)",ha="right",fontsize=12.5,color=cmap(0.88))
fig.subplots_adjust(left=0.13,right=0.97,top=0.98,bottom=0.09)
fig.savefig("deflexion_vs_b.pdf"); fig.savefig("deflexion_vs_b.png",dpi=120); plt.close(fig)

# ---------------- Fig 2: trayectorias
def ray(q,b,r0=70.0):
    c=coefs(q,b); dc=np.polyder(c); u0=1/r0
    ev_out=lambda p,y: y[0]-u0; ev_out.terminal=True; ev_out.direction=-1
    ev_in=lambda p,y: y[0]-1/RH; ev_in.terminal=True; ev_in.direction=1
    s=solve_ivp(lambda p,y:[y[1],0.5*np.polyval(dc,y[0])],[0,4*np.pi],[u0,np.sqrt(np.polyval(c,u0))],
                events=[ev_out,ev_in],rtol=1e-11,atol=1e-13,max_step=2e-3)
    ph,u=s.t,s.y[0]; x,y=np.cos(ph)/u,np.sin(ph)/u
    d=np.array([x[5]-x[0],y[5]-y[0]]); ang=np.arctan2(d[1],d[0])
    R=np.array([[np.cos(-ang),-np.sin(-ang)],[np.sin(-ang),np.cos(-ang)]]); X,Y=R@np.vstack([x,y])
    if Y[0]<0: Y=-Y
    return X,Y
fig,ax=plt.subplots(figsize=(8.6,6.2))
b0=bC(0.0)
ax.axhspan(-b0,b0,xmin=0,xmax=0.47,color="0.92",lw=0)
ax.text(-38,-2.5,r"captura: $b<b_C$",fontsize=13,color="0.35",va="center")
for b,ls in ((6.0,"-"),(8.0,"-"),(12.0,"-")):
    for q in (-0.15,0.0,0.15):
        X,Y=ray(q,b); ax.plot(X,Y,c=col(q) if q else "k",lw=1.7 if q==0 else 1.4,ls=ls)
    ax.text(-39.5,b+0.5,r"$b=%g$"%b,fontsize=13)
X,Y=ray(0.0,4.6); ax.plot(X,Y,c="0.55",lw=1.2,ls="--")
ax.add_patch(plt.Circle((0,0),RH,color="k"))
ax.set_xlim(-40,30); ax.set_ylim(-26,16); ax.set_aspect("equal")
ax.set_xlabel(r"$x/M$"); ax.set_ylabel(r"$y/M$")
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([],[],c=col(-0.15),lw=1.6,label=r"$q=-0.15$"),Line2D([],[],c="k",lw=1.7,label=r"$q=0$"),
                   Line2D([],[],c=col(0.15),lw=1.6,label=r"$q=+0.15$"),Line2D([],[],c="0.55",ls="--",lw=1.2,label=r"capturada ($b=4.6$)")],
          loc="lower left",frameon=False)
fig.tight_layout(); fig.savefig("deflexion_trayectorias.pdf"); fig.savefig("deflexion_trayectorias.png",dpi=120); plt.close(fig)
