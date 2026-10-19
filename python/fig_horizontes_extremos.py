"""
Fusión de horizontes en los casos extremos — B(r) = 1 - 2M/r + Q^2/r^2 - gamma r
Horizontes: raíces positivas de  -gamma r^3 + r^2 - 2M r + Q^2 = 0  (r^2 B = 0)
Curvas extremas (discriminante nulo de la cúbica):
   gamma_+(Q) = 2/(27Q^4)[9MQ^2 - 8M^3 + (4M^2-3Q^2)^{3/2}]   -> r_+ = r_++   (ec. 2.43)
   gamma_-(Q) = 2/(27Q^4)[9MQ^2 - 8M^3 - (4M^2-3Q^2)^{3/2}]   -> r_- = r_+    (solo Q > M)
Punto triple: Q_1 = 2*sqrt(3)M/3, gamma_1 = 1/(6M)  ->  r_- = r_+ = r_++ = 2M   (ec. 2.41-2.42)
"""
import numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy.optimize import brentq

for f in ["/home/claude/.fonts/EBGaramond-Variable.ttf","/home/claude/.fonts/EBGaramond-Italic-Variable.ttf"]:
    fm.fontManager.addfont(f)
mpl.rcParams.update({"font.family":"EB Garamond","font.size":13,"axes.titlesize":14,
                     "axes.labelsize":14,"legend.fontsize":11.5,"figure.dpi":110})

M=1.0; Q0=0.8; g0=0.05                    # parámetros por defecto
CM,CP,CPP="#1a9850","#d62728","#1f4e9c"    # r_- verde, r_+ rojo, r_++ azul (como Fig. 2.5)

def gam(Q,s): return 2/(27*Q**4)*(9*M*Q**2-8*M**3+s*np.maximum(4*M**2-3*Q**2,0)**1.5)
def horizontes(Q,g):
    r=np.roots([-g,1,-2*M,Q**2]); r=np.sort(r[np.abs(r.imag)<1e-7].real); r=r[r>0]
    return r if len(r)==3 else None

Q1=2*np.sqrt(3)*M/3; g1=1/(6*M)
Qc=brentq(lambda Q: gam(Q,-1)-g0, 1.0001*M, Q1)    # r_- = r_+ con gamma = 0.05
g2=gam(Q0,+1)                                      # r_+ = r_++ con Q = 0.8
print(f"Q_c={Qc:.5f}  gamma_2={g2:.5f}  Q_1={Q1:.5f}  gamma_1={g1:.5f}")

def barrido(xs,fun):
    out=np.full((len(xs),3),np.nan)
    for i,x in enumerate(xs):
        r=fun(x)
        if r is not None: out[i]=r
    return out

fig,ax=plt.subplots(2,2,figsize=(12.5,10))
lab=[r"$r_-$ (Cauchy)",r"$r_+$ (eventos)",r"$r_{++}$ (cosmológico)"]

# (a) horizontes vs Q, gamma fijo -> r_- y r_+ se fusionan
a=ax[0,0]; Qs=np.linspace(1e-3,Qc,1500); R=barrido(Qs,lambda Q:horizontes(Q,g0))
R[-1]=horizontes(Qc*(1-1e-9),g0) if horizontes(Qc*(1-1e-9),g0) is not None else R[-2]
for k,c in enumerate([CM,CP,CPP]): a.plot(Qs,R[:,k],c=c,lw=2,label=lab[k])
rd=0.5*(R[-1,0]+R[-1,1])
a.plot(Qc,rd,"k*",ms=15,zorder=5); a.axvline(Qc,c="k",ls=":",lw=1)
a.annotate(rf"$r_-=r_+\approx{rd:.3f}$"+"\n"+rf"$Q_c\approx{Qc:.4f}$",(Qc,rd),(0.70,6),
           arrowprops=dict(arrowstyle="->",lw=0.8),fontsize=12)
a.plot([Q0]*3,horizontes(Q0,g0),"ko",ms=5)
a.set_yscale("log"); a.set_ylim(0.01,40); a.set_xlim(0,1.08)
a.set_xlabel(r"$Q$"); a.set_ylabel(r"$r$")
a.set_title(rf"(a) Horizontes vs. $Q$ con $\gamma={g0}$ fijo"); a.legend(loc="center left",frameon=False)

# (b) horizontes vs gamma, Q fijo -> r_+ y r_++ se fusionan
b=ax[0,1]; gs=np.linspace(0.004,g2,1500); R=barrido(gs,lambda g:horizontes(Q0,g))
R[-1]=horizontes(Q0,g2*(1-1e-9)) if horizontes(Q0,g2*(1-1e-9)) is not None else R[-2]
for k,c in enumerate([CM,CP,CPP]): b.plot(gs,R[:,k],c=c,lw=2,label=lab[k])
rd=0.5*(R[-1,1]+R[-1,2])
b.plot(g2,rd,"k*",ms=15,zorder=5); b.axvline(g2,c="k",ls=":",lw=1)
b.annotate(rf"$r_+=r_{{++}}\approx{rd:.3f}$"+"\n"+rf"$\gamma_2\approx{g2:.4f}$",(g2,rd),(0.085,12),
           arrowprops=dict(arrowstyle="->",lw=0.8),fontsize=12)
b.plot([g0]*3,horizontes(Q0,g0),"ko",ms=5)
b.set_ylim(0,25); b.set_xlim(0,0.145)
b.set_xlabel(r"$\gamma$"); b.set_ylabel(r"$r$")
b.set_title(rf"(b) Horizontes vs. $\gamma$ con $Q={Q0}$ fijo"); b.legend(loc="upper right",frameon=False)

# (c) fusión triple: camino recto desde (Q0,g0) hasta el punto triple (Q1,g1)
c=ax[1,0]; t=np.linspace(0,1,1500)
R=barrido(t,lambda s:horizontes(Q0+s*(Q1-Q0),g0+s*(g1-g0)))
ok=~np.isnan(R[:,0]); print("camino dentro de la región de 3 horizontes hasta t =",t[ok].max())
for k,col in enumerate([CM,CP,CPP]): c.plot(t[ok],R[ok,k],c=col,lw=2,label=lab[k])
c.plot(1,2*M,"k*",ms=15,zorder=5); c.axhline(2*M,c="k",ls=":",lw=1)
c.annotate(r"$r_-=r_+=r_{++}=2M$"+"\n"+r"$(Q_1,\gamma_1)=(2\sqrt{3}M/3,\;1/6M)$",(1,2),(0.35,9),
           arrowprops=dict(arrowstyle="->",lw=0.8),fontsize=12)
c.set_ylim(0,20); c.set_xlim(0,1.02)
c.set_xlabel(r"$s$   [$(Q,\gamma)=(Q_0,\gamma_0)+s\,(Q_1-Q_0,\;\gamma_1-\gamma_0)$]")
c.set_ylabel(r"$r$"); c.set_title(r"(c) Fusión triple hacia el punto extremo $(Q_1,\gamma_1)$")
c.legend(loc="upper right",frameon=False)

# (d) diagrama de fases en (Q, gamma)
d=ax[1,1]
Qp=np.linspace(0.004,Q1,1200); Qm=np.linspace(M*1.0005,Q1,800)
gp=gam(Qp,+1); gm=gam(Qm,-1)
d.plot(Qp,gp,c=CPP,lw=2.2,label=r"$\gamma_+(Q)$: $r_+=r_{++}$")
d.plot(Qm,gm,c=CM,lw=2.2,label=r"$\gamma_-(Q)$: $r_-=r_+$")
Qf=np.linspace(0.004,Q1,1200); gl=np.where(Qf>M,gam(np.maximum(Qf,M*1.0005),-1),0)
d.fill_between(Qf,gl,gam(Qf,+1),color="0.85",label="tres horizontes")
d.plot(Q1,g1,"k*",ms=15,zorder=5,label=r"punto triple $(Q_1,\gamma_1)$")
d.axhline(g0,c=CP,ls="--",lw=1); d.axvline(Q0,c=CP,ls="--",lw=1)
d.plot(Q0,g0,"ko",ms=6); d.plot(Qc,g0,"o",mfc="w",mec="k",ms=7); d.plot(Q0,g2,"o",mfc="w",mec="k",ms=7)
d.plot([Q0,Q1],[g0,g1],c="k",lw=1,ls="-.")
d.text(Q0+0.01,g0-0.012,"(a)",fontsize=12); d.text(Q0-0.06,0.10,"(b)",fontsize=12); d.text(0.98,0.105,"(c)",fontsize=12)
d.set_xlim(0,1.25); d.set_ylim(0,0.2)
d.set_xlabel(r"$Q$"); d.set_ylabel(r"$\gamma$")
d.set_title(r"(d) Diagrama de fases $(Q,\gamma)$, $M=1$"); d.legend(loc="upper left",frameon=False,fontsize=10.5)

fig.suptitle(r"Fusión de horizontes en los agujeros negros extremos  ($M=1$;  $B(r)=1-2M/r+Q^2/r^2-\gamma r$)",fontsize=15)
fig.tight_layout(rect=[0,0,1,0.97])
fig.savefig("horizontes_extremos.pdf"); fig.savefig("horizontes_extremos.png",dpi=200)
