"""
Precesión del periastro de una órbita ligada sobre el cono invariante (caso diónico, Qm != 0).
Marco alineado con J: theta = theta_c,  dphi/dlambda = Jcal,  (dr/dlambda)^2 = P5(r)  (Ec. 7.6-7.7).
Generalización epicíclica (verificada numéricamente, converge como O(dE)):
   Delta phi = 2 pi ( Jcal / sqrt(-P5''(r0)/2) - 1 )    [con Qm=0, Jcal=J=K recupera la Ec. 8.7]

Uso:  python fig_precesion_cono.py            -> precesion_cono.{pdf,png}  (con Delta phi num/epic, para el Cap. 8)
      python fig_precesion_cono.py --cap4     -> fig4_2_cono_precesion.{pdf,png} en Póster/figs_nuevo,
                                                 sin la línea de Delta phi (P5 aún no aparece en el Cap. 4)
"""
import os, sys
import numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from mpl_toolkits.mplot3d.art3d import Line3DCollection
from matplotlib.collections import LineCollection
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
CAP4 = "--cap4" in sys.argv
AQUI = os.path.dirname(os.path.abspath(__file__))
for f in ("EBGaramond-Regular.ttf", "EBGaramond-Italic.ttf"):
    fm.fontManager.addfont(os.path.join(AQUI, "fonts", f))
mpl.rcParams.update({"font.family":"EB Garamond","font.size":14,"axes.labelsize":16,"axes.titlesize":15})
AZ,RO="#1f4e9c","#d62728"
M,Q,Qe,Qm,m=1,0.8,0.48,0.64,1
g,q,K=0.001,-6.0,10.0
Jc=np.sqrt(K**2+q**2*Qm**2); thc=np.arccos(-q*Qm/Jc)
B=lambda r:1-2*M/r+Q**2/r**2-g*r
V=lambda r:q*Qe/r+np.sqrt(B(r)*(m**2+K**2/r**2))
r0=minimize_scalar(V,bounds=(12,40),method='bounded').x; E0=V(r0)
Vt=V(minimize_scalar(lambda r:-V(r),bounds=(r0,200),method='bounded').x)
E=E0+0.1*(Vt-E0)
c=np.array([m**2*g,E**2-m**2,2*m**2*M+K**2*g-2*E*q*Qe,-(m**2*Q**2+K**2-q**2*Qe**2),2*M*K**2,-K**2*Q**2])
c0=c.copy(); c0[1]=E0**2-m**2; c0[2]=2*m**2*M+K**2*g-2*E0*q*Qe
dphi_epi=2*np.pi*(Jc/np.sqrt(-0.5*np.polyval(np.polyder(c0,2),r0))-1)
rt=np.sort(np.roots(c).real); rp=max(x for x in rt if x<r0); ra=min(x for x in rt if x>r0)
dP=np.polyder(c); ev=lambda l,y:y[1]; ev.direction=1
N=5
sol=solve_ivp(lambda l,y:[y[1],0.5*np.polyval(dP,y[0])],[0,200],[rp,0],events=ev,rtol=1e-12,atol=1e-13,max_step=2e-3)
tper=np.concatenate([[0],sol.t_events[0][sol.t_events[0]>1e-3]])[:N+1]
Lr=tper[1]; dphi_num=Jc*Lr-2*np.pi
k=sol.t<=tper[N]; lam=sol.t[k]; r=sol.y[0][k]; phi=Jc*lam
print(f"theta_c={np.degrees(thc):.2f}  r in [{rp:.3f},{ra:.3f}]  Dphi num={dphi_num:.4f} rad  epi={dphi_epi:.4f} rad")
X=r*np.sin(thc)*np.cos(phi); Y=r*np.sin(thc)*np.sin(phi); Z=r*np.cos(thc)
ph_p=Jc*tper; Xp=rp*np.sin(thc)*np.cos(ph_p); Yp=rp*np.sin(thc)*np.sin(ph_p); Zp=rp*np.cos(thc)*np.ones_like(ph_p)
cmap=plt.get_cmap("plasma"); cols=cmap(0.05+0.85*lam/lam[-1])
hz=np.sort(np.roots([-g,1,-2*M,Q**2]).real); rH=hz[1]

fig=plt.figure(figsize=(13.5,6.4))
ax=fig.add_subplot(1,2,1,projection="3d")
Rm=ra*1.12; RR,PP=np.meshgrid(np.linspace(0,Rm,30),np.linspace(0,2*np.pi,120))
ax.plot_surface(RR*np.sin(thc)*np.cos(PP),RR*np.sin(thc)*np.sin(PP),RR*np.cos(thc),color=AZ,alpha=0.09,linewidth=0,shade=False)
for p0 in np.linspace(0,2*np.pi,16,endpoint=False):
    ax.plot([0,Rm*np.sin(thc)*np.cos(p0)],[0,Rm*np.sin(thc)*np.sin(p0)],[0,Rm*np.cos(thc)],c=AZ,lw=0.35,alpha=0.35)
for rc in (rp,ra):
    pp=np.linspace(0,2*np.pi,200); ax.plot(rc*np.sin(thc)*np.cos(pp),rc*np.sin(thc)*np.sin(pp),rc*np.cos(thc)+0*pp,c=AZ,lw=0.8,ls="--",alpha=0.7)
seg=np.stack([np.column_stack([X,Y,Z])[:-1],np.column_stack([X,Y,Z])[1:]],axis=1)
ax.add_collection3d(Line3DCollection(seg,colors=cols[:-1],linewidths=1.6))
for i in range(N+1):
    ax.plot([0,Xp[i]],[0,Yp[i]],[0,Zp[i]],c="k",lw=0.8,ls=":")
ax.scatter(Xp,Yp,Zp,c="k",s=28,depthshade=False,zorder=10)
u,v=np.mgrid[0:2*np.pi:40j,0:np.pi:20j]
ax.plot_surface(rH*np.cos(u)*np.sin(v),rH*np.sin(u)*np.sin(v),rH*np.cos(v),color="k",alpha=0.9,linewidth=0)
L=ra*1.05; ax.quiver(0,0,0,0,0,L,color="k",lw=2,arrow_length_ratio=0.07); ax.text(0,0,L*1.04,r"$\vec{\mathcal{J}}$",fontsize=19)
lim=ra*1.05; ax.set_xlim(-lim,lim); ax.set_ylim(-lim,lim); ax.set_zlim(-2,L)
ax.set_box_aspect((1,1,(L+2)/(2*lim)),zoom=1.3); ax.set_axis_off(); ax.view_init(elev=14,azim=-60)
fig.text(0.24,0.03,r"(a) órbita sobre el cono ($\theta_c=%.1f^\circ$)"%np.degrees(thc),ha="center",fontsize=15)

b=fig.add_subplot(1,2,2)
xs,ys=r*np.cos(phi),r*np.sin(phi)   # coordenadas sobre el plano perpendicular a J (en unidades de r sin theta_c -> usamos r)
pts=np.column_stack([xs,ys]); b.add_collection(LineCollection(np.stack([pts[:-1],pts[1:]],axis=1),colors=cols[:-1],linewidths=1.5))
for rc,ls in ((rp,"--"),(ra,"--"),(rH,"-")):
    pp=np.linspace(0,2*np.pi,300); b.plot(rc*np.cos(pp),rc*np.sin(pp),c=("k" if rc==rH else AZ),lw=(1.2 if rc==rH else 0.8),ls=ls,alpha=0.8)
b.fill(rH*np.cos(pp),rH*np.sin(pp),color="k")
for i in range(N+1):
    b.plot([0,rp*np.cos(ph_p[i])],[0,rp*np.sin(ph_p[i])],c="k",lw=0.8,ls=":")
    b.plot(rp*np.cos(ph_p[i]),rp*np.sin(ph_p[i]),"o",c="k",ms=5)
    b.text(rp*np.cos(ph_p[i])*0.72,rp*np.sin(ph_p[i])*0.72,str(i+1),fontsize=13,ha="center",va="center",
           bbox=dict(boxstyle="circle,pad=0.12",fc="w",ec="none"))
a0,a1=ph_p[0]%(2*np.pi),ph_p[1]%(2*np.pi); aa=np.linspace(a0,a1 if a1>a0 else a1+2*np.pi,80)
b.plot(0.35*rp*np.cos(aa),0.35*rp*np.sin(aa),c=RO,lw=1.8)
am=0.5*(aa[0]+aa[-1]); b.text(0.47*rp*np.cos(am),0.47*rp*np.sin(am),r"$\Delta\varphi$",color=RO,fontsize=17,ha="center",va="center")
if not CAP4:
    b.text(0,-ra*1.16,r"$\Delta\varphi_{\rm num}=%.3f$ rad,   $\Delta\varphi_{\rm epic}=%.3f$ rad"%(dphi_num,dphi_epi),ha="center",fontsize=14)
b.set_aspect("equal"); lb=ra*1.15; b.set_xlim(-lb,lb); b.set_ylim(-lb*1.12,lb); b.axis("off")
fig.text(0.70,0.03,r"(b) vista a lo largo de $\vec{\mathcal{J}}$: periastros sucesivos",ha="center",fontsize=15)
sm=mpl.cm.ScalarMappable(cmap=mpl.colors.ListedColormap(cmap(np.linspace(0.05,0.9,256))),norm=mpl.colors.Normalize(0,lam[-1]))
cb=fig.colorbar(sm,ax=b,fraction=0.035,pad=0.01,shrink=0.8); cb.set_label(r"$\lambda$ (tiempo de Mino)")
fig.subplots_adjust(left=0,right=0.93,top=0.98,bottom=0.08,wspace=0.0)
if CAP4:
    out = os.path.join(AQUI, "..", "Póster", "figs_nuevo", "fig4_2_cono_precesion")
else:
    out = "precesion_cono"
fig.savefig(out + ".pdf"); fig.savefig(out + ".png", dpi=120)
print("guardado:", os.path.normpath(out) + ".{pdf,png}")
