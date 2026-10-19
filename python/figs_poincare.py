"""
Figuras nuevas para la sección 'Vector de Poincaré' del póster.
  A) theta_c universal vs eps = qQm/K  (Ec. 4.23; equivalente exacto theta_c = pi/2 + arctan(eps))
  B) mapa theta_c(q, K) con Qm = 0.64
  C) órbita ligada completa en 3D sobre el cono invariante (marco alineado con J)
  D) movimiento angular: traza de r_hat en la esfera + theta(lambda) cerrado vs numérico
"""
import numpy as np, matplotlib as mpl, matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from scipy.integrate import solve_ivp
for f in ["/home/claude/.fonts/EBGaramond-Variable.ttf","/home/claude/.fonts/EBGaramond-Italic-Variable.ttf"]:
    fm.fontManager.addfont(f)
mpl.rcParams.update({"font.family":"EB Garamond","font.size":14,"axes.labelsize":16,
                     "axes.titlesize":15,"legend.fontsize":12.5})
AZ,RO,VE,NA="#1f4e9c","#d62728","#1a9850","#d9892b"
M,Q,Qe,Qm,m=1.0,0.8,0.48,0.64,1.0
deg=np.degrees

# ------------------------------------------------------------------ A
eps=np.linspace(-6,6,2001); th=90+deg(np.arctan(eps))
fig,ax=plt.subplots(figsize=(7.2,5.0))
ax.axvspan(-0.3,0.3,color=AZ,alpha=0.10,lw=0); ax.axvspan(3,6.3,color=NA,alpha=0.12,lw=0); ax.axvspan(-6.3,-3,color=NA,alpha=0.12,lw=0)
ax.plot(eps,th,c="k",lw=2.4,label=r"exacta: $\theta_c=\pi/2+\arctan\varepsilon$")
e1=np.linspace(-0.95,0.95,300); ax.plot(e1,90+deg(e1-e1**3/3),c=AZ,ls="--",lw=1.8,label=r"$|\varepsilon|\ll1$: $\theta_c\approx\pi/2+\varepsilon-\varepsilon^3/3$  (Ec. 4.26)")
for s in (1,-1):
    e2=s*np.linspace(1.7,6,300); ax.plot(e2,deg(np.arccos(-np.sign(e2)*(1-1/(2*e2**2)))),c=NA,ls="--",lw=1.8,
        label=(r"$|\varepsilon|\gg1$: $\cos\theta_c\approx-\mathrm{sgn}(\varepsilon)\,(1-\frac{1}{2\varepsilon^2})$  (Ec. 4.27)" if s==1 else None))
ax.axhline(90,c="0.5",lw=0.8,ls=":")
e0=0.5*Qm/4; ax.plot(e0,90+deg(np.arctan(e0)),"o",c=RO,ms=8,zorder=5)
ax.annotate(r"$q=0.5,\ K=4$: $\theta_c=94.57^\circ$",(e0,94.6),(0.9,62),arrowprops=dict(arrowstyle="->",lw=0.8),fontsize=13)
ax.text(0,4,"casi\necuatorial",ha="center",va="bottom",fontsize=12.5,color=AZ)
ax.text(4.6,100,"casi axial",ha="center",va="center",fontsize=12.5,color=NA); ax.text(-4.6,100,"casi axial",ha="center",va="center",fontsize=12.5,color=NA)
ax.set_xlim(-6.2,6.2); ax.set_ylim(0,180); ax.set_yticks(range(0,181,30))
ax.set_xlabel(r"$\varepsilon=qQ_m/K$"); ax.set_ylabel(r"$\theta_c$ (grados)")
ax.legend(loc="upper left",frameon=False,fontsize=11.5)
fig.tight_layout(); fig.savefig("figA_thetac_universal.pdf"); fig.savefig("figA_thetac_universal.png",dpi=130); plt.close(fig)

# ------------------------------------------------------------------ B
qs=np.linspace(-3,3,601); Ks=np.linspace(0.05,8,600); QQ,KK=np.meshgrid(qs,Ks)
TH=90+deg(np.arctan(QQ*Qm/KK))
fig,ax=plt.subplots(figsize=(7.2,5.2))
pc=ax.pcolormesh(QQ,KK,TH,cmap="RdBu_r",vmin=0,vmax=180,shading="auto",rasterized=False)
cs=ax.contour(QQ,KK,TH,levels=[30,45,60,75,90,105,120,135,150],colors="k",linewidths=0.9)
pos=[]
for lv in cs.levels:
    t=np.tan(np.radians(lv-90)); qq=t*6.6/Qm
    pos.append((qq,6.6) if abs(qq)<=2.7 else (np.sign(qq)*2.7, 2.7*Qm/abs(t)))
ax.clabel(cs,fmt=lambda v:f"{v:.0f}°",fontsize=11.5,inline_spacing=4,manual=pos)
ax.plot(0.5,4,"o",mfc="w",mec="k",ms=9,zorder=5); ax.annotate(r"$(0.5,\,4)$: $94.57^\circ$",(0.5,4),(1.0,5.6),arrowprops=dict(arrowstyle="->",lw=0.8),fontsize=12.5,
            bbox=dict(boxstyle="round,pad=0.2",fc="w",ec="none",alpha=0.85))
cb=fig.colorbar(pc,ax=ax,pad=0.02); cb.set_label(r"$\theta_c$ (grados)"); cb.set_ticks(range(0,181,30))
ax.set_xlabel(r"$q$"); ax.set_ylabel(r"$K$")
ax.set_title(r"$\theta_c(q,K)$ con $Q_m=0.64$",pad=6)
fig.tight_layout(); fig.savefig("figB_thetac_mapa.pdf"); fig.savefig("figB_thetac_mapa.png",dpi=130); plt.close(fig)

# ------------------------------------------------------------------ C
g,q,K=0.005,-6.5,7.75
Jc=np.sqrt(K**2+q**2*Qm**2); thc=np.arccos(-q*Qm/Jc)
hz=np.sort(np.roots([-g,1,-2*M,Q**2]).real); rp=hz[1]
rr=np.linspace(rp*1.001,40,200000); Bq=1-2*M/rr+Q**2/rr**2-g*rr
V=q*Qe/rr+np.sqrt(Bq*(m**2+K**2/rr**2)); d=np.diff(V)
imin=np.where((d[:-1]<0)&(d[1:]>0))[0][0]+1; imx=np.where((d[:-1]>0)&(d[1:]<0))[0]+1
E=V[imin]+0.3*(min(V[imx])-V[imin])
c=np.array([m**2*g,E**2-m**2,2*m**2*M+K**2*g-2*E*q*Qe,-(m**2*Q**2+K**2-q**2*Qe**2),2*M*K**2,-K**2*Q**2])
roots=np.sort(np.roots(c).real); r1,r2=[x for x in roots if 5<x<20][:2]
dP=np.polyder(c)
sol=solve_ivp(lambda l,y:[y[1],0.5*np.polyval(dP,y[0])],[0,3.2],[r1,0],rtol=1e-11,atol=1e-12,dense_output=True,max_step=1e-3)
lam=sol.t; r=sol.y[0]; phi=Jc*lam
print("C: Jcal=%.4f theta_c=%.2f deg E=%.5f r in [%.3f, %.3f] -> num [%.3f, %.3f]  max|r'^2-P5|=%.1e"%(
      Jc,deg(thc),E,r1,r2,r.min(),r.max(),np.max(np.abs(sol.y[1]**2-np.polyval(c,r)))))
X=r*np.sin(thc)*np.cos(phi); Y=r*np.sin(thc)*np.sin(phi); Z=r*np.cos(thc)
fig=plt.figure(figsize=(7.4,7.0)); ax=fig.add_subplot(111,projection="3d")
Rc=np.linspace(0,r2*1.12,40); P=np.linspace(0,2*np.pi,120); RR,PP=np.meshgrid(Rc,P)
ax.plot_surface(RR*np.sin(thc)*np.cos(PP),RR*np.sin(thc)*np.sin(PP),RR*np.cos(thc),color=AZ,alpha=0.10,linewidth=0,shade=False)
for rc in (r1,r2):
    ax.plot(rc*np.sin(thc)*np.cos(P),rc*np.sin(thc)*np.sin(P),rc*np.cos(thc)*np.ones_like(P),c=AZ,lw=0.9,ls="--",alpha=0.8)
for p0 in np.linspace(0,2*np.pi,12,endpoint=False):
    ax.plot([0,r2*1.12*np.sin(thc)*np.cos(p0)],[0,r2*1.12*np.sin(thc)*np.sin(p0)],[0,r2*1.12*np.cos(thc)],c=AZ,lw=0.4,alpha=0.35)
ax.plot(X,Y,Z,c=RO,lw=1.1)
u,v=np.mgrid[0:2*np.pi:40j,0:np.pi:20j]
ax.plot_surface(rp*np.cos(u)*np.sin(v),rp*np.sin(u)*np.sin(v),rp*np.cos(v),color="k",alpha=0.9,linewidth=0)
L=r2*1.0
ax.quiver(0,0,0,0,0,L,color="k",lw=2,arrow_length_ratio=0.08); ax.text(0,0,L*1.04,r"$\vec{\mathcal{J}}$",fontsize=19)
# ángulo theta_c
tt=np.linspace(0,thc,40); ra=3.2
ax.plot(ra*np.sin(tt),0*tt,ra*np.cos(tt),c="k",lw=1.2); ax.text(ra*np.sin(thc/2)*1.25,0,ra*np.cos(thc/2)*1.25,r"$\theta_c$",fontsize=17)
lim=r2*1.0
ax.set_xlim(-lim,lim); ax.set_ylim(-lim,lim); ax.set_zlim(-2,L); ax.set_box_aspect((1,1,(L+2)/(2*lim)),zoom=1.35)
ax.set_axis_off(); ax.view_init(elev=11,azim=-60)
fig.subplots_adjust(0,0,1,1)
fig.savefig("figC_orbita_cono_3d.pdf",bbox_inches="tight",pad_inches=0.02); fig.savefig("figC_orbita_cono_3d.png",dpi=130,bbox_inches="tight",pad_inches=0.02); plt.close(fig)

# ------------------------------------------------------------------ D
q,K,J=0.5,4.0,3.0; Jc=np.sqrt(K**2+q**2*Qm**2)
xi0=-q*Qm*J/Jc**2; A=K*np.sqrt(Jc**2-J**2)/Jc**2
th1,th2=np.arccos(xi0-A),np.arccos(xi0+A)   # th1 > th2
lamD=np.linspace(0,2*2*np.pi/Jc,3000)
thD=np.arccos(xi0+A*np.cos(Jc*lamD))          # Ec. 5.16 (lambda0=0 -> arranca en th2)
Th=lambda t: K**2-(J+q*Qm*np.cos(t))**2/np.sin(t)**2
dTh=lambda t,h=1e-7:(Th(t+h)-Th(t-h))/(2*h)
def rhs(l,y): return [y[1],0.5*dTh(y[0]),(J+q*Qm*np.cos(y[0]))/np.sin(y[0])**2]
sD=solve_ivp(rhs,[0,lamD[-1]],[th2+1e-9,0,0],t_eval=lamD,rtol=1e-11,atol=1e-12)
thN,phN=sD.y[0],sD.y[2]
print("D: theta1=%.2f theta2=%.2f deg, max|theta_num-theta_cerrada|=%.1e rad, Delta phi por periodo=%.4f (2pi=%.4f)"%(
      deg(th1),deg(th2),np.max(np.abs(thN-thD)),np.interp(2*np.pi/Jc,lamD,phN),2*np.pi))
nhat=np.stack([np.sin(thN)*np.cos(phN),np.sin(thN)*np.sin(phN),np.cos(thN)])
# J_vec direction: r_hat . J = -qQm -> fit axis numerically
Jdir=np.linalg.lstsq(nhat.T,-q*Qm*np.ones(nhat.shape[1]),rcond=None)[0]; print("   |J| ajustado=%.5f (J cal=%.5f), Jz=%.5f (J=%.1f)"%(np.linalg.norm(Jdir),Jc,Jdir[2],J))
fig=plt.figure(figsize=(12.6,5.8))
a3=fig.add_subplot(1,2,1,projection="3d")
u,v=np.mgrid[0:2*np.pi:60j,0:np.pi:30j]
a3.plot_surface(np.cos(u)*np.sin(v),np.sin(u)*np.sin(v),np.cos(v),color="0.85",alpha=0.18,linewidth=0,shade=False)
for tb in np.radians(np.arange(30,151,30)):
    pp=np.linspace(0,2*np.pi,150); a3.plot(np.sin(tb)*np.cos(pp),np.sin(tb)*np.sin(pp),np.cos(tb)*np.ones_like(pp),c="0.75",lw=0.5)
tb=np.linspace(th2,th1,20)
for t_,col in ((th1,RO),(th2,AZ)):
    pp=np.linspace(0,2*np.pi,200); a3.plot(np.sin(t_)*np.cos(pp),np.sin(t_)*np.sin(pp),np.cos(t_)*np.ones_like(pp),c=col,ls="--",lw=1.4)
a3.plot(*nhat,c="k",lw=2.0)
jh=Jdir/np.linalg.norm(Jdir)
a3.quiver(0,0,0,*(1.3*jh),color=VE,lw=2,arrow_length_ratio=0.1); a3.text(*(1.4*jh),r"$\vec{\mathcal{J}}$",color=VE,fontsize=17)
a3.quiver(0,0,0,0,0,1.3,color="0.3",lw=1.2,arrow_length_ratio=0.08); a3.text(0,0,1.38,r"$z$",fontsize=16,color="0.3")
a3.set_xlim(-1,1); a3.set_ylim(-1,1); a3.set_zlim(-1,1); a3.set_box_aspect((1,1,1),zoom=1.2); a3.set_axis_off(); a3.view_init(elev=14,azim=-55)
a3.text2D(0.5,0.02,r"$\hat r(\lambda)$ sobre la esfera unitaria",transform=a3.transAxes,ha="center",fontsize=15)
a2=fig.add_subplot(1,2,2)
a2.axhspan(deg(th2),deg(th1),color="0.9",lw=0)
a2.axhline(deg(th1),c=RO,ls="--",lw=1.3,label=rf"$\theta_1={deg(th1):.2f}^\circ$")
a2.axhline(deg(th2),c=AZ,ls="--",lw=1.3,label=rf"$\theta_2={deg(th2):.2f}^\circ$")
a2.plot(lamD,deg(thD),c="k",lw=2,label="forma cerrada (Ec. 5.16)")
k=slice(0,None,90); a2.plot(lamD[k],deg(thN[k]),"o",mfc="none",mec=NA,ms=6,mew=1.4,label="integración numérica")
a2.set_xlabel(r"$\lambda$ (tiempo de Mino)"); a2.set_ylabel(r"$\theta$ (grados)")
a2.set_xlim(0,lamD[-1]); a2.set_ylim(40,150); a2.legend(loc="upper center",bbox_to_anchor=(0.5,-0.16),frameon=False,fontsize=12,ncol=2)
a2.set_title(r"$\theta(\lambda)$ oscila entre $\theta_2$ y $\theta_1$",pad=6)
fig.tight_layout(); fig.savefig("figD_mov_angular.pdf"); fig.savefig("figD_mov_angular.png",dpi=130); plt.close(fig)
