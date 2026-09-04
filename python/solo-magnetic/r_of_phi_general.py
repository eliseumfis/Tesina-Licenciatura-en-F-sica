import numpy as np
import matplotlib.pyplot as plt

# --- parametros fisicos generales (M,Q,gamma_q,m,E,K,q,J) ---
M,Qc,gq,m = 1.0, 0.3, 0.001, 1.0
E0, K, qch, J = 0.97, 4.0, 0.5, 3.4   # qch = carga de la particula (para no chocar con Qc)

a5=m**2*gq; a4=E0**2-m**2; a3=2*m**2*M+K**2*gq
a2=-(m**2*Qc**2+K**2); a1=2*M*K**2; a0=-K**2*Qc**2
def P5(r): return a5*r**5+a4*r**4+a3*r**3+a2*r**2+a1*r+a0
def P5p(r): return 5*a5*r**4+4*a4*r**3+3*a3*r**2+2*a2*r+a1

Jcal2=K**2+qch**2*Qc**2; Jcal=np.sqrt(Jcal2); Jz=J-qch*Qc
xi0=-qch*Qc*Jz/Jcal2; A=K*np.sqrt(max(Jcal2-Jz**2,0))/Jcal2

def rhs(state):
    r,phi,rdot,xi,xidot = state
    rddot=0.5*P5p(r)
    xiddot=-Jcal2*xi - qch*Qc*Jz
    phidot=(Jz+qch*Qc*xi)/(1-xi**2)
    return np.array([rdot,phidot,rddot,xidot,xiddot])

def rk4(state0,dt,n):
    S=np.zeros((n+1,5)); S[0]=state0; s=state0.copy()
    for i in range(n):
        k1=rhs(s); k2=rhs(s+dt/2*k1); k3=rhs(s+dt/2*k2); k4=rhs(s+dt*k3)
        s=s+dt/6*(k1+2*k2+2*k3+k4)
        S[i+1]=s
    return S

roots=np.roots([a5,a4,a3,a2,a1,a0])
real_pos=sorted([x.real for x in roots if abs(x.imag)<1e-6 and x.real>0])
print("raices reales positivas P5:", real_pos)
r0=real_pos[1]  # apoapsis de la orbita ligada interior (entre las raices 1 y 2; la 3ra raiz
                 # es el turning point de la rama no acotada, region prohibida entre ellas)
xi_i0=xi0+A  # theta en el punto de retorno de xi (dxi/dgamma=0 ahi)

state0=np.array([r0,0.0,0.0,xi_i0,0.0])
S=rk4(state0,0.01,20000)
r_num, phi_num = S[:,0], S[:,1]

plt.figure(figsize=(6,6))
plt.plot(r_num*np.cos(phi_num), r_num*np.sin(phi_num), lw=0.7)
plt.gca().set_aspect('equal')
plt.title("Orbita general q!=0 (integracion directa r,theta,phi vs gamma)")
plt.savefig("11r_of_phi_orbit.png", dpi=130)
print("guardada 11r_of_phi_orbit.png")

# muestreo r(phi): como phi(gamma) es monotona creciente aqui (dphi/dgamma>0 en este regimen), r(phi) es funcion bien definida
print("\nphi monotona creciente?", np.all(np.diff(phi_num)>=-1e-9))
print("rango r:", r_num.min(), r_num.max())
print("rango phi:", phi_num.min(), phi_num.max())
