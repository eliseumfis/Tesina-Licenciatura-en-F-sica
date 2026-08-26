"""
ISCO (Innermost Stable Circular Orbit) -- agujero negro magneticamente cargado con quintaesencia
====================================================================================================
Reproduce, de forma independiente y sin dependencias externas mas alla de numpy/matplotlib
(no hay scipy disponible en este entorno; se usa un integrador RK4 propio), la derivacion
analitica de isco_derivation.py / fase6_isco.tex:

    B(r)  = 1 - 2M/r + Q^2/r^2 - gamma_q r                      (Fase 0-1 / Fase 6)
    Veff(r) = B(r) (m^2 + K^2/r^2)                               (Fase 6, ec. Veff-general)

Orbita circular:  Veff'(r) = 0   =>   K^2(r) = m^2 r^2 (2Q^2 - 2Mr + gamma_q r^3)
                                                      / (6Mr - 4Q^2 + gamma_q r^3 - 2r^2)
ISCO:             ademas Veff''(r) = 0, lo que (tras despejar K^2(r) arriba y simplificar,
                   dividiendo el factor comun 2 m^2) da la ecuacion polinomica de grado 6

    gamma_q^2 r^6 - 3 gamma_q r^5 + 12 M gamma_q r^4 + (2M - 11 Q^2 gamma_q) r^3
        - 12 M^2 r^2 + 18 M Q^2 r - 8 Q^4 = 0                    (*)

Checkpoints ya verificados simbolica y numericamente (ver isco_derivation.py):
    gamma_q=0, Q=0  ->  r_isco = 6M                (Schwarzschild, exacto)
    gamma_q=0        ->  r^3 - 6M r^2 + 9Q^2 r - 4Q^4/M = 0   (Reissner-Nordstrom, formula estandar)

Nota fisica importante (verificada mas abajo): para gamma_q != 0 la ecuacion (*) puede tener
DOS raices reales positivas fisicas (dentro del horizonte exterior y del "horizonte" de
quintaesencia), delimitando una VENTANA FINITA de orbitas circulares estables -- a diferencia
del caso sin quintaesencia, donde son estables todas las orbitas con r > r_isco. Esto es un
efecto genuino del termino -gamma_q r en B(r).
"""
import numpy as np
import matplotlib.pyplot as plt

# ----------------------------------------------------------------------------------
# 1. Funciones fisicas basicas
# ----------------------------------------------------------------------------------
def B(r, M, Q, gq):
    return 1 - 2*M/r + Q**2/r**2 - gq*r

def Bp(r, M, Q, gq):
    return 2*M/r**2 - 2*Q**2/r**3 - gq

def Veff(r, M, Q, gq, m, K):
    return B(r, M, Q, gq) * (m**2 + K**2/r**2)

def Vp(r, M, Q, gq, m, K):
    return Bp(r, M, Q, gq)*(m**2 + K**2/r**2) + B(r, M, Q, gq)*(-2*K**2/r**3)

def K2_circular(r, M, Q, gq, m):
    """K^2(r) tal que Veff'(r)=0 (orbita circular en r)."""
    num = m**2 * r**2 * (2*Q**2 - 2*M*r + gq*r**3)
    den = 6*M*r - 4*Q**2 + gq*r**3 - 2*r**2
    return num/den

def E2_circular(r, M, Q, gq, m):
    K2 = K2_circular(r, M, Q, gq, m)
    return Veff(r, M, Q, gq, m, np.sqrt(np.maximum(K2, 0)))

def isco_poly_coeffs(M, Q, gq):
    """Coeficientes (r^6..r^0) de la ecuacion (*) de arriba."""
    c6 = gq**2
    c5 = -3*gq
    c4 = 12*M*gq
    c3 = 2*M - 11*Q**2*gq
    c2 = -12*M**2
    c1 = 18*M*Q**2
    c0 = -8*Q**4
    return [c6, c5, c4, c3, c2, c1, c0]

def horizons(M, Q, gq):
    """Raices de B(r)=0 (horizonte interior/exterior y, si gamma_q!=0, horizonte tipo-cosmologico)."""
    coeffs = [-gq, 1, -2*M, Q**2]
    r = np.roots(coeffs)
    r = sorted([x.real for x in r if abs(x.imag) < 1e-8])
    return r

# ----------------------------------------------------------------------------------
# 2. Resolver la ISCO para un caso de prueba fisico
# ----------------------------------------------------------------------------------
M, Q, gq, m = 1.0, 0.3, 0.001, 1.0

print("=== Checkpoints ===")
r_sch = np.roots(isco_poly_coeffs(1.0, 0.0, 0.0))
print("Schwarzschild (Q=0,gamma_q=0): raices =", r_sch, " (se espera 6M=6, doble en r=0)")

r_rn = np.roots(isco_poly_coeffs(1.0, 0.3, 0.0))
r_rn_direct = np.roots([1, -6*1.0, 9*0.3**2, -4*0.3**4/1.0])
print("Reissner-Nordstrom (gamma_q=0): raiz fisica =", sorted(x.real for x in r_rn if abs(x.imag)<1e-8 and x.real>0))
print("   comparado con formula estandar r^3-6Mr^2+9Q^2r-4Q^4/M:", sorted(x.real for x in r_rn_direct if abs(x.imag)<1e-8 and x.real>0))

print("\n=== Caso general con quintaesencia: M=%.2f, Q=%.2f, gamma_q=%.4f, m=%.2f ===" % (M,Q,gq,m))
hors = horizons(M, Q, gq)
print("horizontes (raices de B(r)=0):", hors)

roots = np.roots(isco_poly_coeffs(M, Q, gq))
real_pos = sorted([x.real for x in roots if abs(x.imag) < 1e-6 and x.real > 0])
print("raices reales positivas de la ecuacion ISCO:", real_pos)

fisicas = []
for r_c in real_pos:
    K2v = K2_circular(r_c, M, Q, gq, m)
    E2v = E2_circular(r_c, M, Q, gq, m)
    dentro_dominio = len(hors) >= 2 and hors[-2] < r_c < hors[-1]
    print(f"  r={r_c:10.5f}   K^2={K2v:12.5f}   E^2={E2v:9.5f}   fisica(K2>0,E2>0,horizonte<r<horizonte)={K2v>0 and E2v>0 and dentro_dominio}")
    if K2v > 0 and E2v > 0 and dentro_dominio:
        fisicas.append(r_c)

print("\nraices ISCO fisicas (ventana de orbitas circulares marginales):", fisicas)
r_isco_in, r_isco_out = fisicas[0], fisicas[-1]
print(f"-> ISCO interior (la que colapsa a RN/Schwarzschild cuando gamma_q->0): r_isco = {r_isco_in:.6f}")
print(f"-> radio marginal exterior (efecto propio de la quintaesencia): r_marg_out = {r_isco_out:.6f}")

# ----------------------------------------------------------------------------------
# 3. Verificacion directa: Veff'=Veff''=0 en r_isco (derivadas numericas)
# ----------------------------------------------------------------------------------
def Vp_numeric(r, M, Q, gq, m, K, h=1e-6):
    return (Veff(r+h,M,Q,gq,m,K) - Veff(r-h,M,Q,gq,m,K))/(2*h)

def Vpp_numeric(r, M, Q, gq, m, K, h=1e-4):
    return (Veff(r+h,M,Q,gq,m,K) - 2*Veff(r,M,Q,gq,m,K) + Veff(r-h,M,Q,gq,m,K))/h**2

for r_c, label in [(r_isco_in, "ISCO interior"), (r_isco_out, "radio marginal exterior")]:
    Kc = np.sqrt(K2_circular(r_c, M, Q, gq, m))
    print(f"\nVerificacion en {label} (r={r_c:.6f}, K={Kc:.6f}):")
    print(f"  Veff'  = {Vp_numeric(r_c,M,Q,gq,m,Kc):.3e}  (debe ser ~0)")
    print(f"  Veff'' = {Vpp_numeric(r_c,M,Q,gq,m,Kc):.6f}  (debe ser ~0)")

# ----------------------------------------------------------------------------------
# 4. Integracion de orbitas (RK4 manual, sin scipy) para visualizar el resultado
#    Estado: (r, phi, rdot).  rddot = -Vp(r)/2   (de (dr/dtau)^2=E^2-Veff(r) derivado en tau)
#    dphi/dtau = K/r^2   (plano ecuatorial, q=0: J=K, Fase 4)
# ----------------------------------------------------------------------------------
def rhs(state, M, Q, gq, m, K):
    r, phi, rdot = state
    rddot = -0.5*Vp(r, M, Q, gq, m, K)
    phidot = K/r**2
    return np.array([rdot, phidot, rddot])

def rk4_integrate(state0, M, Q, gq, m, K, dtau, nsteps):
    states = np.zeros((nsteps+1, 3))
    states[0] = state0
    s = state0.copy()
    for i in range(nsteps):
        k1 = rhs(s, M, Q, gq, m, K)
        k2 = rhs(s+dtau/2*k1, M, Q, gq, m, K)
        k3 = rhs(s+dtau/2*k2, M, Q, gq, m, K)
        k4 = rhs(s+dtau*k3, M, Q, gq, m, K)
        s = s + dtau/6*(k1+2*k2+2*k3+k4)
        if s[0] <= hors[-2]*1.001:   # caida al horizonte: detener
            states = states[:i+2]
            states[i+1] = s
            break
        states[i+1] = s
    return states[:len(states)]

fig, axes = plt.subplots(1, 3, figsize=(16,5.2), subplot_kw={'aspect':'equal'})

# (a) ISCO interior, perturbada hacia adentro -> plunge (perturbacion ~6% para que el
#     efecto sea visible en tiempo de integracion razonable; en el limite de perturbacion
#     infinitesimal el crecimiento es solo algebraico, no exponencial, por ser un punto marginal)
K_in = np.sqrt(K2_circular(r_isco_in, M, Q, gq, m))
st0 = np.array([r_isco_in*0.94, 0.0, 0.0])
traj = rk4_integrate(st0, M, Q, gq, m, K_in, dtau=0.02, nsteps=20000)
x, y = traj[:,0]*np.cos(traj[:,1]), traj[:,0]*np.sin(traj[:,1])
axes[0].plot(x, y, lw=1)
axes[0].add_patch(plt.Circle((0,0), hors[-2], color='k', alpha=0.7))
axes[0].set_title(f"ISCO interior (r={r_isco_in:.3f}), perturbada hacia adentro:\ncaida al horizonte (inestable)")

# (b) orbita estable dentro de la ventana (r=15, entre r_isco_in y r_isco_out)
r_mid = 0.5*(r_isco_in + r_isco_out)
K_mid = np.sqrt(K2_circular(r_mid, M, Q, gq, m))
st0b = np.array([r_mid*1.05, 0.0, 0.0])
trajb = rk4_integrate(st0b, M, Q, gq, m, K_mid, dtau=0.05, nsteps=6000)
xb, yb = trajb[:,0]*np.cos(trajb[:,1]), trajb[:,0]*np.sin(trajb[:,1])
axes[1].plot(xb, yb, lw=0.8)
axes[1].add_patch(plt.Circle((0,0), hors[-2], color='k', alpha=0.7))
axes[1].set_title(f"Orbita dentro de la ventana estable (r={r_mid:.3f}),\nperturbada: oscila (rosacea), NO cae")

# (c) radio marginal exterior, perturbado hacia afuera -> escapa (region inestable mas alla)
K_out = np.sqrt(K2_circular(r_isco_out, M, Q, gq, m))
st0c = np.array([r_isco_out*1.06, 0.0, 0.0])
trajc = rk4_integrate(st0c, M, Q, gq, m, K_out, dtau=0.02, nsteps=20000)
xc, yc = trajc[:,0]*np.cos(trajc[:,1]), trajc[:,0]*np.sin(trajc[:,1])
axes[2].plot(xc, yc, lw=1)
axes[2].add_patch(plt.Circle((0,0), hors[-2], color='k', alpha=0.3))
axes[2].set_title(f"Radio marginal exterior (r={r_isco_out:.3f}),\nperturbado hacia afuera: orbita inestable, se aleja")

for ax in axes:
    ax.set_xlabel("x/M"); ax.set_ylabel("y/M")
plt.tight_layout()
plt.savefig("isco_orbitas.png", dpi=150)
print("\nFigura guardada: isco_orbitas.png")

# ----------------------------------------------------------------------------------
# 5. Potencial efectivo con las tres orbitas marcadas
# ----------------------------------------------------------------------------------
rr = np.linspace(hors[-2]*1.01, r_isco_out*1.6, 2000)
plt.figure(figsize=(7,5))
for r_c, lbl, col in [(r_isco_in,"ISCO interior","tab:red"), (r_mid,"ventana estable","tab:green"), (r_isco_out,"marginal exterior","tab:orange")]:
    Kc = np.sqrt(K2_circular(r_c, M, Q, gq, m))
    plt.plot(rr, Veff(rr, M, Q, gq, m, Kc), label=f"K={Kc:.2f} (r_circ={r_c:.2f})")
    plt.plot(r_c, Veff(r_c,M,Q,gq,m,Kc), 'o', color=col)
plt.xlabel("r/M"); plt.ylabel("Veff(r)")
plt.title("Veff(r) en las tres orbitas circulares criticas")
plt.legend()
plt.tight_layout()
plt.savefig("isco_veff.png", dpi=150)
print("Figura guardada: isco_veff.png")
