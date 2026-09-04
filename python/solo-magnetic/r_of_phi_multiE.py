"""
r(phi) -- caso general (m!=0, K!=0, q!=0): comparacion de orbitas a distintas energias E.
Integra el sistema acoplado (r,theta,phi) vs. tiempo de Mino gamma para varios valores de E
(mismo K,q,J,M,Q,gamma_q,m).

Nota importante descubierta al calibrar el grafico: dphi/dgamma = (Jz+qQ xi(gamma))/(1-xi(gamma)^2)
NO depende de r (es una propiedad exclusiva del sector angular theta, Fase 5/7) mientras que el
periodo radial esta fijado por P5(r) (Fase 6) -- son independientes. Para los parametros de
prueba, phi avanza mucho mas rapido que un periodo radial (~4 rad por unidad de gamma vs. un
periodo radial de gamma~15-20), o sea la orbita da muchas vueltas por cada oscilacion radial
completa (comportamiento tipo "zoom-whirl"). Graficar la trayectoria completa en el plano
(x,y) por eso satura la figura con vueltas superpuestas. En cambio, se grafica r
DIRECTAMENTE como funcion de phi (ejes cartesianos, no polares) -- ahi se ve la oscilacion
radial de cada energia con claridad, y ademas un panel polar recortado a muy pocas vueltas
para mostrar la forma geometrica real de una de las orbitas.
"""
import numpy as np
import matplotlib.pyplot as plt

M, Qc, gq, m = 1.0, 0.3, 0.001, 1.0
K, qch, J = 4.0, 0.5, 3.4

def P5_coeffs(E0):
    a5 = m**2*gq
    a4 = E0**2 - m**2
    a3 = 2*m**2*M + K**2*gq
    a2 = -(m**2*Qc**2 + K**2)
    a1 = 2*M*K**2
    a0 = -K**2*Qc**2
    return a5, a4, a3, a2, a1, a0

def P5p(r, coeffs):
    a5, a4, a3, a2, a1, a0 = coeffs
    return 5*a5*r**4 + 4*a4*r**3 + 3*a3*r**2 + 2*a2*r + a1

Jcal2 = K**2 + qch**2*Qc**2
Jcal = np.sqrt(Jcal2)
Jz = J - qch*Qc
xi0 = -qch*Qc*Jz/Jcal2
A = K*np.sqrt(max(Jcal2 - Jz**2, 0))/Jcal2

def rhs(state, coeffs):
    r, phi, rdot, xi, xidot = state
    rddot = 0.5*P5p(r, coeffs)
    xiddot = -Jcal2*xi - qch*Qc*Jz
    phidot = (Jz + qch*Qc*xi)/(1 - xi**2)
    return np.array([rdot, phidot, rddot, xidot, xiddot])

def rk4(state0, coeffs, dtau, nsteps):
    S = np.zeros((nsteps+1, 5))
    S[0] = state0
    s = state0.copy()
    for i in range(nsteps):
        k1 = rhs(s, coeffs)
        k2 = rhs(s+dtau/2*k1, coeffs)
        k3 = rhs(s+dtau/2*k2, coeffs)
        k4 = rhs(s+dtau*k3, coeffs)
        s = s + dtau/6*(k1+2*k2+2*k3+k4)
        S[i+1] = s
    return S

E_values = [0.90, 0.93, 0.96, 0.99]
colors = ['tab:blue', 'tab:orange', 'tab:green', 'tab:red']

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 6))

orbit_data = {}
for E0, col in zip(E_values, colors):
    coeffs = P5_coeffs(E0)
    roots = np.roots(coeffs)
    real_pos = sorted([x.real for x in roots if abs(x.imag) < 1e-6 and x.real > 0])
    r_apo = real_pos[1]
    state0 = np.array([r_apo, 0.0, 0.0, xi0+A, 0.0])
    gamma_max = 12.0   # unas pocas oscilaciones radiales, suficiente para comparar las 4 energias sin saturar
    S = rk4(state0, coeffs, dtau=0.005, nsteps=int(gamma_max/0.005))
    r_t, phi_t = S[:, 0], S[:, 1]
    orbit_data[E0] = (r_t, phi_t, r_apo)
    ax1.plot(phi_t, r_t, color=col, lw=1.2, label=f"E={E0}")

ax1.set_xlabel(r"$\varphi$")
ax1.set_ylabel(r"$r$")
ax1.set_title(r"$r(\varphi)$ para distintas energ\'ias (mismo $K,q,J$)")
ax1.legend(fontsize=9)

# panel derecho: forma geometrica real de la orbita, recortada a pocas vueltas (para no saturar)
E0_show = 0.90
r_t, phi_t, r_apo = orbit_data[E0_show]
# recortar a las primeras ~3 vueltas (phi < 3*2*pi aprox, ajustado para mostrar bien la precesion)
mask = phi_t < 4*2*np.pi
x, y = r_t[mask]*np.cos(phi_t[mask]), r_t[mask]*np.sin(phi_t[mask])
ax2.plot(x, y, color='tab:blue', lw=1.3)
ax2.set_aspect('equal')
ax2.set_xlabel("x/M"); ax2.set_ylabel("y/M")
ax2.set_title(f"Forma geométrica de la órbita (E={E0_show}), recortada\na pocas vueltas para apreciar la precesión")

plt.tight_layout()
plt.savefig("r_of_phi_multiE.png", dpi=150)
print("Figura guardada: r_of_phi_multiE.png")

for E0 in E_values:
    r_t, phi_t, r_apo = orbit_data[E0]
    print(f"E={E0}: r_apo={r_apo:.4f}  r_min alcanzado en la ventana={r_t.min():.4f}  phi_max={phi_t.max():.2f}")
