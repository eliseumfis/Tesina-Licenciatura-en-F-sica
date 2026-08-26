"""
t(r) -- tiempo coordenado como funcion de r, caso general.
dt/dr = [r^2 E / B(r)] / sqrt(P5(r))  (derivado en el documento; dt/dlambda y dr/dlambda son
ambas funciones de r solamente, asi que su cociente lo es tambien -- a diferencia de theta(r),
phi(r), que requieren pasar por lambda).

Dos paneles:
(a) rama de dispersion (un unico punto de retorno, lejos de cualquier horizonte): t(r) crece
    suavemente, sin nada patologico.
(b) t(r) cerca de un horizonte: diverge logaritmicamente al acercarse -- el conocido resultado
    de que un observador lejano nunca ve cruzar el horizonte en tiempo coordenado finito.
"""
import numpy as np
import matplotlib.pyplot as plt

M, Qc, gq, m = 1.0, 0.3, 0.001, 1.0
K, E0 = 2.0, 0.90

a5 = m**2*gq; a4 = E0**2-m**2; a3 = 2*m**2*M+K**2*gq
a2 = -(m**2*Qc**2+K**2); a1 = 2*M*K**2; a0 = -K**2*Qc**2

def P5(r): return a5*r**5+a4*r**4+a3*r**3+a2*r**2+a1*r+a0
def B(r):  return 1-2*M/r+Qc**2/r**2-gq*r
def dtdr(r): return r**2*E0/(B(r)*np.sqrt(np.maximum(P5(r), 0)))

roots = np.roots([a5,a4,a3,a2,a1,a0])
real_pos = sorted([x.real for x in roots if abs(x.imag)<1e-6 and x.real>0])
r_turn = real_pos[-1]
print("r_turn (rama de dispersion):", r_turn)

hor = sorted([x.real for x in np.roots([-gq,1,-2*M,Qc**2]) if abs(x.imag)<1e-6])
print("horizontes:", hor)
r_plus = hor[1]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12,5))

# --- panel (a): rama de dispersion, t(r) suave, via substitucion r=r_turn+u^2 para
#     remover la singularidad integrable 1/sqrt en el punto de retorno ---
u_vals = np.linspace(1e-4, np.sqrt(1.5*r_turn - r_turn), 4000)
r_vals = r_turn + u_vals**2
integrand_u = dtdr(r_vals) * 2*u_vals   # dr = 2u du
t_vals = np.concatenate([[0], np.cumsum((integrand_u[1:]+integrand_u[:-1])/2*np.diff(u_vals))])
ax1.plot(r_vals, t_vals, lw=1.4)
ax1.set_xlabel(r"$r$")
ax1.set_ylabel(r"$t(r)-t(r_{\rm turn})$")
ax1.set_title(f"Rama de dispersión (E={E0}, K={K}):\n$t(r)$ crece suavemente desde $r_{{\\rm turn}}$={r_turn:.2f}")

# --- panel (b): divergencia logaritmica cerca del horizonte exterior r_+ ---
r0 = r_plus*1.8
deltas = np.logspace(-6, -1, 60)
t_to_horizon = []
for d in deltas:
    r_end = r_plus*(1+d)
    rs = np.linspace(r_end, r0, 4000)
    vals = dtdr(rs)
    t_int = np.trapz(vals, rs)
    t_to_horizon.append(-t_int)  # tiempo para ir DESDE r0 HACIA el horizonte (r decreciente)
t_to_horizon = np.array(t_to_horizon)

ax2.plot(deltas, t_to_horizon, lw=1.4, color='tab:red')
ax2.set_xscale('log')
ax2.set_xlabel(r"$\delta=(r-r_+)/r_+$  (distancia relativa al horizonte)")
ax2.set_ylabel(r"$t(r_+(1+\delta)) - t(r_0)$")
ax2.set_title(f"Cerca del horizonte exterior $r_+$={r_plus:.4f}:\n"
              r"$t(r)\to-\infty$ (log) cuando $r\to r_+^+$")

plt.tight_layout()
plt.savefig("tr_plots.png", dpi=150)
print("Figura guardada: tr_plots.png")

# chequeo cualitativo de la ley logaritmica: ajustar t ~ A log(delta) + B
coef = np.polyfit(np.log(deltas), t_to_horizon, 1)
print(f"\najuste t_to_horizon ~ {coef[0]:.4f} * log(delta) + {coef[1]:.4f}  (pendiente esperada finita, confirma divergencia logaritmica)")
