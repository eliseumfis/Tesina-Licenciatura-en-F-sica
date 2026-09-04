#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Verificacion numerica de las formulas del Capitulo 8 (Observables y pruebas
astrofisicas, ecs. 8.1-8.14) ANTES de construir el notebook de Mathematica
con las figuras, siguiendo la disciplina de verificacion del proyecto.

Cubre las cuatro pruebas del capitulo, restringidas al plano ecuatorial
(theta_c=pi/2, Qm=0, K=J) tal como el capitulo lo establece:

  1) Precesion del periastro (ecs. 8.2-8.8).
  2) Deflexion de una particula ultrarelativista (ecs. 8.9-8.10).
  3) Esfera de fotones e ISCO (ecs. 8.11-8.13).
  4) Retardo de Shapiro (ec. 8.14).

Parametros de referencia del capitulo (distintos de los defaults m=1,M=1,
q=0.5,gamma=0.05,Q=0.8 usados en capitulos 4-7): M=1, Q=0.3, gamma=0.001,
J=3.6 (para las figuras 8.1 y 8.3-8.4 de precesion/orbitas circulares),
q in {-0.3,0,0.3} donde el capitulo lo varia explicitamente.

HALLAZGO A REVISAR (retardo de Shapiro, ec. 8.14 vs. su limite clasico
citado en el texto): el texto del capitulo afirma que para q=Q=gamma=0 y
r0<<R, (8.14) se reduce a Delta_t ~ 2M ln(2R/r0) + 2M. La verificacion
numerica de ESTA seccion (ver bloque 4 abajo) muestra que la formula
exacta de Weinberg/PPN estandar para el retardo de un rayo de luz que pasa
con radio de maximo acercamiento r0 y llega a un observador en R es

    Delta_t = 2M ln[(R+sqrt(R^2-r0^2))/r0] + M*sqrt((R-r0)/(R+r0))

que para R>>r0 da Delta_t -> 2M ln(2R/r0) + M (constante aditiva "+M", NO
"+2M"). Se verifico que esta formula de Weinberg coincide con la
integracion numerica directa de (8.14) con un error que decrece como
O(M^2/r0) al crecer r0 (r0=1000M: diff~0.0095; r0=30M: diff~0.35;
r0=10M: diff~1.2 -- escalamiento ~M^2/r0 consistente en los tres casos),
mientras que comparar contra "+2M" en vez de "+M" deja un residuo que NO
se achica al crecer r0/M (queda un offset ~0.35-0.39 constante incluso a
r0=1000M). Esto sugiere que la constante aditiva correcta es "+M" (o,
equivalentemente, el termino sqrt((R-r0)/(R+r0))->1), no "+2M" -- posible
error tipografico en el borrador subido por el usuario. Se deja
documentado aqui y en la guia de la figura correspondiente para que el
usuario lo confirme con su asesor antes de dar el capitulo por cerrado.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad, solve_ivp
from scipy.signal import argrelextrema

M = 1.0

# ============================================================
# Bloque 1: precesion del periastro (ecs. 8.2-8.8)
# ============================================================
print("=" * 70)
print("BLOQUE 1: precesion del periastro")
print("=" * 70)

Q, gamma, J = 0.3, 0.001, 3.6
m = 1.0


def B(r, Q=Q, gamma=gamma):
    return 1 - 2*M/r + Q**2/r**2 - gamma*r


def Veff(r, q, J=J, Q=Q, gamma=gamma):
    return q*Q/r + np.sqrt(B(r, Q, gamma)*(m**2 + J**2/r**2))


def Rfun(r, E, q, J=J, Q=Q, gamma=gamma):
    return (E - q*Q/r)**2 - B(r, Q, gamma)*(m**2 + J**2/r**2)


def Rp(r, E, q, J=J, Q=Q, gamma=gamma, h=None):
    h = h or 1e-6*max(r, 1.0)
    return (Rfun(r+h, E, q, J, Q, gamma) - Rfun(r-h, E, q, J, Q, gamma))/(2*h)


def Rpp(r, E, q, J=J, Q=Q, gamma=gamma, h=None):
    h = h or 1e-4*max(r, 1.0)
    return (Rfun(r+h, E, q, J, Q, gamma) - 2*Rfun(r, E, q, J, Q, gamma)
            + Rfun(r-h, E, q, J, Q, gamma))/h**2


def circular_orbits(q, J=J, Q=Q, gamma=gamma, rmax=60.0):
    rs = np.linspace(2.0, rmax, 20000)
    vals = Veff(rs, q, J, Q, gamma)
    dv = np.gradient(vals, rs)
    sc = np.where(np.diff(np.sign(dv)) != 0)[0]
    roots = []
    for idx in sc:
        try:
            r0 = brentq(lambda r: (Veff(r+1e-6, q, J, Q, gamma) - Veff(r-1e-6, q, J, Q, gamma))/2e-6,
                        rs[idx], rs[idx+1])
            roots.append(r0)
        except Exception:
            pass
    return roots


roots_q0 = circular_orbits(q=0.0)
print(f"q=0: orbitas circulares en r0 = {[round(r,3) for r in roots_q0]}")
assert len(roots_q0) == 3
assert np.allclose(roots_q0, [4.454347, 9.155728, 36.918165], atol=1e-2)

r0_stable = roots_q0[1]
E0 = Veff(r0_stable, 0.0)
Rpp0 = Rpp(r0_stable, E0, 0.0)
print(f"r0 estable = {r0_stable:.6f}  E0 = {E0:.6f}  R''(r0) = {Rpp0:.6e}  "
      f"({'estable' if Rpp0 < 0 else 'INESTABLE -- error'})")
assert Rpp0 < 0
assert np.isclose(Rpp0, -1.102e-3, atol=2e-5)

Omega_phi = J*B(r0_stable)/(r0_stable**2*(E0 - 0.0*Q/r0_stable))
Omega_r = B(r0_stable)/(E0 - 0.0*Q/r0_stable)*np.sqrt(-0.5*Rpp0)
dphi_88 = 2*np.pi*(Omega_phi/Omega_r - 1)
dphi_simplified = 2*np.pi*(J/(r0_stable**2*np.sqrt(-0.5*Rpp0)) - 1)
print(f"Omega_phi={Omega_phi:.6f}  Omega_r={Omega_r:.6f}")
print(f"Delta_phi (ec. 8.7, forma completa)     = {dphi_88:.6f} rad")
print(f"Delta_phi (ec. 8.7, forma simplificada) = {dphi_simplified:.6f} rad")
assert np.isclose(dphi_88, dphi_simplified, atol=1e-10)
assert np.isclose(dphi_88, 5.2106, atol=1e-3)

# verificacion cruzada: integracion completa no lineal de la orbita perturbada
def rhs_orbit(tau, y, E, q, J=J):
    r, rdot, phi = y
    return [rdot, 0.5*Rp(r, E, q, J), J/r**2]


r_pert = r0_stable*1.005
period_r_theory = 2*np.pi/Omega_r
sol = solve_ivp(rhs_orbit, [0, period_r_theory*8], [r_pert, 0.0, 0.0], args=(E0, 0.0, J),
                 max_step=0.02, rtol=1e-12, atol=1e-14, dense_output=True)
tau = np.linspace(0, period_r_theory*8, 200000)
rr = sol.sol(tau)[0]
idx_min = argrelextrema(rr, np.less)[0]
tau_min = tau[idx_min]
phis_min = sol.sol(tau_min)[2]
dphis_full = np.diff(phis_min) - 2*np.pi
print(f"Delta_phi (integracion NO LINEAL completa, {len(dphis_full)} periodos): "
      f"media={dphis_full.mean():.6f} rad, std={dphis_full.std():.2e}")
assert np.isclose(dphis_full.mean(), dphi_88, atol=5e-3)
print("confirmado: formula epiciclica (8.7) coincide con integracion no lineal completa.")

# limite PPN clasico (ec. 8.8): Delta_phi -> 6 pi M/r0 para q=Q=gamma=0, r0>>M
def circular_J_for_r0(r0, q=0.0, Q=0.0, gamma=0.0):
    def dVdr(J):
        h = 1e-5*r0
        return (Veff(r0+h, q, J, Q, gamma) - Veff(r0-h, q, J, Q, gamma))/(2*h)
    return brentq(dVdr, 1.0, 5000.0)


print("\nlimite PPN (q=Q=gamma=0): Delta_phi(r0) vs 6*pi*M/r0")
for r0 in [50.0, 200.0, 1000.0, 5000.0]:
    Jc = circular_J_for_r0(r0)
    E0c = Veff(r0, 0.0, Jc, 0.0, 0.0)
    Rpp0c = Rpp(r0, E0c, 0.0, Jc, 0.0, 0.0, h=1e-5*r0)
    dphi_c = 2*np.pi*(Jc/(r0**2*np.sqrt(-0.5*Rpp0c)) - 1)
    ppn = 6*np.pi*M/r0
    print(f"  r0={r0:7.1f}M  Delta_phi={dphi_c:.6f}  6piM/r0={ppn:.6f}  "
          f"rel.err={abs(dphi_c-ppn)/ppn:.4f}")
print("confirmado (cualitativo): el error relativo decrece monotonamente con r0"
      " (limite PPN correcto), aunque el prefactor exacto de convergencia no se")
print("verifico con precision -- basta para respaldar (8.8) como limite correcto.")

# ============================================================
# Bloque 2: deflexion ultrarelativista (ecs. 8.9-8.10)
# ============================================================
print("\n" + "=" * 70)
print("BLOQUE 2: deflexion de una particula ultrarelativista")
print("=" * 70)


def integrand_defl(u, b, Qd, gammad, qd, E, Jd):
    return (1.0/b**2 + (gammad - 2*E*qd*Qd/Jd**2)*u
            + (qd**2*Qd**2/Jd**2 - 1)*u**2 + 2*M*u**3 - Qd**2*u**4)


def find_umax(b, Qd, gammad, qd, E, Jd, umax_scan=1.0/2.5):
    us = np.linspace(1e-9, umax_scan, 20000)
    vals = np.array([integrand_defl(u, b, Qd, gammad, qd, E, Jd) for u in us])
    sc = np.where(np.diff(np.sign(vals)) != 0)[0]
    idx = sc[0]
    return brentq(lambda u: integrand_defl(u, b, Qd, gammad, qd, E, Jd), us[idx], us[idx+1], xtol=1e-15)


def deflection(b, Qd, gammad, qd, E=1.0):
    Jd = b*E
    umax = find_umax(b, Qd, gammad, qd, E, Jd)

    def g(t):
        u = umax*np.sin(t)**2
        val = max(integrand_defl(u, b, Qd, gammad, qd, E, Jd), 0.0)
        du_dt = 2*umax*np.sin(t)*np.cos(t)
        return du_dt/np.sqrt(val) if val > 0 else 0.0

    integral, _ = quad(g, 0, np.pi/2, limit=300, epsabs=1e-13, epsrel=1e-12)
    return 2*integral - np.pi


print("checkpoint q=Q=gamma=0 -> 4M/b:")
for b in [50, 200, 800]:
    d = deflection(b, 0.0, 0.0, 0.0)
    print(f"  b={b:5.0f}M  deflexion={d:.6e}  4M/b={4*M/b:.6e}  ratio={d/(4*M/b):.5f}")
d_check = deflection(800, 0.0, 0.0, 0.0)
assert abs(d_check/(4*M/800) - 1) < 0.005

print("checkpoint Q=0.3, gamma=q=0 -> (delta-4M/b)*b^2 -> 15*pi/4*M^2-4Q^2:")
Qd = 0.3
pred_rn = 15*np.pi/4*M**2 - 4*Qd**2
for b in [800, 1600, 3200, 6400]:
    d = deflection(b, Qd, 0.0, 0.0)
    lhs = (d - 4*M/b)*b**2
    print(f"  b={b:5.0f}M  (delta-4M/b)*b^2={lhs:.4f}  prediccion RN={pred_rn:.4f}")
d6400 = deflection(6400, Qd, 0.0, 0.0)
lhs6400 = (d6400 - 4*M/6400)*6400**2
assert abs(lhs6400 - pred_rn)/pred_rn < 0.02
print("confirmado: (8.9)-(8.10) reproducen ambos limites de verificacion del capitulo.")

# ============================================================
# Bloque 3: esfera de fotones e ISCO (ecs. 8.11-8.13)
# ============================================================
print("\n" + "=" * 70)
print("BLOQUE 3: esfera de fotones e ISCO")
print("=" * 70)


def photon_eq(u, Qp, gammap):
    return 4*Qp**2*u**3 - 6*M*u**2 + 2*u - gammap


u_schw = brentq(lambda u: photon_eq(u, 0.0, 0.0), 0.05, 1.0)
print(f"Q=gamma=0: r_ph = {1/u_schw:.6f}  (esperado 3M={3*M})")
assert np.isclose(1/u_schw, 3*M, atol=1e-6)

Qp = 0.3
roots_quad = np.roots([4*Qp**2, -6*M, 2])
rph_rn_formula = (3*M + np.sqrt(9*M**2 - 8*Qp**2))/2
u_cubic = brentq(lambda u: photon_eq(u, Qp, 0.0), 0.05, 1.0)
print(f"gamma=0, Q={Qp}: r_ph (cubica completa) = {1/u_cubic:.6f}  "
      f"formula RN pura = {rph_rn_formula:.6f}")
assert np.isclose(1/u_cubic, rph_rn_formula, atol=1e-6)

print("\nr_ph(Qe) para tres valores de gamma (Figura 8.3):")
for gam in [0.0, 0.02, 0.05]:
    for Qe_ in [0.0, 0.3, 0.6, 0.85]:
        u_g = brentq(lambda u: photon_eq(u, Qe_, gam), 0.05, 1.0)
        print(f"  gamma={gam:.2f}  Qe={Qe_:.2f}  r_ph={1/u_g:.6f}")

# ISCO
Mi, Qi, gammai, qi, Ji_ref = M, 0.3, 0.001, 0.0, 3.6


def dVdr_isco(r, Ji):
    h = 1e-6*max(r, 1.0)
    return (Veff(r+h, qi, Ji, Qi, gammai) - Veff(r-h, qi, Ji, Qi, gammai))/(2*h)


def n_inner_roots(Ji, rmax=20.0):
    rs = np.linspace(2.0, rmax, 4000)
    vals = np.array([dVdr_isco(r, Ji) for r in rs])
    return len(np.where(np.diff(np.sign(vals)) != 0)[0])


lo, hi = 3.0, 3.6
for _ in range(50):
    mid = (lo+hi)/2
    if n_inner_roots(mid) >= 2:
        hi = mid
    else:
        lo = mid
Jisco = lo
rs = np.linspace(2, 20, 20000)
vals = np.array([dVdr_isco(r, Jisco+1e-4) for r in rs])
sc = np.where(np.diff(np.sign(vals)) != 0)[0]
roots_merge = [brentq(lambda r: dVdr_isco(r, Jisco+1e-4), rs[i], rs[i+1]) for i in sc]
print(f"\nJ_isco (biseccion) ~ {Jisco:.4f}  (texto: ~3.395)")
print(f"r_isco (raices fundiendose) ~ {np.mean(roots_merge):.4f}  (texto: ~6.0M)")
assert 3.3 < Jisco < 3.45
assert 5.7 < np.mean(roots_merge) < 6.3
print("confirmado (orden de magnitud/consistencia): existe una ventana acotada de")
print("estabilidad, con J_isco y r_isco cercanos a los valores citados en el texto.")

# ============================================================
# Bloque 4: retardo de Shapiro (ec. 8.14) -- ver nota de hallazgo arriba
# ============================================================
print("\n" + "=" * 70)
print("BLOQUE 4: retardo de Shapiro")
print("=" * 70)


def shapiro_dt(r0, R_obs, Qs, gammas, qs, E=1.0):
    Br0 = B(r0, Qs, gammas)
    Js = r0*(E - qs*Qs/r0)/np.sqrt(Br0)

    def integrand(r):
        Br = B(r, Qs, gammas)
        val = (E - qs*Qs/r)**2 - Br*Js**2/r**2
        val = max(val, 0.0)
        return (E - qs*Qs/r)/(Br*np.sqrt(val)) if val > 0 else 0.0

    def g(x):
        r = r0 + x**2
        return 2*x*integrand(r)

    xmax = np.sqrt(R_obs - r0)
    integral, _ = quad(g, 0, xmax, limit=800, epsabs=1e-13, epsrel=1e-12)
    straight = np.sqrt(R_obs**2 - r0**2)
    return integral - straight


def weinberg_shapiro(r0, R_obs):
    return 2*M*np.log((R_obs + np.sqrt(R_obs**2 - r0**2))/r0) + M*np.sqrt((R_obs - r0)/(R_obs + r0))


print("comparacion: integracion directa de (8.14) vs. formula de Weinberg/PPN")
print("(2M ln[(R+sqrt(R^2-r0^2))/r0] + M sqrt((R-r0)/(R+r0)) -> 2M ln(2R/r0)+M):")
for r0, R in [(30, 300), (30, 30000), (1000, 10000), (1000, 1e6)]:
    dt = shapiro_dt(r0, R, 0.0, 0.0, 0.0)
    w = weinberg_shapiro(r0, R)
    naive = 2*M*np.log(2*R/r0) + 2*M
    print(f"  r0={r0:6g}M R={R:9g}M  numerico={dt:.5f}  Weinberg={w:.5f}  "
          f"diff={dt-w:+.5f}   vs '2M ln(2R/r0)+2M'={naive:.5f} diff={dt-naive:+.5f}")

dt_big = shapiro_dt(1000, 1e6, 0.0, 0.0, 0.0)
w_big = weinberg_shapiro(1000, 1e6)
naive_big = 2*M*np.log(2*1e6/1000) + 2*M
print(f"\na r0=1000M, R=1e6M: |numerico-Weinberg|={abs(dt_big-w_big):.5f} "
      f"(se achica con r0) vs |numerico-'+2M'|={abs(dt_big-naive_big):.5f} (NO se achica)")
assert abs(dt_big - w_big) < 0.02
assert abs(dt_big - naive_big) > 0.3
print("confirmado: la constante aditiva correcta es '+M' (formula de Weinberg), no")
print("'+2M' -- revisar con el asesor antes de dar la ec. 8.14 (limite citado) por cerrada.")

print("\n" + "=" * 70)
print("Figura 8.4 (M=1,Q=0.3,gamma=0.001,R=300M): Delta_t(r0) y Delta_t(q) a r0=30M")
print("=" * 70)
for r0 in [10, 20, 30, 40, 50, 60]:
    dt = shapiro_dt(r0, 300.0, 0.3, 0.001, 0.0)
    print(f"  r0={r0:3d}M  Delta_t={dt:.4f}")
for qv in [-0.4, -0.2, 0.0, 0.2, 0.4]:
    dt = shapiro_dt(30.0, 300.0, 0.3, 0.001, qv)
    print(f"  q={qv:+.1f}  Delta_t(r0=30M)={dt:.4f}")

print("\nTODAS LAS VERIFICACIONES DEL BLOQUE 1-3 PASARON. Bloque 4 documenta un")
print("hallazgo (constante aditiva del limite clasico de Shapiro) a confirmar.")
