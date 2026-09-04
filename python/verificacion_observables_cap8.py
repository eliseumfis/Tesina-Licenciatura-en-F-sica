"""
Verificacion numerica del marco de orbitas casi-circulares ecuatoriales
(Qm=0) para el Capitulo de observables/pruebas astrofisicas.

Enfoque robusto: para cada K fijo, se encuentra r0(K) extremizando
numericamente V_+(r) = qQe/r + sqrt(B(r)(m^2+K^2/r^2)) (condicion de
orbita circular), se toma E0=V_+(r0,K), y se evalua R, R', R'' (formulas
simbolicas ya derivadas y lambdify-eadas) en (r0,E0,K^2) para verificar
que son consistentes (R=R'=0) y para construir Omega_phi, Omega_r y la
precesion del periastro, comparando con integracion directa de la orbita
y con el limite clasico de Schwarzschild (PPN, e->0).
"""
import numpy as np
import sympy as sp
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from scipy.signal import argrelextrema

# ---------------------------------------------------------------
# 1) Derivacion simbolica de R(r), R'(r), R''(r) (formulas generales)
# ---------------------------------------------------------------
r, M, Qe, gamma, m, q, K2, E = sp.symbols('r M Q_e gamma m q K2 E', positive=True, real=True)
B_sym = 1 - 2*M/r + Qe**2/r**2 - gamma*r
R_sym = sp.expand((E - q*Qe/r)**2 - B_sym*(m**2 + K2/r**2))
Rp_sym = sp.diff(R_sym, r)
Rpp_sym = sp.diff(R_sym, r, 2)

R_f = sp.lambdify((r, M, Qe, gamma, m, q, K2, E), R_sym, 'numpy')
Rp_f = sp.lambdify((r, M, Qe, gamma, m, q, K2, E), Rp_sym, 'numpy')
Rpp_f = sp.lambdify((r, M, Qe, gamma, m, q, K2, E), Rpp_sym, 'numpy')

def Bfun(rr, M, Qe, gamma):
    return 1 - 2*M/rr + Qe**2/rr**2 - gamma*rr

def Vplus(rr, M, Qe, gamma, m, q, K):
    return q*Qe/rr + np.sqrt(Bfun(rr, M, Qe, gamma)*(m**2 + K**2/rr**2))

def dVplus_dr(rr, M, Qe, gamma, m, q, K, h=1e-6):
    return (Vplus(rr+h, M, Qe, gamma, m, q, K) - Vplus(rr-h, M, Qe, gamma, m, q, K))/(2*h)

def find_r0(K, M, Qe, gamma, m, q, rmin=3.0, rmax=200.0, n=4000):
    rs = np.linspace(rmin, rmax, n)
    vals = [dVplus_dr(rr, M, Qe, gamma, m, q, K) for rr in rs]
    roots = []
    for i in range(len(rs)-1):
        if vals[i]*vals[i+1] < 0:
            try:
                r0 = brentq(lambda x: dVplus_dr(x, M, Qe, gamma, m, q, K), rs[i], rs[i+1])
                roots.append(r0)
            except Exception:
                pass
    return roots

# ---------------------------------------------------------------
# 2) Parametros por defecto del proyecto y ejemplo de orbita circular
# ---------------------------------------------------------------
pars = dict(M=1.0, Qe=0.48, gamma=0.05, m=1.0, q=0.5)
K_test = 6.0
roots = find_r0(K_test, **pars)
print("Raices de V_+'(r)=0 para K=", K_test, ":", roots)
# tomar la raiz externa (minimo estable de V_+, orbita circular estable)
r0_test = roots[-1]
E0 = Vplus(r0_test, **pars, K=K_test)
K20 = K_test**2

print(f"\nr0={r0_test:.6f}, E0={E0:.6f}, K2={K20:.6f}")
print("[chequeo 1] R(r0,E0,K2)  =", R_f(r0_test, pars['M'], pars['Qe'], pars['gamma'], pars['m'], pars['q'], K20, E0))
print("[chequeo 1] R'(r0,E0,K2) =", Rp_f(r0_test, pars['M'], pars['Qe'], pars['gamma'], pars['m'], pars['q'], K20, E0))

Rpp0_val = Rpp_f(r0_test, pars['M'], pars['Qe'], pars['gamma'], pars['m'], pars['q'], K20, E0)
print("R''(r0) =", Rpp0_val, " (debe ser <0 para orbita estable)")

Omega_phi = K_test*Bfun(r0_test, pars['M'], pars['Qe'], pars['gamma']) / (r0_test**2*(E0-pars['q']*pars['Qe']/r0_test))
omega_r_proper = np.sqrt(-0.5*Rpp0_val)
Omega_r = Bfun(r0_test, pars['M'], pars['Qe'], pars['gamma'])*omega_r_proper/(E0-pars['q']*pars['Qe']/r0_test)
precession_analytic = 2*np.pi*(Omega_phi/Omega_r - 1)
precession_compact = 2*np.pi*(K_test/(r0_test**2*omega_r_proper) - 1)
print("\nOmega_phi =", Omega_phi, " Omega_r =", Omega_r)
print("precesion (formula completa)  =", precession_analytic)
print("precesion (formula compacta)  =", precession_compact)

# ---------------------------------------------------------------
# 3) Verificacion independiente: integracion directa de la orbita
#    perturbada, midiendo el corrimiento del periastro por periodo radial
# ---------------------------------------------------------------
def eom(tau, y, M, Qe, gamma, m, q, K, E):
    rr, phi, pr = y
    Rp_val = Rp_f(rr, M, Qe, gamma, m, q, K**2, E)
    return [pr, K/rr**2, 0.5*Rp_val]

delta = 2e-3*r0_test
y0 = [r0_test+delta, 0.0, 0.0]
tau_max = 6000.0
sol = solve_ivp(eom, [0, tau_max], y0, args=(pars['M'], pars['Qe'], pars['gamma'], pars['m'], pars['q'], K_test, E0),
                 max_step=0.2, rtol=1e-10, atol=1e-12, dense_output=False)
rr, phi = sol.y[0], sol.y[1]
idx_max = argrelextrema(rr, np.greater)[0]
phi_at_max = phi[idx_max]
print(f"\napoastros detectados: {len(phi_at_max)}")
if len(phi_at_max) >= 3:
    dphi = np.diff(phi_at_max)
    prec_num = np.mean(dphi) - 2*np.pi
    err = abs(prec_num-precession_compact)/abs(precession_compact)
    print("precesion numerica (integracion directa) =", prec_num)
    print("precesion analitica (formula compacta)    =", precession_compact)
    print(f"error relativo = {err:.3e}")

# ---------------------------------------------------------------
# 4) Limite clasico: q=Qe=gamma=0 debe dar 6*pi*M/r0 (PPN, e->0, r0 grande)
# ---------------------------------------------------------------
pars0 = dict(M=1.0, Qe=0.0, gamma=0.0, m=1.0, q=0.0)
K0b = 20.0
roots0 = find_r0(K0b, **pars0)
r0b = roots0[-1]
E0b = Vplus(r0b, **pars0, K=K0b)
Rpp0b = Rpp_f(r0b, pars0['M'], pars0['Qe'], pars0['gamma'], pars0['m'], pars0['q'], K0b**2, E0b)
prec_general = 2*np.pi*(K0b/(r0b**2*np.sqrt(-0.5*Rpp0b)) - 1)
prec_schw = 6*np.pi*pars0['M']/r0b
print(f"\n[limite Schwarzschild] r0={r0b:.4f}")
print("precesion (formula general, q=Qe=gamma=0) =", prec_general)
print("precesion (formula PPN clasica 6 pi M/r0)  =", prec_schw)
print(f"error relativo = {abs(prec_general-prec_schw)/prec_schw:.3e}")
