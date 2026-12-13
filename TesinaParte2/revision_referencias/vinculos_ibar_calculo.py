"""Cálculo corto de los vínculos calculables con el trabajo de E. Ibar.

1. QPO 3:2 del modelo de precesión relativista (Schwarzschild, cap. 9) llevado a las masas de
   agujero negro de Ren et al. 2025 (MNRAS 544, 211; arXiv:2509.02027), M_BH = 1e6-1e7.5 Msun.
2. Tasa de acreción Mdot = L_bol/(eta c^2) para 0.1 <= L/L_Edd <= 1, con las eficiencias eta del
   cap. 9 (Schwarzschild, Q/M = 0.80, extremo).
3. Índice de electrones p a partir del índice espectral de radio medido por Ibar et al. 2010
   (MNRAS 401, L53; alpha = -0.75 +/- 0.06, S ~ nu^alpha) y por Thomson et al. 2019 (ApJ 883, 204),
   y el quiebre de Kardashev (Delta alpha = 0.5 por enfriamiento sincrotrón con inyección continua).

Unidades cgs. Corre en menos de un segundo: python vinculos_ibar_calculo.py
"""
import math

G = 6.67430e-8
c = 2.99792458e10
Msun = 1.98847e33
yr = 3.15576e7
L_edd_por_Msun = 1.2572e38  # erg/s por masa solar (hidrógeno ionizado, sigma_T)

# --- 1. QPO 3:2 en Schwarzschild -------------------------------------------------------------
# nu_phi = c^3/(2 pi G M) x^{-3/2}, nu_r = nu_phi sqrt(1 - 6/x); modelo RP: nu_U = nu_phi,
# nu_L = nu_phi - nu_r. La razón 3:2 exige nu_r/nu_phi = 1/3, es decir x = 6.75.
x32 = 6.0 / (1.0 - 1.0 / 9.0)
f0 = c**3 / (2 * math.pi * G * Msun)            # Hz para M = 1 Msun
nuU_Msun = f0 * x32**-1.5
nuL_Msun = nuU_Msun * (1 - math.sqrt(1 - 6 / x32))
nuISCO_Msun = f0 * 6.0**-1.5
assert abs(x32 - 6.75) < 1e-12
assert abs(nuU_Msun / nuL_Msun - 1.5) < 1e-12
print(f"x_3:2 = {x32:.4f} M ; nu_U M = {nuU_Msun:.1f} Hz Msun ; nu_L M = {nuL_Msun:.1f} Hz Msun ;"
      f" nu_phi(ISCO) M = {nuISCO_Msun:.1f} Hz Msun")
print("\nM_BH [Msun]   nu_U [mHz]   P_U [min]   nu_L [mHz]   P_L [min]   P_phi(ISCO) [min]")
for logM in (6.0, 6.5, 7.0, 7.5):
    M = 10**logM
    nuU, nuL, nuI = nuU_Msun / M, nuL_Msun / M, nuISCO_Msun / M
    print(f"1e{logM:<4}       {1e3*nuU:8.4f}   {1/nuU/60:8.1f}   {1e3*nuL:8.4f}   {1/nuL/60:8.1f}"
          f"   {1/nuI/60:8.1f}")

# --- 2. Tasa de acreción ----------------------------------------------------------------------
etas = {"Schwarzschild": 1 - math.sqrt(8 / 9), "Q/M=0.80 (ajuste RN)": 0.0689,
        "extremo": 1 - math.sqrt(27 / 32)}
print("\nMdot [Msun/yr] = lambda L_Edd/(eta c^2)")
for nombre, eta in etas.items():
    filas = []
    for logM in (6.0, 7.5):
        for lam in (0.1, 1.0):
            L = lam * L_edd_por_Msun * 10**logM
            filas.append(f"M=1e{logM}, l={lam}: {L/(eta*c**2)*yr/Msun:.3g}")
    print(f"  eta = {100*eta:.2f} % ({nombre}): " + " ; ".join(filas))

# --- 3. Índice de electrones --------------------------------------------------------------------
# Sincrotrón ópticamente delgado con N(E) ~ E^{-p}: S ~ nu^{-(p-1)/2}, así que p = 1 - 2 alpha
# con la convención S ~ nu^alpha (la de Ibar et al. 2010).
print("\nIndice espectral -> indice de electrones p = 1 - 2 alpha")
for etiqueta, a, da in (("Ibar+2010, SMGs z~2", -0.75, 0.06),
                        ("Thomson+2019, 610 MHz-1.4 GHz", -0.60, 0.06),
                        ("Thomson+2019, 1.4-6 GHz", -1.06, 0.04)):
    print(f"  {etiqueta:32s} alpha = {a:+.2f} +/- {da:.2f}  ->  p = {1-2*a:.2f} +/- {2*da:.2f}")
salto = -1.06 - (-0.60)
print(f"  Quiebre observado Delta alpha = {salto:+.2f} (Kardashev, inyeccion continua: -0.50)")
