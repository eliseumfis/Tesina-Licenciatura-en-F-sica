#!/usr/bin/env python3
"""
Plantilla para verificar que una cantidad se conserva a lo largo de una órbita integrada
numéricamente (ej. el vector de Poincaré J_vec = L_vec - q*Q*r_hat, o K^2), usando las
velocidades EXACTAS del estado del integrador ODE (dense_output=True) en vez de diferencias
finitas sobre el array de posiciones guardado.

Diferencias finitas sobre posiciones guardadas: error típico ~1e-4.
Velocidades exactas del integrador: error típico ~1e-7.
Esa diferencia de ~3 órdenes de magnitud puede ser la diferencia entre una verificación
convincente y una que genera dudas razonables -- por eso esta plantilla usa siempre la
segunda vía.
"""
import numpy as np
from scipy.integrate import solve_ivp


def rhs(tau, state, params):
    """Sistema de primer orden [r, theta, phi, rdot, thetadot, phidot] -> derivadas.
    Reemplazar por las ecuaciones reales del proyecto (r'' = -Veff'(r)/2, theta'' vía
    Euler-Lagrange, phi' = J_HJ/r^2 o la forma que corresponda al caso concreto)."""
    r, theta, phi, rdot, thetadot, phidot = state
    raise NotImplementedError("Definir las ecuaciones de movimiento concretas acá.")


def conserved_quantity(state, params):
    """Reemplazar por la cantidad que se quiere verificar como conservada, evaluada con el
    estado EXACTO (posiciones y velocidades) devuelto por el integrador -- no por diferencias
    finitas sobre un array de posiciones guardado aparte."""
    raise NotImplementedError("Definir la cantidad conservada concreta acá.")


def verify(y0, tau_span, params, n_check=2000, tol=1e-6):
    sol = solve_ivp(
        rhs, tau_span, y0, args=(params,),
        dense_output=True, rtol=1e-11, atol=1e-13, method="RK45",
    )
    if not sol.success:
        print(f"Integración falló: {sol.message}")
        return

    taus = np.linspace(tau_span[0], tau_span[1], n_check)
    states = sol.sol(taus)  # (6, n_check) -- posiciones Y velocidades exactas del integrador

    values = []
    for i in range(n_check):
        state_i = states[:, i]
        values.append(conserved_quantity(state_i, params))
    values = np.array(values)

    ref = values[0]
    max_dev = np.max(np.abs(values - ref))
    status = "OK" if max_dev < tol else "FALLA"
    print(f"[{status}] Desviación máxima de la cantidad conservada a lo largo de {n_check} "
          f"puntos: {max_dev:.3e} (tolerancia {tol:.0e})")
    print("Nota: evaluado con las velocidades exactas del estado del integrador "
          "(dense_output), no con diferencias finitas sobre posiciones guardadas.")


if __name__ == "__main__":
    print(__doc__)
    print("Definir rhs(), conserved_quantity() y llamar a verify() con los parámetros del "
          "caso concreto antes de correr este script.")
