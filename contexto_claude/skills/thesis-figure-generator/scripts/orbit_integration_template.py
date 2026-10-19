#!/usr/bin/env python3
"""
Plantilla de integración de órbitas para figuras de la tesina (agujero negro magnéticamente
cargado con quintaesencia), con el patrón robusto ya validado en el proyecto:

  - Radial de 2do orden: r'' = -Veff'(r)/2 (no r' = +-sqrt(...), que tiene signo indefinido
    en los puntos de retorno).
  - Angular theta directamente de Euler-Lagrange (no de derivar r^4 thetadot^2 = Theta(theta),
    que exige dividir por thetadot y es singular en los puntos de retorno angulares).
  - Evento de corte antes de cruzar r_++ (mas alla, Veff -> -infinito por el termino -gamma*r,
    la dinamica diverge genuinamente, no es un bug).

Parametros por defecto de la tesina (usar salvo pedido explicito de otros valores):
  m=1, M=1, q=0.5, gamma=0.05, Q=0.8, Qe=0.48, Qm=0.64
"""
import numpy as np
from scipy.integrate import solve_ivp

# --- Parametros por defecto de la tesina ---
M_DEFAULT = 1.0
Q_DEFAULT = 0.8
GAMMA_DEFAULT = 0.05
m_DEFAULT = 1.0
q_DEFAULT = 0.5
Qe_DEFAULT = 0.48
Qm_DEFAULT = 0.64  # Qe**2 + Qm**2 == Q**2


def B(r, M=M_DEFAULT, Q=Q_DEFAULT, gamma=GAMMA_DEFAULT):
    return 1 - 2 * M / r + Q**2 / r**2 - gamma * r


def horizons(M=M_DEFAULT, Q=Q_DEFAULT, gamma=GAMMA_DEFAULT):
    """r^2 B(r) = 0 es cubica con gamma != 0 -- usar numpy.roots, NO la formula cuadratica
    de Reissner-Nordstrom puro (que ignora el termino -gamma*r)."""
    coeffs = [-gamma, 1.0, -2 * M, Q**2]
    roots = np.roots(coeffs)
    real_roots = np.sort(roots[np.isreal(roots)].real)
    return real_roots  # tipicamente [r_-, r_+, r_++]


def V_eff(r, K, m=m_DEFAULT, M=M_DEFAULT, Q=Q_DEFAULT, gamma=GAMMA_DEFAULT):
    """Potencial efectivo radial. Ajustar si el caso concreto agrega terminos de carga
    electrica (caso dionico: V+(r) = q*Qe/r + sqrt(B(r)*(m^2+K^2/r^2)), u otra forma segun
    la convencion de signo de A_t vigente en el documento -- ver referencia de convenciones)."""
    b = B(r, M, Q, gamma)
    return b * (m**2 + K**2 / r**2)


def V_eff_prime(r, K, m=m_DEFAULT, M=M_DEFAULT, Q=Q_DEFAULT, gamma=GAMMA_DEFAULT, h=1e-6):
    """Derivada numerica centrada -- reemplazar por la forma cerrada si ya esta derivada y
    verificada (ver skill cross-verification antes de usar una forma cerrada nueva)."""
    return (V_eff(r + h, K, m, M, Q, gamma) - V_eff(r - h, K, m, M, Q, gamma)) / (2 * h)


def rhs_radial_angular(tau, state, K, J_HJ, q=q_DEFAULT, Q=Q_DEFAULT,
                        m=m_DEFAULT, M=M_DEFAULT, gamma=GAMMA_DEFAULT):
    """Estado: [r, theta, phi, rdot, thetadot]. phi se obtiene aparte (phidot = J/(r^2 sin^2 theta)
    tipicamente, o via la forma que corresponda al caso concreto -- ajustar segun el documento).

    r'' y theta'' de 2do orden, siguiendo el patron robusto del proyecto."""
    r, theta, phi, rdot, thetadot = state

    rddot = -0.5 * V_eff_prime(r, K, m, M, Q, gamma)

    # phidot: ajustar segun el caso (gauge de Dirac A_phi = Q(1-cos theta), etc.)
    phidot = J_HJ / (r**2 * np.sin(theta)**2) if np.sin(theta) != 0 else 0.0

    # theta'' directamente de Euler-Lagrange (NO derivar r^4 thetadot^2 = Theta(theta)):
    # d/dtau (r^2 thetadot) = r^2 sin(theta) cos(theta) phidot^2 + q*Q*sin(theta)*phidot
    thetaddot = (
        np.sin(theta) * np.cos(theta) * phidot**2
        + q * Q * np.sin(theta) * phidot / r**2
        - 2 * rdot * thetadot / r
    )

    return [rdot, thetadot, phidot, rddot, thetaddot]


def make_stop_before_rpp_event(r_pp, margin=0.9):
    """Evento de parada antes de cruzar r_++ (donde la dinamica diverge genuinamente)."""
    def event(tau, state, *args, **kwargs):
        return state[0] - margin * r_pp
    event.terminal = True
    event.direction = 1
    return event


def integrate_orbit(r0, theta0, phi0, rdot0, thetadot0, K, J_HJ, tau_span,
                     q=q_DEFAULT, Q=Q_DEFAULT, m=m_DEFAULT, M=M_DEFAULT, gamma=GAMMA_DEFAULT,
                     n_eval=5000):
    r_minus, r_plus, r_pp = horizons(M, Q, gamma)
    event = make_stop_before_rpp_event(r_pp)

    y0 = [r0, theta0, phi0, rdot0, thetadot0]
    tau_eval = np.linspace(*tau_span, n_eval)

    sol = solve_ivp(
        rhs_radial_angular, tau_span, y0,
        args=(K, J_HJ, q, Q, m, M, gamma),
        t_eval=tau_eval, events=event,
        rtol=1e-10, atol=1e-12, method="RK45",
    )
    return sol, (r_minus, r_plus, r_pp)


if __name__ == "__main__":
    # Ejemplo minimo con parametros por defecto -- adaptar E, K, J_HJ y condiciones iniciales
    # al caso concreto que se quiera graficar.
    r_minus, r_plus, r_pp = horizons()
    print(f"Horizontes (defaults de la tesina): r-={r_minus:.6f}, r+={r_plus:.6f}, "
          f"r++={r_pp:.6f}")
