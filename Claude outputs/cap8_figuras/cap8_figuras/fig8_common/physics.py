"""
Fórmulas del Capítulo 8 ("Observables y pruebas astrofísicas"), tal como aparecen
en capitulo8.tex y ya verificadas numérica/simbólicamente en la revisión de
consistencia matemática del 15-09-2026 (ver verify6..verify10b en el scratchpad
de esa sesión, y el reporte revision_tesina_15sep2026.pdf):

  - R''(r0), Omega_phi, Omega_r, Delta_phi  -> verify6_cap8_precession.py (PASS, simbólico)
  - cadena completa de Ferrari (E,T,G,eta2,eta3,Lambda,alpha,beta,xi,raices)
      -> verify8_cap8_quartic_full.py (PASS, numpy.roots, multiples regímenes)
      -> verify9_cap8_explicit_ETG.py (PASS, formulas largas vs formulas cortas, <1e-13)
  - delta_phi (integral elíptica F(psi,k))
      -> verify10b_deflection_fixed_integration.py (PASS, cuadratura regularizada, ~1e-6)

Restricción de todo el capítulo: Q_m=0 (BH puramente eléctrico), K=J, movimiento
ecuatorial exacto (theta=pi/2) para cualquier q. Se escribe Q == Qe.
"""
import numpy as np
from scipy import special
from scipy.integrate import solve_ivp

# ---------------------------------------------------------------------------
# Sección 8.1-8.2: órbitas casi-circulares y precesión del periastro
# ---------------------------------------------------------------------------

def B(r, M, Q, gamma):
    return 1 - 2 * M / r + Q**2 / r**2 - gamma * r


def horizons(M, Q, gamma):
    """r^2 B(r)=0 es cúbica con gamma != 0 (no usar la fórmula cuadrática de RN puro)."""
    roots = np.roots([-gamma, 1.0, -2 * M, Q**2])
    real_roots = np.sort(roots[np.isreal(roots)].real)
    return real_roots


def R_radial(r, E, J, q, Q, M, gamma, m=1.0):
    """R(r) = (E-qQ/r)^2 - B(r)(m^2+J^2/r^2), ecuación (8.2)."""
    return (E - q * Q / r) ** 2 - B(r, M, Q, gamma) * (m**2 + J**2 / r**2)


def V_plus(r, J, q, Q, M, gamma, m=1.0):
    """Potencial efectivo V_+(r) = qQ/r + sqrt(B(r)(m^2+J^2/r^2))."""
    return q * Q / r + np.sqrt(np.clip(B(r, M, Q, gamma) * (m**2 + J**2 / r**2), 0, None))


def Rpp(r0, E, J, q, Q, M, gamma, m=1.0):
    """R''(r0), ecuación boxed de capitulo8.tex (8.5)."""
    return (
        2 * (2 * M * m**2 - 2 * E * q * Q + gamma * J**2) / r0**3
        + 6 * (q**2 * Q**2 - J**2 - Q**2 * m**2) / r0**4
        + 24 * M * J**2 / r0**5
        - 20 * Q**2 * J**2 / r0**6
    )


def find_circular_orbits(J, q, Q, M, gamma, m=1.0, r_min=1e-3, r_max=200.0, n=20000):
    """Busca r0 tales que R(r0)=0 y R'(r0)=0 simultáneamente, es decir extremos de
    V_+(r) con E0=V_+(r0). Escanea V_+'(r) por cambios de signo (offset robusto)."""
    r_grid = np.linspace(r_min, r_max, n)
    Vp = V_plus(r_grid, J, q, Q, M, gamma, m)
    dV = np.gradient(Vp, r_grid)
    roots = []
    for i in range(len(r_grid) - 1):
        if dV[i] == 0:
            continue
        if dV[i] * dV[i + 1] < 0:
            # bisección simple sobre dV
            a, b_ = r_grid[i], r_grid[i + 1]
            for _ in range(60):
                c = 0.5 * (a + b_)
                dVc = (V_plus(c + 1e-6, J, q, Q, M, gamma, m) - V_plus(c - 1e-6, J, q, Q, M, gamma, m)) / 2e-6
                dVa = (V_plus(a + 1e-6, J, q, Q, M, gamma, m) - V_plus(a - 1e-6, J, q, Q, M, gamma, m)) / 2e-6
                if dVa * dVc <= 0:
                    b_ = c
                else:
                    a = c
            roots.append(0.5 * (a + b_))
    return np.array(roots)


def Omega_phi(r0, E0, J, q, Q, M, gamma):
    return J * B(r0, M, Q, gamma) / (r0**2 * (E0 - q * Q / r0))


def Omega_r(r0, E0, J, q, Q, M, gamma, m=1.0):
    val = -0.5 * Rpp(r0, E0, J, q, Q, M, gamma, m)
    return B(r0, M, Q, gamma) / (E0 - q * Q / r0) * np.sqrt(np.clip(val, 0, None))


def delta_phi_precesion(r0, J, q, Q, M, gamma, m=1.0, E0=None):
    """Ecuación boxed (8.7): Delta_phi = 2 pi (J/(r0^2 sqrt(-R''(r0)/2)) - 1).

    R''(r0) depende de E0 a través del término -2*E*q*Q (ver Rpp arriba), así que
    E0 solo puede omitirse cuando q=0 (caso usado en las Figuras 1-3 de este
    capítulo); si q!=0 se debe pasar E0=V_plus(r0,...) explícitamente o el
    resultado será incorrecto."""
    if E0 is None:
        if q != 0:
            raise ValueError("delta_phi_precesion: con q!=0 hay que pasar E0 explícitamente "
                              "(E0=V_plus(r0,J,q,Q,M,gamma)) -- R''(r0) depende de E0 via -2EqQ")
        E0 = 0.0
    val = -Rpp(r0, E0, J, q, Q, M, gamma, m) / 2
    return 2 * np.pi * (J / (r0**2 * np.sqrt(val)) - 1)


# ---------------------------------------------------------------------------
# Sección 8.3: deflexión de una partícula ultrarelativista (m->0)
# ---------------------------------------------------------------------------

def quartic_coeffs_c(b, E, J, q, Q, gamma, M):
    c3 = b**2 * (gamma - 2 * E * q * Q / J**2)
    c2 = -b**2 * (1 - q**2 * Q**2 / J**2)
    c1 = 2 * M * b**2
    c0 = -Q**2 * b**2
    return c3, c2, c1, c0


def ferrari_roots(b, E, J, q, Q, gamma, M, check_real=True, tol=1e-7):
    """Cadena completa de Ferrari de capitulo8.tex: devuelve (rD, rF, rf, r4, k2, sin2psi)
    ordenadas rD>rF>rf>r4, junto con los parámetros de la integral elíptica.

    Válida solo en el régimen de dispersión (b>b_C, |Lambda|<1, 4 raíces reales). Si
    check_real=True, lanza ValueError cuando las raíces resultan complejas (b<=b_C,
    régimen de captura) en vez de descartar la parte imaginaria silenciosamente."""
    c3, c2, c1, c0 = quartic_coeffs_c(b, E, J, q, Q, gamma, M)

    Ecal = c2 - 3 * c3**2 / 8
    Tcal = c1 - c2 * c3 / 2 + c3**3 / 8
    Gcal = c0 - c1 * c3 / 4 + c2 * c3**2 / 16 - 3 * c3**4 / 256

    eta2 = Ecal**2 / 48 + Gcal / 4
    eta3 = Ecal**3 / 864 + Tcal**2 / 64 - Ecal * Gcal / 24

    Lambda = 1.5 * eta3 * np.sqrt(3 / eta2**3 + 0j)
    Lambda = Lambda.real if abs(Lambda.imag) < 1e-9 else Lambda

    if abs(Lambda) >= 1:
        U = 2 * np.sqrt(eta2 / 3) * np.cosh(np.arccosh(complex(Lambda)) / 3)
    else:
        U = 2 * np.sqrt(eta2 / 3) * np.cos(np.arccos(Lambda) / 3)
    U = U.real if np.iscomplexobj(U) else U

    alpha = np.sqrt(complex(U - Ecal / 6))
    beta = 2 * alpha**2 + Ecal / 2 + Tcal / (4 * alpha)
    xi = 2 * alpha**2 + Ecal / 2 - Tcal / (4 * alpha)

    x1 = alpha + np.sqrt(alpha**2 - beta)
    x2 = alpha - np.sqrt(alpha**2 - beta)
    x3 = -alpha + np.sqrt(alpha**2 - xi)
    x4 = -alpha - np.sqrt(alpha**2 - xi)

    xs = np.array([x1, x2, x3, x4])
    max_imag = np.max(np.abs(xs.imag))
    if check_real and max_imag > tol:
        raise ValueError(f"raices complejas (max|Im|={max_imag:.3e}) -- probablemente b<=b_C "
                          f"(regimen de captura), fuera del dominio de esta formula")
    rs = np.sort(xs.real - c3 / 4)[::-1]
    rD, rF, rf, r4 = rs

    k2 = (rF - rf) * (rD - r4) / ((rF - r4) * (rD - rf))
    sin2psi = (rF - r4) / (rD - r4)
    return rD, rF, rf, r4, k2, sin2psi


def max_imag_part(b, E, J, q, Q, gamma, M):
    """Máxima parte imaginaria de las 4 raices x_j (sin proyectar) -- >~0 marca el
    regimen de captura (b<=b_C)."""
    c3, c2, c1, c0 = quartic_coeffs_c(b, E, J, q, Q, gamma, M)
    Ecal = c2 - 3 * c3**2 / 8
    Tcal = c1 - c2 * c3 / 2 + c3**3 / 8
    Gcal = c0 - c1 * c3 / 4 + c2 * c3**2 / 16 - 3 * c3**4 / 256
    eta2 = Ecal**2 / 48 + Gcal / 4
    eta3 = Ecal**3 / 864 + Tcal**2 / 64 - Ecal * Gcal / 24
    Lambda = 1.5 * eta3 * np.sqrt(3 / eta2**3 + 0j)
    Lambda = Lambda.real if abs(Lambda.imag) < 1e-9 else Lambda
    if abs(Lambda) >= 1:
        U = 2 * np.sqrt(eta2 / 3) * np.cosh(np.arccosh(complex(Lambda)) / 3)
    else:
        U = 2 * np.sqrt(eta2 / 3) * np.cos(np.arccos(Lambda) / 3)
    U = U.real if np.iscomplexobj(U) else U
    alpha = np.sqrt(complex(U - Ecal / 6))
    beta = 2 * alpha**2 + Ecal / 2 + Tcal / (4 * alpha)
    xi = 2 * alpha**2 + Ecal / 2 - Tcal / (4 * alpha)
    xs = np.array([alpha + np.sqrt(alpha**2 - beta), alpha - np.sqrt(alpha**2 - beta),
                   -alpha + np.sqrt(alpha**2 - xi), -alpha - np.sqrt(alpha**2 - xi)])
    return np.max(np.abs(xs.imag))


def find_bC(E, J_over_b, q, Q, gamma, M, b_lo=0.5, b_hi=100.0, n=4000):
    """Encuentra b_C por escaneo+bisección: el borde entre 4 raices reales (b>b_C) y
    raices complejas (b<=b_C). J_over_b es la razon J/b=E (constante, ya que b=J/E)."""
    bs = np.linspace(b_hi, b_lo, n)  # de mayor a menor
    prev_b = bs[0]
    prev_imag = max_imag_part(prev_b, E, prev_b * E, q, Q, gamma, M)
    for bv in bs[1:]:
        Jv = bv * E
        imagv = max_imag_part(bv, E, Jv, q, Q, gamma, M)
        if (prev_imag <= 1e-8) and (imagv > 1e-8):
            # bisección entre prev_b (real) y bv (complejo)
            lo, hi = bv, prev_b
            for _ in range(80):
                mid = 0.5 * (lo + hi)
                imag_mid = max_imag_part(mid, E, mid * E, q, Q, gamma, M)
                if imag_mid > 1e-8:
                    lo = mid
                else:
                    hi = mid
            return hi
        prev_b, prev_imag = bv, imagv
    raise RuntimeError("no se encontro b_C en el rango escaneado")


def deflection_angle(b, E, J, q, Q, gamma, M):
    """Ecuación boxed (8.def): delta_phi = 4b/sqrt((rD-rf)(rF-r4)) F(psi,k) - pi."""
    rD, rF, rf, r4, k2, sin2psi = ferrari_roots(b, E, J, q, Q, gamma, M)
    psi = np.arcsin(np.sqrt(np.clip(sin2psi, 0, 1)))
    F = special.ellipkinc(psi, k2)  # scipy usa parametro m=k^2
    return 4 * b / np.sqrt((rD - rf) * (rF - r4)) * F - np.pi, (rD, rF, rf, r4)


def P4(r, b, E, J, q, Q, gamma, M):
    c3, c2, c1, c0 = quartic_coeffs_c(b, E, J, q, Q, gamma, M)
    return r**4 + c3 * r**3 + c2 * r**2 + c1 * r + c0


# ---------------------------------------------------------------------------
# Integración robusta de órbitas (patrón de 2do orden del proyecto: evita el
# signo indefinido de sqrt en los puntos de retorno -- ver
# scripts/orbit_integration_template.py de la skill thesis-figure-generator).
# ---------------------------------------------------------------------------

def _Rp_num(r, E, J, q, Q, M, gamma, m=1.0, h=1e-6):
    return (R_radial(r + h, E, J, q, Q, M, gamma, m) - R_radial(r - h, E, J, q, Q, M, gamma, m)) / (2 * h)


def integrate_massive_orbit(r_start, E, J, q, Q, M, gamma, lam_span, m=1.0, n_eval=4000):
    """Órbita ecuatorial masiva: r''=R'(r)/2 (de rdot^2=R(r)), phi'=J/r^2.
    r_start debe ser un punto de retorno real (R(r_start)~0) para partir con r'=0."""
    def rhs(lam, state):
        r, phi = state[0], state[1]
        rdot = state[2]
        rddot = 0.5 * _Rp_num(r, E, J, q, Q, M, gamma, m)
        phidot = J / r**2
        return [rdot, phidot, rddot]

    y0 = [r_start, 0.0, 0.0]
    lam_eval = np.linspace(*lam_span, n_eval)
    sol = solve_ivp(rhs, lam_span, y0, t_eval=lam_eval, rtol=1e-11, atol=1e-13, method="RK45")
    return sol


def _dRHS_du(u, b, E, J, q, Q, gamma, M):
    """Derivada analítica de RHS(u)=-Q^2 u^4+2M u^3+(q^2Q^2/J^2-1)u^2+(gamma-2EqQ/J^2)u+1/b^2."""
    return (
        -4 * Q**2 * u**3
        + 6 * M * u**2
        + 2 * (q**2 * Q**2 / J**2 - 1) * u
        + (gamma - 2 * E * q * Q / J**2)
    )


def integrate_photon_trajectory(b, E, J, q, Q, gamma, M, phi_max=6.0, n_eval=4000, u_start=1e-6):
    """Trayectoria de un fotón/partícula ultrarelativista cargada desde r~infinito hasta el
    punto de retorno u=1/r_D: u''=0.5 dRHS/du (forma de 2do orden, robusta en el punto de
    retorno, evita el signo indefinido de sqrt(RHS(u)) justo ahi). Se detiene con un evento
    terminal en du/dphi=0 (el punto de retorno mismo), independientemente de phi_max (que solo
    acota el rango de integracion por seguridad)."""
    def rhs(phi, state):
        u, udot = state
        uddot = 0.5 * _dRHS_du(u, b, E, J, q, Q, gamma, M)
        return [udot, uddot]

    def turning_point(phi, state):
        return state[1]  # du/dphi = 0 en el punto de retorno
    turning_point.terminal = True
    turning_point.direction = -1  # udot pasa de + a - en el retorno

    y0 = [u_start, 1.0 / b]  # du/dphi(0) ~ +1/b (entrando, r decreciendo; RHS(u_start)~1/b^2)
    phi_eval = np.linspace(0, phi_max, n_eval)
    sol = solve_ivp(rhs, [0, phi_max], y0, t_eval=phi_eval, events=turning_point,
                     rtol=1e-12, atol=1e-14, method="DOP853", dense_output=True)
    return sol
