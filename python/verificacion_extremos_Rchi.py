"""
Verificacion numerica (precision de maquina) de las formulas cerradas para
los casos extremos de B(r) = 1 - 2M/r + Q^2/r^2 - gamma r, reescritas en la
notacion adimensional R = r/r_gamma, r_gamma = 1/(3 gamma), usada en el
paper de Villanueva et al. (seccion de "extreme BH").

Se contrastan tres resultados cerrados, todos derivados a mano en
villanueva_extremos_Rchi.tex a partir de:
  P(r) = gamma r^3 - r^2 + 2M r - Q^2 = 0        (horizontes)
  P(r_e) = 0, P'(r_e) = 0                         (condicion de extremo)

1) Q fijo (rama exterior, r_+ = r_++):
      s = sqrt(4-3q^2), q = Q/M
      gamma_ext(Q) = 2(1+s) / (3 M (2+s)^2)
      chi = s/(2+s)
      R_+ = R_++ = 1+chi ,  R_- = 1-2chi

2) gamma fijo (rama interior, r_- = r_+):
      chi = sqrt(1 - 6 gamma M)
      Q_ext(gamma)^2 = (r_gamma^2/3)(1-chi)^2(1+2chi),  r_gamma = 1/(3 gamma)
      R_- = R_+ = 1-chi ,  R_++ = 1+2chi

3) caso critico (triple degeneracion, chi=0):
      gamma_c = 1/(6M) ,  Q_c = 2M/sqrt(3)
      R_- = R_+ = R_++ = 1   (rellena el hueco "Q = ___" del paper)

Cada resultado se verifica de dos formas independientes:
  (a) sustitucion directa en P(r_e), P'(r_e) (debe anularse a ~1e-14)
  (b) comparacion contra los valores YA reportados y verificados en
      agujeros_extremos.tex (parametros de referencia M=1,Q=0.8,gamma=0.05)
"""
import numpy as np


def P(r, M, Q, gamma):
    return gamma * r**3 - r**2 + 2 * M * r - Q**2


def Pp(r, M, Q, gamma):
    return 3 * gamma * r**2 - 2 * r + 2 * M


def caso_fijo_Q(M, Q):
    q = Q / M
    s = np.sqrt(4 - 3 * q**2)
    gamma_ext = 2 * (1 + s) / (3 * M * (2 + s) ** 2)
    chi = s / (2 + s)
    r_gamma = 1 / (3 * gamma_ext)
    return gamma_ext, chi, r_gamma


def caso_fijo_gamma(M, gamma):
    chi = np.sqrt(1 - 6 * gamma * M)
    r_gamma = 1 / (3 * gamma)
    Q_ext = r_gamma * np.sqrt((1 - chi) ** 2 * (1 + 2 * chi) / 3)
    return chi, r_gamma, Q_ext


def caso_critico(M):
    return 1 / (6 * M), 2 * M / np.sqrt(3)


TOL = 1e-10

if __name__ == "__main__":
    print("=" * 72)
    print("1) Q fijo -> rama exterior: verificacion de gamma_ext(Q), chi(q)")
    print("=" * 72)
    for M, Q in [(1.0, 0.8), (1.0, 0.3), (2.0, 1.5), (0.5, 0.2)]:
        gamma_ext, chi, r_gamma = caso_fijo_Q(M, Q)
        r_e = r_gamma * (1 + chi)  # R_+ = R_++ = 1+chi
        errP, errPp = abs(P(r_e, M, Q, gamma_ext)), abs(Pp(r_e, M, Q, gamma_ext))
        assert errP < TOL and errPp < TOL, (M, Q, errP, errPp)
        print(f"  M={M}, Q={Q}: gamma_ext={gamma_ext:.6f}, chi={chi:.6f} "
              f"| |P(r_e)|={errP:.1e}, |P'(r_e)|={errPp:.1e}  OK")

    print()
    print("=" * 72)
    print("2) gamma fijo -> rama interior: verificacion de Q_ext(gamma), chi(gamma)")
    print("=" * 72)
    for M, gamma in [(1.0, 0.05), (1.0, 0.10), (2.0, 0.02), (0.5, 0.3)]:
        chi, r_gamma, Q_ext = caso_fijo_gamma(M, gamma)
        r_e = r_gamma * (1 - chi)  # R_- = R_+ = 1-chi
        errP, errPp = abs(P(r_e, M, Q_ext, gamma)), abs(Pp(r_e, M, Q_ext, gamma))
        assert errP < TOL and errPp < TOL, (M, gamma, errP, errPp)
        print(f"  M={M}, gamma={gamma}: Q_ext={Q_ext:.6f}, chi={chi:.6f} "
              f"| |P(r_e)|={errP:.1e}, |P'(r_e)|={errPp:.1e}  OK")

    print()
    print("=" * 72)
    print("3) Caso critico: gamma_c=1/(6M), Q_c=2M/sqrt(3) -> R_-=R_+=R_++=1")
    print("=" * 72)
    for M in [1.0, 2.0, 0.5]:
        gamma_c, Q_c = caso_critico(M)
        r_gamma_c = 1 / (3 * gamma_c)
        errP, errPp = abs(P(r_gamma_c, M, Q_c, gamma_c)), abs(Pp(r_gamma_c, M, Q_c, gamma_c))
        # triple root also means P''(r_gamma_c) must vanish
        Ppp = 6 * gamma_c * r_gamma_c - 2
        assert errP < TOL and errPp < TOL and abs(Ppp) < TOL, (M, errP, errPp, Ppp)
        print(f"  M={M}: gamma_c={gamma_c:.6f}, Q_c={Q_c:.6f}, r_gamma_c={r_gamma_c:.6f} "
              f"| |P|={errP:.1e}, |P'|={errPp:.1e}, |P''|={abs(Ppp):.1e}  OK "
              f"(P''=0 confirma raiz TRIPLE)")

    print()
    print("=" * 72)
    print("4) Consistencia cruzada con agujeros_extremos.tex (M=1,Q=0.8,gamma=0.05)")
    print("=" * 72)
    gamma_ext, chi, r_gamma = caso_fijo_Q(1.0, 0.8)
    print(f"  gamma_ext,exterior(Q=0.8) = {gamma_ext:.6f}  (esperado 0.137409)")
    chi2, r_gamma2, Q_ext2 = caso_fijo_gamma(1.0, 0.05)
    print(f"  Q_ext,interior(gamma=0.05) = {Q_ext2:.6f}  (esperado 1.027936)")
    gamma_c, Q_c = caso_critico(1.0)
    print(f"  gamma_max = {gamma_c:.6f} (esperado 1/6=0.166667), "
          f"Q_critico = {Q_c:.6f} (esperado 2/sqrt3=1.154701)")
    print()
    print("Todas las formulas cerradas verificadas a precision de maquina.")
