"""
Verificacion simbolica + numerica de los 4 limites del Apendice A.2
(q->0, gamma->0, Q->0, m->0) para la tesina de Mauro Jelvez.

Todas las ecuaciones se citan con su numero exacto del PDF
Tesina_Mauro_Jelvez__Copy_asasa_2.pdf (Cap. 3,5,6,7).
"""
import sympy as sp

# ---------------------------------------------------------------
# Simbolos
# ---------------------------------------------------------------
r, M, Qm, Qe, gamma, m, q, K, E, J, lam, theta, phi = sp.symbols(
    'r M Q_m Q_e gamma m q K E J lambda theta phi', real=True)
Q2 = Qe**2 + Qm**2

B = 1 - 2*M/r + Q2/r**2 - gamma*r  # (2.32)

# ---------------------------------------------------------------
# 1) Polinomio radial general P5(r), coeficientes (7.73)-(7.78)
# ---------------------------------------------------------------
a0 = -K**2*Q2
a1 = 2*M*K**2
a2 = q**2*Qe**2 - m**2*Q2 - K**2
a3 = 2*m**2*M + K**2*gamma - 2*E*q*Qe
a4 = E**2 - m**2
a5 = m**2*gamma
P5 = a5*r**5 + a4*r**4 + a3*r**3 + a2*r**2 + a1*r + a0

# chequeo cruzado: P5 debe coincidir con la expansion directa de (7.2)-(7.4)
P5_directo = sp.expand(r**4*(E - q*Qe/r)**2 - m**2*r**4*B - K**2*r**2*B)
assert sp.simplify(sp.expand(P5) - P5_directo) == 0
print("[OK] P5(r) coincide con la expansion directa r^4(E-qQe/r)^2 - m^2 r^4 B - K^2 r^2 B")

# ---------------------------------------------------------------
# LIMITE 1: q -> 0 (particula neutra)
# ---------------------------------------------------------------
P5_qneutro = P5.subs(q, 0)
P5_qneutro_esperado = (m**2*gamma*r**5 + (E**2-m**2)*r**4
                        + (2*m**2*M+K**2*gamma)*r**3
                        - (m**2*Q2+K**2)*r**2 + 2*M*K**2*r - K**2*Q2)
assert sp.simplify(P5_qneutro - P5_qneutro_esperado) == 0
print("[OK] q->0: P5 coincide con el polinomio neutro documentado en memoria de proyecto")

# Potencial V_pm (3.21) con q->0
Vpm_general = q*Qe/r + sp.sqrt(B*(m**2+K**2/r**2))
Vpm_qneutro = Vpm_general.subs(q, 0)
assert sp.simplify(Vpm_qneutro - sp.sqrt(B*(m**2+K**2/r**2))) == 0
print("[OK] q->0: V_+(r) -> sqrt(B(r)(m^2+K^2/r^2))  (potencial geodesico neutro estandar)")

# Theta(theta) (3.24) con q->0, K=J (identificacion natural, eq. 3.26)
Theta_general = K**2 - (1/sp.sin(theta)**2)*(J+q*Qm*sp.cos(theta))**2
Theta_qneutro = Theta_general.subs(q, 0).subs(K, J)
Theta_qneutro_simpl = sp.simplify(Theta_qneutro)
Theta_esperado = -J**2/sp.tan(theta)**2
assert sp.simplify(Theta_qneutro_simpl - Theta_esperado) == 0
print("[OK] q->0,K=J: Theta(theta) -> -J^2 cot^2(theta)   (eq. 3.26)")

# theta_c, J (cono de Poincare) con q->0
Jcal = sp.sqrt(K**2+q**2*Qm**2)
costhetac = -q*Qm/Jcal
assert sp.limit(costhetac, q, 0) == 0
print("[OK] q->0: cos(theta_c)->0  => theta_c -> pi/2 (plano ecuatorial)")

# phi(lambda) cerrada (6.14): verificar q->0 da phi-phi0 = J(lambda-lambda0)
# usamos forma reducida (6.9)-(6.10): dphi/dlambda = (1/2)(J+qQm)/(alpha_- - Acos psi)
#                                                    + (1/2)(J-qQm)/(alpha_+ + Acos psi)
alpha_m, alpha_p, A, psi = sp.symbols('alpha_m alpha_p A psi', real=True)
dphi_dlambda = ((J+q*Qm)/(2*(alpha_m - A*sp.cos(psi)))
                 + (J-q*Qm)/(2*(alpha_p + A*sp.cos(psi))))
# con q=0: alpha_-=alpha_+=1, A=0, y psi=Jcal*(lambda-lambda0) con Jcal->K->J
dphi_dlambda_qneutro = dphi_dlambda.subs({q:0, alpha_m:1, alpha_p:1, A:0})
assert sp.simplify(dphi_dlambda_qneutro - J) == 0
print("[OK] q->0: dphi/dlambda -> J (constante) => phi(lambda)-phi(lambda0) = J(lambda-lambda0)")

print()
# ---------------------------------------------------------------
# LIMITE 2: gamma -> 0 (sin quintaesencia) => grado 5 -> grado 4
# ---------------------------------------------------------------
P5_g0 = sp.expand(P5.subs(gamma, 0))
a5_g0 = P5_g0.coeff(r, 5)
assert a5_g0 == 0
print("[OK] gamma->0: a5 = m^2 gamma -> 0, P5 degenera a P4 (grado 4)")

P4_gamma0 = sp.Poly(P5_g0, r)
print("     P4(r)|_{gamma=0} =", P4_gamma0.as_expr())

# Comparacion con Pugliese-Quevedo-Ruffini 2011, ec. (7): V_pm = eps Q/r +- sqrt((1+L^2/r^2)(1-2M/r+Q^2/r^2))
# con m=1 (mu=1), eps=q, L=K, Q=Qe (PQR es electrico puro): debe coincidir con (3.21)/(7.1) sin gamma
Vpm_gamma0 = Vpm_general.subs(gamma, 0)
Vpm_PQR = q*Qe/r + sp.sqrt((1+K**2/r**2)*(1-2*M/r+Qe**2/r**2))
diff_PQR = sp.simplify((Vpm_gamma0.subs(m,1).subs(Qm,0)) - Vpm_PQR)
assert diff_PQR == 0
print("[OK] gamma->0, m=1, Qm=0: V_+(r) coincide EXACTAMENTE con la ec. (7) de Pugliese-Quevedo-Ruffini 2011")

print()
# ---------------------------------------------------------------
# LIMITE 3: Q -> 0 (y opcionalmente gamma->0) => Schwarzschild
# ---------------------------------------------------------------
B_Q0 = B.subs(Qe,0).subs(Qm,0)
assert sp.simplify(B_Q0 - (1-2*M/r-gamma*r)) == 0
print("[OK] Q->0: B(r) -> 1-2M/r-gamma r  (Schwarzschild-quintaesencia)")

B_Q0_g0 = B_Q0.subs(gamma,0)
assert sp.simplify(B_Q0_g0 - (1-2*M/r)) == 0
print("[OK] Q->0,gamma->0: B(r) -> 1-2M/r  (Schwarzschild puro)")

# radial: rdot^2 = (E-qQe/r)^2 - B(m^2+K^2/r^2); con q=0 (necesario si Qe->0 fisicamente, pero
# tomamos el limite formal Q->0 con q generico: el termino qQe/r ya se anula porque Qe->0)
rdot2_general = (E - q*Qe/r)**2 - B*(m**2+K**2/r**2)
rdot2_Q0 = rdot2_general.subs(Qe,0).subs(Qm,0).subs(gamma,0)
rdot2_Schw = sp.expand(E**2 - (1-2*M/r)*(m**2+K**2/r**2))
assert sp.simplify(sp.expand(rdot2_Q0) - rdot2_Schw) == 0
print("[OK] Q->0,gamma->0: rdot^2 -> E^2-(1-2M/r)(m^2+K^2/r^2)  (Chandrasekhar 1983 / MTW, geodesica de Schwarzschild)")

print()
# ---------------------------------------------------------------
# LIMITE 4: m -> 0 (caso fotonico), comparacion con eq. (7.35)
# ---------------------------------------------------------------
b = sp.symbols('b', positive=True)  # b=K/E
P5_m0 = sp.expand(P5.subs(m,0))
P5_m0_over_E2 = sp.expand(sp.simplify(P5_m0/E**2))
# sustituir K=bE
P5_m0_b = sp.expand(P5_m0_over_E2.subs(K, b*E))
P4_esperado = sp.expand(r**4 + gamma*b**2*r**3 - b**2*r**2 + 2*M*b**2*r - Q2*b**2)
diff_photon = sp.simplify(P5_m0_b - P4_esperado)
print("     diferencia P5|_{m=0}/E^2 (con K=bE) vs P4 esperado (7.35):", diff_photon)

print()
print("="*70)
print("Analisis fino del limite fotonico m->0 con q FIJO (no necesariamente 0)")
print("="*70)
# P5|_{m=0} general (q generico)
P5_m0_qgen = sp.expand(P5.subs(m,0))
print("P5(r)|_{m=0}, q generico =")
sp.pprint(P5_m0_qgen)

# comparacion con el "P4 con qQe" = E^2*(bracket 7.35) + qQe r^2(qQe-2Er)
P4_bracket735 = E**2*(r**4+gamma*b**2*r**3-b**2*r**2+2*M*b**2*r-Q2*b**2)
P4_qQe_extra = q*Qe*r**2*(q*Qe-2*E*r)
P4_full_qgen = sp.expand((P4_bracket735+P4_qQe_extra).subs(K,b*E))
diff2 = sp.simplify(sp.expand(P5_m0_qgen.subs(K,b*E)) - P4_full_qgen)
print("Diferencia (debe ser 0):", diff2)
assert diff2 == 0
print("[OK] P5|_{m=0} = E^2*[r^4+gamma b^2 r^3 - b^2 r^2+2Mb^2 r-Q^2 b^2] + qQe r^2 (qQe-2Er)")
print("     => coincide con (7.35) SOLO si ademas q->0 (fotón genuino, sin acoplo electrico)")

# Verificar que el termino extra se anula exactamente cuando q->0 O Qe->0
extra_q0 = P4_qQe_extra.subs(q,0)
assert extra_q0 == 0
print("[OK] q->0 (o Qe->0): el termino extra qQe r^2(qQe-2Er) se anula identicamente")
print("     => los limites q->0 y m->0 CONMUTAN y su composicion da exactamente (7.35)")
