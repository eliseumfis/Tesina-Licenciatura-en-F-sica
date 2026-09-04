import sympy as sp

r, M, Q, gq, m, K, E0 = sp.symbols('r M Q gamma_q m K E', positive=False, real=True)

B = 1 - 2*M/r + Q**2/r**2 - gq*r
Veff = B*(m**2 + K**2/r**2)

Vp = sp.diff(Veff, r)
Vpp = sp.diff(Veff, r, 2)

# solve Vp=0 for K^2
K2 = sp.symbols('K2', real=True)
Vp_K2 = Vp.subs(K**2, K2)
K2_sol = sp.solve(sp.Eq(Vp_K2, 0), K2)
print("K^2(r) solutions:", K2_sol)
K2sol = sp.simplify(K2_sol[0])
print("\nK^2(r) =", K2sol)

# E^2(r) = Veff(r) evaluated at K^2 = K2sol
E2sol = sp.simplify(Veff.subs(K**2, K2sol))
print("\nE^2(r) =", E2sol)

# ISCO condition: Vpp = 0 evaluated at K^2=K2sol(r)
Vpp_isco = sp.simplify(Vpp.subs(K**2, K2sol))
print("\nV''(r) at circular-orbit K^2(r):")
print(Vpp_isco)

# clear denominators -> polynomial equation for r_isco
Vpp_isco_together = sp.together(Vpp_isco)
num, den = sp.fraction(Vpp_isco_together)
num = sp.expand(num)
print("\nnumerator (ISCO polynomial equation, should be set to 0):")
print(num)
polyR = sp.Poly(num, r)
print("\ndegree in r:", polyR.degree())
