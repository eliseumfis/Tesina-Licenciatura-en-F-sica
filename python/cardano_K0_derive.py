import sympy as sp

m,gam,E,M,Qc,r = sp.symbols('m gamma E M Q r', positive=False, real=True)

a = m**2*gam
b = E**2-m**2
c = 2*m**2*M
d = -m**2*Qc**2

C3 = a*r**3+b*r**2+c*r+d

xi = sp.symbols('xi')
r_sub = xi - b/(3*a)
C3_dep = sp.expand(C3.subs(r, r_sub))
C3_dep_poly = sp.Poly(C3_dep, xi)
print("Depressed cubic (a*xi^3 + p'*xi + q''):")
print(C3_dep_poly)

# monic depressed: xi^3 + p3 xi + q3 = 0, p3=p'/a, q3=q''/a
p_prime = c - b**2/(3*a)
q_double_prime = d - b*c/(3*a) + 2*b**3/(27*a**2)

p3 = sp.simplify(p_prime/a)
q3 = sp.simplify(q_double_prime/a)
print("\np3 = p'/a =", p3)
print("\nq3 = q''/a =", q3)

# sanity check: xi^3+p3 xi+q3 should equal C3_dep/a
check = sp.simplify(sp.expand(xi**3+p3*xi+q3) - C3_dep/a)
print("\ncheck (should be 0):", check)
