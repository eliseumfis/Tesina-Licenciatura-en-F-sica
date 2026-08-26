import sympy as sp, pickle

with open("coeffs.pkl","rb") as f:
    d = pickle.load(f)
A4,A3,A2,A1,A0 = d['A4'],d['A3'],d['A2'],d['A1'],d['A0']

alpha, beta = sp.symbols('alpha beta')

# eqs (13)-(14) of Adamchik-Jeffrey, with paper's a4,a3,a2,a1 -> our A4,A3,A2,A1
eq13 = sp.Eq(alpha*A4 - 5*beta + 2*A3 - A4**2, 0)
eq14 = sp.Eq(alpha**2*A3 - 10*beta**2 + alpha*(3*A2-A3*A4) + 2*A1-2*A2*A4+A3**2, 0)

# from eq13: beta linear in alpha
beta_sol = sp.solve(eq13, beta)[0]
print("beta(alpha) =", beta_sol)

eq14_sub = eq14.lhs.subs(beta, beta_sol)
eq14_sub = sp.expand(eq14_sub)
poly_alpha = sp.Poly(eq14_sub, alpha)
print("\nQuadratic in alpha, coefficients (deg2, deg1, deg0):")
coeffs = poly_alpha.all_coeffs()
for i,c in enumerate(coeffs):
    print(f"  coeff[{i}] (deg {2-i}) has {sp.count_ops(c)} ops")

with open("step2_polyalpha.pkl","wb") as f:
    pickle.dump({'poly_alpha':poly_alpha, 'beta_sol':beta_sol}, f)

print("\nSaved. (symbolic expressions large; solving numerically per-case downstream)")
