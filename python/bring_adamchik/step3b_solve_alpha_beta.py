import sympy as sp

A4,A3,A2,A1,A0 = sp.symbols('A4 A3 A2 A1 A0')
alpha, beta = sp.symbols('alpha beta')

S1 = -A4
S2 = -2*A3+A4**2
S3 = -3*A2+3*A3*A4-A4**3
S4 = -4*A1+4*A2*A4+2*A3**2-4*A3*A4**2+A4**4
S5 = -5*A0+5*A1*A4+5*A2*A3-5*A2*A4**2-5*A3**2*A4+5*A3*A4**3-A4**5

S1y = sp.expand(S2+alpha*S1+5*beta)
S2y = sp.expand(S4 + 2*alpha*S3 + (alpha**2+2*beta)*S2 + 2*alpha*beta*S1 + 5*beta**2)

# eq A: S1y=0 -> beta linear in alpha
beta_sol = sp.solve(sp.Eq(S1y,0), beta)[0]
print("beta(alpha) [self-derived] =", beta_sol)

eqB = sp.expand(S2y.subs(beta,beta_sol))
polyB = sp.Poly(eqB, alpha)
print("\ndegree in alpha:", polyB.degree())
coeffsB = polyB.all_coeffs()
print("num coeffs:", len(coeffsB))
for i,c in enumerate(coeffsB):
    print(f" coeff deg{polyB.degree()-i}: {sp.count_ops(sp.simplify(c))} ops (simplified)")

import pickle
with open("step3_result.pkl","wb") as f:
    pickle.dump({'beta_sol':beta_sol,'polyB':polyB,'S1':S1,'S2':S2,'S3':S3,'S4':S4,'S5':S5}, f)
