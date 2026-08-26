import sympy as sp, pickle

with open("step8_Sz.pkl","rb") as f:
    d = pickle.load(f)
S1z,S2z,S3z = d['S1z'],d['S2z'],d['S3z']
c2,c1,c0 = sp.symbols('c2 c1 c0')
alpha,beta,gamma,delta = sp.symbols('alpha beta gamma delta')

# delta from S1z=0
delta_sol = sp.solve(sp.Eq(S1z,0), delta)[0]
print("delta(alpha) =", delta_sol)
print("paper: delta = 4c1/5 + 3c2 alpha/5  -- match:", sp.simplify(delta_sol-(sp.Rational(4,5)*c1+sp.Rational(3,5)*c2*alpha)))

# substitute delta into S2z, collect as polynomial in gamma to find beta that kills gamma-coefficient
S2z_d = sp.expand(S2z.subs(delta, delta_sol))
polyG = sp.Poly(S2z_d, gamma)
print("\nS2z(delta sub) as poly in gamma, degree:", polyG.degree())
coeffsG = polyG.all_coeffs()  # [coeff of gamma^1, coeff of gamma^0] since should be linear in gamma
print("num coeffs:", len(coeffsG))
gamma_coeff = sp.simplify(coeffsG[0])  # coefficient of gamma^1
print("coefficient of gamma:", gamma_coeff)

beta_sol = sp.solve(sp.Eq(gamma_coeff,0), beta)
print("\nbeta solving coeff(gamma)=0:", beta_sol)
