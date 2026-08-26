import sympy as sp, pickle

with open("step5_Sy.pkl","rb") as f:
    Sy = pickle.load(f)
S1y,S2y,S3y,S4y,S5y = Sy['S1y'],Sy['S2y'],Sy['S3y'],Sy['S4y'],Sy['S5y']
A4,A3,A2,A1,A0 = sp.symbols('A4 A3 A2 A1 A0')
alpha,beta = sp.symbols('alpha beta')

beta_sol = sp.solve(sp.Eq(S1y,0), beta)[0]
print("beta(alpha) =", beta_sol)

S2y_sub = sp.expand(S2y.subs(beta,beta_sol))
polyB = sp.Poly(S2y_sub, alpha)
cA,cB,cC = [sp.simplify(c) for c in polyB.all_coeffs()]
print("\ncA =", cA); print("cB =", cB); print("cC =", cC)
disc = sp.simplify(cB**2-4*cA*cC)
print("\ndisc =", disc)

with open("step6_alphabeta.pkl","wb") as f:
    pickle.dump({'beta_sol':beta_sol,'cA':cA,'cB':cB,'cC':cC,'disc':disc,
                 'S3y':S3y,'S4y':S4y,'S5y':S5y}, f)
