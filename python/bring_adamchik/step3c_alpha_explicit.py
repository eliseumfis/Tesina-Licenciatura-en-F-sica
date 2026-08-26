import sympy as sp, pickle

with open("step3_result.pkl","rb") as f:
    d = pickle.load(f)
polyB, beta_sol = d['polyB'], d['beta_sol']
S1,S2,S3,S4,S5 = d['S1'],d['S2'],d['S3'],d['S4'],d['S5']
A4,A3,A2,A1,A0 = sp.symbols('A4 A3 A2 A1 A0')
alpha,beta = sp.symbols('alpha beta')

cA, cB, cC = [sp.simplify(c) for c in polyB.all_coeffs()]
print("cA (deg2 coeff) =", cA)
print("cB (deg1 coeff) =", cB)
print("cC (deg0 coeff) =", cC)

disc = sp.simplify(cB**2-4*cA*cC)
print("\ndiscriminant simplified ops:", sp.count_ops(disc))
print("discriminant =", disc)

alpha_sol_plus = sp.simplify((-cB+sp.sqrt(disc))/(2*cA))
print("\nalpha_+ derived (ops):", sp.count_ops(alpha_sol_plus))

with open("step3_alpha.pkl","wb") as f:
    pickle.dump({'cA':cA,'cB':cB,'cC':cC,'disc':disc}, f)
