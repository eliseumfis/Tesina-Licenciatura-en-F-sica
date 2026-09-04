import sympy as sp, pickle

with open("step10_alphaquad.pkl","rb") as f:
    d = pickle.load(f)
delta_sol, beta_sol, S3z = d['delta_sol'], d['beta_sol'], d['S3z']
c2,c1,c0 = sp.symbols('c2 c1 c0')
alpha,beta,gamma,delta = sp.symbols('alpha beta gamma delta')

S3z_sub = sp.expand(S3z.subs(delta, delta_sol).subs(beta, beta_sol))
polyGamma = sp.Poly(S3z_sub, gamma)
print("S3z(alpha fixed via quadratic, beta,delta substituted), degree in gamma:", polyGamma.degree())
coeffsGamma = [sp.simplify(c) for c in polyGamma.all_coeffs()]
print("num coeffs:", len(coeffsGamma))
for i,c in enumerate(coeffsGamma):
    print(f"\n--- coeff of gamma^{polyGamma.degree()-i} (ops={sp.count_ops(c)}) ---")
    print(c)

with open("step11_gammacubic.pkl","wb") as f:
    pickle.dump({'coeffsGamma':coeffsGamma,'delta_sol':delta_sol,'beta_sol':beta_sol}, f)
