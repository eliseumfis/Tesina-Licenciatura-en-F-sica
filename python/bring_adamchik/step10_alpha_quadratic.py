import sympy as sp, pickle

with open("step8_Sz.pkl","rb") as f:
    d = pickle.load(f)
S2z,S3z = d['S2z'],d['S3z']
c2,c1,c0 = sp.symbols('c2 c1 c0')
alpha,beta,gamma,delta = sp.symbols('alpha beta gamma delta')

delta_sol = sp.Rational(3,5)*alpha*c2+sp.Rational(4,5)*c1
beta_sol  = (-4*alpha*c1-5*c0)/(3*c2)

S2z_db = sp.expand(S2z.subs(delta, delta_sol).subs(beta, beta_sol))
print("S2z after delta,beta subs (should be free of gamma, and independent-of-gamma residual = quadratic in alpha):")
print("ops:", sp.count_ops(S2z_db))
# this is exactly S2(z)=0 equation since gamma-coeff already zero, so remaining expression must equal 0 by itself
polyA = sp.Poly(sp.together(S2z_db), alpha)
print("degree in alpha:", polyA.degree())

num, den = sp.fraction(sp.together(S2z_db))
numpoly = sp.Poly(sp.expand(num), alpha)
print("\nnumerator degree in alpha:", numpoly.degree())
coeffsA = [sp.simplify(c) for c in numpoly.all_coeffs()]
for i,c in enumerate(coeffsA):
    print(f"coeff deg{numpoly.degree()-i}: {c}")

print("\n--- compare to paper eq(23) ---")
paper_A2 = 27*c2**4-160*c1**3+300*c0*c1*c2
paper_A1 = 27*c1*c2**3-400*c0*c1**2+375*c0**2*c2
paper_A0 = 18*c1**2*c2**2-45*c0*c2**3-250*c0**2*c1
print("ratio check deg2 (should be constant):", sp.simplify(coeffsA[0]/paper_A2))
print("ratio check deg1 (should be same constant):", sp.simplify(coeffsA[1]/paper_A1))
print("ratio check deg0 (should be same constant):", sp.simplify(coeffsA[2]/paper_A0))

with open("step10_alphaquad.pkl","wb") as f:
    pickle.dump({'delta_sol':delta_sol,'beta_sol':beta_sol,'coeffsA':coeffsA,'S3z':S3z}, f)
