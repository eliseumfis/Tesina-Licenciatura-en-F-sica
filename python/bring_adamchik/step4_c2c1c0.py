import sympy as sp, pickle

with open("step3_result.pkl","rb") as f:
    d = pickle.load(f)
S1,S2,S3,S4,S5 = d['S1'],d['S2'],d['S3'],d['S4'],d['S5']
beta_sol = d['beta_sol']
A4,A3,A2,A1,A0 = sp.symbols('A4 A3 A2 A1 A0')
alpha,beta = sp.symbols('alpha beta')

# S3(y) = sum (x^2+alpha x+beta)^3.  Expand (u+v+w)^3 form with u=x^2,v=alpha x,w=beta
# (x^2+alpha x+beta)^3 = x^6 + 3alpha x^5 + (3alpha^2+3beta) x^4 + (alpha^3+6alpha beta) x^3
#                        + (3alpha^2 beta+3beta^2) x^2 + 3alpha beta^2 x + beta^3
x = sp.symbols('x')
expr = (x**2+alpha*x+beta)**3
polyx = sp.Poly(sp.expand(expr), x)
print("(x^2+alpha x+beta)^3 expanded, coeffs by degree:")
cd = polyx.all_coeffs()  # degree 6 down to 0
degs = list(range(6,-1,-1))
for dg,c in zip(degs,cd):
    print(f"  x^{dg}: {c}")

# need S6 too (power sum degree 6) via Newton's identity extension
# Newton: Sn = e1 S(n-1) - e2 S(n-2) + e3 S(n-3) - e4 S(n-4) + e5 S(n-5)   for n>5 (since e_j=0 for j>5)
e1,e2,e3,e4,e5 = -A4, A3, -A2, A1, -A0
S6 = e1*S4 - e2*S3 + e3*S2 - e4*S1 + e5*5   # S0=5 (five roots, x^0 each ->5)
S6 = sp.expand(S6)
print("\nS6 =", S6)

# Build S3(y) = sum_k of each coefficient times corresponding Sn
S3y = 0
for dg,c in zip(degs,cd):
    Sn = {6:S6,5:S5,4:S4,3:S3,2:S2,1:S1,0:5}[dg]
    S3y += c*Sn
S3y = sp.expand(S3y)
print("\nS3(y) computed (ops):", sp.count_ops(S3y))

c2 = sp.simplify(-S3y/3)
print("\nc2 = -S3(y)/3, ops:", sp.count_ops(c2))
print("c2 =", c2)

with open("step4_S3y_c2.pkl","wb") as f:
    pickle.dump({'S3y':S3y,'c2':c2,'S6':S6}, f)
