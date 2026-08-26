import sympy as sp, pickle

with open("coeffs.pkl","rb") as f:
    d = pickle.load(f)
A4,A3,A2,A1,A0 = d['A4'],d['A3'],d['A2'],d['A1'],d['A0']

# --- verify Newton's power-sum formulas (9)-(10) from the paper, abstractly first ---
a4,a3,a2,a1,a0 = sp.symbols('a4 a3 a2 a1 a0')
x = sp.symbols('x')
poly = x**5+a4*x**4+a3*x**3+a2*x**2+a1*x+a0
roots = sp.symbols('x1 x2 x3 x4 x5')

# Vieta via elementary symmetric polys: e1=-a4, e2=a3, e3=-a2, e4=a1, e5=-a0
e1,e2,e3,e4,e5 = -a4, a3, -a2, a1, -a0

# Newton's identities (standard form) to get S1..S5 from e1..e5
S1 = e1
S2 = e1*S1-2*e2
S3 = e1*S2-e2*S1+3*e3
S4 = e1*S3-e2*S2+e3*S1-4*e4
S5 = e1*S4-e2*S3+e3*S2-e4*S1+5*e5

S1,S2,S3,S4,S5 = [sp.expand(s) for s in (S1,S2,S3,S4,S5)]
print("S1 =", S1, "  (paper: -a4)")
print("S2 =", S2, "  (paper: a4^2-2a3)")
print("S3 =", S3, "  (paper: -a4^3+3a3a4-3a2)")
print("S4 =", S4)
print("paper S4 = a4^4-4a3a4^2+4a2a4+2a3^2-4a1")
print("check S4:", sp.simplify(S4 - (a4**4-4*a3*a4**2+4*a2*a4+2*a3**2-4*a1)))
print("S5 =", S5)
paper_S5 = -a4**5+5*(a3*a4**3-a2*a4**2-a3**2*a4+a1*a4-a0+a2*a3)
print("check S5:", sp.simplify(S5-paper_S5))
