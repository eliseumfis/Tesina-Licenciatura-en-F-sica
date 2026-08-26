import sympy as sp, pickle, random

A4,A3,A2,A1,A0 = sp.symbols('A4 A3 A2 A1 A0')

S1 = -A4
S2 = -2*A3+A4**2
S3 = -3*A2+3*A3*A4-A4**3
S4 = -4*A1+4*A2*A4+2*A3**2-4*A3*A4**2+A4**4
S5 = -5*A0+5*A1*A4+5*A2*A3-5*A2*A4**2-5*A3**2*A4+5*A3*A4**3-A4**5

e1,e2,e3,e4,e5 = -A4, A3, -A2, A1, -A0
S6_correct = sp.expand(e1*S5 - e2*S4 + e3*S3 - e4*S2 + e5*S1)
print("S6 (corrected) =", S6_correct)

# --- numerical validation against actual roots ---
random.seed(42)
vals = {A4: sp.Rational(random.randint(-5,5),3), A3: sp.Rational(random.randint(-5,5),2),
        A2: sp.Rational(random.randint(-5,5),4), A1: sp.Rational(random.randint(-5,5),5),
        A0: sp.Rational(random.randint(-5,5),7)}
print("test values:", vals)

x = sp.symbols('x')
poly = x**5+vals[A4]*x**4+vals[A3]*x**3+vals[A2]*x**2+vals[A1]*x+vals[A0]
rts = sp.nroots(poly, n=30)
S6_numeric = sum(r**6 for r in rts)
S6_formula = S6_correct.subs(vals)
print("\nS6 from roots (sum x_k^6):", S6_numeric)
print("S6 from formula:           ", complex(S6_formula))
print("diff:", abs(complex(S6_numeric)-complex(S6_formula)))

# also verify S1..S5 numerically while we're at it
for nm,Sexpr in zip(['S1','S2','S3','S4','S5'],[S1,S2,S3,S4,S5]):
    Sk = int(nm[1])
    num = sum(r**Sk for r in rts)
    frm = Sexpr.subs(vals)
    print(f"{nm}: roots={complex(num):.6f}  formula={complex(frm):.6f}  diff={abs(complex(num)-complex(frm)):.2e}")
