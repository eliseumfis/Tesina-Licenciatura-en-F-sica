import sympy as sp

s, M, Q, gq = sp.symbols('s M Q gamma_q')
r1, r2, r3 = sp.symbols('r1 r2 r3')  # horizontes (raices de B(s)=0)

B = 1 - 2*M/s + Q**2/s**2 - gq*s
# s^2*B(s) = -gq s^3 + s^2 - 2 M s + Q^2 ; sus raices son los horizontes r1,r2,r3
# entonces s^2*B(s) = -gq (s-r1)(s-r2)(s-r3)
lhs = sp.expand(s**2*B)
rhs = -gq*(s-r1)*(s-r2)*(s-r3)
rhs_expand = sp.expand(rhs)
print("s^2 B(s) =", lhs)
print("-gq(s-r1)(s-r2)(s-r3) expandido =", rhs_expand)
# comparar coeficientes para expresar r1+r2+r3, etc en M,Q,gq (via Vieta), no hace falta explicitamente

# s^2/B(s) = s^4 / (s^2 B(s)) = s^4 / [-gq (s-r1)(s-r2)(s-r3)]
Dcubic = -gq*(s-r1)*(s-r2)*(s-r3)
expr = s**4/Dcubic

# division polinomica: cociente (grado 1) + resto/Dcubic
quotient, remainder = sp.div(sp.Poly(s**4, s), sp.Poly(sp.expand(Dcubic), s))
print("\ncociente:", quotient.as_expr())
print("resto:", remainder.as_expr())

# partial fractions del resto/Dcubic
pf = sp.apart(remainder.as_expr()/sp.expand(Dcubic), s)
print("\nfracciones parciales del resto:", pf)

# residuos individuales en r1,r2,r3
res1 = sp.simplify(sp.residue(expr, s, r1))
res2 = sp.simplify(sp.residue(expr, s, r2))
res3 = sp.simplify(sp.residue(expr, s, r3))
print("\nresiduo en r1:", res1)
print("residuo en r2:", res2)
print("residuo en r3:", res3)

quotient_expr = sp.simplify(quotient.as_expr()/1)
print("\ncociente (parte polinomica, alpha*s+beta):", sp.expand(quotient_expr))
