import sympy as sp, pickle

A4,A3,A2,A1,A0 = sp.symbols('A4 A3 A2 A1 A0')
alpha,beta = sp.symbols('alpha beta')
x = sp.symbols('x')

S1 = -A4
S2 = -2*A3+A4**2
S3 = -3*A2+3*A3*A4-A4**3
S4 = -4*A1+4*A2*A4+2*A3**2-4*A3*A4**2+A4**4
S5 = -5*A0+5*A1*A4+5*A2*A3-5*A2*A4**2-5*A3**2*A4+5*A3*A4**3-A4**5
e1,e2,e3,e4,e5 = -A4, A3, -A2, A1, -A0
S6 = sp.expand(e1*S5 - e2*S4 + e3*S3 - e4*S2 + e5*S1)
S7 = sp.expand(e1*S6 - e2*S5 + e3*S4 - e4*S3 + e5*S2)
S8 = sp.expand(e1*S7 - e2*S6 + e3*S5 - e4*S4 + e5*S3)
S9 = sp.expand(e1*S8 - e2*S7 + e3*S6 - e4*S5 + e5*S4)
S10= sp.expand(e1*S9 - e2*S8 + e3*S7 - e4*S6 + e5*S5)
Spow = {0:5,1:S1,2:S2,3:S3,4:S4,5:S5,6:S6,7:S7,8:S8,9:S9,10:S10}

def power_sum_of_transform(expr_in_x, maxdeg):
    """expr_in_x: polynomial in x (Tschirnhaus map). Returns sum_k expr(x_k)^power via power sums,
       by expanding expr(x)^1 as polynomial and dotting with S. (we call with expr = (x^2+ax+b) itself for S1,
        or its square/cube/4th/5th power for S2..S5 of the transform)"""
    poly = sp.Poly(sp.expand(expr_in_x), x)
    total = 0
    for dg,c in poly.terms():
        d = dg[0]
        total += c*Spow[d]
    return sp.expand(total)

Tx = x**2+alpha*x+beta

S1y = power_sum_of_transform(Tx, 1)
S2y = power_sum_of_transform(sp.expand(Tx**2), 2)
S3y = power_sum_of_transform(sp.expand(Tx**3), 3)
S4y = power_sum_of_transform(sp.expand(Tx**4), 4)
S5y = power_sum_of_transform(sp.expand(Tx**5), 5)

print("S1y ops:", sp.count_ops(S1y))
print("S2y ops:", sp.count_ops(S2y))
print("S3y ops:", sp.count_ops(S3y))
print("S4y ops:", sp.count_ops(S4y))
print("S5y ops:", sp.count_ops(S5y))

with open("step5_Sy.pkl","wb") as f:
    pickle.dump({'S1y':S1y,'S2y':S2y,'S3y':S3y,'S4y':S4y,'S5y':S5y}, f)
print("saved")
