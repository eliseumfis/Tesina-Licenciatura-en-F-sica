import sympy as sp, pickle

c2,c1,c0 = sp.symbols('c2 c1 c0')
alpha,beta,gamma,delta = sp.symbols('alpha beta gamma delta')
x = sp.symbols('x')

e = {1:0, 2:0, 3:-c2, 4:c1, 5:-c0}
Spow = {0:5}
Spow[1] = e[1]
Spow[2] = e[1]*Spow[1]-2*e[2]
Spow[3] = e[1]*Spow[2]-e[2]*Spow[1]+3*e[3]
Spow[4] = e[1]*Spow[3]-e[2]*Spow[2]+e[3]*Spow[1]-4*e[4]
Spow[5] = e[1]*Spow[4]-e[2]*Spow[3]+e[3]*Spow[2]-e[4]*Spow[1]+5*e[5]
for n in range(6,21):
    Spow[n] = sp.expand(e[1]*Spow[n-1]-e[2]*Spow[n-2]+e[3]*Spow[n-3]-e[4]*Spow[n-4]+e[5]*Spow[n-5])

def power_sum_of_transform(expr_in_x):
    poly = sp.Poly(sp.expand(expr_in_x), x)
    total = 0
    for dg,c in poly.terms():
        d = dg[0]
        total += c*Spow[d]
    return sp.expand(total)

Tz = x**4+alpha*x**3+beta*x**2+gamma*x+delta
S4z = power_sum_of_transform(sp.expand(Tz**4))
S5z = power_sum_of_transform(sp.expand(Tz**5))
print("S4z ops:", sp.count_ops(S4z))
print("S5z ops:", sp.count_ops(S5z))

with open("step12_S4z_S5z.pkl","wb") as f:
    pickle.dump({'S4z':S4z,'S5z':S5z}, f)
print("saved")
