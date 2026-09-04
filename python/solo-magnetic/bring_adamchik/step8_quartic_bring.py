import sympy as sp, pickle

c2,c1,c0 = sp.symbols('c2 c1 c0')
alpha,beta,gamma,delta = sp.symbols('alpha beta gamma delta')
x = sp.symbols('x')

# principal quintic: x^5+c2x^2+c1x+c0=0  -> e1=0,e2=0,e3=-c2,e4=c1,e5=-c0
e = {1:0, 2:0, 3:-c2, 4:c1, 5:-c0}

Spow = {0:5}
# S1..S5 directly (within-degree Newton, standard)
Spow[1] = e[1]
Spow[2] = e[1]*Spow[1]-2*e[2]
Spow[3] = e[1]*Spow[2]-e[2]*Spow[1]+3*e[3]
Spow[4] = e[1]*Spow[3]-e[2]*Spow[2]+e[3]*Spow[1]-4*e[4]
Spow[5] = e[1]*Spow[4]-e[2]*Spow[3]+e[3]*Spow[2]-e[4]*Spow[1]+5*e[5]
# beyond degree (n>5): Sn = e1 S(n-1)-e2 S(n-2)+e3 S(n-3)-e4 S(n-4)+e5 S(n-5)
for n in range(6,17):
    Spow[n] = sp.expand(e[1]*Spow[n-1]-e[2]*Spow[n-2]+e[3]*Spow[n-3]-e[4]*Spow[n-4]+e[5]*Spow[n-5])

for n in range(1,6):
    print(f"S{n} =", Spow[n])

def power_sum_of_transform(expr_in_x):
    poly = sp.Poly(sp.expand(expr_in_x), x)
    total = 0
    for dg,c in poly.terms():
        d = dg[0]
        total += c*Spow[d]
    return sp.expand(total)

Tz = x**4+alpha*x**3+beta*x**2+gamma*x+delta

S1z = power_sum_of_transform(Tz)
S2z = power_sum_of_transform(sp.expand(Tz**2))
S3z = power_sum_of_transform(sp.expand(Tz**3))

print("\nS1z ops:", sp.count_ops(S1z))
print("S2z ops:", sp.count_ops(S2z))
print("S3z ops:", sp.count_ops(S3z))

with open("step8_Sz.pkl","wb") as f:
    pickle.dump({'S1z':S1z,'S2z':S2z,'S3z':S3z, 'Spow':Spow}, f)
