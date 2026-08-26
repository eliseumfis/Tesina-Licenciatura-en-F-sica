import sympy as sp, pickle

with open("step6_alphabeta.pkl","rb") as f:
    d = pickle.load(f)
beta_sol,cA,cB,cC,disc = d['beta_sol'],d['cA'],d['cB'],d['cC'],d['disc']
S3y,S4y,S5y = d['S3y'],d['S4y'],d['S5y']
A4,A3,A2,A1,A0 = sp.symbols('A4 A3 A2 A1 A0')
alpha,beta = sp.symbols('alpha beta')
x = sp.symbols('x')

# physical values
E,K,M,Qc,gq,m = sp.symbols('E K M Q gamma_q m')
subs_phys = {E:sp.Rational(9,10), K:sp.Rational(2,1), M:sp.Rational(1,1), Qc:sp.Rational(3,10),
             gq:sp.Rational(1,100), m:sp.Rational(1,1)}

a5 = m**2*gq; a4=E**2-m**2; a3=2*m**2*M+K**2*gq; a2=-(m**2*Qc**2+K**2); a1=2*M*K**2; a0=-K**2*Qc**2
A4v = sp.nsimplify(sp.simplify((a4/a5).subs(subs_phys)))
A3v = sp.nsimplify(sp.simplify((a3/a5).subs(subs_phys)))
A2v = sp.nsimplify(sp.simplify((a2/a5).subs(subs_phys)))
A1v = sp.nsimplify(sp.simplify((a1/a5).subs(subs_phys)))
A0v = sp.nsimplify(sp.simplify((a0/a5).subs(subs_phys)))
print("A4,A3,A2,A1,A0 (physical numeric):", A4v,A3v,A2v,A1v,A0v)

valsA = {A4:A4v,A3:A3v,A2:A2v,A1:A1v,A0:A0v}
cAv,cBv,cCv = [c.subs(valsA) for c in (cA,cB,cC)]
discv = disc.subs(valsA)
print("\ncA,cB,cC numeric:", float(cAv),float(cBv),float(cCv))
print("disc numeric:", float(discv))

alpha_plus = (-cBv+sp.sqrt(discv))/(2*cAv)
alpha_minus = (-cBv-sp.sqrt(discv))/(2*cAv)
print("\nalpha_+ =", complex(alpha_plus))
print("alpha_- =", complex(alpha_minus))

# choose alpha_plus
alpha_v = complex(alpha_plus)
beta_v = complex(beta_sol.subs(valsA).subs(alpha, alpha_v)) if False else None
beta_expr = beta_sol.subs(valsA)
beta_v = complex(beta_expr.subs(alpha, sp.nsimplify(alpha_plus, rational=False)))
# safer: substitute numerically
beta_v = complex(beta_expr.evalf(subs={alpha:alpha_plus}))
print("beta =", beta_v)

# c2,c1,c0 from S3y,S4y,S5y at this alpha,beta
c2_expr = -S3y.subs(valsA)/3
c1_expr = -S4y.subs(valsA)/4
c0_expr = -S5y.subs(valsA)/5
c2_v = complex(c2_expr.evalf(subs={alpha:alpha_plus, beta:beta_v}))
c1_v = complex(c1_expr.evalf(subs={alpha:alpha_plus, beta:beta_v}))
c0_v = complex(c0_expr.evalf(subs={alpha:alpha_plus, beta:beta_v}))
print("\nc2,c1,c0 =", c2_v, c1_v, c0_v)

# ROUND TRIP CHECK: roots x_k of original monic quintic -> y_k=x_k^2+alpha x_k+beta should be roots of y^5+c2y^2+c1y+c0
origpoly = x**5+A4v*x**4+A3v*x**3+A2v*x**2+A1v*x+A0v
xr = sp.nroots(origpoly, n=30)
print("\noriginal roots x_k:")
for r in xr: print(" ", complex(r))

yk = [complex(alpha_plus)*complex(r)+complex(r)**2+beta_v for r in xr]
print("\ntransformed y_k = x_k^2+alpha x_k+beta:")
for y in yk: print(" ", y)

print("\ncheck: y_k^5+c2 y_k^2+c1 y_k+c0  (should be ~0 for each):")
for y in yk:
    val = y**5+c2_v*y**2+c1_v*y+c0_v
    print(" ", val)
