import sympy as sp, pickle

with open("step6_alphabeta.pkl","rb") as f:
    d1 = pickle.load(f)
beta_sol1,cA,cB,cC = d1['beta_sol'],d1['cA'],d1['cB'],d1['cC']
S3y,S4y,S5y = d1['S3y'],d1['S4y'],d1['S5y']

with open("step11_gammacubic.pkl","rb") as f:
    d2 = pickle.load(f)
coeffsGamma = d2['coeffsGamma']; delta_sol2=d2['delta_sol']; beta_sol2=d2['beta_sol']

with open("step12_S4z_S5z.pkl","rb") as f:
    d3 = pickle.load(f)
S4z,S5z = d3['S4z'], d3['S5z']

A4,A3,A2,A1,A0 = sp.symbols('A4 A3 A2 A1 A0')
alpha,beta = sp.symbols('alpha beta')
c2,c1,c0 = sp.symbols('c2 c1 c0')
alpha2,beta2,gamma2,delta2 = sp.symbols('alpha2 beta2 gamma2 delta2')
x = sp.symbols('x')

E,K,M,Qc,gq,m = sp.symbols('E K M Q gamma_q m')
subs_phys = {E:0.9, K:2.0, M:1.0, Qc:0.3, gq:0.01, m:1.0}
a5 = m**2*gq; a4=E**2-m**2; a3=2*m**2*M+K**2*gq; a2=-(m**2*Qc**2+K**2); a1=2*M*K**2; a0=-K**2*Qc**2
A4v = float((a4/a5).subs(subs_phys)); A3v=float((a3/a5).subs(subs_phys))
A2v = float((a2/a5).subs(subs_phys)); A1v=float((a1/a5).subs(subs_phys)); A0v=float((a0/a5).subs(subs_phys))
print("A4..A0:", A4v,A3v,A2v,A1v,A0v)

valsA = {A4:A4v,A3:A3v,A2:A2v,A1:A1v,A0:A0v}
cAv,cBv,cCv = [complex(c.subs(valsA)) for c in (cA,cB,cC)]
discv = cBv**2-4*cAv*cCv
import cmath
alpha_v = (-cBv+cmath.sqrt(discv))/(2*cAv)
beta_v  = complex(beta_sol1.subs(valsA).evalf(subs={alpha:alpha_v}))
c2v = complex((-S3y.subs(valsA)/3).evalf(subs={alpha:alpha_v, beta:beta_v}))
c1v = complex((-S4y.subs(valsA)/4).evalf(subs={alpha:alpha_v, beta:beta_v}))
c0v = complex((-S5y.subs(valsA)/5).evalf(subs={alpha:alpha_v, beta:beta_v}))
print("\nStage 1 (quadratic Tschirnhaus): alpha=",alpha_v," beta=",beta_v)
print("c2,c1,c0 =", c2v, c1v, c0v)

# --- stage 2: quartic Bring transformation on principal quintic y^5+c2y^2+c1y+c0 ---
valsC = {c2:c2v, c1:c1v, c0:c0v}
# solve alpha2 quadratic first (reuse step10 coeffsA formula structure, recompute here)
with open("step10_alphaquad.pkl","rb") as f:
    d10 = pickle.load(f)
coeffsA2 = d10['coeffsA']
cA2,cB2,cC2 = [complex(c.subs(valsC)) for c in coeffsA2]
disc2 = cB2**2-4*cA2*cC2
alpha2_v = (-cB2+cmath.sqrt(disc2))/(2*cA2)
print("\nStage 2: alpha2 =", alpha2_v)

beta2_v = complex(beta_sol2.subs(valsC).evalf(subs={alpha:alpha2_v}))
delta2_v= complex(delta_sol2.subs(valsC).evalf(subs={alpha:alpha2_v}))
print("beta2 =", beta2_v, " delta2 =", delta2_v)

# gamma cubic: coeffsGamma were computed with 'alpha' symbol (not alpha2) -- reuse same symbol name 'alpha'
coeffsGamma_full = [complex(cc.subs(valsC).evalf(subs={alpha:alpha2_v})) for cc in coeffsGamma]
print("gamma cubic coeffs:", coeffsGamma_full)
import numpy as np
gamma_roots = np.roots(coeffsGamma_full)
print("gamma roots:", gamma_roots)
gamma2_v = gamma_roots[0]  # pick one real/complex root
print("chosen gamma2 =", gamma2_v)

d1v = complex((-S4z.subs(valsC)/4).evalf(subs={sp.Symbol('alpha'):alpha2_v, sp.Symbol('beta'):beta2_v,
                                                 sp.Symbol('gamma'):gamma2_v, sp.Symbol('delta'):delta2_v}))
d0v = complex((-S5z.subs(valsC)/5).evalf(subs={sp.Symbol('alpha'):alpha2_v, sp.Symbol('beta'):beta2_v,
                                                 sp.Symbol('gamma'):gamma2_v, sp.Symbol('delta'):delta2_v}))
print("\nd1,d0 (Bring-Jerrard) =", d1v, d0v)

# --- ROUND TRIP: original roots x_k -> y_k -> z_k, check z_k^5+d1 z_k+d0=0 ---
origpoly = x**5+A4v*x**4+A3v*x**3+A2v*x**2+A1v*x+A0v
xr = [complex(r) for r in sp.nroots(origpoly, n=30)]
yk = [alpha_v*xx+xx**2+beta_v for xx in xr]
zk = [yy**4+alpha2_v*yy**3+beta2_v*yy**2+gamma2_v*yy+delta2_v for yy in yk]
print("\nfinal check z_k^5+d1 z_k+d0 (should be ~0):")
for zz in zk:
    val = zz**5+d1v*zz+d0v
    print(" ", val, "  |relative|=", abs(val)/max(abs(d0v),1))
