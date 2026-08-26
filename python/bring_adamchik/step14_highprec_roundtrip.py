import sympy as sp, pickle, mpmath as mp
mp.mp.dps = 60

with open("step6_alphabeta.pkl", "rb") as f:
    d1 = pickle.load(f)
beta_sol1, cA, cB, cC = d1['beta_sol'], d1['cA'], d1['cB'], d1['cC']
S3y, S4y, S5y = d1['S3y'], d1['S4y'], d1['S5y']
with open("step11_gammacubic.pkl", "rb") as f:
    d2 = pickle.load(f)
coeffsGamma = d2['coeffsGamma']; delta_sol2 = d2['delta_sol']; beta_sol2 = d2['beta_sol']
with open("step12_S4z_S5z.pkl", "rb") as f:
    d3 = pickle.load(f)
S4z, S5z = d3['S4z'], d3['S5z']
with open("step10_alphaquad.pkl", "rb") as f:
    d10 = pickle.load(f)
coeffsA2 = d10['coeffsA']

A4, A3, A2, A1, A0 = sp.symbols('A4 A3 A2 A1 A0')
alpha, beta = sp.symbols('alpha beta')
c2, c1, c0 = sp.symbols('c2 c1 c0')
x = sp.symbols('x')
E, K, M, Qc, gq, m = sp.symbols('E K M Q gamma_q m')


def sp_to_mpc(coeff):
    v = sp.sympify(coeff).evalf(60)
    re_part = sp.re(v); im_part = sp.im(v)
    return mp.mpc(mp.mpf(str(re_part)), mp.mpf(str(im_part)))


def eval_poly_mpc(expr, subsmap):
    p = sp.Poly(expr, *subsmap.keys())
    total = mp.mpc(0)
    for monom, coeff in p.terms():
        term = sp_to_mpc(coeff)
        for sym, ex in zip(subsmap.keys(), monom):
            if ex:
                term *= subsmap[sym]**ex
        total += term
    return total


subs_phys = {E: sp.Rational(9, 10), K: sp.Integer(2), M: sp.Integer(1), Qc: sp.Rational(3, 10),
             gq: sp.Rational(1, 100), m: sp.Integer(1)}
a5 = m**2*gq; a4 = E**2-m**2; a3 = 2*m**2*M+K**2*gq; a2 = -(m**2*Qc**2+K**2); a1 = 2*M*K**2; a0 = -K**2*Qc**2
A4v = sp.Rational((a4/a5).subs(subs_phys)); A3v = sp.Rational((a3/a5).subs(subs_phys))
A2v = sp.Rational((a2/a5).subs(subs_phys)); A1v = sp.Rational((a1/a5).subs(subs_phys)); A0v = sp.Rational((a0/a5).subs(subs_phys))
print("A4..A0 (exact rational):", A4v, A3v, A2v, A1v, A0v)

valsA = {A4: A4v, A3: A3v, A2: A2v, A1: A1v, A0: A0v}
cAv = sp_to_mpc(cA.subs(valsA)); cBv = sp_to_mpc(cB.subs(valsA)); cCv = sp_to_mpc(cC.subs(valsA))
disc = cBv**2-4*cAv*cCv
alpha_v = (-cBv+mp.sqrt(disc))/(2*cAv)

beta_lin = sp.Poly(beta_sol1.subs(valsA), alpha).all_coeffs()
slope, intercept = [sp_to_mpc(c) for c in beta_lin]
beta_v = slope*alpha_v + intercept
print("\nalpha =", alpha_v)
print("beta  =", beta_v)

c2v = -eval_poly_mpc(S3y.subs(valsA), {alpha: alpha_v, beta: beta_v})/3
c1v = -eval_poly_mpc(S4y.subs(valsA), {alpha: alpha_v, beta: beta_v})/4
c0v = -eval_poly_mpc(S5y.subs(valsA), {alpha: alpha_v, beta: beta_v})/5
print("\nc2,c1,c0 =", c2v, c1v, c0v)

valsC = {c2: c2v, c1: c1v, c0: c0v}
cA2v = eval_poly_mpc(coeffsA2[0], valsC)
cB2v = eval_poly_mpc(coeffsA2[1], valsC)
cC2v = eval_poly_mpc(coeffsA2[2], valsC)
disc2 = cB2v**2-4*cA2v*cC2v
alpha2_v = (-cB2v+mp.sqrt(disc2))/(2*cA2v)
print("\nalpha2 =", alpha2_v)

beta2_v = eval_poly_mpc(beta_sol2.subs(valsC), {alpha: alpha2_v})
delta2_v = eval_poly_mpc(delta_sol2.subs(valsC), {alpha: alpha2_v})
print("beta2 =", beta2_v, " delta2 =", delta2_v)

gcoeffs = [eval_poly_mpc(cc.subs(valsC), {alpha: alpha2_v}) for cc in coeffsGamma]
print("gamma cubic coeffs:", gcoeffs)
gamma_roots = mp.polyroots(gcoeffs, maxsteps=200, extraprec=400)
print("gamma roots:", gamma_roots)
gamma2_v = gamma_roots[0]

d1v = -eval_poly_mpc(S4z.subs(valsC), {alpha: alpha2_v, beta: beta2_v, sp.Symbol('gamma'): gamma2_v, sp.Symbol('delta'): delta2_v})/4
d0v = -eval_poly_mpc(S5z.subs(valsC), {alpha: alpha2_v, beta: beta2_v, sp.Symbol('gamma'): gamma2_v, sp.Symbol('delta'): delta2_v})/5
print("\nd1,d0 =", d1v, d0v)

coeffs_orig = [mp.mpc(1), sp_to_mpc(A4v), sp_to_mpc(A3v), sp_to_mpc(A2v), sp_to_mpc(A1v), sp_to_mpc(A0v)]
xr = mp.polyroots(coeffs_orig, maxsteps=200, extraprec=400)
print("\noriginal roots:")
for r in xr:
    print(" ", r)

yk = [alpha_v*xx+xx**2+beta_v for xx in xr]
zk = [yy**4+alpha2_v*yy**3+beta2_v*yy**2+gamma2_v*yy+delta2_v for yy in yk]
print("\nfinal check z_k^5+d1 z_k+d0 (relative residual):")
for zz in zk:
    val = zz**5+d1v*zz+d0v
    print(" ", mp.nstr(val, 10), "  rel=", mp.nstr(abs(val)/abs(d0v), 6))
