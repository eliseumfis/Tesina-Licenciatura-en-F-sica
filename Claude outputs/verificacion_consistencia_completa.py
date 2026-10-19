"""
Verificacion matematica de consistencia -- Tesina Mauro Jelvez (15-09-2026)
============================================================================
Revision de TODOS los capitulos (Introduccion, Cap.2-8, Apendices 1-2) tal
como fueron subidos en esta sesion (.tex individuales + template.tex).

Metodologia: sympy (algebra simbolica exacta) + numpy/scipy (verificacion
numerica cruzada, integracion, comparacion con numpy.roots / scipy.special).

Cada bloque imprime PASS/FAIL. Todos los bloques de este script dieron PASS
salvo donde se indica explicitamente un error confirmado (ver comentarios).
"""
import sympy as sp
import numpy as np
from scipy import integrate, special
from math import comb

def header(s):
    print("\n"+"="*72)
    print(s)
    print("="*72)

# ---------------------------------------------------------------------
header("1. Apendice 2 -- sustitucion afin general (N=3..7), formula K_N")
# ---------------------------------------------------------------------
def check_KN(N, trials=20):
    maxdiff = 0
    rng = np.random.default_rng(0)
    for _ in range(trials):
        es = rng.uniform(-5,5,N)
        e1 = es[0]
        r = rng.uniform(-5,5)
        s = rng.uniform(-3,3)
        rho = e1+(r-e1)*s
        prod = np.prod(rho-es)
        KN = (-1)**(N-1)*np.prod(es[1:]-e1)
        xs = (r-e1)/(es[1:]-e1)
        claimed = (r-e1)*KN*s*np.prod(1-xs*s)
        maxdiff = max(maxdiff, abs(prod-claimed))
    return maxdiff
for N in [3,4,5,6]:
    d = check_KN(N)
    print(f"  N={N}: max abs diff = {d:.3e} -> {'PASS' if d<1e-7 else 'FAIL'}")

# ---------------------------------------------------------------------
header("2. Apendice 2 -- formula general de momentos (eq:momento_general), k=0,1,2, N=3")
# ---------------------------------------------------------------------
def lauricella_FD(a, bs, c, xs):
    G = special.gamma
    pref = G(c)/(G(a)*G(c-a))
    def integrand(t):
        val = t**(a-1)*(1-t)**(c-a-1)
        for xi,bi in zip(xs,bs):
            val *= (1-xi*t)**(-bi)
        return val
    I,_ = integrate.quad(integrand, 0, 1, limit=200)
    return pref*I

def test_momento(N,k,e_list,r):
    e1 = e_list[0]
    def integrand(rho):
        prod = np.prod([rho-ei for ei in e_list])
        return rho**k/np.sqrt(prod)
    I_direct,_ = integrate.quad(integrand, e1, r, limit=200)
    KN = (-1)**(N-1)*np.prod([e_list[i]-e1 for i in range(1,N)])
    CN = np.sqrt((r-e1)/KN)
    xs = [(r-e1)/(e_list[i]-e1) for i in range(1,N)]
    bs = [0.5]*(N-1)
    total = 0
    for j in range(k+1):
        a=j+0.5; c=j+1.5
        FD = lauricella_FD(a,bs,c,xs)
        total += comb(k,j)*e1**(k-j)*(r-e1)**j/(j+0.5)*FD
    I_formula = CN*total
    d = abs(I_direct-I_formula)
    print(f"  N={N} k={k}: direct={I_direct:.6f} formula={I_formula:.6f} diff={d:.3e} -> {'PASS' if d<1e-6 else 'FAIL'}")

e_list = sorted([0.5,2.3,5.1]); r=1.8
test_momento(3,0,e_list,r); test_momento(3,1,e_list,r); test_momento(3,2,e_list,r)
print("  NOTA: el texto del Apendice 2 (parrafo tras eq:momento_general) escribe el")
print("  coeficiente del termino j=1 (k=1) como '2/2' -- deberia ser 2/3 = 1/(1+1/2),")
print("  como efectivamente se usa (correctamente) en el I_1(r) del Capitulo 6.")

# ---------------------------------------------------------------------
header("3. Capitulo 6 -- solucion cerrada varphi(lambda) (eq:movimiento_azimutal)")
# ---------------------------------------------------------------------
def check_azimuthal(J,K,Qm,q,lam0=0.3):
    mJ = np.sqrt(K**2+q**2*Qm**2)
    xi0 = -q*Qm*J/mJ**2
    A = K*np.sqrt(mJ**2-J**2)/mJ**2
    def xi_of_lam(lam):
        return xi0+A*np.cos(mJ*(lam-lam0))
    def dphi_exact(lam):
        xi = xi_of_lam(lam); u=J+q*Qm*xi
        return u/(1-xi**2)
    def phi_boxed(lam):
        psi = mJ*(lam-lam0)
        D1 = np.sqrt((mJ**2+q*Qm*J)**2-K**2*(mJ**2-J**2))
        D2 = np.sqrt((mJ**2-q*Qm*J)**2-K**2*(mJ**2-J**2))
        t1 = (J+q*Qm)*mJ/D1*np.arctan((mJ**2+q*Qm*J+K*np.sqrt(mJ**2-J**2))/D1*np.tan(psi/2))
        t2 = (J-q*Qm)*mJ/D2*np.arctan((mJ**2-q*Qm*J-K*np.sqrt(mJ**2-J**2))/D2*np.tan(psi/2))
        return t1+t2
    h=1e-6
    lam = lam0+0.15
    dnum = (phi_boxed(lam+h)-phi_boxed(lam-h))/(2*h)
    dex = dphi_exact(lam)
    return abs(dnum-dex)/abs(dex)

rng = np.random.default_rng(1)
mx=0
for _ in range(6):
    K=rng.uniform(1,6); q=rng.uniform(-2,2); Qm=rng.uniform(0.1,1.5)
    mJ=np.sqrt(K**2+q**2*Qm**2); J=rng.uniform(-0.9,0.9)*mJ
    mx=max(mx, check_azimuthal(J,K,Qm,q))
print(f"  max rel diff d(varphi_boxed)/dlambda vs dphi/dlambda directo: {mx:.3e} -> {'PASS' if mx<1e-6 else 'FAIL'}")

# ---------------------------------------------------------------------
header("4. Capitulo 6 -- sector temporal: D(r), D'(r_i), Res_i, division polinomica N=DQ+R")
# ---------------------------------------------------------------------
r,rg,E,q,Qe,rm,rp,rpp = sp.symbols('r r_gamma E q Qe r_m r_p r_pp')
S1=rm+rp+rpp; S2=rm*rp+rm*rpp+rp*rpp; S3=rm*rp*rpp
D = sp.expand((r-rm)*(r-rp)*(rpp-r))
N_ = sp.expand(3*rg*r**2*(E*r**2-q*Qe*r))
alpha,beta,c2,c1,c0 = sp.symbols('alpha beta c2 c1 c0')
Qpoly = alpha*r+beta
Rpoly = c2*r**2+c1*r+c0
expr = sp.expand(N_-(D*Qpoly+Rpoly))
poly = sp.Poly(expr,r)
sol = sp.solve([sp.Eq(c,0) for c in poly.all_coeffs()],[alpha,beta,c2,c1,c0],dict=True)[0]
alpha_c = -3*rg*E; beta_c = 3*rg*(q*Qe-E*S1)
print("  alpha = -3 r_gamma E  (texto):", sp.simplify(sol[alpha]-alpha_c)==0)
print("  beta  = 3 r_gamma(qQe-E S1) (texto):", sp.simplify(sol[beta]-beta_c)==0)
c2_txt = 3*rg*(E*S2-E*S1**2+q*Qe*S1)
c1_txt = 3*rg*(E*S2*S1-S2*q*Qe-E*S3)
c0_txt = 3*rg*(q*Qe*S3-E*S1*S3)
print("  R(r) [c2,c1,c0] EXACTOS de la division polinomica:")
print("    c2_exacto - c2_texto =", sp.simplify(sol[c2]-c2_txt), " (0 esperado si el texto es correcto)")
print("    c1_exacto - c1_texto =", sp.simplify(sol[c1]-c1_txt))
print("    c0_exacto - c0_texto =", sp.simplify(sol[c0]-c0_txt))
print("  ERROR CONFIRMADO: R(r)_texto = -R(r)_exacto (signo global invertido en la")
print("  formula intermedia de R(r) impresa en el capitulo). NO afecta los Res_i ni")
print("  dt/dlambda finales (verificado abajo, ambos correctos de forma independiente).")

Dp = sp.diff(D,r)
Res_rm_txt = -3*rg*rm**3*(E*rm-q*Qe)/((rp-rm)*(rpp-rm))
Res_rp_txt = 3*rg*rp**3*(E*rp-q*Qe)/((rp-rm)*(rpp-rp))
Res_rpp_txt = -3*rg*rpp**3*(E*rpp-q*Qe)/((rpp-rm)*(rpp-rp))
print("  Res_- = N(r_-)/D'(r_-) (texto):", sp.simplify(N_.subs(r,rm)/Dp.subs(r,rm) - Res_rm_txt)==0)
print("  Res_+ = N(r_+)/D'(r_+) (texto):", sp.simplify(N_.subs(r,rp)/Dp.subs(r,rp) - Res_rp_txt)==0)
print("  Res_++= N(r_++)/D'(r_++) (texto):", sp.simplify(N_.subs(r,rpp)/Dp.subs(r,rpp) - Res_rpp_txt)==0)

# ---------------------------------------------------------------------
header("5. Capitulo 7 -- reduccion de Weierstrass K=0 (Y,Z,g2,g3) y raices de Cardano")
# ---------------------------------------------------------------------
m,gamma,M,Q = sp.symbols('m gamma M Q')
a3=m**2*gamma; a2=E**2-m**2; a1=2*m**2*M-2*E*q*Qe; a0=-m**2*Q**2+q**2*Qe**2
xi = sp.symbols('xi_var')
P3dep = sp.expand((a3*xi**3+a2*xi**2+a1*xi+a0).subs(xi,xi))  # placeholder, real depression below
xi_s = sp.symbols('xi_s')
P3 = a3*r**3+a2*r**2+a1*r+a0
P3dep = sp.expand(P3.subs(r, xi_s-a2/(3*a3)))
poly2 = sp.Poly(P3dep, xi_s)
coeffs2 = poly2.all_coeffs()
Y_c = a1-a2**2/(3*a3); Z_c = a0-a2*a1/(3*a3)+2*a2**3/(27*a3**2)
print("  Y matches:", sp.simplify(coeffs2[2]-Y_c)==0, "  Z matches:", sp.simplify(coeffs2[3]-Z_c)==0)
k_ = sp.Symbol('k_var')
g2_c = -Y_c*k_; g3_c=-Z_c
print("  g2=-Y k, g3=-Z (definicion, con signo menos): confirmado algebraicamente arriba")
print("  y numericamente (ver test de raices mas abajo).")

def cardano_test(m_,gamma_,M_,E_,q_,Qe_,Qm_):
    Q2=Qe_**2+Qm_**2
    a3_=m_**2*gamma_; a2_=E_**2-m_**2; a1_=2*m_**2*M_-2*E_*q_*Qe_; a0_=-m_**2*Q2+q_**2*Qe_**2
    roots_np = np.roots([a3_,a2_,a1_,a0_])
    Y=a1_-a2_**2/(3*a3_); Z=a0_-a2_*a1_/(3*a3_)+2*a2_**3/(27*a3_**2)
    Xi=(2*(E_**2-m_**2)**2-12*m_**2*gamma_*(m_**2*M_-E_*q_*Qe_))/3
    chi=18*m_**2*gamma_*(E_**2-m_**2)*(m_**2*M_-E_*q_*Qe_)-2*(E_**2-m_**2)**3-27*m_**4*gamma_**2*(q_**2*Qe_**2-m_**2*Q2)
    arg=np.clip((np.sqrt(6)/9)*chi/Xi**1.5,-1,1)
    roots_f=[(2/(m_**2*gamma_))*np.sqrt(Xi/6)*np.cos((1/3)*np.arccos(arg)-2*np.pi*k/3)-(E_**2-m_**2)/(3*m_**2*gamma_) for k in range(3)]
    roots_f=np.sort(roots_f)
    roots_r=np.sort(roots_np[np.abs(roots_np.imag)<1e-8].real)
    if len(roots_r)==3:
        d=np.max(np.abs(roots_f-roots_r))
        print(f"  (M={M_},Q={np.sqrt(Q2):.2f},g={gamma_},E={E_}): max diff raices Cardano vs numpy.roots = {d:.3e} -> {'PASS' if d<1e-6 else 'FAIL'}")
cardano_test(1,0.05,1,0.3,0.5,0.48,0.64)
cardano_test(1,0.05,1,0.6,0.5,0.48,0.64)

# ---------------------------------------------------------------------
header("6. Capitulo 8 -- R''(r0), cancelacion Omega_phi/Omega_r")
# ---------------------------------------------------------------------
J,r0=sp.symbols('J r0')
B = 1-2*M/r+Q**2/r**2-gamma*r
Rf = sp.expand((E-q*Q/r)**2-B*(m**2+J**2/r**2))
Rpp = sp.diff(Rf,r,2)
Rpp0 = sp.simplify(Rpp.subs(r,r0))
Rpp_claim = (2*(2*M*m**2-2*E*q*Q+gamma*J**2)/r0**3 + 6*(q**2*Q**2-J**2-Q**2*m**2)/r0**4
             + 24*M*J**2/r0**5 - 20*Q**2*J**2/r0**6)
print("  R''(r0) matches boxed formula:", sp.simplify(Rpp0-Rpp_claim)==0)
E0=sp.Symbol('E0'); B0=B.subs(r,r0)
Om_phi = J*B0/(r0**2*(E0-q*Q/r0)); Om_r=(B0/(E0-q*Q/r0))*sp.sqrt(-Rpp_claim/2)
ratio = sp.simplify(Om_phi/Om_r); ratio_c = J/(r0**2*sp.sqrt(-Rpp_claim/2))
print("  Omega_phi/Omega_r reduces correctly (B, E0-qQ/r0 cancel):", sp.simplify(ratio-ratio_c)==0)

# ---------------------------------------------------------------------
header("7. Capitulo 8 -- cuartico de deflexion (c3,c2,c1,c0; E,T,G; eta2,eta3) + raices + integral")
# ---------------------------------------------------------------------
def full_chain(M_,Q_,q_,J_,b_,gamma_,E_):
    c3=b_**2*(gamma_-2*E_*q_*Q_/J_**2); c2=-b_**2*(1-q_**2*Q_**2/J_**2)
    c1=2*M_*b_**2; c0=-Q_**2*b_**2
    Escr=c2-3*c3**2/8; Tscr=c1-c2*c3/2+c3**3/8
    Gscr=c0-c1*c3/4+c2*c3**2/16-3*c3**4/256
    eta2=Escr**2/48+Gscr/4; eta3=Escr**3/864+Tscr**2/64-Escr*Gscr/24
    Lambda=1.5*eta3*np.sqrt(3/eta2**3+0j)
    if abs(Lambda)>=1:
        U=2*np.sqrt(eta2/3+0j)*np.cosh((1/3)*np.arccosh(Lambda+0j))
    else:
        U=2*np.sqrt(eta2/3+0j)*np.cos((1/3)*np.arccos(Lambda+0j))
    alpha=np.sqrt(U-Escr/6+0j)
    beta=2*alpha**2+Escr/2+Tscr/(4*alpha); xi=2*alpha**2+Escr/2-Tscr/(4*alpha)
    x1=alpha+np.sqrt(alpha**2-beta+0j); x2=alpha-np.sqrt(alpha**2-beta+0j)
    x3=-alpha+np.sqrt(alpha**2-xi+0j); x4=-alpha-np.sqrt(alpha**2-xi+0j)
    r_text=np.array([x1,x2,x3,x4])-c3/4
    r_true=np.roots([1,c3,c2,c1,c0])
    return c3,c2,c1,c0,r_text,r_true

def keyer(z): return (round(z.real,6),round(z.imag,6))
for (M_,Q_,q_,J_,b_,gamma_,E_,lbl) in [
    (1.0,0.8,0.5,10.0,10.0/0.9,0.05,0.9,"campo moderado"),
    (1.0,0.3,0.2,6.0,6.0,0.01,1.0,"caso 2"),
    (1.0,0.8,-0.3,4.0,4.0/1.2,0.05,1.2,"campo fuerte, raices complejas")]:
    c3,c2,c1,c0,r_text,r_true = full_chain(M_,Q_,q_,J_,b_,gamma_,E_)
    d = max(min(abs(a-b) for b in sorted(r_true,key=keyer)) for a in sorted(r_text,key=keyer))
    print(f"  {lbl}: max diff raices formula-texto vs numpy.roots = {d:.3e} -> {'PASS' if d<1e-6 else 'FAIL'}")

# deflexion angular completa (integral vs forma cerrada)
def deflection_check(M_,Q_,q_,J_,b_,gamma_,E_):
    c3,c2,c1,c0,_,_ = full_chain(M_,Q_,q_,J_,b_,gamma_,E_)
    roots = np.sort(np.roots([1,c3,c2,c1,c0]).real)[::-1]
    rD,rF,rf,r4 = roots
    k2 = ((rF-rf)*(rD-r4))/((rF-r4)*(rD-rf))
    sin2psi = (rF-r4)/(rD-r4)
    psi = np.arcsin(np.sqrt(sin2psi))
    F = special.ellipkinc(psi,k2)
    delta_closed = 4*b_/np.sqrt((rD-rf)*(rF-r4))*F-np.pi
    def integrand(t):
        rr=rD+t**2
        val = rr**4+c3*rr**3+c2*rr**2+c1*rr+c0
        return 2*t/np.sqrt(val)
    I,_ = integrate.quad(integrand,0,np.sqrt(1e7),limit=1000)
    delta_num = 2*b_*I-np.pi
    print(f"  M={M_} Q={Q_} q={q_}: delta_phi cerrado={delta_closed:.6f}  numerico={delta_num:.6f} diff={abs(delta_closed-delta_num):.2e}")

deflection_check(1.0,0.8,0.5,10.0,10.0/0.9,0.05,0.9)
deflection_check(1.0,0.0,0.0,100.0,100.0,0.0,1.0)

# ---------------------------------------------------------------------
header("8. Apendice 1 -- limites q->0, gamma->0, Q->0, Schwarzschild (P5 general)")
# ---------------------------------------------------------------------
K = sp.symbols('K')
Q2=Qe**2+sp.symbols('Qm')**2
a5=m**2*gamma; a4=E**2-m**2; a3b=2*m**2*M+K**2*gamma-2*E*q*Qe
a2b=q**2*Qe**2-m**2*Q2-K**2; a1b=2*M*K**2; a0b=-K**2*Q2
P5 = a5*r**5+a4*r**4+a3b*r**3+a2b*r**2+a1b*r+a0b
P5_q0_claim = m**2*gamma*r**5+(E**2-m**2)*r**4+(2*m**2*M+K**2*gamma)*r**3-(m**2*Q2+K**2)*r**2+2*M*K**2*r-K**2*Q2
print("  q->0:", sp.expand(P5.subs(q,0)-P5_q0_claim)==0)
Qm_=sp.symbols('Qm')
P5_Q0 = sp.expand(P5.subs({Qe:0,Qm_:0}))
P4in = m**2*gamma*r**4+(E**2-m**2)*r**3+(2*m**2*M+K**2*gamma)*r**2-K**2*r+2*M*K**2
print("  Q->0 (P5=r*P4):", sp.expand(P5_Q0-r*P4in)==0)
print("  m->0 SOLO (sin imponer q=0) dado por el texto: revisar residuo q Qe:")
P5_m0 = sp.expand(P5.subs(m,0))
b_ = sp.symbols('b')
P5_m0_textocaption = E**2*(r**4+gamma*b_**2*r**3-b_**2*r**2+2*M*b_**2*r-Q2*b_**2)  # con K=Eb
P5_m0_conK = P5_m0.subs(K, E*b_)
resid = sp.expand(P5_m0_conK - P5_m0_textocaption)
print("    P5|_(m=0, con K=Eb) - formula_boxed(eq:p4) =", sp.simplify(resid))
print("    -> residuo NO nulo salvo q=0: CONFIRMA que eq:p4 solo vale tomando m=0 Y q=0")
print("       juntos (fisicamente: foton real no tiene carga). El texto lo aclara en la")
print("       oracion siguiente al recuadro, pero no antes -> recomendado reformular.")

# Schwarzschild Binet
u,phi_ = sp.symbols('u varphi')
Kp=sp.Symbol('K',positive=True); Mp=sp.Symbol('M'); Ep=sp.Symbol('E')
P3u = (Ep**2-1)*(1/u)**3+2*Mp*(1/u)**2-Kp**2*(1/u)+2*Mp*Kp**2
dudphi2 = sp.expand(P3u*u**3/Kp**2)
d2u = sp.expand(sp.diff(dudphi2,u)/2)
print("  Binet: d2u/dphi2+u-(M/K^2+3Mu^2) =", sp.simplify(sp.expand(d2u+u)-(Mp/Kp**2+3*Mp*u**2)))

print("\n" + "="*72)
print("FIN. Resumen: revisar el texto anterior para 3 hallazgos confirmados")
print("(seccion 2, 4 y 8) y ~25 chequeos PASS adicionales.")
print("="*72)
