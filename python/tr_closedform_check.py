import mpmath as mp
mp.mp.dps = 40

M  = mp.mpf('1.0'); Q = mp.mpf('0.3'); gq = mp.mpf('0.001'); m = mp.mpf('1.0')
K  = mp.mpf('2.0'); E0 = mp.mpf('0.90')

a5 = m**2*gq; a4 = E0**2 - m**2; a3 = 2*m**2*M + K**2*gq
a2 = -(m**2*Q**2 + K**2); a1 = 2*M*K**2; a0 = -K**2*Q**2

def P5(r): return a5*r**5 + a4*r**4 + a3*r**3 + a2*r**2 + a1*r + a0
def B(r):  return 1 - 2*M/r + Q**2/r**2 - gq*r
def dtdr(r): return r**2*E0/(B(r)*mp.sqrt(P5(r)))

# 5 raices completas de P5 (incluye complejas)
e_all = mp.polyroots([a5,a4,a3,a2,a1,a0], maxsteps=300, extraprec=400)
print("raices P5 (todas):", e_all)

horiz = mp.polyroots([-gq,1,-2*M,Q**2], maxsteps=300, extraprec=400)
horiz_real = sorted([mp.re(x) for x in horiz if abs(mp.im(x))<mp.mpf('1e-25')])
r1h,r2h,r3h = horiz_real
print("horizontes:", horiz_real)

real_roots = sorted([mp.re(x) for x in e_all if abs(mp.im(x))<mp.mpf('1e-25')])
e1 = real_roots[-1]   # tomamos e1 = r_turn (raiz real mas grande, punto de retorno de la rama de dispersion)
others = [x for x in e_all if abs(x-e1) > mp.mpf('1e-20')]
print("e1=",e1, " otras 4 raices:", others)

def FD_euler(a, bvec, c, xvec, n=6000):
    # representacion de Euler de Lauricella F_D, cuadratura tanh-sinh via mp.quad
    def integrand(t):
        val = t**(a-1)*(1-t)**(c-a-1)
        for b,x in zip(bvec, xvec):
            val *= (1-x*t)**(-b)
        return val
    integ = mp.quad(integrand, [0,1])
    return mp.gamma(c)/(mp.gamma(a)*mp.gamma(c-a)) * integ

def hyperelliptic_first_kind(r, e1, others):
    # 2 sqrt[(r-e1)/prod(e_i-e1)] F_D^(4)(1/2;1/2,1/2,1/2,1/2;3/2;x_i), i=others
    prod_e = mp.mpf(1)
    xvec=[]
    for ei in others:
        prod_e *= (ei-e1)
        xvec.append((r-e1)/(ei-e1))
    pref = 2*mp.sqrt((r-e1)/prod_e)
    val = pref*FD_euler(mp.mpf('0.5'), [mp.mpf('0.5')]*4, mp.mpf('1.5'), xvec)
    return val

def hyperelliptic_s_kind(r, e1, others):
    # integral de t dt/sqrt(prod(t-ei)) entre e1 y r
    prod_e = mp.mpf(1); xvec=[]
    for ei in others:
        prod_e *= (ei-e1); xvec.append((r-e1)/(ei-e1))
    pref = mp.sqrt((r-e1)/prod_e)
    term1 = 2*e1*FD_euler(mp.mpf('0.5'), [mp.mpf('0.5')]*4, mp.mpf('1.5'), xvec)
    term2 = mp.mpf('2')/3*(r-e1)*FD_euler(mp.mpf('1.5'), [mp.mpf('0.5')]*4, mp.mpf('2.5'), xvec)
    return pref*(term1+term2)

def hyperelliptic_third_kind(r, e1, others, rpole):
    prod_e = mp.mpf(1); xvec=[]
    for ei in others:
        prod_e *= (ei-e1); xvec.append((r-e1)/(ei-e1))
    xpole = (r-e1)/(rpole-e1)
    pref = -2*mp.sqrt((r-e1)/prod_e)/(rpole-e1)
    bvec = [mp.mpf('1')] + [mp.mpf('0.5')]*4
    xall = [xpole]+xvec
    val = pref*FD_euler(mp.mpf('0.5'), bvec, mp.mpf('1.5'), xall)
    return val

# --- ensamblar t(r)-t(e1) segun la descomposicion derivada ---
r1_,r2_,r3_ = horiz_real
Res1 = -r1_**4/(gq*(r1_-r2_)*(r1_-r3_))
Res2 =  r2_**4/(gq*(r1_-r2_)*(r2_-r3_))
Res3 = -r3_**4/(gq*(r1_-r3_)*(r2_-r3_))
print("\nresiduos:", Res1, Res2, Res3)

r_b = e1*mp.mpf('1.5')

lam_term  = hyperelliptic_first_kind(r_b, e1, others)/mp.sqrt(a5)   # ∫1/sqrt(P5) dr = lambda(r)
s_term    = hyperelliptic_s_kind(r_b, e1, others)/mp.sqrt(a5)        # ∫ r/sqrt(P5) dr
pole1 = hyperelliptic_third_kind(r_b, e1, others, r1_)/mp.sqrt(a5)
pole2 = hyperelliptic_third_kind(r_b, e1, others, r2_)/mp.sqrt(a5)
pole3 = hyperelliptic_third_kind(r_b, e1, others, r3_)/mp.sqrt(a5)

t_closed = E0*( -(1/gq)*(s_term + (r1_+r2_+r3_)*lam_term) + Res1*pole1+Res2*pole2+Res3*pole3 )
print("\nt(r_b)-t(e1) via formula cerrada (Lauricella F_D generalizada):", t_closed)

t_direct = mp.quad(dtdr, [e1, r_b])
print("t(r_b)-t(e1) via cuadratura directa de dt/dr:", t_direct)
print("diferencia relativa:", abs((t_closed-t_direct)/t_direct))
