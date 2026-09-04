import mpmath as mp
mp.mp.dps = 50

E  = mp.mpf('1.05'); K = mp.mpf('3.0'); M = mp.mpf('1.0')
Q  = mp.mpf('0.3');  gq = mp.mpf('0.01'); m = mp.mpf('1.0')

a5 = m**2*gq
a4 = E**2 - m**2
a3 = 2*m**2*M + K**2*gq
a2 = -(m**2*Q**2 + K**2)
a1 = 2*M*K**2
a0 = -K**2*Q**2

r_direct = mp.polyroots([a5,a4,a3,a2,a1,a0], maxsteps=300, extraprec=500)
print("r_direct (ground truth roots of P5):")
for r in r_direct: print(" ", r)

# monic normalize
a4m,a3m,a2m,a1m,a0m = a4/a5, a3/a5, a2/a5, a1/a5, a0/a5

h = a4m/5
c3 = a3m - 2*a4m**2/5
c2 = a2m - 3*a3m*a4m/5 + 4*a4m**3/25
c1 = a1m - 2*a2m*a4m/5 + 3*a3m*a4m**2/25 - 3*a4m**4/125
c0 = a0m - a1m*a4m/5 + a2m*a4m**2/25 - a3m*a4m**3/125 + 4*a4m**5/3125

x_depr = mp.polyroots([1,0,c3,c2,c1,c0], maxsteps=300, extraprec=500)
print("\nx_depressed (should equal r_direct - h):")
for x in x_depr: print(" ", x, "  r=x+h=", x+h)

# --- Tschirnhaus quadratic: depressed -> principal ---
beta = mp.mpf(2)/5*c3
Delta = 225*c2**2 + 60*c3**3 - 200*c1*c3
alpha = (-mp.mpf(3)/2*c2 + mp.sqrt(Delta)/10)/c3

def resultant_coeffs(alpha,beta,c3,c2,c1,c0):
    C2 = (alpha**3*c2 - 3*alpha**2*beta*c3 + 4*alpha**2*c1 - 9*alpha*beta*c2 + 5*alpha*c0 + alpha*c2*c3
          - 10*beta**3 + 12*beta**2*c3 - 6*beta*c1 - 3*beta*c3**2 + 2*c1*c3 - c2**2)
    C1 = (alpha**4*c1 - 2*alpha**3*beta*c2 + 5*alpha**3*c0 + 3*alpha**2*beta**2*c3 - 8*alpha**2*beta*c1
          + alpha**2*c1*c3 + 9*alpha*beta**2*c2 - 10*alpha*beta*c0 - 2*alpha*beta*c2*c3 + 3*alpha*c0*c3
          - alpha*c1*c2 + 5*beta**4 - 8*beta**3*c3 + 6*beta**2*c1 + 3*beta**2*c3**2 - 4*beta*c1*c3
          + 2*beta*c2**2 - 2*c0*c2 + c1**2)
    C0 = (alpha**5*c0 - alpha**4*beta*c1 + alpha**3*beta**2*c2 - 5*alpha**3*beta*c0 + alpha**3*c0*c3
          - alpha**2*beta**3*c3 + 4*alpha**2*beta**2*c1 - alpha**2*beta*c1*c3 - alpha**2*c0*c2
          - 3*alpha*beta**3*c2 + 5*alpha*beta**2*c0 + alpha*beta**2*c2*c3 - 3*alpha*beta*c0*c3
          + alpha*beta*c1*c2 + alpha*c0*c1 - beta**5 + 2*beta**4*c3 - 2*beta**3*c1 - beta**3*c3**2
          + 2*beta**2*c1*c3 - beta**2*c2**2 + 2*beta*c0*c2 - beta*c1**2 - c0**2)
    return C2,C1,C0

C2v,C1v,C0v = resultant_coeffs(alpha,beta,c3,c2,c1,c0)
print("\nalpha,beta=",alpha,beta)
print("C2,C1,C0 (principal quintic):", C2v,C1v,C0v)

y_roots = mp.polyroots([1,0,0,C2v,C1v,C0v], maxsteps=300, extraprec=500)
print("\ny_roots (principal, direct):")
for y in y_roots: print(" ", y)

y_from_x = [xd**2+alpha*xd+beta for xd in x_depr]
print("\ny computed from x via transform (should match y_roots as a set):")
for y in y_from_x: print(" ", y)

with open("chain_state.txt","w") as f:
    f.write(f"a5={a5} a4={a4} a3={a3} a2={a2} a1={a1} a0={a0}\n")
    f.write(f"h={h}\nc3={c3} c2={c2} c1={c1} c0={c0}\n")
    f.write(f"alpha={alpha} beta={beta}\n")
    f.write(f"C2={C2v} C1={C1v} C0={C0v}\n")

# --- Step 2: sextic resolvent + Bring-Jerrard ---
def sextic_coeffs(C0,C1,C2):
    c=[0]*7
    c[0] = -125*C2*(90*C0*C1*C2 - 40*C1**3 + 27*C2**4)
    c[1] = -125*(225*C0**2*C2**2 - 64*C1**4 + 189*C1*C2**4)
    c[2] = -75*(250*C0**2*C1*C2 - 400*C0*C1**3 - 135*C0*C2**4 + 1026*C1**2*C2**3)
    c[3] = 10*(3125*C0**3*C2 + 5000*C0**2*C1**2 + 1125*C0*C1*C2**3 - 12680*C1**3*C2**2 - 189*C2**6)
    c[4] = 5*(12500*C0**3*C1 - 1125*C0**2*C2**3 - 6300*C0*C1**2*C2**2 - 20000*C1**4*C2 - 1323*C1*C2**5)
    c[5] = -40*C1*(375*C0**2*C2**2 + 1200*C0*C1**2*C2 + 800*C1**4 + 189*C1*C2**4)
    c[6] = -24000*C0*C1**4 + 900*C0*C1*C2**4 - 3280*C1**3*C2**3 + 27*C2**7
    return c

cs = sextic_coeffs(C0v,C1v,C2v)
roots_a = mp.polyroots(cs, maxsteps=400, extraprec=800)
print("\nsextic roots a:")
for rr in roots_a: print(" ", rr)

def b_of_a(a,C0,C1,C2):
    return (-25*C0*a - 10*C1*a**2 + 3*C2**2) / (5*(4*C1 + 3*C2*a))

kappa = mp.mpf(3)/5*C2v

real_a = [rr for rr in roots_a if abs(mp.im(rr)) < mp.mpf('1e-30')*abs(mp.re(rr))]
print("\nreal sextic roots:", real_a)

for a_val in real_a:
    a_val = mp.re(a_val)
    b_val = b_of_a(a_val, C0v,C1v,C2v)
    z_vals = [yr**3 + a_val*yr**2 + b_val*yr + kappa for yr in y_roots]
    poly = [mp.mpc(1)]
    for zv in z_vals:
        newpoly=[mp.mpc(0)]*(len(poly)+1)
        for i,co in enumerate(poly):
            newpoly[i]+=co
            newpoly[i+1]+=-co*zv
        poly=newpoly
    print("\na=",a_val," b=",b_val)
    print("z-poly coeffs [1,0,0,0,P,Q]:")
    for cc in poly: print("  ",cc)

# Pick branch a = smallest real root, verify P>0, use Bring radical for real root
a_val = real_a[0]
b_val = b_of_a(a_val, C0v,C1v,C2v)
z_real_direct = y_roots[0]**3 + a_val*y_roots[0]**2 + b_val*y_roots[0] + kappa  # y_roots[0] is the real one
print("\nz (from real y root, direct):", z_real_direct)

P_val = 244140269371957006587600336681.66982818940566646551
Q_val = 17460581573686568779703297721897915725.305196730741
P_val = mp.mpf('244140269371957006587600336681.66982818940566646551')
Q_val = mp.mpf('17460581573686568779703297721897915725.305196730741')

# scale to canonical x^5+x+A=0 : z = P^{1/4} x ,  A = Q/P^{5/4}
Pquart = P_val**(mp.mpf(1)/4)
A_val = Q_val / P_val**(mp.mpf(5)/4)
print("\nP^{1/4}=",Pquart," A=Q/P^{5/4}=",A_val)

def bring_radical_series(A, nterms=2000):
    from mpmath import binomial
    s = mp.mpc(0)
    for n in range(nterms):
        term = binomial(5*n, n)/(4*n+1) * (-A)**(4*n+1)
        s += term
        if n>10 and abs(term) < mp.mpf('1e-45')*max(1,abs(s)):
            break
    return s

BR = bring_radical_series(A_val)
print("\nBring radical series BR(A) =", BR)
x_from_BR = -BR   # root of x^5+x+A=0 is x=-BR(A) per series def check sign
print("check: candidate root x =", x_from_BR)
# verify directly
check = x_from_BR**5 + x_from_BR + A_val
print("residual x^5+x+A at candidate:", check)

z_from_BR = Pquart * x_from_BR
print("\nz_from_BR =", z_from_BR, " vs z_real_direct=", z_real_direct)
