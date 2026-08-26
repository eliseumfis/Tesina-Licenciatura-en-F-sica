import numpy as np

# Parametros de prueba
M, Qe, Qm, gamma = 1.3, 0.4, 0.7, 0.02
r = 3.7
theta = 1.1

def B(r):
    Q2 = Qe**2 + Qm**2
    return 1 - 2*M/r + Q2/r**2 - gamma*r

# --- Caso dionico: A_t=-Qe/r, A_phi=Qm(1-cos theta), A_r=A_theta=0 ---
def A_t(r): return -Qe/r
def A_phi(theta): return Qm*(1-np.cos(theta))

h = 1e-6
F_tr = -( (A_t(r+h)-A_t(r-h))/(2*h) )   # F_tr = d_t A_r - d_r A_t = -dA_t/dr
F_thph = (A_phi(theta+h)-A_phi(theta-h))/(2*h)  # F_thetaphi = d_theta A_phi

print("F_tr analitico  :", -Qe/r**2, " numerico:", F_tr)
print("F_thetaphi analit:", Qm*np.sin(theta), " numerico:", F_thph)

# --- Maxwell radial: r^2 F^{rt} = const = Qe  (ley de Gauss esferica) ---
def F_rt_up(r):
    # F^{rt} = g^{rr} g^{tt} F_rt ,  F_rt=-F_tr
    g_rr = B(r)
    g_tt = -1.0/B(r)
    F_rt = Qe/r**2
    return g_rr*g_tt*F_rt

vals = [r**2 * F_rt_up(r) for r in [1.5, 2.0, 3.7, 8.4, 15.0]]
print("r^2 F^{rt} (debe ser constante = -Qe):", vals)

# --- T^t_t = -(Qe^2+Qm^2)/(8 pi r^4) : verificacion tensorial directa ---
def Ttt_up(r, theta):
    g_tt = -1.0/B(r); g_rr = B(r); g_thth = r**2; g_phph = r**2*np.sin(theta)**2
    F_tr_ = -Qe/r**2
    F_thph_ = Qm*np.sin(theta)
    F2 = 2*(g_tt*g_rr*F_tr_**2) + 2*(1/g_thth)*(1/g_phph)*F_thph_**2
    # T^mu_nu = (1/4pi)[F^{mu alpha} F_{nu alpha} - 1/4 delta^mu_nu F^2]
    Fup_tr = g_tt*g_rr*F_tr_
    FttA = Fup_tr*F_tr_  # F^{t alpha}F_{t alpha}, solo alpha=r contribuye
    Ttt = (1/(4*np.pi))*(FttA - 0.25*F2)
    return Ttt

for rr in [1.5, 3.7, 8.4]:
    lhs = Ttt_up(rr, theta)
    rhs = -(Qe**2+Qm**2)/(8*np.pi*rr**4)
    print(f"r={rr}: T^t_t numerico={lhs:.8e}  formula -(Qe^2+Qm^2)/(8 pi r^4)={rhs:.8e}  diff={lhs-rhs:.2e}")

print("\n--- Verificacion P5 dionico ---")
m, E, K, q = 1.0, 1.15, 2.3, 0.6
Q2 = Qe**2 + Qm**2

def rdot2(r):
    return (E + q*Qe/r)**2 - B(r)*(m**2 + K**2/r**2)

def P5_dionico(r):
    return (m**2*gamma*r**5 + (E**2-m**2)*r**4
            + (2*E*q*Qe + 2*m**2*M + gamma*K**2)*r**3
            - (m**2*Q2 + K**2 - q**2*Qe**2)*r**2
            + 2*M*K**2*r - K**2*Q2)

for rr in [1.5, 3.7, 8.4, 15.0]:
    lhs = rr**4*rdot2(rr)
    rhs = P5_dionico(rr)
    print(f"r={rr}: r^4 rdot^2={lhs:.10e}   P5_dionico(r)={rhs:.10e}   diff={lhs-rhs:.2e}")

print("\nCheckpoint Qe->0 (debe volver al P5 original de la tesis):")
Qe_save = Qe
def P5_original(r, m,E,M,K,gamma,Q2):
    return m**2*gamma*r**5+(E**2-m**2)*r**4+(2*m**2*M+gamma*K**2)*r**3-(m**2*Q2+K**2)*r**2+2*M*K**2*r-K**2*Q2
for rr in [1.5,3.7,8.4]:
    Qe=0.0
    Q2b = Qe**2+Qm**2
    lhs = P5_dionico(rr)  # uses closure Qe,Q2 -> need recompute with Qe=0
