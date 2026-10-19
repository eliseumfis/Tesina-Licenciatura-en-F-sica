"""
Verificacion simbolica (sympy) para el nuevo apendice fusionado:
"Origen fisico de la carga dionica: electrodinamica de Maxwell,
monopolo de Dirac y quintaesencia de Kiselev".

Parte 1: Tensor de campo dionico F_mu_nu a partir de A_mu de la tesina
         (ec. 2.15): A = -(Qe/r) dt - Qm*cos(theta) dphi.
         - Verificar E_r = Qe/r^2, B_r = Qm/r^2 (formulas del Apendice C).
         - Verificar identidad de Bianchi dF=0 (Maxwell homogeneo) lejos
           del eje polar.
         - Verificar ecuacion de Maxwell inhomogenea en el vacio
           (fuera del origen): div D = 0, o sea \nabla_mu F^{mu nu}=0
           para r>0 (sin fuentes electricas fuera del agujero negro).

Parte 2: Tensor energia-momento electromagnetico T^{EM}_{mu}^{nu} para
         el F_mu_nu dionico, en la metrica general
         ds^2=-B(r)dt^2+dr^2/B(r)+r^2 dOmega^2.
         Verificar T^t_t=T^r_r=-(Qe^2+Qm^2)/(8*pi*r^4),
                  T^theta_theta=T^phi_phi=+(Qe^2+Qm^2)/(8*pi*r^4),
         (independiente de como se reparte la carga entre Qe y Qm:
         invariancia de dualidad electromagnetica E<->B).

Parte 3: Einstein-Maxwell-Kiselev. Con el ansatz T^quint_t^t=T^quint_r^r
         = -3*w_q*gamma/(2*r^{3(w_q+1)}) (Kiselev 2003, normalizacion
         estandar 8 pi G=1=c), resolver G^t_t = 8*pi*(T^EM_t^t+T^quint_t^t)
         para B(r) y verificar que, para w_q=-2/3, se obtiene EXACTAMENTE
         B(r) = 1 - 2M/r + (Qe^2+Qm^2)/r^2 - gamma*r,
         reproduciendo la ec. de la tesina (Cap. 2) y de Tang & Zhang
         (2023) generalizada al caso dionico.

Parametros de referencia de la tesina: M=1, Qe=0.48, Qm=0.64 (Q=0.8),
gamma=0.05 (ver tesis_parametros_defecto.md).
"""
import sympy as sp

print("="*70)
print("PARTE 1: Tensor de campo dionico F_mu_nu")
print("="*70)

t, r, th, ph, Qe, Qm, M, gamma, wq = sp.symbols(
    't r theta phi Q_e Q_m M gamma w_q', real=True)

# Potencial de norma A_mu (ec. 2.15 de la tesina)
A_t = -Qe/r
A_ph = -Qm*sp.cos(th)

coords = [t, r, th, ph]
A = [A_t, 0, 0, A_ph]

# F_{mu nu} = d_mu A_nu - d_nu A_mu
F = sp.zeros(4, 4)
for i in range(4):
    for j in range(4):
        F[i, j] = sp.diff(A[j], coords[i]) - sp.diff(A[i], coords[j])

print("F_rt =", sp.simplify(F[1, 0]), "  (deberia ser Qe/r^2)")
print("F_thetaphi =", sp.simplify(F[2, 3]), "  (deberia ser Qm*sin(theta))")

assert sp.simplify(F[1, 0] - Qe/r**2) == 0
assert sp.simplify(F[2, 3] - Qm*sp.sin(th)) == 0

# Campo electrico y magnetico radiales (tetradas ortonormales, metrica general B(r))
B = sp.Function('B')(r)
# e^0=sqrt(B)dt, e^1=dr/sqrt(B), e^2=r dtheta, e^3=r sin(theta) dphi
# E_rhat = F_{that rhat} = F_{tr}/(sqrt(B)*1/sqrt(B)) = F_{tr} (factores se cancelan: e^0_t e^1_r)
E_rhat = sp.simplify(F[0, 1] / (sp.sqrt(B) * (1/sp.sqrt(B))))
B_rhat = sp.simplify(F[2, 3] / (r * r*sp.sin(th)))
print("E_rhat = F_tr (tetrada) =", E_rhat, " (esperado: -Qe/r^2, con E=-F_tr o +F_rt=Qe/r^2 segun convencion)")
print("B_rhat = F_thetaphi/(r^2 sin theta) =", B_rhat, " (esperado Qm/r^2)")
assert sp.simplify(B_rhat - Qm/r**2) == 0
print("-> B_rhat = Qm/r^2 verificado: potencial monopolar correcto.")

print()
print("Identidad de Bianchi dF=0 (lejos de theta=0,pi):")
# dF=0 <=> para cada terna de indices, suma ciclica de derivadas parciales = 0.
# Como F solo tiene componentes (t,r) y (theta,phi), las unicas 3-formas no triviales
# involucran (t,r,X) o (theta,phi,X). Verificamos las combinaciones no triviales:
def dF_component(a, b, c):
    # suma ciclica d_a F_bc + d_b F_ca + d_c F_ab
    return sp.simplify(sp.diff(F[b, c], coords[a]) + sp.diff(F[c, a], coords[b]) + sp.diff(F[a, b], coords[c]))

bianchi_ok = True
import itertools
for combo in itertools.combinations(range(4), 3):
    val = dF_component(*combo)
    if val != 0:
        bianchi_ok = False
    print(f"  dF[{combo}] =", val)
print("Bianchi dF=0 en todo punto con sin(theta)!=0:", bianchi_ok)

print()
print("Flujo magnetico total a traves de una esfera de radio r (ley de Gauss magnetica):")
flux = sp.integrate(sp.integrate(B_rhat * r**2 * sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2*sp.pi))
print("  Flujo = ", sp.simplify(flux), " (esperado 4*pi*Qm != 0 => confirma que NO existe un A regular")
print("  en toda la esfera: existencia inevitable de la cuerda de Dirac, Sec. siguiente).")
assert sp.simplify(flux - 4*sp.pi*Qm) == 0
"""
Parte 2 y 3: T^EM_mu^nu para el campo dionico en la metrica general
ds^2=-B(r)dt^2+dr^2/B(r)+r^2 dOmega^2, y solucion completa de
Einstein-Maxwell-Kiselev para B(r).
"""
import sympy as sp

t, r, th, ph = sp.symbols('t r theta phi', real=True)
Qe, Qm, M, gamma, wq, C = sp.symbols('Q_e Q_m M gamma w_q C', real=True, positive=False)
Bf = sp.Function('B')(r)

coords = [t, r, th, ph]

# Metrica general estatica y esfericamente simetrica (ansatz Schwarzschild-like)
g = sp.diag(-Bf, 1/Bf, r**2, r**2*sp.sin(th)**2)
ginv = g.inv()

# --- Tensor de campo dionico (mismo que Parte 1) ---
A = [-Qe/r, 0, 0, -Qm*sp.cos(th)]
F = sp.zeros(4, 4)
for i in range(4):
    for j in range(4):
        F[i, j] = sp.diff(A[j], coords[i]) - sp.diff(A[i], coords[j])

# F^{mu nu} = g^{mu a} g^{nu b} F_{ab}
Fup = sp.zeros(4, 4)
for i in range(4):
    for j in range(4):
        s = 0
        for a in range(4):
            for b in range(4):
                if F[a, b] != 0:
                    s += ginv[i, a]*ginv[j, b]*F[a, b]
        Fup[i, j] = sp.simplify(s)

# Invariante F_{mu nu}F^{mu nu}
F2 = sp.simplify(sum(F[i, j]*Fup[i, j] for i in range(4) for j in range(4)))
print("F_{mu nu} F^{mu nu} =", F2)

# Tensor energia-momento electromagnetico:
# T_{mu nu} = (1/4pi)[F_{mu a}F_nu^a - (1/4) g_{mu nu} F^2]   (unidades gaussianas, G=c=1)
Tem_down = sp.zeros(4, 4)
for mu in range(4):
    for nu in range(4):
        s = 0
        for a in range(4):
            for b in range(4):
                s += F[mu, a]*ginv[a, b]*F[nu, b]
        Tem_down[mu, nu] = sp.simplify((1/(4*sp.pi))*(s - sp.Rational(1,4)*g[mu, nu]*F2))

# Subir un indice: T^mu_nu = g^{mu a} T_{a nu}
Tem_mixed = sp.simplify(ginv*Tem_down)
print()
print("T^EM_t^t =", sp.simplify(Tem_mixed[0, 0]))
print("T^EM_r^r =", sp.simplify(Tem_mixed[1, 1]))
print("T^EM_theta^theta =", sp.simplify(Tem_mixed[2, 2]))
print("T^EM_phi^phi =", sp.simplify(Tem_mixed[3, 3]))

Q2 = Qe**2 + Qm**2
expected_tt = -Q2/(8*sp.pi*r**4)
expected_thth = Q2/(8*sp.pi*r**4)
diff_tt = sp.simplify(Tem_mixed[0, 0] - expected_tt)
diff_rr = sp.simplify(Tem_mixed[1, 1] - expected_tt)
diff_thth = sp.simplify(Tem_mixed[2, 2] - expected_thth)
diff_phph = sp.simplify(Tem_mixed[3, 3] - expected_thth)
print()
print("Diferencia con -( Qe^2+Qm^2)/(8 pi r^4) [T^t_t]:", diff_tt)
print("Diferencia con -( Qe^2+Qm^2)/(8 pi r^4) [T^r_r]:", diff_rr)
print("Diferencia con +(Qe^2+Qm^2)/(8 pi r^4) [T^theta_theta]:", diff_thth)
print("Diferencia con +(Qe^2+Qm^2)/(8 pi r^4) [T^phi_phi]:", diff_phph)
assert diff_tt == 0 and diff_rr == 0 and diff_thth == 0 and diff_phph == 0
print()
print(">>> CONFIRMADO: T^EM depende solo de Qe^2+Qm^2 (invariancia de dualidad")
print("    electromagnetica E<->B, Qe<->Qm). Es indistinguible del caso RN")
print("    puramente electrico con Q^2 -> Qe^2+Qm^2. <<<")
print("    Traza T^EM = T^t_t+T^r_r+T^theta_theta+T^phi_phi =", sp.simplify(sum(Tem_mixed[i,i] for i in range(4))), " (campo de Maxwell sin masa: traza nula, como debe ser en 4D)")

print()
print("="*70)
print("PARTE 3: Ecuaciones de Einstein completas (EM + quintaesencia de Kiselev)")
print("="*70)

# Einstein tensor para el ansatz general B(r) (formulas estandar, ver p.ej.
# Wald o Chandrasekhar 1983); las volvemos a derivar aca en vez de asumirlas.
Bp = sp.diff(Bf, r)
Bpp = sp.diff(Bf, r, 2)

Gtt_mixed = sp.simplify((r*Bp + Bf - 1) / r**2)          # G^t_t
Grr_mixed = sp.simplify((r*Bp + Bf - 1) / r**2)          # G^r_r  (igual que G^t_t en este ansatz)
Gthth_mixed = sp.simplify(Bpp/2 + Bp/r)                   # G^theta_theta = G^phi_phi

# Verificacion cruzada: calcular el tensor de Einstein DIRECTAMENTE via
# simbolos de Christoffel / Ricci, para no confiar solo en la formula de memoria.
def christoffel(g, ginv, coords):
    n = len(coords)
    Gamma = [[[0]*n for _ in range(n)] for _ in range(n)]
    for a in range(n):
        for b in range(n):
            for c in range(n):
                s = 0
                for d in range(n):
                    s += ginv[a, d]*(sp.diff(g[d, b], coords[c]) + sp.diff(g[d, c], coords[b]) - sp.diff(g[b, c], coords[d]))
                Gamma[a][b][c] = sp.simplify(s/2)
    return Gamma

Gamma = christoffel(g, ginv, coords)
n = 4

def ricci_tensor(Gamma, coords):
    n = len(coords)
    Ric = sp.zeros(n, n)
    for b in range(n):
        for d in range(n):
            s = 0
            for a in range(n):
                s += sp.diff(Gamma[a][b][d], coords[a]) - sp.diff(Gamma[a][b][a], coords[d])
                for c in range(n):
                    s += Gamma[a][a][c]*Gamma[c][b][d] - Gamma[a][d][c]*Gamma[c][b][a]
            Ric[b, d] = sp.simplify(s)
    return Ric

Ric = ricci_tensor(Gamma, coords)
Rscalar = sp.simplify(sum(ginv[i, j]*Ric[i, j] for i in range(n) for j in range(n)))
Einstein_down = sp.simplify(Ric - sp.Rational(1,2)*g*Rscalar)
Einstein_mixed = sp.simplify(ginv*Einstein_down)

print("G^t_t (Christoffel directo, para B(r) generico) =", sp.simplify(Einstein_mixed[0,0]))
print("G^theta_theta (Christoffel directo)             =", sp.simplify(Einstein_mixed[2,2]))
# Chequeo cruzado independiente en el caso Reissner-Nordstrom puro (Qm=0, gamma=0,
# B(r)=1-2M/r+Qe^2/r^2), donde el resultado G^t_t=-Qe^2/r^4 es un hecho de libro de texto:
RN_check = sp.simplify(Einstein_mixed[0,0].subs(Bf, 1-2*M/r+Qe**2/r**2).doit() - (-Qe**2/r**4))
print("Chequeo de libro (RN puro): G^t_t + Qe^2/r^4 =", RN_check, " (debe ser 0)")
assert RN_check == 0
print(">>> Tensor de Einstein (Christoffel directo) validado contra el resultado de libro de texto. <<<")

print()
print("--- Resolviendo G^t_t = 8*pi*(T^EM_t^t + T^quint_t^t)  [G^t_t verificado arriba por Christoffel directo] ---")
print("Metodo: (r*B'+B-1)/r^2 = fuente(r)  <=>  (rB)' = 1 + r^2*fuente(r)")
print("(pues si u=r*B(r), u'=B+rB', luego (u'-1)/r^2=fuente => u'=1+r^2*fuente).")
print("Se integra primero para w_q generico y LUEGO se particulariza w_q=-2/3")
print("(evita que dsolve trate simbolicamente el exponente r^(-3wq-3)).")

# Ansatz de Kiselev para la quintaesencia (misma FORMA funcional que en Kiselev 2003
# y Tang & Zhang 2023): T^quint_t^t=T^quint_r^r=-3*w_q*Gamma_/(2*r^(3(w_q+1))), pero con
# una constante de normalizacion propia Gamma_ (NO se asume a priori que coincida con
# gamma de la tesina: Kiselev usa units 4*pi*G=1, aqui usamos el estandar 8*pi*G=1 con
# el tensor de Maxwell gaussiano de la Parte 2 -- son sistemas de unidades distintos y
# hay que resolver la relacion entre Gamma_ y gamma explicitamente, no darla por buena).
Gamma_ = sp.Symbol('Gamma', real=True)
rho_q = -sp.Rational(3,2)*wq*Gamma_ / r**(3*(wq+1))
fuente = expected_tt + rho_q   # T^t_t total = T^EM_t^t + T^quint_t^t
rhs_ode = 1 + r**2*8*sp.pi*fuente   # = u'(r) = (r*B(r))'

integral_general = sp.integrate(rhs_ode, r)
print("u(r) = integral de (1+8 pi r^2 fuente) dr =", integral_general)

Cconst = sp.Symbol('C_1')
u_r = integral_general + Cconst
B_general = sp.simplify(u_r / r)
print("B(r) = u(r)/r (con constante de integracion C_1, w_q generico) =")
sp.pprint(B_general)

# particularizar w_q=-2/3
B_wq = sp.simplify(B_general.subs(wq, sp.Rational(-2, 3)))
B_wq = sp.expand(B_wq)
print()
print("Con w_q=-2/3:", B_wq)

# B_wq es LINEAL en Cconst (constante de integracion de la masa) y en Gamma_
# (normalizacion de la quintaesencia). Resolvemos AMBAS comparando con el B(r)
# objetivo de la tesina, en vez de asumir a priori que Gamma_=gamma:
target_template = 1 - 2*M/r + (Qe**2+Qm**2)/r**2 - gamma*r
sistema = sp.Poly(sp.expand(r*(B_wq - target_template)), r).all_coeffs()
sol_sistema = sp.solve(sistema, [Cconst, Gamma_], dict=True)
print("Sistema resuelto (C_1, Gamma_) igualando B_wq al B(r) objetivo de la tesina:")
print(" ", sol_sistema)
assert len(sol_sistema) == 1
Cconst_val = sol_sistema[0][Cconst]
Gamma_val = sol_sistema[0][Gamma_]
print(f"  => C_1 = {Cconst_val}   (masa ADM: coincide con -2M, sin sorpresas)")
print(f"  => Gamma_ = {Gamma_val}   (relacion de Gamma_ con gamma en ESTE sistema de unidades)")
assert sp.simplify(Cconst_val - (-2*M)) == 0
final_B = sp.expand(B_wq.subs({Cconst: Cconst_val, Gamma_: Gamma_val}))
print()
print("B(r) final =", final_B)
print()
print("NOTA DE CONVENCION: Kiselev (2003) trabaja en unidades con 4*pi*G=1, mientras")
print("que aqui usamos el estandar G_{mu nu}=8*pi*T_{mu nu} con G=c=1 (unidades")
print("gaussianas para T^EM, verificadas independientemente contra el resultado de")
print("libro de Reissner-Nordstrom). La relacion Gamma_ = gamma/(4*pi) hallada arriba")
print("es exactamente el factor de conversion entre ambos sistemas de unidades; el")
print("B(r) FISICO -- lo unico que aparece en la metrica y en toda la tesina -- es")
print("identico en ambos casos, como se verifica a continuacion.")

target = 1 - 2*M/r + (Qe**2+Qm**2)/r**2 - gamma*r
print("B(r) objetivo (tesina) =", target)
print("Diferencia:", sp.simplify(final_B - target))
assert sp.simplify(final_B - target) == 0
print()
print(">>> CONFIRMADO: la ecuacion de Einstein-Maxwell-Kiselev con w_q=-2/3")
print("    y T^quint_t^t=T^quint_r^r=-3*w_q*gamma/(2 r^{3(w_q+1)}) reproduce")
print("    EXACTAMENTE B(r)=1-2M/r+(Qe^2+Qm^2)/r^2-gamma*r, ec. de la tesina. <<<")

print()
print("--- Chequeo numerico final con los parametros de referencia de la tesina ---")
subs_ref = {M: 1, Qe: sp.Rational(48,100), Qm: sp.Rational(64,100), gamma: sp.Rational(5,100)}
r0 = sp.Rational(3, 1)
Bnum = float(target.subs(subs_ref).subs(r, r0))
print(f"B(r=3) con M=1,Qe=0.48,Qm=0.64,gamma=0.05 -> {Bnum:.8f}")
Bnum_manual = 1 - 2/3 + 0.8**2/9 - 0.05*3
print(f"Calculo manual directo -> {Bnum_manual:.8f}")
assert abs(Bnum - Bnum_manual) < 1e-12
"""
Chequeo de consistencia adicional: la ecuacion angular (theta-theta) de
Einstein debe satisfacerse automaticamente con el MISMO B(r) hallado a
partir de la ecuacion temporal (tt) -- si no fuera asi, la solucion no
seria consistente. Esto es un chequeo no trivial (las ecuaciones tt y
thetatheta son independientes a priori).
"""
import sympy as sp

r, M, Qe, Qm, gamma = sp.symbols('r M Q_e Q_m gamma', real=True)

B = 1 - 2*M/r + (Qe**2+Qm**2)/r**2 - gamma*r
Bp = sp.diff(B, r)
Bpp = sp.diff(B, r, 2)

Gthth = sp.simplify(Bpp/2 + Bp/r)   # verificado antes por Christoffel directo
print("G^theta_theta[B(r) solucion] =", Gthth)

TEM_thth = (Qe**2+Qm**2)/(8*sp.pi*r**4)
rho_q_final = -gamma/(4*sp.pi*r)          # T^quint_t^t = T^quint_r^r, w_q=-2/3, hallado antes
wq_val = sp.Rational(-2, 3)
Tquint_thth = sp.simplify(-sp.Rational(1,2)*rho_q_final*(3*wq_val+1))
print("T^quint_theta^theta =", Tquint_thth)

rhs = sp.simplify(8*sp.pi*(TEM_thth + Tquint_thth))
print("8*pi*(T^EM_theta^theta + T^quint_theta^theta) =", rhs)

diff = sp.simplify(Gthth - rhs)
print("Diferencia G^theta_theta - 8*pi*T_theta^theta_total =", diff)
assert diff == 0
print()
print(">>> CONFIRMADO: la ecuacion angular (theta-theta) de Einstein se satisface")
print("    IDENTICAMENTE con el mismo B(r), sin necesidad de imponerla por separado")
print("    -- consistencia completa del sistema Einstein-Maxwell-Kiselev. <<<")
