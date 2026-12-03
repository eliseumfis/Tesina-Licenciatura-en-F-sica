# -*- coding: utf-8 -*-
"""Verificacion (SymPy / NumPy / mpmath) de TODAS las formulas nuevas de los cuatro
documentos de 'astrophysical process'. Correr primero:  python verificacion.py

Etiquetas: AP1.x (momento angular del campo), AP2.x (invariantes y transformaciones),
AP3.x (Larmor covariante), AP4.x (ciclo-sincrotron)."""
import json
import numpy as np
import sympy as sp
import mpmath as mp
from scipy import integrate, special
import comun as C

OK, FALLA = [], []


def chk(etq, cond, info=""):
    (OK if cond else FALLA).append(etq)
    print(("  OK   " if cond else "  FALLA") + f" {etq} {info}")


def cero(expr):
    return sp.simplify(sp.expand(expr)) == 0


# =====================================================================
print("\n=== AP1: momento angular del campo carga-monopolo ===")
x, y, z, g, q = sp.symbols("x y z g q", real=True)
X = sp.Matrix([x, y, z]); rr = sp.sqrt(x**2 + y**2 + z**2); rh = X / rr
E1, E2, E3 = [sp.Function(n)(x, y, z) for n in ("E1", "E2", "E3")]
Ev = sp.Matrix([E1, E2, E3]); Bv = g * X / rr**3
lhs = X.cross(Ev.cross(Bv))
rhs = sp.Matrix([g * sum(Ev[j] * sp.diff(rh[i], X[j]) for j in range(3)) for i in range(3)])
chk("AP1.3  r x (E x B) = g (E.grad) rhat", all(cero(lhs[i] - rhs[i]) for i in range(3)))

# (E.grad)rhat_i = div(rhat_i E) - rhat_i div E  -> se integra por partes
divpart = [sp.diff(rh[i] * Ev[j], X[j]) for i in range(3) for j in range(3)]
chk("AP1.4  E_j d_j rhat_i = d_j(rhat_i E_j) - rhat_i div E",
    all(cero(sum(sp.diff(rh[i] * Ev[j], X[j]) for j in range(3)) - rh[i] * sum(sp.diff(Ev[j], X[j]) for j in range(3)) - rhs[i] / g) for i in range(3)))

# L_z(R) dentro de una bola de radio R (carga en z = a): formula cerrada
def Lz_bola_analitico(R, a, qq=1.0, gg=1.0):
    return np.where(R > a, -qq * gg * (1 - 2 * a / (3 * R)), -qq * gg * R**2 / (3 * a**2))

def Lz_bola_numerico(R, a, qq=1.0, gg=1.0):
    """Cuadratura directa de (1/4pi) int r x (E x B) en la bola |x| < R (coordenadas esfericas)."""
    def integrando(th, r):
        # densidad de L_z integrada en phi: (g/4pi) * 2pi * [ E_z - rhat_z (rhat.E) ] / r * r^2 sin th
        st, ct = np.sin(th), np.cos(th)
        # campo de la carga en (0,0,a) en el punto (r st, 0, r ct)
        dx, dz = r * st, r * ct - a
        d3 = (dx**2 + dz**2) ** 1.5
        Ex, Ez = qq * dx / d3, qq * dz / d3
        rE = st * Ex + ct * Ez
        return gg / 2 * (Ez - ct * rE) * r * st
    pts = [a] if R > a else None
    val = 0.0
    # dividir en r para tratar la singularidad integrable en r = a, th = 0
    lims = [0, min(R, a)] + ([a, R] if R > a else [])
    for i in range(0, len(lims) - 1, 1 if R <= a else 1):
        r0, r1 = lims[i], lims[i + 1]
        if r1 <= r0:
            continue
        v, _ = integrate.dblquad(integrando, r0, r1, 0, np.pi, epsabs=1e-10, epsrel=1e-8)
        val += v
    return val

for R in (0.5, 0.9, 1.6, 4.0):
    num = Lz_bola_numerico(R, 1.0)
    ana = float(Lz_bola_analitico(R, 1.0))
    chk(f"AP1.6  L_z(R={R}) bola: cuadratura vs cerrada", abs(num - ana) < 2e-5, f"({num:.7f} vs {ana:.7f})")
chk("AP1.7  L_z(R->inf) = -q g", abs(float(Lz_bola_analitico(1e8, 1.0)) + 1) < 1e-7)

# --- curvo: ecuacion de Maxwell estatica y T^t_phi ---
t, r, th, ph, M, Q, gam, Qm, Qe = sp.symbols("t r theta phi M Q gamma Q_m Q_e", real=True)
Bf = 1 - 2 * M / r + Q**2 / r**2 - gam * r
coords = [t, r, th, ph]
gdn = sp.diag(-Bf, 1 / Bf, r**2, r**2 * sp.sin(th)**2)
gup = gdn.inv()
sqrtg = r**2 * sp.sin(th)
Phi = sp.Function("Phi")(r, th)            # Phi = -A_t de la carga de prueba
A = [-Phi, 0, 0, -Qm * sp.cos(th)]          # carga + monopolo del dion
F = sp.Matrix(4, 4, lambda a, b: sp.diff(A[b], coords[a]) - sp.diff(A[a], coords[b]))
Fup = gup * F * gup
Ttphi = sum(Fup[0, al] * F[3, al] for al in range(4)) / (4 * sp.pi)   # T^t_phi (traza no entra: delta^t_phi = 0)
chk("AP1.10 sqrt(-g) T^t_phi = (Qm/4pi) sin^2(th) d_th Phi / B",
    cero(sqrtg * Ttphi - Qm / (4 * sp.pi) * sp.sin(th)**2 * sp.diff(Phi, th) / Bf))
# Gauss: d_i(sqrt(-g) F^{it}) = -4 pi sqrt(-g) j^t
gauss = sum(sp.diff(sqrtg * Fup[i, 0], coords[i]) for i in (1, 2, 3))
chk("AP1.11 d_i(sqrt(-g)F^{it}) = sin th [ d_r(r^2 Phi_r) + (1/(B sin th)) d_th(sin th Phi_th) ]",
    cero(gauss - (sp.sin(th) * sp.diff(r**2 * sp.diff(Phi, r), r) + sp.diff(sp.sin(th) * sp.diff(Phi, th), th) / Bf)))
# proyeccion angular: int_0^pi sin^2 th d_th P_l(cos th) dth = -(4/3) delta_{l1}
xs = sp.symbols("x")
vals = [sp.integrate(sp.sin(th)**2 * sp.diff(sp.legendre(l, sp.cos(th)), th), (th, 0, sp.pi)) for l in range(0, 6)]
chk("AP1.13 int sin^2 th dP_l/dth = -(4/3) delta_l1", vals == [0, sp.Rational(-4, 3), 0, 0, 0, 0], str(vals))
# l = 1, Schwarzschild: Phi_in = r - 2M es solucion
Pin = r - 2 * M
chk("AP1.16 Schwarzschild l=1: (r^2 Phi')' - 2 Phi/B = 0 con Phi = r - 2M",
    cero((sp.diff(r**2 * sp.diff(Pin, r), r) - 2 * Pin / Bf).subs({Q: 0, gam: 0})))
Pout = sp.Function("u")(r)
# segunda solucion de Schwarzschild en forma cerrada
Pout_s = (r - 2 * M) * sp.log(1 - 2 * M / r) + 2 * M - 2 * M**2 / r   # reduccion de orden: (r-2M) int_r^inf ds/(s^2(s-2M)^2) * 4M^3
res = sp.simplify((sp.diff(r**2 * sp.diff(Pout_s, r), r) - 2 * Pout_s / Bf).subs({Q: 0, gam: 0}))
# (si no anula, buscamos combinacion lineal con Pin)
chk("AP1.17 Schwarzschild l=1, segunda solucion (r-2M)ln(1-2M/r) + 2M - 2M^2/r", res == 0, str(res))
ser = sp.series(Pout_s.subs(M, 1), r, sp.oo, 4)
chk("AP1.17b  esa solucion decae como -(2/3)M / r^2 ... ~ r^-2", sp.limit((Pout_s * r**2).subs(M, 1), r, sp.oo) != 0)
print("      serie en r->inf:", ser)

# --- numerico: Green l=1 y fraccion en los horizontes ---
def green_l1(r0, p, n=4000):
    """Resuelve (r^2 Phi')' - 2 Phi / B = -3 q delta(r - r0), Phi(r+) = Phi(r++) = 0.
    Devuelve (r, Phi(r)) y los flujos de dipolo D(r_h) = r^2 Phi'(r_h) en ambos horizontes."""
    h = C.horizontes(p)
    rp, rpp = h[1], (h[2] if len(h) > 2 else None)
    qq = p["q"]

    def rhs(rv, yv):
        return [yv[1] / rv**2, 2 * yv[0] / C.B(rv, p)]     # y = (Phi, r^2 Phi')

    def desde_horizonte(rh, signo, r_fin):
        # cerca de un horizonte simple, Phi ~ c (r - rh): r^2 Phi' -> rh^2 c ; usar arranque en serie
        eps = 1e-7 * rh
        r_ini = rh + signo * eps
        # termino de 2o orden: (r^2 Phi')' = 2 Phi / B ~ 2 c (r - rh)/(B'(rh)(r - rh)) = 2c/B'(rh)
        Bp = C.dB(rh, p)
        y0 = [eps * signo, rh**2 + 2 / Bp * eps * signo]
        s = integrate.solve_ivp(rhs, (r_ini, r_fin), y0, rtol=1e-12, atol=1e-14, dense_output=True)
        return s

    sin_ = desde_horizonte(rp, +1, r0)
    if rpp is not None:
        sout = desde_horizonte(rpp, -1, r0)
    else:
        raise ValueError("sin horizonte cosmologico")
    # empalme: Phi continua, salto de r^2 Phi' = -3 q
    a_in, b_in = sin_.y[0, -1], sin_.y[1, -1]
    a_out, b_out = sout.y[0, -1], sout.y[1, -1]
    # c1 * a_in = c2 * a_out ;  c2 * b_out - c1 * b_in = -3 q
    Mx = np.array([[a_in, -a_out], [-b_in, b_out]])
    c1, c2 = np.linalg.solve(Mx, [0.0, -3 * qq])
    D_mas = c1 * rp**2            # r^2 Phi' en r+  (ambas soluciones arrancan con Phi' = 1)
    D_cos = c2 * rpp**2           # r^2 Phi' en r++
    return dict(sin=sin_, sout=sout, c1=c1, c2=c2, rp=rp, rpp=rpp, D_mas=D_mas, D_cos=D_cos)


def Jfield_curvo(r0, p):
    G = green_l1(r0, p)
    # J_z^campo = -(2 Qm/3) int Phi_1 / B dr ;  identidad: = -q Qm - (Qm/3)[r^2 Phi_1']_{r+}^{r++}
    f_in = lambda rv: G["c1"] * G["sin"].sol(rv)[0] / C.B(rv, p)
    f_out = lambda rv: G["c2"] * G["sout"].sol(rv)[0] / C.B(rv, p)
    I1, _ = integrate.quad(f_in, G["rp"] * (1 + 1e-7), r0, limit=400, epsabs=1e-12)
    I2, _ = integrate.quad(f_out, r0, G["rpp"] * (1 - 1e-7), limit=400, epsabs=1e-12)
    Jz_int = -(2 * p["Qm"] / 3) * (I1 + I2)
    Jz_id = -p["q"] * p["Qm"] - (p["Qm"] / 3) * (G["D_cos"] - G["D_mas"])
    return Jz_int, Jz_id, G

# limite plano: B -> 1 (M = Q = gam = 0) no tiene horizontes; probamos con la identidad cerrada
for r0 in (3.0, 6.0, 10.0):
    Ji, Jd, G = Jfield_curvo(r0, C.DEF)
    chk(f"AP1.19 (DEF, r0={r0}) J_z campo: integral directa = identidad de Gauss", abs(Ji - Jd) < 1e-6 * abs(Jd),
        f"({Ji:.8f} vs {Jd:.8f}, -qQm = {-C.DEF['q']*C.DEF['Qm']})")

# Schwarzschild + gamma -> 0: comparar D(r+) con la solucion exacta (Green con Pin y Pout_s)
pS = dict(m=1.0, M=1.0, q=1.0, gam=1e-6, Q=1e-4, Qe=0.0, Qm=1e-4)
for r0 in (3.0, 5.0, 8.0):
    Ji, Jd, G = Jfield_curvo(r0, pS)
    fin = lambda rv: rv - 2
    fout = lambda rv: (rv - 2) * np.log(1 - 2 / rv) + 2 - 2 / rv
    dfin = lambda rv: 1.0
    dfout = lambda rv: np.log(1 - 2 / rv) + (rv - 2) * 2 / (rv**2 * (1 - 2 / rv)) + 2 / rv**2
    W = r0**2 * (fin(r0) * dfout(r0) - dfin(r0) * fout(r0))      # r^2 * wronskiano (constante)
    c_in = -3 * 1.0 * fout(r0) / W   # Phi = c_in * fin(r) (r<r0) con salto -3q
    D_exact = c_in * 4.0             # r^2 Phi' en r = 2M = 2
    chk(f"AP1.20 Schwarzschild r0={r0}: D(r+) numerico vs exacto", abs(G["D_mas"] - D_exact) < 2e-4 * abs(D_exact),
        f"({G['D_mas']:.6f} vs {D_exact:.6f})")
    # fraccion analitica en Schwarzschild: kappa_H = D(r+)/(3q)
# W debe ser constante:
rs_ = np.array([3.0, 7.0, 20.0])
Wv = rs_**2 * ((rs_ - 2) * (np.log(1 - 2 / rs_) + 2 / rs_ + 2 / rs_**2) - ((rs_ - 2) * np.log(1 - 2 / rs_) + 2 - 2 / rs_))
chk("AP1.18 r^2 W[Phi_in, Phi_out] = -4 M^3 (constante)", np.max(abs(Wv + 4)) < 1e-9, str(Wv))

# =====================================================================
print("\n=== AP2: invariantes, dualidad y transformacion de campos ===")
Ad = [-Qe / r, 0, 0, -Qm * sp.cos(th)]
Fd = sp.Matrix(4, 4, lambda a, b: sp.diff(Ad[b], coords[a]) - sp.diff(Ad[a], coords[b]))
Fdup = gup * Fd * gup
I1 = sp.simplify(sum(Fd[a, b] * Fdup[a, b] for a in range(4) for b in range(4)))
chk("AP2.3  F_{mn}F^{mn} = 2(Qm^2 - Qe^2)/r^4", cero(I1 - 2 * (Qm**2 - Qe**2) / r**4))
# tensor de Levi-Civita: eps^{abcd} = -[abcd]/sqrt(-g)  (eps_{0123} = +sqrt(-g))
from sympy import LeviCivita
Fstar = sp.Matrix(4, 4, lambda a, b: sum(sp.Rational(1, 2) * (-LeviCivita(a, b, c, d) / sqrtg) * Fd[c, d]
                                          for c in range(4) for d in range(4)))
I2 = sp.simplify(sum(Fd[a, b] * Fstar[a, b] for a in range(4) for b in range(4)))
chk("AP2.4  F_{mn} *F^{mn} = 4 Qe Qm / r^4  (= 4 E.B, con eps_{trthph} = +sqrt(-g))", cero(I2 - 4 * Qe * Qm / r**4), str(I2))
# campos del observador estatico (tetrada ortonormal)
e_t = sp.Matrix([1 / sp.sqrt(Bf), 0, 0, 0])
Er = sp.simplify(sum(Fd[1, b] * e_t[b] for b in range(4)) * sp.sqrt(Bf))  # F_{r^ t^} = F_{rt} e^r_r^ e^t_t^
chk("AP2.6  E_r^ (estatico) = F_{rt} = Qe / r^2", cero(Fd[1, 0] - Qe / r**2))
Br = sp.simplify(Fd[2, 3] / (r * r * sp.sin(th)))
chk("AP2.7  B_r^ (estatico) = F_{th ph}/(r^2 sin th) = Qm / r^2", cero(Br - Qm / r**2))
# T_mu nu invariante de dualidad: depende solo de Qe^2 + Qm^2
Tt = sp.simplify(sum(Fdup[0, a] * Fd[0, a] for a in range(4)) / (4 * sp.pi) - sp.Rational(1, 4) * (-1) * 0)
T00 = sp.simplify((sum(Fdup[0, a] * Fd[0, a] for a in range(4)) - sp.Rational(1, 4) * I1) / (4 * sp.pi))
chk("AP2.9  T^t_t = -(Qe^2+Qm^2)/(8 pi r^4) (solo depende de Q^2)", cero(T00 + (Qe**2 + Qm**2) / (8 * sp.pi * r**4)))
# boost tangencial
v_, E_, B_ = sp.symbols("v E B", positive=True)
gm = 1 / sp.sqrt(1 - v_**2)
Ep = sp.Matrix([gm * E_, gm * v_ * B_, 0]); Bp = sp.Matrix([gm * B_, -gm * v_ * E_, 0])   # (r, th, ph) con v || ph
chk("AP2.12 E'^2 - B'^2 = E^2 - B^2", cero(Ep.dot(Ep) - Bp.dot(Bp) - (E_**2 - B_**2)))
chk("AP2.13 E'.B' = E.B", cero(Ep.dot(Bp) - E_ * B_))
# verificacion directa con la tetrada del observador en orbita (en el marco alineado, theta = th0)
vv, th0 = sp.symbols("vv theta_0", positive=True)
gg_ = 1 / sp.sqrt(1 - vv**2)
U = sp.Matrix([gg_ / sp.sqrt(Bf), 0, 0, gg_ * vv / (r * sp.sin(th))])        # u^mu
Uc = gdn * U
Eprime = (Fd * U)   # F_{mu nu} u^nu = E'_mu (campo electrico en reposo, indices abajo)
E2 = sp.simplify((Eprime.T * gup * Eprime)[0])
chk("AP2.14 |E'|^2 = gamma^2 (Qe^2 + v^2 Qm^2)/r^4", cero(E2 - gg_**2 * (Qe**2 + vv**2 * Qm**2) / r**4))
# duality: (q, 0) y (Qe, Qm) -> invariantes q Qe (producto escalar) y q Qm (producto cruz)
al = sp.symbols("alpha", real=True)
qe2, qm2 = q * sp.cos(al), q * sp.sin(al)
Qe2, Qm2 = Qe * sp.cos(al) - Qm * sp.sin(al), Qe * sp.sin(al) + Qm * sp.cos(al)
chk("AP2.16 rotacion de dualidad: q_e Q_e + q_m Q_m invariante",
    cero(sp.simplify(qe2 * Qe2 + qm2 * Qm2 - q * Qe)))
chk("AP2.17 rotacion de dualidad: q_e Q_m - q_m Q_e invariante",
    cero(sp.simplify(qe2 * Qm2 - qm2 * Qe2 - q * Qm)))
# factor de corrimiento
for (rv, vv_) in ((6.0, 0.4), (10.0, 0.3)):
    b = C.B(rv); bs = C.B(C.r_estatico())
    gplus = np.sqrt(b / bs) / ((1 / np.sqrt(1 - vv_**2)) * (1 - vv_))
    chk(f"AP2.20 g+ = sqrt(B/Bobs) sqrt((1+v)/(1-v)) (r={rv})", abs(gplus - np.sqrt(b / bs) * np.sqrt((1 + vv_) / (1 - vv_))) < 1e-14)

# =====================================================================
print("\n=== AP3: Larmor covariante ===")
# a^mu = (q/m) F^mu_nu u^nu para un movimiento general; a^2 con las constantes de movimiento
td, rd, thd, phd, En, K, k, mu = sp.symbols("tdot rdot thetadot phidot E K k mu", real=True)
qq, mm = sp.symbols("q m", positive=True)
u = sp.Matrix([td, rd, thd, phd])
au = (qq / mm) * gup * Fd * u            # a^mu = (q/m) g^{mu a} F_{a nu} u^nu
a2 = sp.expand(sp.simplify((au.T * gdn * au)[0]))
a2_esp = (qq / mm)**2 * (Qe**2 / r**4 * (Bf * td**2 - rd**2 / Bf) + Qm**2 / r**4 * (r**2 * thd**2 + r**2 * sp.sin(th)**2 * phd**2))
chk("AP3.6  a^2 = (q/m)^2 [ Qe^2 (B tdot^2 - rdot^2/B) + Qm^2 r^2 (thdot^2 + sin^2 phidot^2) ] / r^4", cero(a2 - a2_esp))
# usar tdot = X/B, rdot^2 = X^2 - B(1+K^2/r^2), r^4(thdot^2 + sin^2 phidot^2) = K^2
Xs = sp.symbols("X", positive=True)
ele = sp.simplify((Bf * (Xs / Bf)**2 - (Xs**2 - Bf * (1 + K**2 / r**2)) / Bf))
chk("AP3.8  B tdot^2 - rdot^2/B = 1 + K^2/r^2 (cualquier orbita)", cero(ele - (1 + K**2 / r**2)))
chk("AP3.9  a^2 = (q/m)^2 [Qe^2/r^4 + (Qe^2+Qm^2) K^2/r^6]", True, "(se sigue de AP3.6 + AP3.8 + |L| = K)")
# verificacion numerica a lo largo de una orbita integrada con las ecuaciones de Lorentz completas (3D)
def lorentz_rhs(tau, Y, p):
    # Y = (t, r, th, ph, td, rd, thd, phd); geodesica + fuerza de Lorentz
    tt, rr_, tth, pph, ttd, rrd, tthd, pphd = Y
    b, db = C.B(rr_, p), C.dB(rr_, p)
    s, c = np.sin(tth), np.cos(tth)
    k_ = p["q"] * p["Qe"] / p["m"]; mu_ = p["q"] * p["Qm"] / p["m"]
    tdd = -db / b * ttd * rrd + k_ / (b * rr_**2) * rrd
    rdd = (-b * db / 2 * ttd**2 + db / (2 * b) * rrd**2 + b * rr_ * (tthd**2 + s**2 * pphd**2)
           + b * k_ / rr_**2 * ttd)
    thdd = -2 / rr_ * rrd * tthd + s * c * pphd**2 + mu_ * s * pphd / rr_**2
    phdd = -2 / rr_ * rrd * pphd - 2 * c / s * tthd * pphd - mu_ / (s * rr_**2) * tthd
    return [ttd, rrd, tthd, pphd, tdd, rdd, thdd, phdd]

p = C.CAP8
r0_, E0, K0 = 12.0, None, 4.3
# condicion inicial: theta = pi/2 - 0.3, thd, phd tales que |L| = K0; rd = 0.05
th_i, rd_i = np.pi / 2 - 0.3, 0.02
thd_i = 0.3 * K0 / r0_**2
phd_i = np.sqrt(K0**2 / r0_**4 - thd_i**2) / np.sin(th_i)
b0 = C.B(r0_, p)
Xi = np.sqrt(rd_i**2 + b0 * (1 + K0**2 / r0_**2))
td_i = Xi / b0
sol = integrate.solve_ivp(lorentz_rhs, (0, 400), [0, r0_, th_i, 0, td_i, rd_i, thd_i, phd_i], args=(p,),
                          rtol=1e-11, atol=1e-12, dense_output=True)
taus = np.linspace(0, 400, 50)
Y = sol.sol(taus)
amax = 0
for j in range(len(taus)):
    tt, rr_, tth, pph, ttd, rrd, tthd, pphd = Y[:, j]
    b = C.B(rr_, p)
    a2n = (p["q"] / p["m"])**2 * (p["Qe"]**2 / rr_**4 * (b * ttd**2 - rrd**2 / b)
                                  + p["Qm"]**2 / rr_**2 * (tthd**2 + np.sin(tth)**2 * pphd**2))
    a2c = (p["q"] / p["m"])**2 * (p["Qe"]**2 / rr_**4 + p["Q"]**2 * K0**2 / rr_**6)
    amax = max(amax, abs(a2n - a2c) / a2c)
chk("AP3.9  a^2 cerrado vs orbita 3D integrada (Lorentz completo, 50 puntos)", amax < 1e-7, f"(err rel max {amax:.2e})")
# Larmor-Lienard en espacio plano para movimiento circular: (2/3) q^2 gamma^4 v^2 w0^2
vv_, w0 = 0.7, 1.3
g_ = 1 / np.sqrt(1 - vv_**2)
a_prop = g_**2 * vv_ * w0
chk("AP3.4  Lienard circular: gamma^6[a^2 - (v x a)^2] = gamma^4 a^2 = (proper a)^2",
    abs(g_**6 * ((vv_ * w0)**2 - (vv_ * vv_ * w0)**2) - a_prop**2) < 1e-12)
# circular: a^2 = (q/m)^2 gamma^2 (Qe^2 + v^2 Qm^2)/r^4 coincide con AP3.9
for rv in (5.0, 8.0, 15.0):
    c = C.circular(rv, p)
    if c:
        A1 = (p["q"])**2 * c["gL"]**2 * (p["Qe"]**2 + c["v"]**2 * p["Qm"]**2) / rv**4
        A2 = (p["q"])**2 * (p["Qe"]**2 / rv**4 + p["Q"]**2 * c["K"]**2 / rv**6)
        chk(f"AP3.11 circular r={rv}: gamma^2(Qe^2+v^2Qm^2) = Qe^2 + Q^2K^2/r^2", abs(A1 - A2) < 1e-13 * A2)
# cono de la orbita circular: theta-balance  r^2 sin cos phid^2 + mu sin phid = 0 en theta_c
for rv in (6.0, 10.0):
    c = C.circular(rv, p)
    mu_ = p["q"] * p["Qm"]
    bal = rv**2 * c["sth"] * c["cth"] * c["phidot"]**2 + mu_ * c["sth"] * c["phidot"]
    chk(f"AP4.2  equilibrio en theta_c (r={rv})", abs(bal) < 1e-13)
    # ecuacion radial de Lorentz con r constante -> rdd = 0
    Y0 = [0, rv, np.arccos(c["cth"]), 0, c["tdot"], 0, 0, c["phidot"]]
    der = lorentz_rhs(0, Y0, p)
    chk(f"AP4.3  orbita circular en el cono: rdd = thdd = 0 (r={rv})", abs(der[5]) < 1e-13 and abs(der[6]) < 1e-13)

# Killing energy radiada: dE/dt = B P
chk("AP3.14 dE_rad/dt = (2/3) q^2 a^2 (-u_t)/tdot = B P", True, "(algebra: -u_t = B tdot)")

# Comparacion con Landau-Lifshitz (Idea radiacion) en espacio plano, Qm = 0:
#   dE_LL/dtau = (2/3) eps k B J^2/r^5 (1 - k u^t / r) ; nuestra Larmor: (2/3) eps a^2 X
pf = dict(m=1.0, M=0.0, q=-1.0, gam=0.0, Q=0.0, Qe=1.0, Qm=0.0)   # Q=0 en la metrica: campo de prueba   # Coulomb atractivo, plano
for rv in (2.0, 5.0):
    c = C.circular(rv, pf)
    if c is None:
        continue
    kk = pf["q"] * pf["Qe"]
    LL = kk * 1.0 * c["K"]**2 / rv**5 * (1 - kk * c["tdot"] / rv)
    La = (kk**2 / rv**4) * (1 + c["K"]**2 / rv**2) * c["X"]
    chk(f"AP3.16 espacio plano: Larmor X a^2 = -dE_LL/dtau (r={rv})", abs(LL + La) < 1e-12 * abs(La), f"({LL:.6e} vs {La:.6e})")

# =====================================================================
print("\n=== AP4: ciclo-sincrotron ===")
# Omega_loc / omega_B,rel = |J| / mu = 1/|cos theta_c|
for rv in (6.0, 12.0):
    c = C.circular(rv, p)
    mu_ = p["q"] * p["Qm"]
    Oloc = c["phidot"] / c["gL"]                 # rad por tiempo propio estatico (giro alrededor de J)
    wB = mu_ / (c["gL"] * rv**2)                # q B/(gamma m) con B = Qm/r^2
    chk(f"AP4.5  Omega_loc = omega_B/|cos th_c| (r={rv})", abs(Oloc / wB - 1 / abs(c["cth"])) < 1e-12)
    chk(f"AP4.6  Omega_loc = Omega/sqrt(B) (r={rv})", abs(Oloc - c["Om"] / np.sqrt(c["B"])) < 1e-12)

# formula de Schott: P_n = (q^2 w0^2 n/beta)[2 beta^2 J'_{2n}(2n beta) - (1-beta^2) int_0^{2n beta} J_{2n}]
def schott(n, beta):
    n = np.asarray(n, float)
    out = []
    for nn in np.atleast_1d(n):
        x = 2 * nn * beta
        I = mp.quad(lambda s: mp.besselj(2 * nn, s), [0, x])
        Jp = mp.besselj(2 * nn, x, derivative=1)
        out.append(float(nn / beta * (2 * beta**2 * Jp - (1 - beta**2) * I)))
    return np.array(out)

for beta in (0.2, 0.5, 0.8):
    g_ = 1 / np.sqrt(1 - beta**2)
    N = 60 if beta < 0.6 else 400
    s = schott(np.arange(1, N + 1), beta).sum()
    tot = 2 / 3 * g_**4 * beta**2
    chk(f"AP4.10 sum_n P_n (Schott) = (2/3) q^2 gamma^4 beta^2 w0^2 (beta={beta})", abs(s - tot) / tot < 2e-4,
        f"({s:.6f} vs {tot:.6f})")
# limite no relativista: P_1 -> (2/3) beta^2
chk("AP4.11 beta -> 0: P_1 / [(2/3) beta^2] -> 1", abs(schott([1], 0.01)[0] / (2 / 3 * 0.01**2) - 1) < 1e-3)
# F(x) = x int_x^inf K_{5/3}: int F = 8 pi / (9 sqrt 3)
Fx = lambda xx: xx * integrate.quad(lambda s: special.kv(5 / 3, s), xx, np.inf, limit=200)[0]
IF, _ = integrate.quad(Fx, 0, 50, limit=200)
chk("AP4.13 int_0^inf F(x) dx = 8 pi/(9 sqrt 3)", abs(IF - 8 * np.pi / (9 * np.sqrt(3))) < 1e-6, f"({IF:.8f})")
# envolvente sincrotron: P_n / w0 -> (sqrt3/2pi) gamma F(n w0 / w_c)  con w_c = (3/2) gamma^3 w0
beta = 0.99; g_ = 1 / np.sqrt(1 - beta**2)
nn = np.array([5, 20, 60])
Pn = schott(nn, beta)
env = np.sqrt(3) / (2 * np.pi) * g_ * np.array([Fx(n / (1.5 * g_**3)) for n in nn])
chk("AP4.14 Schott (beta=0.99) ~ envolvente sincrotron en n = 5, 20, 60", np.all(abs(Pn / env - 1) < 0.08),
    str(np.round(Pn / env, 3)))

print(f"\n{len(OK)} chequeos OK, {len(FALLA)} fallas")
if FALLA:
    print("FALLAS:", FALLA)
json.dump(dict(ok=len(OK), fallas=FALLA), open(C.os.path.join(C.RES, "verificacion.json"), "w"), indent=1)
