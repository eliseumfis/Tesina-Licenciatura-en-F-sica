#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Capítulo 10 (rotación) — verificación de todas las fórmulas nuevas antes de escribirlas.

Métrica de Newman–Janis (variante de Azreg-Aïnou), M = 1:
    Sigma = r^2 + a^2 cos^2 th,  Delta = r^2 - 2Mr + a^2 + Q^2 - gamma r^3 = gamma D(r),
    A = -(Qe r/Sigma)(dt - a sin^2 dphi) + (Qm cos th/Sigma)(a dt - (r^2+a^2) dphi).
Convenciones de la tesina: P = p - qA, p_t = -E, p_phi = J, Carter K2 (= K^2 de la tesina),
tiempo de Mino d(lambda) = d(tau)/Sigma, m = 1 salvo que se diga.

Bloques (python cap10_verificacion.py A B C D E):
  A  métrica: horizontes, a_max, campo F frente a de Oliveira–Schmidt, dependencia con gamma
  B  sector angular: cuártica Theta_x, ruptura del cono, solución de Weierstrass y límite a -> 0,
     phi_theta(lambda) con funciones de tercera especie
  C  sector radial: R(r) de grado 5, división N/D, t_r y phi_r con Lauricella, límite a -> 0
  D  estados de energía negativa (E_min con u^r = u^th = 0)
  E  precesión nodal frente a Lense–Thirring
"""
import sys
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.integrate import solve_ivp, quad

mp.mp.dps = 30
M = 1
# parámetros por defecto de la tesina
Q0, QE0, QM0, G0, q0 = 0.8, 0.48, 0.64, 0.05, 0.5

r, th, a, x, lam = sp.symbols("r theta a x lambda", real=True)
Ms, Qe, Qm, g, q, E, J, K2 = sp.symbols("M Q_e Q_m gamma q E J K2", real=True)
Q2 = Qe**2 + Qm**2


def ok(nombre, expr):
    s = sp.simplify(sp.expand(expr))
    print(("  [OK] " if s == 0 else "  [FALLA] ") + nombre + ("" if s == 0 else f"  residuo = {s}"))
    return s == 0


def horizontes(a_, Q_, G_):
    rr = np.roots([-G_, 1, -2*M, a_**2 + Q_**2])
    return np.sort(rr[(abs(rr.imag) < 1e-10) & (rr.real > 0)].real)


# =====================================================================
def bloque_A():
    print("\n=== A. Métrica, horizontes y comparación con arXiv:2609.04111 ===")
    Sig = r**2 + a**2*sp.cos(th)**2
    Dl = r**2 - 2*Ms*r + a**2 + Q2 - g*r**3
    At = -Qe*r/Sig + Qm*a*sp.cos(th)/Sig
    Aph = Qe*r*a*sp.sin(th)**2/Sig - Qm*sp.cos(th)*(r**2 + a**2)/Sig
    # componentes de F = dA (t,r,th,ph)
    Frt = sp.diff(At, r) * (-1)          # F_rt = d_r A_t - d_t A_r = d_r A_t ; ojo signo abajo
    Frt = sp.diff(At, r)                 # F_{rt} = ∂_r A_t
    Frph = sp.diff(Aph, r)               # F_{rφ}
    Ftht = sp.diff(At, th)               # F_{θt}
    Fthph = sp.diff(Aph, th)             # F_{θφ}
    # de Oliveira & Schmidt (ec. 43): F = X/Sig^2 dr^(dt - a s^2 dph) - s Y/Sig^2 dth^(a dt - (r^2+a^2) dph)
    X = Qe*(r**2 - a**2*sp.cos(th)**2) - 2*Qm*a*r*sp.cos(th)
    Y = 2*Qe*a*r*sp.cos(th) + Qm*(r**2 - a**2*sp.cos(th)**2)
    s = sp.sin(th)
    oS = {"rt": X/Sig**2, "rph": -a*s**2*X/Sig**2, "tht": -s*Y*a/Sig**2, "thph": s*Y*(r**2 + a**2)/Sig**2}
    nues = {"rt": Frt, "rph": Frph, "tht": Ftht, "thph": Fthph}
    for k in oS:
        ok(f"F_{k} (nuestro dA) = F_{k} de Oliveira–Schmidt", sp.together(nues[k] - oS[k]))
    # Maxwell sin fuentes para cualquier Delta: d_mu(sqrt(-g) F^{mu nu}) = 0 se verificó en Idea rotación.
    print("  a_max(defaults):")
    re = (1 - np.sqrt(1 - 6*G0*M))/(3*G0)
    amax = np.sqrt(2*M*re - re**2 + G0*re**3 - Q0**2)
    print(f"    r_e = {re:.6f}, a_max = {amax:.6f}")
    print("  Horizontes (r_-, r_+, r_c) para M=1, Q=0.8, gamma=0.05:")
    for a_ in [0, 0.2, 0.4, 0.6]:
        h = horizontes(a_, Q0, G0)
        print(f"    a={a_:.1f}: {h}, Omega_H = {a_/(h[1]**2 + a_**2):.6f}")
    print("  Dependencia con gamma (a = 0.4, Q = 0.8): d r_i / d gamma")
    for G_ in [0.03, 0.05]:
        h1, h2 = horizontes(0.4, Q0, G_ - 1e-6), horizontes(0.4, Q0, G_ + 1e-6)
        print(f"    gamma={G_}: ", (h2 - h1)/2e-6)
    # derivada implícita: dr_i/dgamma = r_i^3/Delta'(r_i)
    for a_ in [0.4]:
        h = horizontes(a_, Q0, G0)
        dD = 2*h - 2 - 3*G0*h**2
        print("    analítico r_i^3/Delta'(r_i):", h**3/dD)
    print("  Ergosuperficie en el ecuador (g_tt = 0) para a = 0, 0.3, 0.6:",
          [horizontes(a_*np.cos(np.pi/2), Q0, G0)[1] for a_ in [0, .3, .6]])


# =====================================================================
def theta_coefs(a_, E_, J_, K2_, p_):
    """(dx/dlam)^2 = b4 x^4 + b3 x^3 + b2 x^2 + b1 x + b0, x = cos(theta), p = q Qm, m = 1."""
    C0 = J_ - a_*E_
    return [a_**2*(1 - E_**2), -2*a_*E_*p_, -(K2_ + a_**2 + p_**2 + 2*a_*E_*C0),
            -2*p_*C0, K2_ - C0**2]


def bloque_B():
    print("\n=== B. Sector angular con a != 0 ===")
    p = sp.Symbol("p", real=True)
    T = J - a*E*(1 - x**2) + p*x                      # T(θ) = J - aE sin^2 + qQm cos
    Th = K2 - T**2/(1 - x**2) - a**2*x**2              # Θ(θ) (m = 1)
    Thx = sp.expand(sp.cancel((1 - x**2)*Th))
    b = theta_coefs(a, E, J, K2, p)
    ok("(1-x^2)Θ = Σ b_k x^k", Thx - sum(c*x**k for c, k in zip(b, [4, 3, 2, 1, 0])))
    ok("a = 0: Θ_x = Ξ(ξ) del cap. 5 = -(K²+p²)x² - 2pJx + K² - J²",
       Thx.subs(a, 0) - (-(K2 + p**2)*x**2 - 2*p*J*x + K2 - J**2))
    # L⃗ = r̂ × dr̂/dλ con dθ/dλ y dφ_θ/dλ = T/sin²θ:  |L|² = Θ + T²/sin²θ ;  𝒥⃗ = L⃗ - p r̂
    Jv2 = sp.cancel(Th + T**2/(1 - x**2) + p**2)
    pred = K2 + p**2 - a**2*x**2
    ok("|𝒥⃗|² = K² + q²Qm² - a² cos²θ", Jv2 - pred)
    ok("𝒥_z = L_z - p cosθ = T - p x = J - aE sin²θ", (T - p*x) - (J - a*E*(1 - x**2)))
    # Invariantes de Weierstrass de la cuártica f = b4x^4 + b3x^3 + b2x^2 + b1x + b0
    # f = A0 x^4 + 4A1 x^3 + 6A2 x^2 + 4A3 x + A4
    A0, A1, A2, A3, A4 = b[0], b[1]/4, b[2]/6, b[3]/4, b[4]
    g2 = A0*A4 - 4*A1*A3 + 3*A2**2
    g3 = A0*A2*A4 + 2*A1*A2*A3 - A2**3 - A0*A3**2 - A1**2*A4
    Jc = sp.Symbol("Jc", positive=True)
    g2_0 = sp.simplify(g2.subs(a, 0).subs(K2, Jc**2 - p**2))
    g3_0 = sp.simplify(g3.subs(a, 0).subs(K2, Jc**2 - p**2))
    print("  a = 0: g2 =", g2_0, "  g3 =", g3_0, "  (𝒥⁴/12 y 𝒥⁶/216)")
    ok("a = 0: g2 = 𝒥⁴/12", g2_0 - Jc**4/12)
    ok("a = 0: g3 = 𝒥⁶/216", g3_0 - Jc**6/216)
    z = sp.Symbol("z", positive=True)
    wp_deg = -Jc**2/12 + (Jc**2/4)/sp.sin(Jc*z/2)**2
    ok("℘ degenerado satisface ℘'² = 4℘³ - g2℘ - g3",
       sp.simplify(sp.diff(wp_deg, z)**2 - (4*wp_deg**3 - Jc**4/12*wp_deg - Jc**6/216)))
    # reducción: x = ξ+ + Θ'(ξ+)/(4℘ - Θ''(ξ+)/6) = ξ0 + A cos(𝒥 z)
    xi0, Am = sp.symbols("xi0 A", real=True)
    quad_ = -Jc**2*((x - xi0)**2 - Am**2)
    xp = xi0 + Am
    xsol = xp + sp.diff(quad_, x).subs(x, xp)/(4*wp_deg - sp.diff(quad_, x, 2)/6)
    ok("a = 0: x(λ) de Weierstrass = ξ0 + A cos(𝒥λ) (ec. 5.17)",
       sp.simplify(sp.expand_trig(xsol - (xi0 + Am*sp.cos(Jc*z)))))

    # ---- prueba numérica con a = 0.6 (defaults del sector angular del cap. 5: q=0.5, Qm=0.64, K=4, J=3)
    a_, E_, J_, K2_, p_ = 0.6, 0.95, 3.0, 16.0, q0*QM0
    bb = theta_coefs(a_, E_, J_, K2_, p_)
    roots = np.sort(np.roots(bb).real[abs(np.roots(bb).imag) < 1e-12])
    print("  raíces reales de Θ_x (a=0.6, E=0.95, J=3, K²=16, qQm=0.32):", roots)
    inside = roots[(roots > -1) & (roots < 1)]
    xm, xp_ = inside[0], inside[-1]
    print(f"  banda: θ ∈ [{np.degrees(np.arccos(xp_)):.4f}°, {np.degrees(np.arccos(xm)):.4f}°]"
          f"  (a=0: 52.96°–136.19°)")
    A0n, A1n, A2n, A3n, A4n = bb[0], bb[1]/4, bb[2]/6, bb[3]/4, bb[4]
    g2n = A0n*A4n - 4*A1n*A3n + 3*A2n**2
    g3n = A0n*A2n*A4n + 2*A1n*A2n*A3n - A2n**3 - A0n*A3n**2 - A1n**2*A4n
    fpol = np.poly1d(bb)
    d1, d2 = fpol.deriv(1)(xp_), fpol.deriv(2)(xp_)
    e = np.sort(np.roots([4, 0, -g2n, -g3n]).real)
    print(f"  g2 = {g2n:.10f}, g3 = {g3n:.10f}, raíces e_i = {e}")

    def wp(zz):  # ℘ real con tres raíces reales e1>e2>e3: ℘ = e3 + (e1-e3)/sn^2(√(e1-e3) z, k^2)
        e3_, e2_, e1_ = e
        k2 = (e2_ - e3_)/(e1_ - e3_)
        sn = float(mp.ellipfun("sn", mp.sqrt(e1_ - e3_)*zz, m=k2))
        return e3_ + (e1_ - e3_)/sn**2
    xW = lambda zz: xp_ + d1/(4*wp(zz) - d2/6)
    # ODE: x'' = f'(x)/2 desde x(0) = xp, x'(0) = 0
    sol = solve_ivp(lambda t, y: [y[1], fpol.deriv(1)(y[0])/2], [0, 3], [xp_, 0],
                    rtol=1e-12, atol=1e-13, dense_output=True)
    ts = np.linspace(0.05, 3, 40)
    err = max(abs(sol.sol(t)[0] - xW(t)) for t in ts)
    print(f"  x(λ) Weierstrass vs integración numérica: error máx = {err:.2e}")
    # período en λ: 2ω real = 2K(k)/√(e1-e3);  a = 0: 2π/𝒥
    e3_, e2_, e1_ = e
    Tth = 2*float(mp.ellipk((e2_ - e3_)/(e1_ - e3_)))/np.sqrt(e1_ - e3_)
    Tq = 2*quad(lambda xx: 1/np.sqrt(fpol(xx)), xm, xp_, limit=200)[0]
    print(f"  período Λ_θ = 2K/√(e1-e3) = {Tth:.10f};  2∫dx/√Θ_x = {Tq:.10f};"
          f"  2π/𝒥(a=0) = {2*np.pi/np.sqrt(K2_ + p_**2):.10f}")
    # |𝒥|² a lo largo de la órbita
    J2 = lambda xx: K2_ + p_**2 - a_**2*xx**2
    print(f"  |𝒥|² oscila entre {J2(xm):.6f} y {J2(xp_):.6f}; "
          f"θ_c = arccos(-qQm/|𝒥|) entre {np.degrees(np.arccos(-p_/np.sqrt(J2(xm)))):.4f}° y "
          f"{np.degrees(np.arccos(-p_/np.sqrt(J2(xp_)))):.4f}°")
    # componentes del vector de Poincaré a lo largo de la órbita (con φ_θ): se integran
    def rhs(t, y):
        xx, v, ph = y
        return [v, fpol.deriv(1)(xx)/2, -a_*E_ + (J_ + p_*xx)/(1 - xx**2)]
    s2 = solve_ivp(rhs, [0, 2*Tth], [xp_, 0, 0], rtol=1e-12, atol=1e-13, dense_output=True)
    def Jvec(t):
        xx, v, ph = s2.sol(t)
        st = np.sqrt(1 - xx**2)
        rh = np.array([st*np.cos(ph), st*np.sin(ph), xx])
        thd = -v/st                                   # dθ/dλ
        phd = -a_*E_ + (J_ + p_*xx)/(1 - xx**2)
        drh = (thd*np.array([xx*np.cos(ph), xx*np.sin(ph), -st]) +
               st*phd*np.array([-np.sin(ph), np.cos(ph), 0]))
        return np.cross(rh, drh) - p_*rh, rh
    for t in [0, Tth/4, Tth/2, Tth]:
        Jv, rh = Jvec(t)
        xx = rh[2]
        print(f"    λ={t:.4f}: 𝒥⃗ = {Jv},  r̂·𝒥⃗ = {rh @ Jv:.12f},  |𝒥⃗|² - (K²+p²-a²x²) = "
              f"{Jv @ Jv - J2(xx):.2e},  𝒥_z - (J - aE sin²θ) = {Jv[2] - (J_ - a_*E_*(1 - xx**2)):.2e}")

    # ---- φ_θ(λ): ∫dλ/(1∓x) con funciones de tercera especie (comprobación por cuadratura)
    c6 = d2/6
    for sgn in [+1, -1]:
        # 1/(1 - s x) con x = x1 + N/(4℘ - c):  = 1/(1-s x1) [1 + s N/((1-s x1)(4℘ - c) - s N)]
        wv = (c6 + sgn*d1/(1 - sgn*xp_))/4               # ℘(v_s)
        lhs = quad(lambda t: 1/(1 - sgn*xW(t)), 0.3, 1.7, limit=200)[0]
        rhsI = (1.4/(1 - sgn*xp_) +
                sgn*d1/(4*(1 - sgn*xp_)**2)*quad(lambda t: 1/(wp(t) - wv), 0.3, 1.7, limit=200)[0])
        print(f"  ∫dλ/(1{'-' if sgn > 0 else '+'}x): cuadratura {lhs:.12f}  vs  descomposición en ℘ {rhsI:.12f};"
              f"  ℘(v) = {wv:.8f}")


# =====================================================================
def bloque_C():
    print("\n=== C. Sector radial: R(r), Lauricella y límite a -> 0 ===")
    m = sp.Symbol("m", positive=True)
    Dl = -g*r**3 + r**2 - 2*Ms*r + Q2 + a**2
    Pc = (r**2 + a**2)*E - a*J - q*Qe*r
    R = sp.expand(Pc**2 - Dl*(m**2*r**2 + K2))
    print("  grado de R:", sp.degree(R, r), "  coef. principal:", sp.factor(R.coeff(r, 5)))
    P5_cap6 = sp.expand((E*r**2 - q*Qe*r)**2 - (-g*r**3 + r**2 - 2*Ms*r + Q2)*(m**2*r**2 + K2))
    ok("a = 0: R = P5 (ec. 6.40)", R.subs(a, 0) - P5_cap6)
    # división N/D para t_r: dt_r/dλ = (r²+a²) P(r)/Δ = N_a/D con Δ = γ D, D = -r³+S1 r²-S2 r+S3
    S1, S2, S3, rg = sp.symbols("S1 S2 S3 r_gamma")
    D = -r**3 + S1*r**2 - S2*r + S3
    Na = sp.expand(3*rg*(r**2 + a**2)*Pc)               # 1/γ = 3 r_γ
    Qd, Rm = sp.div(Na, D, r)
    print("  cociente Q_a(r) =", sp.factor(Qd))
    ok("cociente igual al del cap. 6: -3rγ[Er + ES1 - qQe]", Qd + 3*rg*(E*r + E*S1 - q*Qe))
    # residuos en los horizontes: Res_i = (r_i²+a²)[(r_i²+a²)E - aJ - qQe r_i]/(γ D'(r_i))
    # (se comprueba numéricamente abajo)
    # dφ_r/dλ = a P(r)/Δ : grado 2 / grado 3 -> sólo residuos
    Nphi = sp.expand(3*rg*a*Pc)
    print("  dφ_r/dλ: grado del numerador =", sp.degree(Nphi, r), "(< 3: sólo fracciones simples)")
    # T_θ parte de t: dt_θ/dλ = a T(θ) = a(J - aE + p x + aE x²)
    # ---- numérico (defaults, E = 0.8, J = 3, K² = 16): no hay órbitas ligadas fuera de r_+ (cap. 8),
    # así que se prueba (i) Δλ del rebote entre las dos raíces menores (cruza horizontes, pero λ no diverge)
    # y (ii) t_r, φ_r desde el punto de retorno exterior e1 hasta R = e1 + 5 (sin horizontes en medio).
    FD = lambda aa, bs, cc, xv: (mp.gamma(cc)/(mp.gamma(aa)*mp.gamma(cc - aa)) *
                                 mp.quad(lambda t: t**(aa - 1)*(1 - t)**(cc - aa - 1) *
                                         mp.fprod([(1 - xi*t)**(-bi) for xi, bi in zip(xv, bs)]), [0, 1]))
    h = mp.mpf(1)/2
    for a_ in [0.3, 0.0]:
        prm = {Ms: 1, Qe: QE0, Qm: QM0, g: G0, q: q0, E: sp.Rational(4, 5), J: 3, K2: 16, m: 1, a: sp.nsimplify(a_)}
        co = [mp.mpf(sp.Rational(c)) if c.is_Rational else mp.mpf(str(sp.N(c, 40))) for c in sp.Poly(R.subs(prm), r).all_coeffs()]
        ee = mp.polyroots(co, maxsteps=300, extraprec=300)
        reales = sorted([z.real for z in ee if abs(z.imag) < mp.mpf(10)**-25])
        Rf = lambda rr: mp.polyval(co, rr)
        hz = [mp.mpf(z) for z in horizontes(a_, Q0, G0)]
        hzm = [mp.findroot(lambda rr: -G0*rr**3 + rr**2 - 2*rr + mp.mpf(Q0)**2 + mp.mpf(a_)**2, z) for z in hz]
        print(f"  a = {a_}: raíces reales de R = {[mp.nstr(z, 10) for z in reales]};  horizontes = {[mp.nstr(z, 10) for z in hzm]}")
        def lauricella_setup(es, rr):
            otras = [z for z in ee if abs(z - es) > mp.mpf(10)**-20]
            xs = [(rr - es)/(z - es) for z in otras]
            C = mp.sqrt((rr - es)/(mp.mpf(G0)*mp.fprod([z - es for z in otras])))
            return xs, C
        # (i) rebote
        es, ef = reales[0], reales[1]
        xs, C = lauricella_setup(es, ef)
        lamL = 2*C*FD(h, [h]*4, 3*h, xs)
        sub = lambda s: es + (ef - es)*mp.sin(s)**2
        lamQ = mp.quad(lambda s: 2*(ef - es)*mp.sin(s)*mp.cos(s)/mp.sqrt(Rf(sub(s))), [0, mp.pi/2])
        print(f"    (i) medio período de rebote [{mp.nstr(es, 8)}, {mp.nstr(ef, 8)}]: Lauricella = {mp.nstr(mp.re(lamL), 14)},"
              f" cuadratura = {mp.nstr(lamQ, 14)}   (cap. 7 con a = 0: 1.007254)")
        # (ii) tramo exterior
        e1 = reales[-1]; RR = e1 + 5
        xs, C = lauricella_setup(e1, RR)
        Sone = sum(hzm); rgv = 1/(3*mp.mpf(G0)); E_ = mp.mpf("0.8")
        Dp = lambda ri: -3*ri**2 + 2*Sone*ri - (hzm[0]*hzm[1] + hzm[0]*hzm[2] + hzm[1]*hzm[2])
        Pn = lambda rr: (rr**2 + a_**2)*E_ - a_*3 - q0*QE0*rr
        Res_t = [(ri**2 + a_**2)*Pn(ri)/(mp.mpf(G0)*Dp(ri)) for ri in hzm]
        Res_p = [a_*Pn(ri)/(mp.mpf(G0)*Dp(ri)) for ri in hzm]
        F4a = FD(h, [h]*4, 3*h, xs)
        F4b = FD(3*h, [h]*4, 5*h, xs)
        F5 = lambda ri: FD(h, [1] + [h]*4, 3*h, [(RR - e1)/(ri - e1)] + xs)
        F5v = [F5(ri) for ri in hzm]
        tL = 2*C*(-3*rgv*(E_*(e1 + Sone) - q0*QE0)*F4a - E_*rgv*(RR - e1)*F4b +
                  sum(Ri/(e1 - ri)*F for Ri, ri, F in zip(Res_t, hzm, F5v)))
        pL = 2*C*sum(Ri/(e1 - ri)*F for Ri, ri, F in zip(Res_p, hzm, F5v))
        sub = lambda s: e1 + (RR - e1)*mp.sin(s)**2
        jac = lambda s: 2*(RR - e1)*mp.sin(s)*mp.cos(s)
        Dl_n = lambda rr: -mp.mpf(G0)*rr**3 + rr**2 - 2*rr + mp.mpf(Q0)**2 + mp.mpf(a_)**2
        tQ = mp.quad(lambda s: (sub(s)**2 + a_**2)*Pn(sub(s))/Dl_n(sub(s))/mp.sqrt(Rf(sub(s)))*jac(s), [0, mp.pi/2])
        pQ = mp.quad(lambda s: a_*Pn(sub(s))/Dl_n(sub(s))/mp.sqrt(Rf(sub(s)))*jac(s), [0, mp.pi/2])
        lQ = mp.quad(lambda s: jac(s)/mp.sqrt(Rf(sub(s))), [0, mp.pi/2])
        print(f"    (ii) de e1 = {mp.nstr(e1, 10)} a R = e1 + 5:  λ: Lauricella = {mp.nstr(mp.re(2*C*F4a), 14)}, cuadratura = {mp.nstr(lQ, 14)}")
        print(f"         t_r: Lauricella = {mp.nstr(mp.re(tL), 14)}, cuadratura = {mp.nstr(tQ, 14)}")
        print(f"         φ_r: Lauricella = {mp.nstr(mp.re(pL), 14)}, cuadratura = {mp.nstr(pQ, 14)}")
        print("         residuos t:", [mp.nstr(z, 10) for z in Res_t], " residuos φ:", [mp.nstr(z, 10) for z in Res_p])
        print("         Σ Res_i^φ =", mp.nstr(sum(Res_p), 12), "  esperado −3 r_γ a E =", mp.nstr(-3*rgv*a_*E_, 12),
              "(coeficiente de r² en aP/γ dividido por el de −r³ en D)")


# =====================================================================
if __name__ == "__main__":
    pedidos = sys.argv[1:] or ["A", "B", "C"]
    for bl in pedidos:
        {"A": bloque_A, "B": bloque_B, "C": bloque_C}[bl]()
