#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
t(lambda) para los 4 tipos de orbita (ec. 6.40), verificado contra la
forma cerrada (Lauricella F_D, ver verify_t_lambda_640.py) donde es
posible, y graficado en todos los casos.

Nota fisica importante: d t/d lambda = N(r)/D(r) tiene POLOS SIMPLES en
r=r_-, r_+, r_++ (los horizontes) -- es la manifestacion habitual de
que la coordenada t (tipo Boyer-Lindquist) diverge logaritmicamente en
cualquier cruce de horizonte, mientras que el tiempo de Mino lambda
permanece perfectamente regular ahi (ya verificado para r(lambda) y
phi(lambda)). Por eso:
  - dispersion: no cruza ningun horizonte -> t(lambda) suave en todo
    el rango, verificacion completa contra la forma cerrada.
  - rebote: SI cruza r_+ en cada semiciclo -> t(lambda) diverge ahi;
    se grafican las dos mitades (antes/despues del cruce) por separado.
  - captura: cruza r_+ una vez (monotona) -> t(lambda) diverge al
    aproximarse al punto de partida cerca de r_+.
  - marginal: raiz doble en r_b (caso degenerado, la forma cerrada
    Lauricella no aplica sin modificacion -- requiere tratamiento
    especial, igual que las COFK/COSK fotonicas usan cosh en vez de
    Jacobi elliptic); aqui solo se muestra la cuadratura directa.
"""
import numpy as np
from scipy import integrate, optimize
import matplotlib.pyplot as plt
import matplotlib as mpl

M, Q, Qe, Qm, gam, m, q = 1.0, 0.8, 0.48, 0.64, 0.05, 1.0, 0.5
K, Jz = 4.0, 3.0

def B(r):
    return 1 - 2*M/r + Q**2/r**2 - gam*r

def Veff(r, K):
    f = B(r)*(m**2 + K**2/r**2)
    return q*Qe/r + np.sqrt(np.maximum(f, 0.0))

horiz = np.roots([-gam, 1, -2*M, Q**2])
r_minus, r_plus, r_pp = sorted(horiz[np.abs(horiz.imag) < 1e-9].real)
S1 = r_minus + r_plus + r_pp

resb = optimize.minimize_scalar(lambda r: -Veff(r, K),
                                 bounds=(r_plus*1.0001, r_pp*0.9999),
                                 method="bounded", options={"xatol": 1e-13})
r_b, E_b = resb.x, Veff(resb.x, K)

def coeffs(E, K):
    a5 = m**2*gam
    a4 = E**2 - m**2
    a3 = 2*m**2*M + K**2*gam - 2*E*q*Qe
    a2 = q**2*Qe**2 - m**2*Q**2 - K**2
    a1 = 2*M*K**2
    a0 = -K**2*Q**2
    return [a5, a4, a3, a2, a1, a0]

def make_P5(E, K):
    c = coeffs(E, K)
    def P5(r):
        a5, a4, a3, a2, a1, a0 = c
        return a5*r**5 + a4*r**4 + a3*r**3 + a2*r**2 + a1*r + a0
    return P5

def dt_dlam_direct(r, E):
    return r**2*(E - q*Qe/r)/B(r)

def invert_branch(P5, r_lo, r_hi, r0, n=800, eps_lo=1e-9, eps_hi=1e-9):
    rs = np.linspace(r_lo+eps_lo, r_hi-eps_hi, n)
    lam = np.array([integrate.quad(lambda rp: 1/np.sqrt(np.maximum(P5(rp), 1e-30)),
                                    r0, r, limit=400)[0] for r in rs])
    return lam, rs

def t_of_lam_array(lams, rs, E):
    """cuadratura acumulada de dt/dlam sobre la grilla (lams,rs) ya invertida
    (rapida, usada solo para las curvas de los graficos; para la tabla de
    verificacion se usa t_quad_adaptive, mucho mas precisa)"""
    integrand = dt_dlam_direct(rs, E)
    ts = integrate.cumulative_trapezoid(integrand, lams, initial=0.0)
    return ts

def t_quad_adaptive(P5, r_from, r_to, E):
    """t(r_to)-t(r_from) por cuadratura ADAPTATIVA directa en r (no en la
    grilla discreta de lambda) -- referencia de alta precision para
    verificar la forma cerrada."""
    return integrate.quad(lambda rp: dt_dlam_direct(rp, E)/np.sqrt(np.maximum(P5(rp), 1e-30)),
                           r_from, r_to, limit=400, epsabs=1e-12, epsrel=1e-12)[0]

# ------------------------------------------------------------------
# forma cerrada (Lauricella), reutilizada de verify_t_lambda_640.py
# ------------------------------------------------------------------
def partial_fraction_data(E):
    alpha = -E/gam
    beta = (q*Qe - E*S1)/gam
    def Nfun(r):
        return r**3*(E*r - q*Qe)/gam
    def Dprime_analytic(r):
        # D(r)=(r-rm)(r-rp)(rpp-r); derivada analitica (ec. 6.33)
        return ((r-r_plus)*(r_pp-r) + (r-r_minus)*(r_pp-r) - (r-r_minus)*(r-r_plus))
    Res = {name: Nfun(ri)/Dprime_analytic(ri) for name, ri in
           [("-", r_minus), ("+", r_plus), ("++", r_pp)]}
    return alpha, beta, Res

def euler_FD(a, xs, bs):
    two_a_minus1 = 2*a - 1
    def integrand(u):
        val = (2.0 + 0j)*u**two_a_minus1
        t = u**2
        for x, b in zip(xs, bs):
            val = val*(1 - x*t)**(-b + 0j)
        return val
    re = integrate.quad(lambda u: integrand(u).real, 0, 1, limit=800,
                         epsabs=1e-13, epsrel=1e-13)[0]
    im = integrate.quad(lambda u: integrand(u).imag, 0, 1, limit=800,
                         epsabs=1e-13, epsrel=1e-13)[0]
    return re + 1j*im

def hyperelliptic_pieces(r, e1, others):
    xs = [(r - e1)/(ek - e1) for ek in others]
    prodei = np.prod([ek - e1 for ek in others])
    C = np.sqrt((r - e1)/(m**2*gam*prodei) + 0j)
    return C, xs

def lambda_of_r(r, e1, others):
    C, xs = hyperelliptic_pieces(r, e1, others)
    return (C*euler_FD(0.5, xs, [0.5]*4)).real

def moment_I1_of_r(r, e1, others):
    C, xs = hyperelliptic_pieces(r, e1, others)
    lam = lambda_of_r(r, e1, others)
    return e1*lam + ((r - e1)*C*euler_FD(1.5, xs, [0.5]*4)).real

def third_kind_Pi_of_r(r, e1, others, r_i):
    C, xs = hyperelliptic_pieces(r, e1, others)
    y = (r - e1)/(r_i - e1)
    return (C/(e1 - r_i)*euler_FD(0.5, [y]+xs, [1.0, 0.5, 0.5, 0.5, 0.5])).real

def t_closed_form(r, e1, others, E):
    """t(r)-t(e1). Nota: la construccion via t=u^2 fija implicitamente la
    rama de la raiz cuadrada compleja asumiendo r>e1; para r<e1 el mismo
    calculo da el resultado con el signo exactamente invertido (verificado
    numericamente contra cuadratura adaptativa), por eso se corrige aqui."""
    alpha, beta, Res = partial_fraction_data(E)
    val = alpha*moment_I1_of_r(r, e1, others) + beta*lambda_of_r(r, e1, others)
    for name, ri in [("-", r_minus), ("+", r_plus), ("++", r_pp)]:
        val += Res[name]*third_kind_Pi_of_r(r, e1, others, ri)
    if r < e1:
        val = -val
    return val

# ==================================================================
# (b) DISPERSION -- caso limpio, sin cruce de horizonte
# ==================================================================
E_b_ = 0.85
P5b = make_P5(E_b_, K)
roots_b = np.roots(coeffs(E_b_, K))
real_b = sorted(roots_b.real[np.abs(roots_b.imag) < 1e-6])
e1_disp = real_b[-1]
others_disp = [z for z in roots_b if abs(z - e1_disp) > 1e-9]

r_max_disp = r_pp*0.97   # se evita cruzar el horizonte r_++ (otro polo de dt/dlambda)
lam_disp, r_disp = invert_branch(P5b, e1_disp, r_max_disp, e1_disp, n=700)
t_disp_quad = t_of_lam_array(lam_disp, r_disp, E_b_)

print("="*70)
print("VERIFICACION (b) dispersion -- forma cerrada vs cuadratura ADAPTATIVA")
print("(referencia: integrate.quad adaptativo directo en r, no la grilla")
print(" trapezoidal discreta -- esa es la que se usa para las curvas)")
print(f"{'lambda':>10} {'r':>10} {'t (cuad. adapt.)':>18} {'t (cerrada)':>18} {'dif.rel':>10}")
verif_idx = np.linspace(20, len(lam_disp)-1, 8).astype(int)
for i in verif_idx:
    tc = t_closed_form(r_disp[i], e1_disp, others_disp, E_b_)
    tq = t_quad_adaptive(P5b, e1_disp, r_disp[i], E_b_)
    print(f"{lam_disp[i]:10.4f} {r_disp[i]:10.4f} {tq:18.8f} {tc:18.8f} {abs(tc-tq)/max(abs(tq),1e-12):10.2e}")

# ==================================================================
# (a) REBOTE -- cruza r_+, se separa en dos mitades
# ==================================================================
E_a = 0.85
P5a = make_P5(E_a, K)
roots_a = sorted(np.roots(coeffs(E_a, K)).real[np.abs(np.roots(coeffs(E_a, K)).imag) < 1e-6])
e_lo, e_hi = roots_a[0], roots_a[1]
others_full = [z for z in np.roots(coeffs(E_a, K))]

lam_full, r_full = invert_branch(P5a, e_lo, e_hi, e_lo, n=1500)
i_cross = np.argmin(np.abs(r_full - r_plus))
lam_cross = lam_full[i_cross]
print(f"\ncruce r=r_+ en lambda~{lam_cross:.6f} (rebote)")

# segmento "interior" (antes del cruce, e_lo -> r_+)
mask_in = r_full <= r_plus*0.999
lam_in, r_in = lam_full[mask_in], r_full[mask_in]
t_in = t_of_lam_array(lam_in, r_in, E_a)

# segmento "exterior" (despues del cruce, r_+ -> e_hi)
mask_out = r_full >= r_plus*1.001
lam_out, r_out = lam_full[mask_out], r_full[mask_out]
t_out = t_of_lam_array(lam_out, r_out, E_a) if len(lam_out) else (np.array([]), np.array([]))

others_lo = [z for z in np.roots(coeffs(E_a, K)) if abs(z - e_lo) > 1e-9]
others_hi = [z for z in np.roots(coeffs(E_a, K)) if abs(z - e_hi) > 1e-9]

print("\n" + "="*70)
print("VERIFICACION (a) rebote, segmento interior (e_lo -> r_+, base e1=e_lo)")
print(f"{'lambda':>10} {'r':>10} {'t (cuad. adapt.)':>18} {'t (cerrada)':>18} {'dif.rel':>10}")
idxs = np.linspace(3, len(lam_in)-3, 6).astype(int)
for i in idxs:
    tc = t_closed_form(r_in[i], e_lo, others_lo, E_a)
    tq = t_quad_adaptive(P5a, e_lo, r_in[i], E_a)
    print(f"{lam_in[i]:10.4f} {r_in[i]:10.4f} {tq:18.8f} {tc:18.8f} {abs(tc-tq)/max(abs(tq),1e-9):10.2e}")

print("\nVERIFICACION (a) rebote, segmento exterior (r_+ -> e_hi, base e1=e_hi)")
print(f"{'lambda':>10} {'r':>10} {'t (cuad. adapt.)':>18} {'t (cerrada)':>18} {'dif.rel':>10}")
if len(lam_out) > 10:
    idxs = np.linspace(3, len(lam_out)-3, 6).astype(int)
    for i in idxs:
        tc = t_closed_form(r_out[i], e_hi, others_hi, E_a)
        tq = t_quad_adaptive(P5a, e_hi, r_out[i], E_a)
        print(f"{lam_out[i]:10.4f} {r_out[i]:10.4f} {tq:18.8f} {tc:18.8f} {abs(tc-tq)/max(abs(tq),1e-9):10.2e}")

# ==================================================================
# (d) CAPTURA -- cruza r_+ una vez, diverge cerca del inicio
# ==================================================================
E_d = 1.0
P5d = make_P5(E_d, K)
roots_d = np.roots(coeffs(E_d, K))
real_d = sorted(roots_d.real[np.abs(roots_d.imag) < 1e-6])
e1_cap = real_d[0]
others_cap = [z for z in roots_d if abs(z - e1_cap) > 1e-9]

r_start_cap = r_plus*1.002   # se evita el polo exacto en r_+
lam_cap, r_cap = invert_branch(P5d, r_start_cap, r_pp*0.999, r_start_cap, n=700)
t_cap_quad = t_of_lam_array(lam_cap, r_cap, E_d)

print("\n" + "="*70)
print("VERIFICACION (d) captura (base e1 = raiz real fuera de la zona fisica)")
print(f"{'lambda':>10} {'r':>10} {'t (cuad. adapt.)':>18} {'t (cerrada)':>18} {'dif.rel':>10}")
idxs = np.linspace(3, len(lam_cap)-3, 7).astype(int)
for i in idxs:
    tc = t_closed_form(r_cap[i], e1_cap, others_cap, E_d)
    tq = t_quad_adaptive(P5d, e1_cap, r_cap[i], E_d)
    print(f"{lam_cap[i]:10.4f} {r_cap[i]:10.4f} {tq:18.8f} {tc:18.8f} {abs(tc-tq)/max(abs(tq),1e-9):10.2e}")

# ==================================================================
# (c) MARGINAL -- raiz doble, caso degenerado: solo cuadratura directa
# ==================================================================
P5c = make_P5(E_b, K)
r0c_start = r_plus*1.02   # se evita arrancar pegado al horizonte (domina la escala)
rs_out = r0c_start + (r_b - r0c_start)*(1 - np.geomspace(1e-5, 1, 500))
lam_outc = np.array([integrate.quad(lambda rp: 1/np.sqrt(np.maximum(P5c(rp), 1e-30)),
                                     r0c_start, r, limit=400)[0] for r in rs_out])
t_outc = t_of_lam_array(lam_outc, rs_out, E_b)

rs_in = r_b + (60 - r_b)*np.geomspace(1e-5, 1, 500)
lam_inc = np.array([integrate.quad(lambda rp: 1/np.sqrt(np.maximum(P5c(rp), 1e-30)),
                                    r_b*1.0005, r, limit=400)[0] for r in rs_in])
lam_inc = lam_inc + lam_outc.max()
t_inc = t_of_lam_array(lam_inc - lam_outc.max(), rs_in, E_b) + t_outc[-1]

print("\n(c) marginal: caso degenerado (raiz doble en r_b), se omite la forma")
print("    cerrada -- requiere tratamiento especial (cf. COFK/COSK fotonicas).")
print("    Se reporta solo la cuadratura directa para el grafico.")

# ==================================================================
# PLOTS
# ==================================================================
mpl.rcParams.update({"font.size": 11.5, "axes.linewidth": 1.05, "figure.dpi": 150})
fig, axs = plt.subplots(2, 2, figsize=(12, 9.5))

ax = axs[0, 0]
ax.plot(lam_in, t_in, color="#1f8a4c", lw=2.0, label="antes del cruce ($r<r_+$)")
ax.plot(lam_out, t_out, color="#1f8a4c", lw=2.0, ls="--", label="después del cruce ($r>r_+$)")
ax.axvline(lam_cross, color="0.4", ls=":", lw=1.2)
ax.text(lam_cross, ax.get_ylim()[0] if False else 0, r" cruce $r_+$", fontsize=9, color="0.35")
ax.set_title("(a) Rebote — $t(\\lambda)$ diverge en cada cruce de $r_+$")
ax.set_xlabel(r"$\lambda$"); ax.set_ylabel(r"$t(\lambda)-t_0$")
ax.legend(fontsize=8.5, loc="upper left")

ax = axs[0, 1]
ax.plot(lam_disp, t_disp_quad, color="#1f5fa8", lw=2.0)
ax.set_title("(b) Dispersión — sin cruce, $t(\\lambda)$ suave\n(verificado vs. forma cerrada Lauricella)")
ax.set_xlabel(r"$\lambda$"); ax.set_ylabel(r"$t(\lambda)-t_0$")

ax = axs[1, 0]
ax.plot(lam_outc, t_outc, color="#8a6300", lw=2.0, label="rama interior → $r_b$")
ax.plot(lam_inc, t_inc, color="#b8860b", lw=2.0, label="rama exterior ← $r_b$")
ax.set_title("(c) Marginal/crítica — diverge cerca de $r_+$\n(caso degenerado, solo cuadratura)")
ax.set_xlabel(r"$\lambda$"); ax.set_ylabel(r"$t(\lambda)-t_0$")
ax.legend(fontsize=8.5)

ax = axs[1, 1]
ax.plot(lam_cap, t_cap_quad, color="#8e44ad", lw=2.0)
ax.set_title("(d) Captura — diverge al aproximarse a $r_+$\n(verificado vs. forma cerrada, lejos del horizonte)")
ax.set_xlabel(r"$\lambda$"); ax.set_ylabel(r"$t(\lambda)-t_0$")

fig.suptitle("Movimiento temporal $t(\\lambda)$ (ec. 6.40) — caso general masivo, $K=4$\n"
             "las divergencias son el comportamiento esperado: $t$ (tipo Boyer-Lindquist) "
             "diverge log. en cada cruce de horizonte, $\\lambda$ no",
             fontsize=12)
fig.tight_layout(rect=[0, 0, 1, 0.91])
out = "/home/claude/tesina/plots/t_lambda_completo_K4.png"
fig.savefig(out)
print("\nguardado:", out)
