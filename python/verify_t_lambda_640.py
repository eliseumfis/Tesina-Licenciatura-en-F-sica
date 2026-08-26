#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Verificacion numerica de la integracion analitica de d t/d lambda
(ecuacion 6.40) para el caso general masivo y cargado (m!=0, K!=0).

Estrategia (derivada en el chat): cambiar la variable de integracion de
lambda a r usando dr/dlambda=sqrt(P5(r)) (ec. 7.5). La ecuacion 6.40 es
N(r)/D(r) con N(r)=r^3(Er-qQe)/gamma y D(r)=(r-r-)(r-r+)(r++-r) (se
verifico numericamente que esta es la forma correcta -- el simbolo
"r_gamma" del capitulo, extraido por OCR, corresponde a r_gamma=1/(3*gamma),
no 3*gamma). Descomponiendo en fracciones parciales,
N(r)/D(r) = alpha*r+beta + sum_i Res_i/(r-r_i), la integral en r se separa
en tres piezas, todas evaluables con la MISMA familia de funciones de
Lauricella F_D ya usada para la ecuacion 7.91:

  1) lambda(r)  = integral base ya conocida (ec. 7.91), Lauricella
     F_D^(4)(1/2;1/2,1/2,1/2,1/2;3/2; x2,x3,x4,x5)

  2) I1(r) = integral "momento" (de la parte alpha*r de Q(r)),
     Lauricella F_D^(4)(3/2;1/2,1/2,1/2,1/2;5/2; x2,x3,x4,x5)

  3) Pi_i(r) = integral de tercera especie (uno por cada horizonte,
     de los terminos Res_i/(r-r_i)), Lauricella F_D^(5) con CINCO
     parametros x, uno de ellos (y_i, asociado al polo r_i) con
     exponente b=1 en vez de 1/2:
     F_D^(5)(1/2; 1,1/2,1/2,1/2,1/2; 3/2; y_i,x2,x3,x4,x5)

Se verifica contra cuadratura directa de d t/d lambda (ec. 6.40, forma
original con B(r)) integrada sobre la solucion numerica independiente
r(lambda), para los 4 tipos de orbita (rebote, dispersion, marginal,
captura), y se grafica t(lambda) en cada caso.
"""
import numpy as np
from scipy import integrate, optimize
import matplotlib.pyplot as plt
import matplotlib as mpl

# ------------------------------------------------------------------
# 1. Parametros de referencia (toda la tesina)
# ------------------------------------------------------------------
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

res = optimize.minimize_scalar(lambda r: -Veff(r, K),
                                bounds=(r_plus*1.0001, r_pp*0.9999),
                                method="bounded", options={"xatol": 1e-13})
r_b, E_b = res.x, Veff(res.x, K)
print(f"Horizontes: r-={r_minus:.6f}  r+={r_plus:.6f}  r++={r_pp:.6f}")
print(f"Barrera: r_b={r_b:.6f}  E_b={E_b:.6f}")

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

# ------------------------------------------------------------------
# 2. Descomposicion en fracciones parciales de N(r)/D(r) (verificada)
# ------------------------------------------------------------------
def partial_fraction_data(E):
    alpha = -E/gam
    beta = (q*Qe - E*S1)/gam

    def Dfun(r):
        return (r - r_minus)*(r - r_plus)*(r_pp - r)
    def Nfun(r):
        return r**3*(E*r - q*Qe)/gam
    eps = 1e-6
    def Dprime(r):
        return (Dfun(r+eps) - Dfun(r-eps))/(2*eps)
    Res = {name: Nfun(ri)/Dprime(ri) for name, ri in
           [("-", r_minus), ("+", r_plus), ("++", r_pp)]}
    return alpha, beta, Res

# ------------------------------------------------------------------
# 3. Familia de funciones de Lauricella F_D (Euler, t=u^2)
# ------------------------------------------------------------------
def euler_FD(a, xs, bs):
    """ (2/... ) integral de Euler de F_D generalizada:
        ∫_0^1 t^{a-1} prod_i (1-x_i t)^{-b_i} dt ,  sustitucion t=u^2 """
    two_a_minus1 = 2*a - 1
    def integrand(u):
        val = (2.0 + 0j)*u**two_a_minus1
        t = u**2
        for x, b in zip(xs, bs):
            val = val*(1 - x*t)**(-b + 0j)
        return val
    re = integrate.quad(lambda u: integrand(u).real, 0, 1, limit=400)[0]
    im = integrate.quad(lambda u: integrand(u).imag, 0, 1, limit=400)[0]
    return re + 1j*im

def hyperelliptic_pieces(r, e1, others):
    """Devuelve (C, xs) del cambio de variable r'=e1+(r-e1)t usado en 7.91,
    donde xs=[(r-e1)/(e_k-e1)] para las otras 4 raices."""
    xs = [(r - e1)/(ek - e1) for ek in others]
    prodei = np.prod([ek - e1 for ek in others])
    C = np.sqrt((r - e1)/(m**2*gam*prodei) + 0j)
    return C, xs

def lambda_of_r(r, e1, others):
    C, xs = hyperelliptic_pieces(r, e1, others)
    FDv = euler_FD(0.5, xs, [0.5]*4)
    return (C*FDv).real

def moment_I1_of_r(r, e1, others):
    """ ∫_{e1}^r r'/sqrt(P5(r')) dr' = e1*lambda(r) + (r-e1)*C*F_D(3/2,...) """
    C, xs = hyperelliptic_pieces(r, e1, others)
    FDv = euler_FD(1.5, xs, [0.5]*4)
    lam = lambda_of_r(r, e1, others)
    return e1*lam + ((r - e1)*C*FDv).real

def third_kind_Pi_of_r(r, e1, others, r_i):
    """ ∫_{e1}^r dr'/[(r'-r_i) sqrt(P5(r'))] """
    C, xs = hyperelliptic_pieces(r, e1, others)
    y = (r - e1)/(r_i - e1)
    xs5 = [y] + xs
    bs5 = [1.0, 0.5, 0.5, 0.5, 0.5]
    FDv = euler_FD(0.5, xs5, bs5)
    return (C/(e1 - r_i)*FDv).real

def t_closed_form(r, e1, others, E):
    alpha, beta, Res = partial_fraction_data(E)
    lam = lambda_of_r(r, e1, others)
    I1 = moment_I1_of_r(r, e1, others)
    val = alpha*I1 + beta*lam
    for name, ri in [("-", r_minus), ("+", r_plus), ("++", r_pp)]:
        val += Res[name]*third_kind_Pi_of_r(r, e1, others, ri)
    return val, lam

# ------------------------------------------------------------------
# 4. Verificacion rapida en un solo punto antes de construir las 4 ramas
# ------------------------------------------------------------------
E_test, K_test = 0.85, 4.0
roots_test = np.roots(coeffs(E_test, K_test))
real_test = sorted(roots_test.real[np.abs(roots_test.imag) < 1e-6])
complex_test = [z for z in roots_test if abs(z.imag) >= 1e-6]
e1_test = real_test[-1]
others_test = [z for z in roots_test if abs(z - e1_test) > 1e-9]
print("raices (E=0.85,K=4):", roots_test)
print("e1 (base) =", e1_test)

r_probe = e1_test + 3.0
t_val, lam_val = t_closed_form(r_probe, e1_test, others_test, E_test)
print(f"lambda(r={r_probe:.4f}) = {lam_val:.8f}  (comparar con eq. 7.91 ya verificada)")
print(f"t(r={r_probe:.4f}) - t(e1) [forma cerrada] = {t_val:.8f}")

# cuadratura directa de referencia: dt = [dt/dlam]/sqrt(P5(r)) dr
P5t = make_P5(E_test, K_test)
t_quad = integrate.quad(lambda rp: dt_dlam_direct(rp, E_test)/np.sqrt(np.maximum(P5t(rp), 1e-30)),
                         e1_test, r_probe, limit=400)[0]
print(f"t(r={r_probe:.4f}) - t(e1) [cuadratura directa]  = {t_quad:.8f}")
print(f"diferencia relativa: {abs(t_val-t_quad)/abs(t_quad):.3e}")
