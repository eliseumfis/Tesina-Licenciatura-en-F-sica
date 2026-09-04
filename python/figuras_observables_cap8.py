"""
Figuras para el Capitulo de Observables/Pruebas Astrofisicas.
Sigue las convenciones de thesis-figure-generator: texto plano en Garamond
si esta disponible, matematica en mathtext, sin grillas, \\mathcal{...} con
llaves explicitas, evitar el glifo unicode 𝒥.
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.integrate import quad
import sympy as sp

plt.rcParams['axes.grid'] = False
plt.rcParams['mathtext.fontset'] = 'cm'

# ---------------------------------------------------------------
# funciones simbolicas base (una sola vez)
# ---------------------------------------------------------------
r, M, Qe, gamma, m, q, K2, E = sp.symbols('r M Q_e gamma m q K2 E', positive=True, real=True)
B_sym = 1 - 2*M/r + Qe**2/r**2 - gamma*r
R_sym = sp.expand((E - q*Qe/r)**2 - B_sym*(m**2 + K2/r**2))
Rp_sym = sp.diff(R_sym, r)
Rpp_sym = sp.diff(R_sym, r, 2)
R_f = sp.lambdify((r, M, Qe, gamma, m, q, K2, E), R_sym, 'numpy')
Rp_f = sp.lambdify((r, M, Qe, gamma, m, q, K2, E), Rp_sym, 'numpy')
Rpp_f = sp.lambdify((r, M, Qe, gamma, m, q, K2, E), Rpp_sym, 'numpy')

def Bfun(rr, M, Qe, gamma):
    return 1 - 2*M/rr + Qe**2/rr**2 - gamma*rr

def Vplus(rr, M, Qe, gamma, m, q, K):
    return q*Qe/rr + np.sqrt(np.clip(Bfun(rr, M, Qe, gamma)*(m**2 + K**2/rr**2), 0, None))

def g(rr, M, Qe, gamma, m, q, K):
    E0 = Vplus(rr, M, Qe, gamma, m, q, K)
    return Rp_f(rr, M, Qe, gamma, m, q, K**2, E0)

def roots_exact(K, M, Qe, gamma, m, q, rmin=2.5, rmax=60, n=20000):
    rs = np.linspace(rmin, rmax, n)
    vals = [g(rr, M, Qe, gamma, m, q, K) for rr in rs]
    roots = []
    for i in range(len(rs)-1):
        if np.isfinite(vals[i]) and np.isfinite(vals[i+1]) and vals[i]*vals[i+1] < 0:
            try:
                roots.append(brentq(lambda x: g(x, M, Qe, gamma, m, q, K), rs[i], rs[i+1]))
            except Exception:
                pass
    return roots

def precession(r0, K, M, Qe, gamma, m, q):
    E0 = Vplus(r0, M, Qe, gamma, m, q, K)
    Rpp0 = Rpp_f(r0, M, Qe, gamma, m, q, K**2, E0)
    if Rpp0 >= 0:
        return np.nan
    return 2*np.pi*(K/(r0**2*np.sqrt(-0.5*Rpp0)) - 1)

# ---------------------------------------------------------------
# Figura 1: precesion del periastro vs radio de la orbita circular r0,
# para distintos valores de q (parametros por defecto salvo gamma, que se
# reduce a 0.001 para permitir orbitas estables lejos del horizonte)
# ---------------------------------------------------------------
Mv, Qev, gammav = 1.0, 0.3, 0.001
fig, ax = plt.subplots(figsize=(6.2, 4.4))
for qv, color in zip([-0.3, 0.0, 0.3], ['C0', 'k', 'C3']):
    Ks = np.linspace(3.42, 5.0, 60)
    r0s, precs = [], []
    for K in Ks:
        rts = roots_exact(K, Mv, Qev, gammav, 1.0, qv, rmin=2.5, rmax=40)
        stable = [rr for rr in rts if precession(rr, K, Mv, Qev, gammav, 1.0, qv) == precession(rr, K, Mv, Qev, gammav, 1.0, qv)]
        # tomar la raiz de menor r0 que sea estable (rama ISCO-cercana)
        stable = [rr for rr in rts if not np.isnan(precession(rr, K, Mv, Qev, gammav, 1.0, qv))]
        if len(stable) == 0:
            continue
        rr0 = min(stable)
        p = precession(rr0, K, Mv, Qev, gammav, 1.0, qv)
        r0s.append(rr0); precs.append(p)
    ax.plot(r0s, precs, color=color, lw=1.8, label=f'$q={qv:g}$')
ax.set_xlabel(r'$r_0/M$ (radio de la \'orbita circular)')
ax.set_ylabel(r'$\Delta\varphi$ (precesi\'on por \'orbita, rad)')
ax.set_title('Precesión del periastro')
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig('fig_precesion_periastro.pdf')
fig.savefig('fig_precesion_periastro.png', dpi=150)
plt.close(fig)
print('[OK] fig_precesion_periastro')

# ---------------------------------------------------------------
# Figura 2: angulo de deflexion vs parametro de impacto b, para distintos q
# (caso ultrarelativista m->0)
# ---------------------------------------------------------------
def F(u, b, M, Q2, linterm, quadterm):
    return 1.0/b**2 + linterm*u + quadterm*u**2 + 2*M*u**3 - Q2*u**4

def deflection(b, M, Q2, gammav, qv, Qev, Ev=1.0):
    K = b*Ev
    linterm = gammav - 2*Ev*qv*Qev/K**2
    quadterm = qv**2*Qev**2/K**2 - 1
    us = np.linspace(1e-8, 3.0, 200000)
    vals = F(us, b, M, Q2, linterm, quadterm)
    idx = np.where(np.diff(np.sign(vals)))[0]
    if len(idx) == 0:
        return np.nan
    i0 = idx[0]
    u_max = brentq(lambda u: F(u, b, M, Q2, linterm, quadterm), us[i0], us[i0+1])
    integrand = lambda u: 1.0/np.sqrt(max(F(u, b, M, Q2, linterm, quadterm), 1e-300))
    val, _ = quad(integrand, 0, u_max*(1-1e-9), limit=400)
    return 2*val - np.pi

fig, ax = plt.subplots(figsize=(6.2, 4.4))
bs = np.geomspace(20, 400, 40)
for qv, color in zip([-0.3, 0.0, 0.3], ['C0', 'k', 'C3']):
    ds = [deflection(b, 1.0, 0.09, 0.001, qv, 0.3) for b in bs]
    ax.plot(bs, ds, color=color, lw=1.8, label=f'$q={qv:g}$')
ax.plot(bs, 4*1.0/bs, 'k--', lw=1, label=r'$4M/b$ (l\'imite d\'ebil)')
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xlabel(r'$b/M$ (par\'ametro de impacto)')
ax.set_ylabel(r'$\delta\varphi$ (rad)')
ax.set_title('Deflexión de una partícula ultrarelativista')
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig('fig_deflexion.pdf')
fig.savefig('fig_deflexion.png', dpi=150)
plt.close(fig)
print('[OK] fig_deflexion')

# ---------------------------------------------------------------
# Figura 3: radio de la esfera de fotones (q=0) vs Qe, para distintos gamma
# raiz de 4Q^2 u^3 - 6M u^2 + 2u - gamma = 0 (rama fisica, menor u => mayor r)
# ---------------------------------------------------------------
def r_photon(Mv, Q2v, gammav):
    coeffs = [4*Q2v, -6*Mv, 2, -gammav]
    rts = np.roots(coeffs)
    rts = rts[np.abs(rts.imag) < 1e-8].real
    rts = rts[rts > 0]
    if len(rts) == 0:
        return np.nan
    # rama fisica: la que conecta continuamente con u=1/(3M) cuando Q,gamma->0
    rts = rts[np.argmin(np.abs(rts - 1.0/(3*Mv)))]
    return 1.0/rts

fig, ax = plt.subplots(figsize=(6.2, 4.4))
Qes = np.linspace(0.0, 0.95, 60)
for gv, color in zip([0.0, 0.02, 0.05], ['k', 'C0', 'C3']):
    rphs = [r_photon(1.0, Qv**2, gv) for Qv in Qes]
    ax.plot(Qes, rphs, color=color, lw=1.8, label=fr'$\gamma={gv:g}$')
ax.set_xlabel(r'$Q_e/M$')
ax.set_ylabel(r'$r_{\rm ph}/M$')
ax.set_title('Radio de la esfera de fotones')
ax.legend(frameon=False)
fig.tight_layout()
fig.savefig('fig_esfera_fotones.pdf')
fig.savefig('fig_esfera_fotones.png', dpi=150)
plt.close(fig)
print('[OK] fig_esfera_fotones')

# ---------------------------------------------------------------
# Figura 4: retardo de Shapiro vs radio de maximo acercamiento r0, para
# distintos q (fotón ultrarelativista, m=0)
# ---------------------------------------------------------------
def dtdr(rr, Mv, Qev, gammav, qv, K, Ev):
    Br = Bfun(rr, Mv, Qev, gammav)
    num = Ev - qv*Qev/rr
    rad = num**2 - Br*(K**2/rr**2)
    return num/(Br*np.sqrt(max(rad, 1e-300)))

def shapiro_delay(r0, Mv, Qev, gammav, qv, Robs=2000.0, Ev=1.0):
    Br0 = Bfun(r0, Mv, Qev, gammav)
    K = (Ev*r0 - qv*Qev)/np.sqrt(Br0)   # (E-qQe/r0)^2 = B(r0) K^2/r0^2
    val, _ = quad(dtdr, r0*(1+1e-8), Robs, args=(Mv, Qev, gammav, qv, K, Ev), limit=800)
    flat = np.sqrt(Robs**2 - r0**2)
    return val - flat

fig, axs = plt.subplots(1, 2, figsize=(9.6, 4.2))
Robs_fixed = 300.0   # << r_++ ~ 998 para (Qe=0.3, gamma=0.001): evita el horizonte externo
r0s = np.linspace(10, 60, 25)
delays_q0 = [shapiro_delay(r0v, 1.0, 0.3, 0.001, 0.0, Robs=Robs_fixed) for r0v in r0s]
axs[0].plot(r0s, delays_q0, color='k', lw=1.8)
axs[0].set_xlabel(r'$r_0/M$ (radio de m\'aximo acercamiento)')
axs[0].set_ylabel(r'$\Delta t/M$ (un tramo, $q=0$)')
axs[0].set_title('Retardo de Shapiro vs. $r_0$')

qs = np.linspace(-0.4, 0.4, 25)
r0_fixed = 30.0
delays_q = [shapiro_delay(r0_fixed, 1.0, 0.3, 0.001, qv, Robs=Robs_fixed) for qv in qs]
axs[1].plot(qs, delays_q, color='C3', lw=1.8)
axs[1].set_xlabel(r'$q$')
axs[1].set_ylabel(fr'$\Delta t/M$ ($r_0={r0_fixed:g}M$ fijo)')
axs[1].set_title('Retardo de Shapiro vs. $q$')
fig.tight_layout()
fig.savefig('fig_shapiro.pdf')
fig.savefig('fig_shapiro.png', dpi=150)
plt.close(fig)
print('[OK] fig_shapiro')

print('\\nTodas las figuras generadas.')
