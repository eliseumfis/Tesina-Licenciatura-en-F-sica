"""
Cardano trigonometrico/hiperbolico para el cubico C3(r) del subcaso K=0 (caida radial pura).
Complementa la reduccion de Weierstrass de la Fase 6, Sec.4, dando los puntos de retorno r_k
en forma cerrada algebraica (sin invertir la funcion elipse).

C3(r) = a r^3 + b r^2 + c r + d,  a=m^2 gamma, b=E^2-m^2, c=2 m^2 M, d=-m^2 Q^2
Deprimido monico: xi^3 + p3 xi + q3 = 0,  r = xi - b/(3a)
"""
import numpy as np
import matplotlib.pyplot as plt

M, Qc, gam, m = 1.0, 0.3, 0.05, 1.0


def abcd(E):
    a = m**2*gam
    b = E**2-m**2
    c = 2*m**2*M
    d = -m**2*Qc**2
    return a, b, c, d


def p3q3(E):
    a, b, c, d = abcd(E)
    p3 = 2*M/gam - (E**2-m**2)**2/(3*gam**2*m**4)
    q3 = -Qc**2/gam - 2*M*(E**2-m**2)/(3*gam**2*m**2) + 2*(E**2-m**2)**3/(27*gam**3*m**6)
    return p3, q3


def roots_trig(E):
    """Delta>0 branch: three real roots, cosine formula."""
    a, b, c, d = abcd(E)
    p3, q3 = p3q3(E)
    shift = b/(3*a)
    arg = np.clip((3*q3)/(2*p3)*np.sqrt(-3/p3), -1, 1)
    xis = [2*np.sqrt(-p3/3)*np.cos((1/3)*np.arccos(arg) - 2*np.pi*k/3) for k in range(3)]
    return sorted(xi - shift for xi in xis)


def root_sinh(E):
    """Delta<0, p3>0 branch: one real root, sinh formula."""
    a, b, c, d = abcd(E)
    p3, q3 = p3q3(E)
    shift = b/(3*a)
    xi0 = -2*np.sqrt(p3/3)*np.sinh((1/3)*np.arcsinh((3*q3)/(2*p3)*np.sqrt(3/p3)))
    return xi0 - shift


def root_cosh_generic(p3, q3):
    """Delta<0, p3<0 branch: one real root, cosh formula (generic test, not this problem's params)."""
    sgn = -1 if q3 > 0 else 1
    xi0 = sgn*2*np.sqrt(-p3/3)*np.cosh((1/3)*np.arccosh(-3*abs(q3)/(2*p3)*np.sqrt(-3/p3)))
    return xi0


# ---------------------------------------------------------------------------
# 1. Verificacion contra numpy.roots, barrido en E, clasificacion de subcasos
# ---------------------------------------------------------------------------
print("=== Barrido en E: clasificacion de subcasos y verificacion ===")
Es = np.linspace(0.0, 1.2, 25)
Es_fine = np.linspace(0.55, 0.75, 21)  # zona de transicion, resolucion fina
subcaseA, subcaseB, subcaseC = [], [], []
for E in np.sort(np.concatenate([Es, Es_fine])):
    a, b, c, d = abcd(E)
    p3, q3 = p3q3(E)
    Delta = -4*p3**3 - 27*q3**2
    direct = np.roots([a, b, c, d])
    nreal = sum(1 for z in direct if abs(z.imag) < 1e-7)
    if Delta > 0:
        rk = roots_trig(E)
        direct_real = sorted([z.real for z in direct])
        err = max(abs(np.array(rk)-np.array(direct_real)))
        subcaseA.append((E, rk))
        tag = f"A (trig)         err={err:.2e}"
    elif p3 > 0:
        r0 = root_sinh(E)
        direct_real = [z.real for z in direct if abs(z.imag) < 1e-7][0]
        err = abs(r0-direct_real)
        subcaseB.append((E, r0))
        tag = f"B (sinh, p3>0)   err={err:.2e}"
    else:
        sgn = -1 if q3 > 0 else 1
        xi0 = sgn*2*np.sqrt(-p3/3)*np.cosh((1/3)*np.arccosh(-3*abs(q3)/(2*p3)*np.sqrt(-3/p3)))
        r0 = xi0 - b/(3*a)
        direct_real = [z.real for z in direct if abs(z.imag) < 1e-7][0]
        err = abs(r0-direct_real)
        subcaseC.append((E, r0))
        tag = f"C (cosh, p3<0)   err={err:.2e}"
    print(f"E={E:5.3f}  Delta={Delta:12.4g}  p3={p3:9.4f}  nreal={nreal}  {tag}")

print(f"\nRango A (Delta>0): E in [{subcaseA[0][0]:.3f}, {subcaseA[-1][0]:.3f}]")
print(f"Rango C (Delta<0,p3<0): E in [{subcaseC[0][0]:.3f}, {subcaseC[-1][0]:.3f}]  <-- SI se realiza fisicamente")
print(f"Rango B (Delta<0,p3>0): E in [{subcaseB[0][0]:.3f}, {subcaseB[-1][0]:.3f}]")

print("\n=== Verificacion adicional formula cosh con cubico abstracto generico ===")
p3t, q3t = -5.0, 10.0
r_generic_direct = [z.real for z in np.roots([1, 0, p3t, q3t]) if abs(z.imag) < 1e-9][0]
r_generic_cosh = root_cosh_generic(p3t, q3t)
print(f"p3={p3t}, q3={q3t}: numpy.roots -> {r_generic_direct:.12f},  formula cosh -> {r_generic_cosh:.12f},"
      f"  diff={abs(r_generic_direct-r_generic_cosh):.2e}")

# ---------------------------------------------------------------------------
# 2. Verificacion cruzada contra la solucion de Weierstrass (Sec.4 original)
# ---------------------------------------------------------------------------
print("\n=== Verificacion cruzada contra Weierstrass (E=0.30, subcaso A) ===")
E0 = 0.30
a, b, c, d = abcd(E0)
p_prime = c - b**2/(3*a)
q_dprime = d - b*c/(3*a) + 2*b**3/(27*a**2)
k = (4/a)**(1/3)
g2 = -p_prime*k
g3 = -q_dprime
# raices del cubico de Weierstrass 4x^3-g2 x-g3=0  <=>  x^3-(g2/4)x-(g3/4)=0
ew = np.roots([1, 0, -g2/4, -g3/4])
ew_real = sorted([z.real for z in ew if abs(z.imag) < 1e-9])
r_from_weierstrass = sorted([k*e - b/(3*a) for e in ew_real])
r_from_cardano = roots_trig(E0)
print("raices via Weierstrass (e_i -> r=k*e_i-b/3a):", r_from_weierstrass)
print("raices via Cardano trig:                      ", r_from_cardano)
print("diferencia maxima:", max(abs(np.array(r_from_weierstrass)-np.array(r_from_cardano))))

# ---------------------------------------------------------------------------
# 3. Graficos
# ---------------------------------------------------------------------------
fig, axes = plt.subplots(1, 3, figsize=(16, 5))

# panel (a): C3(r) para E en subcaso A, con raices marcadas
E_A = 0.30
a, b, c, d = abcd(E_A)
rr = np.linspace(-1, 17, 2000)
C3vals = a*rr**3+b*rr**2+c*rr+d
axes[0].plot(rr, C3vals, lw=1.3)
axes[0].axhline(0, color='gray', lw=0.6)
for rk in roots_trig(E_A):
    axes[0].axvline(rk, color='red', ls='--', lw=0.8)
    axes[0].plot(rk, 0, 'ro', ms=5)
axes[0].set_xlabel(r"$r$")
axes[0].set_ylabel(r"$C_3(r)$")
axes[0].set_title(f"Subcaso A ($\\Delta>0$, E={E_A}): tres raíces reales\n(fórmula trigonométrica)")

# panel (b): C3(r) para E en subcaso C (Delta<0, p3<0), con la unica raiz marcada
E_C = 0.65
a, b, c, d = abcd(E_C)
p3, q3 = p3q3(E_C)
shift = b/(3*a)
sgn = -1 if q3 > 0 else 1
xi0 = sgn*2*np.sqrt(-p3/3)*np.cosh((1/3)*np.arccosh(-3*abs(q3)/(2*p3)*np.sqrt(-3/p3)))
r0_C = xi0 - shift
rrC = np.linspace(-1, 8, 2000)
C3valsC = a*rrC**3+b*rrC**2+c*rrC+d
axes[1].plot(rrC, C3valsC, lw=1.3, color='tab:green')
axes[1].axhline(0, color='gray', lw=0.6)
axes[1].axvline(r0_C, color='red', ls='--', lw=0.8)
axes[1].plot(r0_C, 0, 'ro', ms=5)
axes[1].set_xlabel(r"$r$")
axes[1].set_ylabel(r"$C_3(r)$")
axes[1].set_title(f"Subcaso C ($\\Delta<0,p_3<0$, E={E_C}): única raíz real\n(fórmula hiperbólica coseno)")

# panel (c): C3(r) para E en subcaso B (Delta<0, p3>0), con la unica raiz marcada
E_B = 0.85
a, b, c, d = abcd(E_B)
rr2 = np.linspace(-1, 8, 2000)
C3vals2 = a*rr2**3+b*rr2**2+c*rr2+d
axes[2].plot(rr2, C3vals2, lw=1.3, color='tab:orange')
axes[2].axhline(0, color='gray', lw=0.6)
r0 = root_sinh(E_B)
axes[2].axvline(r0, color='red', ls='--', lw=0.8)
axes[2].plot(r0, 0, 'ro', ms=5)
axes[2].set_xlabel(r"$r$")
axes[2].set_ylabel(r"$C_3(r)$")
axes[2].set_title(f"Subcaso B ($\\Delta<0,p_3>0$, E={E_B}): única raíz real\n(fórmula hiperbólica seno)")

plt.tight_layout()
plt.savefig("cardano_K0_roots.png", dpi=150)
print("\nFigura guardada: cardano_K0_roots.png")

# panel adicional: Delta(E) mostrando la transicion A/B
fig2, ax = plt.subplots(figsize=(7, 4.5))
Ds = []
for E in Es:
    p3, q3 = p3q3(E)
    Ds.append(-4*p3**3-27*q3**2)
ax.plot(Es, Ds, lw=1.5)
ax.axhline(0, color='gray', lw=0.7)
ax.set_xlabel("E")
ax.set_ylabel(r"$\Delta(E)=-4p_3^3-27q_3^2$")
ax.set_title("Transición Subcaso A ($\\Delta>0$) $\\to$ Subcaso B ($\\Delta<0$)")
plt.tight_layout()
plt.savefig("cardano_K0_Delta.png", dpi=150)
print("Figura guardada: cardano_K0_Delta.png")
