"""
Verificacion numerica del momento angular del campo electromagnetico de
un sistema carga-monopolo (calculo de Thomson/Poincare 1896), clave para
el Apendice del monopolo de Dirac.

Monopolo magnetico g en el origen: B(x) = g * xhat / |x|^2
Carga electrica q en posicion d*zhat: E(x) = q*(x-d*zhat)/|x-d*zhat|^3

Momento angular del campo (unidades gaussianas): L = (1/4*pi*c) * int r x (ExB) d^3x
Resultado clasico esperado: L = -(q*g/c) * zhat  (independiente de d,
verificado en Jackson/Poincare 1896), i.e. L_z/(q*g) = -1/c (constante,
independiente de d, q, g por separado).
"""
import numpy as np

def field_ang_momentum_z(q, g, d, N_r=400, N_th=400, r_max=200.0, eps=1e-3):
    # integrar en coordenadas esfericas (r,theta) centradas en el monopolo,
    # explotando simetria azimutal (el integrando de L_z es independiente de phi
    # tras integrar en phi, por la simetria del problema)
    r = np.linspace(eps, r_max, N_r)
    theta = np.linspace(eps, np.pi-eps, N_th)
    R, TH = np.meshgrid(r, theta, indexing='ij')
    dr = r[1]-r[0]
    dth = theta[1]-theta[0]

    x = R*np.sin(TH)   # coordenada radial cilindrica (tomamos phi=0 sin perdida
    z = R*np.cos(TH)   # de generalidad para UN punto, pero integramos phi via 2*pi*x*dr*dth)

    # posicion relativa a la carga
    dx = x
    dz = z - d
    rq = np.sqrt(dx**2 + dz**2)
    rq = np.maximum(rq, 1e-9)

    Ex = q*dx/rq**3
    Ez = q*dz/rq**3
    # B = g * rhat, rhat = (x,0,z)/R  (componentes cilindricas x,z; By=0 en phi=0)
    Bx = g*x/R**3
    Bz = g*z/R**3

    # ExB en phi=0: E=(Ex,0,Ez), B=(Bx,0,Bz) => ExB = (0*Ez-... ) solo componente y:
    # (ExB)_y = Ez*Bx - Ex*Bz
    Sy = Ez*Bx - Ex*Bz   # vector de Poynting (sin el 1/4pi) apunta en phi_hat en este punto

    # r x S : con r=(x,0,z), S=(0,Sy,0) (direccion phi_hat local)
    # (r x phi_hat)_z = x  (geometria cilindrica estandar: r x phihat = -z rhat + x zhat en cilindricas... )
    # mas simple: en coordenadas cilindricas (rho,phi,z), con S=Sy*phihat,
    # (r x S)_z = rho * S_phi = x * Sy
    Lz_density = x * Sy

    # integrar: d^3x = rho * drho * dphi * dz -> en (r,theta): d^3x = r^2 sin(theta) dr dtheta dphi
    # y como el integrando ya está evaluado en phi=0 y es independiente de phi (por simetria
    # azimutal del problema), multiplicamos por 2*pi
    integrand = Lz_density * R**2 * np.sin(TH)
    Lz = 2*np.pi * np.sum(integrand) * dr * dth / (4*np.pi)  # el 1/(4 pi) de gaussianas (c=1)
    return Lz

for (q, g, d) in [(1.0, 1.0, 1.0), (2.0, 1.0, 1.0), (1.0, 3.0, 1.0),
                  (1.0, 1.0, 2.5), (1.0, 1.0, 0.3), (-1.5, 2.0, 1.7)]:
    Lz = field_ang_momentum_z(q, g, d)
    print(f"q={q:+.2f} g={g:+.2f} d={d:.2f}  L_z={Lz:.6f}  L_z/(q*g)={Lz/(q*g):.6f}")
