import numpy as np
from scipy.integrate import solve_ivp
import comun as C
Mv, Qv, gv, E = 1.0, 0.3, 0.001, 1.0
rh = C.horizontes(M=Mv, Q=Qv, g=gv)[1]
def traza(qv, b, u0=1e-4):
    J = b*E
    a4, a3, a2, a1, a0 = -Qv**2, 2*Mv, qv**2*Qv**2/J**2 - 1, gv - 2*E*qv*Qv/J**2, 1/b**2
    F = lambda u: a4*u**4 + a3*u**3 + a2*u**2 + a1*u + a0
    f = lambda s, y: [y[1], 0.5*(4*a4*y[0]**3 + 3*a3*y[0]**2 + 2*a2*y[0] + a1)]
    ev = lambda s, y: y[0] - u0*0.999; ev.terminal = True; ev.direction = -1
    sol = solve_ivp(f, (0, 20), [u0, np.sqrt(F(u0))], events=[ev], rtol=1e-11, atol=1e-13, max_step=0.01, method="DOP853")
    s, u = sol.t, sol.y[0]
    ph = np.pi - np.arcsin(b*u0) - s
    return np.cos(ph)/u, np.sin(ph)/u, s[-1] - np.pi
