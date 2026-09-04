import numpy as np
from scipy.special import ellipj

# Verificacion PURAMENTE matematica de la formula (7.56)-(7.59):
# para un polinomio cuartico con 4 raices reales P4(r)=(r-rD)(r-rF)(r-rf)(r-r4),
# rD>rF>rf>r4, la solucion de (dr/dphi)^2=P4(r)/b^2 (con b=1, leading coeff=1)
# es r(phi)=(rD-rF*Lambda*sn^2(kappa phi))/(1-Lambda*sn^2(kappa phi))

r4, rf, rF, rD = 1.0, 2.0, 3.0, 5.0
b = 1.0

def P4(r):
    return (r-rD)*(r-rF)*(r-rf)*(r-r4)

Lambda = (rD-r4)/(rF-r4)
Ksq = (rD-r4)/(rF-r4) * (rF-rf)/(rD-rf)
kappa = np.sqrt((rD-rf)*(rF-r4))/(2*b)
print("Lambda=",Lambda,"K^2=",Ksq,"kappa=",kappa)

phi = np.linspace(1e-4, 4.0, 2000)
sn, cn, dn, ph = ellipj(kappa*phi, Ksq)
r_of_phi = (rD - rF*Lambda*sn**2) / (1 - Lambda*sn**2)
print("r(0)=", r_of_phi[0], " (debe ser rD =", rD, ")")

drdphi = np.gradient(r_of_phi, phi)
lhs = drdphi**2
rhs = P4(r_of_phi)/b**2
mask = np.abs(phi-2.0) > 0  # todo el rango, evitar bordes del gradiente
err = np.abs(lhs[5:-5]-rhs[5:-5])
print("error absoluto max (excluyendo bordes):", err.max())
print("valor tipico de P4/b^2:", np.median(np.abs(rhs)))
print("error relativo tipico:", np.median(err)/np.median(np.abs(rhs)+1e-12))
