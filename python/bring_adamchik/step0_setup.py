import sympy as sp

# physical parameters
E,K,M,Qc,gq,m = sp.symbols('E K M Q gamma_q m', real=True)

# physical P5(r) coefficients (from Fase 6 / fase6-continuacion), leading a5=m^2 gamma_q
a5 = m**2*gq
a4 = E**2-m**2
a3 = 2*m**2*M+K**2*gq
a2 = -(m**2*Qc**2+K**2)
a1 = 2*M*K**2
a0 = -K**2*Qc**2

print("a5,a4,a3,a2,a1,a0 =")
for nm,val in zip("a5 a4 a3 a2 a1 a0".split(), [a5,a4,a3,a2,a1,a0]):
    print(nm,"=",val)

# monic normalization: x^5 + A4 x^4 + A3 x^3 + A2 x^2 + A1 x + A0 = 0
A4 = sp.simplify(a4/a5)
A3 = sp.simplify(a3/a5)
A2 = sp.simplify(a2/a5)
A1 = sp.simplify(a1/a5)
A0 = sp.simplify(a0/a5)
print("\nA4,A3,A2,A1,A0 =")
for nm,val in zip("A4 A3 A2 A1 A0".split(), [A4,A3,A2,A1,A0]):
    print(nm,"=",val)

import pickle
with open("coeffs.pkl","wb") as f:
    pickle.dump({'E':E,'K':K,'M':M,'Qc':Qc,'gq':gq,'m':m,
                 'a5':a5,'a4':a4,'a3':a3,'a2':a2,'a1':a1,'a0':a0,
                 'A4':A4,'A3':A3,'A2':A2,'A1':A1,'A0':A0}, f)
