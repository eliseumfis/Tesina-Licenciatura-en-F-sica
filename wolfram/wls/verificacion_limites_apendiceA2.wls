(* ::Package:: *)

(* =====================================================================
   Respaldo Wolfram Mathematica -- Apendice A.2: limites de consistencia
   (q->0, gamma->0, Q->0, m->0) del caso general de particula cargada
   masiva. Companion simbolico de verificacion_limites.py (verificado
   previamente en Python/sympy antes de escribir este .wls, siguiendo
   la convencion del proyecto). NO ejecutado en este entorno (no hay
   wolframscript disponible); se entrega para que el usuario lo corra.
   ===================================================================== *)

(* ---------------------------------------------------------------
   0) Definiciones generales: B(r) y el polinomio radial P5(r)
      (ecuaciones 2.32 y 7.72-7.78 de la tesina)
   --------------------------------------------------------------- *)
Q2 = Qe^2 + Qm^2;
B[r_] := 1 - 2 M/r + Q2/r^2 - gamma r;

a0 = -K^2 Q2;
a1 = 2 M K^2;
a2 = q^2 Qe^2 - m^2 Q2 - K^2;
a3 = 2 m^2 M + K^2 gamma - 2 E q Qe;
a4 = E^2 - m^2;
a5 = m^2 gamma;
P5[r_] := a5 r^5 + a4 r^4 + a3 r^3 + a2 r^2 + a1 r + a0;

(* chequeo cruzado con la definicion directa (ecuaciones 7.2-7.4) *)
P5directo[r_] := r^4 (E - q Qe/r)^2 - m^2 r^4 B[r] - K^2 r^2 B[r];
Print["[chequeo 0] P5(r) - P5directo(r) = ",
  Simplify[P5[r] - P5directo[r]]];

(* ---------------------------------------------------------------
   1) LIMITE q -> 0 : particula neutra
   --------------------------------------------------------------- *)
Print[Style["LIMITE 1: q -> 0 (particula neutra)", Bold]];

P5qneutro = P5[r] /. q -> 0;
P5qneutroEsperado = m^2 gamma r^5 + (E^2 - m^2) r^4 +
    (2 m^2 M + K^2 gamma) r^3 - (m^2 Q2 + K^2) r^2 + 2 M K^2 r - K^2 Q2;
Print["[1a] P5|_{q=0} - esperado = ",
  Simplify[P5qneutro - P5qneutroEsperado]];

VpmGeneral[r_] := q Qe/r + Sqrt[B[r] (m^2 + K^2/r^2)];
Print["[1b] V+(r)|_{q=0} - sqrt(B(m^2+K^2/r^2)) = ",
  Simplify[(VpmGeneral[r] /. q -> 0) - Sqrt[B[r] (m^2 + K^2/r^2)]]];

ThetaGeneral[th_] := K^2 - Csc[th]^2 (J + q Qm Cos[th])^2;
ThetaQneutro = Simplify[(ThetaGeneral[th] /. q -> 0) /. K -> J];
Print["[1c] Theta(theta)|_{q=0,K=J} = ", ThetaQneutro,
  "   (debe ser -J^2 Cot[theta]^2)"];
Print["      diferencia con -J^2 Cot[th]^2 : ",
  Simplify[ThetaQneutro - (-J^2 Cot[th]^2)]];

Jcal = Sqrt[K^2 + q^2 Qm^2];
costhetac = -q Qm/Jcal;
Print["[1d] Limit[cos(theta_c), q->0] = ", Limit[costhetac, q -> 0]];

(* d(phi)/d(lambda) reducido (ecuaciones 6.9-6.13) *)
dphidlambda[psi_] := (1/2) (J + q Qm)/(alpham - AA Cos[psi]) +
    (1/2) (J - q Qm)/(alphap + AA Cos[psi]);
dphidlambdaQneutro = dphidlambda[psi] /. {q -> 0, alpham -> 1, alphap -> 1,
    AA -> 0};
Print["[1e] dphi/dlambda|_{q=0} = ", dphidlambdaQneutro, "  (debe ser J)"];

(* ---------------------------------------------------------------
   2) LIMITE gamma -> 0 : Reissner-Nordstrom dionica pura
   --------------------------------------------------------------- *)
Print[Style["LIMITE 2: gamma -> 0 (RN dionica pura, cf. Pugliese-Quevedo-Ruffini 2011)",
  Bold]];

P5gamma0 = Expand[P5[r] /. gamma -> 0];
Print["[2a] Coeficiente de r^5 en P5|_{gamma=0} : ", Coefficient[P5gamma0, r, 5],
  "  (debe ser 0: colapsa a cuartico)"];
P4gamma0 = P5gamma0;
Print["[2b] P4(r)|_{gamma=0} = ", P4gamma0];

(* comparacion con Pugliese-Quevedo-Ruffini 2011, ec.(7): m=1, Qm=0 *)
VpmPQRtesina[r_] := (VpmGeneral[r] /. gamma -> 0) /. {m -> 1, Qm -> 0};
VpmPQR[r_] := q Qe/r + Sqrt[(1 + K^2/r^2) (1 - 2 M/r + Qe^2/r^2)];
Print["[2c] V_pm(r)|_{gamma=0,m=1,Qm=0} - V_PQR(r) = ",
  Simplify[VpmPQRtesina[r] - VpmPQR[r]], "   (debe ser 0: coincidencia EXACTA)"];

(* ---------------------------------------------------------------
   3) LIMITE Q -> 0 : Schwarzschild(-quintaesencia)
   --------------------------------------------------------------- *)
Print[Style["LIMITE 3: Q -> 0 (Schwarzschild-quintaesencia / Schwarzschild)", Bold]];

BQ0[r_] := B[r] /. {Qe -> 0, Qm -> 0};
Print["[3a] B(r)|_{Q=0} = ", Simplify[BQ0[r]], "   (debe ser 1-2M/r-gamma r)"];
Print["[3b] B(r)|_{Q=0,gamma=0} = ", Simplify[BQ0[r] /. gamma -> 0],
  "   (debe ser 1-2M/r, Schwarzschild puro)"];

rdot2General[r_] := (E - q Qe/r)^2 - B[r] (m^2 + K^2/r^2);
rdot2Q0 := (rdot2General[r] /. {Qe -> 0, Qm -> 0}) /. gamma -> 0;
rdot2Schw[r_] := E^2 - (1 - 2 M/r) (m^2 + K^2/r^2);
Print["[3c] rdot^2|_{Q=0,gamma=0} - rdot^2_Schwarzschild = ",
  Simplify[rdot2Q0 - rdot2Schw[r]]];

(* Ecuacion de orbita de Binet: derivar (d^2u/dphi^2 + u = M/K^2 + 3 M u^2) *)
(* a partir de r^2 rdot^2 = (E^2-1) r^2+2Mr-K^2+2MK^2/r con m=1, cambio u=1/r *)
r2rdot2[r_] := Simplify[r^2 (rdot2Schw[r] /. m -> 1)];
Print["[3d] r^2 rdot^2 (m=1, Schwarzschild) = ", Expand[r2rdot2[r]]];

(* clasico: con u=1/r y dphi/dtau=K/r^2 se obtiene (du/dphi)^2 = (E^2-1)/K^2+2Mu/K^2-u^2+2Mu^3 *)
duphiSq[u_] := (E^2 - 1)/K^2 + 2 M u/K^2 - u^2 + 2 M u^3;
binetLHS[u_] := D[duphiSq[u], u]/2; (* d/du de (1/2)(du/dphi)^2 da el "potencial" derivado *)
Print["[3e] Chequeo Binet: d/dphi[(du/dphi)^2] = 2(du/dphi)(d^2u/dphi^2); dividiendo,"];
Print["      d^2u/dphi^2 = (1/2) d/du[(du/dphi)^2] = ", Simplify[binetLHS[u]],
  "   => d^2u/dphi^2 + u = M/K^2 + 3 M u^2  (identidad clasica de Chandrasekhar 1983)"];
Print["      verificacion: (M/K^2+3 M u^2) - (binetLHS[u]+u) = ",
  Simplify[(M/K^2 + 3 M u^2) - (binetLHS[u] + u)]];

(* ---------------------------------------------------------------
   4) LIMITE m -> 0 : caso fotonico, comparacion con la ec. (7.35)
      y con Jelvez-Olivares-Pincheira-Villanueva 2026
   --------------------------------------------------------------- *)
Print[Style["LIMITE 4: m -> 0 (caso fotonico, comparar con Villanueva et al. 2026)",
  Bold]];

P5m0qgen = Expand[P5[r] /. m -> 0];
Print["[4a] P5(r)|_{m=0}, q generico = ", P5m0qgen];

bsub = K -> b E;
P5m0b = Expand[P5m0qgen /. bsub];
P4bracket735 = E^2 (r^4 + gamma b^2 r^3 - b^2 r^2 + 2 M b^2 r - Q2 b^2);
P4qQeExtra = q Qe r^2 (q Qe - 2 E r);
Print["[4b] P5|_{m=0} - [E^2*(bracket 7.35) + qQe r^2 (qQe-2Er)] = ",
  Simplify[P5m0b - (P4bracket735 + P4qQeExtra)],
  "   (debe ser 0: descomposicion exacta)"];

Print["[4c] El termino residual qQe r^2(qQe-2Er) con q->0 : ",
  Simplify[P4qQeExtra /. q -> 0], "   (se anula identicamente)"];

P5m0q0 = Simplify[P5m0b /. q -> 0];
Print["[4d] P5|_{m=0,q=0} = ", P5m0q0,
  "   (debe coincidir con la ecuacion 7.35 de la tesina)"];

(* Verificacion numerica de las orbitas OFK (7.56) contra la ODE (7.38), *)
(* para un cuartico generico con 4 raices reales (chequeo estructural)   *)
Print[Style["Chequeo numerico OFK (ecuacion 7.56) vs ODE (7.38)", Bold]];
rD0 = 5.0; rF0 = 3.0; rf0 = 2.0; r40 = 1.0; b0 = 1.0;
P4num[rr_] := (rr - rD0) (rr - rF0) (rr - rf0) (rr - r40);
Lambda0 = (rD0 - r40)/(rF0 - r40);
Ksq0 = (rD0 - r40)/(rF0 - r40) * (rF0 - rf0)/(rD0 - rf0);
kappa0 = Sqrt[(rD0 - rf0) (rF0 - r40)]/(2 b0);
rphi[phi_] := (rD0 - rF0 Lambda0 JacobiSN[kappa0 phi, Ksq0]^2)/(
    1 - Lambda0 JacobiSN[kappa0 phi, Ksq0]^2);
testphis = Table[phiv, {phiv, 0.01, 0.5, 0.05}];
errs = Table[
   With[{h = 10^-5},
    Abs[((rphi[phiv + h] - rphi[phiv - h])/(2 h))^2 -
       P4num[rphi[phiv]]/b0^2]/Abs[P4num[rphi[phiv]]/b0^2]],
   {phiv, testphis}];
Print["[4e] Errores relativos maximos (dr/dphi)^2 vs P4/b^2 sobre la grilla: ",
  Max[errs]];

Print[Style["Fin de la verificacion. Ver tambien verificacion_limites.py \
(sympy) y verificacion_sn_generico.py (scipy) para el respaldo numerico \
independiente previo a este script.", Italic]];
