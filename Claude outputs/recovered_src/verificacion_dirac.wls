(* ::Package:: *)

(* =====================================================================
   Respaldo Wolfram Mathematica -- Apendice C: monopolo de Dirac y su
   cuantizacion. La tesina usa la forma GLOBAL SIMETRICA del potencial,
   A_phi = -Qm*Cos[theta] (una sola expresion, NO las dos cartas de
   Wu-Yang). Este script verifica (a) que esa forma reproduce B=Qm rhat,
   (b) que es el promedio de dos cartas "buenas" (regulares en un polo
   cada una) que difieren de ella por una constante (transformacion de
   norma local), (c) que la cuantizacion de Dirac qg=n*hbar*c/2 se
   obtiene de la diferencia relativa 2*Qm entre esas dos cartas, (d) el
   momento angular del campo carga-monopolo L=-qg rhat (companion
   numerico de verificacion_dirac.py, ya verificado en Python/numpy), y
   (e) que en la condicion de Schwinger-Zwanziger diadica, Qe se
   cancela. NO ejecutado en este entorno (no hay wolframscript
   disponible).
   ===================================================================== *)

(* ---------------------------------------------------------------
   1) Potencial global simetrico de la tesina: A_phi = -Qm*Cos[theta]
   --------------------------------------------------------------- *)
Aphi[theta_] := -g Cos[theta];

(* B_r = (1/(r^2 Sin[theta])) D[A_phi, theta]  (en esfericas, A_phi
   dependiente solo de theta; NO llevar un Sin[theta] extra dentro de
   la derivada) *)
BrFromA[Aphi_, theta_, r_] := D[Aphi[theta], theta]/(r^2 Sin[theta]);

Print["B_r desde A_phi = -g Cos[theta]:  ", Simplify[BrFromA[Aphi, theta, r]]];
Print["Debe dar g/r^2 (radial, independiente de theta) -- monopolo de carga +g"];

(* ---------------------------------------------------------------
   2) Relacion con las dos cartas "buenas" de Wu-Yang (via corrimiento
      constante = transformacion de norma local)
   --------------------------------------------------------------- *)
Aphi1[theta_] := g (1 - Cos[theta]);   (* regular en theta=0 *)
Aphi2[theta_] := -g (1 + Cos[theta]);  (* regular en theta=Pi *)

Print["B_r desde carta 1 (buena en polo norte): ", Simplify[BrFromA[Aphi1, theta, r]]];
Print["B_r desde carta 2 (buena en polo sur):   ", Simplify[BrFromA[Aphi2, theta, r]]];

Print["Promedio (Aphi1+Aphi2)/2 - Aphi = ", Simplify[(Aphi1[theta]+Aphi2[theta])/2 - Aphi[theta]],
  "  (debe ser 0: la forma simetrica es el promedio de las dos cartas)"];
Print["Aphi1 - Aphi = ", Simplify[Aphi1[theta]-Aphi[theta]], "  (debe ser +g, constante)"];
Print["Aphi2 - Aphi = ", Simplify[Aphi2[theta]-Aphi[theta]], "  (debe ser -g, constante)"];

diffCuerda = Simplify[(Aphi1[theta] - Aphi2[theta])];
Print["A_phi^(1) - A_phi^(2) = ", diffCuerda, "  (= 2g, independiente de theta: transformacion de norma relativa)"];

(* ---------------------------------------------------------------
   3) Condicion de cuantizacion de Dirac desde la fase de Aharonov-Bohm
   --------------------------------------------------------------- *)
alpha = (q/(hbar c)) diffCuerda 2 Pi;
Print["Fase alpha = ", alpha, "  (imponer alpha = 2 Pi n)"];
Print["=> condicion: q*g = n*hbar*c/2"];

(* ---------------------------------------------------------------
   4) Momento angular del campo (chequeo numerico independiente del de
      Python, mismo metodo: integracion en (r,theta) con simetria azimutal)
   --------------------------------------------------------------- *)
fieldAngMomentumZ[qval_?NumericQ, gval_?NumericQ, dval_?NumericQ] :=
  Module[{integrand, Lz},
   integrand[rr_, th_] := Module[{x, z, dx, dz, rq, Ex, Ez, Bx, Bz, Sy},
     x = rr Sin[th]; z = rr Cos[th];
     dx = x; dz = z - dval;
     rq = Max[Sqrt[dx^2 + dz^2], 10^-9];
     Ex = qval dx/rq^3; Ez = qval dz/rq^3;
     Bx = gval x/rr^3; Bz = gval z/rr^3;
     Sy = Ez Bx - Ex Bz;
     x Sy rr^2 Sin[th]
     ];
   Lz = (2 Pi/(4 Pi)) NIntegrate[integrand[rr, th],
     {rr, 10^-3, 200}, {th, 10^-3, Pi - 10^-3},
     Method -> "AdaptiveMonteCarlo", MaxPoints -> 200000];
   Lz];
Print["[chequeo numerico] L_z/(q g) para (q,g,d)=(1,1,1): ",
  N[fieldAngMomentumZ[1., 1., 1.]/(1.*1.)], "   (debe ser ~ -1)"];

(* ---------------------------------------------------------------
   5) Schwinger-Zwanziger diadico: Qe se cancela
   --------------------------------------------------------------- *)
SZ[q1_, g1_, q2_, g2_] := q1 g2 - q2 g1;
Print["SZ(particula=(q,0), agujero negro=(Qe,Qm)) = ",
  Simplify[SZ[q, 0, Qe, Qm]], "   (debe ser -q*Qm, independiente de Qe)"];

Print[Style["Fin de la verificacion. Ver tambien verificacion_dirac.py (numpy) \
para el respaldo numerico independiente previo a este script.", Italic]];
