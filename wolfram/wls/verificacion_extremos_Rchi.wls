(* ::Package:: *)

(* =====================================================================
   Respaldo Wolfram Mathematica -- Extremal (R,chi) formulas para
   B(r) = 1 - 2M/r + Q^2/r^2 - gamma r  (agujero negro magneticamente
   cargado con quintaesencia). Companion simbolico/numerico de
   verificacion_extremos_Rchi.py (ya verificado numericamente a
   precision de maquina). Rederiva simbolicamente las tres formulas
   cerradas de villanueva_extremos_Rchi.tex y las contrasta con
   Solve/Reduce puros de Mathematica, sin asumir nada del calculo a
   mano. NO ejecutado en este entorno (no hay wolframscript
   disponible); se entrega para que el usuario lo corra.
   ===================================================================== *)

(* ---------------------------------------------------------------
   0) Polinomio de horizontes y condicion de raiz doble
   --------------------------------------------------------------- *)
P[r_] := gamma r^3 - r^2 + 2 M r - Q^2;
Print[Style["0) Polinomio de horizontes", Bold]];
Print["P(r) = ", P[r]];

(* condicion de extremo: P(re)=0, P'(re)=0 *)
extCond = {P[re] == 0, D[P[r], r] /. r -> re, D[P[r], r] /. r -> re} // First;
sol1 = Solve[{P[re] == 0, (D[P[r], r] /. r -> re) == 0}, {M, Q}];
Print["Solve[{P(re)=0, P'(re)=0}, {M,Q}] -> Mext(re), Qext(re):"];
Print[Simplify[sol1]];
(* debe reproducir Mext = re - (3/2) gamma re^2 , Qext^2 = re^2 (1-2 gamma re) *)
Mext = re - (3/2) gamma re^2;
Q2ext = re^2 (1 - 2 gamma re);
chk0 = Simplify[{Mext, Q2ext} - {M, Q^2} /. sol1[[1]]];
Print["[chequeo] Mext,Q2ext (formula) - solucion Solve = ", chk0, "  (debe ser {0,0})"];

(* ---------------------------------------------------------------
   1) Q fijo (rama exterior): eliminar gamma a M fijo, resolver re(M,Q)
   --------------------------------------------------------------- *)
Print[Style["\n1) Caso Q fijo (rama exterior)", Bold]];
gammaOfRe = Solve[Mext == M, gamma][[1, 1, 2]];
Print["gamma(re) a M fijo: ", gammaOfRe];
Q2ofRe = Simplify[Q2ext /. gamma -> gammaOfRe];
Print["Q^2(re) a M fijo: ", Expand[Q2ofRe]];
(* re^2 - 4 M re + 3 Q^2 = 0 *)
reRoots = Solve[re^2 - 4 M re + 3 Q^2 == 0, re];
Print["Raices re(M,Q): ", reRoots];
reExt = re /. reRoots[[2]]; (* rama exterior = raiz mayor: 2M+sqrt(4M^2-3Q^2) *)
gammaExt = Simplify[gammaOfRe /. re -> reExt];
Print["gamma_ext,exterior(M,Q) = ", gammaExt];

qsub = Q -> q M;
gammaExtQ = Simplify[gammaExt /. qsub, Assumptions -> {M > 0, 0 < q < 2/Sqrt[3]}];
Print["en terminos de q=Q/M: gamma_ext = ", gammaExtQ];

chiExt = Simplify[Sqrt[1 - 6 gammaExtQ M], Assumptions -> {M > 0, 0 < q < 2/Sqrt[3]}];
Print["chi = sqrt(1-6 gamma_ext M) = ", chiExt,
  "   (forma cerrada esperada: sqrt(4-3q^2)/(2+sqrt(4-3q^2)))"];
sSym = Sqrt[4 - 3 q^2];
chiClaim = sSym/(2 + sSym);
Print["[chequeo] chi(simbolico) - chi(forma cerrada esperada) = ",
  Simplify[chiExt - chiClaim, Assumptions -> {0 < q < 2/Sqrt[3]}], "  (debe ser 0)"];

(* chequeo numerico puntual, M=1,Q=0.8 *)
numChk1 = {gammaExt, chiExt} /. {M -> 1, Q -> 0.8};
Print["[chequeo numerico] {gamma_ext,chi} en (M,Q)=(1,0.8) = ", numChk1,
  "   (esperado {0.137409, 0.418980})"];

(* ---------------------------------------------------------------
   2) gamma fijo (rama interior): resolver re(M,gamma) directo de Mext=M
   --------------------------------------------------------------- *)
Print[Style["\n2) Caso gamma fijo (rama interior)", Bold]];
reRootsGamma = Solve[(3/2) gamma re^2 - re + M == 0, re];
Print["Raices re(M,gamma) de Mext(re)=M: ", reRootsGamma];
reInt = re /. reRootsGamma[[1]]; (* rama interior = raiz menor *)
chiGamma = Simplify[1 - 3 gamma reInt /. re -> reInt,
   Assumptions -> {gamma > 0, M > 0}] // Simplify;
Print["chi (definida via R=r/r_gamma, r_gamma=1/(3gamma)) debe dar sqrt(1-6 gamma M):"];
chiDirect = Sqrt[1 - 6 gamma M];
Print["chi = ", chiDirect];

Q2int = Simplify[Q2ext /. re -> reInt];
rgamma = 1/(3 gamma);
Q2intClaim = (rgamma^2/3)(1 - chiDirect)^2 (1 + 2 chiDirect);
Print["[chequeo] Q2_ext,interior(re real) - forma cerrada (r_gamma,chi) = ",
  Simplify[Q2int - Q2intClaim, Assumptions -> {gamma > 0, M > 0, 6 gamma M < 1}],
  "  (debe ser 0)"];

numChk2 = {chiDirect, Sqrt[Q2intClaim]} /. {M -> 1, gamma -> 0.05};
Print["[chequeo numerico] {chi,Q_ext} en (M,gamma)=(1,0.05) = ", numChk2,
  "   (esperado {0.836660, 1.027936})"];

(* ---------------------------------------------------------------
   3) Caso critico: triple raiz => chi=0 => gamma=1/(6M), Q=2M/sqrt3
   --------------------------------------------------------------- *)
Print[Style["\n3) Caso critico (triple degeneracion)", Bold]];
tripleCond = Solve[{P[re] == 0, (D[P[r], r] /. r -> re) == 0,
    (D[P[r], {r, 2}] /. r -> re) == 0}, {M, Q, gamma}];
Print["Solve[{P=P'=P''=0}, {M,Q,gamma}] -> ", Simplify[tripleCond]];
Print["(debe reproducir gamma=1/(6M) [con re=2M], Q=2M/Sqrt[3])"];

Print[Style["\nFin de la verificacion. Companion: verificacion_extremos_Rchi.py \
(numpy, ya verificado a precision de maquina).", Italic]];
