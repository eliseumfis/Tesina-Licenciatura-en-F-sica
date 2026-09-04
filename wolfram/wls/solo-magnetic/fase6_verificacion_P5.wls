(* ::Package:: *)

(* =====================================================================
   Fase 6 -- Verificacion simbolica del polinomio radial P5(r).

   Estructura (mismo patron que fases anteriores):
     1. Derivacion de P5(r) desde la ecuacion radial y el tiempo de Mino.
     2. Checkpoint m->0: comparacion termino a termino con el P4(r) de
        Jelvez-Olivares-Pincheira-Villanueva (JOPV), "Photon paths in a
        magnetically charged black hole immersed in a quintessence field".
     3. Checkpoint cinematico: dphi = K dgamma (q=0) reproduce
        (dr/dphi)^2 = P4_JOPV(r)/b^2 exactamente.
     4. Subcaso K=0: reduccion simbolica del cubico a forma de Weierstrass
        4x^3-g2 x-g3, verificacion de que la transformacion es correcta
        sustituyendo de vuelta.
     5. Verificacion numerica (NDSolve) del subcaso K=0.
   ===================================================================== *)

Print["================================================================"];
Print[" FASE 6 -- Verificacion: P5(r), checkpoint JOPV, Weierstrass K=0"];
Print["================================================================"];

(* --------------------------------------------------------------
   0. Metrica de fondo
   -------------------------------------------------------------- *)
Bfun[r_] := 1 - 2 M/r + Q^2/r^2 - \[Gamma] r;

(* --------------------------------------------------------------
   1. Derivacion de P5(r)
   -------------------------------------------------------------- *)
Print["\n--- Derivacion de P5(r) ---"];
rdotSq = E^2 - Bfun[r] (m^2 + K^2/r^2);
P5raw = Expand[r^4 (rdotSq)];  (* (dr/dgamma)^2 = r^4 rdot^2 *)
Print["P5(r) expandido = ", P5raw];

P5target = m^2 \[Gamma] r^5 + (E^2 - m^2) r^4 + (2 m^2 M + K^2 \[Gamma]) r^3 -
    (m^2 Q^2 + K^2) r^2 + 2 M K^2 r - K^2 Q^2;
Print["P5(r) - forma objetivo (debe ser 0): ", Simplify[P5raw - P5target]];

(* --------------------------------------------------------------
   2. Checkpoint m -> 0 : comparacion con P4 de JOPV
   -------------------------------------------------------------- *)
Print["\n--- Checkpoint m->0 (JOPV) ---"];
P5_m0 = P5target /. m -> 0;
Print["P5(r)|_{m=0} = ", P5_m0];

bJOPV = K/E;
P4JOPV[rr_] := rr^4 + \[Gamma] bJOPV^2 rr^3 - bJOPV^2 rr^2 + 2 M bJOPV^2 rr - Q^2 bJOPV^2;
diffCheckpoint = Simplify[P5_m0 - E^2 P4JOPV[r]];
Print["P5(r)|_{m=0} - E^2 * P4_JOPV(r) (debe ser 0): ", diffCheckpoint];

(* --------------------------------------------------------------
   3. Checkpoint cinematico: dphi = K dgamma (q=0)  =>  (dr/dphi)^2=P4/b^2
   -------------------------------------------------------------- *)
Print["\n--- Checkpoint cinematico dphi=K dgamma ---"];
(* (dr/dphi)^2 = (1/K^2)(dr/dgamma)^2 = P5(r)|_{m=0}/K^2 *)
drdphiSq = Simplify[P5_m0/K^2];
targetDrDphi = Simplify[P4JOPV[r]/bJOPV^2];
Print["(dr/dphi)^2 - P4_JOPV(r)/b^2 (debe ser 0): ",
  Simplify[drdphiSq - targetDrDphi]];

(* --------------------------------------------------------------
   4. Subcaso K=0: cubico y reduccion de Weierstrass
   -------------------------------------------------------------- *)
Print["\n--- Subcaso K=0: cubico C3(r) ---"];
C3target = P5target /. K -> 0;
C3fromDirect = Expand[r^2 (E^2 - m^2 Bfun[r])];
Print["r^2(E^2-m^2 B(r)) - P5(r)|_{K=0} (debe ser 0): ",
  Simplify[C3fromDirect - C3target]];

C3poly = m^2 \[Gamma] r^3 + (E^2 - m^2) r^2 + 2 m^2 M r - m^2 Q^2;
Print["C3(r) = ", C3poly];

(* Coeficientes a,b,c,d *)
aC = m^2 \[Gamma]; bC = E^2 - m^2; cC = 2 m^2 M; dC = -m^2 Q^2;
Print["Chequeo coeficientes (debe ser 0): ",
  Simplify[(aC r^3 + bC r^2 + cC r + dC) - C3poly]];

(* Paso 1: depresion, r = xi - b/(3a) *)
xiExpr = r + bC/(3 aC);  (* r = xi - b/(3a)  =>  xi = r + b/(3a) *)
depressed = Simplify[(aC r^3 + bC r^2 + cC r + dC) /. r -> (xiVar - bC/(3 aC))];
depressedExpand = Expand[depressed];
Print["\nCubico deprimido en xi (coeficiente de xi^2 debe ser 0): "];
Print["  ", Collect[depressedExpand, xiVar]];

pPrime = cC - bC^2/(3 aC) // Simplify;
qDoublePrime = dC - bC cC/(3 aC) + 2 bC^3/(27 aC^2) // Simplify;
Print["p' = ", pPrime];
Print["q'' = ", qDoublePrime];

checkDepressed = Simplify[depressedExpand - (aC xiVar^3 + pPrime xiVar + qDoublePrime)];
Print["Cubico deprimido - (a*xi^3+p'*xi+q'') (debe ser 0): ", checkDepressed];

(* Paso 2: normalizacion a 4x^3-g2 x-g3 *)
kNorm = (4/aC)^(1/3);
g2 = -pPrime kNorm // Simplify;
g3 = -qDoublePrime // Simplify;
Print["\nk = (4/a)^(1/3) = ", kNorm];
Print["g2 = -p'*k = ", g2];
Print["g3 = -q'' = ", g3];

(* Verificacion simbolica completa: sustituir r = k*x - b/(3a) y sigma tal
   que s=sigma/k, y comprobar (dr/dsigma)^2=C3(r)  <=>  (dx/ds)^2=4x^3-g2 x-g3 *)
rOfX = kNorm xVar - bC/(3 aC);
lhsWeier = Simplify[(D[rOfX, xVar])^2 (4 xVar^3 - g2 xVar - g3) - C3poly /. r -> rOfX];
(* dr/dsigma = (dr/dx)(dx/ds)(ds/dsigma) = kNorm * xdot * (1/kNorm) = xdot,
   y (dx/ds)^2=4x^3-g2x-g3 por construccion, asi que basta verificar que
   C3(r(x)) == 4x^3-g2x-g3 identicamente en x *)
checkFinal = Simplify[(C3poly /. r -> rOfX) - (4 xVar^3 - g2 xVar - g3)];
Print["\nC3(r(x)) - (4x^3-g2 x-g3) (debe ser 0, verificacion final de Weierstrass): ",
  checkFinal];

(* --------------------------------------------------------------
   5. Verificacion numerica (NDSolve) del subcaso K=0
   -------------------------------------------------------------- *)
Print["\n================================================================"];
Print[" Verificacion numerica -- subcaso K=0"];
Print["================================================================"];

Mnum = 1.0; Qnum = 0.5; gammanum = 0.05; mnum = 1.0; Enum = 1.05;
aNum = mnum^2 gammanum; bNum = Enum^2 - mnum^2; cNum = 2 mnum^2 Mnum; dNum = -mnum^2 Qnum^2;
C3num[rr_] := aNum rr^3 + bNum rr^2 + cNum rr + dNum;
C3numPrime[rr_] := 3 aNum rr^2 + 2 bNum rr + cNum;

rootsC3 = rr /. Solve[C3num[rr] == 0, rr];
Print["Raices numericas de C3(r): ", rootsC3 // N];
r0num = Max[Select[rootsC3 // N, (Element[#, Reals] && # > 0.01) &]];
Print["r0 (punto de retorno) = ", r0num];

sigmaMax = 3.0;
solNum = NDSolve[{rNum''[s] == C3numPrime[rNum[s]]/2, rNum[0] == r0num, rNum'[0] == 0},
   rNum, {s, 0, sigmaMax}, MaxStepFraction -> 0.0005][[1]];

sampleS = Subdivide[0, sigmaMax, 10];
Print["\nr(sigma) integrado numericamente (subcaso K=0):"];
Do[Print["  sigma=", NumberForm[ss, {5, 3}], "   r=", NumberForm[rNum[ss] /. solNum, {8, 6}]],
  {ss, sampleS}];

plt = Plot[Evaluate[rNum[s] /. solNum], {s, 0, sigmaMax},
   PlotStyle -> {Thick, Blue},
   AxesLabel -> {"\[Sigma]", "r(\[Sigma])"},
   PlotLabel -> "Fase 6: r(sigma), subcaso K=0 (backup Mathematica)",
   ImageSize -> 500];
Export["/home/claude/tesina/fase6/verificacion_K0_MMA.png", plt];
Print["\nFigura exportada: verificacion_K0_MMA.png"];

Print["\n================================================================"];
Print[" FIN -- Fase 6 verificada simbolica y numericamente."];
Print["================================================================"];
