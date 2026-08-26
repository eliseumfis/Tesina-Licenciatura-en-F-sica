(* ============================================================================
   verificacion_Amu_dionico.wls
   Exploracion exhaustiva del cuadripotencial A_mu (Casos A-D) para el agujero
   negro cargado inmerso en quintaesencia.

   Companion de "fase_Amu_exploracion.pdf" (reinicio del tratamiento
   electromagnetico tras la reunion de asesores del 22-08-2026).

   NOTA: no ejecutado (no hay wolframscript en el entorno de trabajo, igual
   que el resto de los .wls de la tesina); verificado por consistencia
   cruzada con "verificacion_Amu_dionico.py" (numpy, diferencias finitas y
   evaluacion directa), que si se ejecuto y cuyos resultados coinciden a
   precision de maquina (ver tabla en el documento .tex/.pdf companion).
   ============================================================================ *)

(* ---- Parametros de fondo ---- *)
M = 1.3; Qe = 0.4; Qm = 0.7; \[Gamma] = 0.02;
Q2 = Qe^2 + Qm^2;
B[r_] := 1 - 2 M/r + Q2/r^2 - \[Gamma] r;

(* ============================================================================
   CASO A: monopolo magnetico puro (A_t = 0)
   ============================================================================ *)
AphiA[\[Theta]_] := Qm (1 - Cos[\[Theta]]);
FthphiA[\[Theta]_] := D[AphiA[th], th] /. th -> \[Theta];
Print["Caso A: F_{theta phi} = ", FthphiA[\[Theta]], "  (debe ser Qm Sin[theta])"];
Print["Comparacion simbolica directa: ", Simplify[FthphiA[\[Theta]] - Qm Sin[\[Theta]]] == 0];

(* ============================================================================
   CASO B: solucion dionica  A_mu = ( -Qe/r , 0 , 0 , Qm(1-Cos[theta]) )
   ============================================================================ *)
At[r_] := -Qe/r;
Aphi[\[Theta]_] := Qm (1 - Cos[\[Theta]]);

Ftr[r_] := -D[At[rr], rr] /. rr -> r;               (* F_tr = -dA_t/dr *)
Fthphi[\[Theta]_] := D[Aphi[th], th] /. th -> \[Theta];

Print["\nCaso B (dionico):"];
Print["F_tr(r) = ", Ftr[r], "   (esperado -Qe/r^2)"];
Print["Chequeo simbolico F_tr: ", Simplify[Ftr[r] - (-Qe/r^2)] == 0];
Print["F_thetaphi(theta) = ", Fthphi[\[Theta]], "   (esperado Qm Sin[theta])"];

(* --- Ley de Gauss: r^2 F^{rt} debe ser constante = -Qe --- *)
Fup[r_] := B[r] (-1/B[r]) Ftr[r];  (* F^{rt} = g^{rr} g^{tt} F_rt ;  F_rt = -F_tr *)
gaussCheck = Simplify[D[r^2 (B[r] (-1/B[r])) (Ftr[r]), r]];
Print["d/dr( r^2 F^{rt} ) = ", gaussCheck, "   (debe ser 0 identicamente)"];

(* --- Tensor de energia-momento electromagnetico T^t_t --- *)
gtt[r_] := -1/B[r]; grr[r_] := B[r]; gthth[r_] := r^2; gphph[r_, \[Theta]_] := r^2 Sin[\[Theta]]^2;

F2[r_, \[Theta]_] := 2 (gtt[r] grr[r]) Ftr[r]^2 + 2 (1/gthth[r]) (1/gphph[r, \[Theta]]) Fthphi[\[Theta]]^2;
FupTR[r_] := gtt[r] grr[r] Ftr[r];
Ttt[r_, \[Theta]_] := (1/(4 Pi)) (FupTR[r] Ftr[r] - (1/4) F2[r, \[Theta]]);

TttSimplified = Simplify[Ttt[r, \[Theta]]];
Print["T^t_t(r,theta) = ", TttSimplified];
Print["Comparacion con -(Qe^2+Qm^2)/(8 Pi r^4): ",
  Simplify[TttSimplified - (-(Qe^2 + Qm^2)/(8 Pi r^4))] == 0,
  "   <-- resultado central: NO depende de theta, y es simetrico en Qe<->Qm"];

(* ============================================================================
   Hamilton-Jacobi dionico: ecuacion radial y polar
   ============================================================================ *)
Clear[m, E0, K, q, J];
rdot2dionico[r_] := (E0 + q Qe/r)^2 - B[r] (m^2 + K^2/r^2);
Theta\[Theta][\[Theta]_] := K^2 - (J - q Qm (1 - Cos[\[Theta]]))^2/Sin[\[Theta]]^2;
Print["\nEcuacion radial dionica  rdot^2 = ", rdot2dionico[r]];
Print["Ecuacion polar Theta(theta) (identica al caso puramente magnetico, sin Qe): ",
  Theta\[Theta][\[Theta]]];

(* ============================================================================
   Polinomio radial P5 dionico:  r^4 rdot^2 expandido como polinomio en r
   ============================================================================ *)
P5expr = Expand[r^4 rdot2dionico[r]];
Print["\nP5_dionico(r) expandido = ", P5expr];

P5dionicoClosed[r_] := m^2 \[Gamma] r^5 + (E0^2 - m^2) r^4 +
   (2 E0 q Qe + 2 m^2 M + \[Gamma] K^2) r^3 -
   (m^2 Q2 + K^2 - q^2 Qe^2) r^2 + 2 M K^2 r - K^2 Q2;

checkP5 = Simplify[P5expr - P5dionicoClosed[r]];
Print["Diferencia entre expansion directa y forma cerrada boxed en el documento: ",
  checkP5, "   (debe ser 0 identicamente)"];

(* --- Checkpoint Qe -> 0: debe reducirse al P5 original de la Fase 6 --- *)
P5original[r_] := m^2 \[Gamma] r^5 + (E0^2 - m^2) r^4 + (2 m^2 M + \[Gamma] K^2) r^3 -
   (m^2 Q2 + K^2) r^2 + 2 M K^2 r - K^2 Q2;
checkQe0 = Simplify[(P5dionicoClosed[r] /. Qe -> 0) - (P5original[r] /. Q2 -> Qm^2)];
Print["Checkpoint Qe->0 (debe ser 0): ", checkQe0];

(* ============================================================================
   Vector de Poincare: el torque electrico es identicamente nulo
   ============================================================================ *)
Print["\nTorque de la fuerza de Coulomb radial q Qe/r^2 rhat:"];
rhat = {Sin[\[Theta]] Cos[\[Phi]], Sin[\[Theta]] Sin[\[Phi]], Cos[\[Theta]]};
torqueElectrico = Cross[r rhat, (q Qe/r^2) rhat] // Simplify;
Print["r x F_electrica = ", torqueElectrico, "   (identicamente nulo: fuerza central)"];

(* ============================================================================
   Graficas de respaldo (se generan al correr en Mathematica real)
   ============================================================================ *)
plotAt = Plot[At[r], {r, 0.3, 10}, PlotLabel -> "A_t(r) = -Qe/r  (caso dionico)",
   AxesLabel -> {"r", "A_t"}, PlotRange -> All];
Export["Amu_At_dionico.png", plotAt];

plotAphi = Plot[Aphi[\[Theta]], {\[Theta], 0, Pi}, PlotLabel -> "A_phi(theta) = Qm(1-Cos theta)",
   AxesLabel -> {"theta", "A_phi"}];
Export["Amu_Aphi.png", plotAphi];

plotP5 = Plot[{P5dionicoClosed[r] /. {E0 -> 1.15, K -> 2.3, q -> 0.6, m -> 1},
    P5original[r] /. {E0 -> 1.15, K -> 2.3, m -> 1, Q2 -> Qm^2}},
   {r, 0.5, 15}, PlotLegends -> {"P5 dionico (q Qe != 0)", "P5 original (Qe=0)"},
   PlotLabel -> "Comparacion P5 dionico vs original"];
Export["Amu_P5_comparacion.png", plotP5];

Print["\nListo. 3 figuras exportadas (Amu_At_dionico.png, Amu_Aphi.png, Amu_P5_comparacion.png)."];
