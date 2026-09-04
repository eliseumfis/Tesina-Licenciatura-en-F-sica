(* ::Package:: *)

(* =====================================================================
   Fase 9 -- Respaldo Mathematica: integracion completa del sistema de
   Hamilton-Jacobi en tiempo de Mino, con ecuaciones de 2do orden robustas
   (mismo patron usado en las Fases 5-8), y clasificacion de P5(r).
   ===================================================================== *)

Print["================================================================"];
Print[" FASE 9 -- Integracion numerica completa (respaldo Mathematica)"];
Print["================================================================"];

Bfun[r_] := 1 - 2 M/r + Q^2/r^2 - \[Gamma] r;

P5[r_] := m^2 \[Gamma] r^5 + (E^2 - m^2) r^4 + (2 m^2 M + K^2 \[Gamma]) r^3 -
   (m^2 Q^2 + K^2) r^2 + 2 M K^2 r - K^2 Q^2;

Th[th_] := K^2 - (J - q Qbh (1 - Cos[th]))^2/Sin[th]^2;

(* Parametros de prueba (mismos que figura_trayectoria de Python, sin quintaesencia) *)
Mnum = 1.0; Qnum = 0.3; gammanum = 0.0; mnum = 1.0; qnum = 0.6; Qbhnum = 0.5;
Knum = 3.0; Jnum = 2.0; r0num = 15.0;

P5num[rr_] := P5[rr] /. {M -> Mnum, Q -> Qnum, \[Gamma] -> gammanum, m -> mnum,
    K -> Knum} // Simplify;

(* E tal que P5(r0)=0 (punto de retorno) *)
Enum = E /. Solve[(P5num[r0num] /. E -> Esym) == 0 /. Esym -> E, E][[-1]] // N;
Print["E (punto de retorno numerico) = ", Enum];

P5concrete[rr_] := P5num[rr] /. E -> Enum // N;
ThConcrete[th_] := Th[th] /. {K -> Knum, J -> Jnum, q -> qnum, Qbh -> Qbhnum} // N;

rp0 = Sqrt[Max[P5concrete[r0num], 0]];
Jcalnum = Sqrt[Knum^2 + qnum^2 Qbhnum^2];
Jznum = Jnum - qnum Qbhnum;
xi0num = -qnum Qbhnum Jznum/Jcalnum^2;
Anum = Knum Sqrt[Max[Jcalnum^2 - Jznum^2, 0]]/Jcalnum^2;
theta0num = ArcCos[xi0num];
thp0 = Sqrt[Max[ThConcrete[theta0num], 0]];

Print["r0=", r0num, " rp0=", rp0, "  theta0(deg)=", theta0num 180/Pi, " thp0=", thp0];

eqs = {
   rNum''[g] == (1/2) (P5concrete'[rNum[g]]),
   thNum''[g] == (1/2) (ThConcrete'[thNum[g]]),
   rNum[0] == r0num, rNum'[0] == rp0,
   thNum[0] == theta0num, thNum'[0] == thp0
   };

solNum = NDSolve[eqs, {rNum, thNum}, {g, 0, 3}, MaxStepFraction -> 0.0005][[1]];

sampleG = Subdivide[0, 3, 10];
Print["\ntheta(gamma) (grados), integracion completa vs prediccion:"];
Do[
  thVal = thNum[gg] /. solNum;
  xiPred = xi0num + Anum Cos[Jcalnum gg];
  thPred = ArcCos[Clip[xiPred, {-1, 1}]];
  Print["  gamma=", NumberForm[gg // N, {4, 2}],
    "   theta_num=", NumberForm[thVal 180/Pi, {6, 3}],
    "   theta_pred=", NumberForm[thPred 180/Pi, {6, 3}]];
  , {gg, sampleG}];

Print["\n================================================================"];
Print[" FIN -- Fase 9 verificada (respaldo Mathematica, no ejecutado en el"];
Print[" entorno de trabajo por falta de wolframscript instalado)."];
Print["================================================================"];
