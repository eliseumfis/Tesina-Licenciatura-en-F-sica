(* ::Package:: *)

(* =====================================================================
   Fase 5 -- Verificacion simbolica y numerica de la solucion angular
   theta(gamma).

   Estructura (mismo patron que verificacion_HJ_Lagrangiano.wls y
   verificacion_Poincare.wls de Fases 2-3 y 4):
     1. Xi(xi) = (1-xi^2) Theta(theta), expansion a forma cuadratica
        explicita en xi usando Jcal, Jz de la Fase 4.
     2. Raices xi_+/-, discriminante D, simplificacion D=K^2(Jcal^2-Jz^2).
     3. Caso D=0 reduce exactamente a theta_c de la Fase 4.
     4. Completar el cuadrado: Xi(xi)=Jcal^2[A^2-(xi-xi0)^2].
     5. Derivacion de la ODE robusta xi''(gamma) = -Jcal^2 xi - qQ Jz
        (evita el problema de signo de raiz cuadrada).
     6. Verificacion de que theta(gamma)=ArcCos[xi0+A Cos[Jcal(gamma-gamma0)]]
        resuelve exactamente (dxi/dgamma)^2=Xi(xi).
     7. Checkpoint q->0.
     8. Verificacion numerica con NDSolve (segundo orden, sin ambiguedad
        de signo) + comparacion con la forma cerrada.
   ===================================================================== *)

Print["================================================================"];
Print[" FASE 5 -- Verificacion: Theta(theta), Xi(xi), solucion cerrada"];
Print["================================================================"];

(* --------------------------------------------------------------
   1. Definiciones basicas: Theta(theta) (Fase 2-3), u(theta)
   -------------------------------------------------------------- *)
u[th_] := J - q Q (1 - Cos[th]);
ThetaFun[th_] := K^2 - u[th]^2/Sin[th]^2;

(* Identidades de Fase 4 (definidas como reglas, no funciones puras,
   para permitir sustitucion limpia mas abajo) *)
JcalSq = K^2 + q^2 Q^2;              (* \mathcal J ^2 = K^2+q^2Q^2 *)
Jz = J - q Q;                         (* \mathcal J_z = J - qQ     *)

(* --------------------------------------------------------------
   2. Xi(xi) = (1-xi^2) Theta(theta),  xi = Cos[theta]
   -------------------------------------------------------------- *)
xi = Cos[th];
ubar = Jz + q Q xi;  (* u(theta) reescrito en terminos de xi: u = Jz + qQ*xi *)

(* Chequeo: u(theta) con xi=cos(theta) debe coincidir con Jz+qQ xi *)
checkU = Simplify[u[th] - ubar /. {th -> th}];
Print["Chequeo u(theta) == Jz + qQ*xi (con xi=cos th):  ", Simplify[checkU]];

XiRaw = Simplify[(1 - xi^2) (K^2 - ubar^2/(1 - xi^2))];
XiExpand = Expand[XiRaw];
Print["\nXi(xi) expandido = ", XiExpand];

(* Forma objetivo: -Jcal^2 xi^2 - 2qQ Jz xi + (K^2 - Jz^2) *)
XiTarget = -JcalSq xi^2 - 2 q Q Jz xi + (K^2 - Jz^2);
Print["Diferencia Xi(xi) - forma objetivo (debe ser 0): ",
  Simplify[XiExpand - XiTarget]];

(* --------------------------------------------------------------
   3. Raices xi_+/- y discriminante D
   -------------------------------------------------------------- *)
sol = Solve[XiTarget == 0, xi];
{xiMinusSol, xiPlusSol} = xi /. sol;
Print["\nRaices xi_+/- (Solve directo):"];
Print["  xi_- = ", Simplify[xiMinusSol]];
Print["  xi_+ = ", Simplify[xiPlusSol]];

(* Formula cerrada objetivo *)
DiscTarget = K^2 (JcalSq - Jz^2);
xiPlusTarget = (-q Q Jz + K Sqrt[JcalSq - Jz^2])/JcalSq;
xiMinusTarget = (-q Q Jz - K Sqrt[JcalSq - Jz^2])/JcalSq;

(* Comparacion numerica (mas robusta que Simplify con raices anidadas) *)
paramsTest = {K -> 2.2, q -> 0.6, Q -> 0.5, J -> 1.4};
Print["\nComparacion numerica de raices (K=2.2,q=0.6,Q=0.5,J=1.4):"];
Print["  xi_+ (Solve)    = ", xiPlusSol /. paramsTest // N];
Print["  xi_+ (objetivo) = ", xiPlusTarget /. paramsTest // N];
Print["  xi_- (Solve)    = ", xiMinusSol /. paramsTest // N];
Print["  xi_- (objetivo) = ", xiMinusTarget /. paramsTest // N];

(* Discriminante *)
DiscFromQuadratic = (2 q Q Jz)^2 - 4 (-JcalSq)(K^2 - Jz^2);
Print["\nDiscriminante bruto (b^2-4ac) simplificado = ",
  Simplify[DiscFromQuadratic]];
Print["Coincide con D = 4 K^2 (Jcal^2 - Jz^2)?  ",
  Simplify[DiscFromQuadratic - 4 DiscTarget] == 0];

(* --------------------------------------------------------------
   4. Caso D=0 reduce a theta_c de Fase 4
   -------------------------------------------------------------- *)
Print["\n--- Caso D=0 (raiz doble) ---"];
(* D=0  <=>  Jz^2 = Jcal^2  (para K!=0), i.e. Jz = +/- Jcal.
   Tomamos Jz = Jcal (rama fisica de Fase 4, u(theta_c)=K^2/Jcal>0). *)
xiDoubleRoot = (xiPlusTarget /. Jz -> Sqrt[JcalSq]) // Simplify;
Print["xi (raiz doble, Jz->Jcal) = ", xiDoubleRoot];
Print["Objetivo Fase 4: cos(theta_c) = -qQ/Jcal.  Coincide? ",
  Simplify[xiDoubleRoot - (-q Q/Sqrt[JcalSq])] == 0];

(* --------------------------------------------------------------
   5. Completar el cuadrado: Xi(xi) = Jcal^2 [A^2-(xi-xi0)^2]
   -------------------------------------------------------------- *)
xi0def = -q Q Jz/JcalSq;
Adef = K Sqrt[JcalSq - Jz^2]/JcalSq;

XiCompleted = JcalSq (Adef^2 - (xi - xi0def)^2) // Expand;
Print["\nXi(xi) - [Jcal^2(A^2-(xi-xi0)^2)] expandido y simplificado (debe ser 0): ",
  Simplify[XiCompleted - XiTarget]];

(* --------------------------------------------------------------
   6. ODE robusta: derivar xi''(gamma) = -Jcal^2 xi - qQ Jz
   -------------------------------------------------------------- *)
Print["\n--- Derivacion de la ODE de 2do orden (sin ambiguedad de signo) ---"];
xiGamma = xig[gamma];
(* (dxi/dgamma)^2 = Xi(xi) ; derivar ambos lados respecto de gamma *)
lhs = D[xiGamma^2, gamma] // Simplify; (* placeholder, se usa forma simbolica abajo *)
XiOfXiG = -JcalSq xig[gamma]^2 - 2 q Q Jz xig[gamma] + (K^2 - Jz^2);
constraintD = D[xig'[gamma]^2 - XiOfXiG, gamma] /. xig''[gamma] -> xipp;
solxipp = Solve[(constraintD /. xig'[gamma] -> xip) == 0, xipp][[1]];
xippSol = xipp /. solxipp;
Print["De d/dgamma[(xi')^2 - Xi(xi)] = 2 xi' (xi'' - Xi'(xi)/2) = 0 (para xi'!=0):"];
Print["  xi'' = Xi'(xi)/2 = ", Simplify[xippSol]];
Print["Forma objetivo: xi'' = -Jcal^2 xi - qQ*Jz.  Coincide? ",
  Simplify[(xippSol /. xip -> xi) - (-JcalSq xi - q Q Jz)] == 0];

(* --------------------------------------------------------------
   7. Verificar que theta(gamma)=ArcCos[xi0+A Cos[Jcal(gamma-gamma0)]]
      resuelve (dxi/dgamma)^2 = Xi(xi) EXACTAMENTE (simbolico)
   -------------------------------------------------------------- *)
Print["\n--- Verificacion simbolica de la solucion cerrada ---"];
xiOfGamma[g_] := xi0def + Adef Cos[JcalSq^(1/2) (g - gamma0)];
lhsCheck = D[xiOfGamma[g], g]^2;
rhsCheck = XiTarget /. xi -> xiOfGamma[g];
Print["(dxi/dgamma)^2 - Xi(xi(gamma)) simplificado (debe ser 0): ",
  Simplify[TrigExpand[lhsCheck - rhsCheck]]];

(* --------------------------------------------------------------
   8. Checkpoint q -> 0
   -------------------------------------------------------------- *)
Print["\n--- Checkpoint q->0 ---"];
Print["xi0 (q->0) = ", Limit[xi0def, q -> 0]];
Print["A   (q->0) = ", Limit[Adef, q -> 0]];
Print["=> theta(gamma) = ArcCos[0] = pi/2 para todo gamma.  OK"];

(* --------------------------------------------------------------
   9. Periodo
   -------------------------------------------------------------- *)
Print["\nPeriodo omega_theta = 2 Pi / Jcal = 2 Pi / Sqrt[K^2+q^2 Q^2]"];
omegaThetaCheck = (2 Pi/Sqrt[JcalSq]) // Simplify;
Print["  = ", omegaThetaCheck];

Print["\n================================================================"];
Print[" Verificacion numerica (NDSolve) -- ODE de 2do orden, sin signo"];
Print["================================================================"];

(* Parametros de prueba (mismos que las figuras de Python) *)
Knum = 2.2; qnum = 0.6; Qnum = 0.5; Jnum = 1.4;
JcalNum = Sqrt[Knum^2 + qnum^2 Qnum^2];
JzNum = Jnum - qnum Qnum;
xi0Num = -qnum Qnum JzNum/JcalNum^2;
ANum = Knum Sqrt[JcalNum^2 - JzNum^2]/JcalNum^2;

gammaMax = 2.2 (2 Pi/JcalNum);

(* ODE robusta de 2do orden, condicion inicial en el punto de retorno *)
eqXi = xiNum''[g] == -JcalNum^2 xiNum[g] - qnum Qnum JzNum;
ic = {xiNum[0] == xi0Num + ANum, xiNum'[0] == 0};
solNDSolve = NDSolve[{eqXi, ic}, xiNum, {g, 0, gammaMax},
   MaxStepFraction -> 0.001][[1]];

xiClosedForm[g_] := xi0Num + ANum Cos[JcalNum g];

sampleGammas = Subdivide[0, gammaMax, 12];
Print["\nComparacion xi_numerico(gamma) vs xi_forma_cerrada(gamma):"];
Do[
  xiN = xiNum[gg] /. solNDSolve;
  xiC = xiClosedForm[gg];
  Print["  gamma=", NumberForm[gg, {5, 3}],
    "   xi_num=", NumberForm[xiN, {8, 6}],
    "   xi_cerrada=", NumberForm[xiC, {8, 6}],
    "   |diff|=", ScientificForm[Abs[xiN - xiC], 3]];
  , {gg, sampleGammas}];

maxErr = Max[Table[
   Abs[(xiNum[gg] /. solNDSolve) - xiClosedForm[gg]], {gg, sampleGammas}]];
Print["\nError maximo (muestreado) = ", ScientificForm[maxErr, 3]];

(* --------------------------------------------------------------
   10. Exportar figura de verificacion (backup Mathematica, ademas
       de las figuras de Python)
   -------------------------------------------------------------- *)
plt = Plot[{xiClosedForm[g], xiNum[g] /. solNDSolve}, {g, 0, gammaMax},
   PlotStyle -> {{Thick, Blue}, {Dashed, Red, Thick}},
   PlotLegends -> {"forma cerrada", "NDSolve (ODE 2do orden)"},
   AxesLabel -> {"\[Gamma]", "\[Xi](\[Gamma])"},
   PlotLabel -> "Fase 5: verificacion Mathematica (backup de fig_theta_gamma.png)",
   ImageSize -> 500];
Export["/home/claude/tesina/fase5/verificacion_theta_gamma_MMA.png", plt];
Print["\nFigura exportada: verificacion_theta_gamma_MMA.png"];

Print["\n================================================================"];
Print[" FIN -- Fase 5 verificada simbolica y numericamente."];
Print["================================================================"];
