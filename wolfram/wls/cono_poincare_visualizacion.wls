(* ::Package:: *)

(* ============================================================
   cono_poincare_visualizacion.wls

   Visualizacion 3D del cono invariante de Poincare para el caso
   general de una particula cargada (m=1,q!=0) en el agujero negro
   magneticamente cargado con quintaesencia de esta tesina.

   Referencias a ecuaciones del documento (numeracion del PDF actual):
     B(r)                         -> eq. (2.31)
     Veff(r) = B(r)(m^2+K^2/r^2)  -> eq. (3.17)/(3.36)
     Theta(theta) = K^2-u(theta)^2/sin^2(theta), u(theta)=J-qQ(1-cos theta)
                                   -> eq. (3.21)/(5.1)
     Ecuacion angular de Euler-Lagrange
       d/dtau(r^2 thetadot) = r^2 sin th cos th phidot^2 + qQ sin th phidot
                                   -> eq. (3.30), usada tal cual (sin dividir
                                      por thetadot => robusta en los puntos
                                      de retorno, mismo patron que usa
                                      verificacion_Poincare.wls)
     Vector de Poincare  J = L - qQ rhat, |J| = sqrt(K^2+q^2Q^2)
                                   -> eq. (4.12), (4.14)
     cos(theta_c) = -qQ/|J|, theta_c = arctan(-K/(qQ))
                                   -> eq. (4.19), (4.20)
     Raices xi+/-  -> theta1,theta2 (banda de oscilacion medida desde el
       eje z del agujero negro)    -> eq. (5.6), (5.7)

   Idea central (Teorema del cono, seccion 4.3): como L.rhat=0 siempre
   (identidad geometrica pura), y J=L-qQrhat es un vector CONSTANTE,
   se tiene J.rhat = -qQ = cte, es decir el angulo entre rhat(tau) y la
   direccion fija J nunca cambia. La particula esta confinada EXACTAMENTE
   a la superficie de un cono de semiapertura theta_c alrededor de J, tal
   como el cono de Poincare (1896) del dyon en espacio plano (ver figura
   de "Magnetic monopoles and dyons revisited").

   Este script:
     (1) fija los parametros numericos y calcula horizontes, barrera de
         potencial, theta_c, theta1, theta2 con las formulas cerradas de
         arriba,
     (2) integra la orbita completa r(tau), theta(tau), phi(tau),
     (3) verifica NUMERICAMENTE que J(tau) es constante y que el angulo
         entre rhat(tau) y J es exactamente theta_c en todo instante,
     (4) rota la orbita al marco alineado con J y grafica el cono exacto
         (analogo directo de la figura enviada por el usuario),
     (5) grafica la MISMA orbita en el marco del eje z del agujero negro,
         donde theta oscila entre theta1 y theta2 (Capitulo 5), para dejar
         explicita la relacion entre ambas descripciones.

   No requiere wolframscript para ser escrito/entregado, pero SI para
   ejecutarse: abrir este archivo en Mathematica (se autoconvierte a
   notebook) o correr `wolframscript -file cono_poincare_visualizacion.wls`.
   ============================================================ *)

ClearAll["Global`*"];

(* ---------- 1. Parametros numericos ----------
   Mismo set de referencia usado en OFK_OSK_particulas_cargadas_gamma.png
   y en Fotones_MQgamma.nb: M=1, Q=0.8, gamma=0.05. Aqui q=-1 (signo
   elegido solo para que theta_c salga agudo y la figura sea mas clara;
   cualquier signo/magnitud de q es igualmente valido fisicamente). *)

MM = 1.0;
QQ = 0.8;
\[Gamma]q = 0.05;
mm = 1.0;
qq = -1.0;
KK = 1.0;
Jc = -0.4;  (* constante J de Hamilton-Jacobi, ec. (3.10); no confundir
               con el vector de Poincare J *)

B[rr_] := 1 - 2 MM/rr + QQ^2/rr^2 - \[Gamma]q rr;
BPrime[rr_] := 2 MM/rr^2 - 2 QQ^2/rr^3 - \[Gamma]q;
Veff[rr_] := B[rr] (mm^2 + KK^2/rr^2);
VeffPrime[rr_] := BPrime[rr] (mm^2 + KK^2/rr^2) - 2 B[rr] KK^2/rr^3;

u[\[Theta]v_] := Jc - qq QQ (1 - Cos[\[Theta]v]);
\[CapitalTheta]fun[\[Theta]v_] := KK^2 - u[\[Theta]v]^2/Sin[\[Theta]v]^2;

(* ---------- 2. Horizontes (raices de r^2 f(r)=0, eq. 2.37) ---------- *)
horizons = Sort[rh /. NSolve[-\[Gamma]q rh^3 + rh^2 - 2 MM rh + QQ^2 == 0, rh, Reals]];
{rMinus, rPlus, rPlusPlus} = horizons;
Print["Horizontes: r_- = ", rMinus, ",  r_+ = ", rPlus, ",  r_++ = ", rPlusPlus];

(* ---------- 3. Barrera de potencial (para elegir una E fisica) ---------- *)
fm = FindMaximum[Veff[rc], {rc, (rPlus + rPlusPlus)/2}];
VBarrier = fm[[1]];
rBarrier = rc /. fm[[2]];
EBarrier = Sqrt[VBarrier];
Print["r_barrier = ", rBarrier, ",  V_barrier = ", VBarrier, ",  E_barrier = ", EBarrier];

En = 0.9995 EBarrier;  (* cercano a la barrera => la particula da varias
                           vueltas en phi,theta antes de reflejarse
                           (mismo fenomeno documentado en las figuras
                           OFK/OSK de esta tesina) *)

(* ---------- 4. Cono invariante theta_c (eq. 4.14, 4.19, 4.20) ---------- *)
Jz = Jc - qq QQ;                          (* eq. (4.16) *)
Jcal = Sqrt[KK^2 + qq^2 QQ^2];             (* eq. (4.14) *)
cos\[Theta]c = -qq QQ/Jcal;                 (* eq. (4.19) *)
\[Theta]c = ArcCos[cos\[Theta]c];
Print["\[ScriptCapitalJ] = ", Jcal, ",  \[ScriptCapitalJ]_z = ", Jz,
  ",  \[Theta]_c = ", \[Theta]c 180/Pi, "\[Degree]"];
Print["  Checkpoint -- \[CapitalTheta]fun(\[Theta]_c) debe ser ~0: ", \[CapitalTheta]fun[\[Theta]c]];

(* ---------- 5. Banda theta1,theta2 medida desde el eje z (eq. 5.6-5.7) ---------- *)
disc = Jcal^2 - Jz^2;
If[disc < 0, Print["ADVERTENCIA: |J_z|>\[ScriptCapitalJ], no hay banda real; elegir otro Jc."]];
\[Xi]Plus = (-qq QQ Jz + KK Sqrt[disc])/Jcal^2;
\[Xi]Minus = (-qq QQ Jz - KK Sqrt[disc])/Jcal^2;
\[Theta]1 = ArcCos[\[Xi]Plus];   (* menor *)
\[Theta]2 = ArcCos[\[Xi]Minus];  (* mayor *)
Print["\[Theta]1 = ", \[Theta]1 180/Pi, "\[Degree],  \[Theta]2 = ", \[Theta]2 180/Pi,
  "\[Degree]  (\[Theta]_c debe quedar entre ambos: ", \[Theta]1 180/Pi < \[Theta]c 180/Pi < \[Theta]2 180/Pi, ")"];

(* checkpoint independiente: raices de Theta(theta)=0 via FindRoot directo *)
rootA = xx /. FindRoot[\[CapitalTheta]fun[xx] == 0, {xx, \[Theta]1 - 0.02}];
rootB = xx /. FindRoot[\[CapitalTheta]fun[xx] == 0, {xx, \[Theta]2 + 0.02}];
Print["  Checkpoint -- raices via FindRoot directo: ", {rootA, rootB} 180/Pi,
  "\[Degree] (deben coincidir con \[Theta]1,\[Theta]2 de arriba)"];

(* ---------- 6. Puntos de retorno radiales para la energia elegida ---------- *)
rA = rd /. FindRoot[Veff[rd] == En^2, {rd, (rPlus + rBarrier)/2}];
rB = rd /. FindRoot[Veff[rd] == En^2, {rd, (rBarrier + rPlusPlus)/2}];
Print["Puntos de retorno radiales para E=", En, ":  r_a = ", rA, ",  r_b = ", rB];

(* ---------- 7. Integracion de la orbita completa (tiempo propio tau) ----------
   r'' = -Veff'(r)/2                          (de rdot^2=E^2-Veff(r))
   theta'' = sin th cos th phidot^2 + qQ sin th phidot/r^2 - 2 rdot thetadot/r
                                               (eq. 3.30, forma robusta,
                                                sin division por thetadot)
   phi' = u(theta)/(r^2 sin^2(theta))         (eq. 3.25/3.29)
   Se parte del punto de retorno angular theta1 (thetadot(0)=0, condicion
   inicial perfectamente valida ya que la ecuacion de theta'' no requiere
   dividir por thetadot) y cerca del punto de retorno radial externo r_b. *)

r0 = rB + 0.15;
vr0 = -Sqrt[Max[En^2 - Veff[r0], 0]];
\[Theta]0 = \[Theta]1;
\[Phi]0 = 0.0;

phidotOrbit[rv_, thv_] := u[thv]/(rv^2 Sin[thv]^2);

eqsOrbit = {
   r''[\[Tau]] == -(1/2) VeffPrime[r[\[Tau]]],
   \[Theta]''[\[Tau]] == Sin[\[Theta][\[Tau]]] Cos[\[Theta][\[Tau]]] phidotOrbit[r[\[Tau]], \[Theta][\[Tau]]]^2 +
      qq QQ Sin[\[Theta][\[Tau]]] phidotOrbit[r[\[Tau]], \[Theta][\[Tau]]]/r[\[Tau]]^2 -
      2 r'[\[Tau]] \[Theta]'[\[Tau]]/r[\[Tau]],
   \[Phi]'[\[Tau]] == phidotOrbit[r[\[Tau]], \[Theta][\[Tau]]],
   r[0] == r0, r'[0] == vr0, \[Theta][0] == \[Theta]0, \[Theta]'[0] == 0, \[Phi][0] == \[Phi]0,
   WhenEvent[r[\[Tau]] > 0.9 rPlusPlus, "StopIntegration"]
   };

solOrbit = NDSolve[eqsOrbit, {r, \[Theta], \[Phi]}, {\[Tau], 0, 30},
   MaxSteps -> 1000000, PrecisionGoal -> 12, AccuracyGoal -> 12];

rFun = r /. First[solOrbit];
\[Theta]Fun = \[Theta] /. First[solOrbit];
\[Phi]Fun = \[Phi] /. First[solOrbit];
\[Theta]DotFun = \[Theta]' /. First[solOrbit];
\[Tau]End = Last[rFun["Domain"][[1]]];
Print["\[Tau]_end alcanzado por el integrador = ", \[Tau]End];

\[Tau]s = Subdivide[0, \[Tau]End, 4000];
rVals = rFun /@ \[Tau]s;
\[Theta]Vals = \[Theta]Fun /@ \[Tau]s;
\[Phi]Vals = \[Phi]Fun /@ \[Tau]s;
Print["Rango de r a lo largo de la orbita: ", MinMax[rVals]];
Print["Rango de \[Theta] a lo largo de la orbita (grados): ", MinMax[\[Theta]Vals] 180/Pi,
  "  (debe quedar dentro de [\[Theta]1,\[Theta]2] = [", \[Theta]1 180/Pi, ",", \[Theta]2 180/Pi, "])"];

xVals = rVals Sin[\[Theta]Vals] Cos[\[Phi]Vals];
yVals = rVals Sin[\[Theta]Vals] Sin[\[Phi]Vals];
zVals = rVals Cos[\[Theta]Vals];
pts = Transpose[{xVals, yVals, zVals}];

(* ---------- 8. Checkpoint numerico: J(tau) constante y angulo = theta_c ---------- *)
rhatV[thv_, phv_] := {Sin[thv] Cos[phv], Sin[thv] Sin[phv], Cos[thv]};
th\[HHat]V[thv_, phv_] := {Cos[thv] Cos[phv], Cos[thv] Sin[phv], -Sin[thv]};
ph\[HHat]V[thv_, phv_] := {-Sin[phv], Cos[phv], 0};

JvecAt[\[Tau]0_] := Module[{rv, thv, phv, thd, phd, Lv},
    rv = rFun[\[Tau]0]; thv = \[Theta]Fun[\[Tau]0]; phv = \[Phi]Fun[\[Tau]0];
    thd = \[Theta]DotFun[\[Tau]0]; phd = phidotOrbit[rv, thv];
    Lv = mm (rv^2 thd ph\[HHat]V[thv, phv] - rv^2 Sin[thv] phd th\[HHat]V[thv, phv]);
    Lv - mm qq QQ rhatV[thv, phv]
    ];

sample\[Tau]s = Subdivide[0, \[Tau]End, 8];
Jsamples = JvecAt /@ sample\[Tau]s;
Print["Checkpoint -- \[ScriptCapitalJ]\[Vector](\[Tau]) en 9 instantes (debe ser \[TildeTilde] constante):"];
Print[Jsamples];
Print["  |\[ScriptCapitalJ]\[Vector]| en cada instante: ", Norm /@ Jsamples,
  "  (valor teorico \[ScriptCapitalJ] = ", Jcal, ")"];

J\[Hat] = Normalize[Jsamples[[1]]];
Print["Direccion del eje del cono, \[ScriptCapitalJ]\[Hat] = ", J\[Hat]];

cosAngleOrbit = Table[(pts[[i]] . J\[Hat])/Norm[pts[[i]]], {i, Length[pts]}];
maxDevAngle = Max[Abs[cosAngleOrbit - cos\[Theta]c]];
Print["  CHEQUEO CENTRAL -- max|cos(angulo entre rhat y \[ScriptCapitalJ]\[Hat]) - cos(\[Theta]_c)| a lo largo de TODA la orbita = ",
  maxDevAngle, "  (debe ser \[TildeTilde] 0: confirma que la orbita esta EXACTAMENTE sobre el cono)"];

(* ---------- 9. Figura 1: cono exacto en el marco alineado con J ---------- *)
rot = RotationTransform[{J\[Hat], {0, 0, 1}}];
ptsRot = rot /@ pts;
Rmax = Max[rVals] 1.05;

coneSurface = ParametricPlot3D[
   {\[Rho] Sin[\[Theta]c] Cos[\[Phi]p], \[Rho] Sin[\[Theta]c] Sin[\[Phi]p], \[Rho] Cos[\[Theta]c]},
   {\[Rho], 0, Rmax}, {\[Phi]p, 0, 2 Pi},
   Mesh -> {6, 24}, MeshStyle -> Directive[Opacity[0.4], Blue],
   PlotStyle -> Directive[Opacity[0.22], LightBlue],
   PlotPoints -> 60, Boxed -> False, Axes -> False
   ];

fig1 = Show[
   coneSurface,
   Graphics3D[{Red, Thickness[0.006], Line[ptsRot], PointSize[0.025], Black, Point[{0, 0, 0}]}],
   PlotRange -> All, Boxed -> False, Axes -> False,
   ViewPoint -> {1.3, -2.4, 1.2}, ImageSize -> 550,
   PlotLabel -> Style["Orbita confinada al cono de Poincare\n\[Theta]_c = " <>
      ToString[NumberForm[\[Theta]c 180/Pi, 4]] <> "\[Degree]  (eje = \[ScriptCapitalJ]\[Vector], vector conservado)", 13]
   ];

Export["cono_poincare_3D.png", fig1];
Print["Figura exportada: cono_poincare_3D.png"];

(* ---------- 10. Figura 2: verificacion cuantitativa rho = r Sin[theta_c] ---------- *)
rAlong = Norm /@ ptsRot;
rhoPerp = Sqrt[#[[1]]^2 + #[[2]]^2] & /@ ptsRot;
fig2 = ListPlot[Transpose[{rAlong, rhoPerp}],
   PlotStyle -> {Red, PointSize[0.006]},
   Epilog -> {Black, Dashed, Line[{{0, 0}, {Rmax, Rmax Sin[\[Theta]c]}}]},
   PlotLabel -> "Verificacion cuantitativa: todo punto cae sobre \[Rho] = r Sin[\[Theta]c]",
   AxesLabel -> {"r", "\[Rho]=Sqrt[x'^2+y'^2] (marco de \[ScriptCapitalJ])"},
   ImageSize -> 500
   ];
Export["cono_poincare_verificacion.png", fig2];
Print["Figura exportada: cono_poincare_verificacion.png"];

(* ---------- 11. Figura 3: misma orbita en el marco del eje z del agujero negro ---------- *)
cone1 = ParametricPlot3D[{\[Rho] Sin[\[Theta]1] Cos[\[Phi]p], \[Rho] Sin[\[Theta]1] Sin[\[Phi]p], \[Rho] Cos[\[Theta]1]},
   {\[Rho], 0, Rmax}, {\[Phi]p, 0, 2 Pi}, Mesh -> None,
   PlotStyle -> Directive[Opacity[0.15], Gray]];
cone2 = ParametricPlot3D[{\[Rho] Sin[\[Theta]2] Cos[\[Phi]p], \[Rho] Sin[\[Theta]2] Sin[\[Phi]p], \[Rho] Cos[\[Theta]2]},
   {\[Rho], 0, Rmax}, {\[Phi]p, 0, 2 Pi}, Mesh -> None,
   PlotStyle -> Directive[Opacity[0.15], Gray]];

fig3 = Show[
   cone1, cone2,
   Graphics3D[{Blue, Thickness[0.006], Line[pts], PointSize[0.025], Black, Point[{0, 0, 0}]}],
   PlotRange -> All, Boxed -> True, Axes -> True,
   AxesLabel -> {"x", "y", "z (eje del agujero negro)"},
   ViewPoint -> {1.3, -2.4, 1.2}, ImageSize -> 550,
   PlotLabel -> Style["Misma orbita, marco del eje z del agujero negro:\n\[Theta](\[Tau]) oscila entre \[Theta]1=" <>
      ToString[NumberForm[\[Theta]1 180/Pi, 4]] <> "\[Degree] y \[Theta]2=" <>
      ToString[NumberForm[\[Theta]2 180/Pi, 4]] <> "\[Degree]  (Cap. 5)", 13]
   ];

Export["cono_poincare_banda_z.png", fig3];
Print["Figura exportada: cono_poincare_banda_z.png"];

Print["\n=== FIN. Revisar que el 'CHEQUEO CENTRAL' de la seccion 8 sea numericamente ~0. ==="];
