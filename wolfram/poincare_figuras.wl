(* ::Package:: *)
(* Respaldo Mathematica - figuras nuevas de la seccion "Vector de Poincare" del poster *)
ClearAll["Global`*"];
M = 1; Q = 8/10; Qe = 48/100; Qm = 64/100; m = 1;

(* A) theta_c universal: cos(theta_c) = -eps/Sqrt[1+eps^2]  <=>  theta_c = Pi/2 + ArcTan[eps] *)
FullSimplify[ArcCos[-e/Sqrt[1 + e^2]] == Pi/2 + ArcTan[e], Element[e, Reals]]
figA = Show[
  Plot[{90 + ArcTan[e]/Degree}, {e, -6, 6}, PlotStyle -> {Black, Thick}],
  Plot[90 + (e - e^3/3)/Degree, {e, -0.95, 0.95}, PlotStyle -> {Blue, Dashed}],
  Plot[ArcCos[-Sign[e] (1 - 1/(2 e^2))]/Degree, {e, 1.7, 6}, PlotStyle -> {Orange, Dashed}],
  Plot[ArcCos[-Sign[e] (1 - 1/(2 e^2))]/Degree, {e, -6, -1.7}, PlotStyle -> {Orange, Dashed}],
  Graphics[{Red, PointSize[0.02], Point[{0.5 Qm/4, 90 + ArcTan[0.5 Qm/4]/Degree}]}],
  Frame -> True, FrameLabel -> {"\[CurlyEpsilon] = q Qm/K", "\[Theta]c (grados)"}, PlotRange -> {{-6.2, 6.2}, {0, 180}}]

(* B) mapa theta_c(q, K) *)
figB = Show[
  DensityPlot[90 + ArcTan[q Qm/K]/Degree, {q, -3, 3}, {K, 0.05, 8}, ColorFunction -> (ColorData["TemperatureMap"][#] &),
   PlotLegends -> Automatic, PlotPoints -> 80],
  ContourPlot[90 + ArcTan[q Qm/K]/Degree, {q, -3, 3}, {K, 0.05, 8}, Contours -> Range[30, 150, 15],
   ContourShading -> None, ContourLabels -> True],
  Graphics[{White, EdgeForm[Black], Disk[{0.5, 4}, 0.08]}], FrameLabel -> {"q", "K"}]

(* C) orbita ligada sobre el cono (marco alineado con J: theta = theta_c, dphi/dlambda = Jcal) *)
g = 5/1000; q = -65/10; K = 775/100;
Jc = Sqrt[K^2 + q^2 Qm^2]; thc = ArcCos[-q Qm/Jc];
V[r_] := q Qe/r + Sqrt[(1 - 2 M/r + Q^2/r^2 - g r) (m^2 + K^2/r^2)];
rmin = r /. FindMinimum[V[r], {r, 11}][[2]]; Vmin = V[rmin];
rtop = r /. FindMaximum[V[r], {r, 21}][[2]];
EE = Vmin + 0.3 (V[rtop] - Vmin);
P5[r_] := m^2 g r^5 + (EE^2 - m^2) r^4 + (2 m^2 M + K^2 g - 2 EE q Qe) r^3 - (m^2 Q^2 + K^2 - q^2 Qe^2) r^2 + 2 M K^2 r - K^2 Q^2;
r1 = r /. FindRoot[P5[r] == 0, {r, 7.4}];
sol = NDSolve[{R''[l] == D[P5[x], x]/2 /. x -> R[l], R[0] == r1, R'[0] == 0}, R, {l, 0, 3.2},
   PrecisionGoal -> 12, AccuracyGoal -> 12, MaxStepSize -> 10^-3][[1]];
orb = ParametricPlot3D[Evaluate[R[l] {Sin[thc] Cos[Jc l], Sin[thc] Sin[Jc l], Cos[thc]} /. sol], {l, 0, 3.2},
   PlotStyle -> Red, PlotPoints -> 800];
cono = ParametricPlot3D[s {Sin[thc] Cos[p], Sin[thc] Sin[p], Cos[thc]}, {s, 0, 16}, {p, 0, 2 Pi},
   PlotStyle -> Directive[Opacity[0.15], Blue], Mesh -> None];
hz = Sort[r /. NSolve[-g r^3 + r^2 - 2 M r + Q^2 == 0, r, Reals]];
figC = Show[cono, orb, Graphics3D[{Black, Sphere[{0, 0, 0}, hz[[2]]], Thick, Arrow[{{0, 0, 0}, {0, 0, 14}}]}],
  Boxed -> False, Axes -> False, ViewPoint -> {2.2, -1.3, 0.6}, PlotRange -> All]

(* D) movimiento angular en el marco z: theta(lambda) Ec. 5.16 vs numerico *)
q = 1/2; K = 4; J = 3; Jc = Sqrt[K^2 + q^2 Qm^2];
xi0 = -q Qm J/Jc^2; A = K Sqrt[Jc^2 - J^2]/Jc^2;
thCerr[l_] := ArcCos[xi0 + A Cos[Jc l]];
Th[t_] := K^2 - (J + q Qm Cos[t])^2/Sin[t]^2;
solD = NDSolve[{t''[l] == D[Th[x], x]/2 /. x -> t[l], t[0] == ArcCos[xi0 + A] + 10^-9, t'[0] == 0,
     ph'[l] == (J + q Qm Cos[t[l]])/Sin[t[l]]^2, ph[0] == 0}, {t, ph}, {l, 0, 4 Pi/Jc},
    PrecisionGoal -> 12, AccuracyGoal -> 12][[1]];
Print["max |theta_num - theta_cerrada| = ", NMaxValue[{Abs[t[l] - thCerr[l]] /. solD, 0 <= l <= 4 Pi/Jc}, l]];
esfera = Show[
  Graphics3D[{Opacity[0.12], Gray, Sphere[]}],
  ParametricPlot3D[Evaluate[{Sin[t[l]] Cos[ph[l]], Sin[t[l]] Sin[ph[l]], Cos[t[l]]} /. solD], {l, 0, 4 Pi/Jc}, PlotStyle -> {Black, Thick}],
  Boxed -> False, Axes -> False];
thPlot = Show[Plot[thCerr[l]/Degree, {l, 0, 4 Pi/Jc}, PlotStyle -> {Black, Thick}],
  ListPlot[Table[{l, t[l]/Degree /. solD}, {l, 0, 4 Pi/Jc, 0.1}], PlotStyle -> Orange],
  Frame -> True, FrameLabel -> {"\[Lambda] (tiempo de Mino)", "\[Theta] (grados)"}];
figD = GraphicsRow[{esfera, thPlot}, ImageSize -> 900]
