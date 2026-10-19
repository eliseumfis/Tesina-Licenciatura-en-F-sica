(* ::Package:: *)
(* Respaldo Mathematica - Fusion de horizontes en los casos extremos
   B(r) = 1 - 2M/r + Q^2/r^2 - gamma r ;  horizontes: -gamma r^3 + r^2 - 2 M r + Q^2 == 0 *)
ClearAll["Global`*"];
M = 1; Q0 = 8/10; g0 = 5/100;
cub[r_, Q_, g_] := -g r^3 + r^2 - 2 M r + Q^2;
hor[Q_?NumericQ, g_?NumericQ] := Sort@Select[r /. NSolve[cub[r, Q, g] == 0, r, Reals], # > 0 &];

(* Curvas extremas: discriminante nulo de la cubica *)
disc = Discriminant[cub[r, Q, g], r] // Factor
gamPM[Q_, s_] := 2/(27 Q^4) (9 M Q^2 - 8 M^3 + s (4 M^2 - 3 Q^2)^(3/2));
(* Chequeo: gamma_+ y gamma_- anulan el discriminante *)
Simplify[disc /. g -> gamPM[Q, +1], 0 < Q < 2/Sqrt[3]]
Simplify[disc /. g -> gamPM[Q, -1], 1 < Q < 2/Sqrt[3]]

Q1 = 2 Sqrt[3] M/3; g1 = 1/(6 M);
Print["Punto triple: ", {Q1, g1}, "  raices: ", r /. Solve[cub[r, Q1, g1] == 0, r]];
Qc = Q /. FindRoot[gamPM[Q, -1] == g0, {Q, 1.02}];
g2 = N@gamPM[Q0, +1];
Print["Q_c = ", Qc, "   gamma_2 = ", g2, "   horizontes por defecto: ", hor[Q0, g0]];

sty = {Darker@Green, Red, Blue};
tabla[f_, xs_] := Transpose@Select[Table[Prepend[f[x], x] , {x, xs}], Length[#] == 4 &];
pl[datos_, lbl_, extra_, opts___] := Show[
   ListLinePlot[Table[Transpose[{datos[[1]], datos[[k + 1]]}], {k, 3}], PlotStyle -> sty,
    PlotLegends -> {"r- (Cauchy)", "r+ (eventos)", "r++ (cosmologico)"}, Frame -> True,
    FrameLabel -> {lbl, "r"}, opts], extra];

pa = pl[tabla[hor[#, g0] &, Range[0.01, Qc - 10^-6, 0.002]], "Q",
   Graphics[{PointSize[0.02], Point[{Qc, Mean@Take[hor[Qc - 10^-7, g0], 2]}]}],
   ScalingFunctions -> {None, "Log"}, PlotLabel -> "(a) gamma = 0.05"];
pb = pl[tabla[hor[Q0, #] &, Range[0.005, g2 - 10^-6, 0.0005]], "gamma",
   Graphics[{PointSize[0.02], Point[{g2, Mean@Take[hor[Q0, g2 - 10^-7], -2]}]}],
   PlotRange -> {0, 25}, PlotLabel -> "(b) Q = 0.8"];
pc = pl[tabla[hor[Q0 + # (Q1 - Q0), g0 + # (g1 - g0)] &, Range[0, 0.993, 0.002]], "s",
   Graphics[{PointSize[0.02], Point[{1, 2 M}]}], PlotRange -> {0, 20},
   PlotLabel -> "(c) Fusion triple hacia (Q1, gamma1)"];
pd = Show[
   RegionPlot[g <= gamPM[Q, +1] && (Q <= M || g >= gamPM[Q, -1]), {Q, 0.004, Q1}, {g, 0, 0.2},
    PlotStyle -> LightGray, BoundaryStyle -> None, PlotPoints -> 80],
   Plot[{gamPM[Q, +1], If[Q > M, gamPM[Q, -1], Undefined]}, {Q, 0.004, Q1}, PlotStyle -> {Blue, Darker@Green}],
   Graphics[{Black, PointSize[0.025], Point[{Q1, g1}], Point[{Q0, g0}], Dashed, Red,
     Line[{{0, g0}, {1.25, g0}}], Line[{{Q0, 0}, {Q0, 0.2}}], Black, DotDashed, Line[{{Q0, g0}, {Q1, g1}}]}],
   Frame -> True, FrameLabel -> {"Q", "gamma"}, PlotRange -> {{0, 1.25}, {0, 0.2}},
   PlotLabel -> "(d) Diagrama de fases (Q, gamma)"];
GraphicsGrid[{{pa, pb}, {pc, pd}}, ImageSize -> 1000]
