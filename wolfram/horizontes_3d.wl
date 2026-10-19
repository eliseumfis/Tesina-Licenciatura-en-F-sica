(* ::Package:: *)
(* Respaldo Mathematica - Superficie 3D de horizontes r_i(Q, gamma), M = 1
   Los horizontes son las raices positivas de  -gamma r^3 + r^2 - 2 M r + Q^2 == 0.
   ContourPlot3D dibuja la superficie completa: las hojas r-, r+, r++ aparecen como una sola
   superficie plegada, y los pliegues son exactamente las curvas extremas gamma_+-(Q). *)
ClearAll["Global`*"];
M = 1; Q0 = 8/10; g0 = 5/100; Q1 = 2 Sqrt[3] M/3; g1 = 1/(6 M);
cub[r_, Q_, g_] := -g r^3 + r^2 - 2 M r + Q^2;
gamPM[Q_, s_] := 2/(27 Q^4) (9 M Q^2 - 8 M^3 + s (4 M^2 - 3 Q^2)^(3/2));
raizDoble[Q_?NumericQ, s_] := Module[{rr = Sort@Re[r /. NSolve[cub[r, Q, gamPM[Q, s]] == 0, r]]},
   Mean@Take[rr, If[s == 1, -2, 2]]];   (* s=+1: r+=r++ (dos mayores); s=-1: r-=r+ (dos menores) *)

(* Chequeo: punto triple *)
Print["Raices en (Q1,gamma1): ", r /. Solve[cub[r, Q1, g1] == 0, r]];

colorHoja[Q_, g_, rr_] := Module[{rs = Sort@Select[Re[r /. NSolve[cub[r, Q, g] == 0, r]], # > 0 &], k},
   k = If[Length[rs] < 3, 3, First@Ordering[Abs[rs - rr], 1]];
   {Darker@Green, Red, Blue}[[k]]];

sup = ContourPlot3D[cub[r, Q, g] == 0, {Q, 0.001, 1.2}, {g, 0.045, 0.17}, {r, 0, 22},
   RegionFunction -> Function[{Q, g, r}, r > 0],
   ColorFunction -> Function[{Q, g, r}, Directive[Opacity[0.7], colorHoja[Q, g, r]]],
   ColorFunctionScaling -> False, Mesh -> None, PlotPoints -> 40, MaxRecursion -> 2,
   AxesLabel -> {"Q", "\[Gamma]", "r"}, BoxRatios -> {1, 1, 0.8}];

plieguePlus = ParametricPlot3D[{Q, gamPM[Q, 1], raizDoble[Q, 1]}, {Q, 0.02, Q1 - 10^-6},
   PlotStyle -> Directive[Black, Thickness[0.006]]];
pliegueMinus = ParametricPlot3D[{Q, gamPM[Q, -1], raizDoble[Q, -1]}, {Q, 1.0005, Q1 - 10^-6},
   PlotStyle -> Directive[Black, Dashed, Thickness[0.006]]];
puntos = Graphics3D[{Black, PointSize[0.02], Point[{Q1, g1, 2 M}],
    White, EdgeForm[Black], PointSize[0.012],
    Point[{Q0, g0, #} & /@ Sort@Re[r /. NSolve[cub[r, Q0, g0] == 0, r]]]}];

Show[sup, plieguePlus, pliegueMinus, puntos, PlotRange -> {{0, 1.2}, {0.045, 0.17}, {0, 22}},
  ImageSize -> 700, ViewPoint -> {2.4, -2.2, 1.3},
  PlotLabel -> "Horizontes r_i(Q, \[Gamma]) y su fusion en los casos extremos (M = 1)"]
