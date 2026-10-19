(* ::Package:: *)
(* Respaldo Mathematica - deflexion ultrarrelativista (Ec. 8.8 y 8.70), M=1, Q=0.3, gamma=0.001, E=1 *)
ClearAll["Global`*"];
M = 1; Q = 3/10; g = 1/1000; EE = 1;
rH = Sort[r /. NSolve[-g r^3 + r^2 - 2 M r + Q^2 == 0, r, Reals]][[2]];
F[u_, q_, b_] := -Q^2 u^4 + 2 M u^3 + (q^2 Q^2/(b EE)^2 - 1) u^2 + (g - 2 EE q Q/(b EE)^2) u + 1/b^2;
ut[q_?NumericQ, b_?NumericQ] := Module[{s = Select[u /. NSolve[F[u, q, b] == 0, u, Reals], 0 < # < 1/rH &]},
   If[s === {}, Indeterminate, Min[s]]];
dphi[q_?NumericQ, b_?NumericQ] := Module[{u0 = ut[q, b]},
   If[u0 === Indeterminate, Indeterminate,
    2 NIntegrate[2 u0 s/Sqrt[F[u0 (1 - s^2), q, b]], {s, 0, 1}, WorkingPrecision -> 20] - Pi]];
(* chequeo vs Fig. 8.5 de la tesina: 1.407, 1.344, 1.285 *)
Table[dphi[q, 6.5], {q, {-0.15, 0, 0.15}}]
qs = {-0.2, -0.1, 0, 0.1, 0.2};
p1 = Show[Plot[Evaluate[Table[dphi[q, b], {q, qs}]], {b, 5.3, 25}, PlotRange -> {0.15, 8},
    ScalingFunctions -> "Log", PlotLegends -> qs, Frame -> True, FrameLabel -> {"b/M", "\[Delta]\[CurlyPhi]"}],
   Plot[4 M/b, {b, 5.3, 25}, PlotStyle -> Dashed]];
p2 = Plot[Evaluate[Table[100 (dphi[q, b]/dphi[0, b] - 1), {q, {-0.2, -0.1, 0.1, 0.2}}]], {b, 5.4, 25},
   Frame -> True, FrameLabel -> {"b/M", "\[Delta]\[CurlyPhi]q/\[Delta]\[CurlyPhi]0 - 1 (%)"}];
ray[q_, b_] := Module[{s, u0 = 1/70.},
   s = NDSolve[{w''[p] == D[F[x, q, b], x]/2 /. x -> w[p], w[0] == u0, w'[0] == Sqrt[F[u0, q, b]],
      WhenEvent[w[p] < u0 && p > 0.1, "StopIntegration"], WhenEvent[w[p] > 1/rH, "StopIntegration"]},
     w, {p, 0, 4 Pi}, PrecisionGoal -> 11][[1]];
   ParametricPlot[Evaluate[{Cos[p], Sin[p]}/w[p] /. s], {p, 0, (w /. s)["Domain"][[1, 2]]}]];
p3 = Show[Table[ray[q, b], {b, {6, 8, 12}}, {q, {-0.15, 0, 0.15}}], Graphics[Disk[{0, 0}, rH]],
   PlotRange -> All, AspectRatio -> Automatic];
GraphicsGrid[{{p1, p2}, {p3, SpanFromLeft}}, ImageSize -> 900]
