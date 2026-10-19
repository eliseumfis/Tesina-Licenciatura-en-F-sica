(* ::Package:: *)
(* Respaldo Mathematica - precesion del periastro de una orbita ligada sobre el cono invariante *)
ClearAll["Global`*"];
M = 1; Q = 8/10; Qe = 48/100; Qm = 64/100; m = 1; g = 1/1000; q = -6; K = 10;
Jc = Sqrt[K^2 + q^2 Qm^2]; thc = ArcCos[-q Qm/Jc];
V[r_] := q Qe/r + Sqrt[(1 - 2 M/r + Q^2/r^2 - g r) (m^2 + K^2/r^2)];
{E0, rule} = FindMinimum[V[r], {r, 24}]; r0 = r /. rule;
rtop = r /. FindMaximum[V[r], {r, 60}][[2]];
P5[r_, EE_] := m^2 g r^5 + (EE^2 - m^2) r^4 + (2 m^2 M + K^2 g - 2 EE q Qe) r^3 - (m^2 Q^2 + K^2 - q^2 Qe^2) r^2 + 2 M K^2 r - K^2 Q^2;
(* formula epiciclica generalizada: Delta phi = 2 Pi (Jcal/Sqrt[-P5''(r0)/2] - 1) *)
w = Sqrt[-D[P5[x, E0], {x, 2}]/2 /. x -> r0];
dphiEpi = 2 Pi (Jc/w - 1)
EE = E0 + 0.1 (V[rtop] - E0);
rp = r /. FindRoot[P5[r, EE] == 0, {r, 20}];
sol = NDSolve[{R''[l] == (D[P5[x, EE], x]/2 /. x -> R[l]), R[0] == rp, R'[0] == 0,
     WhenEvent[R'[l] == 0 && R''[l] > 0 && l > 10^-3, Sow[l]]}, R, {l, 0, 5},
    PrecisionGoal -> 12, AccuracyGoal -> 12, MaxStepSize -> 10^-3] // Reap;
peri = Flatten[sol[[2]]]; Lr = First[peri];
dphiNum = Jc Lr - 2 Pi
s = sol[[1, 1]]; lmax = peri[[5]];
cono = ParametricPlot3D[u {Sin[thc] Cos[p], Sin[thc] Sin[p], Cos[thc]}, {u, 0, 32}, {p, 0, 2 Pi},
   PlotStyle -> Directive[Opacity[0.12], Blue], Mesh -> None];
orb = ParametricPlot3D[Evaluate[R[l] {Sin[thc] Cos[Jc l], Sin[thc] Sin[Jc l], Cos[thc]} /. s], {l, 0, lmax},
   ColorFunction -> Function[{x, y, z, l}, ColorData["SunsetColors"][l]], PlotPoints -> 1500];
Show[cono, orb, Graphics3D[{Black, Sphere[{0, 0, 0}, 1.5], Thick, Arrow[{{0, 0, 0}, {0, 0, 30}}]}],
 Boxed -> False, Axes -> False, ViewPoint -> {2.3, -1.3, 0.7}, PlotRange -> All]
ParametricPlot[Evaluate[R[l] {Cos[Jc l], Sin[Jc l]} /. s], {l, 0, lmax}, PlotPoints -> 1500,
 ColorFunction -> Function[{x, y, l}, ColorData["SunsetColors"][l]], AspectRatio -> 1, Axes -> False]
