#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo8_Fuera_Ecuador.nb: respaldo comentado de la sección "Órbitas
circulares fuera del plano ecuatorial". Verificado antes en ../python/cap8_fuera_ecuador.py;
las celdas se probaron en el evaluador Wolfram de la nube (dic-2026)."""
import pathlib, sys
AQUI = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parents[2] / "wolfram"))
from nbgen import Cuaderno
nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Capítulo 8 — Órbitas circulares fuera del plano ecuatorial")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico rodeado por quintaesencia»")
X("Con Q_m ≠ 0 la partícula se mueve sobre el cono de Poincaré. En el marco con z ∥ 𝒥, una órbita circular es r = r₀, θ = θ_c. "
  "Parámetros: M = 1, Q_e = 0.18, Q_m = 0.24 (Q = 0.3), γ = 0.001, m = 1.")
S("0. Preparación")
I(r'''ClearAll["Global`*"]''')
I(r'''Bf[r_] := 1 - 2 M/r + (Qe^2 + Qm^2)/r^2 - \[Gamma] r;
Nf[r_] := 2 Bf[r] - r Bf'[r];
Vmas[r_, K_] := q Qe/r + Sqrt[Bf[r] (m^2 + K^2/r^2)];
par = {M -> 1, Qe -> 18/100, Qm -> 24/100, \[Gamma] -> 1/1000, m -> 1};''')
S("1. Desviación respecto del plano ecuatorial")
F("cos θ_c = −qQ_m/𝒥,  sin θ_c = K/𝒥,  δ = θ_c − π/2   ⇒   tan δ = qQ_m/K")
S("2. Condición de órbita circular")
X("Con y = √(m² + K²/r²), la condición V₊′ = 0 es una cuadrática en y. El residuo debe ser 0:")
I(r'''cuad = Nf[r] y^2 + 2 q Qe Sqrt[Bf[r]]/r y - 2 m^2 Bf[r];
FullSimplify[(D[Vmas[r, K], r] /. K -> r Sqrt[y^2 - m^2]) + cuad/(2 r Sqrt[Bf[r]] y),
 {r > 0, m > 0, M > 0, K > 0, y > m, Bf[r] > 0}]''')
I(r'''Simplify[Nf[r] - (2 - 6 M/r + 4 (Qe^2 + Qm^2)/r^2 - \[Gamma] r)]''')
X("Su única raíz positiva:")
I(r'''ysol[r_] := Sqrt[Bf[r]] (Sqrt[q^2 Qe^2/r^2 + 2 m^2 Nf[r]] - q Qe/r)/Nf[r];
Simplify[cuad /. y -> ysol[r]]''')
F("E = qQ_e/r + √B y,   K² = r²(y² − m²)")
SS("Límite Q_e = γ = 0")
X("Se recupera el resultado de Li, Del Grosso y Kaplan (2026), K² = m²r²(Mr − Q_m²)/(r² − 3Mr + 2Q_m²):")
I(r'''Simplify[(r^2 (ysol[r]^2 - m^2) /. {Qe -> 0, \[Gamma] -> 0}) -
  m^2 r^2 (M r - Qm^2)/(r^2 - 3 M r + 2 Qm^2)]''')
S("3. Tabla: ISCO, OSCO y radio de equilibrio")
X("La órbita es estable donde dK/dr > 0. Columnas: q, r_ISCO, K, δ (grados), r_OSCO, K, δ (grados), r_e.")
I(r'''K2[r_, qq_] := r^2 (ysol[r]^2 - m^2) /. par /. q -> qq;
raiz[qq_, r0_] := r /. FindRoot[Evaluate[D[K2[r, qq], r] == 0], {r, r0}, WorkingPrecision -> 25];
desv[rr_, qq_] := ArcTan[qq 24/100/Sqrt[K2[rr, qq]]]/Degree;
tabla = Table[Module[{ri = raiz[p[[1]], 6], ro = raiz[p[[1]], p[[2]]], re},
    re = r /. FindRoot[K2[r, p[[1]]] == 0, {r, p[[3]]}, WorkingPrecision -> 25];
    N[{p[[1]], ri, Sqrt[K2[ri, p[[1]]]], desv[ri, p[[1]]], ro, Sqrt[K2[ro, p[[1]]]], desv[ro, p[[1]]], re}, 7]],
   {p, {{-5, 34, 60}, {-2, 29, 51}, {0, 25, 44}, {2, 19, 36}}}];
Grid[tabla, Frame -> All]''')
S("4. Figura")
I(r'''cols = {RGBColor[0.12, 0.31, 0.75], RGBColor[0.42, 0.61, 0.88], Black, RGBColor[0.78, 0.13, 0.17]};
izq = Show[Table[With[{f = tabla[[i]], c = cols[[i]]},
     ParametricPlot[{s Cos[desv[s, f[[1]]] Degree], -s Sin[desv[s, f[[1]]] Degree]}, {s, f[[2]], f[[5]]},
      PlotStyle -> {c, Thickness[0.008]}]], {i, 4}],
   Graphics[Disk[{0, 0}, 1.958, {-Pi/2, Pi/2}]], PlotRange -> {{0, 36}, {-9, 9}}, Frame -> True, Axes -> False,
   GridLines -> None, FrameLabel -> {"\[Rho]/M", "z/M"}, ImageSize -> 480];
der = Show[Table[With[{f = tabla[[i]], c = cols[[i]]},
     Plot[desv[s, f[[1]]], {s, 3, f[[8]] - 0.05}, PlotStyle -> {c, Dashed}, PlotRange -> {-60, 60}]], {i, 4}],
   Table[With[{f = tabla[[i]], c = cols[[i]]},
     Plot[desv[s, f[[1]]], {s, f[[2]], f[[5]]}, PlotStyle -> {c, Thickness[0.008]}]], {i, 4}],
   PlotRange -> {{2.5, 60}, {-60, 60}}, Frame -> True, Axes -> False, GridLines -> None,
   FrameLabel -> {"r/M", "\[Delta] (grados)"}, ImageSize -> 400];
GraphicsRow[{izq, der}, ImageSize -> 900]''')
S("5. Comprobación dinámica")
X("Se integran las ecuaciones de Hamilton completas, con una perturbación pequeña de la energía. Cada resultado es "
  "{ {r mínimo, r máximo}, máximo de |θ − θ_c| }:")
I(r'''H = 1/2 (-(-En + q Qe/r)^2/Bf[r] + Bf[r] pr^2 + pth^2/r^2 + (J + q Qm Cos[th])^2/(r^2 Sin[th]^2));
din[qq_, r0_, dE_] := Module[{k2 = N[K2[r0, qq], 30], Jv, e, tc, h, ec, p0, s},
  Jv = Sqrt[k2 + qq^2 (24/100)^2];
  e = N[(q Qe/r0 + Sqrt[Bf[r0]] ysol[r0]) /. par /. q -> qq, 30] + dE;
  tc = ArcCos[-qq 24/100/Jv];
  h = H /. par /. {q -> qq, En -> e, J -> Jv};
  p0 = Sqrt[Max[0, 2 (-1/2 - (h /. {r -> r0, th -> tc, pr -> 0, pth -> 0}))/(Bf[r0] /. par)]];
  ec = {D[h, pr], D[h, pth], -D[h, r], -D[h, th]} /. {r -> r[t], th -> th[t], pr -> pr[t], pth -> pth[t]};
  s = NDSolve[{r'[t] == ec[[1]], th'[t] == ec[[2]], pr'[t] == ec[[3]], pth'[t] == ec[[4]],
      r[0] == r0, th[0] == tc, pr[0] == p0, pth[0] == 0}, {r, th}, {t, 0, 2000},
     WorkingPrecision -> 20, MaxSteps -> 10^6][[1]];
  N[{MinMax[Table[r[t] /. s, {t, 0, 2000, 5}]], Max[Abs[Table[(th[t] /. s) - tc, {t, 0, 2000, 5}]]]}, 8]];
{din[-5, 2016/100, 1/10^5], din[2, 1283/100, 1/10^5]}''')
N("θ no se mueve de θ_c y r oscila en torno a r₀: las órbitas son estables y quedan sobre el cono.")
nb.escribir(AQUI / "Capitulo8_Fuera_Ecuador.nb")
