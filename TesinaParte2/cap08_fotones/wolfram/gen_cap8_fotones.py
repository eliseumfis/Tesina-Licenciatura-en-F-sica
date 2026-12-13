#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo8_Fotones.nb: respaldo comentado (estilo "Clase 1A comentada") de
(i) el diagrama de inmersión del Capítulo 2 con las ISCO/OSCO del Capítulo 8,
(ii) los rayos directos, de lente y de anillo y el número de órbitas n(b),
(iii) los anillos de la partícula ultrarrelativista cargada y
(iv) la sombra con acreción esférica en caída libre.
Verificado antes en TesinaParte2/cap08_fotones/python/ (cap2_inmersion.py,
cap8_geodesicas_nulas.py, cap8_sombra_acrecion.py); las celdas se probaron en el evaluador
Wolfram de la nube (dic-2026)."""
import pathlib
import sys

AQUI = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parents[2] / "wolfram"))     # nbgen.py compartido en wolfram/ de la raíz
from nbgen import Cuaderno

nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Capítulo 8 — Inmersión, anillos de fotones y sombra con acreción")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico "
   "rodeado por quintaesencia» · Respaldo de las figuras cap2_inmersion, cap8_anillos, cap8_n_de_b, "
   "cap8_anillos_cargados y cap8_sombra_acrecion (formato de Kumaran y Övgün 2022, Figs. 1, 9, 13 y 14)")
X("Este cuaderno respalda tres resultados nuevos:")
X("• el **diagrama de inmersión** de la región estática, que con quintaesencia tiene una garganta "
  "doble (tangente vertical en r₊ y en r₊₊), con las ISCO/OSCO de partículas cargadas encima;")
X("• la clasificación de Gralla, Holz y Wald de los rayos en **directos, de lente y de anillo**, para "
  "un observador estático en r_O < r₊₊, y su versión para la partícula ultrarrelativista cargada;")
X("• la **sombra iluminada por acreción esférica en caída libre**, con el gas partiendo del reposo en "
  "el radio estático r_s, donde B'(r_s) = 0.")
X("Cada identidad se comprueba con `chequeo[...]`, que responde ✔ si la diferencia simplifica a cero. "
  "Los números se comparan con los scripts de python/ de la misma carpeta.")

# ======================================================================
S("0. Preparación")
I(r'''ClearAll["Global`*"]''')
I(r'''chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]''')
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 560};
SetOptions[#, Sequence @@ estilo, GridLines -> None] & /@ {Plot, ListPlot, ListLinePlot, ParametricPlot};
cAzul = RGBColor[0.12, 0.31, 0.75]; cCeleste = RGBColor[0.42, 0.61, 0.88]; cRojo = RGBColor[0.78, 0.13, 0.17];
cNaranjo = RGBColor[0.91, 0.64, 0.23]; cVerde = RGBColor[0.16, 0.62, 0.29];''')
N("La energía se llama `En` porque `E` es el número de Euler. Los nombres de variables no llevan `_`, "
  "que en Mathematica es un patrón.")

# ======================================================================
S("1. Diagrama de inmersión (Capítulo 2, §2.3)")
X("El corte t = cte, θ = π/2 tiene métrica dl² = dr²/B + r²dφ². Sobre una superficie de revolución "
  "z(r) en el espacio euclídeo, dl² = (1 + z'²)dr² + r²dφ², así que:")
F("dz/dr = √(1/B − 1)")
I(r'''Bfun[r_] := 1 - 2 M/r + Q^2/r^2 - \[Gamma] r;
zp = Sqrt[1/Bfun[r] - 1];
chequeo["1 + z'² = 1/B", 1 + zp^2 - 1/Bfun[r]]''')
X("La inmersión existe si 0 < B < 1. En la región estática B > 0; para la otra cota se escribe "
  "1 − B = N(r)/r² con **N(r) = γr³ + 2Mr − Q²**, que es creciente (N' = 3γr² + 2M > 0) y vale "
  "N = r²(1 − B), es decir **N(r₊) = r₊² > 0** en el horizonte. Entonces N > 0 y B < 1 para todo r > r₊.")
I(r'''Nfun[r_] := \[Gamma] r^3 + 2 M r - Q^2;
{chequeo["1 − B = N/r²", 1 - Bfun[r] - Nfun[r]/r^2], chequeo["N' = 3γr² + 2M", D[Nfun[r], r] - (3 \[Gamma] r^2 + 2 M)]}''')
SS("Horizontes y altura de la superficie (M = 1, Q = 0.3, γ = 0.001)")
X("Los horizontes son las raíces positivas de r²B = −γr³ + r² − 2Mr + Q². Con ellos, "
  "B = −γ(r − r₋)(r − r₊)(r − r₊₊)/r², y el cambio r = r₊ + s² cancela la raíz inversa en r₊:")
I(r'''par = {M -> 1, Q -> 3/10, \[Gamma] -> 1/1000};
{rm, rp, rpp} = Sort[Select[x /. NSolve[(x^2 Bfun[x]) == 0 /. par, x, WorkingPrecision -> 30], Im[#] == 0 && # > 0 &]]''')
I(r'''zfun[R_?NumericQ] := Module[{g = 1/1000, Q2 = 9/100},
  NIntegrate[2 Sqrt[(2/(rp + s^2) - Q2/(rp + s^2)^2 + g (rp + s^2)) (rp + s^2)^2/(g (rp + s^2 - rm) (rpp - rp - s^2))],
   {s, 0, Sqrt[R - rp]}, WorkingPrecision -> 25, PrecisionGoal -> 12]];
ztot = Module[{g = 1/1000, Q2 = 9/100, rmed = (rp + rpp)/2},
  zfun[rmed] + NIntegrate[2 Sqrt[(2/(rpp - s^2) - Q2/(rpp - s^2)^2 + g (rpp - s^2)) (rpp - s^2)^2/(g (rpp - s^2 - rm) (rpp - s^2 - rp))],
    {s, 0, Sqrt[rpp - rmed]}, WorkingPrecision -> 25, PrecisionGoal -> 12]];
{N[zfun[30], 12], N[ztot, 10]}''')
N("Python (cap2_inmersion.py): z(30) = 15.7910484029 y z(r₊₊) = 1593.37204. La altura es finita en los "
  "dos horizontes aunque la pendiente diverge como 1/√(|B'(r_h)||r − r_h|): es la **garganta doble**.")
X("Sin quintaesencia ni carga se recupera el paraboloide de Flamm:")
I(r'''chequeo["Flamm: ∫ √(2M/(x − 2M)) dx = √(8M(r − 2M))",
 Integrate[Sqrt[2 M/(x - 2 M)], {x, 2 M, r}, Assumptions -> r > 2 M > 0] - Sqrt[8 M (r - 2 M)]]''')
X("La pendiente mínima está donde B es máximo, en el radio estático r_s (B'(r_s) = 0). Ahí "
  "1/B − 1 = 0.0982: la superficie nunca se aplana.")
I(r'''rs = x /. FindRoot[(D[Bfun[x], x] /. par) == 0, {x, 40}, WorkingPrecision -> 20];
{rs, 1/Bfun[rs] - 1 /. par}''')
SS("ISCO y OSCO de partículas cargadas (Q_e = 0.18, Q_m = 0.24, m = 1)")
X("Con V₊ = qQ_e/r + √(B(m² + K²/r²)) se resuelve V₊' = V₊'' = 0 en (r, K):")
I(r'''Vmas[r_, K_, q_] := q (18/100)/r + Sqrt[(1 - 2/r + (9/100)/r^2 - r/1000) (1 + K^2/r^2)];
isco[q_, r0_, K0_] := Module[{sol = FindRoot[{D[Vmas[x, k, q], x] == 0, D[Vmas[x, k, q], {x, 2}] == 0},
     {{x, r0}, {k, K0}}, WorkingPrecision -> 30]}, N[{q, x, k, Vmas[x, k, q]} /. sol, 8]];
tabIsco = isco @@@ {{-5, 6.2, 4.8}, {-5, 34, 7}, {-2, 6.0, 4.0}, {-2, 28.9, 5.5}, {0, 6, 3.4}, {0, 24.7, 4.4}, {2, 6.1, 2.8}, {2, 19.5, 3.3}};
Grid[Prepend[tabIsco, {"q", "r", "K", "E"}], Frame -> All]''')
N("Coinciden con la tabla de la figura de inmersión y con cap8_fuera_ecuador.py: ISCO 6.1718, 6.0079, "
  "5.9732, 6.1265 y OSCO 34.157, 28.865, 24.674, 19.533 para q = −5, −2, 0, +2.")
SS("Figura (vista oblicua y perfil)")
I(r'''tabZ = Table[{x, zfun[x]}, {x, rp + (40 - rp) Range[0, 60]^2/3600}];
zI = Interpolation[tabZ];
radios = {{6.17184, 34.1568, cAzul}, {6.00789, 28.8655, cCeleste}, {5.97323, 24.6741, Black}, {6.12648, 19.5329, cRojo}};
sup = ParametricPlot3D[{x Cos[t], x Sin[t], zI[x]}, {x, rp, 40}, {t, 0, 2 Pi}, Mesh -> {8, 24},
   PlotStyle -> Opacity[0.85, GrayLevel[0.75]], PlotPoints -> {30, 40}];
circ = Graphics3D[Table[{c[[3]], Thick, Line[Table[{c[[1]] Cos[t], c[[1]] Sin[t], zI[c[[1]]] + 0.2}, {t, 0, 2 Pi, Pi/60}]],
     Dashed, Line[Table[{c[[2]] Cos[t], c[[2]] Sin[t], zI[c[[2]]] + 0.2}, {t, 0, 2 Pi, Pi/60}]]}, {c, radios}]];
Show[sup, circ, BoxRatios -> {1, 1, zI[40]/40}, ViewPoint -> {1.6, -2.4, 1.3}, Boxed -> False, Axes -> False, ImageSize -> 520]''')
I(r'''perfil = Append[Table[{x, zfun[x]}, {x, rp + (rpp - rp) (1 - Cos[Pi Range[0, 79]/80])/2}], {rpp, ztot}];
ListLogLinearPlot[{perfil, {#[[1]], 2 ztot - #[[2]]} & /@ perfil}, Joined -> True,
 PlotStyle -> {Black, Directive[Black, Dashed]}, AxesLabel -> {"r/M", "z/M"}, PlotRange -> All, GridLines -> None,
 Epilog -> {cRojo, Line[{{Log[rp], 0}, {Log[rp], 3300}}], Line[{{Log[rpp], 0}, {Log[rpp], 3300}}]}, ImageSize -> 520]''')
N("La línea continua va de r₊ a r₊₊ y la discontinua es su reflexión: la superficie cerrada entre dos "
  "cuellos en r₊ con la panza en r₊₊. En Reissner-Nordström (γ = 0) z crece como √r sin cota.")

# ======================================================================
S("2. Rayos directos, de lente y de anillo")
X("Para el fotón (σ = 0) y, en general, para la partícula ultrarrelativista cargada (σ = qQ/E), la "
  "ecuación de órbita del capítulo se factoriza:")
F("(du/dφ)² = f(u) = (1 − σu)²/b² − w(u),   w(u) = u²B(1/u) = u² − 2Mu³ + Q²u⁴ − γu")
I(r'''w[u_] := u^2 - 2 M u^3 + Q^2 u^4 - \[Gamma] u;
f[u_] := (1 - \[Sigma] u)^2/b^2 - w[u];
up4 = -Q^2 u^4 + 2 M u^3 + (q^2 Q^2/J^2 - 1) u^2 + (\[Gamma] - 2 En q Q/J^2) u + 1/b^2;
{chequeo["f = ecuación de órbita (8.9) con J = bE, q = σE/Q", f[u] - (up4 /. J -> b En /. q -> \[Sigma] En/Q)],
 chequeo["u'' = f'(u)/2 = −σ(1 − σu)/b² − w'/2", D[f[u], u]/2 - (-\[Sigma] (1 - \[Sigma] u)/b^2 - D[w[u], u]/2)]}''')
X("El observador está **en reposo en r_O < r₊₊**. Siguiendo el rayo hacia atrás desde u_O = 1/r_O: si f "
  "tiene un cero u_D antes del horizonte, el rayo rebota y vuelve a r_O; si no, cae. El ángulo total es")
F("φ_tot = 2∫_{u_O}^{u_D} du/√f  (rebota),    φ_tot = ∫_{u_O}^{u₊} du/√f  (cae),    n = φ_tot/2π")
X("En `phiTot` la raíz inversa en u_D se quita con u = u_D − t² y f = (u_D − u)·cociente "
  "(`PolynomialQuotient`):")
I(r'''phiTot[bv_?NumericQ, uO_?NumericQ, sv_?NumericQ, Mv_, Qv_, gv_] := Module[{pol, up, raices, uD, quo, x, y, t},
  pol = Expand[(1 - sv x)^2/bv^2 - (x^2 - 2 Mv x^3 + Qv^2 x^4 - gv x)];
  up = 1/Sort[Select[y /. NSolve[-gv y^3 + y^2 - 2 Mv y + Qv^2 == 0, y, Reals], Positive]][[If[gv == 0, -1, -2]]];
  raices = Sort[Select[x /. NSolve[pol == 0, x, Reals], uO < # < up &]];
  If[raices =!= {},
   uD = First[raices]; quo = PolynomialQuotient[pol, uD - x, x];
   2 NIntegrate[2/Sqrt[quo /. x -> uD - t^2], {t, 0, Sqrt[uD - uO]}, PrecisionGoal -> 11],
   NIntegrate[1/Sqrt[pol], {x, uO, up}, PrecisionGoal -> 11]]];
nOrb[bv_?NumericQ, uO_, sv_, Mv_, Qv_, gv_] := phiTot[bv, uO, sv, Mv, Qv, gv]/(2 Pi);''')
SS("Comprobación contra la deflexión exacta de la sección 8.3")
X("Con u_O → 0, φ_tot − π es la deflexión exacta δφ = 4b F(ψ, k)/√((r_D − r_f)(r_F − r₄)) − π, con "
  "k² = (r_F − r_f)(r_D − r₄)/((r_F − r₄)(r_D − r_f)) y sin²ψ = (r_F − r₄)/(r_D − r₄). `EllipticF[ψ, m]` "
  "usa el parámetro m = k²:")
I(r'''defl[bv_, sv_, gv_] := Module[{rr, rD, rF, rf, r4, k2, psi, r},
  rr = Sort[r /. NSolve[r^4 + (gv bv^2 - 2 sv) r^3 + (sv^2 - bv^2) r^2 + 2 bv^2 r - (9/100) bv^2 == 0, r, Reals, WorkingPrecision -> 30], Greater];
  {rD, rF, rf, r4} = rr; k2 = (rF - rf) (rD - r4)/((rF - r4) (rD - rf)); psi = ArcSin[Sqrt[(rF - r4)/(rD - r4)]];
  N[4 bv/Sqrt[(rD - rf) (rF - r4)] EllipticF[psi, k2] - Pi, 15]];
Grid[Prepend[Flatten[Table[{bv, sv, defl[bv, sv, 1/1000], phiTot[bv, 0, sv, 1, 3/10, 1/1000] - Pi},
    {bv, {56/10, 8, 20}}, {sv, {0, 6/100, -6/100}}], 1], {"b", "σ", "(8.61)", "cuadratura"}], Frame -> All]''')
N("Las dos columnas coinciden a 10⁻¹⁵ en Python (con las raíces de Cardano de la tesina); aquí las "
  "raíces vienen de NSolve.")
SS("Clasificación de Gralla, Holz y Wald")
X("Con el disco visto de frente, el rayo cruza el plano del disco cada vez que φ pasa por π/2 + kπ: "
  "**directo** n < 3/4, **lente** 3/4 < n < 5/4, **anillo** n > 5/4. Primero Schwarzschild con el "
  "observador lejano, que debe dar las fronteras de GHW (5.02, 5.19, 5.23, 6.17):")
I(r'''{b /. FindRoot[nOrb[b, 0, 0, 1, 0, 0] == 3/4, {b, 4.9, 5.1}], b /. FindRoot[nOrb[b, 0, 0, 1, 0, 0] == 5/4, {b, 5.15, 5.19}],
 b /. FindRoot[nOrb[b, 0, 0, 1, 0, 0] == 5/4, {b, 5.21, 5.25}], b /. FindRoot[nOrb[b, 0, 0, 1, 0, 0] == 3/4, {b, 6, 6.3}]}''')
X("El parámetro crítico sale de la ecuación crítica de la sección de órbita crítica (con σ = 0 es la "
  "esfera de fotones), y b_c = (r_c − σ)/√B(r_c):")
I(r'''critR[sv_, gv_] := Module[{r, rr}, rr = Select[r /. NSolve[-gv r^4 + (2 - sv gv) r^3 - 6 r^2 + (4 (9/100) + 2 sv) r - 2 sv 9/100 == 0, r, Reals, WorkingPrecision -> 30], 2 < # < 30 &];
  First[SortBy[{#, (# - sv)/Sqrt[1 - 2/# + (9/100)/#^2 - gv #]} & /@ rr, Last]]];
Grid[Prepend[Table[Prepend[critR[c[[1]], c[[2]]], c], {c, {{0, 0}, {0, 1/1000}, {0, 1/100}, {-6/100, 1/1000}, {6/100, 1/1000}}}],
  {"(σ, γ)", "r_c", "b_c"}], Frame -> All]''')
N("b_c = 5.116795 (γ = 0), 5.139724 (γ = 0.001) y 5.359195 (γ = 0.01). Con σ = ∓0.06 se reproducen los "
  "umbrales de la tabla de la órbita crítica, 5.244150 y 5.034580.")
X("Cerca de b_c, f ≈ (b⁻² − b_c⁻²) + λ²(u − u_c)² con λ² = −w''(u_c)/2, y n ≈ −ln|b − b_c|/(2πλ) a ambos "
  "lados:")
I(r'''{chequeo["−w''/2 = 6Mu − 6Q²u² − 1", -D[w[u], {u, 2}]/2 - (6 M u - 6 Q^2 u^2 - 1)],
 With[{uc = 1/critR[0, 1/100][[1]]}, {6 uc - 6 (9/100) uc^2 - 1, 1/(2 Pi Sqrt[6 uc - 6 (9/100) uc^2 - 1])}]}''')
N("Python: λ² = 0.949946 y pendiente numérica de n contra −ln|b − b_c| igual a 0.163294 = 1/(2πλ).")
SS("Fronteras con el observador en r_O = 50M (γ = 0.01)")
I(r'''fr01 = {b /. FindRoot[nOrb[b, 1/50, 0, 1, 3/10, 1/100] == 3/4, {b, 5.10, 5.25}], b /. FindRoot[nOrb[b, 1/50, 0, 1, 3/10, 1/100] == 5/4, {b, 5.33, 5.355}],
  b /. FindRoot[nOrb[b, 1/50, 0, 1, 3/10, 1/100] == 5/4, {b, 5.37, 5.42}], b /. FindRoot[nOrb[b, 1/50, 0, 1, 3/10, 1/100] == 3/4, {b, 6.1, 6.4}]}''')
N("Python: 5.1658, 5.3496, 5.3925 y 6.2524. En el cielo del observador, sin α = b√B(r_O)/r_O.")
SS("Figuras: n(b) y trayectorias")
I(r'''nf0 = Table[{bv, nOrb[bv, 1/50, 0, 1, 3/10, 0]}, {bv, Join[Range[0.1, 5.0, 0.1], 5.116795 + {-0.05, -0.02, -0.005, -0.001, 0.001, 0.005, 0.02, 0.05}, Range[5.2, 9, 0.1]]}];
nf1 = Table[{bv, nOrb[bv, 1/50, 0, 1, 3/10, 1/100]}, {bv, Join[Range[0.1, 5.2, 0.1], 5.359195 + {-0.05, -0.02, -0.005, -0.001, 0.001, 0.005, 0.02, 0.05}, Range[5.45, 9, 0.1]]}];
ListLinePlot[{nf0, nf1}, PlotStyle -> {Black, cAzul}, PlotRange -> {0, 2.2}, AxesLabel -> {"b/M", "n"},
 Epilog -> {Gray, Line[{{0, 0.75}, {9, 0.75}}], Line[{{0, 1.25}, {9, 1.25}}]},
 PlotLegends -> Placed[{"γ = 0", "γ = 0.01"}, {0.8, 0.8}]]''')
I(r'''rayo[bv_, sv_, gv_, uO_: 1/50] := Module[{up, sol, u, p, pf, y},
  up = 1/Sort[Select[y /. NSolve[-gv y^3 + y^2 - 2 y + 9/100 == 0, y, Reals], Positive]][[If[gv == 0, -1, -2]]];
  sol = NDSolve[{u''[p] == -sv (1 - sv u[p])/bv^2 - (2 u[p] - 6 u[p]^2 + 4 (9/100) u[p]^3 - gv)/2, u[0] == uO,
     u'[0] == Sqrt[(1 - sv uO)^2/bv^2 - (uO^2 - 2 uO^3 + (9/100) uO^4 - gv uO)],
     WhenEvent[u[p] > up (1 - 10^-6), "StopIntegration"], WhenEvent[u[p] < uO && u'[p] < 0, "StopIntegration"]},
    u, {p, 0, 200}, Method -> "StiffnessSwitching", PrecisionGoal -> 10, AccuracyGoal -> 12];
  pf = sol[[1, 1, 2]]["Domain"][[1, 2]];
  {pf, u /. sol[[1]]}];
colorN[n_] := Which[n < 3/4, Black, n < 5/4, cNaranjo, True, cRojo];
Table[{bv, rayo[bv, 0, 1/100][[1]], phiTot[bv, 1/50, 0, 1, 3/10, 1/100]}, {bv, {2, 4.5, 5.30, 5.36, 5.40, 6, 9}}] // Grid''')
N("φ_tot de la integración de u'' (segunda columna) y de la cuadratura (tercera) coinciden: 1.00507, "
  "3.00092, 5.97160, 11.66008, 7.64980, 4.99668, 3.67979.")
I(r'''bsRayos = Union[Range[0.25, 10, 0.25], Subdivide[5.1658, 5.3496, 6], Subdivide[5.3496, 5.3925, 5], Subdivide[5.3925, 6.2524, 10]];
grRayos = Table[With[{rr = rayo[bv, 0, 1/100]}, With[{pf = rr[[1]], uf = rr[[2]], phi0 = Pi - ArcSin[bv/50]},
    ParametricPlot[{Cos[phi0 - p]/uf[p], Sin[phi0 - p]/uf[p]}, {p, 0, pf}, PlotStyle -> Directive[colorN[pf/(2 Pi)], Thin]]]], {bv, bsRayos}];
Show[grRayos, Graphics[{cVerde, Dashed, Circle[{0, 0}, 2.98421], Gray, Dotted, Circle[{0, 0}, 5.35920], Black, Disk[{0, 0}, 2.04168]}],
 PlotRange -> {{-10, 10}, {-10, 10}}, AspectRatio -> 1, Axes -> False, Frame -> True, ImageSize -> 520]''')
N("Negro: directos; naranjo: de lente; rojo: de anillo. Verde discontinuo: esfera de fotones; gris "
  "punteado: radio b_c. Es el panel (b) de cap8_anillos.")

# ======================================================================
S("3. Anillos de la partícula ultrarrelativista cargada")
X("Con σ = qQ/E la misma función `phiTot` sirve (el argumento `sv`). El umbral es b_C(σ) de la "
  "ecuación crítica y el coeficiente logarítmico λ² = σ²/b_C² + 6Mu_c − 6Q²u_c² − 1:")
I(r'''Table[With[{c = critR[sv, 1/1000]}, {sv, c[[2]], sv^2/c[[2]]^2 + 6/c[[1]] - 6 (9/100)/c[[1]]^2 - 1}], {sv, {-3/10, 0, 3/10}}] // Grid''')
N("Python: b_C = 5.65530, 5.13972 y 4.60607, y λ² = 0.917633 (σ = −0.3) y 1.050863 (σ = +0.3). Una "
  "interacción atractiva ensancha el anillo (0.0460M) y una repulsiva lo angosta (0.0262M).")
I(r'''frCarg[sv_, bc_] := {b /. FindRoot[nOrb[b, 1/50, sv, 1, 3/10, 1/1000] == 5/4, {b, bc - 0.03, bc - 0.003}],
   b /. FindRoot[nOrb[b, 1/50, sv, 1, 3/10, 1/1000] == 5/4, {b, bc + 0.003, bc + 0.06}]};
{frCarg[-3/10, 5.65530], frCarg[3/10, 4.60607]}''')
N("Python: anillo en [5.6443, 5.6903] para σ = −0.3 y en [4.6004, 4.6266] para σ = +0.3.")

# ======================================================================
S("4. Sombra con acreción esférica en caída libre")
X("Fotón con E = 1: k_t = −1, k_φ = b, k^r = s√(1 − Bb²/r²). Observador en reposo en r_O: "
  "u_O = (1/√B_O, 0, 0, 0). Gas que parte del reposo en el radio estático r_s, donde B'(r_s) = 0: "
  "ε = √B(r_s), u_e = (ε/B, −√(ε² − B), 0, 0).")
I(r'''gmet = DiagonalMatrix[{-B[r], 1/B[r], r^2}];
kvec = {1/B[r], s Sqrt[1 - B[r] b^2/r^2], b/r^2};
ue = {\[Epsilon]/B[r], -Sqrt[\[Epsilon]^2 - B[r]], 0};
{chequeo["k·k = 0", kvec.gmet.kvec /. s^2 -> 1], chequeo["u_e·u_e = −1", ue.gmet.ue + 1],
 chequeo["k·u_e = −[ε + s√(1 − Bb²/r²)√(ε² − B)]/B", kvec.gmet.ue + (\[Epsilon] + s Sqrt[1 - B[r] b^2/r^2] Sqrt[\[Epsilon]^2 - B[r]])/B[r]]}''')
F("g = (k·u_O)/(k·u_e) = B/(√B_O [ε + s√(1 − Bb²/r²)√(ε² − B)])")
X("El radio estático y el límite sin quintaesencia (con Q = 0, ε² = 1 − 2√(2Mγ) → 1):")
I(r'''Bq = 1 - 2 M/r + Q^2/r^2 - \[Gamma] r;
{chequeo["r³B' = −(γr³ − 2Mr + 2Q²)", r^3 D[Bq, r] + (\[Gamma] r^3 - 2 M r + 2 Q^2)],
 Simplify[Bq /. Q -> 0 /. r -> Sqrt[2 M/\[Gamma]], M > 0 && \[Gamma] > 0]}''')
X("Integrando la emisión monocromática j ∝ δ(ν_e − ν*)/r² en la frecuencia observada aparece un g "
  "extra (∫dν_o δ(ν_o/g − ν*) = g), y con dl_prop = dr/(g√B_O|k^r|):")
F("F(b) = (1/√B_O) ∫ g³ dr / (r²√(1 − Bb²/r²)),   gas solo en r₊ < r < r_em = min(r_s, r_O)")
X("`Facr` sigue el rayo hacia atrás: si rebota en r_D suma los tramos entrante (s = −1) y saliente "
  "(s = +1), con r = r_D + t² y P₄ = (r − r_D)P₃; si cae, solo el tramo saliente desde r₊:")
I(r'''Facr[bv_?NumericQ, Qv_, gv_, rO_: 50] := Module[{Bf, rp, rs, eps, BO, rem, raices, rD, p3, gfac, rph, x, t, r, y},
  Bf[y_] := 1 - 2/y + Qv^2/y^2 - gv y;
  rp = Sort[Select[y /. NSolve[-gv y^3 + y^2 - 2 y + Qv^2 == 0, y, Reals], Positive]][[If[gv == 0, -1, -2]]];
  rph = Min[Select[y /. NSolve[-gv y^3 + 2 y^2 - 6 y + 4 Qv^2 == 0, y, Reals], # > rp &]];
  If[gv == 0, rs = Infinity; eps = 1, rs = Max[Select[y /. NSolve[gv y^3 - 2 y + 2 Qv^2 == 0, y, Reals], # > 2 &]]; eps = Sqrt[Bf[rs]]];
  BO = Bf[rO]; rem = Min[rs, rO];
  gfac[y_, sg_, kr_] := Bf[y]/(Sqrt[BO] (eps + sg kr Sqrt[eps^2 - Bf[y]]));
  raices = Select[x /. NSolve[x^4 + gv bv^2 x^3 - bv^2 x^2 + 2 bv^2 x - Qv^2 bv^2 == 0, x, Reals, WorkingPrecision -> 40], # > rp &];
  If[raices === {},
   NIntegrate[gfac[r, 1, Sqrt[1 - Bf[r] bv^2/r^2]]^3/(Sqrt[BO] r^2 Sqrt[1 - Bf[r] bv^2/r^2]), {r, rp, rph, rem}, PrecisionGoal -> 10, MaxRecursion -> 20],
   rD = Max[raices]; If[rD >= rem, 0,
    p3 = PolynomialQuotient[x^4 + gv bv^2 x^3 - bv^2 x^2 + 2 bv^2 x - Qv^2 bv^2, x - rD, x];
    NIntegrate[With[{rr = rD + t^2}, With[{P3 = p3 /. x -> rr, kr = t Sqrt[p3 /. x -> rr]/rr^2},
       2 (gfac[rr, 1, kr]^3 + gfac[rr, -1, kr]^3)/(Sqrt[BO] Sqrt[P3])]], {t, 0, Sqrt[rem - rD]}, PrecisionGoal -> 10, MaxRecursion -> 20]]]];
casos = {{0, 0}, {0.8, 0}, {0, 0.01}, {0.8, 0.01}};
Grid[Prepend[Table[{c, Facr[2, Sequence @@ c], Facr[8, Sequence @@ c], Facr[12, Sequence @@ c]}, {c, casos}], {"(Q, γ)", "F(2)", "F(8)", "F(12)"}], Frame -> All]''')
N("Python (cuadratura y geodésica en el parámetro afín, que coinciden a 10⁻¹⁰): F(8) = 0.380372, "
  "0.379930, 0.921825, 0.910520, y F(12) = 0.237819, 0.237673, 0.444367, 0.428992. F(2) = 0.041476, 0.044836, 0.186947, 0.210115.")
SS("El pico está en b_c = 3√3 M (Q = γ = 0)")
I(r'''Table[{d, Facr[3 Sqrt[3.] + d, 0, 0]}, {d, {-0.01, -0.001, 0.001, 0.01}}] // Grid''')
N("F crece hacia b_c por los dos lados (0.0866 → 0.1045 por debajo, 0.6390 → 0.6577 por encima; divergencia logarítmica): el máximo del perfil está en "
  "3√3 M = 5.196152. Python: el máximo en una malla de paso 10⁻⁴ queda a 10⁻⁴ de 3√3, con r_O = 50M y "
  "con r_O = 10⁴M.")
SS("Figura: perfil e imagen")
I(r'''perfilF[c_] := Table[{bv, Facr[bv, Sequence @@ c]}, {bv, Union[Range[0.05, 20.3, 0.25], critR0[c] + {-0.1, -0.02, -0.003, 0.003, 0.02, 0.1}]}];
critR0[{Qv_, gv_}] := Module[{y, rr}, rr = Min[Select[y /. NSolve[-gv y^3 + 2 y^2 - 6 y + 4 Qv^2 == 0, y, Reals], # > 1.5 &]]; rr/Sqrt[1 - 2/rr + Qv^2/rr^2 - gv rr]];
perfiles = perfilF /@ casos;
ListLinePlot[perfiles, PlotStyle -> {Black, Directive[Black, Dashed], cAzul, Directive[cAzul, Dashed]}, PlotRange -> All,
 AxesLabel -> {"b/M", "F(b)"}, PlotLegends -> Placed[{"Q = 0, γ = 0", "Q = 0.8, γ = 0", "Q = 0, γ = 0.01", "Q = 0.8, γ = 0.01"}, {0.75, 0.75}]]''')
I(r'''With[{fi = Interpolation[perfiles[[4]], InterpolationOrder -> 1]},
 DensityPlot[If[Sqrt[x^2 + y^2] < 19.9, fi[Sqrt[x^2 + y^2]], 0], {x, -16, 16}, {y, -16, 16}, PlotPoints -> 120,
  ColorFunction -> "SunsetColors", PlotRange -> All, FrameLabel -> {"X/M", "Y/M"}, PlotLegends -> Automatic, ImageSize -> 420]]''')
N("Imagen para Q = 0.8, γ = 0.01. El anillo brillante está en b_c = 4.746M y la imagen se corta en "
  "b = r_s/√B(r_s) = 16.27M, porque el gas no puede caer desde más afuera del radio estático.")

# ======================================================================
S("5. Conclusión")
X("La métrica de inmersión y su garganta doble, las ISCO/OSCO, la ecuación de órbita factorizada, el "
  "ángulo total φ_tot y su comparación con la deflexión exacta, las fronteras de GHW, b_c, el "
  "coeficiente logarítmico, los anillos cargados, el corrimiento g y la intensidad F(b) están "
  "verificados. Todos coinciden con los scripts de TesinaParte2/cap08_fotones/python/.")

nb.escribir(AQUI / "Capitulo8_Fotones.nb")
