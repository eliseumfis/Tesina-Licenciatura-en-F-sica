#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo7_Completo.nb: cuaderno comentado (estilo "Clase 1A
comentada") del Capitulo 7 de la tesina (Movimiento radial r),
ecs. 7.1-7.57 y Figs. 7.1-7.6. Verificado antes en python/verificacion_capitulo7.py."""
import pathlib
from nbgen import Cuaderno

AQUI = pathlib.Path(__file__).resolve().parent
nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Capítulo 7 — Movimiento radial r")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico "
   "rodeado por quintaesencia» · Respaldo de las ecuaciones 7.1–7.57 y Figuras 7.1–7.6")
X("Idea del capítulo: la última coordenada es el radio. En tiempo de Mino, (dr/dλ)² = P₅(r) es un "
  "**polinomio de grado 5**. Sus raíces reales son los puntos de retorno y deciden el tipo de "
  "órbita. Se estudian dos casos:")
X("• **Caída radial pura (K = 0):** P₅ = r²P₃(r) con P₃ cúbico. Con el tiempo dε = dτ/r, la "
  "solución es **literalmente** una función elíptica de Weierstrass ℘. Las raíces de P₃ salen en "
  "forma trigonométrica (Cardano) y el discriminante clasifica los regímenes de energía.")
X("• **Caso general (m ≠ 0, K ≠ 0):** el potencial efectivo tiene una barrera en r_U que separa "
  "órbitas de rebote, dispersión, marginales y de captura. λ(r) se escribe en forma cerrada con la "
  "función de Lauricella F_D⁽⁴⁾; r(λ) se obtiene invirtiéndola, y junto con φ(λ) del Capítulo 6 da "
  "las trayectorias proyectadas.")
X("Cada resultado se compara con la ecuación impresa en la tesina usando `chequeo[...]`, que "
  "responde ✔ si la diferencia simplifica a cero. Las mismas identidades se verificaron antes en "
  "Python (python/verificacion_capitulo7.py).")

# ======================================================================
S("0. Preparación")
I(r'''ClearAll["Global`*"]''')
I(r'''$Assumptions = {r > 0, m > 0, M > 0, Q > 0, Qe > 0, \[Gamma] > 0, q > 0, K >= 0, En > 0};''')
I(r'''chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]''')
I(r'''vis = {Qm -> Subscript["Q", "m"], Qe -> Subscript["Q", "e"], En -> "E"};
ver[expr_] := TraditionalForm[expr /. vis]''')
X("Estilo de los gráficos (EB Garamond, sin grillas) y parámetros de la tesina: M = 1, Q = 0.8 "
  "(Q_e = 0.48, Q_m = 0.64), γ = 0.05, m = 1, q = 0.5, y en el caso general K = 4 y J = 3.")
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 620};
SetOptions[#, Sequence @@ estilo, GridLines -> None] & /@ {Plot, ListLinePlot, ParametricPlot};
cEventos = RGBColor[0.85, 0.1, 0.1]; cCosmo = RGBColor[0.1, 0.25, 0.85];
par = {M -> 1, Q -> 4/5, Qe -> 12/25, Qm -> 16/25, \[Gamma] -> 1/20, m -> 1, q -> 1/2};
Bfun[y_] := 1 - 2 M/y + Q^2/y^2 - \[Gamma] y;
{rmN, rpN, rppN} = Sort[y /. NSolve[(y^2 Bfun[y] /. par) == 0, y, WorkingPrecision -> 40]];
N[{rmN, rpN, rppN}, 8]''')
X("Ésos son los tres horizontes r₋ (Cauchy), r₊ (eventos) y r₊₊ (cosmológico) del Capítulo 2, "
  "con 40 cifras.")

# ======================================================================
S("1. La ecuación radial general (ecs. 7.1–7.7 y 7.37–7.43)")
X("De 3.17 y 3.21, ṙ² = (E − qQ_e/r)² − B(r)(m² + K²/r²). Con dr/dλ = r²ṙ se multiplica por r⁴. "
  "Al expandir, B(r) aporta potencias desde r⁵ (el término −γr de la quintaesencia) hasta r⁰:")
I(r'''rdot2 = (En - q Qe/r)^2 - Bfun[r] (m^2 + K^2/r^2);
Collect[Expand[r^4 rdot2], r, Simplify]''')
F("(dr/dλ)² = r⁴ ṙ² = r⁴(E − qQ_e/r)² − m²r⁴B(r) − K²r²B(r) = P₅(r)        (7.2–7.5)")
I(r'''P5tes = m^2 \[Gamma] r^5 + (En^2 - m^2) r^4 + (2 m^2 M + K^2 \[Gamma] - 2 En q Qe) r^3 - (m^2 Q^2 + K^2 - q^2 Qe^2) r^2 + 2 M K^2 r - K^2 Q^2;
chequeo["7.6\[Dash]7.7  P5(r) de la tesina", Expand[r^4 rdot2] - P5tes]''')
F("P₅(r) = m²γ r⁵ + (E² − m²) r⁴ + (2m²M + K²γ − 2EqQ_e) r³ − (m²Q² + K² − q²Q_e²) r² + 2MK² r − K²Q²        (7.6–7.7)")
X("`CoefficientList[P, r]` entrega los coeficientes a₀, a₁, …, a₅ (ecs. 7.38–7.43):")
I(r'''coefs = CoefficientList[P5tes, r];
Grid[Transpose[{Table[Subscript["a", i], {i, 0, 5}], ver /@ coefs}], Frame -> All, Alignment -> Left]''')

# ======================================================================
S("2. Caída radial pura K = 0 (ecs. 7.8–7.10)")
X("Con K = 0 (sin momento angular orbital) desaparecen los términos r¹ y r⁰, y P₅ tiene un factor "
  "global r²:")
I(r'''P3 = m^2 \[Gamma] r^3 + (En^2 - m^2) r^2 + (2 m^2 M - 2 En q Qe) r - m^2 Q^2 + q^2 Qe^2;
Column[{chequeo["7.8  P5(K = 0) = r^2 P3(r)", (P5tes /. K -> 0) - r^2 P3],
  chequeo["7.9  r^2 rdot^2 = P3 directamente de la ecuaci\[OAcute]n radial", Expand[r^2 ((En - q Qe/r)^2 - m^2 Bfun[r])] - P3]}]''')
F("ṙ² = (E − qQ_e/r)² − m²B(r)   ⇒   r²ṙ² = P₃(r) = m²γ r³ + (E² − m²) r² + (2m²M − 2EqQ_e) r − m²Q² + q²Q_e²        (7.9–7.10)")
N("El factor r² que se cancela indica que, para K = 0, el tiempo natural no es el de Mino "
  "(dλ = dτ/r²) sino **dε = dτ/r**, con una potencia menos de r. Con él, (dr/dε)² = r²ṙ² = P₃(r) "
  "(ec. 7.11).")

# ======================================================================
S("3. Reducción a Weierstrass (ecs. 7.11–7.24)")
X("Siguiendo a Gonzalez et al. (2018): (1) se elimina el término cuadrático con r = ξ − a₂/(3a₃) "
  "(cúbico \"deprimido\"); (2) se reescala ξ = kx con a₃k³ = 4, para que el coeficiente cúbico "
  "sea 4; (3) se reescala el tiempo, s = ε/k.")
I(r'''{a3, a2, a1, a0} = {m^2 \[Gamma], En^2 - m^2, 2 m^2 M - 2 En q Qe, -m^2 Q^2 + q^2 Qe^2};
Y = a1 - a2^2/(3 a3); Z = a0 - a2 a1/(3 a3) + 2 a2^3/(27 a3^2);
Column[{chequeo["7.14\[Dash]7.15  P3(\[Xi] - a2/3a3) = a3 \[Xi]^3 + Y \[Xi] + Z", Expand[(P3 /. r -> \[Xi] - a2/(3 a3)) - (a3 \[Xi]^3 + Y \[Xi] + Z)]],
  chequeo["7.16  Y", Y - (6 m^2 \[Gamma] (m^2 M - En q Qe) - (En^2 - m^2)^2)/(3 m^2 \[Gamma])],
  chequeo["7.17  Z", Z - (27 m^4 \[Gamma]^2 (q^2 Qe^2 - m^2 Q^2) - 18 m^2 \[Gamma] (En^2 - m^2) (m^2 M - En q Qe) + 2 (En^2 - m^2)^3)/(27 m^4 \[Gamma]^2)]}]''')
F("r = ξ − a₂/(3a₃):   P₃ = a₃ξ³ + Yξ + Z,   Y = a₁ − a₂²/(3a₃),   Z = a₀ − a₂a₁/(3a₃) + 2a₂³/(27a₃²)        (7.14–7.15)")
F("Y = [6m²γ(m²M − EqQ_e) − (E² − m²)²]/(3m²γ),   Z = [27m⁴γ²(q²Q_e² − m²Q²) − 18m²γ(E² − m²)(m²M − EqQ_e) + 2(E² − m²)³]/(27m⁴γ²)        (7.16–7.17)")
I(r'''kW = (4/a3)^(1/3);
g2 = -Y kW; g3 = -Z;
Column[{chequeo["7.18  a3 (k x)^3 + Y k x + Z = 4x^3 - g2 x - g3", Expand[a3 (kW x)^3 + Y kW x + Z - (4 x^3 - g2 x - g3)]],
  chequeo["7.20  g2", g2 + (6 m^2 \[Gamma] (m^2 M - En q Qe) - (En^2 - m^2)^2)/(3 m^2 \[Gamma]) (4/(m^2 \[Gamma]))^(1/3)],
  chequeo["7.21  g3", g3 - (18 m^2 \[Gamma] (En^2 - m^2) (m^2 M - En q Qe) - 27 m^4 \[Gamma]^2 (q^2 Qe^2 - m^2 Q^2) - 2 (En^2 - m^2)^3)/(27 m^4 \[Gamma]^2)]}]''')
F("(dx/ds)² = 4x³ − g₂x − g₃,   g₂ = −Yk,   g₃ = −Z,   k = (4/m²γ)^{1/3}        (7.18–7.21)")
X("Ésa es, por definición, la ecuación de la función ℘ de Weierstrass. Deshaciendo los cambios:")
F("r(ε) = k ℘((ε − ε₀)/k; g₂, g₃) − a₂/(3a₃) = (4/m²γ)^{1/3} ℘((m²γ/4)^{1/3}(ε − ε₀); g₂, g₃) − (E² − m²)/(3m²γ)        (7.22–7.24)")
SS("Comprobación numérica con `WeierstrassP` (E = 0.6)")
X("Mathematica tiene implementada la función ℘ como `WeierstrassP[u, {g2, g3}]`. Se comprueba que "
  "r(ε) satisface (dr/dε)² = P₃(r) en varios puntos:")
I(r'''par06 = Join[par, {En -> 3/5}];
{kN, g2N, g3N, shN} = N[{kW, g2, g3, a2/(3 a3)} /. par06, 30];
rW[e_] := kN WeierstrassP[e/kN, {g2N, g3N}] - shN;
P3N[y_] = P3 /. par06 /. r -> y;
resW = Table[Chop[(D[rW[e], e]^2 - P3N[rW[e]]) /. e -> e0, 10^-15], {e0, {0.7, 1.3, 2.1, 3.4}}]''')
I(r'''chequeo["7.24: (dr/d\[Epsilon])^2 = P3(r) con WeierstrassP", Max@Abs[resW] < 10^-10]''')
X("**(extra) Las dos ramas.** En el eje real, ℘ ≥ e₁ (la mayor raíz de 4x³ − g₂x − g₃), así que "
  "7.24 describe la rama de **dispersión** r ≥ r₃. Trasladando el argumento en el semiperíodo "
  "imaginario ω₃ (`WeierstrassHalfPeriods`), ℘(u + ω₃) es real y oscila entre e₃ y e₂: es la órbita "
  "**acotada** r₁ ≤ r ≤ r₂. Una misma función elíptica describe las dos ramas.")
I(r'''{w1, w3} = WeierstrassHalfPeriods[{g2N, g3N}];
rWb[e_] := Re[kN WeierstrassP[e/kN + w3, {g2N, g3N}] - shN];
raices06 = Sort[y /. NSolve[P3N[y] == 0, y]];
{N[{w1, w3}, 8], raices06}''')
I(r'''Plot[{rW[e], rWb[e]}, {e, 0.05, 4 kN Re[w1]}, Frame -> True, PlotRange -> {0, 25},
  PlotStyle -> {Directive[cCosmo, AbsoluteThickness[2]], Directive[cEventos, AbsoluteThickness[2]]},
  FrameLabel -> {"\[Epsilon]", "r(\[Epsilon])"}, PlotLegends -> Placed[{"\[WeierstrassP](u): dispersi\[OAcute]n, r \[GreaterEqual] r3", "\[WeierstrassP](u + \[Omega]3): acotada, r1 \[LessEqual] r \[LessEqual] r2"}, {0.65, 0.8}],
  Epilog -> {Gray, Dashed, Line[{{0, #}, {100, #}}] & /@ raices06},
  PlotLabel -> "Ca\[IAcute]da radial (K = 0, E = 0.6) como funci\[OAcute]n de Weierstrass"]''')

# ======================================================================
S("4. Puntos de retorno y regímenes de energía (ecs. 7.25–7.33, Fig. 7.1)")
X("Dividiendo el cúbico deprimido por a₃: ξ³ + Y'ξ + Z' = 0, con Y' = Y/a₃ y Z' = Z/a₃. Su "
  "discriminante Δ = −4Y'³ − 27Z'² decide: si Δ > 0 hay tres raíces reales, y si Δ < 0 hay una "
  "real y dos complejas.")
I(r'''Yp = Y/a3; Zp = Z/a3;
Xi = (2 (En^2 - m^2)^2 - 12 m^2 \[Gamma] (m^2 M - En q Qe))/3;
chi = 18 m^2 \[Gamma] (En^2 - m^2) (m^2 M - En q Qe) - 2 (En^2 - m^2)^3 - 27 m^4 \[Gamma]^2 (q^2 Qe^2 - m^2 Q^2);
Column[{chequeo["7.27  Y'", Yp - (6 m^2 \[Gamma] (m^2 M - En q Qe) - (En^2 - m^2)^2)/(3 m^4 \[Gamma]^2)],
  chequeo["7.28  Z'", Zp - (27 m^4 \[Gamma]^2 (q^2 Qe^2 - m^2 Q^2) - 18 m^2 \[Gamma] (En^2 - m^2) (m^2 M - En q Qe) + 2 (En^2 - m^2)^3)/(27 m^6 \[Gamma]^3)],
  chequeo["7.30  -Y'/3 = \[CapitalXi]/(6 m^4 \[Gamma]^2)", -Yp/3 - Xi/(6 m^4 \[Gamma]^2)],
  chequeo["7.30  Z' = -\[Chi]/(27 m^6 \[Gamma]^3)", Zp + chi/(27 m^6 \[Gamma]^3)]}]''')
X("Con esas dos relaciones (Y' = −Ξ/(2m⁴γ²) y Z' = −χ/(27m⁶γ³)), el argumento del arccos de la "
  "fórmula trigonométrica (7.29) se simplifica a √6 χ/(9Ξ^{3/2}). Se comprueba escribiendo Ξ como "
  "un símbolo positivo `X` (en el régimen de tres raíces, Y' < 0 y Ξ > 0):")
I(r'''chequeo["7.30  (3Z'/2Y') Sqrt[-3/Y'] = Sqrt[6] \[Chi]/(9 \[CapitalXi]^(3/2))",
  Simplify[(3 z/(2 y) Sqrt[-3/y] /. {y -> -X/(2 m^4 \[Gamma]^2), z -> -c/(27 m^6 \[Gamma]^3)}) - Sqrt[6] c/(9 X^(3/2)), X > 0 && m > 0 && \[Gamma] > 0]]''')
F("ξ_k = 2√(−Y'/3) cos[ ⅓ arccos( (3Z'/2Y')√(−3/Y') ) − 2πk/3 ],   k = 0, 1, 2        (7.29)")
F("r_k = (2/m²γ) √(Ξ/6) cos[ ⅓ arccos( √6 χ/(9Ξ^{3/2}) ) − 2πk/3 ] − (E² − m²)/(3m²γ)        (7.33)")
I(r'''rk[e_, k_] := (2/(m^2 \[Gamma])) Sqrt[Xi/6] Cos[ArcCos[Sqrt[6] chi/(9 Xi^(3/2))]/3 - 2 Pi k/3] - (En^2 - m^2)/(3 m^2 \[Gamma]) /. par /. En -> e;
Table[{e, Sort@N@Table[rk[e, k], {k, 0, 2}], Sort[r /. NSolve[(P3 /. par /. En -> e) == 0, r]]}, {e, {3/10, 6/10}}] // Grid''')
I(r'''chequeo["7.33 = ra\[IAcute]ces de NSolve (E = 0.3 y 0.6)", Max@Table[Abs[Sort@N@Table[rk[e, k], {k, 0, 2}] - Sort[r /. NSolve[(P3 /. par /. En -> e) == 0, r]]], {e, {3/10, 6/10}}] < 10^-10]''')
SS("Las energías críticas E₁ y E₂")
X("`Discriminant[P3, r]` es el discriminante del cúbico (proporcional a Δ). Sus ceros en E son "
  "las energías donde dos raíces chocan:")
I(r'''discE[e_?NumericQ] := Discriminant[P3 /. par /. En -> e, r];
{E1, E2} = {e /. FindRoot[discE[e] == 0, {e, 0.66}, WorkingPrecision -> 30], e /. FindRoot[discE[e] == 0, {e, 1.24}, WorkingPrecision -> 30]};
{N[{E1, E2}, 8], N[r /. NSolve[(P3 /. par /. En -> E1) == 0, r], 8], N[r /. NSolve[(P3 /. par /. En -> E2) == 0, r], 8]}''')
X("• **E < E₁ = 0.662166:** tres raíces reales positivas, r₁ < r₂ < r₃. Hay una órbita acotada "
  "r ∈ [r₁, r₂] (r₁ < r₋ y r₂ > r₊: cruza los dos horizontes) y una de dispersión r ≥ r₃, "
  "separadas por la zona prohibida (r₂, r₃).")
X("• **E = E₁:** r₂ y r₃ chocan en r_U, el máximo del potencial (sección 5).")
X("• **E₁ < E < E₂ = 1.244583:** sobrevive una sola raíz real, muy cerca de r₋ (caída directa).")
X("• **E = E₂:** el par complejo vuelve a ser real, pero en r ≈ −5.67 < 0: no es físico.")
I(r'''fig71 = Plot[Evaluate[Table[P3 /. par /. En -> e, {e, {3/10, 6/10, E1, E2}}]], {r, 0, 20}, Frame -> True, PlotRange -> {-50, 600},
   PlotStyle -> {Directive[cCosmo, AbsoluteThickness[2]], Directive[cEventos, AbsoluteThickness[2]], Directive[Black, Dashed, AbsoluteThickness[2]], Directive[Darker@Green, AbsoluteThickness[2]]},
   FrameLabel -> {"r", "\!\(\*SubscriptBox[\(P\), \(3\)]\)(r)"},
   PlotLegends -> Placed[{"E = 0.3", "E = 0.6", Row[{"E1 = ", NumberForm[N[E1], 4]}], Row[{"E2 = ", NumberForm[N[E2], 5]}]}, {0.2, 0.75}],
   Epilog -> {Gray, Line[{{0, 0}, {20, 0}}], Dotted, Line[{{#, -50}, {#, 600}}] & /@ {rmN, rpN, rppN}},
   PlotLabel -> "Figura 7.1: polinomio radial P3(r) para K = 0"]''')

# ======================================================================
S("5. Potencial efectivo para K = 0 (ecs. 7.34–7.35, Fig. 7.2)")
I(r'''V0[y_] := q Qe/y + m Sqrt[Bfun[y]];
ver["\!\(\*SubscriptBox[\(V\), \(+\)]\)"[r] == V0[r]]''')
F("V₊(r) = qQ_e/r + m √(1 − 2M/r + Q²/r² − γr)        (7.34)")
X("Condición de extremo dV₊/dr = 0: −qQ_e/r² + mB'/(2√B) = 0. Se pasa la raíz a un lado y se eleva "
  "al cuadrado: m²(B'r³)² = 4q²Q_e²(r²B). El resultado es un polinomio de grado 6:")
I(r'''sext = \[Gamma]^2 m^2 r^6 - 4 M m^2 \[Gamma] r^4 + 4 \[Gamma] (Q^2 m^2 + q^2 Qe^2) r^3 + 4 (M^2 m^2 - q^2 Qe^2) r^2 + 8 M (q^2 Qe^2 - m^2 Q^2) r + 4 Q^2 (Q^2 m^2 - q^2 Qe^2);
chequeo["7.35  m^2 (B' r^3)^2 - 4 q^2Qe^2 r^2 B = s\[EAcute]ptica de la tesina", Expand[m^2 (D[Bfun[r], r] r^3)^2 - 4 q^2 Qe^2 r^2 Bfun[r]] - sext]''')
F("γ²m²r⁶ − 4Mm²γr⁴ + 4γ(Q²m² + q²Q_e²)r³ + 4(M²m² − q²Q_e²)r² + 8M(q²Q_e² − m²Q²)r + 4Q²(Q²m² − q²Q_e²) = 0        (7.35)")
X("Al elevar al cuadrado aparecen **raíces espurias**: las que cumplen −qQ_e/r² − mB'/(2√B) = 0. "
  "Se resuelve la séxtica y se conservan las raíces reales en la zona física (r₊, r₊₊) que anulan "
  "dV₊/dr:")
I(r'''raicesSext = r /. NSolve[(sext /. par) == 0, r, Reals, WorkingPrecision -> 30];
dV0[y_] = D[V0[y], y] /. par;
Table[{N[s, 8], If[rpN < s < rppN, N[dV0[s], 3], "fuera de (r+, r++)"]}, {s, raicesSext}] // Grid''')
I(r'''rU0 = SelectFirst[raicesSext, rpN < # < rppN && Abs[dV0[#]] < 10^-20 &];
{N[rU0, 8], N[V0[rU0] /. par, 8], N[D[V0[y], {y, 2}] /. par /. y -> rU0, 4]}''')
I(r'''chequeo["r_U = 5.416879, V+(r_U) = 0.662166 = E1, V+''(r_U) < 0 (m\[AAcute]ximo)",
  Abs[rU0 - 5.416879] < 10^-6 && Abs[(V0[rU0] /. par) - 0.662166] < 10^-6 && Abs[(V0[rU0] /. par) - E1] < 10^-20 && (D[V0[y], {y, 2}] /. par /. y -> rU0) < 0]''')
N("V₊(r_U) coincide con E₁ (el cero del discriminante) a 20 cifras. No es casualidad: el máximo "
  "del potencial es exactamente la energía en que dos puntos de retorno chocan (raíz doble de P₃).")
I(r'''fig72 = Plot[V0[y] /. par, {y, rpN, 16}, Frame -> True, PlotRange -> {0.2, 0.8},
   PlotStyle -> Directive[Black, AbsoluteThickness[2]], FrameLabel -> {"r", "\!\(\*SubscriptBox[\(V\), \(+\)]\)(r)"},
   Epilog -> {Gray, Line[{{rpN, 0.2}, {rpN, 0.8}}], cEventos, Dashed, Line[{{rU0, 0.2}, {rU0, 0.8}}], Line[{{0, V0[rU0] /. par}, {16, V0[rU0] /. par}}],
     cCosmo, Line[{{0, 0.6}, {16, 0.6}}], Black, Text["E = 0.6", {14, 0.62}],
     Text[Row[{"r_U = ", NumberForm[N[rU0], 5]}], {rU0 + 1.8, 0.25}]},
   PlotLabel -> "Figura 7.2: potencial efectivo para la ca\[IAcute]da radial pura (K = 0)"]''')

# ======================================================================
S("6. Caso general m ≠ 0, K ≠ 0 (ec. 7.36, Fig. 7.3)")
I(r'''Veff[y_] := q Qe/y + Sqrt[Bfun[y] (m^2 + K^2/y^2)];
parK = Join[par, {K -> 4, J -> 3}];
ver["\!\(\*SubscriptBox[\(V\), \(eff\)]\)"[r] == Veff[r]]''')
F("V_eff(r) = qQ_e/r + √( B(r)(m² + K²/r²) )        (7.36)")
X("**La barrera, en forma exacta.** En r_U y con E = E_U, P₅ tiene una **raíz doble**: "
  "P₅(r_U) = 0 y P₅'(r_U) = 0. `FindRoot` resuelve las dos ecuaciones juntas, en (r, E), con 40 "
  "cifras. Esta precisión hace falta para las órbitas casi críticas de la Fig. 7.6.")
I(r'''P5K = P5tes /. parK;
solU = FindRoot[{P5K == 0, D[P5K, r] == 0}, {{r, 3}, {En, 0.92}}, WorkingPrecision -> 40];
{rU, EU} = {r, En} /. solU;
N[{rU, EU}, 10]''')
I(r'''chequeo["r_U = 3.0012, E_U = 0.9207 = V_eff(r_U), m\[AAcute]ximo", Abs[rU - 3.001249] < 10^-6 && Abs[EU - 0.920708] < 10^-6 &&
   Abs[(Veff[rU] /. parK) - EU] < 10^-30 && (D[Veff[y], {y, 2}] /. parK /. y -> rU) < 0]''')
X("Puntos de retorno para E = 0.85 (los de la Fig. 3.1). La función `raicesP5[e]` devuelve las "
  "raíces reales de P₅ con 40 cifras:")
I(r'''raicesP5[e_] := Sort@Select[r /. NSolve[(P5K /. En -> SetPrecision[e, 40]) == 0, r, WorkingPrecision -> 35], Im[#] == 0 &];
N[raicesP5[85/100], 8]''')
I(r'''{rr1, rr2} = raicesP5[85/100][[2 ;; 3]];
fig73 = Plot[Veff[y] /. parK, {y, rpN, rppN}, Frame -> True, PlotRange -> {0.3, 1.05},
   PlotStyle -> Directive[Black, AbsoluteThickness[2]], FrameLabel -> {"r", "\!\(\*SubscriptBox[\(V\), \(+\)]\)(r)"},
   Epilog -> {Gray, Line[{{rpN, 0.3}, {rpN, 1.05}}], Line[{{rppN, 0.3}, {rppN, 1.05}}],
     cCosmo, Dashed, Line[{{rpN, 0.85}, {rppN, 0.85}}], PointSize[0.015], Point[{{rr1, 0.85}, {rr2, 0.85}}],
     cEventos, Point[{rU, EU}], Black, Text["r1", {rr1, 0.82}], Text["r2", {rr2, 0.82}], Text["r_U", {rU, EU + 0.04}]},
   PlotLabel -> "Figura 7.3: potencial efectivo generalizado (K = 4)"]''')
SS("Clasificación de las órbitas")
X("Al comparar E con E_U cambia el número de raíces reales en la zona física. Se listan las raíces "
  "reales de P₅ en los cuatro regímenes de la Fig. 7.4:")
I(r'''regimenes = {{"(a)/(b) E = 0.8 < E_U", 4/5}, {"(c) E = E_U - 10^-6", EU - 10^-6}, {"(d) E = 0.95 > E_U", 95/100}};
Grid[Prepend[{#1, N[raicesP5[#2], 7]} & @@@ regimenes, {"r\[EAcute]gimen", "ra\[IAcute]ces reales de P5"}], Frame -> All, Alignment -> Left]''')
X("• **(a) Rebote/ligada** (rama interior, E < E_U): oscila entre las dos raíces menores, "
  "e_a ≈ 0.397 y e_b ≈ 2.185, y atraviesa r₊ (y también r₋, porque e_a < r₋).")
X("• **(b) Dispersión/flyby** (rama exterior): llega desde r₊₊, rebota en e_c ≈ 5.678 y vuelve.")
X("• **(c) Marginal:** con E → E_U, e_b y e_c chocan en r_U (órbita circular inestable).")
X("• **(d) Captura** (E > E_U): P₅ > 0 en todo (r₊, r₊₊), así que no hay punto de retorno ahí.")
N("En (a), después de cruzar r₊ hacia adentro y rebotar, la partícula sale por un r₊ de **otra** "
  "región exterior del espaciotiempo extendido (como en Reissner-Nordström). La periodicidad en λ "
  "es la de r(λ); no significa que vuelva al mismo universo exterior.")

# ======================================================================
S("7. Solución cerrada λ(r) con Lauricella (ecs. 7.44–7.57)")
X("Con P₅ = a₅ ∏(r − e_i) y la sustitución afín ϱ = e₁ + (r − e₁)s, cada factor con i ≥ 2 queda "
  "−(e_i − e₁)(1 − x_i s). Se comprueba el paso algebraico de 7.47 y el producto 7.49 (4 signos "
  "menos dan (−1)⁴ = 1):")
I(r'''xr[i_] := (r - e[1])/(e[i] - e[1]);
Column[{chequeo["7.47  \[Rho] - e_i = -(e_i - e_1)(1 - x_i s)", Table[(e[1] + (r - e[1]) s - e[i]) + (e[i] - e[1]) (1 - xr[i] s), {i, 2, 5}]],
  chequeo["7.49  \[CapitalPi](\[Rho] - e_i) = (r - e1) \[CapitalPi](e_i - e1) s \[CapitalPi](1 - x_i s)",
   Expand[Together[Product[e[1] + (r - e[1]) s - e[i], {i, 1, 5}] - (r - e[1]) Product[e[i] - e[1], {i, 2, 5}] s Product[1 - xr[i] s, {i, 2, 5}]]]]}]''')
F("∏_{i=1}^{5}(ϱ − e_i) = (r − e₁) ∏_{i=2}^{5}(e_i − e₁) · s · ∏_{i=2}^{5}(1 − x_i s),    x_i = (r − e₁)/(e_i − e₁)        (7.46–7.49)")
F("dϱ/√∏(ϱ − e_i) = √[(r − e₁)/∏(e_i − e₁)] s^{−1/2} ∏(1 − x_i s)^{−1/2} ds        (7.51)")
X("Comparando con la representación de Euler (7.53) se identifican a = 1/2, c = 3/2 y b_i = 1/2. "
  "El prefactor es Γ(3/2)/(Γ(1/2)Γ(1)) = 1/2:")
I(r'''{Gamma[3/2]/(Gamma[1/2] Gamma[1]), chequeo["7.54  \[CapitalGamma](3/2)/(\[CapitalGamma](1/2)\[CapitalGamma](1)) = 1/2", Gamma[3/2]/(Gamma[1/2] Gamma[1]) - 1/2]}''')
F("λ(r) − λ(e₁) = (2/√(m²γ)) √[(r − e₁)/∏_{i=2}^{5}(e_i − e₁)] F_D⁽⁴⁾(½; ½,½,½,½; 3/2; x₂, x₃, x₄, x₅)        (7.57)")
X("`fD` es la misma implementación del Capítulo 6 (integral de Euler, ec. B.3). Se agrega `Quiet` "
  "para callar el aviso `Power::infy`, que aparece cuando el integrando es singular en un extremo; el "
  "valor no cambia. `lamLaur[e, e1, r]` "
  "evalúa 7.57 con las cinco raíces (reales y complejas) de P₅ para la energía e. El signo σ es el "
  "de la integral orientada ∫_{e₁}^{r}:")
I(r'''fD[a_, b_List, c_, x_List] := Gamma[c]/(Gamma[a] Gamma[c - a]) Quiet[NIntegrate[s^(a - 1) (1 - s)^(c - a - 1) Times @@ ((1 - x s)^-b), {s, 0, 1},
   WorkingPrecision -> 30, PrecisionGoal -> 18, MaxRecursion -> 30], Power::infy];
todasP5[e_] := r /. NSolve[(P5K /. En -> SetPrecision[e, 40]) == 0, r, WorkingPrecision -> 35];
lamLaur[e_, e1_, rr_?NumericQ] := Module[{otras = DeleteCases[todasP5[e], z_ /; Abs[z - e1] < 10^-25]},
   Sign[rr - e1] 2/Sqrt[m^2 \[Gamma] /. par] Sqrt[(rr - e1)/Times @@ (otras - e1)] fD[1/2, {1/2, 1/2, 1/2, 1/2}, 3/2, (rr - e1)/(otras - e1)]];
lamQuad[e_, e1_, rr_] := Quiet[NIntegrate[1/Sqrt[P5K /. En -> e /. r -> y], {y, e1, rr}, WorkingPrecision -> 30, PrecisionGoal -> 18], Power::infy];''')
X("Comprobación para E = 0.8 en las tres situaciones de la Fig. 7.4: rama exterior (e_c → 8), "
  "rama de rebote hacia adentro (e_b → 1, cruzando r₊) y **medio período completo** del rebote "
  "(e_b → e_a):")
I(r'''{ea8, eb8, ec8} = raicesP5[4/5];
casos = {{ec8, 8}, {eb8, 1}, {eb8, ea8}};
tabL = Table[{N[c[[1]], 6], N[c[[2]], 6], Chop@N[lamLaur[4/5, c[[1]], c[[2]]], 15], Chop@N[lamQuad[4/5, c[[1]], c[[2]]], 15]}, {c, casos}];
Grid[Prepend[tabL, {"e1", "r", "7.57 (Lauricella)", "cuadratura"}], Frame -> All]''')
I(r'''chequeo["7.57 = cuadratura en los tres casos (diferencia < 10^-14)", Max@Abs[Chop[tabL[[All, 3]] - tabL[[All, 4]]]] < 10^-14]''')
X("Así, el **período radial** de la órbita de rebote en tiempo de Mino es 2|λ(e_a)| = 2.0145. "
  "Es finito, aunque la órbita cruza dos horizontes.")

# ======================================================================
S("8. Figura 7.4 — r(λ) en los cuatro regímenes")
X("Para obtener r(λ) hay que invertir λ(r). Se hace de dos formas equivalentes: (i) `FindRoot` "
  "sobre la fórmula cerrada 7.57 y (ii) `NDSolve` de r'' = ½P₅'(r), la ecuación de segundo orden "
  "que resulta de derivar (r')² = P₅ y que no tiene ambigüedad de signo en los puntos de retorno. "
  "Primero se comparan las dos en la órbita (a):")
I(r'''orbita[e_, r0_, v0_, {l1_, l2_}] := First@NDSolve[{rr''[l] == (D[P5K /. En -> e, r] /. r -> rr[l])/2, rr[0] == r0, rr'[0] == v0,
     WhenEvent[rr[l] > rppN - 10^-3, "StopIntegration"]},
    rr, {l, l1, l2}, WorkingPrecision -> 30, AccuracyGoal -> 20, PrecisionGoal -> 20, MaxSteps -> Infinity];
solA = First@NDSolve[{rr''[l] == (D[P5K /. En -> 4/5, r] /. r -> rr[l])/2, rr[0] == eb8, rr'[0] == 0}, rr, {l, 0, 3 2.0145},
    WorkingPrecision -> 30, AccuracyGoal -> 20, PrecisionGoal -> 20, MaxSteps -> Infinity];
invLaur[lt_] := Re[rx] /. FindRoot[-lamLaur[4/5, eb8, rx] == lt, {rx, 3/2, 8/5}, WorkingPrecision -> 25];
Table[{lt, N[invLaur[lt], 12], N[rr[lt] /. solA, 12]}, {lt, {1/5, 1/2, 9/10}}] // Grid''')
I(r'''chequeo["inversi\[OAcute]n de 7.57 (FindRoot) = NDSolve de r'' = P5'/2 (diferencia < 10^-10)", Max@Table[Abs[invLaur[lt] - (rr[lt] /. solA)], {lt, {1/5, 1/2, 9/10}}] < 10^-10]''')
X("Las cuatro órbitas. (b) parte del punto de retorno e_c y se integra en las dos direcciones hasta "
  "r₊₊. (c) parte del punto de retorno interior, justo bajo r_U, y se queda mucho tiempo cerca de "
  "él. (d) parte cerca de r₊ con r' = +√P₅ y llega a r₊₊ sin retorno.")
I(r'''{eaC, ebC} = raicesP5[EU - 10^-6][[1 ;; 2]];
solB = orbita[4/5, ec8, 0, {-2, 2}];
solC = First@NDSolve[{rr''[l] == (D[P5K /. En -> EU - 10^-6, r] /. r -> rr[l])/2, rr[0] == ebC, rr'[0] == 0}, rr, {l, -6, 6},
    WorkingPrecision -> 30, AccuracyGoal -> 20, PrecisionGoal -> 20, MaxSteps -> Infinity];
r0D = rpN + 1/100;
solD = orbita[95/100, r0D, Sqrt[P5K /. En -> 95/100 /. r -> r0D], {0, 3}];
dom[s_] := (rr /. s)["Domain"][[1]];
N[{dom[solB], dom[solD]}, 6]''')
I(r'''panel[s_, {l1_, l2_}, tit_, col_] := Plot[rr[l] /. s, {l, l1, l2}, Frame -> True, PlotStyle -> Directive[col, AbsoluteThickness[2]],
   PlotRange -> All, FrameLabel -> {"\[Lambda]", "r(\[Lambda])"}, PlotLabel -> tit, ImageSize -> 360,
   Epilog -> {Gray, Dashed, Line[{{l1, #}, {l2, #}}] & /@ {rmN, rpN}, cEventos, Dotted, Line[{{l1, rU}, {l2, rU}}]}];
fig74 = GraphicsGrid[{{panel[solA, {0, 3 2.0145}, "(a) rebote/ligada, E = 0.8", cCosmo], panel[solB, dom[solB], "(b) dispersi\[OAcute]n, E = 0.8", Darker@Green]},
    {panel[solC, {-6, 6}, "(c) casi cr\[IAcute]tica, E = E_U - 10^-6", Black], panel[solD, dom[solD], "(d) captura, E = 0.95", cEventos]}}, ImageSize -> 800]''')
N("En (c) el tiempo que la partícula pasa cerca de r_U crece como log(1/δE): cada factor 100 en "
  "δE = E_U − E agrega un intervalo fijo de λ. En el límite E = E_U, la partícula se acerca a "
  "r_U asintóticamente y nunca lo alcanza en λ finito.")

# ======================================================================
S("9. Figura 7.5 — Órbitas proyectadas en el plano (x, y)")
X("Con φ(λ) en forma cerrada (ec. 6.12, Capítulo 6, con K = 4, J = 3 y λ₀ = 0) se proyecta "
  "(x, y) = (r cos φ, r sin φ). Como el movimiento es tridimensional (θ nuta), es una **proyección**. "
  "Las circunferencias marcan r₋, r₊, r₊₊ y r_U.")
I(r'''Jmod = Sqrt[K^2 + q^2 Qm^2]; xi0 = -q Qm J/Jmod^2; Amp = K Sqrt[Jmod^2 - J^2]/Jmod^2; alM = 1 - xi0; alP = 1 + xi0;
cont[k_, y_] := y + ArcTan[(k - 1) Sin[y] Cos[y]/(Cos[y]^2 + k Sin[y]^2)];
phiCl[l_] = (Sign[J + q Qm] cont[Sqrt[(alM + Amp)/(alM - Amp)], Jmod l/2] + Sign[J - q Qm] cont[Sqrt[(alP - Amp)/(alP + Amp)], Jmod l/2]) /. parK;
circ[rad_, col_] := {col, Dashed, Circle[{0, 0}, rad]};
proy[s_, {l1_, l2_}, tit_, col_, R_] := ParametricPlot[(rr[l] /. s) {Cos[phiCl[l]], Sin[phiCl[l]]}, {l, l1, l2}, PlotPoints -> 300,
   PlotStyle -> Directive[col, AbsoluteThickness[1.6]], PlotRange -> R, Frame -> True, Axes -> False, AspectRatio -> 1, ImageSize -> 360,
   PlotLabel -> tit, Epilog -> {circ[rmN, Gray], circ[rpN, Black], circ[rU, cEventos], circ[rppN, cCosmo]}];''')
I(r'''fig75 = GraphicsGrid[{{proy[solA, {0, 3 2.0145}, "(a) rebote/ligada", cCosmo, 2.6], proy[solB, dom[solB], "(b) dispersi\[OAcute]n", Darker@Green, 19]},
    {proy[solC, {-6, 6}, "(c) casi cr\[IAcute]tica", Black, 4], proy[solD, dom[solD], "(d) captura", cEventos, 19]}}, ImageSize -> 800]''')

# ======================================================================
S("10. Figura 7.6 — Órbitas OFK, OSK, COFK y COSK")
X("Nomenclatura: **OFK/OSK** son órbitas de primera/segunda especie (rama exterior/interior). Las "
  "OFK llegan desde r₊₊, rebotan en su punto de retorno exterior y vuelven. Las OSK parten de su "
  "punto de retorno interior r₁(E) < r_U y caen hacia r₊. **COFK/COSK** son sus límites críticos "
  "E → E_U, que se enrollan alrededor de la órbita circular inestable r_U.")
X("Energías: OFK y OSK con E = 0.70, 0.78, 0.83 y 0.86. COFK y COSK con E = E_U − ε, "
  "ε = 10⁻⁴, 10⁻⁶, 10⁻⁸ y 10⁻¹⁰. Como ε llega a 10⁻¹⁰, E_U con 40 cifras y `WorkingPrecision -> 30` "
  "son necesarios.")
I(r'''ofk[e_] := Module[{rt = raicesP5[e]}, orbita[e, Last[rt], 0, {-30, 30}]];
osk[e_] := Module[{rt = raicesP5[e], s},
   s = First@NDSolve[{rr''[l] == (D[P5K /. En -> e, r] /. r -> rr[l])/2, rr[0] == rt[[-2]], rr'[0] == 0, WhenEvent[rr[l] < rpN, "StopIntegration"]},
      rr, {l, 0, 30}, WorkingPrecision -> 30, AccuracyGoal -> 20, PrecisionGoal -> 20, MaxSteps -> Infinity]];
eneF = {70/100, 78/100, 83/100, 86/100}; epsC = {10^-4, 10^-6, 10^-8, 10^-10};
solsOFK = ofk /@ eneF; solsOSK = osk /@ eneF;
solsCOFK = ofk /@ (EU - epsC); solsCOSK = osk /@ (EU - epsC);
colores = {cCosmo, Darker@Green, Orange, cEventos};''')
I(r'''grupo[sols_, tit_, R_] := Show[Table[With[{d = dom[sols[[k]]]}, ParametricPlot[(rr[l] /. sols[[k]]) {Cos[phiCl[l]], Sin[phiCl[l]]}, {l, d[[1]], d[[2]]},
      PlotPoints -> 400, PlotStyle -> Directive[colores[[k]], AbsoluteThickness[1.4]]]], {k, 4}],
   PlotRange -> R, Frame -> True, Axes -> False, AspectRatio -> 1, ImageSize -> 380, PlotLabel -> tit,
   Epilog -> {circ[rmN, Gray], circ[rpN, Black], circ[rU, cEventos], circ[rppN, cCosmo]}];
fig76 = GraphicsGrid[{{grupo[solsOFK, "OFK: E = 0.70, 0.78, 0.83, 0.86", 19], grupo[solsOSK, "OSK: mismas energ\[IAcute]as", 3.5]},
    {grupo[solsCOFK, "COFK: E = E_U - \[Epsilon], \[Epsilon] = 10^-4 ... 10^-10", 8], grupo[solsCOSK, "COSK: E = E_U - \[Epsilon]", 3.5]}}, ImageSize -> 800]''')
X("Comprobación cuantitativa del enrollamiento: la órbita COFK es simétrica respecto de su punto de "
  "retorno (λ = 0), así que el intervalo que pasa entre r_U y r_U + 0.1 es 2λ*, con r(λ*) = r_U + 0.1. "
  "Ese intervalo crece **linealmente en log(1/ε)**. Es la firma de una raíz doble: cerca de r_U, "
  "P₅ ≈ ½P₅''(r_U)(r − r_U)², y la integral ∫dr/√P₅ diverge logarítmicamente.")
I(r'''tCerca[s_] := 2 l /. FindRoot[(rr[l] /. s) == rU + 1/10, {l, dom[s][[2]] - 2/5}, WorkingPrecision -> 25];
tC = tCerca /@ solsCOFK;
{N[tC, 5], N[Differences[tC], 5], N[Log[100]/Sqrt[(D[P5K, {r, 2}] /. En -> EU /. r -> rU)/2], 5]}''')
X("Los incrementos de Δλ entre valores de ε separados por un factor 100 son prácticamente iguales, "
  "y coinciden con la predicción ln(100)/√(P₅''(r_U)/2) del límite cuadrático. La distancia mínima a "
  "r_U escala como √ε, y cada tramo (entrada y salida) aporta ½ ln(100)/√(P₅''/2).")

# ======================================================================
S("11. Resumen")
I(r'''Grid[Prepend[{Style[#1, Gray], Style[#2, 15]} & @@@ {
    {"7.5", ver[("dr/d\[Lambda]")^2 == "\!\(\*SubscriptBox[\(P\), \(5\)]\)"[r]]},
    {"7.10", ver["\!\(\*SubscriptBox[\(P\), \(3\)]\)"[r] == P3]},
    {"7.21", ver[{"g2" == Simplify[g2], "g3" == Simplify[g3]}]},
    {"7.24", "r(\[Epsilon]) = (4/m^2\[Gamma])^(1/3) \[WeierstrassP]((m^2\[Gamma]/4)^(1/3)(\[Epsilon] - \[Epsilon]0); g2, g3) - (E^2 - m^2)/(3m^2\[Gamma])"},
    {"7.33", "r_k = (2/m^2\[Gamma]) Sqrt[\[CapitalXi]/6] cos[(1/3) arccos(Sqrt[6]\[Chi]/(9\[CapitalXi]^(3/2))) - 2\[Pi]k/3] - (E^2 - m^2)/(3m^2\[Gamma])"},
    {"7.35", Row[{"r_U = ", NumberForm[N[rU0], 7], ",  E1 = V+(r_U) = ", NumberForm[N[E1], 7]}]},
    {"7.36", Row[{"K = 4:  r_U = ", NumberForm[N[rU], 7], ",  E_U = ", NumberForm[N[EU], 7]}]},
    {"7.57", "\[Lambda](r) - \[Lambda](e1) = (2/Sqrt[m^2\[Gamma]]) Sqrt[(r - e1)/\[CapitalPi](e_i - e1)] F_D^(4)(1/2; 1/2,1/2,1/2,1/2; 3/2; x2..x5)"}},
   {Style["Ec.", Bold], Style["Resultado obtenido", Bold]}],
 Alignment -> Left, Frame -> All, FrameStyle -> LightGray, Spacings -> {2, 1}]''')
X("**Conclusión:** para K = 0 la caída radial se reduce exactamente a una función ℘ de "
  "Weierstrass. Se comprobó con `WeierstrassP` (el semiperíodo ω₃ da la rama acotada), y las "
  "raíces trigonométricas 7.33 y las energías críticas E₁ = 0.662166 (= V₊(r_U)) y E₂ = 1.244583 "
  "coinciden con el cálculo numérico. Para K = 4, la barrera exacta (raíz doble de P₅) está en "
  "r_U = 3.001249, con E_U = 0.920708. La solución cerrada 7.57 coincide con la cuadratura a "
  "10⁻¹⁴, y su inversión coincide con la integración de r'' = ½P₅'. Las Figs. 7.4–7.6 se "
  "reconstruyen con esas órbitas. No se encontraron errores en las fórmulas del capítulo.")

nb.escribir(AQUI / "Capitulo7_Completo.nb")
