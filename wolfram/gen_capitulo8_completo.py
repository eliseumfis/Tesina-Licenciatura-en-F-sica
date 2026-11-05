#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo8_Completo.nb: cuaderno comentado (estilo "Clase 1A
comentada") del Capitulo 8 de la tesina (Observables y pruebas astrofisicas),
ecs. 8.1-8.70 y Figs. 8.1-8.5. Verificado antes en python/verificacion_capitulo8_completo.py."""
import pathlib
from nbgen import Cuaderno

AQUI = pathlib.Path(__file__).resolve().parent
nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Capítulo 8 — Observables y pruebas astrofísicas")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico "
   "rodeado por quintaesencia» · Respaldo de las ecuaciones 8.1–8.70 y Figuras 8.1–8.5")
X("Idea del capítulo: las fórmulas exactas de los Capítulos 5–7 se traducen a dos pruebas "
  "astrofísicas clásicas, generalizadas para incluir la carga q de la partícula (en la línea de "
  "Cárdenas et al. 2021):")
X("• **Precesión del periastro** de órbitas casi circulares, a partir de las frecuencias "
  "epicíclicas Ω_φ y Ω_r. La quintaesencia acota las órbitas estables a una **ventana** entre dos "
  "radios inestables.")
X("• **Deflexión de una partícula ultrarrelativista** (m → 0). La ecuación de órbita es cuártica en "
  "r; sus raíces salen en forma cerrada (Ferrari + Cardano) y el ángulo de deflexión se escribe con "
  "la integral elíptica incompleta de primera especie F(ψ, k).")
X("Restricción del capítulo: **Q_m = 0**, sin carga magnética de fondo. Entonces el cono "
  "invariante es el plano ecuatorial para cualquier q, y Q ≡ Q_e. Parámetros: M = 1, Q = 0.3, "
  "γ = 0.001. Con los valores por defecto de la tesina (γ = 0.05) no existen órbitas circulares "
  "estables.")
X("Cada resultado se compara con la ecuación impresa en la tesina usando `chequeo[...]`, que "
  "responde ✔ si la diferencia simplifica a cero. Las mismas identidades se verificaron antes en "
  "Python (python/verificacion_capitulo8_completo.py).")

# ======================================================================
S("0. Preparación")
I(r'''ClearAll["Global`*"]''')
I(r'''$Assumptions = {r > 0, u > 0, M > 0, Q > 0, \[Gamma] > 0, m > 0, J > 0, En > 0, b > 0, q \[Element] Reals, r0 > 0};''')
I(r'''chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]''')
I(r'''vis = {En -> "E", calE -> "\[ScriptCapitalE]", calT -> "\[ScriptCapitalT]", calG -> "\[ScriptCapitalG]"};
ver[expr_] := TraditionalForm[expr /. vis]''')
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 620};
SetOptions[#, Sequence @@ estilo, GridLines -> None] & /@ {Plot, ListPlot, ListLinePlot, ParametricPlot, LogLinearPlot};
cEventos = RGBColor[0.85, 0.1, 0.1]; cCosmo = RGBColor[0.1, 0.25, 0.85];
coloresQ = {RGBColor[0.1, 0.25, 0.85], RGBColor[0.35, 0.6, 0.95], Black, RGBColor[0.95, 0.55, 0.2], RGBColor[0.85, 0.1, 0.1]};
par8 = {M -> 1, Q -> 3/10, \[Gamma] -> 1/1000, m -> 1};
Bfun[y_] := 1 - 2 M/y + Q^2/y^2 - \[Gamma] y;''')
N("En este capítulo hay dos \"E\" distintas: la energía de la partícula (`En` en el código) y el "
  "coeficiente 𝓔 del cuártico deprimido (`calE`). Lo mismo con 𝒯 (`calT`) y 𝒢 (`calG`).")

# ======================================================================
S("1. Restricción Q_m = 0: movimiento ecuatorial (ec. 8.1)")
X("Con Q_m = 0, el cono invariante del Capítulo 4 es cos θ_c = −qQ_m/𝒥 = 0, o sea θ_c = π/2 para "
  "cualquier q. En el plano ecuatorial (J = K, ξ = 0), la ec. 6.1 da directamente:")
I(r'''dphidl[x_] := (J + q Qm x)/(1 - x^2);
chequeo["8.1  d\[Phi]/d\[Lambda] = J  (Qm = 0, \[Xi] = cos\[Theta] = 0)", (dphidl[x] /. Qm -> 0 /. x -> 0) - J]''')
F("dφ/dλ = J        (8.1)")
X("Con Q_m = 0 también ξ₀ = −qQ_mJ/𝒥² = 0, y con K = J la amplitud A = K√(𝒥² − J²)/𝒥² se anula: "
  "θ queda fijo en π/2.")

# ======================================================================
S("2. Órbitas ecuatoriales casi circulares (ecs. 8.2–8.5)")
I(r'''Rfun[y_] := (En - q Q/y)^2 - Bfun[y] (m^2 + J^2/y^2);
ver[OverDot[r]^2 == Rfun[r]]''')
F("ṙ² = R(r) = (E − qQ/r)² − B(r)(m² + J²/r²)        (8.2)")
X("Una órbita circular de radio r₀ necesita **R(r₀) = 0** (punto de retorno) y **R'(r₀) = 0** "
  "(que siga ahí). Para la estabilidad: de r̈ = ½R'(r), una perturbación δr cumple "
  "δr̈ = ½R''(r₀) δr. Es una oscilación si **R''(r₀) < 0** y un crecimiento exponencial si R'' > 0.")
F("R(r₀) = 0,   R'(r₀) = 0;    estable si R''(r₀) < 0        (8.3)")
I(r'''R2tes = 2 (2 M m^2 - 2 En q Q + \[Gamma] J^2)/r^3 + 6 (q^2 Q^2 - J^2 - Q^2 m^2)/r^4 + 24 M J^2/r^5 - 20 Q^2 J^2/r^6;
chequeo["8.5  R''(r)", D[Rfun[r], {r, 2}] - R2tes]''')
F("R''(r₀) = 2(2Mm² − 2EqQ + γJ²)/r₀³ + 6(q²Q² − J² − Q²m²)/r₀⁴ + 24MJ²/r₀⁵ − 20Q²J²/r₀⁶        (8.5)")
X("Por qué 8.5 es tan corta: al expandir R(r) en potencias de 1/r, el término γm²r de la "
  "quintaesencia es lineal y su segunda derivada se anula:")
I(r'''Collect[Expand[Rfun[r]], r]''')
SS("Ejemplo numérico de la tesina (q = 0, J = 3.6)")
X("Las órbitas circulares son los extremos del potencial V₊(r) = qQ/r + √(B(m² + J²/r²)) (ec. "
  "3.21). Se buscan los cambios de signo de V₊' en una grilla y se refinan con `FindRoot`:")
I(r'''Vp[y_] := q Q/y + Sqrt[Bfun[y] (m^2 + J^2/y^2)];
dVf = Function[{yy, qq, jj}, Evaluate[D[Vp[y], y] /. par8 /. {y -> yy, q -> qq, J -> jj}]];
circulares[qq_, jj_] := Module[{g = Table[{s, dVf[s, qq, jj]}, {s, 2.2, 80., 0.1}]},
   Table[s /. FindRoot[dVf[s, qq, jj] == 0, {s, g[[i, 1]], g[[i + 1, 1]]}], {i, Select[Range[Length[g] - 1], g[[#, 2]] g[[# + 1, 2]] < 0 &]}]];
r0s = circulares[0, 18/5];
tabCirc = Table[With[{E0 = Vp[s] /. par8 /. {q -> 0, J -> 18/5}}, {s, E0, R2tes /. par8 /. {q -> 0, J -> 18/5, En -> E0, r -> s}}], {s, r0s}];
Grid[Prepend[tabCirc, {"r0", "E0 = V+(r0)", "R''(r0)"}], Frame -> All]''')
I(r'''chequeo["r0 = 4.45, 9.16, 36.92 y s\[OAcute]lo la intermedia estable, R'' = -1.10\[Times]10^-3",
  Max@Abs[Round[r0s, 0.01] - {4.45, 9.16, 36.92}] < 10^-9 && Sign[tabCirc[[All, 3]]] == {1, -1, 1} && Abs[tabCirc[[2, 3]] + 1.10 10^-3] < 10^-5]''')
SS("Figura 8.2 — potencial efectivo y ventana de estabilidad")
I(r'''fig82 = Plot[Vp[y] /. par8 /. {q -> 0, J -> 18/5}, {y, 3, 60}, Frame -> True, PlotRange -> {0.935, 0.97},
   PlotStyle -> Directive[Black, AbsoluteThickness[2]], FrameLabel -> {"r", "\!\(\*SubscriptBox[\(V\), \(+\)]\)(r)"},
   Prolog -> {Opacity[0.12], cCosmo, Rectangle[{r0s[[1]], 0.935}, {r0s[[3]], 0.97}]},
   Epilog -> {PointSize[0.015], cEventos, Point[{r0s[[1]], tabCirc[[1, 2]]}], Point[{r0s[[3]], tabCirc[[3, 2]]}],
     cCosmo, Point[{r0s[[2]], tabCirc[[2, 2]]}]},
   PlotLabel -> "Figura 8.2: V+(r), q = 0, J = 3.6 (rojo: inestables, azul: estable)"]''')
N("A diferencia de Schwarzschild, donde toda órbita circular con r₀ > 6M es estable, aquí el "
  "término −γr hace que V₊ vuelva a bajar para r grande. Aparece un **segundo máximo** (r₀ = 36.92), "
  "y la región estable queda acotada por los dos lados (Kiselev 2003, Cárdenas et al. 2021).")

# ======================================================================
S("3. Frecuencias epicíclicas (ec. 8.4, Fig. 8.1)")
X("Respecto del tiempo coordenado t: Ω_φ = φ̇/ṫ, con φ̇ = J/r² y ṫ = (E − qQ/r)/B. La frecuencia "
  "radial en tiempo propio es ω = √(−R''/2) (de δr̈ = ½R''δr), y se pasa a t dividiendo por ṫ:")
F("Ω_φ = J B(r₀) / [r₀²(E₀ − qQ/r₀)],    Ω_r = [B(r₀)/(E₀ − qQ/r₀)] √(−½R''(r₀))        (8.4)")
I(r'''Ophi[r0_, E0_] := J Bfun[r0]/(r0^2 (E0 - q Q/r0));
Orad[r0_, E0_] := Bfun[r0]/(E0 - q Q/r0) Sqrt[-(R2tes /. {r -> r0, En -> E0})/2];
estable[qq_, jj_] := Module[{c = circulares[qq, jj], s},
   s = Select[c, ((R2tes /. par8 /. {q -> qq, J -> jj, En -> (Vp[#] /. par8 /. {q -> qq, J -> jj}), r -> #}) < 0) &];
   If[s === {}, Missing[], With[{r0 = First[s], E0 = Vp[First[s]] /. par8 /. {q -> qq, J -> jj}},
     {r0, E0, Ophi[r0, E0] /. par8 /. {q -> qq, J -> jj}, Orad[r0, E0] /. par8 /. {q -> qq, J -> jj}}]]];
estable[0, 18/5]''')
X("Se recorre J ∈ [2.4, 6] para cinco cargas q. Fuera de la ventana de estabilidad no hay mínimo de "
  "V₊ y Ω_r no está definida (`Missing`):")
I(r'''qs = {-1/5, -1/10, 0, 1/10, 1/5}; Js = Range[24/10, 6, 1/50];
datos81 = Table[DeleteMissing@Table[With[{e = estable[qq, jj]}, If[MissingQ[e], Missing[], {jj, e[[3]], e[[4]]}]], {jj, Js}], {qq, qs}];
Length /@ datos81''')
I(r'''fig81 = GraphicsRow[{
    ListLinePlot[Table[datos81[[k, All, {1, 2}]], {k, 5}], PlotStyle -> (Directive[#, AbsoluteThickness[2]] & /@ coloresQ), Frame -> True,
     FrameLabel -> {"J", "\!\(\*SubscriptBox[\(\[CapitalOmega]\), \(\[Phi]\)]\)"}, PlotLegends -> (Row[{"q = ", N[#]}] & /@ qs), ImageSize -> 420],
    ListLinePlot[Table[datos81[[k, All, {1, 3}]], {k, 5}], PlotStyle -> (Directive[#, AbsoluteThickness[2]] & /@ coloresQ), Frame -> True,
     FrameLabel -> {"J", "\!\(\*SubscriptBox[\(\[CapitalOmega]\), \(r\)]\)"}, ImageSize -> 380]}, ImageSize -> 850]''')

# ======================================================================
S("4. Precesión del periastro (ecs. 8.6–8.7, Fig. 8.3)")
X("En un período radial 2π/Ω_r, φ avanza 2πΩ_φ/Ω_r. El exceso sobre 2π es la precesión. En el "
  "cociente, el factor B/(E₀ − qQ/r₀) se **cancela exactamente**, incluso con q ≠ 0:")
I(r'''chequeo["8.6 \[RightArrow] 8.7  \[CapitalOmega]_\[Phi]/\[CapitalOmega]_r = J/(r0^2 Sqrt[-R''/2])",
  Ophi[r0, E0]/Orad[r0, E0] - J/(r0^2 Sqrt[-(R2tes /. {r -> r0, En -> E0})/2])]''')
F("Δφ = 2π (Ω_φ/Ω_r − 1) = 2π ( J / [r₀² √(−R''(r₀)/2)] − 1 )        (8.6–8.7)")
I(r'''precesion[qq_, jj_] := Module[{e = estable[qq, jj]}, 2 Pi (jj/(e[[1]]^2 Sqrt[-(R2tes /. par8 /. {q -> qq, J -> jj, En -> e[[2]], r -> e[[1]]})/2]) - 1)];
dphi36 = precesion[0, 18/5]''')
I(r'''chequeo["8.7: \[CapitalDelta]\[Phi] = 5.2106 rad para J = 3.6 (r0 = 9.16)", Abs[dphi36 - 5.2106] < 10^-4]''')
SS("Límite clásico (q = Q = γ = 0)")
X("En Schwarzschild las órbitas circulares tienen J² = Mr₀²/(r₀ − 3M) y E² = (r₀ − 2M)²/[r₀(r₀ − 3M)] "
  "(con m = 1). Sustituyendo, 8.7 se reduce a la fórmula exacta Ω_φ/Ω_r = 1/√(1 − 6M/r₀), cuyo primer "
  "orden es la precesión de Einstein 6πM/r₀:")
I(r'''schw = {q -> 0, Q -> 0, \[Gamma] -> 0, m -> 1};
J2s = M r0^2/(r0 - 3 M); E2s = (r0 - 2 M)^2/(r0 (r0 - 3 M));
Column[{chequeo["circular: R(r0) = R'(r0) = 0", {Rfun[r] /. schw /. {J -> Sqrt[J2s], En -> Sqrt[E2s]} /. r -> r0, D[Rfun[r] /. schw, r] /. {J -> Sqrt[J2s], En -> Sqrt[E2s]} /. r -> r0}],
  chequeo["(\[CapitalOmega]_\[Phi]/\[CapitalOmega]_r)^2 = 1/(1 - 6M/r0)", (J^2/(r0^4 (-(R2tes /. schw /. r -> r0)/2)) /. {J -> Sqrt[J2s], En -> Sqrt[E2s]}) - 1/(1 - 6 M/r0), r0 > 6 M]}]''')
I(r'''Series[2 Pi (1/Sqrt[1 - 6 M/r0] - 1), {r0, Infinity, 2}]''')
SS("Comprobación con la órbita completa")
X("Para una órbita **real** levemente excéntrica (E = E₀ + 10⁻⁵ alrededor de r₀ = 9.16) se integra "
  "la ecuación de órbita en u = 1/r. Como (du/dφ)² = R(1/u)/J², derivando sale u'' = ½ d/du[R(1/u)/J²]. "
  "`WhenEvent` registra los φ de cada periastro (u' = 0 con u máximo):")
I(r'''orbitaPeri[qq_, jj_, r0x_, E0x_, dE_] := Module[{W, sol, s, peri = {}, r0 = SetPrecision[r0x, 25], E0 = SetPrecision[E0x, 25], jp = SetPrecision[jj, 25]},
   W[uu_] = (Rfun[1/uu]/jp^2) /. par8 /. {q -> qq, J -> jp, En -> E0 + dE};
   sol = Quiet[NDSolve[{u''[p] == (D[W[s], s] /. s -> u[p])/2, u[0] == 1/r0, u'[0] == Sqrt[W[1/r0]],
      WhenEvent[u'[p] == 0, If[u[p] > 1/r0, AppendTo[peri, p]]]}, u, {p, 0, 60}, WorkingPrecision -> 25, AccuracyGoal -> 18, PrecisionGoal -> 18, MaxSteps -> Infinity], NDSolve::precw];
   Differences[peri] - 2 Pi];
e36 = estable[0, 18/5];
numPeri = orbitaPeri[0, 18/5, e36[[1]], e36[[2]], 10^-5]''')
I(r'''chequeo["\[CapitalDelta]\[Phi] (\[OAcute]rbita) = \[CapitalDelta]\[Phi] (8.7) dentro de 0.05 %", Abs[First[numPeri] - dphi36]/dphi36 < 5 10^-4]''')
X("La diferencia relativa es ~0.035 %, del orden O(δE) esperado para la aproximación epicíclica "
  "cuadrática (la tesina reporta ~0.03 %).")
SS("Figura 8.3 — Δφ(r₀) en toda la ventana")
X("Para recorrer la ventana conviene parametrizar por r₀. Con q = 0, de V₊'(r₀) = 0 sale "
  "J² = B'r₀³/(2B − r₀B') (V₊² = B(1 + J²/r²)). Se buscan los radios donde R''(r₀) = 0 (los bordes "
  "de la ventana) y se compara la curva 8.7 con la órbita integrada en seis radios.")
I(r'''J2expr = (D[Bfun[z], z] z^3/(2 Bfun[z] - z D[Bfun[z], z])) /. par8;
J2de[r0_] := J2expr /. z -> r0;
E0de[r0_] := Sqrt[Bfun[r0] (1 + J2de[r0]/r0^2)] /. par8;
R2de[r0_] := R2tes /. par8 /. {q -> 0, J -> Sqrt[J2de[r0]], En -> E0de[r0], r -> r0};
ventana = y /. {FindRoot[R2de[y] == 0, {y, 6}], FindRoot[R2de[y] == 0, {y, 30}]};
dphiDe[r0_] := 2 Pi (Sqrt[J2de[r0]]/(r0^2 Sqrt[-R2de[r0]/2]) - 1);
N[ventana]''')
X("Con esa parametrización la ventana estable (R'' < 0) es r₀ ∈ (5.97, 24.67). Sus bordes son "
  "órbitas marginalmente estables: la ISCO interior (cerca de 6M, como en Schwarzschild) y una "
  "**exterior**, producida por la quintaesencia.")
N("Ojo con dos nociones distintas de \"ventana\". En la Fig. 8.2 (J = 3.6 fijo) la zona sombreada "
  "va de 4.45 a 36.92: es el pozo de potencial entre los dos máximos inestables para **ese** J. El "
  "rango de radios en que **existe** alguna órbita circular estable (variando J) es más angosto, "
  "(5.97, 24.67). La órbita inestable r₀ = 36.92 queda fuera de él, como debe ser.")
I(r'''ptsNum = Table[{rr0, First@orbitaPeri[0, Sqrt[J2de[rr0]], rr0, E0de[rr0], 10^-7]}, {rr0, {7, 9.16, 12, 16, 20, 23}}];
fig83 = Show[Plot[dphiDe[y], {y, ventana[[1]] + 0.05, ventana[[2]] - 0.05}, Frame -> True, PlotStyle -> Directive[Black, AbsoluteThickness[2]],
    PlotRange -> {0, All}, FrameLabel -> {"r0", "\[CapitalDelta]\[Phi] (rad por \[OAcute]rbita)"}, PlotLabel -> "Figura 8.3: precesi\[OAcute]n del periastro (q = 0)"],
   ListPlot[ptsNum, PlotStyle -> Directive[cEventos, PointSize[0.018]]]]''')
I(r'''chequeo["Fig. 8.3: f\[OAcute]rmula 8.7 = \[OAcute]rbita integrada en 6 radios, \[Delta]E = 10^-7 (error relativo < 0.5 %)", Max[Abs[(ptsNum[[All, 2]] - (dphiDe /@ ptsNum[[All, 1]]))/(dphiDe /@ ptsNum[[All, 1]])]] < 5 10^-3]''')
X("**¿Qué tan buena es la aproximación epicíclica?** El error es O(δE), pero su coeficiente "
  "crece cerca de los bordes, donde R''(r₀) → 0. A δE fijo, la amplitud radial δr ~ √(δE/|R''|) deja "
  "de ser pequeña. Se compara 8.7 con la órbita integrada para tres δE en cuatro radios:")
I(r'''conv = Table[{rr0, N[dphiDe[rr0], 7], Sequence @@ Table[N[First@orbitaPeri[0, Sqrt[J2de[rr0]], rr0, E0de[rr0], de], 7], {de, {10^-5, 10^-7, 10^-9}}]}, {rr0, {7, 9.16, 16, 23}}];
Grid[Prepend[conv, {"r0", "8.7", "\[Delta]E = 10^-5", "\[Delta]E = 10^-7", "\[Delta]E = 10^-9"}], Frame -> All]''')
I(r'''chequeo["la \[OAcute]rbita integrada converge a 8.7 cuando \[Delta]E \[RightArrow] 0 (error < 10^-4 con \[Delta]E = 10^-9)", Max[Abs[(conv[[All, 5]] - conv[[All, 2]])/conv[[All, 2]]]] < 10^-4]''')
N("Con δE = 10⁻⁵ (el valor de la Fig. 8.3 de la tesina), la diferencia es ~0.04 % en r₀ = 9.16, "
  "pero ~0.3 % en r₀ = 7 y ~25 % en r₀ = 23, cerca del borde exterior (24.67). La frase \"~0.03 % en "
  "toda la ventana\" del pie de la Fig. 8.3 vale en el centro, no cerca de los bordes. La fórmula "
  "8.7 sí es correcta: el error baja linealmente con δE, y allí Δφ diverge porque Ω_r → 0.")

# ======================================================================
S("5. Deflexión ultrarrelativista: la ecuación de órbita (ecs. 8.8–8.11)")
X("Con m → 0 (q fijo), Q_m = 0 y K = J, se parte de (dr/dλ)² = P₅(r) (ec. 7.5) y de dφ/dλ = J (8.1). "
  "Entonces (dr/dφ)² = P₅/J², y con u = 1/r, (du/dφ)² = u⁴(dr/dφ)²:")
I(r'''P5gen = m^2 \[Gamma] r^5 + (En^2 - m^2) r^4 + (2 m^2 M + J^2 \[Gamma] - 2 En q Q) r^3 - (m^2 Q^2 + J^2 - q^2 Q^2) r^2 + 2 M J^2 r - J^2 Q^2;
orb = Expand[(u^4 (P5gen /. m -> 0)/J^2) /. r -> 1/u];
orbTes = -Q^2 u^4 + 2 M u^3 + (q^2 Q^2/J^2 - 1) u^2 + (\[Gamma] - 2 En q Q/J^2) u + En^2/J^2;
Column[{ver[("du/d\[Phi]")^2 == Collect[orb, u]], chequeo["8.8  (du/d\[Phi])^2  (el \[UAcute]ltimo t\[EAcute]rmino es E^2/J^2 = 1/b^2)", orb - orbTes]}]''')
F("(du/dφ)² = −Q²u⁴ + 2Mu³ + (q²Q²/J² − 1)u² + (γ − 2EqQ/J²)u + 1/b²,    b ≡ J/E        (8.8)")
X("Con q = 0 queda la ecuación fotónica estándar de Kiselev (2003) y Villanueva et al. (2026). En "
  "términos de r, multiplicando por b²r⁴:")
I(r'''c3 = b^2 (\[Gamma] - 2 En q Q/J^2); c2 = -b^2 (1 - q^2 Q^2/J^2); c1 = 2 M b^2; c0 = -Q^2 b^2;
P4 = r^4 + c3 r^3 + c2 r^2 + c1 r + c0;
chequeo["8.9\[Dash]8.11  b^2 r^4 (du/d\[Phi])^2 = P4(r)", Expand[b^2 r^4 (orbTes /. u -> 1/r) /. En -> J/b] - Expand[P4 /. En -> J/b]]''')
F("b²(dr/dφ)² = P₄(r) = r⁴ + c₃r³ + c₂r² + c₁r + c₀,   c₃ = b²(γ − 2EqQ/J²),  c₂ = −b²(1 − q²Q²/J²),  c₁ = 2Mb²,  c₀ = −Q²b²        (8.9–8.11)")

# ======================================================================
S("6. Raíces del cuártico: Ferrari + Cardano (ecs. 8.12–8.39)")
SS("Cuártico deprimido (8.12–8.13)")
I(r'''calE = c2 - 3 c3^2/8; calT = c1 - c2 c3/2 + c3^3/8; calG = c0 - c1 c3/4 + c2 c3^2/16 - 3 c3^4/256;
chequeo["8.12\[Dash]8.13  P4(x - c3/4) = x^4 + \[ScriptCapitalE] x^2 + \[ScriptCapitalT] x + \[ScriptCapitalG]", Expand[(P4 /. r -> x - c3/4) - (x^4 + calE x^2 + calT x + calG)]]''')
F("r = x − c₃/4:   x⁴ + 𝓔x² + 𝒯x + 𝒢 = 0,   𝓔 = c₂ − 3c₃²/8,   𝒯 = c₁ − c₂c₃/2 + c₃³/8,   𝒢 = c₀ − c₁c₃/4 + c₂c₃²/16 − 3c₃⁴/256        (8.12–8.13)")
SS("Factorización de Ferrari (8.14–8.20)")
X("Se busca x⁴ + 𝓔x² + 𝒯x + 𝒢 = (x² − 2αx + β)(x² + 2αx + ξ). `CoefficientList` iguala los "
  "coeficientes, y las dos primeras ecuaciones dan β y ξ en función de α:")
I(r'''CoefficientList[Expand[(x^2 - 2 al x + be) (x^2 + 2 al x + xiF)], x]''')
I(r'''beF = 2 al^2 + EE/2 + TT/(4 al); xiF2 = 2 al^2 + EE/2 - TT/(4 al);
Column[{chequeo["8.15\[Dash]8.19  \[ScriptCapitalE] = \[Beta] + \[Xi] - 4\[Alpha]^2,  \[ScriptCapitalT] = 2\[Alpha](\[Beta] - \[Xi])", {beF + xiF2 - 4 al^2 - EE, 2 al (beF - xiF2) - TT}],
  chequeo["8.20  \[Beta]\[Xi] = \[ScriptCapitalG]  \[DoubleLeftRightArrow]  \[Alpha]^6 + (\[ScriptCapitalE]/2)\[Alpha]^4 + (\[ScriptCapitalE]^2/16 - \[ScriptCapitalG]/4)\[Alpha]^2 - \[ScriptCapitalT]^2/64 = 0",
   Expand[(beF xiF2 - GG) al^2/4] - (al^6 + EE/2 al^4 + (EE^2/16 - GG/4) al^2 - TT^2/64)]}]''')
F("β = 2α² + 𝓔/2 + 𝒯/(4α),   ξ = 2α² + 𝓔/2 − 𝒯/(4α),   α⁶ + (𝓔/2)α⁴ + (𝓔²/16 − 𝒢/4)α² − 𝒯²/64 = 0        (8.18–8.20)")
SS("La cúbica resolvente (8.21–8.25)")
I(r'''resolv = Expand[(A^3 + EE/2 A^2 + (EE^2/16 - GG/4) A - TT^2/64) /. A -> U - EE/6];
eta2s = EE^2/48 + GG/4; eta3s = EE^3/864 + TT^2/64 - EE GG/24;
chequeo["8.21\[Dash]8.23  con \[Alpha]^2 = U - \[ScriptCapitalE]/6:  U^3 - \[Eta]2 U - \[Eta]3 = 0", resolv - (U^3 - eta2s U - eta3s)]''')
F("U³ − η₂U − η₃ = 0,   η₂ = 𝓔²/48 + 𝒢/4,   η₃ = 𝓔³/864 + 𝒯²/64 − 𝓔𝒢/24,   Λ = (3/2)η₃√(3/η₂³)        (8.21–8.24)")
X("Según Λ, la raíz real que se usa (la mayor, para que α² > 0) es:")
F("U = 2√(η₂/3) cosh[⅓ arccosh Λ]  (η₂ > 0, Λ ≥ 1);   2√(η₂/3) cos[⅓ arccos Λ]  (|Λ| < 1);   −2√(η₂/3) cosh[⅓ arccosh|Λ|]  (Λ ≤ −1);   2√(|η₂|/3) sinh[⅓ arcsinh((3/2)η₃√(3/|η₂|³))]  (η₂ < 0)        (8.25)")
X("Se comprueba que las cuatro ramas son raíces de la cúbica (para valores de prueba de η₂ y η₃):")
I(r'''Uramas[h2_, h3_] := Module[{L = 3/2 h3 Sqrt[3/h2^3]}, Which[h2 > 0 && L >= 1, 2 Sqrt[h2/3] Cosh[ArcCosh[L]/3], h2 > 0 && Abs[L] < 1, 2 Sqrt[h2/3] Cos[ArcCos[L]/3],
    h2 > 0 && L <= -1, -2 Sqrt[h2/3] Cosh[ArcCosh[Abs[L]]/3], h2 < 0, 2 Sqrt[Abs[h2]/3] Sinh[ArcSinh[3/2 h3 Sqrt[3/Abs[h2]^3]]/3]]];
pruebas = {{3, 5}, {3, 1/2}, {3, -5}, {-2, 1}};
chequeo["8.25: cada rama cumple U^3 - \[Eta]2 U - \[Eta]3 = 0", Max@Table[Abs[N[Uramas @@ p, 30]^3 - p[[1]] N[Uramas @@ p, 30] - p[[2]]], {p, pruebas}] < 10^-25]''')
SS("Los coeficientes explícitos (8.27–8.36)")
X("La tesina escribe 𝓔, 𝒯, 𝒢, η₂ y η₃ expandidos en b, E, J, q, Q, M y γ. Son expresiones largas, "
  "así que se comparan término a término con las de arriba:")
I(r'''E27 = -b^2 + Q^2 q^2 b^2/J^2 - 3 \[Gamma]^2 b^4/8 + 3 Q \[Gamma] q En b^4/(2 J^2) - 3 Q^2 q^2 En^2 b^4/(2 J^4);
T28 = 2 M b^2 + \[Gamma] b^4/2 - Q q En b^4/J^2 + \[Gamma]^3 b^6/8 - Q^2 \[Gamma] q^2 b^4/(2 J^2) + Q^3 q^3 En b^4/J^4 - 3 Q \[Gamma]^2 q En b^6/(4 J^2) +
   3 Q^2 \[Gamma] q^2 En^2 b^6/(2 J^4) - Q^3 q^3 En^3 b^6/J^6;
G30 = -Q^2 b^2 - M \[Gamma] b^4/2 + M Q q En b^4/J^2 - \[Gamma]^2 b^6/16 + Q \[Gamma] q En b^6/(4 J^2) + Q^2 \[Gamma]^2 q^2 b^6/(16 J^2) - Q^2 q^2 En^2 b^6/(4 J^4) -
   Q^3 \[Gamma] q^3 En b^6/(4 J^4) + Q^4 q^4 En^2 b^6/(4 J^6) - 3 \[Gamma]^4 b^8/256 + 3 Q \[Gamma]^3 q En b^8/(32 J^2) - 9 Q^2 \[Gamma]^2 q^2 En^2 b^8/(32 J^4) +
   3 Q^3 \[Gamma] q^3 En^3 b^8/(8 J^6) - 3 Q^4 q^4 En^4 b^8/(16 J^8);
eta2T = b^4/48 - Q^2 b^2/4 - M \[Gamma] b^4/8 + M Q q En b^4/(4 J^2) - Q^2 q^2 b^4/(24 J^2) + Q^4 q^4 b^4/(48 J^4);
eta3T = -b^6/864 - Q^2 b^4/24 + M^2 b^4/16 + M \[Gamma] b^6/96 - M Q q En b^6/(48 J^2) - Q^2 \[Gamma]^2 b^6/64 + Q^3 \[Gamma] q En b^6/(16 J^2) -
   M Q^2 \[Gamma] q^2 b^6/(96 J^2) + Q^2 q^2 b^6/(288 J^2) + Q^4 q^2 b^4/(24 J^2) - Q^4 q^2 En^2 b^6/(16 J^4) - Q^4 q^4 b^6/(288 J^4) +
   M Q^3 q^3 En b^6/(48 J^4) + Q^6 q^6 b^6/(864 J^6);
Column[{chequeo["8.27  \[ScriptCapitalE]", Expand[E27 - calE]], chequeo["8.28\[Dash]8.29  \[ScriptCapitalT]", Expand[T28 - calT]],
  chequeo["8.30\[Dash]8.32  \[ScriptCapitalG]", Expand[G30 - calG]],
  chequeo["8.33  \[Eta]2", Expand[eta2T - (eta2s /. {EE -> calE, GG -> calG})]],
  chequeo["8.34\[Dash]8.36  \[Eta]3", Expand[eta3T - (eta3s /. {EE -> calE, TT -> calT, GG -> calG})]]}]''')
N("En η₂ y η₃ los términos de mayor orden en b (b⁸ y b¹²) se cancelan entre 𝓔² y 𝒢, y entre 𝓔³, "
  "𝒯² y 𝓔𝒢. Por eso 8.33 sólo llega a b⁴ y 8.34 sólo a b⁶.")

# ======================================================================
S("7. Las cuatro raíces y los regímenes de captura y dispersión (ecs. 8.26, 8.37–8.45)")
X("`raicesF[b, q]` arma las raíces por Ferrari (8.37–8.44), con E = 1 y J = bE (m → 0). Devuelve "
  "{r_D, r_F, r_f, r₄} y el valor de Λ:")
I(r'''raicesF[bv_?NumericQ, qv_, Ev_: 1] := Module[{sub, e, t, g, h2, h3, L, Uv, a, bb, xx, sh},
   sub = Join[par8, {b -> bv, J -> bv Ev, En -> Ev, q -> qv}];
   {e, t, g, sh} = N[{calE, calT, calG, c3/4} /. sub, 30];
   h2 = e^2/48 + g/4; h3 = e^3/864 + t^2/64 - e g/24;
   L = If[h2 > 0, 3/2 h3 Sqrt[3/h2^3], Indeterminate];
   Uv = Uramas[h2, h3];
   a = Sqrt[Uv - e/6]; bb = 2 a^2 + e/2 + t/(4 a); xx = 2 a^2 + e/2 - t/(4 a);
   <|"raices" -> {a + Sqrt[a^2 - bb], a - Sqrt[a^2 - bb], -a + Sqrt[a^2 - xx], -a - Sqrt[a^2 - xx]} - sh, "Lambda" -> L|>];
P4n[bv_, qv_] := P4 /. Join[par8, {b -> bv, J -> bv, En -> 1, q -> qv}];
Table[{bv, N[raicesF[bv, 1/10]["Lambda"], 8], Chop@N[raicesF[bv, 1/10]["raices"], 8], N[Sort[r /. NSolve[P4n[bv, 1/10] == 0, r], Greater], 8]}, {bv, {4, 6, 10, 50}}] // Grid''')
I(r'''chequeo["8.41\[Dash]8.44 = NSolve (b = 6, 10, 50; q = 0.1)", Max@Table[Abs[Sort[Chop@raicesF[bv, 1/10]["raices"]] - Sort[r /. NSolve[P4n[bv, 1/10] == 0, r, WorkingPrecision -> 30]]], {bv, {6, 10, 50}}] < 10^-20]''')
X("Lo que se lee de la tabla:")
X("• **b = 4 < b_C:** Λ > 1, sólo dos raíces reales. La partícula no encuentra punto de retorno "
  "exterior y es **capturada**.")
X("• **b > b_C:** |Λ| < 1, cuatro raíces reales r_D > r_F > r_f > r₄. Es **dispersión**, con "
  "punto de retorno r_D.")
X("• **b → ∞:** Λ → −1⁺ sin alcanzarlo, así que la rama Λ ≤ −1 no se realiza.")
I(r'''{N[raicesF[#, 1/10]["Lambda"], 8] & /@ {10^2, 10^3, 10^4}, chequeo["\[CapitalLambda] \[RightArrow] -1^+ para b \[RightArrow] \[Infinity]", And @@ (-1 < raicesF[#, 1/10]["Lambda"] < -0.99 & /@ {10^3, 10^4})]}''')
X("**El parámetro de impacto crítico** b_C(q) es donde Λ = 1 (raíz doble de P₄):")
I(r'''bC[qv_] := bx /. FindRoot[raicesF[bx, qv]["Lambda"] == 1, {bx, 5, 5.3}, WorkingPrecision -> 25];
bCs = bC /@ qs;
{N[bCs, 8], chequeo["b_C(q = 0) = 5.139724", Abs[bCs[[3]] - 5.139724] < 10^-6]}''')
X("Con q > 0 (misma carga que el agujero negro, repulsión de Coulomb), b_C disminuye: hace falta "
  "acercarse más para ser capturada.")

# ======================================================================
S("8. El ángulo de deflexión con una integral elíptica (ecs. 8.46–8.70)")
F("δφ = 2b ∫_{r_D}^{∞} dr/√P₄(r) − π        (8.46)")
X("Cambio r = r_D + 1/w: cada factor queda (r − rᵢ) = (1 + pᵢw)/w, con p₁ = r_D − r_F, p₂ = r_D − r_f "
  "y p₃ = r_D − r₄. Se comprueba simbólicamente:")
I(r'''P4f = (r - rD) (r - rF) (r - rf) (r - r4);
subW = {p1 -> rD - rF, p2 -> rD - rf, p3 -> rD - r4};
Column[{chequeo["8.52  P4(rD + 1/w) = (1 + p1 w)(1 + p2 w)(1 + p3 w)/w^4", Together[(P4f /. r -> rD + 1/w) - ((1 + p1 w) (1 + p2 w) (1 + p3 w)/w^4 /. subW)]],
  chequeo["8.53  dr/Sqrt[P4] = dw/Sqrt[(1+p1 w)(1+p2 w)(1+p3 w)]  (dr = -dw/w^2)", Simplify[(1/w^2)/Sqrt[(1 + p1 w) (1 + p2 w) (1 + p3 w)/w^4] - 1/Sqrt[(1 + p1 w) (1 + p2 w) (1 + p3 w)], p1 > 0 && p2 > 0 && p3 > 0 && w > 0]]}]''')
X("Las raíces del cúbico en w son eᵢ = −1/pᵢ (todas negativas). Con la sustitución "
  "sin²θ = (e₁ − e₃)/(w − e₃), la integral se vuelve la forma de Legendre. Se comprueban los "
  "factores 8.58–8.60 y el diferencial 8.63:")
I(r'''wTh = e3 + (e1 - e3)/Sin[th]^2; kk2 = (e2 - e3)/(e1 - e3);
Column[{chequeo["8.58\[Dash]8.60  w - e3, w - e1, w - e2", {wTh - e3 - (e1 - e3)/Sin[th]^2, wTh - e1 - (e1 - e3) Cos[th]^2/Sin[th]^2, wTh - e2 - (e1 - e3) (1 - kk2 Sin[th]^2)/Sin[th]^2}],
  chequeo["8.63  dw/Sqrt[...] = -2 d\[Theta]/(Sqrt[e1 - e3] Sqrt[1 - k^2 sin^2\[Theta]])",
   Simplify[D[wTh, th]/((e1 - e3)^(3/2) Cos[th] Sqrt[1 - kk2 Sin[th]^2]/Sin[th]^3) + 2/(Sqrt[e1 - e3] Sqrt[1 - kk2 Sin[th]^2]), e1 > e2 > e3 && 0 < th < Pi/2]]}]''')
F("∫_y^∞ dw/√((w − e₁)(w − e₂)(w − e₃)) = [2/√(e₁ − e₃)] F(ψ, k),   k² = (e₂ − e₃)/(e₁ − e₃),   sin²ψ = (e₁ − e₃)/(y − e₃)        (8.57–8.64)")
X("Volviendo a las raíces (y = 0, eᵢ = −1/pᵢ):")
I(r'''ees = {e1 -> -1/p3, e2 -> -1/p2, e3 -> -1/p1};
Column[{chequeo["8.65\[Dash]8.66  e1 - e3, e2 - e3", {(e1 - e3 /. ees) - (p3 - p1)/(p1 p3), (e2 - e3 /. ees) - (p2 - p1)/(p1 p2)}],
  chequeo["8.67  k^2 = (rF - rf)(rD - r4)/((rF - r4)(rD - rf))", (kk2 /. ees /. subW) - (rF - rf) (rD - r4)/((rF - r4) (rD - rf))],
  chequeo["8.68  sin^2\[Psi] = (rF - r4)/(rD - r4)", ((e1 - e3)/(0 - e3) /. ees /. subW) - (rF - r4)/(rD - r4)],
  chequeo["8.69  p1 p2 p3 (e1 - e3) = (rD - rf)(rF - r4)", (p1 p2 p3 (e1 - e3) /. ees /. subW) - (rD - rf) (rF - r4)]}]''')
F("δφ = [4b/√((r_D − r_f)(r_F − r₄))] F(ψ, k) − π,   k² = (r_F − r_f)(r_D − r₄)/[(r_F − r₄)(r_D − r_f)],   sin²ψ = (r_F − r₄)/(r_D − r₄)        (8.69–8.70)")
N("En Mathematica, `EllipticF[ψ, m]` usa el **parámetro** m = k², no el módulo k. Por eso abajo "
  "se pasa k² directamente.")
I(r'''deflex[bv_?NumericQ, qv_] := Module[{rr = Re@raicesF[bv, qv]["raices"], rD, rF, rf, r4},
   {rD, rF, rf, r4} = rr;
   4 bv/Sqrt[(rD - rf) (rF - r4)] EllipticF[ArcSin[Sqrt[(rF - r4)/(rD - r4)]], (rF - rf) (rD - r4)/((rF - r4) (rD - rf))] - Pi];
deflexQ[bv_, qv_] := Module[{rD = Re@First@raicesF[bv, qv]["raices"]},
   2 bv Quiet[NIntegrate[1/Sqrt[P4n[bv, qv]], {r, rD, Infinity}, WorkingPrecision -> 25, PrecisionGoal -> 15], Power::infy] - Pi];
casosD = {{8, 0}, {11, 3/20}, {13/2, -3/20}, {40, 1/5}};
Grid[Prepend[Table[{c[[1]], c[[2]], N[deflex @@ c, 12], N[deflexQ @@ c, 12]}, {c, casosD}], {"b", "q", "8.70 (EllipticF)", "cuadratura de 8.46"}], Frame -> All]''')
I(r'''chequeo["8.70 = cuadratura directa (diferencia < 10^-12)", Max@Table[Abs[deflex @@ c - deflexQ @@ c], {c, casosD}] < 10^-12]''')

# ======================================================================
S("9. Figura 8.4 — δφ(b) para cinco cargas")
X("δφ(b) en la rama de dispersión b > b_C(q). Las líneas verticales punteadas marcan b_C(q), y la "
  "curva negra segmentada es la referencia de campo débil 4M/b (Schwarzschild).")
I(r'''fig84 = Show[Table[Plot[deflex[bv, qs[[k]]], {bv, bCs[[k]] + 0.02, 40}, PlotStyle -> Directive[coloresQ[[k]], AbsoluteThickness[2]], PlotRange -> {0, 3}], {k, 5}],
   Plot[4/bv, {bv, 4, 40}, PlotStyle -> Directive[Black, Dashed]],
   Frame -> True, PlotRange -> {{4, 40}, {0, 3}}, FrameLabel -> {"b", "\[Delta]\[Phi] (rad)"},
   Epilog -> Table[{coloresQ[[k]], Dotted, Line[{{bCs[[k]], 0}, {bCs[[k]], 3}}]}, {k, 5}],
   PlotLabel -> "Figura 8.4: \[AAcute]ngulo de deflexi\[OAcute]n (M = 1, Q = 0.3, \[Gamma] = 0.001, E = 1)"]''')
X("Lejos de b_C todas las curvas tienden al comportamiento ∝ 1/b de campo débil. A igual b, q < 0 "
  "(Coulomb atractivo) desvía **más** y q > 0 desvía **menos**:")
I(r'''{N[deflex[8, #] & /@ {-3/20, 0, 3/20}, 6], chequeo["\[Delta]\[Phi](q = -0.15) > \[Delta]\[Phi](0) > \[Delta]\[Phi](+0.15) en b = 8", deflex[8, -3/20] > deflex[8, 0] > deflex[8, 3/20]]}''')

SS("(extra) El término de la quintaesencia en campo débil")
X("La curva 4M/b de la figura queda por debajo de las demás, y la diferencia **crece** con b. La "
  "causa es el término lineal γu de 8.8. A primer orden, u'' + u = γ/2 + …, así que "
  "u = sin φ/b + (γ/2)(1 − cos φ). Al pedir u(π + δ) = 0 queda δ ≈ γb. La deflexión de campo "
  "débil es entonces δφ ≈ 4M/b + γb, con un mínimo cerca de b ≈ √(4M/γ) ≈ 63. Se compara con 8.70 "
  "(q = 0), agregando también los términos de segundo orden de Reissner-Nordström, "
  "(15π/4)M²/b² − (3π/4)Q²/b²:")
I(r'''Grid[Prepend[Table[{bv, N[deflex[bv, 0], 6], N[4/bv, 6], N[4/bv + bv/1000, 6], N[4/bv + bv/1000 + 15 Pi/(4 bv^2) - 3 Pi (9/100)/(4 bv^2), 6]}, {bv, {20, 40, 80, 160}}],
  {"b", "8.70", "4M/b", "4M/b + \[Gamma]b", "+ 2.\[Ordinal] orden RN"}], Frame -> All]''')
N("La frase \"lejos de b_C todas las curvas convergen al comportamiento ∝ 1/b\" (pie de la Fig. 8.4) "
  "vale para b_C ≪ b ≪ √(4M/γ). Para b ≳ 60 domina γb y la deflexión vuelve a crecer. Es el "
  "efecto de la quintaesencia, que no hay en Schwarzschild.")

# ======================================================================
S("10. Figura 8.5 — trayectorias deflectadas")
X("Se integra la ecuación de órbita de segundo orden u'' = ½ d/du(du/dφ)² desde u = 0 (r → ∞), con "
  "u' = 1/b, hasta que u vuelve a 0. Así la trayectoria y su ángulo de deflexión salen de una "
  "integración independiente de la fórmula elíptica:")
I(r'''trayect[bv_, qv_] := Module[{W, sol, s},
   W[uu_] = orbTes /. par8 /. {J -> bv, En -> 1, b -> bv, q -> qv} /. u -> uu;
   sol = First@NDSolve[{uu''[p] == (D[W[s], s] /. s -> uu[p])/2, uu[0] == 0, uu'[0] == 1/bv, WhenEvent[uu[p] < 0, "StopIntegration"]},
      uu, {p, 0, 4 Pi}, WorkingPrecision -> 25, AccuracyGoal -> 18, PrecisionGoal -> 18, MaxSteps -> Infinity];
   sol];
bsT = {13/2, 8, 11, 16};
tray = Table[trayect[bv, qv], {qv, {-3/20, 0, 3/20}}, {bv, bsT}];
dphiTray = Map[(uu["Domain"] /. #)[[1, 2]] - Pi &, tray, {2}];
Grid[Prepend[MapThread[Prepend, {N[dphiTray, 8], {"q = -0.15", "q = 0", "q = +0.15"}}], Prepend[N[bsT], ""]], Frame -> All]''')
I(r'''chequeo["\[Delta]\[Phi] de la trayectoria integrada = 8.70 (diferencia < 10^-8)",
  Max@Abs[Table[dphiTray[[i, j]] - deflex[bsT[[j]], {-3/20, 0, 3/20}[[i]]], {i, 3}, {j, 4}]] < 10^-8]''')
I(r'''panelT[i_, tit_] := Show[Table[With[{s = tray[[i, j]], pf = (uu["Domain"] /. tray[[i, j]])[[1, 2]]},
      ParametricPlot[{Cos[p], Sin[p]}/Max[uu[p] /. s, 1/60], {p, 0.0, pf}, PlotStyle -> Directive[coloresQ[[j + 1]], AbsoluteThickness[1.6]], PlotPoints -> 300]], {j, 4}],
   Graphics[{Black, Disk[{0, 0}, 1.9], Gray, Dashed, Circle[{0, 0}, 3]}], PlotRange -> {{-30, 30}, {-30, 30}}, Frame -> True, Axes -> False,
   AspectRatio -> 1, ImageSize -> 300, PlotLabel -> tit];
fig85 = GraphicsRow[{panelT[1, "q = -0.15"], panelT[2, "q = 0"], panelT[3, "q = +0.15"]}, ImageSize -> 920]''')
X("El disco negro tiene aproximadamente el radio del horizonte (r₊ ≈ 1.95) y el círculo segmentado "
  "está cerca de la esfera de fotones (r ≈ 3). La partícula entra desde la derecha (φ = 0 en r → ∞). "
  "Con b = 6.5, cerca de b_C, la deflexión es grande, y q < 0 la aumenta.")

# ======================================================================
S("11. Resumen")
I(r'''Grid[Prepend[{Style[#1, Gray], Style[#2, 15]} & @@@ {
    {"8.1", "d\[Phi]/d\[Lambda] = J   (Q_m = 0, plano ecuatorial)"},
    {"8.4", "\[CapitalOmega]_\[Phi] = J B/(r0^2 (E0 - qQ/r0)),   \[CapitalOmega]_r = B/(E0 - qQ/r0) Sqrt[-R''(r0)/2]"},
    {"8.7", Row[{"\[CapitalDelta]\[Phi] = 2\[Pi](J/(r0^2 Sqrt[-R''/2]) - 1) = ", NumberForm[dphi36, 5], " rad  (J = 3.6, r0 = 9.16)"}]},
    {"8.8", ver[("du/d\[Phi]")^2 == orbTes]},
    {"8.25", "U por Cardano (cosh / cos / sinh seg\[UAcute]n \[CapitalLambda] y \[Eta]2)"},
    {"8.70", "\[Delta]\[Phi] = 4b/Sqrt[(rD - rf)(rF - r4)] F(\[Psi], k) - \[Pi]"},
    {"b_C", Row[{"b_C(q = -0.2, 0, 0.2) = ", NumberForm[N[bCs[[{1, 3, 5}]]], 6]}]}},
   {Style["Ec.", Bold], Style["Resultado obtenido", Bold]}],
 Alignment -> Left, Frame -> All, FrameStyle -> LightGray, Spacings -> {2, 1}]''')
X("**Conclusión:** todas las fórmulas del capítulo se comprueban. 8.5 y la cancelación del factor "
  "B/(E − qQ/r) en 8.7 valen para cualquier q, y en el límite de Schwarzschild 8.7 da exactamente "
  "1/√(1 − 6M/r₀), es decir 6πM/r₀ a primer orden. Los tres radios circulares, R'' y Δφ = 5.2106 "
  "coinciden con el texto, y la órbita integrada difiere de 8.7 en ~0.035 %. La ecuación de órbita "
  "8.8, el Ferrari completo y **todos** los coeficientes explícitos 8.27–8.36 son exactos. La "
  "fórmula elíptica 8.70 coincide con la cuadratura y con la trayectoria integrada. No se encontraron "
  "errores en el capítulo.")

nb.escribir(AQUI / "Capitulo8_Completo.nb")
