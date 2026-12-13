#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo7_Figuras_Referencias.nb: respaldo comentado (estilo "Clase 1A
comentada") de las tres figuras nuevas del Capítulo 7 inspiradas en las referencias:
  1. galería 3D de órbitas (formato de González et al.),
  2. ¿se puede destruir el horizonte? Delta E (formato de Tang y Zhang 2023),
  3. carga en reposo: equilibrio y líneas de fuerza (formato de Bini, Geralico y Ruffini 2008).
Verificado antes en TesinaParte2/caps_1_2_4_5_7_apendices/python/cap7_{galeria,deltaE,bini}.py;
las celdas se probaron en el evaluador Wolfram de la nube (dic-2026)."""
import pathlib
import sys

AQUI = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parents[2] / "wolfram"))     # nbgen.py compartido en wolfram/ de la raíz
from nbgen import Cuaderno

nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Capítulo 7 — Tres figuras nuevas a partir de las referencias")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico "
   "rodeado por quintaesencia» · Respaldo de las figuras cap7_galeria, cap7_deltaE y cap7_bini_lineas")
X("Este cuaderno respalda tres figuras del Capítulo 7 hechas en el formato de tres artículos de las "
  "referencias:")
X("• una **galería tridimensional** de órbitas (planetaria, de segunda especie y críticas), como en "
  "González et al.;")
X("• la pregunta de si una partícula cargada puede **destruir el horizonte** (ΔE, como en Tang y Zhang "
  "2023), resuelta aquí en forma exacta;")
X("• la **carga en reposo** frente al agujero negro: su condición de equilibrio y las líneas de fuerza "
  "del campo eléctrico, con el efecto Meissner eléctrico del caso extremo (Bini, Geralico y Ruffini 2008).")
X("Convención A_t = −Q_e/r. Cada identidad se comprueba con `chequeo[...]`, que responde ✔ si la "
  "diferencia simplifica a cero. La energía se llama `En`, porque `E` es el número de Euler.")

# ======================================================================
S("0. Preparación")
I(r'''ClearAll["Global`*"]''')
I(r'''chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]''')
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 520};
cAzul = RGBColor[0.12, 0.31, 0.75]; cRojo = RGBColor[0.78, 0.13, 0.17];
Bfun[r_] := 1 - 2 M/r + (Qe^2 + Qm^2)/r^2 - \[Gamma] r;''')

# ======================================================================
S("1. Galería tridimensional de órbitas")
X("En tiempo de Mino (dλ = dτ/r²) las tres coordenadas se separan (caps. 5–7):")
F("(dr/dλ)² = P₅(r),   (dθ/dλ)² = Θ(θ) = K² − (J + qQ_m cos θ)²/sin²θ,   dφ/dλ = (J + qQ_m cos θ)/sin²θ")
I(r'''P5[r_] := r^4 (En - q Qe/r)^2 - m^2 r^4 Bfun[r] - K^2 r^2 Bfun[r];
P5tesis = m^2 \[Gamma] r^5 + (En^2 - m^2) r^4 + (2 m^2 M + K^2 \[Gamma] - 2 En q Qe) r^3 -
   (m^2 (Qe^2 + Qm^2) + K^2 - q^2 Qe^2) r^2 + 2 M K^2 r - K^2 (Qe^2 + Qm^2);
chequeo["P₅ coincide con las ecs. 7.6–7.7", Expand[P5[r] - P5tesis]]''')
SS("El cono en el marco z ∥ 𝒥")
X("Con 𝒥 = √(K² + q²Q_m²), si se elige el eje z a lo largo del vector de Poincaré (J = 𝒥), Θ tiene una "
  "**raíz doble** en cos θ_c = −qQ_m/𝒥: la partícula se queda en el cono, y el azimut avanza "
  "uniformemente, dφ/dλ = 𝒥 (cap. 4):")
I(r'''Jc = Sqrt[K^2 + q^2 Qm^2];
Th[th_] := K^2 - (Jc + q Qm Cos[th])^2/Sin[th]^2;
thc = ArcCos[-q Qm/Jc];
supK = {K > 0, q Qm \[Element] Reals};
{chequeo["Θ(θ_c) = 0", Assuming[supK, Th[thc]]],
 chequeo["Θ'(θ_c) = 0  (raíz doble)", Assuming[supK, D[Th[th], th] /. th -> thc]],
 chequeo["dφ/dλ = 𝒥 sobre el cono", Assuming[supK, (Jc + q Qm Cos[thc])/Sin[thc]^2 - Jc]]}''')
SS("Valores de la tesis")
I(r'''par7 = {M -> 1, Qe -> 12/25, Qm -> 16/25, \[Gamma] -> 1/20, m -> 1, q -> 1/2, K -> 4};
hor = Sort[x /. NSolve[(x^2 Bfun[x] /. r -> x /. par7) == 0 && x > 0, x]]
Vmas[r_] := q Qe/r + Sqrt[Bfun[r] (m^2 + K^2/r^2)];
{EU, rU} = Module[{s = FindMaximum[Vmas[r] /. par7, {r, 3}]}, {s[[1]], r /. s[[2]]}]
raices = Sort[Select[x /. NSolve[(P5[x] /. par7 /. En -> 4/5) == 0, x, Reals, WorkingPrecision -> 30], # > 0 &]]''')
N("Deben salir r₋ = 0.397391, r₊ = 1.810343, r₊₊ = 17.792266; r_U ≈ 3.0012, E_U ≈ 0.9207; y con "
  "E = 0.8 las raíces 0.3973 y 2.1850 (rebote) y 5.6778 (mínimo de la dispersión), como en el "
  "Capítulo 7.")
SS("La órbita de segunda especie (rebote a través de r₊ y r₋)")
X("Se integra en segundo orden, r'' = P₅'(r)/2, partiendo del retorno exterior con r' = 0. El vínculo "
  "r'² = P₅ se controla a lo largo de la integración:")
I(r'''P5num[x_] = P5[x] /. par7 /. En -> 4/5;
rout = raices[[2]];
solb = First@NDSolve[{rr''[l] == 1/2 P5num'[rr[l]], rr[0] == rout, rr'[0] == 0},
    rr, {l, 0, 6}, WorkingPrecision -> 25, AccuracyGoal -> 18, PrecisionGoal -> 18];
{MinMax[Table[rr[l] /. solb, {l, 0, 6, 1/100}]],
 Max[Table[Abs[(rr'[l]^2 - P5num[rr[l]]) /. solb], {l, 0, 6, 1/100}]]}''')
N("r oscila entre 0.3973 y 2.1850 y el vínculo se cumple a ~3×10⁻¹¹ (en Python, 5×10⁻¹² relativo).")
I(r'''{jc, tc} = {Jc, thc} /. par7 // N;
Show[ParametricPlot3D[(rr[l] /. solb) {Sin[tc] Cos[jc l], Sin[tc] Sin[jc l], Cos[tc]}, {l, 0, 6},
   PlotStyle -> cRojo, PlotPoints -> 400],
 Graphics3D[{Opacity[0.15], Sphere[{0, 0, 0}, hor[[2]]], Opacity[0.3], Sphere[{0, 0, 0}, hor[[1]]]}],
 Boxed -> False, Axes -> True, AxesLabel -> {"x/M", "y/M", "z/M"}, PlotRange -> 2.6, Sequence @@ estilo]''')
N("Mismo dibujo que el panel (b) de cap7_galeria_ligadas: la roseta queda en el cono θ = θ_c "
  "(cos θ_c = −0.0797) y cruza r₊ y r₋ en cada ciclo.")

# ======================================================================
S("2. ¿Se puede destruir el horizonte? (ΔE exacto)")
X("Δ(r) = r²B(r) = −γr³ + r² − 2Mr + Q², con Q² = Q_e² + Q_m². El horizonte de eventos desaparece "
  "cuando r₋ y r₊ se juntan: **raíz doble**, Δ = Δ' = 0:")
I(r'''Delta[r_] := -\[Gamma] r^3 + r^2 - 2 M r + Q2;
ext = First@Solve[{Delta[r] == 0, D[Delta[r], r] == 0}, {M, Q2}]''')
F("M_ext = r_d − (3/2)γ r_d²,   Q² = r_d²(1 − 2γ r_d)")
X("Una partícula de carga q (solo eléctrica) que cruza r₊ hacia el futuro tiene E ≥ E_min = qQ_e/r₊. Si "
  "la absorbe, M → M + E y Q_e → Q_e + q. El horizonte se destruye si M + E < M_ext(Q_nuevo). Por eso "
  "ΔE = E_max − E_min con E_max = M_ext(Q_nuevo) − M.")
SS("Primer orden: no se puede (Wald)")
X("En el caso extremo, la derivada de M_ext respecto de Q_e coincide con E_min/q:")
I(r'''chequeo["∂M_ext/∂Q_e = Q_e/r_d",
 (D[M /. ext, r]/D[Q2 /. ext, r]) 2 Qe - Qe/r]''')
X("Por lo tanto ΔE = O(q²) para un agujero negro extremo: a primer orden la partícula no destruye el "
  "horizonte, también con Q_m y con quintaesencia.")
SS("Cálculo exacto")
I(r'''g0 = 5/10000; d0 = 1/10000;
Mext[Q2v_?NumericQ] := Module[{Q2p = SetPrecision[Q2v, 50], rd},
   rd = x /. FindRoot[x^2 (1 - 2 g0 x) == Q2p, {x, Sqrt[Q2p]}, WorkingPrecision -> 40];
   rd - 3/2 g0 rd^2];
dE[Mv_, Qev_, Qmv_, qv_] := Module[{hs},
   hs = Sort[x /. NSolve[-g0 x^3 + x^2 - 2 Mv x + Qev^2 + Qmv^2 == 0, x, Reals, WorkingPrecision -> 40]];
   Mext[(Qev + qv)^2 + Qmv^2] - Mv - qv Qev/hs[[2]]];
Qd = Q /. FindRoot[1 - Mext[Q^2] == d0, {Q, 1}, WorkingPrecision -> 30];
{"dión casi extremo, M = 1, q = 0.01", dE[1, 3/5 Qd, 4/5 Qd, 1/100],
 "RN-Q con Q = M − δ (como Tang y Zhang)", dE[1, 1 - d0, 0, 1/100],
 "M − M_ext en esa parametrización", 1 - Mext[(1 - d0)^2], "δ + γQ²/2", d0 + g0 (1 - d0)^2/2}''')
N("Valores del script de Python: ΔE = 1.602754×10⁻⁵ (dión casi extremo) y −8.8961×10⁻⁵ (Q = M − δ). "
  "Con Q = M − δ el agujero negro está a δ + γQ²/2 de la extremalidad, no a δ: con quintaesencia, "
  "M_ext ≈ Q − γQ²/2.")
SS("Segundo orden")
X("Con δ = M − M_ext(Q) y r₊ − r_d ≈ √(2δ r_d/(1 − 3γ r_d)):")
F("ΔE ≈ (qQ_e/r_d²)√(2δ r_d/(1−3γr_d)) + (q²/2)[1/r_d − Q_e²/(r_d³(1−3γr_d))] − δ")
I(r'''dE2[Qev_, Qmv_, qv_, Mv_] := Module[{rd, k, dd},
   rd = x /. FindRoot[x^2 (1 - 2 g0 x) == SetPrecision[Qev^2 + Qmv^2, 50], {x, 1}, WorkingPrecision -> 40];
   k = 1 - 3 g0 rd; dd = Mv - Mext[Qev^2 + Qmv^2];
   qv Qev/rd^2 Sqrt[2 dd rd/k] + qv^2/2 (1/rd - Qev^2/(rd^3 k)) - dd];
{dE[1, 3/5 Qd, 4/5 Qd, 1/100], dE2[3/5 Qd, 4/5 Qd, 1/100, 1]}''')
N("La diferencia (~8×10⁻⁷) es del orden siguiente, qQ_e δ/r_d².")

# ======================================================================
S("3. Carga en reposo: equilibrio y líneas de fuerza")
SS("Condición de equilibrio")
X("Con K = 0 la partícula queda en reposo donde V₊'(r) = 0, con V₊ = qQ_e/r + m√B:")
I(r'''qm = r^2 D[Bfun[r], r]/(2 Qe Sqrt[Bfun[r]]);
chequeo["γ = 0: q/m = (Mr − Q²)/(Q_e r √B)  (ec. 7 de Bini et al. con Q_m = 0)",
 (qm /. \[Gamma] -> 0) - (M r - Qe^2 - Qm^2)/(Qe r Sqrt[Bfun[r] /. \[Gamma] -> 0])]''')
I(r'''Assuming[r > Qt > Qe > 0,
 chequeo["dión extremo (M = Q = Q_t): q/m = Q_t/Q_e para todo r",
  (qm /. {\[Gamma] -> 0, M -> Qt, Qm -> Sqrt[Qt^2 - Qe^2]}) - Qt/Qe]]''')
I(r'''r /. FindRoot[(qm /. {M -> 1, Qe -> 12/25, Qm -> 16/25, \[Gamma] -> 1/20}) == 1/2, {r, 5}]''')
N("Sale 5.4169: es el r_U de la caída radial del Capítulo 7 (Fig. 7.2). El máximo de la barrera es el "
  "punto de equilibrio inestable de una carga en reposo.")
SS("Potencial de Léauté–Linet")
X("El potencial exacto de una carga de prueba q en reposo en r = b, θ = 0, en el fondo RN (γ = 0). Vale "
  "también para el dión, porque la ecuación de Maxwell estática solo ve la métrica, con Q² = Q_e² + Q_m²:")
I(r'''p2 = M^2 - Q^2;
phip = q/(b r) ((r - M) (b - M) - p2 Cos[th])/
     Sqrt[(r - M)^2 + (b - M)^2 - p2 - 2 (r - M) (b - M) Cos[th] + p2 Cos[th]^2] + q M/(b r);
BRN = 1 - 2 M/r + Q^2/r^2;
maxw = D[r^2 D[phip, r], r] + 1/(BRN Sin[th]) D[Sin[th] D[phip, th], th];
Max@Table[Abs[maxw /. {M -> 1, Q -> N[Qv, 40], b -> 3, q -> 1, r -> N[rv, 40], th -> N[tv, 40]}],
  {Qv, {3/10, 4/5, 19/20}}, {rv, {21/10, 4, 9}}, {tv, {1/5, 3/2, 29/10}}]''')
N("Residuo 0 con ~36 dígitos de exactitud: φ_p satisface Maxwell en el fondo.")
I(r'''{N[r phip /. {M -> 1, Q -> 4/5, b -> 3, q -> 1, th -> 1, r -> 10^8}, 20],
 chequeo["efecto Meissner: ∂_r φ_p = 0 en r = M si Q = M",
  Assuming[b > M > 0 && 0 < th < Pi, Simplify[(D[phip, r] /. Q -> M) /. r -> M]]]}''')
N("La carga total vista desde lejos es q (el término qM/(br) de Linet evita cargar el agujero negro), y "
  "en el caso extremo el campo radial de la partícula se anula sobre todo el horizonte: sus líneas de "
  "fuerza no lo atraviesan.")
SS("Líneas de fuerza (dión no extremo, Q_e = 0.48, Q_m = 0.64, b = 3, q = 0.1 Q_e)")
I(r'''valsNE = {M -> 1, Q -> 4/5, b -> 3, q -> 12/250};
phiTot = 12/25/r + phip /. valsNE;
{dr, dt} = {-D[phiTot, r], -D[phiTot, th]/(r^2 (BRN /. valsNE))};
campo = {Sin[th] dr + r Cos[th] dt, Cos[th] dr - r Sin[th] dt} /. {r -> Sqrt[X^2 + Z^2], th -> ArcCos[Z/Sqrt[X^2 + Z^2]]};
rpNE = 1 + Sqrt[1 - 16/25];
StreamPlot[campo, {X, -8, 8}, {Z, -8, 8}, RegionFunction -> (Sqrt[#1^2 + #2^2] > rpNE &),
 StreamPoints -> Fine, StreamStyle -> Black, Epilog -> {Disk[{0, 0}, rpNE], cRojo, PointSize[0.015], Point[{0, 3}]},
 FrameLabel -> {"X = r sin θ", "Z = r cos θ"}, Sequence @@ estilo]''')
N("Mismo campo que el panel (a) de cap7_bini_lineas: el punto silla queda sobre la carga, como en la "
  "Fig. 1 de Bini et al.")

nb.escribir(AQUI / "Capitulo7_Figuras_Referencias.nb")
