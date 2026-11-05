#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo4_Completo.nb: cuaderno comentado (estilo "Clase 1A
comentada") del Capitulo 4 de la tesina (Vector conservado de Poincare),
ecs. 4.1-4.27 y Figs. 4.1-4.2. Verificado antes en python/verificacion_capitulo4.py."""
import pathlib
from nbgen import Cuaderno

AQUI = pathlib.Path(__file__).resolve().parent
nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Capítulo 4 — Vector conservado de Poincaré")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico "
   "rodeado por quintaesencia» · Respaldo de las ecuaciones 4.1–4.27 y Figuras 4.1–4.2")
X("Idea del capítulo: en 1896, analizando los experimentos de Birkeland con partículas cargadas "
  "cerca de un imán, **Poincaré** demostró que una carga en el campo de un polo magnético puntual "
  "**no se mueve en un plano**, sino sobre la superficie de un **cono**. La razón es que la fuerza "
  "de Lorentz q v × B del monopolo no conserva el momento angular ordinario L⃗, pero sí la "
  "combinación **J⃗ = L⃗ − qQ_m r̂**: el momento angular mecánico más el momento angular "
  "\"almacenado\" en el campo electromagnético cruzado carga–monopolo (McDonald 2015). En este "
  "cuaderno se construye J⃗, se demuestra que se conserva, se identifica la constante de Carter K "
  "con |L⃗| y se obtiene el semiángulo θ_c del cono invariante.")
X("Cada resultado se compara con la ecuación impresa en la tesina usando `chequeo[...]`, que "
  "responde ✔ si la diferencia simplifica a cero. Las mismas identidades se verificaron antes en "
  "Python (python/verificacion_capitulo4.py).")

# ======================================================================
S("0. Preparación")
X("Se borran las definiciones previas, se fijan los supuestos de simplificación y se definen las "
  "mismas herramientas de los capítulos anteriores: `chequeo` (✔ o ⚠) y `ver` (notación "
  "matemática, con puntos para las derivadas respecto de τ).")
I(r'''ClearAll["Global`*"]''')
I(r'''$Assumptions = {0 < \[Theta][\[Tau]] < Pi, r[\[Tau]] > 0, 0 < \[Theta] < Pi, q \[Element] Reals, Qm \[Element] Reals,
   J \[Element] Reals, K > 0};''')
I(r'''chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]''')
I(r'''vis = {Derivative[1][f : (t | r | \[Theta] | \[Phi])][\[Tau]] :> OverDot[f],
   Derivative[2][f : (t | r | \[Theta] | \[Phi])][\[Tau]] :> OverDot[f, 2],
   (f : (t | r | \[Theta] | \[Phi]))[\[Tau]] :> f,
   Qm -> Subscript["Q", "m"], Jmod -> "\[ScriptCapitalJ]"};
ver[expr_] := TraditionalForm[expr /. vis]''')
X("Estilo de los gráficos de la tesina (EB Garamond, sin grillas) y parámetros de las figuras "
  "del capítulo: q = 0.5, Q_m = 0.64, K = 4 y J = 3 (los mismos de la Fig. 3.2).")
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 620};
SetOptions[#, Sequence @@ estilo, GridLines -> None] & /@ {Plot, ListLinePlot, LogLinearPlot};
SetOptions[#, Sequence @@ estilo] & /@ {ParametricPlot3D};
cEventos = RGBColor[0.85, 0.1, 0.1]; cCosmo = RGBColor[0.1, 0.25, 0.85];
parC = {q -> 1/2, Qm -> 16/25, K -> 4, J -> 3};''')
N("En este capítulo hay dos \"J\": **J** (sin flecha) es el momento angular canónico Π_φ, la "
  "constante de Hamilton-Jacobi del Capítulo 3, y **𝒥 = |J⃗|** es el módulo del vector de Poincaré. "
  "En el código el segundo se llama `Jmod`. Al final de la sección 3 se muestra que J es la "
  "componente z de J⃗.")

# ======================================================================
S("1. Vectores unitarios esféricos (ecs. 4.1–4.6)")
X("Los vectores unitarios de las coordenadas esféricas dependen sólo de (θ, φ), que ahora son "
  "funciones de τ a lo largo de la trayectoria.")
I(r'''rh = {Sin[\[Theta][\[Tau]]] Cos[\[Phi][\[Tau]]], Sin[\[Theta][\[Tau]]] Sin[\[Phi][\[Tau]]], Cos[\[Theta][\[Tau]]]};
thh = {Cos[\[Theta][\[Tau]]] Cos[\[Phi][\[Tau]]], Cos[\[Theta][\[Tau]]] Sin[\[Phi][\[Tau]]], -Sin[\[Theta][\[Tau]]]};
phh = {-Sin[\[Phi][\[Tau]]], Cos[\[Phi][\[Tau]]], 0};
chequeo["base ortonormal: r\[CircumflexAccent]\[CenterDot]\[Theta]\[CircumflexAccent] = r\[CircumflexAccent]\[CenterDot]\[Phi]\[CircumflexAccent] = \[Theta]\[CircumflexAccent]\[CenterDot]\[Phi]\[CircumflexAccent] = 0, normas 1",
  {rh . thh, rh . phh, thh . phh, rh . rh - 1, thh . thh - 1, phh . phh - 1}]''')
F("r̂ = (sin θ cos φ, sin θ sin φ, cos θ),  θ̂ = (cos θ cos φ, cos θ sin φ, −sin θ),  φ̂ = (−sin φ, cos φ, 0)        (4.1–4.3)")
X("Sus derivadas respecto de τ, por la regla de la cadena:")
I(r'''Column[{chequeo["4.4  dr\[CircumflexAccent]/d\[Tau] = \[Theta]' \[Theta]\[CircumflexAccent] + sin\[Theta] \[Phi]' \[Phi]\[CircumflexAccent]", D[rh, \[Tau]] - (\[Theta]'[\[Tau]] thh + Sin[\[Theta][\[Tau]]] \[Phi]'[\[Tau]] phh)],
  chequeo["4.5  d\[Theta]\[CircumflexAccent]/d\[Tau] = -\[Theta]' r\[CircumflexAccent] + cos\[Theta] \[Phi]' \[Phi]\[CircumflexAccent]", D[thh, \[Tau]] - (-\[Theta]'[\[Tau]] rh + Cos[\[Theta][\[Tau]]] \[Phi]'[\[Tau]] phh)],
  chequeo["4.6  d\[Phi]\[CircumflexAccent]/d\[Tau] = -sin\[Theta] \[Phi]' r\[CircumflexAccent] - cos\[Theta] \[Phi]' \[Theta]\[CircumflexAccent]", D[phh, \[Tau]] - (-Sin[\[Theta][\[Tau]]] \[Phi]'[\[Tau]] rh - Cos[\[Theta][\[Tau]]] \[Phi]'[\[Tau]] thh)]}]''')
F("dr̂/dτ = θ̇ θ̂ + sin θ φ̇ φ̂,    dθ̂/dτ = −θ̇ r̂ + cos θ φ̇ φ̂,    dφ̂/dτ = −sin θ φ̇ r̂ − cos θ φ̇ θ̂        (4.4–4.6)")

# ======================================================================
S("2. El momento angular orbital L⃗ (ecs. 4.7–4.12)")
X("L⃗ = r⃗ × v⃗, con la velocidad por unidad de masa. `Cross` es el producto vectorial. La "
  "velocidad tiene parte radial ṙ r̂ y parte angular r θ̇ θ̂ + r sin θ φ̇ φ̂, pero la radial no "
  "contribuye porque r⃗ × r̂ = 0.")
I(r'''pos = r[\[Tau]] rh;
vel = D[pos, \[Tau]];
Lv = Simplify[Cross[pos, vel]];
Column[{chequeo["4.7  L = r^2 \[Theta]' \[Phi]\[CircumflexAccent] - r^2 sin\[Theta] \[Phi]' \[Theta]\[CircumflexAccent]", Lv - (r[\[Tau]]^2 \[Theta]'[\[Tau]] phh - r[\[Tau]]^2 Sin[\[Theta][\[Tau]]] \[Phi]'[\[Tau]] thh)],
  chequeo["L \[UpTee] r\[CircumflexAccent] (no hay componente radial)", Lv . rh]}]''')
F("L⃗ = r² θ̇ φ̂ − r² sin θ φ̇ θ̂        (4.7)")
X("**Componente z.** Como φ̂_z = 0 y θ̂_z = −sin θ, L_z = r² sin²θ φ̇: exactamente la parte "
  "\"geométrica\" del momento canónico Π_φ = r² sin²θ φ̇ − qQ_m cos θ = J (ec. 3.28). La regla "
  "`phidotJ` reemplaza φ̇ usando esa conservación.")
I(r'''phidotJ = \[Phi]'[\[Tau]] -> (J + q Qm Cos[\[Theta][\[Tau]]])/(r[\[Tau]]^2 Sin[\[Theta][\[Tau]]]^2);
Column[{chequeo["4.8  L_z = r^2 sin^2\[Theta] \[Phi]'", Lv[[3]] - r[\[Tau]]^2 Sin[\[Theta][\[Tau]]]^2 \[Phi]'[\[Tau]]],
  chequeo["4.9  L_z = J + qQm cos\[Theta]", (Lv[[3]] /. phidotJ) - (J + q Qm Cos[\[Theta][\[Tau]]])]}]''')
F("L_z = r² sin²θ φ̇ = J + qQ_m cos θ        (4.8–4.9)")
N("L_z **no** es constante: depende de θ(τ), que oscila (Fig. 3.2). Lo que se conserva es la "
  "combinación con el término magnético, Π_φ = L_z − qQ_m cos θ = J.")
SS("Interpretación física de la constante de Carter")
X("Como θ̂ ⊥ φ̂, |L⃗|² es la suma de los cuadrados de las dos componentes. Reemplazando L_z se "
  "obtiene **exactamente** la expresión 3.31 de K²:")
I(r'''K2 = r[\[Tau]]^4 \[Theta]'[\[Tau]]^2 + (J + q Qm Cos[\[Theta][\[Tau]]])^2/Sin[\[Theta][\[Tau]]]^2;
L2 = Simplify[Lv . Lv];
Column[{ver[L2 == Simplify[L2 /. phidotJ]], chequeo["4.10\[Dash]4.11  |L|^2 = r^4 \[Theta]'^2 + (J + qQm cos\[Theta])^2/sin^2\[Theta] = K^2", (L2 /. phidotJ) - K2]}]''')
F("|L⃗|² = r⁴ θ̇² + L_z²/sin²θ = r⁴ θ̇² + [J + qQ_m cos θ]²/sin²θ = K²    ⇒    |L⃗| = K        (4.10–4.12)")
X("Es decir, la constante de separación K del método de Hamilton-Jacobi **no es sólo una "
  "constante matemática**: es el módulo del momento angular orbital ordinario. L⃗ cambia de "
  "dirección, pero no de largo.")

# ======================================================================
S("3. El vector de Poincaré J⃗ (ecs. 4.13–4.20)")
X("Se deriva L⃗ respecto de τ. Para eliminar las segundas derivadas se usan las ecuaciones de "
  "movimiento del Capítulo 3: la ecuación angular 3.30 da θ̈, y la conservación de Π_φ "
  "(d/dτ Π_φ = 0) da φ̈.")
I(r'''thddRule = \[Theta]''[\[Tau]] -> (-2 r[\[Tau]] r'[\[Tau]] \[Theta]'[\[Tau]] + r[\[Tau]]^2 Sin[\[Theta][\[Tau]]] Cos[\[Theta][\[Tau]]] \[Phi]'[\[Tau]]^2 + q Qm Sin[\[Theta][\[Tau]]] \[Phi]'[\[Tau]])/r[\[Tau]]^2;
phddRule = First@Solve[D[r[\[Tau]]^2 Sin[\[Theta][\[Tau]]]^2 \[Phi]'[\[Tau]] - q Qm Cos[\[Theta][\[Tau]]], \[Tau]] == 0, \[Phi]''[\[Tau]]];
{ver[thddRule], ver[phddRule]}''')
I(r'''dL = Simplify[D[Lv, \[Tau]] /. thddRule /. phddRule];
Column[{ver[dL], chequeo["4.13\[Dash]4.14  dL/d\[Tau] = qQm (\[Theta]' \[Theta]\[CircumflexAccent] + sin\[Theta] \[Phi]' \[Phi]\[CircumflexAccent]) = qQm dr\[CircumflexAccent]/d\[Tau]", dL - q Qm D[rh, \[Tau]]]}]''')
F("dL⃗/dτ = qQ_m (θ̇ θ̂ + sin θ φ̇ φ̂) = qQ_m dr̂/dτ        (4.13–4.14)")
X("Interpretación: es el **torque de la fuerza de Lorentz** del monopolo. Con el campo radial "
  "B⃗ = Q_m r⃗/r³, el torque r⃗ × (q v⃗ × B⃗) es exactamente qQ_m dr̂/dτ (identidad vectorial que se "
  "verifica aquí en el espacio plano).")
I(r'''Bmono = Qm pos/r[\[Tau]]^3;
chequeo["r \[Times] (q v \[Times] B) = qQm dr\[CircumflexAccent]/d\[Tau]", Simplify[Cross[pos, q Cross[vel, Bmono]] - q Qm D[rh, \[Tau]]]]''')
X("Como qQ_m es constante, la ecuación se integra de inmediato: L⃗ − qQ_m r̂ no cambia. Ése es el "
  "**vector de Poincaré**.")
F("dL⃗/dτ = qQ_m dr̂/dτ   ⇒   d/dτ (L⃗ − qQ_m r̂) = 0,    J⃗ ≡ L⃗ − qQ_m r̂        (4.15–4.16)")
I(r'''Jv = Lv - q Qm rh;
chequeo["4.15  dJ/d\[Tau] = 0 (las tres componentes)", Simplify[D[Jv, \[Tau]] /. thddRule /. phddRule]]''')
SS("Módulo de J⃗")
X("Como L⃗ ⊥ r̂ en todo instante, el término cruzado de |L⃗ − qQ_m r̂|² se anula:")
I(r'''J2 = Simplify[Jv . Jv /. phidotJ];
Column[{chequeo["4.17  |J|^2 = |L|^2 - 2qQm (L\[CenterDot]r\[CircumflexAccent]) + q^2Qm^2 = K^2 + q^2Qm^2", J2 - (K2 + q^2 Qm^2)]}]''')
F("𝒥² = |J⃗|² = |L⃗|² − 2qQ_m (L⃗·r̂) + q²Q_m² = K² + q²Q_m²    ⇒    𝒥 = √(K² + q²Q_m²)        (4.17–4.18)")
SS("Componente z de J⃗")
X("Con r̂_z = cos θ, la dependencia en θ se cancela **exactamente**, para cualquier trayectoria "
  "θ(τ): la componente z del vector de Poincaré es el momento angular canónico J.")
I(r'''chequeo["4.19\[Dash]4.20  J_z = L_z - qQm cos\[Theta] = J", (Jv[[3]] /. phidotJ) - J]''')
F("J_z = L_z − qQ_m r̂_z = J + qQ_m cos θ − qQ_m cos θ = J        (4.19–4.20)")

# ======================================================================
S("4. El cono invariante θ_c (ecs. 4.21–4.24)")
X("Como r̂ · L⃗ = 0 siempre, la proyección de r̂ sobre J⃗ es una **constante**:")
I(r'''chequeo["4.21  r\[CircumflexAccent]\[CenterDot]J = -qQm", rh . Jv + q Qm]''')
F("r̂ · J⃗ = r̂ · L⃗ − qQ_m (r̂ · r̂) = −qQ_m        (4.21)")
X("Como J⃗ es fijo (en módulo y dirección), el ángulo entre r̂ (que se mueve con la partícula) y J⃗ "
  "es constante: la partícula se mueve sobre la superficie de un **cono** de semiángulo θ_c "
  "alrededor de J⃗, y no alrededor del eje z, que es arbitrario.")
I(r'''Jmod = Sqrt[K^2 + q^2 Qm^2];
cosThc = -q Qm/Jmod;
thc = ArcCos[cosThc];
ver[{Subscript["\[Theta]", "c"] == thc}]''')
F("cos θ_c = r̂·J⃗/𝒥 = −qQ_m/𝒥 = −qQ_m/√(K² + q²Q_m²),    θ_c = arccos(−qQ_m/𝒥)        (4.22–4.24)")
X("**Comprobación con la ecuación polar 3.24.** En el marco alineado con J⃗ (donde J_z = 𝒥, es "
  "decir J = 𝒥), el cono es una órbita de θ constante: θ_c debe ser una **raíz doble** de "
  "Θ(θ) = K² − csc²θ (J + qQ_m cos θ)², es decir Θ(θ_c) = Θ'(θ_c) = 0. Así la partícula queda en "
  "θ = θ_c, sin oscilar.")
I(r'''ThetaPot[th_] := K^2 - Csc[th]^2 (J + q Qm Cos[th])^2;
chequeo["marco alineado (J = \[ScriptCapitalJ]): \[CapitalTheta](\[Theta]_c) = \[CapitalTheta]'(\[Theta]_c) = 0",
  Simplify[{ThetaPot[th], D[ThetaPot[th], th]} /. J -> Jmod /. th -> thc, q Qm > 0]]''')
X("Límite neutro q → 0: cos θ_c → 0, θ_c → π/2. Se recupera el plano ecuatorial.")
I(r'''chequeo["q -> 0:  \[Theta]_c -> \[Pi]/2", Limit[thc, q -> 0] - Pi/2]''')
X("Con los parámetros de la tesina:")
I(r'''{N[thc /. parC]/Degree, N[Jmod /. parC]}''')

# ======================================================================
S("5. Regímenes límite (ecs. 4.25–4.27)")
X("La apertura del cono depende de **un solo** parámetro adimensional, ε ≡ qQ_m/K: el cociente "
  "entre el acoplamiento carga–monopolo y el momento angular orbital. Con qQ_m = εK, "
  "cos θ_c = −ε/√(1 + ε²).")
I(r'''cosEps = Simplify[cosThc /. q -> \[Epsilon] K/Qm, K > 0]''')
SS("|K| ≫ |qQ_m|: domina el momento angular orbital")
X("Serie de Taylor en ε → 0 (`Series[..., {ε, 0, 5}]` desarrolla hasta orden ε⁵; `Normal` quita "
  "el O(ε⁶)):")
I(r'''Column[{ver[Series[cosEps, {\[Epsilon], 0, 5}]], ver[Series[ArcCos[cosEps], {\[Epsilon], 0, 4}]],
  chequeo["4.25", Normal[Series[cosEps, {\[Epsilon], 0, 4}]] - (-\[Epsilon] + \[Epsilon]^3/2)],
  chequeo["4.26", Normal[Series[ArcCos[cosEps], {\[Epsilon], 0, 4}]] - (Pi/2 + \[Epsilon] - \[Epsilon]^3/3)]}]''')
F("cos θ_c = −qQ_m/K + ½(qQ_m/K)³ + O(ε⁵),    θ_c ≈ π/2 + qQ_m/K − ⅓(qQ_m/K)³        (4.25–4.26)")
X("La serie 4.26 tiene una **forma cerrada exacta** (que no aparece en el texto): "
  "arccos(−ε/√(1+ε²)) = π/2 + arctan ε, y la serie de arctan ε es justamente ε − ε³/3 + … Es "
  "decir, θ_c = π/2 + arctan(qQ_m/K).")
X("Para demostrarlo para **todo** ε basta ver que la diferencia tiene derivada nula y vale 0 en "
  "ε = 0. `FullSimplify` no reconoce sola la identidad arcsin(ε/√(1+ε²)) = arctan ε.")
I(r'''difArc = ArcCos[cosEps] - (Pi/2 + ArcTan[\[Epsilon]]);
chequeo["\[Theta]_c = \[Pi]/2 + arctan(qQm/K)  (exacto, para todo \[Epsilon])", {Simplify[D[difArc, \[Epsilon]], \[Epsilon] \[Element] Reals], difArc /. \[Epsilon] -> 0}]''')
X("Es el régimen de partícula rápida o lejana, o de acoplamiento débil: el cono se abre casi "
  "hasta π/2 y la órbita es casi ecuatorial respecto de J⃗. El término lineal qQ_m/K es la "
  "inclinación de primer orden que induce el monopolo.")
SS("|K| ≪ |qQ_m|: domina el acoplamiento carga–monopolo")
X("Ahora el parámetro pequeño es η ≡ 1/ε = K/(qQ_m). Tomando q > 0 y Q_m > 0 (así Mathematica "
  "puede simplificar √(q²Q_m²) = qQ_m), cos θ_c = −1/√(1 + η²):")
I(r'''cosEta = Simplify[cosThc /. K -> \[Eta] q Qm, q > 0 && Qm > 0 && \[Eta] > 0];
Column[{ver[Series[cosEta, {\[Eta], 0, 4}]], chequeo["4.27 (qQm > 0)", Normal[Series[cosEta, {\[Eta], 0, 2}]] - (-(1 - \[Eta]^2/2))]}]''')
F("cos θ_c ≈ −sgn(qQ_m) [ 1 − ½ (K/qQ_m)² ]        (4.27)")
X("θ_c → 0 o π según el signo de qQ_m: el cono colapsa sobre el propio eje J⃗. En el caso exacto "
  "K = 0 (caída radial pura, Sección 7.2) cos θ_c = ∓1 y la partícula cae a lo largo de esa recta.")
I(r'''chequeo["K = 0:  cos\[Theta]_c = -1 (qQm > 0)", Simplify[cosThc /. K -> 0, q Qm > 0] + 1]''')
SS("Visualización de los dos regímenes")
X("θ_c exacto en función de ε (escala logarítmica, `LogLinearPlot`) junto a las dos "
  "aproximaciones. La transición entre el régimen \"casi ecuatorial\" y el \"casi axial\" ocurre en "
  "ε ~ 1, es decir |K| ~ |qQ_m|.")
I(r'''figReg = LogLinearPlot[{(Pi/2 + ArcTan[e])/Degree, (Pi/2 + e - e^3/3)/Degree, ArcCos[-(1 - 1/(2 e^2))]/Degree}, {e, 0.01, 100},
  Frame -> True, PlotRange -> {85, 185},
  PlotStyle -> {{Black, AbsoluteThickness[2]}, {cCosmo, Dashed}, {cEventos, Dashed}},
  FrameLabel -> {"\[Epsilon] = qQ_m/K", "\[Theta]_c (grados)"},
  PlotLegends -> Placed[LineLegend[{"exacto: \[Pi]/2 + arctan \[Epsilon]", "4.26 (\[Epsilon] \[RightArrow] 0)", "4.27 (\[Epsilon] \[RightArrow] \[Infinity])"}], {0.25, 0.8}],
  Epilog -> {Gray, Dotted, Line[{{Log[1], 85}, {Log[1], 185}}]},
  PlotLabel -> "Semi\[AAcute]ngulo del cono: r\[EAcute]gimen ecuatorial y r\[EAcute]gimen axial"]''')

# ======================================================================
S("6. Figura 4.1 — θ_c en función de la carga q")
X("Semiángulo del cono en función de q, con K = 4 y Q_m = 0.64 fijos. En q → 0 se recupera el "
  "plano ecuatorial (90°). El punto q = 0.5, que se usa en las demás figuras, se marca en rojo.")
I(r'''thcq[qq_] := ArcCos[-qq Qm/Sqrt[K^2 + qq^2 Qm^2]]/Degree /. parC;
fig41 = Plot[thcq[qq], {qq, -1, 1}, Frame -> True, PlotRange -> {70, 120}, PlotStyle -> {Black, AbsoluteThickness[2]},
  FrameLabel -> {"q", "\[Theta]_c (\[Degree])"},
  Epilog -> {Gray, Dashed, Line[{{-1, 90}, {1, 90}}], Red, PointSize[0.015], Point[{0.5, thcq[0.5]}],
    Text[Row[{"q = 0.5,  \[Theta]_c = ", NumberForm[thcq[0.5], {5, 3}], "\[Degree]"}], {0.5, thcq[0.5] + 4}],
    Black, Text["q \[RightArrow] 0:  \[Theta]_c \[RightArrow] 90\[Degree]", {-0.5, 93}]},
  PlotLabel -> "Semi\[AAcute]ngulo del cono invariante \[Theta]_c vs. q  (K = 4, Q_m = 0.64)"]''')
I(r'''chequeo["Fig. 4.1: \[Theta]_c(q = 0.5) = 94.574\[Degree]", Abs[thcq[0.5] - 94.574] < 10^-3]''')

# ======================================================================
S("7. Figura 4.2 — El cono visto desde dos marcos")
X("En el **marco alineado con J⃗** la partícula recorre un cono geométrico exacto, sin nutación. "
  "En el **marco original**, cuyo eje z no coincide con J⃗, el mismo movimiento se ve como una "
  "oscilación (nutación) de θ entre los bordes de la banda de la Fig. 3.2.")
SS("Movimiento en el marco alineado")
X("Se usa el **tiempo de Mino** λ, con dλ = dτ/r², que se introduce en el Capítulo 5. En el marco "
  "alineado (J = 𝒥 y θ = θ_c), la ecuación azimutal 3.25 da dφ'/dλ = r² φ̇ = (𝒥 + qQ_m cos θ_c)/"
  "sin²θ_c. Simplificando, el giro alrededor de J⃗ es **uniforme** con velocidad angular 𝒥.")
I(r'''chequeo["d\[Phi]'/d\[Lambda] = (\[ScriptCapitalJ] + qQm cos\[Theta]_c)/sin^2\[Theta]_c = \[ScriptCapitalJ]", (Jmod + q Qm cosThc)/(1 - cosThc^2) - Jmod]''')
X("El ángulo α entre J⃗ y el eje z original sale de J_z = J = 𝒥 cos α. Entonces θ, medido desde z, "
  "oscila entre θ_c − α y θ_c + α. Con los parámetros de la tesina deberían salir exactamente los "
  "bordes 52.96° y 136.19° de la Fig. 3.2.")
I(r'''alpha = ArcCos[J/Jmod];
{N[alpha /. parC]/Degree, N[(thc - alpha) /. parC]/Degree, N[(thc + alpha) /. parC]/Degree}''')
I(r'''chequeo["nutaci\[OAcute]n \[Theta]_c \[MinusPlus] \[Alpha] = 52.96\[Degree], 136.19\[Degree] (los bordes de la Fig. 3.2)",
  Max[Abs[Round[N[{thc - alpha, thc + alpha} /. parC]/Degree, 0.01] - {52.96, 136.19}]] < 10^-6]''')
X("La trayectoria angular: en el marco alineado r̂' = (sin θ_c cos 𝒥λ, sin θ_c sin 𝒥λ, cos θ_c). "
  "Para pasar al marco original se rota en α alrededor del eje y (`RotationMatrix[α, {0, 1, 0}]`).")
I(r'''{thcN, alN, JN} = N[{thc, alpha, Jmod} /. parC];
rAlin[l_] := {Sin[thcN] Cos[JN l], Sin[thcN] Sin[JN l], Cos[thcN]};
rOrig[l_] := RotationMatrix[alN, {0, 1, 0}] . rAlin[l];
thOrig[l_] := ArcCos[rOrig[l][[3]]];''')
X("**Comprobación clave:** el θ(λ) que resulta de rotar el cono debe satisfacer la ecuación polar "
  "3.24 escrita en tiempo de Mino, (dθ/dλ)² = Θ(θ), con J = 3 en el marco original. Se compara en "
  "200 instantes.")
I(r'''resid = Table[(thOrig'[l])^2 - (ThetaPot[thOrig[l]] /. parC), {l, 0.01, 2 Pi/JN - 0.01, (2 Pi/JN)/200}];
chequeo["(d\[Theta]/d\[Lambda])^2 = \[CapitalTheta](\[Theta]) en el marco original (m\[AAcute]x. residuo < 10^-8)", Max[Abs[resid]] < 10^-8]''')
X("Figura: se dibuja la **dirección** r̂(λ) de la partícula (la trayectoria angular sobre la "
  "esfera unitaria). A la izquierda el marco alineado: cono gris, J⃗ en rojo y la trayectoria en "
  "azul. A la derecha el mismo movimiento con el eje z original (negro). Como θ_c = 94.57° apenas "
  "supera 90°, el cono es **casi plano**. `GeometricTransformation` rota el cono para dibujarlo en "
  "el marco original.")
I(r'''cono[R_] := ParametricPlot3D[{u Sin[thcN] Cos[p], u Sin[thcN] Sin[p], u Cos[thcN]}, {u, 0, R}, {p, 0, 2 Pi},
   Mesh -> None, PlotStyle -> Directive[Gray, Opacity[0.25]]];
flecha[v_, col_] := Graphics3D[{col, Thickness[0.008], Arrowheads[0.05], Arrow[{{0, 0, 0}, v}]}];
izq = Show[cono[1.2], ParametricPlot3D[rAlin[l], {l, 0, 2 Pi/JN}, PlotStyle -> Directive[cCosmo, AbsoluteThickness[3]]],
   flecha[{0, 0, 1.4}, Red], Graphics3D[{Red, Text[Style["J", Bold, 16], {0, 0, 1.55}]}],
   PlotRange -> 1.6, Boxed -> False, Axes -> False, ViewPoint -> {2.5, -1.5, 1.0}, ImageSize -> 420,
   PlotLabel -> Column[{"Marco alineado con el vector de Poincar\[EAcute]", Row[{"cono perfecto, \[Theta]_c = ", NumberForm[thcN/Degree, {5, 3}], "\[Degree], sin nutaci\[OAcute]n"}]}, Alignment -> Center]];
der = Show[ParametricPlot3D[rOrig[l], {l, 0, 2 Pi/JN}, PlotStyle -> Directive[cCosmo, AbsoluteThickness[3]]],
   Graphics3D[{GeometricTransformation[First@cono[1.2], RotationMatrix[alN, {0, 1, 0}]]}],
   flecha[RotationMatrix[alN, {0, 1, 0}] . {0, 0, 1.4}, Red], flecha[{0, 0, 1.4}, Black],
   Graphics3D[{Black, Text[Style["z", Bold, 16], {0, 0, 1.55}]}],
   PlotRange -> 1.6, Boxed -> False, Axes -> False, ViewPoint -> {2.5, -1.5, 1.0}, ImageSize -> 420,
   PlotLabel -> Column[{"Mismo movimiento, visto desde el eje z original", "\[Theta] nuta entre 52.96\[Degree] y 136.19\[Degree]"}, Alignment -> Center]];
fig42 = GraphicsRow[{izq, der}, ImageSize -> 900]''')
X("θ(λ) en el marco original: oscila entre θ_c − α y θ_c + α, con período 2π/𝒥 en tiempo de Mino "
  "(es el resultado del Capítulo 5).")
I(r'''Plot[thOrig[l]/Degree, {l, 0, 2 (2 Pi/JN)}, Frame -> True, PlotStyle -> {cCosmo, AbsoluteThickness[2]},
  FrameLabel -> {"\[Lambda] (tiempo de Mino)", "\[Theta] (grados)"}, PlotRange -> {40, 150},
  Epilog -> {Gray, Dashed, Line[{{0, (thcN - alN)/Degree}, {4 Pi/JN, (thcN - alN)/Degree}}], Line[{{0, (thcN + alN)/Degree}, {4 Pi/JN, (thcN + alN)/Degree}}],
    Dotted, Line[{{0, thcN/Degree}, {4 Pi/JN, thcN/Degree}}]},
  PlotLabel -> "Nutaci\[OAcute]n de \[Theta] vista desde el eje z original", ImageSize -> 520]''')

# ======================================================================
S("8. (extra) J⃗ se conserva a lo largo de una órbita real")
X("Visualización adicional, que no es una figura de la tesina. Se integra numéricamente una "
  "órbita completa del Capítulo 3 (las ecuaciones de Euler-Lagrange en B(r) con M = 1, Q = 0.8, "
  "γ = 0.05, órbita de dispersión E = 0.85, K = 4, J = 3) y se evalúan L⃗ y J⃗ a lo largo de ella. "
  "L⃗ cambia de dirección (precesa); J⃗ queda fijo.")
I(r'''par = {M -> 1, Q -> 4/5, Qe -> 12/25, Qm -> 16/25, \[Gamma] -> 1/20, m -> 1, q -> 1/2, K -> 4, J -> 3, En -> 85/100};
Bfun = Function[x, 1 - 2 M/x + Q^2/x^2 - \[Gamma] x];
Xc = {t[\[Tau]], r[\[Tau]], \[Theta][\[Tau]], \[Phi][\[Tau]]}; Xd = D[Xc, \[Tau]];
gX = DiagonalMatrix[{-B[r[\[Tau]]], 1/B[r[\[Tau]]], r[\[Tau]]^2, r[\[Tau]]^2 Sin[\[Theta][\[Tau]]]^2}];
Lag = 1/2 Xd . gX . Xd + q {-Qe/r[\[Tau]], 0, 0, -Qm Cos[\[Theta][\[Tau]]]} . Xd;
EL = Table[D[D[Lag, Xd[[i]]], \[Tau]] - D[Lag, Xc[[i]]], {i, 4}] /. B -> Bfun /. par;''')
X("Condiciones iniciales en r₀ = 10, θ₀ = π/2, con la partícula entrando. Son las mismas del "
  "Capítulo 3, sacadas de las integrales primeras 3.16, 3.24, 3.25 y 3.26.")
I(r'''r0 = 10; th0 = Pi/2;
ic = {t[0] == 0, r[0] == r0, \[Theta][0] == th0, \[Phi][0] == 0,
   t'[0] == ((En - q Qe/r0)/Bfun[r0] /. par),
   r'[0] == -Sqrt[(En - q Qe/r0)^2 - Bfun[r0] (m^2 + K^2/r0^2) /. par],
   \[Theta]'[0] == Sqrt[ThetaPot[th0] /. par]/r0^2,
   \[Phi]'[0] == ((J + q Qm Cos[th0])/(r0^2 Sin[th0]^2) /. par)};
solN = First@NDSolve[Join[Thread[EL == 0], ic, {WhenEvent[r[\[Tau]] > 12, "StopIntegration"]}],
   {t, r, \[Theta], \[Phi]}, {\[Tau], 0, 200}, AccuracyGoal -> 14, PrecisionGoal -> 14, WorkingPrecision -> 25];
tauF = (r /. solN)["Domain"][[1, 2]]''')
I(r'''LvN[s_?NumericQ] := Lv /. solN /. \[Tau] -> s;
JvN[s_?NumericQ] := (Lv - q Qm rh /. par) /. solN /. \[Tau] -> s;
tab = Table[{s, LvN[s], JvN[s]}, {s, 0, tauF, tauF/300}];
Jref = JvN[0];
{N[Jref], N[Norm[Jref]], N[Sqrt[16 + (8/25)^2]]}''')
I(r'''Column[{chequeo["J constante a lo largo de la \[OAcute]rbita (desviaci\[OAcute]n < 10^-8)", Max[Norm[#[[3]] - Jref] & /@ tab] < 10^-8],
  chequeo["|J| = Sqrt[K^2 + q^2Qm^2] y J_z = J = 3", Max[Abs[{Norm[Jref] - Sqrt[16 + (8/25)^2], Jref[[3]] - 3}]] < 10^-8],
  chequeo["|L| = K = 4 en todo instante (L s\[OAcute]lo gira)", Max[Abs[Norm[#[[2]]] - 4] & /@ tab] < 10^-8]}]''')
I(r'''ListLinePlot[Join[Table[{#[[1]], #[[2, k]]} & /@ tab, {k, 3}], Table[{#[[1]], #[[3, k]]} & /@ tab, {k, 3}]],
  PlotStyle -> {{cCosmo, Dashed}, {cEventos, Dashed}, {Black, Dashed}, cCosmo, cEventos, Black},
  Frame -> True, FrameLabel -> {"\[Tau]", None},
  PlotLegends -> {"L_x", "L_y", "L_z", "J_x", "J_y", "J_z"},
  PlotLabel -> "Componentes de L (segmentadas, var\[IAcute]an) y de J (continuas, constantes)", ImageSize -> 620]''')

# ======================================================================
S("9. Resumen")
I(r'''Grid[Prepend[{Style[#1, Gray], Style[ver[#2], 15]} & @@@ {
    {"4.7", "L" == r^2 OverDot[\[Theta]] "\[Phi]\[CircumflexAccent]" - r^2 Sin[\[Theta]] OverDot[\[Phi]] "\[Theta]\[CircumflexAccent]"},
    {"4.9", Subscript["L", "z"] == J + q Qm Cos[\[Theta]]},
    {"4.12", "|L|" == K},
    {"4.15", "dL/d\[Tau]" == q Qm "dr\[CircumflexAccent]/d\[Tau]"},
    {"4.16", "J" == "L" - q Qm "r\[CircumflexAccent]"},
    {"4.18", "\[ScriptCapitalJ]" == Jmod},
    {"4.20", Subscript["J", "z"] == J},
    {"4.21", "r\[CircumflexAccent]\[CenterDot]J" == -q Qm},
    {"4.23", Cos[Subscript["\[Theta]", "c"]] == cosThc},
    {"4.26", Subscript["\[Theta]", "c"] == Pi/2 + ArcTan[q Qm/K]}},
   {Style["Ec.", Bold], Style["Resultado obtenido", Bold]}],
 Alignment -> Left, Frame -> All, FrameStyle -> LightGray, Spacings -> {2, 1}]''')
X("**Conclusión:** se demostró, usando las ecuaciones de movimiento del Capítulo 3, que "
  "J⃗ = L⃗ − qQ_m r̂ se conserva; que la constante de Carter es K = |L⃗|; que 𝒥 = √(K² + q²Q_m²) y "
  "J_z = J; y que la partícula se mueve sobre un cono de semiángulo θ_c = arccos(−qQ_m/𝒥) "
  "alrededor de J⃗ (94.574° con los parámetros de la tesina). Resultados adicionales que no están "
  "explícitos en el texto: la forma cerrada θ_c = π/2 + arctan(qQ_m/K); la nutación vista desde z, "
  "θ_c ∓ α con cos α = J/𝒥, que reproduce exactamente la banda de la Fig. 3.2; y la conservación "
  "numérica de J⃗ a lo largo de una órbita real.")

nb.escribir(AQUI / "Capitulo4_Completo.nb")
