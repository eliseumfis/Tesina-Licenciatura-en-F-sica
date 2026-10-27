#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo3_Completo.nb: cuaderno comentado (estilo "Clase 1A
comentada") del Capitulo 3 de la tesina (Dinamica de particulas cargadas),
ecs. 3.1-3.40 y Figs. 3.1-3.2, mas una integracion numerica de Euler-Lagrange.
Todas las identidades se verificaron antes en python/verificacion_capitulo3.py."""
import pathlib
from nbgen import Cuaderno

AQUI = pathlib.Path(__file__).resolve().parent
nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Capítulo 3 — Dinámica de partículas cargadas")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico "
   "rodeado por quintaesencia» · Respaldo de las ecuaciones 3.1–3.40 y Figuras 3.1–3.2")
X("Idea del capítulo: una partícula de prueba de masa m y carga **eléctrica** q se mueve en la "
  "geometría del Capítulo 2, donde el agujero negro tiene carga eléctrica Q_e y magnética Q_m. "
  "Se obtienen sus **cuatro ecuaciones de movimiento** de dos maneras independientes: separando "
  "la ecuación de **Hamilton-Jacobi** (aparece la constante de Carter K) y con las ecuaciones de "
  "**Euler-Lagrange**. Que ambos caminos coincidan es la verificación cruzada del capítulo. En el "
  "camino aparecen el **potencial efectivo** V±(r), que controla el movimiento radial, y el "
  "**potencial polar** Θ(θ), que muestra que la carga no se mueve en un plano.")
X("Cada resultado se compara con la ecuación impresa en la tesina usando `chequeo[...]`, que "
  "responde ✔ si la diferencia simplifica a cero. Las mismas identidades se verificaron antes en "
  "Python (python/verificacion_capitulo3.py).")

# ======================================================================
S("0. Preparación")
X("Se borran todas las definiciones previas, para que el cuaderno no dependa de lo que se haya "
  "evaluado antes en la sesión.")
I(r'''ClearAll["Global`*"]''')
X("`$Assumptions` son los supuestos que usan por defecto `Simplify` y `FullSimplify`. "
  "Físicamente: r > 0 (estamos fuera de la singularidad), 0 < θ < π (fuera del eje polar, donde "
  "las coordenadas esféricas son singulares) y todas las cargas y constantes de movimiento son "
  "reales.")
I(r'''$Assumptions = {r > 0, 0 < \[Theta] < Pi, M > 0, Q > 0, Qe \[Element] Reals, Qm \[Element] Reals,
   \[Gamma] > 0, q \[Element] Reals, m >= 0, En \[Element] Reals, J \[Element] Reals, K \[Element] Reals};''')
N("La energía se llama **En** en el código, no E: en Mathematica `E` es el número de Euler "
  "e = 2.718…, un símbolo protegido. En las ecuaciones mostradas aparece igual como E.")
X("`chequeo[etiqueta, expr]` simplifica `expr` (o una lista de expresiones) y devuelve ✔ si todo "
  "da 0 (o True). Si no, devuelve ⚠ junto con el residuo, para ver qué falló.")
I(r'''chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]''')
X("`ver[expr]` es solo para **mostrar**: pasa a notación matemática (`TraditionalForm`), escribe "
  "las derivadas respecto de τ con punto (ṙ, θ̇, …), quita el argumento τ y pone subíndices "
  "reales (Q_e, Q_m). Nunca se usa dentro de un cálculo. La regla `:>` (RuleDelayed) con un "
  "patrón `f : (t | r | θ | φ)` se aplica a cualquiera de las cuatro coordenadas.")
I(r'''vis = {Derivative[1][f : (t | r | \[Theta] | \[Phi])][\[Tau]] :> OverDot[f],
   Derivative[2][f : (t | r | \[Theta] | \[Phi])][\[Tau]] :> OverDot[f, 2],
   (f : (t | r | \[Theta] | \[Phi]))[\[Tau]] :> f,
   Qe -> Subscript["Q", "e"], Qm -> Subscript["Q", "m"], En -> "E"};
ver[expr_] := TraditionalForm[expr /. vis]''')
X("Estilo de los gráficos de la tesina: texto en **EB Garamond** y **sin grillas**. "
  "`SetOptions` cambia las opciones por defecto de cada función de gráficos.")
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 620};
SetOptions[#, Sequence @@ estilo, GridLines -> None] & /@ {Plot, ListLinePlot, ListLogPlot, ParametricPlot};
SetOptions[#, Sequence @@ estilo] & /@ {Plot3D, ParametricPlot3D};
cEventos = RGBColor[0.85, 0.1, 0.1]; cCosmo = RGBColor[0.1, 0.25, 0.85];''')
X("Parámetros por defecto de la tesina, como números **exactos** (racionales), para que los "
  "chequeos simbólicos sean exactos: M = 1, Q = 0.8 con Q_e = 0.48 y Q_m = 0.64 (de modo que "
  "Q_e² + Q_m² = Q²), γ = 0.05, m = 1 y q = 0.5.")
I(r'''par = {M -> 1, Q -> 4/5, Qe -> 12/25, Qm -> 16/25, \[Gamma] -> 1/20, m -> 1, q -> 1/2};
chequeo["Qe^2 + Qm^2 = Q^2", (Qe^2 + Qm^2 - Q^2) /. par]''')
X("La función lapso del Capítulo 2 (ec. 2.32). Se define como función pura (`Function`), para "
  "poder reemplazar el símbolo genérico B por ella cuando haga falta: `expr /. B -> Bfun`.")
I(r'''Bfun = Function[x, 1 - 2 M/x + Q^2/x^2 - \[Gamma] x]''')

# ======================================================================
S("1. El lagrangiano de una carga en el campo del agujero negro")
X("Una partícula libre en relatividad general sigue geodésicas, generadas por el lagrangiano "
  "½ g_μν ẋ^μ ẋ^ν. Si además tiene carga q, el **acoplamiento mínimo** con el campo "
  "electromagnético agrega un término **lineal** en la velocidad, q A_μ ẋ^μ (el análogo "
  "relativista de −qφ + q v·A). Aquí τ es el tiempo propio (parámetro afín), ẋ^μ = dx^μ/dτ, y "
  "m ∈ {0, 1} normaliza la cuadrivelocidad: m = 1 para partículas masivas y m = 0 para fotones. "
  "Con esta normalización E, J y K son cantidades **por unidad de masa**.")
F("L = ½ g_μν ẋ^μ ẋ^ν + q A_μ ẋ^μ        (3.1)")
X("Las coordenadas de la partícula son funciones de τ: x^μ(τ) = (t(τ), r(τ), θ(τ), φ(τ)). "
  "`D[Xc, τ]` deriva cada componente de la lista.")
I(r'''Xc = {t[\[Tau]], r[\[Tau]], \[Theta][\[Tau]], \[Phi][\[Tau]]};
Xd = D[Xc, \[Tau]];
ver[Xd]''')
X("La métrica del Capítulo 2 (ec. 2.4), evaluada sobre la trayectoria:")
I(r'''gX = DiagonalMatrix[{-B[r[\[Tau]]], 1/B[r[\[Tau]]], r[\[Tau]]^2, r[\[Tau]]^2 Sin[\[Theta][\[Tau]]]^2}];
ver[MatrixForm[gX]]''')
X("El cuadripotencial diónico (ec. 2.15): A_t = −Q_e/r es el potencial de Coulomb de la carga "
  "eléctrica, y A_φ = −Q_m cos θ es el potencial del **monopolo magnético**, cuyo campo es radial, "
  "B^r = Q_m/r². Esta elección de A_φ es singular sobre el eje (la **cuerda de Dirac**, Apéndice C), "
  "pero el campo F_μν es regular.")
I(r'''AX = {-Qe/r[\[Tau]], 0, 0, -Qm Cos[\[Theta][\[Tau]]]};
ver[AX]''')
X("El lagrangiano completo. `Xd . gX . Xd` es la contracción g_μν ẋ^μ ẋ^ν y `AX . Xd` es A_μ ẋ^μ.")
I(r'''L = 1/2 Xd . gX . Xd + q AX . Xd;
ver[L]''')
F("L = ½[−B(r) ṫ² + ṙ²/B(r) + r² θ̇² + r² sin²θ φ̇²] − (qQ_e/r) ṫ − qQ_m cos θ φ̇        (3.2)")
I(r'''chequeo["3.2", L - (1/2 (-B[r[\[Tau]]] t'[\[Tau]]^2 + r'[\[Tau]]^2/B[r[\[Tau]]] + r[\[Tau]]^2 \[Theta]'[\[Tau]]^2 +
      r[\[Tau]]^2 Sin[\[Theta][\[Tau]]]^2 \[Phi]'[\[Tau]]^2) - q Qe/r[\[Tau]] t'[\[Tau]] - q Qm Cos[\[Theta][\[Tau]]] \[Phi]'[\[Tau]])]''')

SS("Momento canónico y momento cinético")
X("El **momento canónico** se define como en mecánica clásica, Π_μ = ∂L/∂ẋ^μ. Por el término "
  "de acoplamiento **no** es la cuadrivelocidad: incluye una parte que pertenece al campo, "
  "Π_μ = u_μ + qA_μ. La parte \"mecánica\" es el **momento cinético** π_μ = Π_μ − qA_μ = u_μ.")
F("Π_μ ≡ ∂L/∂ẋ^μ = g_μν ẋ^ν + qA_μ = u_μ + qA_μ        (3.5)")
I(r'''Pcan = D[L, #] & /@ Xd;
ver[Column[Pcan]]''')
I(r'''pcin = Simplify[Pcan - q AX];
Column[{chequeo["3.5  \[CapitalPi]_\[Mu] = g_\[Mu]\[Nu] xdot^\[Nu] + q A_\[Mu]", Pcan - (gX . Xd + q AX)],
  chequeo["\[Pi]_\[Mu] = \[CapitalPi]_\[Mu] - q A_\[Mu] = u_\[Mu]", pcin - gX . Xd]}]''')
X("El **hamiltoniano** se obtiene con la transformada de Legendre H = Π_μ ẋ^μ − L. El término "
  "lineal q A_μ ẋ^μ se cancela, y queda H = ½ g^μν π_μ π_ν: la carga sólo entra a través del "
  "momento cinético. Como L no depende explícitamente de τ, H se conserva, y su valor lo fija la "
  "normalización de la cuadrivelocidad, H = −m²/2. Ésta es la **condición de capa de masa**.")
I(r'''H = Simplify[Pcan . Xd - L];
Column[{ver[H], chequeo["H = 1/2 g^\[Mu]\[Nu] \[Pi]_\[Mu] \[Pi]_\[Nu]", H - 1/2 pcin . Inverse[gX] . pcin]}]''')
F("g^μν π_μ π_ν = −m²        (3.6)")
F("g^μν (Π_μ − qA_μ)(Π_ν − qA_ν) + m² = 0        (3.7)")
N("El término de acoplamiento es lineal en la velocidad, por eso desaparece de H: un campo "
  "magnético no hace trabajo sobre la carga. La interacción entra sólo a través del reemplazo "
  "Π → Π − qA (\"acoplamiento mínimo\").")

# ======================================================================
S("2. Ecuación de Hamilton-Jacobi y separación de variables")
X("En el formalismo de Hamilton-Jacobi se busca una función S(x^μ) (la **función principal de "
  "Hamilton**) cuyo gradiente da el momento canónico, Π_μ = ∂S/∂x^μ (ec. 3.3). Reemplazando en la "
  "capa de masa 3.7 se obtiene una sola ecuación en derivadas parciales para S.")
F("g^μν (∂S/∂x^μ − qA_μ)(∂S/∂x^ν − qA_ν) + m² = 0        (3.8)")
X("Ahora S es una función del espacio-tiempo, así que se trabaja con coordenadas **estáticas** "
  "(t, r, θ, φ), no con funciones de τ. `Inverse[g]` da la métrica inversa g^μν.")
I(r'''xs = {t, r, \[Theta], \[Phi]};
g = DiagonalMatrix[{-B[r], 1/B[r], r^2, r^2 Sin[\[Theta]]^2}];
gi = Inverse[g];
As = {-Qe/r, 0, 0, -Qm Cos[\[Theta]]};
ver[MatrixForm[gi]]''')
X("`D[S[t, r, θ, φ], #] & /@ xs` es el gradiente de S: una función pura que deriva respecto de "
  "cada coordenada de la lista.")
I(r'''gradS = D[S[t, r, \[Theta], \[Phi]], #] & /@ xs;
HJ = (gradS - q As) . gi . (gradS - q As) + m^2;
ver[HJ == 0]''')
F("−(1/B)(∂_t S + qQ_e/r)² + B (∂_r S)² + (∂_θ S)²/r² + (∂_φ S + qQ_m cos θ)²/(r² sin²θ) + m² = 0        (3.9)")
I(r'''chequeo["3.9", HJ - (-1/B[r] (D[S[t, r, \[Theta], \[Phi]], t] + q Qe/r)^2 + B[r] D[S[t, r, \[Theta], \[Phi]], r]^2 +
    D[S[t, r, \[Theta], \[Phi]], \[Theta]]^2/r^2 + (D[S[t, r, \[Theta], \[Phi]], \[Phi]] + q Qm Cos[\[Theta]])^2/(r^2 Sin[\[Theta]]^2) + m^2)]''')
X("t y φ son **coordenadas cíclicas**: ni la métrica (el espacio-tiempo es estático y tiene "
  "simetría axial) ni el potencial A_μ dependen de ellas. Lo segundo es importante: con otra "
  "elección de gauge que dependiera de φ se perdería la separabilidad.")
I(r'''chequeo["\[PartialD]_t y \[PartialD]_\[Phi] de g y de A son cero", {D[g, t], D[g, \[Phi]], D[As, t], D[As, \[Phi]]}]''')
X("Por eso S depende linealmente de t y de φ, y el resto se separa en una parte radial S_r(r) y "
  "una polar S_θ(θ). E = −∂_t S es la **energía** (constante asociada a la estaticidad) y "
  "J = ∂_φ S es el **momento angular generalizado** en torno al eje z (incluye la parte del campo).")
F("S(t, r, θ, φ) = −E t + S_r(r) + S_θ(θ) + J φ        (3.10)")
I(r'''ansatz = Function[{t, r, \[Theta], \[Phi]}, -En t + Sr[r] + S\[Theta][\[Theta]] + J \[Phi]];
HJ311 = HJ /. S -> ansatz;
ver[HJ311 == 0]''')
F("−(1/B)(E − qQ_e/r)² + B (S_r')² + (S_θ')²/r² + (J + qQ_m cos θ)²/(r² sin²θ) + m² = 0        (3.11)")
I(r'''chequeo["3.11", HJ311 - (-1/B[r] (En - q Qe/r)^2 + B[r] Sr'[r]^2 + S\[Theta]'[\[Theta]]^2/r^2 +
    (J + q Qm Cos[\[Theta]])^2/(r^2 Sin[\[Theta]]^2) + m^2)]''')
X("**Separación de variables.** Multiplicando por r², la ecuación se escribe como (algo que sólo "
  "depende de r) + (algo que sólo depende de θ) = 0. Como r y θ son independientes, cada parte "
  "debe ser constante: ésa es la **constante de Carter** K² (Carter 1968). En el Capítulo 4 se "
  "ve que K es el módulo del vector conservado de Poincaré, el momento angular total "
  "incluyendo el del campo.")
I(r'''radial = -r^2/B[r] (En - q Qe/r)^2 + r^2 B[r] Sr'[r]^2 + r^2 m^2;
angular = S\[Theta]'[\[Theta]]^2 + Csc[\[Theta]]^2 (J + q Qm Cos[\[Theta]])^2;
Column[{chequeo["3.12  r^2 (3.11) = [parte radial] + [parte polar]", Expand[r^2 HJ311] - Expand[radial + angular]],
  chequeo["la parte radial no depende de \[Theta] y la polar no depende de r", FreeQ[radial, \[Theta]] && FreeQ[angular, r]]}]''')
F("−(r²/B)(E − qQ_e/r)² + r² B (S_r')² + r² m² = −K²        (3.13)")
F("−(S_θ')² − csc²θ (J + qQ_m cos θ)² = −K²        (3.14)")
X("Despejando (S_r')² de 3.13 (la parte radial es a(r) + r² B (S_r')²):")
I(r'''SrP2 = Simplify[(-K^2 - (radial /. Sr'[r] -> 0))/(r^2 B[r])];
ver[Sr'[r]^2 == SrP2]''')
F("(S_r')² = [ (E − qQ_e/r)² − B(r)(m² + K²/r²) ] / B(r)²        (3.15)")
I(r'''chequeo["3.15", SrP2 - ((En - q Qe/r)^2 - B[r] (m^2 + K^2/r^2))/B[r]^2]''')

# ======================================================================
S("3. Ecuación radial y potencial efectivo")
X("La velocidad radial es ṙ = g^rr π_r, con π_r = ∂_r S − qA_r = S_r' (porque A_r = 0) y "
  "g^rr = B. Por lo tanto ṙ = B S_r' y ṙ² = B² (S_r')².")
I(r'''rdot2 = Simplify[gi[[2, 2]]^2 SrP2];
ver[OverDot[r]^2 == rdot2]''')
F("ṙ² = (E − qQ_e/r)² − B(r)(m² + K²/r²)        (3.16)")
I(r'''chequeo["3.16", rdot2 - ((En - q Qe/r)^2 - B[r] (m^2 + K^2/r^2))]''')
X("Lectura física: E − qQ_e/r es la energía \"disponible\" una vez descontada la energía "
  "potencial electrostática, y B(r)(m² + K²/r²) reúne la gravitación (B) y la barrera "
  "centrífuga (K²/r²). La ecuación es formalmente la misma que en Reissner-Nordström (Olivares "
  "et al. 2011); la quintaesencia entra sólo a través de B(r).")
X("Expandiendo el cuadrado y agrupando en W(r) todo lo que no depende de E:")
F("ṙ² = E² − 2qQ_eE/r − W(r),    W(r) ≡ B(r)(m² + K²/r²) − q²Q_e²/r²        (3.18–3.19)")
I(r'''W = B[r] (m^2 + K^2/r^2) - q^2 Qe^2/r^2;
chequeo["3.18", rdot2 - (En^2 - 2 q Qe En/r - W)]''')
X("**Potencial efectivo.** ṙ² es una cuadrática en E. Sus dos raíces son las ramas V±(r) del "
  "potencial, y ṙ² = (E − V₊)(E − V₋). El movimiento está permitido donde ṙ² ≥ 0, es decir "
  "E ≥ V₊ o E ≤ V₋. Para partículas que avanzan hacia el futuro fuera del horizonte la rama "
  "relevante es V₊; V₋ corresponde a las soluciones de energía negativa (Pugliese et al. 2011).")
I(r'''raicesE = En /. Solve[rdot2 == 0, En];
ver[raicesE]''')
I(r'''Vp = q Qe/r + Sqrt[B[r] (m^2 + K^2/r^2)];
Vm = q Qe/r - Sqrt[B[r] (m^2 + K^2/r^2)];
Column[{chequeo["3.20  V\[PlusMinus] = qQe/r \[PlusMinus] Sqrt[q^2Qe^2/r^2 + W]", {Vp - (q Qe/r + Sqrt[q^2 Qe^2/r^2 + W]), Vm - (q Qe/r - Sqrt[q^2 Qe^2/r^2 + W])}],
  chequeo["V+ y V- anulan rdot^2", {rdot2 /. En -> Vp, rdot2 /. En -> Vm}],
  chequeo["3.17  rdot^2 = (E - V+)(E - V-)", Expand[(En - Vp) (En - Vm)] - Expand[rdot2]]}]''')
F("V±(r) = qQ_e/r ± √( B(r)(m² + K²/r²) )        (3.21)")
X("En los horizontes B = 0 y las dos ramas se tocan: V₊ = V₋ = qQ_e/r.")
I(r'''chequeo["V+ = V- = qQe/r donde B = 0", ({Vp, Vm} - q Qe/r) /. B[r] -> 0]''')
N("Q_m **no** aparece en el acoplamiento electromagnético de V±: entra sólo gravitacionalmente, "
  "a través de Q² = Q_e² + Q_m² en B(r). La interacción carga–monopolo (∝ qQ_m) actúa sólo sobre "
  "el movimiento angular, a través de K (sección 4).")

SS("Figura 3.1 — Potencial efectivo V±(r)")
X("Parámetros de la figura: los de la tesina más K = 4. `Vpn[x_] = ...` usa **Set** (`=`): el "
  "lado derecho se evalúa una vez y `Vpn` queda como fórmula explícita en x, que luego se puede "
  "derivar (`Vpn'`).")
I(r'''parF = Join[par, {K -> 4}];
Vpn[x_] = Vp /. B -> Bfun /. parF /. r -> x;
Vmn[x_] = Vm /. B -> Bfun /. parF /. r -> x;
{rmV, rpV, rppV} = Sort[x /. NSolve[(x^2 Bfun[x] /. parF) == 0, x, Reals]]''')
X("**Órbita circular**: ṙ = 0 y r̈ = 0 a la vez, es decir E = V₊ y V₊'(r) = 0. El máximo r_U de "
  "la barrera es una órbita circular **inestable** (V₊'' < 0): cualquier perturbación la hace "
  "caer o escapar.")
I(r'''rU = x /. FindRoot[Vpn'[x] == 0, {x, 3}];
EU = Vpn[rU];
{rU, EU, Vpn''[rU]}''')
X("¿Hay otros extremos entre r₊ y r₊₊? Se cuentan los cambios de signo de V₊' en una grilla fina. "
  "`Partition[lista, 2, 1]` arma pares de vecinos consecutivos.")
I(r'''dVtab = Table[Vpn'[x], {x, rpV + 10^-3, rppV - 10^-3, 0.001}];
nExt = Count[Partition[Sign[dVtab], 2, 1], {a_, b_} /; a != b]''')
X("**Puntos de retorno** para E_I = 0.85 < E_U: donde V₊(r) = E (ṙ = 0).")
I(r'''EI = 0.85; EII = 1.02;
r1 = x /. FindRoot[Vpn[x] == EI, {x, 2.3}];
r2 = x /. FindRoot[Vpn[x] == EI, {x, 4.7}];
{r1, r2}''')
I(r'''chequeo["Fig. 3.1: r_U = 3.0012, r1 = 2.3152, r2 = 4.6637, un \[UAcute]nico extremo (m\[AAcute]ximo)",
  Abs[rU - 3.0012] < 10^-3 && Abs[r1 - 2.3152] < 10^-3 && Abs[r2 - 4.6637] < 10^-3 && nExt == 1 && Vpn''[rU] < 0]''')
X("Los tres regímenes de la figura: con **E_I = 0.85** hay dos regiones permitidas separadas por "
  "la barrera, una órbita atrapada en r < r₁ que cruza el horizonte r₊ y una trayectoria de "
  "**dispersión** que llega desde afuera, rebota en r₂ y vuelve hacia r₊₊. **E_U ≈ 0.92** es la "
  "órbita circular inestable. Con **E_II = 1.02 > E_U** no hay punto de retorno: la partícula es "
  "**capturada**. La curva V₋ (gris) se dibuja como referencia.")
I(r'''fig31 = Plot[{Vpn[x], Vmn[x]}, {x, 0.05, 19}, Frame -> True, Axes -> False,
  PlotRange -> {{0, 19}, {-1.1, 1.2}},
  PlotStyle -> {{Black, AbsoluteThickness[2]}, {Gray, Dashed, AbsoluteThickness[1.5]}},
  FrameLabel -> {Style["r", Italic], Row[{Subscript[Style["V", Italic], "\[PlusMinus]"], "(", Style["r", Italic], ")"}]},
  PlotLegends -> Placed[LineLegend[{Row[{Subscript["V", "+"], "(r)"}], Row[{Subscript["V", "\[Minus]"], "(r)"}]}], {0.88, 0.2}],
  Epilog -> {
    Gray, Dashed, Line[{{rpV, -1.1}, {rpV, 1.2}}], Line[{{rppV, -1.1}, {rppV, 1.2}}],
    Black, Text[Subscript["r", "+"], {rpV + 0.5, -1.0}], Text[Subscript["r", "++"], {rppV - 0.6, -1.0}],
    Red, Line[{{0, EU}, {19, EU}}], Text[Row[{Subscript["E", "U"], " \[TildeTilde] ", NumberForm[EU, 3], " (circular inestable)"}], {14, EU + 0.045}],
    Blue, Line[{{0, EI}, {19, EI}}], Text[Row[{Subscript["E", "I"], " = 0.85 (dispersi\[OAcute]n)"}], {14, EI - 0.045}],
    Darker@Green, Line[{{0, EII}, {19, EII}}], Text[Row[{Subscript["E", "II"], " = 1.02 (captura)"}], {14, EII + 0.045}],
    PointSize[0.012], Red, Point[{rU, EU}], Blue, Point[{{r1, EI}, {r2, EI}}],
    Black, Text[Row[{Subscript["r", "1"], " = ", NumberForm[r1, 5]}], {r1 + 0.1, EI - 0.13}],
    Text[Row[{Subscript["r", "2"], " = ", NumberForm[r2, 5]}], {r2 + 1.0, EI - 0.13}],
    Text[Row[{Subscript["r", "U"], " = ", NumberForm[rU, 5]}], {rU + 1.4, EU + 0.045}]},
  PlotLabel -> "Potencial efectivo V\[PlusMinus](r)  (M = 1, Q = 0.8, \[Gamma] = 0.05, m = 1, q = 0.5, K = 4)"]''')

# ======================================================================
S("4. Ecuación polar")
X("De 3.14 se despeja (S_θ')². La velocidad polar es θ̇ = g^θθ π_θ = S_θ'/r², así que "
  "S_θ' = r² θ̇ (ec. 3.23) y (S_θ')² = r⁴ θ̇².")
I(r'''SthP2 = K^2 - (angular /. S\[Theta]'[\[Theta]] -> 0);
ver[S\[Theta]'[\[Theta]]^2 == SthP2]''')
F("(S_θ')² = K² − csc²θ (J + qQ_m cos θ)²        (3.22)")
I(r'''chequeo["3.22", SthP2 - (K^2 - Csc[\[Theta]]^2 (J + q Qm Cos[\[Theta]])^2)]''')
X("Esto define el **potencial polar** Θ(θ) = r⁴ θ̇². Juega para θ el mismo papel que ṙ² para r: "
  "la partícula sólo puede estar donde Θ(θ) ≥ 0.")
I(r'''ThetaPot[th_] = SthP2 /. \[Theta] -> th;
ver["\[CapitalTheta](\[Theta])" == ThetaPot[\[Theta]]]''')
F("Θ(θ) ≡ r⁴ θ̇² = K² − csc²θ (J + qQ_m cos θ)²        (3.24)")
X("Los **bordes** de la región permitida (Θ = 0) salen en forma cerrada: con c = cos θ, la "
  "condición K²(1 − c²) = (J + qQ_m c)² es una ecuación cuadrática en c. Estos ángulos son los "
  "bordes θ₁,₂ del cono que se estudian en el Capítulo 5.")
I(r'''solC = Solve[K^2 (1 - cc^2) == (J + q Qm cc)^2, cc];
ver[cc /. solC]''')
X("Con los parámetros de la Fig. 3.2 (q = 0.5, Q_m = 0.64, K = 4, J = 3) se comparan los bordes "
  "analíticos con los numéricos (`FindRoot`). `/Degree` pasa de radianes a grados. Se aplica `N` "
  "**antes** de `Sort`: así se ordena por valor numérico y no por la forma de las expresiones exactas.")
I(r'''parT = {q -> 1/2, Qm -> 16/25, K -> 4, J -> 3};
bandaAn = Sort[N[ArcCos[cc /. solC /. parT]]];
bandaNum = {th /. FindRoot[(ThetaPot[th] /. parT) == 0, {th, 0.9}], th /. FindRoot[(ThetaPot[th] /. parT) == 0, {th, 2.4}]};
{bandaAn/Degree, bandaNum/Degree}''')
I(r'''chequeo["Fig. 3.2: banda [53.0\[Degree], 136.2\[Degree]], anal\[IAcute]tica = num\[EAcute]rica",
  Max[Abs[bandaAn - bandaNum]] < 10^-8 && Max[Abs[Round[bandaAn/Degree, 0.1] - {53.0, 136.2}]] < 10^-6]''')
X("**Límite neutro** q → 0 con K = J: Θ(θ) = −J² cot²θ ≤ 0, con una raíz doble en θ = π/2. La "
  "única trayectoria posible es el plano ecuatorial, el resultado estándar: sin acoplamiento "
  "magnético el movimiento es plano. Con q ≠ 0, en cambio, aparece una **banda** genuina alrededor "
  "de π/2: la carga oscila entre sus dos bordes, fuera del plano. Es el fenómeno de "
  "**Poincaré (1896)**, producido por el monopolo Q_m.")
I(r'''chequeo["q -> 0, K = J:  \[CapitalTheta] = -J^2 cot^2\[Theta]", (ThetaPot[\[Theta]] /. {q -> 0, K -> J}) + J^2 Cot[\[Theta]]^2]''')
X("Figura 3.2. En la curva neutra el orden de los reemplazos importa: primero `{q -> 0, K -> J}` y "
  "después `parT`. Si se aplicara `parT` primero, q ya valdría 0.5 y la regla q → 0 no tendría efecto. "
  "`Prolog` dibuja **antes** que las curvas (aquí, la franja sombreada de la región "
  "permitida) y `Epilog` dibuja después (el eje Θ = 0 y la línea θ = 90°).")
I(r'''fig32 = Plot[{ThetaPot[th Degree] /. parT, ThetaPot[th Degree] /. {q -> 0, K -> J} /. parT}, {th, 30, 150},
  Frame -> True, Axes -> False, PlotRange -> {-12, 12},
  PlotStyle -> {{cCosmo, AbsoluteThickness[2]}, {cEventos, Dashed, AbsoluteThickness[2]}},
  FrameLabel -> {"\[Theta] (grados)", "\[CapitalTheta](\[Theta])"},
  PlotLegends -> Placed[LineLegend[{"\[CapitalTheta](\[Theta]),  q = 0.5, K = 4, J = 3",
      "q = 0, K = J:  \[Minus]J\.b2 cot\.b2\[Theta]"}], {0.5, 0.12}],
  Prolog -> {Opacity[0.15], cCosmo, Rectangle[{bandaAn[[1]]/Degree, -12}, {bandaAn[[2]]/Degree, 12}]},
  Epilog -> {Gray, Line[{{30, 0}, {150, 0}}], Dotted, Line[{{90, -12}, {90, 12}}]},
  PlotLabel -> "Potencial polar \[CapitalTheta](\[Theta]):  q \[NotEqual] 0  vs  q \[RightArrow] 0"]''')

# ======================================================================
S("5. Ecuaciones azimutal y temporal")
X("Para φ: φ̇ = g^φφ π_φ con π_φ = ∂_φ S − qA_φ = J + qQ_m cos θ. Ojo: J **no** es el momento "
  "angular geométrico r² sin²θ φ̇, sino que incluye el término del monopolo.")
I(r'''piPhi = J - q As[[4]];
phidot = Simplify[gi[[4, 4]] piPhi];
ver[OverDot[\[Phi]] == phidot]''')
F("φ̇ = csc²θ (J + qQ_m cos θ) / r²        (3.25)")
I(r'''chequeo["3.25", phidot - Csc[\[Theta]]^2 (J + q Qm Cos[\[Theta]])/r^2]''')
X("Para t: ṫ = g^tt (∂_t S − qA_t) = −(1/B)(−E + qQ_e/r). El factor 1/B diverge en los "
  "horizontes: el tiempo coordenado t de un observador estático se \"congela\" ahí (corrimiento "
  "gravitacional al rojo).")
I(r'''tdot = Simplify[gi[[1, 1]] (-En - q As[[1]])];
ver[OverDot[t] == tdot]''')
F("ṫ = (E − qQ_e/r) / B(r)        (3.26)")
I(r'''chequeo["3.26", tdot - (En - q Qe/r)/B[r]]''')

# ======================================================================
S("6. Euler-Lagrange: verificación independiente")
X("Se rehacen ahora las ecuaciones de movimiento **sin usar Hamilton-Jacobi**, directamente con "
  "las ecuaciones de Euler-Lagrange d/dτ(∂L/∂ẋ^μ) − ∂L/∂x^μ = 0 del lagrangiano 3.2. Como los dos "
  "formalismos son independientes, que coincidan es una verificación no trivial de todo lo "
  "anterior.")
I(r'''EL = Simplify[Table[D[D[L, Xd[[i]]], \[Tau]] - D[L, Xc[[i]]], {i, 4}]];
ver[Column[Thread[EL == 0]]]''')
X("t y φ son cíclicas (∂L/∂t = ∂L/∂φ = 0), así que sus momentos canónicos se conservan: "
  "Π_t = −E y Π_φ = J.")
I(r'''chequeo["\[PartialD]L/\[PartialD]t = \[PartialD]L/\[PartialD]\[Phi] = 0", {D[L, t[\[Tau]]], D[L, \[Phi][\[Tau]]]}]''')
F("Π_t = ∂L/∂ṫ = −B ṫ − qQ_e/r = −E    ⇒    ṫ = (E − qQ_e/r)/B        (3.27)")
I(r'''tdotEL = t'[\[Tau]] /. Solve[Pcan[[1]] == -En, t'[\[Tau]]][[1]];
ver[OverDot[t] == tdotEL]''')
F("Π_φ = ∂L/∂φ̇ = r² sin²θ φ̇ − qQ_m cos θ = J    ⇒    φ̇ = csc²θ (J + qQ_m cos θ)/r²        (3.28–3.29)")
I(r'''phidotEL = \[Phi]'[\[Tau]] /. Solve[Pcan[[4]] == J, \[Phi]'[\[Tau]]][[1]];
ver[OverDot[\[Phi]] == phidotEL]''')
X("Se comparan con 3.26 y 3.25 de Hamilton-Jacobi. `aTau` pasa de las coordenadas estáticas a "
  "las de la trayectoria (r → r(τ), θ → θ(τ)).")
I(r'''aTau = {r -> r[\[Tau]], \[Theta] -> \[Theta][\[Tau]]};
chequeo["3.27 y 3.29 (Euler-Lagrange) = 3.26 y 3.25 (Hamilton-Jacobi)", {tdotEL - (tdot /. aTau), phidotEL - (phidot /. aTau)}]''')
X("La ecuación de Euler-Lagrange para θ:")
F("d/dτ (r² θ̇) = r² sin θ cos θ φ̇² + qQ_m sin θ φ̇        (3.30)")
I(r'''eq330 = D[r[\[Tau]]^2 \[Theta]'[\[Tau]], \[Tau]] == r[\[Tau]]^2 Sin[\[Theta][\[Tau]]] Cos[\[Theta][\[Tau]]] \[Phi]'[\[Tau]]^2 + q Qm Sin[\[Theta][\[Tau]]] \[Phi]'[\[Tau]];
chequeo["3.30", EL[[3]] - Subtract @@ eq330]''')
X("Interpretación de las ecuaciones de Euler-Lagrange: son exactamente la **ecuación de "
  "geodésicas más la fuerza de Lorentz** covariante, du_μ/dτ − ½ ∂_μ g_αβ u^α u^β = q F_μν u^ν. "
  "La carga se desvía de las geodésicas por el campo del agujero negro.")
I(r'''FX = Table[D[AX[[b]], Xc[[a]]] - D[AX[[a]], Xc[[b]]], {a, 4}, {b, 4}];
geo = Table[D[gX[[mu, mu]] Xd[[mu]], \[Tau]] - 1/2 Sum[D[gX[[i, i]], Xc[[mu]]] Xd[[i]]^2, {i, 4}], {mu, 4}];
chequeo["EL = (geod\[EAcute]sica) - q F_\[Mu]\[Nu] u^\[Nu]", EL - (geo - q FX . Xd)]''')
X("La componente **polar** de la fuerza de Lorentz, evaluada en el plano ecuatorial θ = π/2:")
I(r'''fTheta = (q FX . Xd)[[3]];
ver[{fTheta, fTheta /. \[Theta][\[Tau]] -> Pi/2}]''')
N("En θ = π/2 la fuerza polar vale qQ_m φ̇ y no se anula salvo que φ̇ = 0. El campo radial del "
  "monopolo empuja a una carga en movimiento azimutal **fuera del plano ecuatorial**: el "
  "movimiento no es plano, sino **cónico** (Poincaré 1896; ver Capítulo 4).")

# ======================================================================
S("7. K se conserva: demostración paso a paso")
X("Con u(θ) ≡ J + qQ_m cos θ (de modo que φ̇ = u csc²θ/r²), la constante de Carter evaluada a "
  "lo largo de la trayectoria es K²(τ) = r⁴ θ̇² + csc²θ u². Se demuestra que dK²/dτ = 0 usando "
  "**sólo** las ecuaciones de Euler-Lagrange.")
F("K²(τ) = r⁴ θ̇² + csc²θ (J + qQ_m cos θ)²        (3.31)")
I(r'''uTh = J + q Qm Cos[\[Theta][\[Tau]]];
K2 = r[\[Tau]]^4 \[Theta]'[\[Tau]]^2 + Csc[\[Theta][\[Tau]]]^2 uTh^2;
dK2 = D[K2, \[Tau]];
ver[dK2]''')
F("dK²/dτ = 4r³ ṙ θ̇² + 2r⁴ θ̇ θ̈ − 2θ̇ u² csc²θ cot θ − 2qQ_m u sin θ csc²θ θ̇        (3.32)")
I(r'''chequeo["3.32", dK2 - (4 r[\[Tau]]^3 r'[\[Tau]] \[Theta]'[\[Tau]]^2 + 2 r[\[Tau]]^4 \[Theta]'[\[Tau]] \[Theta]''[\[Tau]] -
   2 \[Theta]'[\[Tau]] uTh^2 Csc[\[Theta][\[Tau]]]^2 Cot[\[Theta][\[Tau]]] - 2 q Qm uTh Sin[\[Theta][\[Tau]]] Csc[\[Theta][\[Tau]]]^2 \[Theta]'[\[Tau]])]''')
X("Factorizando 2θ̇ y usando φ̇ = u csc²θ/r² junto con la identidad u cot θ + qQ_m sin θ = "
  "J cot θ + qQ_m csc θ:")
F("dK²/dτ = 2θ̇ [ 2r³ ṙ θ̇ + r⁴ θ̈ − r² φ̇ (J cot θ + qQ_m csc θ) ]        (3.33)")
I(r'''d333 = 2 \[Theta]'[\[Tau]] (2 r[\[Tau]]^3 r'[\[Tau]] \[Theta]'[\[Tau]] + r[\[Tau]]^4 \[Theta]''[\[Tau]] -
    r[\[Tau]]^2 \[Phi]'[\[Tau]] (J Cot[\[Theta][\[Tau]]] + q Qm Csc[\[Theta][\[Tau]]]));
chequeo["3.33 (con phidot = u csc^2/r^2)", (dK2 - d333) /. \[Phi]'[\[Tau]] -> uTh Csc[\[Theta][\[Tau]]]^2/r[\[Tau]]^2]''')
X("De la ecuación angular 3.30 se despeja r⁴ θ̈:")
I(r'''r4thdd = Expand[r[\[Tau]]^4 \[Theta]''[\[Tau]] /. Solve[EL[[3]] == 0, \[Theta]''[\[Tau]]][[1]]];
ver[r[\[Tau]]^4 \[Theta]''[\[Tau]] == r4thdd]''')
F("r⁴ θ̈ = −2r³ ṙ θ̇ + r⁴ sin θ cos θ φ̇² + qQ_m r² sin θ φ̇        (3.34)")
I(r'''chequeo["3.34", r4thdd - (-2 r[\[Tau]]^3 r'[\[Tau]] \[Theta]'[\[Tau]] + r[\[Tau]]^4 Sin[\[Theta][\[Tau]]] Cos[\[Theta][\[Tau]]] \[Phi]'[\[Tau]]^2 + q Qm r[\[Tau]]^2 Sin[\[Theta][\[Tau]]] \[Phi]'[\[Tau]])]''')
X("Al sustituir en 3.33, el término 2r³ṙθ̇ se cancela **idénticamente** (el coeficiente de ṙ "
  "queda en cero):")
I(r'''d335 = Expand[d333 /. \[Theta]''[\[Tau]] -> r4thdd/r[\[Tau]]^4];
Column[{ver[Collect[d335, \[Theta]'[\[Tau]]]], chequeo["3.35: no queda t\[EAcute]rmino con rdot", Coefficient[d335, r'[\[Tau]]]]}]''')
F("dK²/dτ = 2θ̇ [ r⁴ sin θ cos θ φ̇² + qQ_m r² sin θ φ̇ − r² φ̇ J cot θ − r² φ̇ qQ_m csc θ ]        (3.35)")
X("Finalmente, reemplazando φ̇ = u csc²θ/r² y usando u − J = qQ_m cos θ y 1 − csc²θ = −cot²θ "
  "(3.36), los dos términos que quedan son iguales y opuestos: qQ_m u cos²θ csc³θ − qQ_m u cos²θ csc³θ.")
I(r'''d337 = d335 /. \[Phi]'[\[Tau]] -> uTh Csc[\[Theta][\[Tau]]]^2/r[\[Tau]]^2;
chequeo["3.37  dK^2/d\[Tau] = 0", d337]''')
F("dK²/dτ = 0        (3.37)")
N("Este resultado confirma, por Euler-Lagrange, que K es la constante de tipo Carter del "
  "sistema. Su valor acopla de forma no trivial el momento angular J, la carga q de la partícula "
  "y la carga magnética Q_m del agujero negro.")

# ======================================================================
S("8. La ecuación radial desde la normalización")
X("Última verificación cruzada: se parte de la normalización g_μν ẋ^μ ẋ^ν = −m². La parte "
  "angular se simplifica con 3.31 y φ̇: r²θ̇² + r² sin²θ φ̇² = K²/r².")
I(r'''angKin = ThetaPot[\[Theta]]/r^2 + r^2 Sin[\[Theta]]^2 phidot^2;
chequeo["r^2 thetadot^2 + r^2 sin^2 phidot^2 = K^2/r^2", angKin - K^2/r^2]''')
F("−B(r) ṫ² + ṙ²/B(r) + K²/r² = −m²        (3.38)")
X("Se reemplaza ṫ de 3.26 y se despeja ṙ² (aquí `rd2` es un símbolo auxiliar que representa ṙ²):")
I(r'''rd2sol = rd2 /. Solve[-B[r] tdot^2 + rd2/B[r] + K^2/r^2 == -m^2, rd2][[1]];
Column[{ver[OverDot[r]^2 == rd2sol], chequeo["3.39 (Euler-Lagrange) = 3.16 (Hamilton-Jacobi)", rd2sol - rdot2]}]''')
F("ṙ² = (E − qQ_e/r)² − B(r)(m² + K²/r²) = [E − V₊(r)][E − V₋(r)]        (3.39–3.40)")
X("Chequeo dinámico **adicional** (no está en la tesina): la ecuación de Euler-Lagrange radial "
  "es de segundo orden. Evaluada sobre las integrales primeras (ṫ, φ̇, θ̇², ṙ²) debe dar "
  "r̈ = ½ d(ṙ²)/dr. Esto muestra que 3.16 no es sólo una integral primera, sino que genera la "
  "dinámica correcta, para cualquier B(r).")
I(r'''rddEL = r''[\[Tau]] /. Solve[EL[[2]] == 0, r''[\[Tau]]][[1]];
rddEL2 = rddEL /. {t'[\[Tau]] -> (tdot /. aTau), \[Phi]'[\[Tau]] -> (phidot /. aTau)} /.
     \[Theta]'[\[Tau]]^2 -> (ThetaPot[\[Theta][\[Tau]]]/r[\[Tau]]^4) /. r'[\[Tau]]^2 -> (rdot2 /. aTau);
chequeo["rddot (Euler-Lagrange) = (1/2) d(rdot^2)/dr", (rddEL2 /. {r[\[Tau]] -> r, \[Theta][\[Tau]] -> \[Theta]}) - D[rdot2, r]/2]''')

# ======================================================================
S("9. (extra) Integración numérica de una órbita")
X("Visualización adicional, que no es una figura de la tesina. Se integran numéricamente las "
  "**cuatro ecuaciones de Euler-Lagrange de segundo orden**, sin usar las integrales primeras, y "
  "se comprueba que E, J, K² y la normalización se conservan a lo largo de la trayectoria. Se "
  "toma la órbita de **dispersión** de la Fig. 3.1 (E = 0.85, K = 4, J = 3).")
X("Condiciones iniciales en r₀ = 10, θ₀ = π/2, con la partícula entrando (ṙ < 0). Las "
  "velocidades iniciales salen de las integrales primeras: ṙ de 3.16, θ̇ de 3.24, φ̇ de 3.25 y "
  "ṫ de 3.26.")
I(r'''parN = Join[par, {K -> 4, J -> 3, En -> 85/100}];
ELn = EL /. B -> Bfun /. parN;
r0 = 10; th0 = Pi/2;
ic0 = {t[0] == 0, r[0] == r0, \[Theta][0] == th0, \[Phi][0] == 0,
   t'[0] == (tdot /. B -> Bfun /. parN /. r -> r0),
   r'[0] == -Sqrt[rdot2 /. B -> Bfun /. parN /. r -> r0],
   \[Theta]'[0] == Sqrt[ThetaPot[th0] /. parN]/r0^2,
   \[Phi]'[0] == (phidot /. parN /. {r -> r0, \[Theta] -> th0})}''')
X("`NDSolve` integra el sistema. `WhenEvent[r[τ] > 12, \"StopIntegration\"]` detiene la "
  "integración cuando la partícula ya rebotó y se alejó. `WorkingPrecision -> 25` trabaja con 25 "
  "dígitos, para que la deriva numérica sea mucho menor que cualquier efecto físico.")
I(r'''solN = First@NDSolve[Join[Thread[ELn == 0], ic0, {WhenEvent[r[\[Tau]] > 12, "StopIntegration"]}],
    {t, r, \[Theta], \[Phi]}, {\[Tau], 0, 200}, AccuracyGoal -> 14, PrecisionGoal -> 14, WorkingPrecision -> 25];
tauF = (r /. solN)["Domain"][[1, 2]];
rmin = Min[Table[r[s] /. solN, {s, 0, tauF, tauF/4000}]];
{N[tauF], N[rmin], r2}''')
I(r'''chequeo["el rebote num\[EAcute]rico ocurre en el punto de retorno r2 de la Fig. 3.1", Abs[rmin - r2] < 10^-3]''')
X("Las cantidades conservadas evaluadas sobre la solución numérica, y su desviación respecto de "
  "los valores iniciales {E, J, K², −m²} = {0.85, 3, 16, −1}:")
I(r'''cons = {-Pcan[[1]], Pcan[[4]], K2, Xd . gX . Xd} /. B -> Bfun /. parN;
consN[s_?NumericQ] := cons /. solN /. \[Tau] -> s;
deriva = Table[Prepend[Abs[consN[s] - {85/100, 3, 16, -1}], s], {s, 0, tauF, tauF/400}];
Max /@ Transpose[deriva[[All, 2 ;;]]]''')
I(r'''chequeo["E, J, K^2 y la normalizaci\[OAcute]n se conservan (desviaci\[OAcute]n < 10^-8)", Max[deriva[[All, 2 ;;]]] < 10^-8]''')
I(r'''figR = Plot[r[s] /. solN, {s, 0, tauF}, Frame -> True, FrameLabel -> {"\[Tau]", "r(\[Tau])"},
   PlotStyle -> Black, Epilog -> {Gray, Dashed, Line[{{0, r2}, {tauF, r2}}], Text[Subscript["r", "2"], {0.1 tauF, r2 + 0.3}]},
   PlotRange -> All, PlotLabel -> "r(\[Tau])", ImageSize -> 330];
figTh = Plot[\[Theta][s]/Degree /. solN, {s, 0, tauF}, Frame -> True, FrameLabel -> {"\[Tau]", "\[Theta](\[Tau]) (grados)"},
   PlotStyle -> cCosmo, Prolog -> {Opacity[0.15], cCosmo, Rectangle[{0, bandaAn[[1]]/Degree}, {tauF, bandaAn[[2]]/Degree}]},
   PlotRange -> {40, 140}, PlotLabel -> "\[Theta](\[Tau]) dentro de la banda de la Fig. 3.2", ImageSize -> 330];
figDeriva = ListLogPlot[Table[deriva[[All, {1, k + 1}]], {k, 4}], Joined -> True, Frame -> True,
   FrameLabel -> {"\[Tau]", "|desviaci\[OAcute]n|"}, PlotLegends -> {"E", "J", Superscript["K", 2], "norma"},
   PlotLabel -> "Conservaci\[OAcute]n num\[EAcute]rica", ImageSize -> 400];
GraphicsRow[{figR, figTh, figDeriva}, ImageSize -> 1100]''')
X("La órbita en 3D, con coordenadas cartesianas (x, y, z) = r(sin θ cos φ, sin θ sin φ, cos θ) "
  "y el horizonte de eventos r₊ como esfera roja. La trayectoria no está en un plano: oscila en "
  "θ dentro de la banda de la Fig. 3.2.")
I(r'''orb3D = Show[
  ParametricPlot3D[Evaluate[{r[s] Sin[\[Theta][s]] Cos[\[Phi][s]], r[s] Sin[\[Theta][s]] Sin[\[Phi][s]], r[s] Cos[\[Theta][s]]} /. solN],
   {s, 0, tauF}, PlotStyle -> Directive[Black, AbsoluteThickness[2]], PlotPoints -> 400],
  Graphics3D[{cEventos, Opacity[0.5], Sphere[{0, 0, 0}, rpV]}],
  BoxRatios -> Automatic, AxesLabel -> {"x", "y", "z"}, ImageSize -> 520,
  PlotLabel -> "\[CapitalOAcute]rbita de dispersi\[OAcute]n (E = 0.85, K = 4, J = 3) y horizonte r+"]''')

# ======================================================================
S("10. Resumen")
X("Las ecuaciones de movimiento obtenidas en este cuaderno:")
I(r'''Grid[Prepend[{Style[#1, Gray], Style[ver[#2], 15]} & @@@ {
    {"3.2", "L" == L},
    {"3.9", HJ == 0},
    {"3.15", Sr'[r]^2 == SrP2},
    {"3.16", OverDot[r]^2 == rdot2},
    {"3.21", Subscript["V", "\[PlusMinus]"][r] == q Qe/r \[PlusMinus] Sqrt[B[r] (m^2 + K^2/r^2)]},
    {"3.24", "\[CapitalTheta](\[Theta])" == ThetaPot[\[Theta]]},
    {"3.25", OverDot[\[Phi]] == phidot},
    {"3.26", OverDot[t] == tdot},
    {"3.30", eq330},
    {"3.31", Superscript["K", 2] == K2},
    {"3.37", HoldForm[dK^2/d\[Tau]] == FullSimplify[d337]}},
   {Style["Ec.", Bold], Style["Resultado obtenido", Bold]}],
 Alignment -> Left, Frame -> All, FrameStyle -> LightGray, Spacings -> {2, 1}]''')
X("**Conclusión:** las cuatro ecuaciones de movimiento (3.16, 3.24, 3.25 y 3.26) obtenidas por "
  "Hamilton-Jacobi coinciden con las de Euler-Lagrange, K se conserva, y los valores de las "
  "figuras se reproducen: r_U ≈ 3.0012, E_U ≈ 0.9207, r₁ ≈ 2.3152 y r₂ ≈ 4.6637 (Fig. 3.1), y la "
  "banda θ ∈ [53.0°, 136.2°] (Fig. 3.2). Resultados adicionales que no están explícitos en el "
  "texto: Euler-Lagrange = geodésica + fuerza de Lorentz, r̈ = ½ d(ṙ²)/dr para cualquier B(r), "
  "los bordes de la banda polar en forma cerrada y la conservación numérica de E, J, K² y la "
  "normalización.")

nb.escribir(AQUI / "Capitulo3_Completo.nb")
