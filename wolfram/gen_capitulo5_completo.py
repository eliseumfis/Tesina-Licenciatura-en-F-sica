#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo5_Completo.nb: cuaderno comentado (estilo "Clase 1A
comentada") del Capitulo 5 de la tesina (Movimiento angular theta),
ecs. 5.1-5.18 y Fig. 5.1. Verificado antes en python/verificacion_capitulo5.py."""
import pathlib
from nbgen import Cuaderno

AQUI = pathlib.Path(__file__).resolve().parent
nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Capítulo 5 — Movimiento angular θ")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico "
   "rodeado por quintaesencia» · Respaldo de las ecuaciones 5.1–5.18 y Figura 5.1")
X("Idea del capítulo: la ecuación polar del Capítulo 3, r⁴θ̇² = Θ(θ), describe una **libración** "
  "de θ entre dos ángulos de retorno θ₁ y θ₂, alrededor del cono invariante del Capítulo 4. Con dos "
  "cambios de variable, **ξ = cos θ** y el **tiempo de Mino** dλ = dτ/r², esa ecuación se "
  "convierte en la de un **oscilador armónico** en ξ. Por eso tiene solución cerrada exacta θ(λ), "
  "y su período 2π/𝒥 no depende de la amplitud (isocronía).")
X("Cada resultado se compara con la ecuación impresa en la tesina usando `chequeo[...]`, que "
  "responde ✔ si la diferencia simplifica a cero. Las mismas identidades se verificaron antes en "
  "Python (python/verificacion_capitulo5.py).")

# ======================================================================
S("0. Preparación")
X("Se borran las definiciones previas, se fijan los supuestos de simplificación y se definen las "
  "herramientas de siempre: `chequeo` (✔ o ⚠) y `ver` (notación matemática).")
I(r'''ClearAll["Global`*"]''')
I(r'''$Assumptions = {0 < \[Theta] < Pi, 0 < \[Theta][\[Tau]] < Pi, q > 0, Qm > 0, J \[Element] Reals, K > 0,
   J^2 < K^2 + q^2 Qm^2, \[Lambda] \[Element] Reals, \[Lambda]0 \[Element] Reals, x \[Element] Reals};''')
I(r'''chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]''')
I(r'''vis = {Derivative[1][f : (r | \[Theta] | \[Xi])][\[Tau]] :> OverDot[f],
   (f : (r | \[Theta] | \[Xi]))[\[Tau]] :> f, Qm -> Subscript["Q", "m"], Jmod -> "\[ScriptCapitalJ]"};
ver[expr_] := TraditionalForm[expr /. vis]''')
X("Estilo de los gráficos (EB Garamond, sin grillas) y parámetros de la Fig. 5.1: q = 0.5, "
  "Q_m = 0.64 (qQ_m = 0.32), K = 4 y J = 3, los mismos de las Figs. 3.2 y 4.2.")
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 620};
SetOptions[#, Sequence @@ estilo, GridLines -> None] & /@ {Plot, ListLinePlot};
SetOptions[#, Sequence @@ estilo] & /@ {ParametricPlot3D, Graphics3D};
cEventos = RGBColor[0.85, 0.1, 0.1]; cCosmo = RGBColor[0.1, 0.25, 0.85];
parC = {q -> 1/2, Qm -> 16/25, K -> 4, J -> 3};
Jmod = Sqrt[K^2 + q^2 Qm^2];''')
N("Igual que en el Capítulo 4: **J** es el momento angular canónico Π_φ (= J_z), y "
  "**𝒥 = √(K² + q²Q_m²)** es el módulo del vector de Poincaré (`Jmod` en el código). Siempre "
  "se cumple J² ≤ 𝒥²; ese supuesto está en `$Assumptions`.")

# ======================================================================
S("1. La ecuación polar y el cambio ξ = cos θ (ecs. 5.1–5.3)")
X("Del Capítulo 3 (ec. 3.24), la ecuación polar es r⁴θ̇² = Θ(θ), con u(θ) = J + qQ_m cos θ:")
I(r'''ThetaPot[th_] := K^2 - (J + q Qm Cos[th])^2/Sin[th]^2;
ver[r^4 OverDot[\[Theta]]^2 == ThetaPot[\[Theta]]]''')
F("r⁴ θ̇² = K² − csc²θ [J + qQ_m cos θ]² = Θ(θ)        (5.1)")
X("Con ξ = cos θ, la derivada es ξ̇ = −sin θ θ̇, así que ξ̇² = (1 − ξ²) θ̇². Se comprueba "
  "derivando `Cos[θ[τ]]`:")
I(r'''chequeo["\[Xi]' ^2 = (1 - \[Xi]^2) \[Theta]'^2  con \[Xi] = cos\[Theta]", D[Cos[\[Theta][\[Tau]]], \[Tau]]^2 - (1 - Cos[\[Theta][\[Tau]]]^2) \[Theta]'[\[Tau]]^2]''')
X("Por 4.20, u(ξ) = J_z + qQ_m ξ = J + qQ_m ξ (ec. 5.2). Multiplicando 5.1 por (1 − ξ²), el "
  "csc²θ se cancela y queda una función **polinomial** de ξ:")
I(r'''XiPot[x_] := K^2 (1 - x^2) - (J + q Qm x)^2;
Column[{ver[r^4 OverDot[\[Xi]]^2 == XiPot[\[Xi]]],
  chequeo["5.3  (1 - cos^2\[Theta]) \[CapitalTheta](\[Theta]) = \[CapitalXi](cos\[Theta])", (1 - Cos[\[Theta]]^2) ThetaPot[\[Theta]] - XiPot[Cos[\[Theta]]]]}]''')
F("u(ξ) = J + qQ_m ξ        (5.2)")
F("r⁴ ξ̇² = (1 − ξ²) Θ(θ)    ⇒    Ξ(ξ) = K² (1 − ξ²) − u(ξ)²        (5.3)")
N("¿Por qué conviene ξ? Θ(θ) tiene un csc²θ que diverge en los polos. Ξ(ξ) es un simple "
  "**polinomio de grado 2**: sus raíces salen con la fórmula cuadrática y la ecuación de "
  "movimiento resulta lineal (sección 4).")

# ======================================================================
S("2. Ξ(ξ) como forma cuadrática (ecs. 5.4–5.5)")
X("`Expand` desarrolla el cuadrado y `CoefficientList[..., x]` entrega los coeficientes "
  "{término constante, coeficiente de ξ, coeficiente de ξ²}:")
I(r'''{Expand[XiPot[x]], CoefficientList[XiPot[x], x]}''')
I(r'''Column[{chequeo["5.4  \[CapitalXi] = -(K^2 + q^2Qm^2) \[Xi]^2 - 2qQm J \[Xi] + (K^2 - J^2)", XiPot[x] - (-(K^2 + q^2 Qm^2) x^2 - 2 q Qm J x + (K^2 - J^2))],
  chequeo["5.5  \[CapitalXi] = -\[ScriptCapitalJ]^2 \[Xi]^2 - 2qQm J \[Xi] + (K^2 - J^2)", XiPot[x] - (-Jmod^2 x^2 - 2 q Qm J x + (K^2 - J^2))]}]''')
F("Ξ(ξ) = −(K² + q²Q_m²) ξ² − 2qQ_m J ξ + (K² − J²)        (5.4)")
F("Ξ(ξ) = −𝒥² ξ² − 2qQ_m J ξ + (K² − J²)        (5.5)")
X("El coeficiente de ξ² es −𝒥² < 0: Ξ es una **parábola invertida**. El movimiento sólo es "
  "posible donde Ξ ≥ 0 (porque Ξ = r⁴ξ̇²), es decir entre sus dos raíces.")
X("En los polos, Ξ(±1) = −(J ± qQ_m)² ≤ 0. La partícula **nunca alcanza un polo**, salvo en el "
  "caso especial J = ∓qQ_m:")
I(r'''chequeo["\[CapitalXi](\[PlusMinus]1) = -(J \[PlusMinus] qQm)^2", {XiPot[1] + (J + q Qm)^2, XiPot[-1] + (J - q Qm)^2}]''')

# ======================================================================
S("3. Ángulos de retorno θ₁, θ₂ (ecs. 5.6–5.8)")
X("`Solve` resuelve Ξ(ξ) = 0 con la fórmula cuadrática. Mathematica entrega las raíces en otra "
  "forma algebraica; abajo se comprueba que coinciden con las de la tesina.")
I(r'''Solve[XiPot[x] == 0, x] // Simplify''')
I(r'''xiP = (-q Qm J + K Sqrt[Jmod^2 - J^2])/Jmod^2;
xiM = (-q Qm J - K Sqrt[Jmod^2 - J^2])/Jmod^2;
Column[{chequeo["5.6  \[CapitalXi](\[Xi]+) = \[CapitalXi](\[Xi]-) = 0", {XiPot[xiP], XiPot[xiM]}],
  chequeo["Vi\[EGrave]te: \[Xi]+ + \[Xi]- = -2qQm J/\[ScriptCapitalJ]^2,  \[Xi]+ \[Xi]- = -(K^2 - J^2)/\[ScriptCapitalJ]^2", {xiP + xiM + 2 q Qm J/Jmod^2, xiP xiM + (K^2 - J^2)/Jmod^2}]}]''')
F("ξ± = [−qQ_m J ± K √(𝒥² − J²)] / 𝒥²        (5.6)")
F("θ₁,₂ = arccos( [−qQ_m J ∓ K √(𝒥² − J²)] / 𝒥² )   (θ₁ ↔ ξ₊, θ₂ ↔ ξ₋)        (5.7)")
X("Como arccos es **decreciente**, la raíz mayor ξ₊ da el ángulo menor θ₁. Con los parámetros de "
  "la tesina (se usa `N` sobre la expresión exacta):")
I(r'''{th1N, th2N} = N[ArcCos[{xiP, xiM}] /. parC]/Degree''')
I(r'''chequeo["\[Theta]1 = 52.96\[Degree], \[Theta]2 = 136.19\[Degree] (la banda de la Fig. 3.2)", Max[Abs[Round[{th1N, th2N}, 0.01] - {52.96, 136.19}]] < 10^-6]''')
X("Gráfico de Ξ(ξ). La zona sombreada (Ξ ≥ 0) es la región permitida, y sus bordes son los "
  "puntos de retorno. `Filling -> Axis` rellena entre la curva y el eje.")
I(r'''{xpN, xmN} = N[{xiP, xiM} /. parC];
Plot[XiPot[x] /. parC, {x, -1, 1}, Frame -> True, PlotStyle -> {cCosmo, AbsoluteThickness[2]},
  Filling -> {1 -> {0, Directive[Opacity[0.15], cCosmo]}}, PlotRange -> {-12, 10},
  FrameLabel -> {"\[Xi] = cos \[Theta]", "\[CapitalXi](\[Xi])"},
  Epilog -> {Gray, Line[{{-1, 0}, {1, 0}}], Red, PointSize[0.015], Point[{{xpN, 0}, {xmN, 0}}],
    Black, Text[Row[{"\[Xi]\[Minus] (\[Theta]2 = ", NumberForm[th2N, {5, 2}], "\[Degree])"}], {xmN, -1.5}],
    Text[Row[{"\[Xi]+ (\[Theta]1 = ", NumberForm[th1N, {4, 2}], "\[Degree])"}], {xpN, -1.5}]},
  PlotLabel -> "Forma cuadr\[AAcute]tica \[CapitalXi](\[Xi]) (K = 4, J = 3, qQ_m = 0.32)"]''')
SS("Condición de raíz doble (ec. 5.8)")
X("`Discriminant` da b² − 4ac del polinomio. Es proporcional a 𝒥² − J², así que hay raíz doble "
  "exactamente cuando J² = 𝒥²:")
I(r'''chequeo["discriminante de \[CapitalXi] = 4K^2(\[ScriptCapitalJ]^2 - J^2)", Discriminant[XiPot[x], x] - 4 K^2 (Jmod^2 - J^2)]''')
I(r'''chequeo["5.8  si J = \[ScriptCapitalJ]:  \[Xi]+ = \[Xi]- = -qQm/\[ScriptCapitalJ] = cos\[Theta]_c (ec. 4.23)", {(xiP /. J -> Jmod) + q Qm/Jmod, (xiM /. J -> Jmod) + q Qm/Jmod}]''')
F("J² = 𝒥²    ⇒    ξ_c = −qQ_m / 𝒥 = cos θ_c        (5.8)")
X("Si ξ₊ = ξ₋, θ queda **constante**: la partícula se mueve sobre un único cono, el cono "
  "invariante del Capítulo 4 visto en el marco alineado con J⃗ (J_z = 𝒥). Si ξ₊ ≠ ξ₋, θ oscila "
  "entre los dos conos θ₁ y θ₂.")
SS("(extra) Relación con el cono invariante del Capítulo 4")
X("En el Capítulo 4 se vio que, desde el eje z, θ nuta entre θ_c − α y θ_c + α, con "
  "cos α = J/𝒥. Aquí se demuestra que eso es **exactamente** 5.7: ξ± = cos(θ_c ∓ α). `TrigExpand` "
  "desarrolla el coseno de la diferencia.")
I(r'''thc = ArcCos[-q Qm/Jmod]; alpha = ArcCos[J/Jmod];
Column[{chequeo["\[Xi]+ = cos(\[Theta]_c - \[Alpha])", TrigExpand[Cos[thc - alpha]] - xiP],
  chequeo["\[Xi]- = cos(\[Theta]_c + \[Alpha])", TrigExpand[Cos[thc + alpha]] - xiM]}]''')
F("θ₁ = θ_c − α,   θ₂ = θ_c + α,    cos θ_c = −qQ_m/𝒥,   cos α = J/𝒥")
N("Interpretación geométrica: la banda [θ₁, θ₂] es la que barre un cono de semiángulo θ_c cuyo "
  "eje (J⃗) está inclinado en α respecto del eje z. Los Capítulos 4 y 5 describen el mismo "
  "movimiento desde dos puntos de vista.")

# ======================================================================
S("4. Solución exacta θ(λ) (ecs. 5.9–5.16)")
X("El **tiempo de Mino** se define por dλ = dτ/r². Con ξ' ≡ dξ/dλ = r² ξ̇, el factor r⁴ "
  "desaparece y la ecuación angular queda **desacoplada** de la radial:")
F("(ξ')² = r⁴ ξ̇² = Ξ(ξ)        (5.9)")
SS("Centro y semiamplitud (ecs. 5.10–5.11)")
I(r'''xi0 = Simplify[(xiP + xiM)/2]; Amp = Simplify[(xiP - xiM)/2];
Column[{ver[{"\[Xi]0" == xi0, "A" == Amp}],
  chequeo["5.10  \[Xi]0 = -qQm J/\[ScriptCapitalJ]^2,  A = K Sqrt[\[ScriptCapitalJ]^2 - J^2]/\[ScriptCapitalJ]^2", {xi0 + q Qm J/Jmod^2, Amp - K Sqrt[Jmod^2 - J^2]/Jmod^2}]}]''')
F("ξ₀ ≡ (ξ₊ + ξ₋)/2 = −qQ_m J / 𝒥²,    A ≡ (ξ₊ − ξ₋)/2 = K √(𝒥² − J²) / 𝒥²        (5.10)")
X("Completando el cuadrado, la parábola se escribe en forma de raíces y en forma centrada:")
I(r'''Column[{chequeo["5.11  \[CapitalXi] = \[ScriptCapitalJ]^2 (\[Xi]+ - \[Xi])(\[Xi] - \[Xi]-)", XiPot[x] - Jmod^2 (xiP - x) (x - xiM)],
  chequeo["5.11  \[CapitalXi] = \[ScriptCapitalJ]^2 [A^2 - (\[Xi] - \[Xi]0)^2]", XiPot[x] - Jmod^2 (Amp^2 - (x - xi0)^2)]}]''')
F("Ξ(ξ) = 𝒥² (ξ₊ − ξ)(ξ − ξ₋) = 𝒥² [A² − (ξ − ξ₀)²]        (5.11)")
F("(dξ/dλ)² = 𝒥² [A² − (ξ − ξ₀)²]        (5.12)")
X("5.12 es la integral de energía de un **oscilador armónico** de frecuencia 𝒥 centrado en ξ₀: "
  "es la misma forma que ẋ² = ω²(A² − x²).")
SS("Sustitución trigonométrica (ecs. 5.13–5.14)")
X("Se reemplaza ξ = ξ₀ + A cos ψ(λ) en 5.12. `Simplify` reduce A² − A²cos²ψ a A² sin²ψ:")
I(r'''xiPsi = xi0 + Amp Cos[\[Psi][\[Lambda]]];
{lhs, rhs} = Simplify[{D[xiPsi, \[Lambda]]^2, Jmod^2 (Amp^2 - (xiPsi - xi0)^2)}];
ver[lhs == rhs]''')
F("A² sin²ψ (dψ/dλ)² = 𝒥² A² sin²ψ    ⇒    (dψ/dλ)² = 𝒥²    ⇒    ψ(λ) = ±𝒥 (λ − λ₀)        (5.13–5.14)")
X("Al dividir por A² sin²ψ, la frecuencia 𝒥 queda sola: la fase avanza a ritmo **constante**. "
  "El signo ± sólo fija el sentido del recorrido, y se toma el positivo.")
SS("Una forma más robusta: la ecuación lineal de segundo orden")
X("Derivando 5.9 respecto de λ: 2ξ'ξ'' = Ξ'(ξ) ξ', o sea ξ'' = ½ Ξ'(ξ). Como Ξ es cuadrática, "
  "su derivada es **lineal**: la ecuación de movimiento es exactamente la de un oscilador armónico.")
I(r'''chequeo["\[Xi]'' = (1/2) \[CapitalXi]'(\[Xi]) = -\[ScriptCapitalJ]^2 (\[Xi] - \[Xi]0)", D[XiPot[x], x]/2 + Jmod^2 (x - xi0)]''')
F("d²ξ/dλ² = ½ Ξ'(ξ) = −𝒥² (ξ − ξ₀)")
X("`DSolveValue` resuelve esta ecuación diferencial lineal con condiciones iniciales. Se parte "
  "del punto de retorno ξ(0) = ξ₊ = ξ₀ + A con ξ'(0) = 0 (o sea λ₀ = 0). Sin condiciones "
  "iniciales, `DSolve` daría la solución general con dos constantes `C[1]`, `C[2]` (escrita con "
  "exponenciales complejas).")
I(r'''solLin = DSolveValue[{\[Xi]''[\[Lambda]] == -Jmod^2 (\[Xi][\[Lambda]] - xi0), \[Xi][0] == xi0 + Amp, \[Xi]'[0] == 0}, \[Xi][\[Lambda]], \[Lambda]] // ExpToTrig // FullSimplify''')
N("La ecuación de segundo orden no tiene la ambigüedad de signo de (ξ')² = Ξ en los puntos de "
  "retorno (donde ξ' = 0 y la raíz cuadrada cambia de rama). Por eso es la que conviene integrar "
  "numéricamente. Cambiar el punto de partida sólo corre la fase, λ → λ − λ₀.")
SS("Solución cerrada (ecs. 5.15–5.16)")
I(r'''xiL[\[Lambda]_] := xi0 + Amp Cos[Jmod (\[Lambda] - \[Lambda]0)];
Column[{chequeo["5.15 cumple (\[Xi]')^2 = \[CapitalXi](\[Xi])", D[xiL[\[Lambda]], \[Lambda]]^2 - XiPot[xiL[\[Lambda]]]],
  chequeo["5.15 cumple \[Xi]'' = -\[ScriptCapitalJ]^2(\[Xi] - \[Xi]0)", D[xiL[\[Lambda]], {\[Lambda], 2}] + Jmod^2 (xiL[\[Lambda]] - xi0)],
  chequeo["DSolveValue = 5.15 con \[Lambda]0 = 0", solLin - (xiL[\[Lambda]] /. \[Lambda]0 -> 0)]}]''')
F("ξ(λ) = cos θ(λ) = ξ₀ + A cos[𝒥 (λ − λ₀)]        (5.15)")
I(r'''thL[\[Lambda]_] := ArcCos[xiL[\[Lambda]]];
ver["\[Theta]"[\[Lambda]] == thL[\[Lambda]]]''')
F("θ(λ) = arccos[ −qQ_m J/𝒥² + (K √(𝒥² − J²)/𝒥²) cos(𝒥 (λ − λ₀)) ],    𝒥 = √(K² + q²Q_m²)        (5.16)")
X("Con los parámetros de la figura:")
I(r'''N[{Jmod, xi0, Amp} /. parC]''')

# ======================================================================
S("5. Comprobación numérica: 5.16 contra la ecuación polar sin resolver")
X("Se integra numéricamente la ecuación polar **original** en tiempo de Mino, sin usar ξ ni la "
  "fórmula cerrada. Derivando (θ')² = Θ(θ) se obtiene θ'' = ½ Θ'(θ). Se parte del punto de retorno "
  "θ₁ con θ' = 0 (eso corresponde a λ₀ = 0) y se compara con 5.16 durante tres períodos.")
I(r'''{JN, x0N, AN} = N[{Jmod, xi0, Amp} /. parC]; TN = 2 Pi/JN;
thCl[l_] := ArcCos[x0N + AN Cos[JN l]];
dThetaPot = D[ThetaPot[th], th] /. parC;
solTh = First@NDSolve[{\[Theta]''[l] == (dThetaPot /. th -> \[Theta][l])/2, \[Theta][0] == ArcCos[xpN], \[Theta]'[0] == 0},
   \[Theta], {l, 0, 3 TN}, AccuracyGoal -> 13, PrecisionGoal -> 13, MaxSteps -> Infinity];
errTh = Max@Table[Abs[(\[Theta][l] /. solTh) - thCl[l]], {l, 0, 3 TN, TN/400}]''')
I(r'''chequeo["NDSolve de la ecuaci\[OAcute]n polar = soluci\[OAcute]n cerrada 5.16 (error < 10^-8)", errTh < 10^-8]''')

# ======================================================================
S("6. Figura 5.1 — Trayectoria angular sobre la esfera")
X("Para dibujar la trayectoria angular también hace falta φ(λ). Por 3.25, "
  "dφ/dλ = r²φ̇ = u(θ)/sin²θ. Su forma cerrada se obtiene en el Capítulo 6; aquí basta "
  "integrarla numéricamente, usando el θ(λ) exacto.")
I(r'''solPh = First@NDSolve[{\[Phi]'[l] == ((J + q Qm Cos[thCl[l]])/Sin[thCl[l]]^2 /. parC), \[Phi][0] == 0}, \[Phi], {l, 0, 3 TN},
   AccuracyGoal -> 13, PrecisionGoal -> 13];
phN[l_] := \[Phi][l] /. solPh;
{phN[TN], 2 Pi // N}''')
X("El avance de φ en un período de nutación es exactamente 2π. Por eso el valor medio de "
  "dφ/dλ es 2π/T_θ = 𝒥, y r̂(λ) **se cierra** tras un período. En el Capítulo 4 eso se ve como un "
  "giro uniforme alrededor de J⃗.")
I(r'''Column[{chequeo["\[CapitalDelta]\[Phi] en un per\[IAcute]odo = 2\[Pi]  (|J| > |qQm|)", Abs[phN[TN] - 2 Pi] < 10^-8],
  chequeo["<d\[Phi]/d\[Lambda]> = \[ScriptCapitalJ]", Abs[phN[TN]/TN - JN] < 10^-8]}]''')
X("Panel izquierdo: la dirección r̂(λ) = (sin θ cos φ, sin θ sin φ, cos θ) sobre la esfera "
  "unitaria, con los dos paralelos θ₁ y θ₂ (en rojo) que limitan la banda. Panel derecho: θ(λ) "
  "dentro de la banda.")
I(r'''esf[th_, ph_] := {Sin[th] Cos[ph], Sin[th] Sin[ph], Cos[th]};
paralelo[t_] := ParametricPlot3D[esf[t Degree, p], {p, 0, 2 Pi}, PlotStyle -> Directive[cEventos, Dashed, AbsoluteThickness[1.5]]];
izq51 = Show[Graphics3D[{Opacity[0.12], GrayLevel[0.6], Sphere[]}],
   ParametricPlot3D[esf[thCl[l], phN[l]], {l, 0, TN}, PlotStyle -> Directive[cCosmo, AbsoluteThickness[3]], PlotPoints -> 200],
   paralelo[th1N], paralelo[th2N],
   Graphics3D[{Black, Arrowheads[0.04], Arrow[{{0, 0, 0}, {0, 0, 1.35}}], Text[Style["z", Bold, 15], {0, 0, 1.48}]}],
   PlotRange -> 1.5, Boxed -> False, Axes -> False, ViewPoint -> {2.4, -1.6, 1.1}, ImageSize -> 420,
   PlotLabel -> "Trayectoria angular (\[Theta], \[Phi]) sobre la esfera unitaria"];
der51 = Plot[thCl[l]/Degree, {l, 0, 3 TN}, Frame -> True, PlotStyle -> {cCosmo, AbsoluteThickness[2]},
   PlotRange -> {40, 150}, FrameLabel -> {"\[Lambda] (tiempo de Mino)", "\[Theta] (grados)"},
   Epilog -> {cEventos, Dashed, Line[{{0, th1N}, {3 TN, th1N}}], Line[{{0, th2N}, {3 TN, th2N}}],
     Black, Text["\[Theta]1", {3 TN, th1N + 5}], Text["\[Theta]2", {3 TN, th2N - 5}]},
   PlotLabel -> "\[Theta](\[Lambda]) toca la banda [\[Theta]1, \[Theta]2] tangencialmente", ImageSize -> 420];
fig51 = GraphicsRow[{izq51, der51}, ImageSize -> 900]''')
X("En los bordes de la banda dθ/dλ = 0, porque son raíces de Ξ: la curva los toca "
  "tangencialmente y nunca sale de ellos.")
I(r'''chequeo["\[Theta](\[Lambda]) nunca sale de [\[Theta]1, \[Theta]2]", And @@ Table[th1N - 10^-9 <= thCl[l]/Degree <= th2N + 10^-9, {l, 0, 3 TN, TN/500}]]''')

# ======================================================================
S("7. Período de libración (ec. 5.18)")
X("En 5.17 la fase 𝒥(λ − λ₀) avanza 2π en un período:")
F("cos θ(λ) = ξ₀ + A cos[𝒥 (λ − λ₀)]        (5.17)")
F("T_θ = 2π / 𝒥 = 2π / √(K² + q²Q_m²)        (5.18)")
I(r'''{2 Pi/Jmod, N[2 Pi/Jmod /. parC]}''')
SS("Isocronía: el período no depende de la amplitud")
X("La amplitud A y el centro ξ₀ dependen de J, pero 𝒥 = √(K² + q²Q_m²) **no**. Se dibujan órbitas "
  "con K = 4 fijo y J = 0, 1, 2, 3, 3.9: aunque las libraciones son muy distintas, todas vuelven a "
  "su punto de partida en λ = T_θ, 2T_θ, ... (líneas verticales).")
I(r'''famJ = {0, 1, 2, 3, 39/10};
thFam[jj_, l_] := ArcCos[xi0 + Amp Cos[Jmod l]] /. J -> jj /. parC;
Plot[Evaluate[Table[thFam[jj, l]/Degree, {jj, famJ}]], {l, 0, 3 TN}, Frame -> True,
  PlotStyle -> (Directive[AbsoluteThickness[2], #] & /@ {Black, Purple, cCosmo, Darker@Green, Orange}),
  FrameLabel -> {"\[Lambda] (tiempo de Mino)", "\[Theta] (grados)"}, PlotRange -> {0, 180},
  PlotLegends -> Placed[LineLegend[Row[{"J = ", N[#]}] & /@ famJ], Right],
  Epilog -> {Gray, Dashed, Table[Line[{{k TN, 0}, {k TN, 180}}], {k, 1, 3}]},
  PlotLabel -> "Isocron\[IAcute]a: mismo per\[IAcute]odo T_\[Theta] = 2\[Pi]/\[ScriptCapitalJ] para toda amplitud"]''')
I(r'''chequeo["\[Theta](T_\[Theta]) = \[Theta](0) para J = 0, 1, 2, 3, 3.9", Max@Table[Abs[thFam[jj, TN] - thFam[jj, 0]], {jj, famJ}] < 10^-12]''')
N("Ésta es la diferencia con un oscilador **no lineal** genérico (un péndulo, por ejemplo), cuyo "
  "período crece con la amplitud. Aquí no hay coincidencia numérica: en las variables (ξ, λ) la "
  "ecuación es exactamente lineal.")
SS("Unificación: mismo 𝒥, mismo período")
X("Dos partículas con distinta combinación (K, q) pero el mismo 𝒥 oscilan con el mismo período, "
  "aunque sus conos invariantes θ_c sean distintos. Ejemplo: la partícula de la tesina (q = 0.5, "
  "K = 4) y una con q = 4, cuyo K se ajusta para tener el mismo 𝒥.")
I(r'''q2 = 4; K2 = Sqrt[JN^2 - (q2 0.64)^2];
par2 = {q -> q2, Qm -> 16/25, K -> K2, J -> 3};
{K2, N[Jmod /. par2], N[thc/Degree /. parC], N[thc/Degree /. par2]}''')
I(r'''th2p[l_] := ArcCos[xi0 + Amp Cos[Jmod l]] /. par2;
Plot[{thCl[l]/Degree, th2p[l]/Degree}, {l, 0, 3 TN}, Frame -> True,
  PlotStyle -> {Directive[cCosmo, AbsoluteThickness[2]], Directive[cEventos, AbsoluteThickness[2], Dashed]},
  FrameLabel -> {"\[Lambda] (tiempo de Mino)", "\[Theta] (grados)"}, PlotRange -> {0, 180},
  PlotLegends -> Placed[LineLegend[{"q = 0.5, K = 4", Row[{"q = 4, K = ", NumberForm[K2, 4]}]}], {0.8, 0.15}],
  Epilog -> {Gray, Dashed, Table[Line[{{k TN, 0}, {k TN, 180}}], {k, 1, 3}]},
  PlotLabel -> "Distinto (K, q), mismo \[ScriptCapitalJ]: conos distintos, mismo per\[IAcute]odo"]''')
SS("Avance de φ por período: 2π o 0")
X("Por la forma cerrada del Capítulo 6, el avance de φ por período es π[sgn(J + qQ_m) + "
  "sgn(J − qQ_m)]: 2π si |J| > |qQ_m| y 0 si |J| < |qQ_m|. Se comprueba integrando dφ/dλ sobre "
  "un período con `NIntegrate`, para J = 3 y J = 0.2 (< qQ_m = 0.32).")
I(r'''dPhi[jj_] := NIntegrate[((J + q Qm #)/(1 - #^2) &[xi0 + Amp Cos[Jmod l]]) /. J -> jj /. parC, {l, 0, TN},
   WorkingPrecision -> 20, PrecisionGoal -> 12];
{dPhi[3], dPhi[1/5]}''')
I(r'''chequeo["\[CapitalDelta]\[Phi] = 2\[Pi] (J = 3) y 0 (J = 0.2 < qQm)", Abs[dPhi[3] - 2 Pi] < 10^-8 && Abs[dPhi[1/5]] < 10^-8]''')
N("**T_θ es un período en λ, no en τ ni en t.** Como dτ = r² dλ, el período en tiempo propio "
  "depende de cómo evoluciona r(λ) mientras θ oscila. Sólo en una órbita circular (r constante) "
  "se tiene Δτ = r² T_θ. La sección siguiente lo muestra en una órbita real.")

# ======================================================================
S("8. (extra) θ(λ) a lo largo de una órbita real")
X("Visualización adicional, que no es una figura de la tesina. Se integran las ecuaciones "
  "**completas** de Euler-Lagrange del Capítulo 3 (en B(r) con M = 1, Q = 0.8, γ = 0.05), junto con "
  "λ(τ) = ∫dτ/r². La órbita (E = 0.92, K = 4, J = 3) parte de r₀ = 10 y llega justo bajo el máximo "
  "del potencial (E_U ≈ 0.9207, Fig. 3.1): gira un rato cerca de r ≈ 3 y vuelve a salir.")
I(r'''par = {M -> 1, Q -> 4/5, Qe -> 12/25, Qm -> 16/25, \[Gamma] -> 1/20, m -> 1, q -> 1/2, K -> 4, J -> 3, En -> 92/100};
Bfun = Function[y, 1 - 2 M/y + Q^2/y^2 - \[Gamma] y];
Xc = {t[\[Tau]], r[\[Tau]], \[Theta][\[Tau]], \[Phi][\[Tau]]}; Xd = D[Xc, \[Tau]];
gX = DiagonalMatrix[{-B[r[\[Tau]]], 1/B[r[\[Tau]]], r[\[Tau]]^2, r[\[Tau]]^2 Sin[\[Theta][\[Tau]]]^2}];
Lag = 1/2 Xd . gX . Xd + q {-Qe/r[\[Tau]], 0, 0, -Qm Cos[\[Theta][\[Tau]]]} . Xd;
EL = Table[D[D[Lag, Xd[[i]]], \[Tau]] - D[Lag, Xc[[i]]], {i, 4}] /. B -> Bfun /. par;''')
X("Condiciones iniciales desde las integrales primeras 3.16, 3.24, 3.25 y 3.26, con la partícula "
  "entrando (ṙ < 0) y θ creciendo. `lam` es el tiempo de Mino acumulado.")
I(r'''r0 = 10; th0 = Pi/2;
ic = {t[0] == 0, r[0] == r0, \[Theta][0] == th0, \[Phi][0] == 0, lam[0] == 0,
   t'[0] == ((En - q Qe/r0)/Bfun[r0] /. par),
   r'[0] == -Sqrt[(En - q Qe/r0)^2 - Bfun[r0] (m^2 + K^2/r0^2) /. par],
   \[Theta]'[0] == Sqrt[ThetaPot[th0] /. par]/r0^2,
   \[Phi]'[0] == ((J + q Qm Cos[th0])/(r0^2 Sin[th0]^2) /. par)};
solO = First@NDSolve[Join[Thread[EL == 0], {lam'[\[Tau]] == 1/r[\[Tau]]^2}, ic, {WhenEvent[r[\[Tau]] > 12, "StopIntegration"]}],
   {t, r, \[Theta], \[Phi], lam}, {\[Tau], 0, 500}, AccuracyGoal -> 12, PrecisionGoal -> 12, MaxSteps -> Infinity];
tauF = (r /. solO)["Domain"][[1, 2]];
{tauF, lam[tauF] /. solO, (lam[tauF] /. solO)/TN}''')
X("Predicción de 5.15: en τ = 0 se tiene cos θ = 0 y ξ decreciendo, así que la fase inicial es "
  "ψ₀ = arccos(−ξ₀/A) ∈ (0, π) y cos θ = ξ₀ + A cos(𝒥 λ + ψ₀).")
I(r'''psi0 = ArcCos[-x0N/AN];
errO = Max@Table[Abs[Cos[\[Theta][s]] - (x0N + AN Cos[JN lam[s] + psi0])] /. solO, {s, 0, tauF, tauF/600}];
chequeo["en la \[OAcute]rbita completa, cos\[Theta] = \[Xi]0 + A cos(\[ScriptCapitalJ]\[Lambda] + \[Psi]0) (error < 10^-7)", errO < 10^-7]''')
X("Izquierda: θ en función del **tiempo propio** τ. La oscilación se \"estira\" donde la "
  "partícula pasa más tiempo, cerca de r ≈ 3. Derecha: la misma θ en función de λ, encima de la "
  "solución cerrada 5.16 (segmentada): es un oscilador perfecto.")
I(r'''pTau = Plot[{\[Theta][s]/Degree /. solO, 10 (r[s] /. solO)}, {s, 0, tauF}, Frame -> True,
   PlotStyle -> {Directive[cCosmo, AbsoluteThickness[2]], Directive[Gray, Dashed]}, PlotRange -> {0, 180},
   FrameLabel -> {"\[Tau] (tiempo propio)", "\[Theta] (grados)"}, PlotLegends -> Placed[{"\[Theta](\[Tau])", "10 r(\[Tau])"}, {0.8, 0.85}],
   PlotLabel -> "\[Theta] en tiempo propio: no es peri\[OAcute]dica", ImageSize -> 440];
pLam = Show[ParametricPlot[{lam[s], \[Theta][s]/Degree} /. solO, {s, 0, tauF}, PlotStyle -> Directive[cCosmo, AbsoluteThickness[3]],
    Frame -> True, Axes -> False, AspectRatio -> 1/GoldenRatio, FrameLabel -> {"\[Lambda] (tiempo de Mino)", "\[Theta] (grados)"},
    PlotLabel -> "\[Theta] en tiempo de Mino: oscilador exacto", ImageSize -> 440, GridLines -> None],
   Plot[ArcCos[x0N + AN Cos[JN l + psi0]]/Degree, {l, 0, lam[tauF] /. solO}, PlotStyle -> Directive[cEventos, Dashed, AbsoluteThickness[1.5]]],
   PlotRange -> {All, {0, 180}}];
GraphicsRow[{pTau, pLam}, ImageSize -> 900]''')

# ======================================================================
S("9. Resumen")
I(r'''Grid[Prepend[{Style[#1, Gray], Style[ver[#2], 15]} & @@@ {
    {"5.1", r^4 OverDot[\[Theta]]^2 == ThetaPot[\[Theta]]},
    {"5.5", "\[CapitalXi]"[\[Xi]] == -"\[ScriptCapitalJ]"^2 \[Xi]^2 - 2 q Qm J \[Xi] + K^2 - J^2},
    {"5.6", Subscript["\[Xi]", "\[PlusMinus]"] == (-q Qm J \[PlusMinus] K Sqrt["\[ScriptCapitalJ]"^2 - J^2])/"\[ScriptCapitalJ]"^2},
    {"5.8", Subscript["\[Xi]", "c"] == -q Qm/"\[ScriptCapitalJ]"},
    {"5.11", "\[CapitalXi]"[\[Xi]] == "\[ScriptCapitalJ]"^2 ("A"^2 - (\[Xi] - Subscript["\[Xi]", 0])^2)},
    {"5.15", Cos["\[Theta]"[\[Lambda]]] == Subscript["\[Xi]", 0] + "A" Cos["\[ScriptCapitalJ]" (\[Lambda] - \[Lambda]0)]},
    {"5.18", Subscript["T", "\[Theta]"] == 2 Pi/Jmod},
    {"extra", Subscript["\[Theta]", "1,2"] == Subscript["\[Theta]", "c"] \[MinusPlus] "\[Alpha]"}},
   {Style["Ec.", Bold], Style["Resultado obtenido", Bold]}],
 Alignment -> Left, Frame -> All, FrameStyle -> LightGray, Spacings -> {2, 1}]''')
X("**Conclusión:** con ξ = cos θ y el tiempo de Mino, la ecuación polar es exactamente un "
  "oscilador armónico en ξ, de frecuencia 𝒥. Los ángulos de retorno son las raíces de la "
  "cuadrática Ξ(ξ) (52.96° y 136.19°), la solución cerrada 5.16 coincide con la integración "
  "numérica (error < 10⁻⁸), y el período T_θ = 2π/𝒥 = 1.5658 es isócrono. Resultados adicionales "
  "que no están explícitos en el texto: θ₁,₂ = θ_c ∓ α (puente con el Capítulo 4); la forma lineal "
  "ξ'' = −𝒥²(ξ − ξ₀), sin ambigüedad de signo; el cambio de signo del avance de φ (2π o 0) "
  "comprobado numéricamente; y la validez de 5.15 a lo largo de una órbita completa de las "
  "ecuaciones de Euler-Lagrange.")

nb.escribir(AQUI / "Capitulo5_Completo.nb")
