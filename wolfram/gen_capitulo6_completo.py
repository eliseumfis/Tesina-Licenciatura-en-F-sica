#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo6_Completo.nb: cuaderno comentado (estilo "Clase 1A
comentada") del Capitulo 6 de la tesina (Movimiento azimutal phi y temporal t),
ecs. 6.1-6.51 y Figs. 6.1-6.2. Verificado antes en python/verificacion_capitulo6.py."""
import pathlib
from nbgen import Cuaderno

AQUI = pathlib.Path(__file__).resolve().parent
nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Capítulo 6 — Movimiento azimutal φ y temporal t")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico "
   "rodeado por quintaesencia» · Respaldo de las ecuaciones 6.1–6.51 y Figuras 6.1–6.2")
X("Idea del capítulo: con θ(λ) ya resuelto (Capítulo 5), quedan dos coordenadas. Las dos se "
  "**desacoplan** en tiempo de Mino dλ = dτ/r²:")
X("• **φ(λ)**: dφ/dλ depende sólo de ξ = cos θ, que ya se conoce. Con fracciones parciales y una "
  "integral de tabla (Gradshteyn & Ryzhik) se obtiene φ(λ) en forma **cerrada**, con dos arctan.")
X("• **t(r)**: dt/dλ depende sólo de r y es una función **racional**, con polos simples en los "
  "tres horizontes. Una división polinómica más los residuos de los tres polos reducen t(r) a "
  "cuatro integrales sobre √P₅(r). Ésas se escriben con **funciones de Lauricella** F_D, las "
  "mismas que se usan para r(λ) en el Capítulo 7.")
X("Cada resultado se compara con la ecuación impresa en la tesina usando `chequeo[...]`, que "
  "responde ✔ si la diferencia simplifica a cero. Las mismas identidades se verificaron antes en "
  "Python (python/verificacion_capitulo6.py).")

# ======================================================================
S("0. Preparación")
I(r'''ClearAll["Global`*"]''')
I(r'''$Assumptions = {q > 0, Qm > 0, J \[Element] Reals, K > 0, J^2 < K^2 + q^2 Qm^2, x \[Element] Reals, -1 < x < 1,
   \[Psi] \[Element] Reals, r > 0, En > 0, Qe > 0, \[Gamma] > 0};''')
I(r'''chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]''')
I(r'''vis = {Qm -> Subscript["Q", "m"], Qe -> Subscript["Q", "e"], Jmod -> "\[ScriptCapitalJ]", En -> "E",
   rm -> Subscript["r", "-"], rp -> Subscript["r", "+"], rpp -> Subscript["r", "++"], rg -> Subscript["r", "\[Gamma]"]};
ver[expr_] := TraditionalForm[expr /. vis]''')
X("Estilo de los gráficos (EB Garamond, sin grillas). Las Figs. 6.1 y 6.2 usan los parámetros "
  "de la tesina: M = 1, Q_e = 0.48, Q_m = 0.64, γ = 0.05, m = 1, q = 0.5, K = 4, J = 3, y E = 0.8 "
  "para el sector temporal.")
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 620};
SetOptions[#, Sequence @@ estilo, GridLines -> None] & /@ {Plot, ListLinePlot};
cEventos = RGBColor[0.85, 0.1, 0.1]; cCosmo = RGBColor[0.1, 0.25, 0.85];
parC = {q -> 1/2, Qm -> 16/25, K -> 4, J -> 3};
Jmod = Sqrt[K^2 + q^2 Qm^2];''')

# ======================================================================
S("1. La ecuación azimutal en tiempo de Mino (ec. 6.1)")
X("Del Capítulo 3 (ec. 3.25), φ̇ = csc²θ u/r² con u = J + qQ_m cos θ. Multiplicando por r² se "
  "pasa a tiempo de Mino (dφ/dλ = r² φ̇) y **r desaparece**. Con ξ = cos θ, sin²θ = 1 − ξ²:")
I(r'''uXi[x_] := J + q Qm x;
dphidl[x_] := uXi[x]/(1 - x^2);
ver["d\[Phi]/d\[Lambda]" == dphidl[\[Xi]]]''')
F("dφ/dλ = r² φ̇ = u(θ)/sin²θ = u(ξ)/(1 − ξ²),    ξ ≡ cos θ,   u(ξ) = J + qQ_m ξ        (6.1)")
N("Como ξ(λ) = ξ₀ + A cos[𝒥(λ − λ₀)] se conoce en forma cerrada (ec. 5.15), dφ/dλ es una "
  "función **explícita y acotada** de λ (la partícula nunca toca los polos ξ = ±1, Cap. 5). "
  "Sólo queda integrarla.")

# ======================================================================
S("2. Fracciones parciales (ecs. 6.2–6.4)")
X("`Apart[expr, x]` descompone una función racional de x en fracciones parciales:")
I(r'''Apart[dphidl[x], x]''')
I(r'''Column[{chequeo["6.2\[Dash]6.3  u/(1 - \[Xi]^2) = A/(1 - \[Xi]) + B/(1 + \[Xi]),  A = (J + qQm)/2,  B = (J - qQm)/2",
   dphidl[x] - ((J + q Qm)/2/(1 - x) + (J - q Qm)/2/(1 + x))]}]''')
F("u(ξ)/(1 − ξ²) = A/(1 − ξ) + B/(1 + ξ),    A = (J + qQ_m)/2,   B = (J − qQ_m)/2        (6.2–6.3)")
F("dφ/dλ = [(J + qQ_m)/2] / [1 − ξ(λ)] + [(J − qQ_m)/2] / [1 + ξ(λ)]        (6.4)")
X("Física de la descomposición: el primer término \"vive\" cerca del polo norte (ξ → 1) y el "
  "segundo cerca del polo sur (ξ → −1). Cada uno aporta su propio arctan en la solución.")

# ======================================================================
S("3. Sustitución ξ = ξ₀ + A cos ψ (ecs. 6.5–6.9)")
X("Con ψ ≡ 𝒥(λ − λ₀), los denominadores son lineales en cos ψ. Se definen α∓:")
I(r'''xi0 = -q Qm J/Jmod^2; Amp = K Sqrt[Jmod^2 - J^2]/Jmod^2;
xiP = xi0 + Amp; xiM = xi0 - Amp;
alM = 1 - xi0; alP = 1 + xi0;
ver[{Subscript["\[Alpha]", "-"] == alM, Subscript["\[Alpha]", "+"] == alP}]''')
F("1 − ξ = α₋ − A cos ψ,  α₋ ≡ 1 − ξ₀;     1 + ξ = α₊ + A cos ψ,  α₊ ≡ 1 + ξ₀        (6.5–6.6)")
I(r'''Column[{chequeo["6.7  \[Alpha]-^2 - A^2 = (1 - \[Xi]+)(1 - \[Xi]-)", alM^2 - Amp^2 - (1 - xiP) (1 - xiM)],
  chequeo["6.8  \[Alpha]+^2 - A^2 = (1 + \[Xi]+)(1 + \[Xi]-)", alP^2 - Amp^2 - (1 + xiP) (1 + xiM)]}]''')
F("α₋² − A² = (1 − ξ₊)(1 − ξ₋) > 0,     α₊² − A² = (1 + ξ₊)(1 + ξ₋) > 0        (6.7–6.8)")
X("Ambas son positivas porque −1 < ξ₋ ≤ ξ₊ < 1. Entonces la ecuación queda:")
F("dφ/dλ = ½ (J + qQ_m)/(α₋ − A cos ψ) + ½ (J − qQ_m)/(α₊ + A cos ψ)        (6.9)")
F("∫dφ = [(J + qQ_m)/(2𝒥)] ∫ dψ/(α₋ − A cos ψ) + [(J − qQ_m)/(2𝒥)] ∫ dψ/(α₊ + A cos ψ)        (6.10)")

# ======================================================================
S("4. La integral de tabla (ec. 6.11)")
X("Gradshteyn & Ryzhik (2007) dan la primitiva para a > |b|. Se comprueba derivándola, con los "
  "dos signos (σ = ±1):")
I(r'''prim[a_, b_, \[Sigma]_] := 2/Sqrt[a^2 - b^2] ArcTan[Sqrt[(a + \[Sigma] b)/(a - \[Sigma] b)] Tan[\[Psi]/2]];
Column[Table[chequeo[Row[{"6.11  d/d\[Psi] primitiva = 1/(a - ", \[Sigma], " b cos\[Psi])"}],
    Simplify[D[prim[a, b, \[Sigma]], \[Psi]] - 1/(a - \[Sigma] b Cos[\[Psi]]), a > b > 0]], {\[Sigma], {1, -1}}]]''')
F("∫ dψ/(α ∓ A cos ψ) = [2/√(α² − A²)] arctan[ √((α ± A)/(α ∓ A)) tan(ψ/2) ] + cte        (6.11)")

# ======================================================================
S("5. Forma cerrada φ(λ) (ecs. 6.12–6.14)")
X("**El paso clave (6.14):** α∓² − A² es un cuadrado perfecto. Por eso el prefactor de cada "
  "arctan se reduce a un **signo**:")
I(r'''Column[{chequeo["6.14  \[Alpha]-^2 - A^2 = (J + qQm)^2/\[ScriptCapitalJ]^2", alM^2 - Amp^2 - (J + q Qm)^2/Jmod^2],
  chequeo["6.14  \[Alpha]+^2 - A^2 = (J - qQm)^2/\[ScriptCapitalJ]^2", alP^2 - Amp^2 - (J - q Qm)^2/Jmod^2]}]''')
F("√(α∓² − A²) = |J ± qQ_m| / 𝒥    ⇒    (J ± qQ_m)/(𝒥 √(α∓² − A²)) = sgn(J ± qQ_m)        (6.14)")
F("φ(λ) − φ₀ = Σ± sgn(J ± qQ_m) arctan[ √((α∓ ± A)/(α∓ ∓ A)) tan(ψ/2) ],   α∓ = 1 ± qQ_m J/𝒥²,  ψ = 𝒥(λ − λ₀)        (6.12–6.13)")
SS("Continuación de rama")
X("tan(ψ/2) diverge en ψ = π, 3π, ...: ahí arctan salta de +π/2 a −π/2. Para que φ sea continua, "
  "la tesina suma π en cada cruce. Una forma equivalente que **no necesita** esa contabilidad "
  "(se deduce de la fórmula de arctan de una diferencia) es:")
F("arctan[k tan x] (continuado) = x + arctan[ (k − 1) sin x cos x / (cos²x + k sin²x) ],   x = ψ/2,  k > 0")
X("El denominador cos²x + k sin²x nunca se anula, así que esta expresión es suave en todo λ. Se "
  "comprueba que tiene la misma derivada que arctan(k tan x) y el mismo valor en x = 0:")
I(r'''cont[k_, y_] := y + ArcTan[(k - 1) Sin[y] Cos[y]/(Cos[y]^2 + k Sin[y]^2)];
Column[{chequeo["d/dx cont = d/dx arctan(k tan x)", Simplify[D[cont[k, y], y] - D[ArcTan[k Tan[y]], y], k > 0]],
  chequeo["cont(k, 0) = 0", cont[k, 0]]}]''')
X("Con eso se arma φ(λ) (con λ₀ = 0, en el punto de retorno θ₁, y φ₀ = 0):")
I(r'''phiCl[l_] := Module[{ps = Jmod l},
   Sign[J + q Qm] cont[Sqrt[(alM + Amp)/(alM - Amp)], ps/2] + Sign[J - q Qm] cont[Sqrt[(alP - Amp)/(alP + Amp)], ps/2]];''')
X("**Avance por período de nutación.** Cuando ψ avanza 2π, cada cont(k, ψ/2) avanza exactamente "
  "π. Entonces Δφ = π[sgn(J + qQ_m) + sgn(J − qQ_m)]: **2π** si |J| > |qQ_m| y **0** si "
  "|J| < |qQ_m|. Se comprueba para J = 3, 0.2 y −2:")
I(r'''TN = N[2 Pi/Jmod /. parC];
Table[{jj, N[phiCl[TN] /. J -> jj /. parC]}, {jj, {3, 1/5, -2}}]''')
I(r'''chequeo["\[CapitalDelta]\[Phi] = 2\[Pi], 0, -2\[Pi] para J = 3, 0.2, -2", Max@Abs[Table[N[phiCl[TN] /. J -> jj /. parC], {jj, {3, 1/5, -2}}] - {2 Pi, 0, -2 Pi}] < 10^-10]''')

# ======================================================================
S("6. Figura 6.1 — φ(λ): forma cerrada contra cuadratura")
X("Se integra numéricamente 6.1 con `NDSolve`, usando ξ(λ) de 5.15, y se compara con la forma "
  "cerrada. Panel superior: φ(λ). Panel inferior: dφ/dλ, comparando el integrando u/sin²θ con la "
  "derivada (simbólica, `D`) de la forma cerrada.")
I(r'''{JN, x0N, AN} = N[{Jmod, xi0, Amp} /. parC, 25];
xiN[l_] := x0N + AN Cos[JN l];
solPhi = First@NDSolve[{ph'[l] == ((J + q Qm xiN[l])/(1 - xiN[l]^2) /. parC), ph[0] == 0}, ph, {l, 0, 3 TN},
   WorkingPrecision -> 25, AccuracyGoal -> 16, PrecisionGoal -> 16];
phiClN[l_] = phiCl[l] /. parC;
dphiClN[l_] = D[phiClN[l], l];
errPhi = Max@Table[Abs[(ph[l] /. solPhi) - phiClN[l]], {l, 0, 3 TN, TN/300}]''')
I(r'''chequeo["Fig. 6.1: forma cerrada 6.12 = cuadratura (error < 10^-8)", errPhi < 10^-8]''')
I(r'''p61a = Plot[{ph[l] /. solPhi, phiClN[l]}, {l, 0, 3 TN}, Frame -> True,
   PlotStyle -> {Directive[cCosmo, AbsoluteThickness[4], Opacity[0.5]], Directive[Black, Dashed, AbsoluteThickness[1.5]]},
   FrameLabel -> {None, "\[Phi](\[Lambda])"}, PlotLegends -> Placed[{"cuadratura de 6.1", "forma cerrada 6.12"}, {0.25, 0.8}],
   PlotLabel -> "Movimiento azimutal (K = 4, J = 3, q = 0.5, Q_m = 0.64)", ImageSize -> 620];
p61b = Plot[{(J + q Qm xiN[l])/(1 - xiN[l]^2) /. parC, dphiClN[l]}, {l, 0, 3 TN}, Frame -> True,
   PlotStyle -> {Directive[cEventos, AbsoluteThickness[4], Opacity[0.5]], Directive[Black, Dashed, AbsoluteThickness[1.5]]},
   FrameLabel -> {"\[Lambda] (tiempo de Mino)", "d\[Phi]/d\[Lambda]"}, PlotLegends -> Placed[{"u/sin^2\[Theta]", "d/d\[Lambda] (forma cerrada)"}, {0.8, 0.8}],
   ImageSize -> 620];
fig61 = Column[{p61a, p61b}]''')
X("(extra) La misma forma cerrada para los tres regímenes de signo: J = 3 (avance 2π por período), "
  "J = 0.2 < qQ_m (φ oscila sin avanzar) y J = −2 (retrocede 2π por período).")
I(r'''Plot[Evaluate[Table[phiCl[l] /. J -> jj /. parC, {jj, {3, 1/5, -2}}]], {l, 0, 3 TN}, Frame -> True,
  PlotStyle -> {Directive[cCosmo, AbsoluteThickness[2]], Directive[Darker@Green, AbsoluteThickness[2]], Directive[cEventos, AbsoluteThickness[2]]},
  FrameLabel -> {"\[Lambda] (tiempo de Mino)", "\[Phi](\[Lambda])"},
  PlotLegends -> Placed[{"J = 3", "J = 0.2 (< qQ_m)", "J = -2"}, {0.2, 0.8}],
  Epilog -> {Gray, Dashed, Table[Line[{{k TN, -20}, {k TN, 20}}], {k, 1, 3}]},
  PlotLabel -> "Avance de \[Phi] por per\[IAcute]odo: \[Pi][sgn(J + qQ_m) + sgn(J - qQ_m)]"]''')

# ======================================================================
S("7. El sector temporal: dt/dλ racional en r (ecs. 6.15–6.18)")
X("De 3.26, ṫ = (E − qQ_e/r)/B(r). En tiempo de Mino:")
I(r'''Bfun[y_] := 1 - 2 M/y + Q^2/y^2 - \[Gamma] y;
dtdl[y_] := y^2 (En - q Qe/y)/Bfun[y];
ver["dt/d\[Lambda]" == Simplify[dtdl[r]]]''')
F("dt/dλ = r² ṫ = (r²/B(r)) (E − qQ_e/r)        (6.15)")
SS("Factorización de B(r) con los horizontes (ec. 6.16)")
X("Por 2.40, r²B(r) = −γ (r − r₋)(r − r₊)(r − r₊₊). Comparar coeficientes da las condiciones de "
  "Viète sobre los horizontes. `CoefficientList` lista los coeficientes de la diferencia, que deben "
  "anularse:")
I(r'''Dr = (r - rm) (r - rp) (rpp - r);
S1 = rm + rp + rpp; S2 = rm rp + rm rpp + rp rpp; S3 = rm rp rpp;
CoefficientList[Expand[r^2 Bfun[r] - \[Gamma] Dr], r]''')
X("Es decir: γS₁ = 1, γS₂ = 2M y γS₃ = Q². Se comprueba con los horizontes numéricos de la tesina "
  "(`NSolve` sobre el polinomio r²B(r)):")
I(r'''parBH = {M -> 1, Q -> 4/5, Qe -> 12/25, Qm -> 16/25, \[Gamma] -> 1/20, m -> 1, q -> 1/2, K -> 4, J -> 3, En -> 4/5};
{rmN, rpN, rppN} = Sort[y /. NSolve[(y^2 Bfun[y] /. parBH) == 0, y, WorkingPrecision -> 40]];
horN = {rm -> rmN, rp -> rpN, rpp -> rppN};
{N[{rmN, rpN, rppN}, 10], chequeo["Vi\[EGrave]te: \[Gamma]S1 = 1, \[Gamma]S2 = 2M, \[Gamma]S3 = Q^2", Chop[N[{\[Gamma] S1 - 1, \[Gamma] S2 - 2 M, \[Gamma] S3 - Q^2} /. horN /. parBH, 30], 10^-25]]}''')
F("B(r) = (r − r₋)(r − r₊)(r₊₊ − r) / (3r_γ r²) = 𝒟(r)/(3r_γ r²),    r_γ = 1/(3γ)        (6.16)")
N("Cuidado con el orden del último factor: es (r₊₊ − r), no (r − r₊₊). Con el orden \"natural\" "
  "cambia el signo global de 𝒟 y de los tres residuos.")
X("Entonces dt/dλ es un cociente de polinomios: 𝒩 de grado 4 sobre 𝒟 de grado 3. A partir de aquí "
  "se trabaja con r₋, r₊, r₊₊ simbólicos, y r_γ = 1/(3γ) se escribe `rg`:")
I(r'''Nr = 3 rg r^2 (En r^2 - q Qe r);
{ver["dt/d\[Lambda]" == Nr/Dr], ver["\[ScriptCapitalN]"[r] == Expand[Nr]]}''')
F("dt/dλ = 𝒩(r)/𝒟(r),    𝒩(r) = 3r_γ r²(E r² − qQ_e r) = 3r_γ E r⁴ − 3r_γ qQ_e r³        (6.17–6.18)")

# ======================================================================
S("8. División polinómica (ecs. 6.19–6.30)")
I(r'''chequeo["6.19  \[ScriptCapitalD] = -r^3 + S1 r^2 - S2 r + S3", Dr - (-r^3 + S1 r^2 - S2 r + S3)]''')
F("𝒟(r) = −r³ + S₁r² − S₂r + S₃,   S₁ = r₋ + r₊ + r₊₊,  S₂ = r₋r₊ + r₋r₊₊ + r₊r₊₊,  S₃ = r₋r₊r₊₊        (6.19–6.20)")
SS("Identidades de suma sobre las raíces (ecs. 6.21–6.23)")
X("Para un cúbico con raíces simples, Σᵢ rᵢᵏ/𝒟'(rᵢ) vale 0 para k = 0, 1 y 1/a₃ para k = 2 (aquí "
  "a₃ = −1). Para k = 3 y 4 aparecen las sumas simétricas de las raíces. `Together` junta todo en "
  "una sola fracción:")
I(r'''Dp = D[Dr, r];
sumaK[k_] := Together[Sum[ri^k/(Dp /. r -> ri), {ri, {rm, rp, rpp}}]];
Column[{chequeo["6.22  \[CapitalSigma] 1/D' = 0,  \[CapitalSigma] r/D' = 0,  \[CapitalSigma] r^2/D' = -1", {sumaK[0], sumaK[1], sumaK[2] + 1}],
  chequeo["6.23  \[CapitalSigma] r^3/D' = -S1,  \[CapitalSigma] r^4/D' = -S1^2 + S2", {sumaK[3] + S1, sumaK[4] - (-S1^2 + S2)}]}]''')
F("Σᵢ 1/𝒟'(rᵢ) = 0,   Σᵢ rᵢ/𝒟'(rᵢ) = 0,   Σᵢ rᵢ²/𝒟'(rᵢ) = −1,   Σᵢ rᵢ³/𝒟'(rᵢ) = −S₁,   Σᵢ rᵢ⁴/𝒟'(rᵢ) = −S₁² + S₂        (6.21–6.23)")
SS("Cociente y resto")
X("`PolynomialQuotientRemainder[N, D, r]` hace la división larga 𝒩 = 𝒟 𝒬 + ℛ, con 𝒬 de grado 1 y "
  "ℛ de grado 2:")
I(r'''{Qr, Rr} = PolynomialQuotientRemainder[Nr, Dr, r];
Column[{chequeo["6.29  Q = -3 r\[Gamma] [E r + E S1 - qQe]", Qr - (-3 rg (En r + En S1 - q Qe))],
  chequeo["6.30  R(r) de la tesina", Rr - (-3 rg ((En S2 - En S1^2 + q Qe S1) r^2 + (En S2 S1 - S2 q Qe - En S3) r + (q Qe S3 - En S1 S3)))],
  chequeo["N = D Q + R", Nr - (Dr Qr + Rr)]}]''')
X("Lo que hace la tesina a mano (6.24–6.28): se escribe 𝒬 = αr + β, se expande 𝒟𝒬 y se igualan "
  "los coeficientes de r⁴ y r³ con los de 𝒩:")
I(r'''DQ = CoefficientList[Expand[Dr (\[Alpha] r + \[Beta])], r];
solAB = First@Solve[{DQ[[5]] == 3 rg En, DQ[[4]] == -3 rg q Qe}, {\[Alpha], \[Beta]}];
{Reverse[DQ], ver[solAB]}''')
I(r'''chequeo["6.27\[Dash]6.28  \[Alpha] = -3r\[Gamma] E,  \[Beta] = 3r\[Gamma](qQe - E S1)", {(\[Alpha] /. solAB) + 3 rg En, (\[Beta] /. solAB) - 3 rg (q Qe - En S1)}]''')
F("𝒟𝒬 = −αr⁴ + (αS₁ − β)r³ + (βS₁ − αS₂)r² + (αS₃ − βS₂)r + βS₃,   α = −3r_γE,   β = 3r_γ[qQ_e − ES₁]        (6.26–6.28)")
F("𝒬(r) = −3r_γ [Er + ES₁ − qQ_e]        (6.29)")
F("ℛ(r) = −3r_γ ( [ES₂ − ES₁² + qQ_eS₁] r² + [ES₂S₁ − S₂qQ_e − ES₃] r + [qQ_eS₃ − ES₁S₃] )        (6.30)")
N("En la tesina, la expansión 6.26 está rotulada \"𝒩(r) = ...\", pero es el producto 𝒟(r)𝒬(r). "
  "Sólo sus dos primeros coeficientes (r⁴ y r³) coinciden con los de 𝒩. Los otros tres forman el "
  "resto ℛ.")

# ======================================================================
S("9. Residuos en los tres horizontes (ecs. 6.31–6.39)")
X("Como 𝒟 tiene tres raíces simples, ℛ/𝒟 se descompone en tres polos. El residuo en rᵢ es "
  "ℛ(rᵢ)/𝒟'(rᵢ) = 𝒩(rᵢ)/𝒟'(rᵢ), porque 𝒟(rᵢ)𝒬(rᵢ) = 0:")
I(r'''Column[{chequeo["6.32  D'(r)", Dp - ((r - rp) (rpp - r) + (r - rm) (rpp - r) - (r - rm) (r - rp))],
  chequeo["6.33\[Dash]6.35  D'(r-), D'(r+), D'(r++)", {(Dp /. r -> rm) + (rp - rm) (rpp - rm), (Dp /. r -> rp) - (rp - rm) (rpp - rp), (Dp /. r -> rpp) + (rpp - rm) (rpp - rp)}]}]''')
F("𝒟'(r₋) = −(r₊ − r₋)(r₊₊ − r₋),   𝒟'(r₊) = (r₊ − r₋)(r₊₊ − r₊),   𝒟'(r₊₊) = −(r₊₊ − r₋)(r₊₊ − r₊)        (6.33–6.35)")
I(r'''Res = Table[(Nr /. r -> ri)/(Dp /. r -> ri), {ri, {rm, rp, rpp}}];
Column[{chequeo["6.36  Res-", Res[[1]] + 3 rg rm^3 (En rm - q Qe)/((rp - rm) (rpp - rm))],
  chequeo["6.37  Res+", Res[[2]] - 3 rg rp^3 (En rp - q Qe)/((rp - rm) (rpp - rp))],
  chequeo["6.38  Res++", Res[[3]] + 3 rg rpp^3 (En rpp - q Qe)/((rpp - rm) (rpp - rp))],
  chequeo["6.31 / 6.39  N/D = Q + \[CapitalSigma] Res_i/(r - r_i)", Together[Nr/Dr - Qr - Sum[Res[[i]]/(r - {rm, rp, rpp}[[i]]), {i, 3}]]]}]''')
F("Res₋ = −3r_γ r₋³(Er₋ − qQ_e)/[(r₊ − r₋)(r₊₊ − r₋)],  Res₊ = 3r_γ r₊³(Er₊ − qQ_e)/[(r₊ − r₋)(r₊₊ − r₊)],  Res₊₊ = −3r_γ r₊₊³(Er₊₊ − qQ_e)/[(r₊₊ − r₋)(r₊₊ − r₊)]        (6.36–6.38)")
F("dt/dλ = −3r_γ [Er + ES₁ − qQ_e] + Σ_{i ∈ {−,+,++}} Resᵢ/(r − rᵢ)        (6.39)")
X("Cada horizonte aporta un **polo simple** de dt/dλ. Al integrar, ∫dλ/(r − rᵢ) da un logaritmo: "
  "t diverge logarítmicamente al acercarse a cada horizonte. Es el mismo fenómeno de la coordenada "
  "de Schwarzschild, y es un efecto de las coordenadas, no de la física local. Con r_γ = 1/(3γ), "
  "la forma compacta 6.50 es Resᵢ = rᵢ³(Erᵢ − qQ_e)/(γ𝒟'(rᵢ)):")
I(r'''chequeo["6.50  Res_i = r_i^3(E r_i - qQe)/(\[Gamma] D'(r_i))  con r\[Gamma] = 1/(3\[Gamma])", (Res /. rg -> 1/(3 \[Gamma])) - Table[ri^3 (En ri - q Qe)/(\[Gamma] (Dp /. r -> ri)), {ri, {rm, rp, rpp}}]]''')
X("Con los valores numéricos (E = 0.8):")
I(r'''ResN = N[Res /. rg -> 1/(3 \[Gamma]) /. horN /. parBH, 30];
N[ResN, 10]''')

# ======================================================================
S("10. Solución exacta t(r) con funciones de Lauricella (ecs. 6.40–6.51)")
X("Con dr/dλ = √P₅(r) (ec. 7.5, la ecuación radial del Capítulo 7), dλ = dr/√P₅ y 6.39 se integra "
  "término a término desde un punto de retorno e₁ (una raíz de P₅):")
F("t(r) − t(e₁) = −3r_γ [E I₁(r) + (ES₁ − qQ_e) λ(r)] + Σᵢ Resᵢ Πᵢ(r)        (6.41–6.42)")
F("λ(r) = ∫_{e₁}^{r} dr'/√P₅,    I₁(r) = ∫_{e₁}^{r} r' dr'/√P₅,    Πᵢ(r) = ∫_{e₁}^{r} dr'/[(r' − rᵢ)√P₅]")
SS("El polinomio radial P₅(r) y sus raíces")
I(r'''P5[y_] := y^4 (En - q Qe/y)^2 - y^4 Bfun[y] (m^2 + K^2/y^2);
P5n[y_] = Expand[P5[y] /. parBH];
raices = y /. NSolve[P5n[y] == 0, y, WorkingPrecision -> 40];
{ea, eb, ec} = Sort@Select[raices, Im[#] == 0 &];
{N[P5n[y], 6], N[raices, 10]}''')
X("Con E = 0.8 hay tres raíces reales: e_a = 0.397343, e_b = 2.18496 y e_c = 5.67784, más un "
  "par complejo. P₅ > 0 (movimiento permitido) en (e_a, e_b) y en r > e_c. La primera zona "
  "**contiene a r₊ y a r₋**: es el régimen de rebote de la Fig. 6.2, en que la partícula cruza los "
  "dos horizontes.")
SS("La función de Lauricella F_D")
X("Se usa la representación integral de Euler (Apéndice B, ec. B.3), válida para Re c > Re a > 0. "
  "`Times @@ lista` multiplica los elementos de la lista. `NIntegrate` maneja bien la singularidad "
  "integrable t^(a−1) en t = 0:")
I(r'''fD[a_, b_List, c_, x_List] := Gamma[c]/(Gamma[a] Gamma[c - a]) NIntegrate[s^(a - 1) (1 - s)^(c - a - 1) Times @@ ((1 - x s)^-b), {s, 0, 1},
   WorkingPrecision -> 30, PrecisionGoal -> 20, MaxRecursion -> 30];''')
X("Comprobación: con una variable debe dar la hipergeométrica de Gauss ₂F₁, y con dos la función "
  "de Appell F₁. Ambas están implementadas en Mathematica (`Hypergeometric2F1`, `AppellF1`):")
I(r'''{chequeo["F_D^(1) = 2F1", Abs[fD[1/2, {1/2}, 3/2, {3/10}] - Hypergeometric2F1[1/2, 1/2, 3/2, 3/10]] < 10^-18],
 chequeo["F_D^(2) = Appell F1", Abs[fD[1/2, {1/2, 1}, 3/2, {3/10, -7/10}] - AppellF1[1/2, 1/2, 1, 3/2, 3/10, -7/10]] < 10^-18]}''')
SS("La sustitución afín y las cuatro integrales (ecs. 6.43–6.47)")
X("Con r' = e₁ + (r − e₁)s, cada factor (r' − e_j) se escribe (e₁ − e_j)(1 − x_j s), con "
  "x_j = (r − e₁)/(e_j − e₁). Todo el r queda en el prefactor C(r) y en los argumentos x_j:")
F("C(r) = √[ (r − e₁) / (m²γ ∏_{j=2}^{5}(e_j − e₁)) ],    x_j = (r − e₁)/(e_j − e₁),    yᵢ = (r − e₁)/(rᵢ − e₁)        (6.43, 6.49–6.50)")
F("λ(r) = 2C F_D⁽⁴⁾(½; ½,½,½,½; 3/2; x₂,…,x₅)        (6.44)")
F("I₁(r) = e₁λ(r) + (2/3)(r − e₁) C F_D⁽⁴⁾(3/2; ½,½,½,½; 5/2; x₂,…,x₅)        (6.46)")
F("Πᵢ(r) = [2C/(e₁ − rᵢ)] F_D⁽⁵⁾(½; 1,½,½,½,½; 3/2; yᵢ, x₂,…,x₅)        (6.47)")
X("En Πᵢ el exponente del nuevo factor es b = 1 (un polo simple, no una raíz cuadrada). La función "
  "`tLaur` arma 6.48 completa. El signo σ es +1 si r ≥ e₁ y −1 si r ≤ e₁: es el signo de la "
  "integral orientada ∫_{e₁}^{r}.")
I(r'''tLaur[e1_, rr_] := Module[{otras, C0, xs, sg, F1, F2, F5, rgN, S1N, ys},
   otras = DeleteCases[raices, z_ /; Abs[z - e1] < 10^-20];
   sg = If[rr >= e1, 1, -1];
   C0 = sg Sqrt[(rr - e1)/((m^2 \[Gamma] /. parBH) Times @@ (otras - e1))];
   xs = (rr - e1)/(otras - e1);
   ys = (rr - e1)/({rmN, rpN, rppN} - e1);
   rgN = 1/(3 \[Gamma]) /. parBH; S1N = rmN + rpN + rppN;
   F1 = fD[1/2, {1/2, 1/2, 1/2, 1/2}, 3/2, xs];
   F2 = fD[3/2, {1/2, 1/2, 1/2, 1/2}, 5/2, xs];
   F5 = Table[fD[1/2, {1, 1/2, 1/2, 1/2, 1/2}, 3/2, Prepend[xs, ys[[i]]]], {i, 3}];
   <|"lambda" -> 2 C0 F1, "I1" -> e1 2 C0 F1 + 2/3 (rr - e1) C0 F2,
    "t" -> 2 C0 (-3 rgN (En (e1 + S1N) - q Qe) F1 - En rgN (rr - e1) F2 + Sum[ResN[[i]]/(e1 - {rmN, rpN, rppN}[[i]]) F5[[i]], {i, 3}]) /. parBH|>];''')
F("t(r) − t(e₁) = ±2C(r) { −3r_γ[E(e₁ + S₁) − qQ_e] F_D⁽⁴⁾(½;…;3/2;x) − E r_γ (r − e₁) F_D⁽⁴⁾(3/2;…;5/2;x) + Σᵢ Resᵢ/(e₁ − rᵢ) F_D⁽⁵⁾(½;1,½,…;3/2;yᵢ,x) }        (6.48)")
X("**Comprobación** contra la cuadratura directa de 6.15 (∫ dt/dλ · dr/√P₅), en las dos ramas "
  "permitidas y sin cruzar ningún horizonte. Rama exterior: de e₁ = e_c = 5.678 hacia afuera, "
  "hasta r = 8. Rama de rebote: de e₁ = e_b = 2.185 hacia adentro, hasta r = 2 (antes de r₊ = 1.81):")
I(r'''cuad[e1_, rr_] := <|"lambda" -> NIntegrate[1/Sqrt[P5n[y]], {y, e1, rr}, WorkingPrecision -> 30, PrecisionGoal -> 18],
   "I1" -> NIntegrate[y/Sqrt[P5n[y]], {y, e1, rr}, WorkingPrecision -> 30, PrecisionGoal -> 18],
   "t" -> NIntegrate[(dtdl[y] /. parBH)/Sqrt[P5n[y]], {y, e1, rr}, WorkingPrecision -> 30, PrecisionGoal -> 18]|>;
comp = Table[{N[c[[1]], 6], c[[2]], Chop@N[Values[tLaur @@ c], 15], Chop@N[Values[cuad @@ c], 15]}, {c, {{ec, 8}, {eb, 2}}}];
Grid[Prepend[comp, {"e1", "r", "Lauricella {\[Lambda], I1, t}", "cuadratura {\[Lambda], I1, t}"}], Frame -> All]''')
I(r'''chequeo["6.44, 6.46, 6.48: Lauricella = cuadratura en las dos ramas (diferencia < 10^-15)",
  Max@Abs[Flatten[Table[Values[tLaur @@ c] - Values[cuad @@ c], {c, {{ec, 8}, {eb, 2}}}]]] < 10^-15]''')
N("El ± de 6.48 es el signo de la integral **orientada** ∫_{e₁}^{r}, que corresponde a recorrer "
  "la rama con dr/dλ = +√P₅. Como t − t(e₁) es impar respecto del punto de retorno, el tiempo "
  "coordenado que transcurre al **alejarse** de e₁ (hacia adentro o hacia afuera) es el valor "
  "absoluto de esa expresión, si dt/dλ > 0.")

# ======================================================================
S("11. Figura 6.2 — t(λ) en el régimen de rebote (E = 0.8)")
X("Ahora se integra la órbita radial en tiempo de Mino. Derivando (dr/dλ)² = P₅(r) se obtiene "
  "r'' = ½ P₅'(r), sin la ambigüedad de signo en los puntos de retorno. Se parte de e_b con r' = 0. "
  "Los instantes de cruce con los horizontes y con e_a salen de λ(r) = ∫_r^{e_b} dr'/√P₅:")
I(r'''lamDe[r1_] := NIntegrate[1/Sqrt[P5n[y]], {y, r1, eb}, WorkingPrecision -> 30, PrecisionGoal -> 15];
{lamA, lp, lm} = {lamDe[ea], lamDe[rpN], lamDe[rmN]};
N[{lamA, lp, lm}, 8]''')
X("λ = λ_+ en el cruce de r₊, λ = λ₋ en el de r₋ y λ = λ_a en el rebote interno e_a. La zona "
  "r < r₋ es muy angosta: e_a está sólo 5·10⁻⁵ por debajo de r₋.")
I(r'''solR = First@NDSolve[{rr''[l] == (D[P5n[y], y] /. y -> rr[l])/2, rr[0] == eb, rr'[0] == 0}, rr, {l, -lp - 1/100, 2 lamA + lp + 1/100},
   WorkingPrecision -> 30, AccuracyGoal -> 22, PrecisionGoal -> 22, MaxSteps -> Infinity];
rS[l_?NumericQ] := rr[l] /. solR;
chequeo["r(\[Lambda]) pasa por r+, r- y rebota en e_a (error < 10^-5)", Max@Abs[{rS[lp] - rpN, rS[lm] - rmN, rS[lamA] - ea, rS[2 lamA] - eb}] < 10^-5]''')
X("**t(λ) por tramos.** Como dt/dλ tiene un polo en cada horizonte, t se integra por separado en "
  "cada zona: III (r₊ < r < e_b), II (r₋ < r < r₊, B < 0) e I (e_a < r < r₋). En cada tramo se "
  "elige t = 0 en su centro. La constante de cada zona es arbitraria: cada región necesita su "
  "propia carta de coordenadas (t, r).")
I(r'''tramos = {{-lp, lp, 0}, {lp, lm, (lp + lm)/2}, {lm, 2 lamA - lm, lamA}, {2 lamA - lm, 2 lamA - lp, 2 lamA - (lp + lm)/2}, {2 lamA - lp, 2 lamA + lp, 2 lamA}};
dtdlN[y_] = dtdl[y] /. parBH;
del = 10^-5;
tSeg = Table[With[{a = tr[[1]], b = tr[[2]], c = tr[[3]]},
    First@NDSolve[{tt'[l] == dtdlN[rr[l] /. solR], tt[c] == 0}, tt, {l, a + del, b - del}, WorkingPrecision -> 25, MaxSteps -> Infinity]], {tr, tramos}];''')
X("Panel superior: t(λ), con la franja r₋ < r < r₊ sombreada. Dentro de ella dt/dλ < 0: **t "
  "retrocede** (B < 0, y t deja de ser una coordenada temporal). Panel inferior: dt/dλ en escala "
  "\"symlog\", s(y) = sgn(y) log₁₀(1 + |y|). La fórmula 6.15 (azul) se compara con la "
  "descomposición 6.39 (segmentada) y se ven los polos de cada cruce.")
I(r'''sl[y_] := Sign[y] Log10[1 + Abs[y]];
dt639[y_] := (-3 rg (En y + En S1 - q Qe) + Sum[ResN[[i]]/(y - {rm, rp, rpp}[[i]]), {i, 3}]) /. rg -> 1/(3 \[Gamma]) /. horN /. parBH;
franjas = {Opacity[0.15], Gray, Rectangle[{lp, -80}, {lm, 80}], Rectangle[{2 lamA - lm, -80}, {2 lamA - lp, 80}]};
p62a = Show[Table[Plot[tt[l] /. tSeg[[k]], {l, tramos[[k, 1]] + del, tramos[[k, 2]] - del}, PlotRange -> All, PlotStyle -> Directive[cCosmo, AbsoluteThickness[2]]], {k, 5}],
   PlotRange -> {{-lp, 2 lamA + lp}, {-60, 60}}, Frame -> True, Axes -> False, Prolog -> franjas, ImageSize -> 620,
   FrameLabel -> {None, "t(\[Lambda])"}, PlotLabel -> "R\[EAcute]gimen de rebote E = 0.8: t(\[Lambda]) por tramos (franja: r- < r < r+)"];
p62b = Plot[{sl[dtdlN[rS[l]]], sl[dt639[rS[l]]]}, {l, -lp, 2 lamA + lp}, Frame -> True, Axes -> {False, True}, PlotPoints -> 300,
   PlotStyle -> {Directive[cCosmo, AbsoluteThickness[3], Opacity[0.6]], Directive[Black, Dashed]},
   Exclusions -> {lp, lm, lamA, 2 lamA - lm, 2 lamA - lp}, Prolog -> franjas, ImageSize -> 620,
   FrameLabel -> {"\[Lambda] (tiempo de Mino)", "sgn \[CenterDot] log10(1 + |dt/d\[Lambda]|)"},
   PlotLegends -> Placed[{"6.15  (E r^2 - qQe r)/B(r)", "6.39  Q(r) + \[CapitalSigma] Res_i/(r - r_i)"}, {0.5, 0.15}]];
fig62 = Column[{p62a, p62b}]''')
I(r'''chequeo["6.15 = 6.39 a lo largo de la \[OAcute]rbita (error relativo < 10^-10)",
  Max@Table[Abs[(dtdlN[rS[l]] - dt639[rS[l]])/dtdlN[rS[l]]], {l, -lp + 0.01, 2 lamA + lp - 0.01, 0.0137}] < 10^-10]''')
N("El rebote interno ocurre en la zona I (r < r₋, donde B > 0 otra vez), que en λ dura sólo "
  "~0.006: en la figura es el angosto pico central de dt/dλ > 0. En el diagrama de Penrose del "
  "agujero negro, el regreso por r₊ ocurre hacia **otra** región exterior. Por eso t(λ) no se "
  "\"pega\" de un tramo al siguiente.")

# ======================================================================
S("12. Resumen")
I(r'''Grid[Prepend[{Style[#1, Gray], Style[#2, 15]} & @@@ {
    {"6.1", ver["d\[Phi]/d\[Lambda]" == uXi[\[Xi]]/(1 - \[Xi]^2)]},
    {"6.4", ver["d\[Phi]/d\[Lambda]" == ((J + q Qm)/2)/(1 - \[Xi]) + ((J - q Qm)/2)/(1 + \[Xi])]},
    {"6.14", ver[Sqrt[Subscript["\[Alpha]", "\[MinusPlus]"]^2 - "A"^2] == Abs[J \[PlusMinus] q Qm]/"\[ScriptCapitalJ]"]},
    {"6.12", "\[Phi] - \[Phi]0 = \[CapitalSigma] sgn(J \[PlusMinus] qQm) arctan[\[Sqrt]((\[Alpha]\[MinusPlus] \[PlusMinus] A)/(\[Alpha]\[MinusPlus] \[MinusPlus] A)) tan(\[Psi]/2)]"},
    {"6.17", ver["dt/d\[Lambda]" == "\[ScriptCapitalN]"[r]/"\[ScriptCapitalD]"[r]]},
    {"6.29", ver["\[ScriptCapitalQ]"[r] == -3 rg (En r + En "S1" - q Qe)]},
    {"6.39", ver["dt/d\[Lambda]" == "\[ScriptCapitalQ]"[r] + "\[CapitalSigma] Res_i/(r - r_i)"]},
    {"6.48", "t(r) - t(e1) = \[PlusMinus]2C{ F_D^(4)(1/2;..;3/2), F_D^(4)(3/2;..;5/2), F_D^(5)(1/2;1,..;3/2) }"}},
   {Style["Ec.", Bold], Style["Resultado obtenido", Bold]}],
 Alignment -> Left, Frame -> All, FrameStyle -> LightGray, Spacings -> {2, 1}]''')
X("**Conclusión:** el sector azimutal se resolvió en forma cerrada. Fracciones parciales más la "
  "integral de Gradshteyn-Ryzhik dan dos arctan con prefactores sgn(J ± qQ_m), y la forma cerrada "
  "coincide con la cuadratura con un error < 10⁻⁸. El sector temporal es racional en r: una división "
  "polinómica y tres residuos (uno por horizonte) llevan t(r) a funciones de Lauricella. 6.48 "
  "coincide con la cuadratura directa a 15 cifras en las dos ramas permitidas. No se encontraron "
  "errores en las fórmulas. Observaciones: (i) 6.26 es el producto 𝒟𝒬, no 𝒩; (ii) la continuación "
  "de rama de 6.12 puede reemplazarse por la forma suave x + arctan[(k − 1) sin x cos x/(cos²x + "
  "k sin²x)]; (iii) el ± de 6.48 es el signo de la integral orientada ∫_{e₁}^{r}.")

nb.escribir(AQUI / "Capitulo6_Completo.nb")
