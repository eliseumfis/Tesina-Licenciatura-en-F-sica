#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo9_QPOs.nb: respaldo comentado (estilo "Clase 1A comentada") del
Capitulo 9 (QPOs de microcuasares con el modelo de precesion relativista, y campo magnetico
del monopolo en el horizonte y en la ISCO). Verificado antes en
TesinaParte2/cap09_qpos/python/cap9_qpos.py; las celdas se probaron en el evaluador Wolfram
de la nube (dic-2026).
Uso (desde la raiz del repo):  python TesinaParte2/cap09_qpos/wolfram/gen_cap9_qpos.py
"""
import pathlib
import sys

AQUI = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parents[2] / "wolfram"))     # nbgen.py compartido en wolfram/ de la raiz
from nbgen import Cuaderno  # noqa: E402

nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Capítulo 9 — QPOs de microcuásares y campo del monopolo")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico "
   "rodeado por quintaesencia» · Respaldo del Capítulo 9 (modelo de precesión relativista, "
   "ventana ISCO–OSCO, ajuste de los QPOs 3:2 y campo magnético en el horizonte)")
X("Idea del capítulo: las frecuencias epicíclicas Ω_φ y Ω_r de la sección 8.1 (ec. 8.4) son las que "
  "el **modelo de precesión relativista** (RP) asocia a los QPOs gemelos de alta frecuencia: "
  "ν_U = ν_φ y ν_L = ν_φ − ν_r. Este cuaderno respalda cada fórmula del capítulo:")
X("• órbitas circulares en forma cerrada (una cuadrática en w = √(1 + J²/r²));")
X("• la ventana ISCO–OSCO del Capítulo 8 y los **dos** radios donde ν_U/ν_L = 3/2;")
X("• Ω_θ = Ω_φ (sin precesión nodal) y el caso diónico, Ω_ψ = (𝒥/K) Ω_φ;")
X("• la conversión a hertz, el «problema de la masa» y el χ² de Schwarzschild;")
X("• el **campo magnético del monopolo** en el horizonte y en la ISCO, en gauss, y la eficiencia "
  "η = 1 − E_ISCO.")
X("Convenciones de la tesina: m = 1 (q es la carga específica), A_t = −Q_e/r y Q_m = 0 salvo en la "
  "sección 3 (Q ≡ Q_e). Cada identidad se comprueba con `chequeo[...]`, que responde ✔ si la "
  "diferencia simplifica a cero. Los ajustes MCMC completos están en "
  "Parte observacional (QPOs)/wolfram/QPOs_Observacional.nb.")

# ======================================================================
S("0. Preparación")
I(r'''ClearAll["Global`*"]''')
I(r'''chequeo[etiqueta_, expr_, sup_: True] := Module[{s = FullSimplify[expr, sup]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]''')
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 560};
SetOptions[#, Sequence @@ estilo, GridLines -> None] & /@ {Plot, ListPlot, ListLinePlot, LogLogPlot, LogPlot};
cNeg = RGBColor[0.12, 0.35, 0.65]; cPos = RGBColor[0.75, 0.22, 0.17]; cVer = RGBColor[0.18, 0.55, 0.34];
Bfun[y_] := 1 - 2 M/y + Q^2/y^2 - \[Gamma] y;''')
N("La energía se llama `En` porque `E` es el número de Euler. Los nombres no llevan guion bajo "
  "(en Mathematica `a_b` es un patrón).")

# ======================================================================
S("1. Órbitas circulares en forma cerrada")
X("La ecuación radial del Capítulo 8 (ec. 8.2, con m = 1) es ṙ² = R(r):")
I(r'''Rfun = (En - q Q/r)^2 - Bfun[r] (1 + J^2/r^2);''')
F("R(r) = (E − qQ/r)² − B(r)(1 + J²/r²)")
X("Una órbita circular cumple R = R' = 0. Con w ≡ √(1 + J²/r²), la condición R = 0 en la rama "
  "futura (E − qQ/r > 0) es E − qQ/r = √B w. Se sustituye E y J en función de w:")
I(r'''subsW = {En -> Sqrt[Bfun[r]] w + q Q/r, J -> r Sqrt[w^2 - 1]};
chequeo["R = 0 con E − qQ/r = √B w", Rfun /. subsW]''')
X("La derivada R' se calcula **antes** de sustituir (E y J son constantes) y resulta ser una "
  "cuadrática en w:")
I(r'''aC = D[Bfun[r], r] - 2 Bfun[r]/r; bC = -2 q Q Sqrt[Bfun[r]]/r^2; cC = 2 Bfun[r]/r;
chequeo["R' = −(a w² + β w + c)", (D[Rfun, r] /. subsW) + (aC w^2 + bC w + cC)]''')
F("R' = −(a w² + β w + c),   a = B' − 2B/r,   β = −2qQ√B/r²,   c = 2B/r")
I(r'''chequeo["a = −(2r² − 6Mr + 4Q² − γr³)/r³", aC + (2 r^2 - 6 M r + 4 Q^2 - \[Gamma] r^3)/r^3]''')
X("a se anula en la esfera de fotones (2r² − 6Mr + 4Q² = γr³) y es negativo fuera de ella, "
  "mientras que c > 0 fuera del horizonte. El producto de las raíces, c/a, es negativo: hay una "
  "única raíz positiva,")
I(r'''w0 = (-bC - Sqrt[bC^2 - 4 aC cC])/(2 aC);''')
F("w₀ = [−β − √(β² − 4ac)]/(2a),   E₀ = √B w₀ + qQ/r,   J₀² = r²(w₀² − 1)")
SS("Segunda derivada y límite de Schwarzschild")
I(r'''R2 = 2 (2 M - 2 En q Q + \[Gamma] J^2)/r^3 + 6 (q^2 Q^2 - J^2 - Q^2)/r^4 + 24 M J^2/r^5 - 20 Q^2 J^2/r^6;
chequeo["R'' = ec. 8.5 (m = 1)", D[Rfun, {r, 2}] - R2]''')
I(r'''schw = {q -> 0, Q -> 0, \[Gamma] -> 0};
{chequeo["J₀² = Mr²/(r − 3M)", (r^2 (w0^2 - 1) /. schw) - M r^2/(r - 3 M), r > 3 M && M > 0],
 chequeo["E₀² = (r − 2M)²/[r(r − 3M)]", ((Sqrt[Bfun[r]] w0)^2 /. schw) - (r - 2 M)^2/(r (r - 3 M)), r > 3 M && M > 0]}''')
SS("Frecuencias (ec. 8.4) como funciones numéricas")
X("En unidades M = 1: x = r/M, Qh = Q/M, k = qQ/M, G = γM. `frec` devuelve {E₀, J₀, Ω_φ, R''} "
  "sin exigir estabilidad; `omr` da Ω_r = (B/X)√(−R''/2), `coc` el cociente Ω_r/Ω_φ y `r2c` = R''. El patrón `x_?NumericQ` impide que FindRoot las evalúe con x simbólico.")
I(r'''frec[x_?NumericQ, Qh_, k_, G_] := Module[{Bx, a, be, c, ww, Xv, Ev, Jv},
   Bx = 1 - 2/x + Qh^2/x^2 - G x; a = 2/x^2 - 2 Qh^2/x^3 - G - 2 Bx/x;
   be = -2 k Sqrt[Bx]/x^2; c = 2 Bx/x;
   ww = (-be - Sqrt[be^2 - 4 a c])/(2 a); Xv = Sqrt[Bx] ww; Ev = Xv + k/x; Jv = x Sqrt[ww^2 - 1];
   {Ev, Jv, Jv Bx/(x^2 Xv),
    2 (2 - 2 Ev k + G Jv^2)/x^3 + 6 (k^2 - Jv^2 - Qh^2)/x^4 + 24 Jv^2/x^5 - 20 Qh^2 Jv^2/x^6}];
omr[x_?NumericQ, Qh_, k_, G_] := Module[{f = frec[x, Qh, k, G], Bx = 1 - 2/x + Qh^2/x^2 - G x},
   Sqrt[-f[[4]]/2] Bx/(f[[1]] - k/x)];
coc[x_?NumericQ, Qh_, k_, G_] := omr[x, Qh, k, G]/frec[x, Qh, k, G][[3]];
r2c[x_?NumericQ, Qh_, k_, G_] := frec[x, Qh, k, G][[4]];
{coc[8., 0, 0, 0], Sqrt[1 - 6/8.]}''')
X("La segunda columna es el límite de Schwarzschild, Ω_r = Ω_φ √(1 − 6M/r).")

# ======================================================================
S("2. La ventana ISCO–OSCO del Capítulo 8 y los dos radios 3:2")
X("Con M = 1, Q = 0.3, γ = 0.001 y q = 0, las órbitas circulares estables existen sólo entre la "
  "ISCO y la OSCO (fig. 8.2). Los bordes son los ceros de R'' sobre la secuencia circular:")
I(r'''rISCO = x /. FindRoot[r2c[x, 0.3, 0, 0.001] == 0, {x, 6}];
rOSCO = x /. FindRoot[r2c[x, 0.3, 0, 0.001] == 0, {x, 24}];
{rISCO, frec[rISCO, 0.3, 0, 0.001][[2]], rOSCO, frec[rOSCO, 0.3, 0, 0.001][[2]]}''')
X("Se recuperan r₀ = 5.973 (J = 3.400) y r₀ = 24.67 (J = 4.439). En ambos bordes Ω_r = 0, así que "
  "ν_L = ν_U: el cociente Ω_r/Ω_φ sube desde cero, pasa por un máximo y vuelve a cero. Por eso la "
  "condición 3:2, Ω_r/Ω_φ = 1/3, se cumple **dos veces**:")
I(r'''r32in = x /. FindRoot[coc[x, 0.3, 0, 0.001] == 1/3, {x, 6.8}];
r32out = x /. FindRoot[coc[x, 0.3, 0, 0.001] == 1/3, {x, 23}];
cmax = FindMaximum[coc[x, 0.3, 0, 0.001], {x, 14}];
{r32in, r32out, cmax}''')
I(r'''Show[Plot[{coc[x, 0, 0, 0], coc[x, 0.3, 0, 0.001], coc[x, 0.3, -0.06, 0.001], coc[x, 0.3, 0.06, 0.001]},
   {x, 5.5, 40}, PlotRange -> {0, 1}, PlotStyle -> {Directive[Gray, Dotted], Black, cNeg, cPos},
   AxesLabel -> {"r\:2080/M", "\[CapitalOmega]r/\[CapitalOmega]\[Phi]"},
   PlotLegends -> {"Schwarzschild", "q = 0", "q = \[Minus]0.2", "q = +0.2"}],
  Plot[1/3, {x, 5.5, 40}, PlotStyle -> Gray], ListPlot[{{r32in, 1/3}, {r32out, 1/3}}, PlotStyle -> {Black, PointSize[0.015]}],
 PlotRange -> {{5.5, 40}, {0, 1}}, AxesOrigin -> {5.5, 0}]''')
SS("Campo débil: fórmulas aproximadas para la OSCO y el radio 3:2 exterior")
X("Para q = 0 se cumple exactamente Ω_φ² = B'(r)/(2r):")
I(r'''w2 = -cC/aC /. q -> 0;
chequeo["Ω_φ² = B'/(2r)  (q = 0)", (w2 - 1)/w2 Bfun[r]/r^2 - D[Bfun[r], r]/(2 r)]''')
X("Lejos del agujero negro (M/r ≪ 1, γr ≪ 1) Ω² ≃ M/r³ − γ/(2r), y la frecuencia epicíclica "
  "newtoniana es κ² = r⁻³ d(r⁴Ω²)/dr:")
I(r'''Om2 = M/r^3 - \[Gamma]/(2 r);
kap2 = Simplify[D[r^4 Om2, r]/r^3]
{Solve[kap2 == 0 && r > 0, r, Assumptions -> M > 0 && \[Gamma] > 0],
 Solve[9 kap2 == Om2 && r > 0, r, Assumptions -> M > 0 && \[Gamma] > 0]}''')
F("r_OSCO ≃ √(2M/(3γ)),     r₃:₂,ext ≃ √(8M/(13γ))")
N("Es el análogo, con quintaesencia, de la OSCO de Schwarzschild–de Sitter, r ≃ (3M/(4Λ))^(1/3) "
  "(Ghosh et al. 2021, ec. 40), que sale del mismo cálculo con Ω² = M/r³ − Λ/3.")
I(r'''Table[With[{G = N[G0]}, Module[{xo, xr},
   xo = x /. FindRoot[r2c[x, 0.3, 0, G] == 0, {x, Sqrt[2/(3 G)]}];
   xr = x /. FindRoot[coc[x, 0.3, 0, G] == 1/3, {x, 0.97 Sqrt[8/(13 G)]}];
   {G, xo, xo/Sqrt[2/(3 G)], xr, xr/Sqrt[8/(13 G)]}]], {G0, {10^-3, 10^-4, 10^-5, 10^-6}}] //
 Grid[Prepend[#, {"\[Gamma]M", "r_OSCO", "cociente", "r_3:2,ext", "cociente"}], Frame -> All] &''')
X("Los cocientes tienden a 1 cuando γ → 0: las fórmulas son el término dominante.")
X("Umbral de γ (con Q = q = 0): el máximo de Ω_r/Ω_φ en la ventana estable baja hasta 1/3 y la órbita 3:2 "
  "deja de existir. El máximo es muy plano, por eso se silencia el aviso de tolerancia de FindMaximum.")
I(r'''cmaxG[G_?NumericQ] := Quiet[First@FindMaximum[coc[x, 0, 0, G], {x, 9, 6.5, 13}], FindMaximum::lstol];
Gth = G /. FindRoot[cmaxG[G] == 1/3, {G, 0.0035, 0.003, 0.004}];
{Gth, cmaxG[Gth], cmaxG[0.0034] > 1/3, cmaxG[0.0038] < 1/3}''')
X("Da γM = 3.606×10⁻³: por encima no hay radio con razón 3:2 (es donde termina la curva del panel «quintaesencia» de la figura fig:q9_masa, cap9_problema_masa).")

# ======================================================================
S("3. Frecuencia vertical y caso diónico")
X("En el Hamiltoniano la única dependencia en θ (con Q_m = 0) es J²/(2r² sin²θ). La frecuencia de "
  "las oscilaciones en θ alrededor de π/2 es √(g^θθ V''):")
I(r'''Vth = J^2/(2 r^2 Sin[th]^2);
Simplify[Sqrt[(1/r^2) D[Vth, {th, 2}] /. th -> Pi/2], J > 0 && r > 0]''')
X("Es J/r² = dφ/dτ: Ω_θ = Ω_φ y la precesión nodal ν_φ − ν_θ es idénticamente nula.")
SS("Q_m ≠ 0: la órbita en el cono")
X("Con el eje z paralelo al vector de Poincaré (p_φ = 𝒥 = √(K² + q²Q_m²)) el potencial polar es "
  "(𝒥 + qQ_m cos θ)²/(2 sin²θ). Su mínimo está en cos θ_c = −qQ_m/𝒥, y ahí dφ/dλ = 𝒥:")
I(r'''Jp = Sqrt[K^2 + q^2 Qm^2]; thc = ArcCos[-q Qm/Jp];
{chequeo["V'(θ_c) = 0", D[(Jp + q Qm Cos[th])^2/(2 Sin[th]^2), th] /. th -> thc, K > 0 && q Qm \[Element] Reals],
 chequeo["dφ/dλ = 𝒥 en el cono", ((Jp + q Qm Cos[th])/Sin[th]^2 /. th -> thc) - Jp, K > 0 && q Qm \[Element] Reals]}''')
F("Ω_ψ = 𝒥 B(r₀)/[r₀²(E₀ − qQ_e/r₀)] = (𝒥/K) Ω_φ(K)")
X("La ecuación radial depende de K y de Q² = Q_e² + Q_m². La integración de las ecuaciones de "
  "Hamilton completas (cap9_qpos.py, parte C) confirma Ω_ψ y Ω_r a 10⁻⁵. Para q = 0 sólo entra Q²: "
  "un ajuste con partículas neutras mide √(Q_e² + Q_m²), no cómo se reparte la carga.")

# ======================================================================
S("4. Hertz, el problema de la masa y el χ² de Schwarzschild")
I(r'''TSUN = 4.925490947*^-6; nu0 = 1/(2 Pi TSUN)''')
F("ν = (c³/(2πGM_⊙)) (Ω M)/(M/M_⊙) = 32 312.5 Hz · (Ω M)/(M/M_⊙)")
X("En Schwarzschild, ν_φ/(ν_φ − ν_r) = 3/2 equivale a 1 − 6M/r = 1/9:")
I(r'''x32 = x /. First@Solve[1 - 6/x == 1/9, x]
nuUM = nu0 x32^(-3/2)''')
I(r'''datos = {{"GRO J1655-40", 441, 2, 298, 4, 5.4, 0.3}, {"XTE J1550-564", 276, 3, 184, 5, 9.1, 0.6},
   {"GRS 1915+105", 168, 3, 113, 5, 12.4, 1.9}};
Grid[Prepend[{#[[1]], nuUM/#[[2]], #[[6]]} & /@ datos, {"fuente", "M_RP (Schw)", "M_din"}], Frame -> All]''')
X("χ² mínimo del modelo S (parámetros M y r) para GRO J1655-40, con la masa dinámica como prior "
  "gaussiano:")
I(r'''chi2S[m_, x_, d_] := ((nu0 x^-1.5/m - d[[2]])/d[[3]])^2 +
   ((nu0 x^-1.5 (1 - Sqrt[1 - 6/x])/m - d[[4]])/d[[5]])^2 + ((m - d[[6]])/d[[7]])^2;
NMinimize[{chi2S[m, x, datos[[1]]], 3 < m < 8 && 6.05 < x < 12}, {m, x}]''')
X("χ² ≃ 15.0 con un grado de libertad (p ≃ 10⁻⁴, 3.9σ), como en la Tabla 9.2.")

# ======================================================================
S("5. Campo magnético del monopolo en el horizonte y en la ISCO")
X("Con A_φ = −Q_m cos θ, el campo radial que mide un observador estático es B = Q_m/r² (ec. C.2), "
  "en unidades gaussianas geometrizadas. En el horizonte de Reissner–Nordström (γ = 0):")
I(r'''rH = M + Sqrt[M^2 - Qm^2];
chequeo["B(r₊) = (Q_m/M)/[M(1 + √(1 − Q_m²/M²))²]", Qm/rH^2 - (Qm/M)/(M (1 + Sqrt[1 - (Qm/M)^2])^2), M > Qm > 0]''')
SS("La ISCO de Reissner–Nordström")
X("Sustituyendo J² = r²(w² − 1), con w² = −c/a (q = γ = 0), en R'':")
I(r'''Factor[Together[R2 /. {q -> 0, \[Gamma] -> 0} /. J -> r Sqrt[w2 - 1] /. \[Gamma] -> 0]]''')
F("R''|circ = −2(Mr³ − 6M²r² + 9MQ²r − 4Q⁴)/[r⁴(r² − 3Mr + 2Q²)]")
X("La ISCO es la raíz mayor de la cúbica. Para el agujero negro extremo, Q = M, se obtiene r = 4M "
  "(Ghosh et al. 2021, ec. 37):")
I(r'''Solve[(r^3 - 6 M r^2 + 9 Q^2 r - 4 Q^4/M == 0) /. Q -> M, r]''')
I(r'''iscoRN[Qh_] := Max[x /. NSolve[x^3 - 6 x^2 + 9 Qh^2 x - 4 Qh^4 == 0, x, Reals]];
horRN[Qh_] := 1 + Sqrt[1 - Qh^2];''')
SS("Unidades físicas")
X("Para pasar a gauss: B[G] = (c²/√G) Q_m/r² con Q_m y r en cm. Escribiendo Q_m = (Q_m/M)·GM/c² y "
  "r = xGM/c²:")
F("B = B₀ (M_⊙/M) (Q_m/M)/x²,     B₀ = c⁴/(G^{3/2} M_⊙) = 2.356 × 10¹⁹ G")
I(r'''cc = 2.99792458*^10; GG = 6.67430*^-8; GMsun = 1.32712440018*^26;
B0 = cc^4/(Sqrt[GG] GMsun)''')
N("Ghosh et al. (2021, ec. 49) dan 2.34 × 10¹⁵ T = 2.34 × 10¹⁹ G; la diferencia de 0.7 % es de "
  "redondeo de constantes.")
X("Tabla para GRO J1655-40 con la masa del ajuste RN (M = 5.32 M_⊙, Q/M = 0.804):")
I(r'''Mg = 5.3212; Qg = 0.80378;
tabB = Table[{qh, horRN[qh], iscoRN[qh], B0/Mg qh/horRN[qh]^2, B0/Mg qh/iscoRN[qh]^2},
   {qh, {10^-4, 0.1, 0.5, Qg, 0.9, 1.}}];
Grid[Prepend[N[tabB, 4], {"Qm/M", "r+/M", "rISCO/M", "B(r+) [G]", "B(rISCO) [G]"}], Frame -> All]''')
X("Banda de los magnetares: 10¹⁴–10¹⁵ G. Equivalente de la Fig. 2 de Ghosh et al. (2021), en gauss:")
I(r'''LogLogPlot[Evaluate@Flatten@Table[{B0/m qh/horRN[qh]^2, B0/m qh/iscoRN[qh]^2}, {qh, {1, Qg, 0.1, 10^-4}}],
  {m, 10^-2, 3 10^10}, PlotRange -> {10^5, 10^22},
  PlotStyle -> Flatten[Table[{c, Directive[c, Dashed]}, {c, {Black, cPos, cNeg, cVer}}]],
  AxesLabel -> {"M/M\[CircleDot]", "B [G]"},
  Epilog -> {Opacity[0.25], Gray, Rectangle[Log[{10^-2, 10^14}], Log[{3 10^10, 10^15}]]}]''')
SS("Número de Dirac y la condición para un disco de protones")
X("La carga magnética en unidades gaussianas es Q_m = (Q_m/M)√G M. En unidades de la carga de Dirac "
  "g_D = ħc/(2e) (ec. C.9 con n = 1):")
I(r'''hbar = 1.054571817*^-27; ee = 4.803204712570263*^-10; mp = 1.67262192369*^-24; Msun = GMsun/GG;
gD = hbar cc/(2 ee); nDirac = Qg Mg Sqrt[GG] Msun/gD''')
X("Para un protón la carga específica geométrica es q̃_p = e/(m_p√G). El cono del Capítulo 4 tiene "
  "cos θ_c = −qQ_m/𝒥: si |qQ_m| ≫ K el cono se cierra sobre el eje y no hay órbita de disco. Con "
  "K ≃ K_ISCO = 2√3 M:")
I(r'''qp = ee/(mp Sqrt[GG])
QmDisco = 2 Sqrt[3.]/qp''')
X("Es decir, Q_m/M ≲ 3 × 10⁻¹⁸ para que un protón pueda orbitar en el plano ecuatorial.")

# ======================================================================
S("6. Eficiencia radiativa η = 1 − E_ISCO")
X("Para q = γ = 0: E₀² = B w² = B(−c/a). En la ISCO extrema (r = 4M, Q = M):")
I(r'''Eisco[qh_] := Module[{x = iscoRN[qh], Bx}, Bx = 1 - 2/x + qh^2/x^2;
   Sqrt[Bx (2 Bx/x)/(-(2/x^2 - 2 qh^2/x^3 - 2 Bx/x))]];
{Sqrt[(Bfun[r] (-cC/aC)) /. {r -> 4, M -> 1, Q -> 1, \[Gamma] -> 0}], Sqrt[27/32]}''')
I(r'''Grid[Prepend[Table[{qh, iscoRN[qh], Eisco[qh], 100 (1 - Eisco[qh])}, {qh, {0, 0.3, 0.6, Qg, 0.9, 0.99999}}],
   {"Q/M", "rISCO/M", "E_ISCO", "\[Eta] [%]"}], Frame -> All]''')
X("η crece de 5.72 % (Schwarzschild) a 8.14 % (extremo); con el valor del ajuste, Q/M = 0.80, "
  "η = 6.89 %. Con γ ≠ 0 la energía no está normalizada en el infinito y η deja de tener ese "
  "significado.")

nb.escribir(AQUI / "Capitulo9_QPOs.nb")
