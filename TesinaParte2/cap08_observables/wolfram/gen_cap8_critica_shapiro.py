#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo8_Critica_Shapiro.nb: respaldo comentado (estilo "Clase 1A
comentada") de las dos secciones nuevas del Capitulo 8: orbita circular critica /
radio de captura y retardo de Shapiro de la particula ultrarrelativista cargada.
Verificado antes en TesinaParte2/cap08_observables/python/cap8_critica_shapiro.py; las celdas se probaron en el
evaluador Wolfram de la nube (dic-2026)."""
import pathlib
import sys

AQUI = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parents[2] / "wolfram"))     # nbgen.py compartido en wolfram/ de la raíz
from nbgen import Cuaderno

nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Capítulo 8 — Órbita circular crítica y retardo de Shapiro")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico "
   "rodeado por quintaesencia» · Respaldo de las secciones nuevas del Capítulo 8 (órbita crítica y "
   "radio de captura; retardo de Shapiro), Tablas y Figuras cap8_orbita_critica y cap8_shapiro")
X("Idea: la partícula **ultrarrelativista** cargada de la sección de deflexión (E ≫ m, con "
  "σ = qQ/E fijo y b = J/E) se usa para dos observables más:")
X("• el **umbral de captura** b_C y el radio r_c de la órbita circular inestable, que generaliza la "
  "esfera de fotones;")
X("• el **retardo de Shapiro**, exacto con funciones de Lauricella (la ecuación temporal del "
  "Capítulo 6 con m = 0) y en el límite de campo débil.")
X("Restricción del capítulo: Q_m = 0, Q ≡ Q_e. Parámetros: M = 1, Q = 0.3, γ = 0.001, E = 1. "
  "Cada identidad se comprueba con `chequeo[...]`, que responde ✔ si la diferencia simplifica a "
  "cero. Las mismas comprobaciones están en python/cap8_critica_shapiro.py.")

# ======================================================================
S("0. Preparación")
I(r'''ClearAll["Global`*"]''')
I(r'''chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]''')
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 620};
SetOptions[#, Sequence @@ estilo, GridLines -> None] & /@ {Plot, ListPlot, ListLinePlot};
cNeg = RGBColor[0.12, 0.31, 0.75]; cPos = RGBColor[0.78, 0.13, 0.17];
par = {M -> 1, Q -> 3/10, \[Gamma] -> 1/1000};
Bfun[y_] := 1 - 2 M/y + Q^2/y^2 - \[Gamma] y;''')
N("La energía se llama `En` porque `E` es el número de Euler. Como E = 1 en todo el cuaderno, "
  "σ = qQ/E = qQ: para q = ±0.2 y Q = 0.3, σ = ±0.06.")

# ======================================================================
S("1. Factorización de la ecuación de órbita")
X("La ecuación de órbita ultrarrelativista del capítulo (ec. de (du/dφ)² con u = 1/r) es:")
I(r'''up4 = -Q^2 u^4 + 2 M u^3 + (q^2 Q^2/J^2 - 1) u^2 + (\[Gamma] - 2 En q Q/J^2) u + 1/b^2;''')
X("Al multiplicarla por b² y usar J = bE y q = σE/Q, los términos de carga se combinan con el 1 en "
  "un **cuadrado perfecto**, y lo que queda es u²B(u):")
I(r'''chequeo["b²(du/dφ)² = (1 − σu)² − b²u²B(u)",
 (b^2 up4 /. J -> b En /. q -> \[Sigma] En/Q) - ((1 - \[Sigma] u)^2 - b^2 u^2 Bfun[1/u])]''')
F("b²(du/dφ)² = (1 − σu)² − b²u²B(u)")
X("En la región exterior (B > 0) y con 1 − σu > 0 (E − qQ/r > 0, movimiento al futuro), el lado "
  "derecho es ≥ 0 sólo si b ≤ 𝔟(r), con")
F("𝔟(r) = (r − σ)/√B(r)")
X("𝔟 hace de **potencial efectivo para el parámetro de impacto**: el punto de retorno está donde "
  "𝔟(r_D) = b. Si b es menor que el mínimo de 𝔟 fuera de r₊, no hay retorno y la partícula cae. "
  "Ese mínimo es el umbral b_C, y el radio donde se alcanza es la órbita circular inestable r_c.")

# ======================================================================
S("2. La ecuación crítica")
X("Se minimiza 𝔟² = (1 − σu)²/w(u), con w(u) = u²B(u). La derivada tiene un factor (1 − σu) > 0 "
  "por fuera; el extremo pide que se anule el corchete:")
I(r'''w = u^2 Bfun[1/u];
crit = Expand[2 \[Sigma] w + (1 - \[Sigma] u) D[w, u]]''')
I(r'''chequeo["d𝔟²/du = −(1 − σu)[2σw + (1 − σu)w']/w²",
 D[(1 - \[Sigma] u)^2/w, u] + (1 - \[Sigma] u) crit/w^2]''')
X("Al expandir, los términos ±2σu² se cancelan y queda una **cuártica en u que no contiene b**:")
I(r'''chequeo["ecuación crítica en u",
 crit - (-2 \[Sigma] Q^2 u^4 + (4 Q^2 + 2 \[Sigma] M) u^3 - 6 M u^2 + (2 - \[Sigma] \[Gamma]) u - \[Gamma])]''')
F("−2σQ²u_c⁴ + (4Q² + 2σM)u_c³ − 6Mu_c² + (2 − σγ)u_c − γ = 0")
I(r'''critR = -\[Gamma] r^4 + (2 - \[Sigma] \[Gamma]) r^3 - 6 M r^2 + (4 Q^2 + 2 \[Sigma] M) r - 2 \[Sigma] Q^2;
chequeo["la misma ecuación en r (× r⁴)", Expand[r^4 (crit /. u -> 1/r) - critR]]''')
F("−γr_c⁴ + (2 − σγ)r_c³ − 6Mr_c² + (4Q² + 2σM)r_c − 2σQ² = 0")
SS("Límites")
X("Con σ = 0 queda la ecuación de la esfera de fotones de RN con quintaesencia. Con además γ = 0, "
  "la raíz física es la esfera de fotones de Reissner-Nordström, y con Q = 0 la de Schwarzschild:")
I(r'''crit /. \[Sigma] -> 0''')
I(r'''Simplify[1/u /. Solve[Cancel[(crit /. {\[Sigma] -> 0, \[Gamma] -> 0})/u] == 0, u]]''')
I(r'''chequeo["RN: 4Q²/(3M − √(9M² − 8Q²)) = (3M + √(9M² − 8Q²))/2",
 4 Q^2/(3 M - Sqrt[9 M^2 - 8 Q^2]) - (3 M + Sqrt[9 M^2 - 8 Q^2])/2]
1/u /. Solve[Cancel[(crit /. {\[Sigma] -> 0, \[Gamma] -> 0, Q -> 0})/u] == 0, u]''')
N("La segunda solución de RN, (3M − √(9M² − 8Q²))/2, queda dentro de r₊: es una órbita del "
  "interior, sin interés para la captura.")

# ======================================================================
S("3. Valores numéricos: la tabla de la órbita crítica")
X("Horizontes y la función `orbc[σ]`, que devuelve {r_c, b_C}: de las raíces reales de la cuártica "
  "se toma la menor con r > r₊ y r > σ.")
I(r'''Bn[y_] := Bfun[y] /. par;
hor = Sort[N[r /. NSolve[(r^2 Bfun[r] /. par) == 0, r, Reals, WorkingPrecision -> 40], 40]];
rp = hor[[2]];
N[hor, 8]''')
I(r'''orbc[s_] := Module[{sol, rc},
  sol = r /. NSolve[(critR /. \[Sigma] -> s /. par) == 0, r, Reals, WorkingPrecision -> 30];
  rc = Min[Select[sol, # > rp && # > s &]];
  {rc, (rc - s)/Sqrt[Bn[rc]]}];''')
I(r'''tabC = Table[With[{oc = orbc[qq 3/10]}, {qq, qq 3/10, N[oc[[1]], 7], N[oc[[2]], 7],
     N[orbc[0][[2]] - qq (3/10)/Sqrt[Bn[orbc[0][[1]]]], 5]}], {qq, {-2/10, -1/10, 0, 1/10, 2/10}}];
Grid[Prepend[N[tabC, 7], {"q", "\[Sigma]", "r_c", "b_C", "b_C(0) \[Minus] \[Sigma]/\[Sqrt]B(r_c)"}], Frame -> All]''')
X("Los b_C coinciden con los umbrales de la Fig. 8.4 (5.244, 5.140, 5.035), que allí se obtuvieron "
  "como la raíz doble de 𝒫₄(r).")
SS("Teorema de la envolvente")
X("Como 𝔟'(r_c) = 0, el corrimiento de r_c no contribuye a db_C/dσ, y sólo queda la derivada "
  "parcial de (r − σ)/√B a r fijo, que es −1/√B(r_c). Comparación con la derivada numérica:")
I(r'''h = 10^-8;
{N[(orbc[h][[2]] - orbc[-h][[2]])/(2 h), 8], N[-1/Sqrt[Bn[orbc[0][[1]]]], 8]}''')
F("db_C/dσ = −1/√B(r_c)    ⇒    b_C(σ) ≃ b_C(0) − σ/√B(r_c)")
SS("Figura cap8_orbita_critica")
I(r'''bfrak[s_][y_] := (y - s)/Sqrt[Bn[y]];
cols = {cNeg, Black, cPos}; sgs = {-6/100, 0, 6/100};
g1 = Show[Plot[Evaluate[Table[bfrak[s][y], {s, sgs}]], {y, 2.2, 8}, PlotStyle -> cols, PlotRange -> {4.8, 8}, AspectRatio -> 0.8,
    AxesLabel -> {"r/M", "\[GothicB](r)"}, PlotLegends -> Placed[{"q = \[Minus]0.2", "q = 0", "q = +0.2"}, {0.75, 0.8}]],
  ListPlot[Table[{orbc[s]}, {s, sgs}], PlotStyle -> Table[Directive[c, PointSize[0.015]], {c, cols}]]];
g2 = Show[Plot[{orbc[s][[2]], orbc[0][[2]] - s/Sqrt[Bn[orbc[0][[1]]]]}, {s, -0.12, 0.12},
    PlotStyle -> {Black, Directive[Gray, Dashed]}, AxesLabel -> {"\[Sigma] = qQ/E", "b_C/M"}, PlotPoints -> 15, AspectRatio -> 0.8],
  ListPlot[Table[{{s, orbc[s][[2]]}}, {s, sgs}], PlotStyle -> Table[Directive[c, PointSize[0.015]], {c, cols}]]];
GraphicsRow[{g1, g2}, ImageSize -> 900]''')

# ======================================================================
S("4. Retardo de Shapiro: ecuación para t(r)")
X("Con ṫ = (E − qQ/r)/B y r⁴ṙ² = E²𝒫₄(r), la ecuación temporal es dt/dr = ṫ/ṙ. Al escribir "
  "Δ = r²B y P̃₄ = (Er² − qQr)² − ΔJ² = E²𝒫₄, la energía sólo queda dentro de σ y b:")
I(r'''Dl[y_] := y^2 Bfun[y];
P4t[y_] := (En y^2 - q Q y)^2 - Dl[y] J^2;
dtdr1 = y^2 (En - q Q/y)/(Bfun[y] Sqrt[P4t[y]]);
dtdr2 = y^3 (En y - q Q)/(Dl[y] Sqrt[P4t[y]]);
chequeo["dt/dr = r³(Er − qQ)/(Δ√P̃₄)", dtdr1 - dtdr2]''')
I(r'''chequeo["P̃₄(r) = E²b²r⁴ (du/dφ)²: es la misma ecuación de órbita",
 Expand[P4t[y] - En^2 b^2 y^4 (up4 /. u -> 1/y) /. J -> b En]]''')
F("dt/dr = r³(r − σ) / (Δ(r)√𝒫₄(r)),     Δ(r) = r²B(r) = −γr³ + r² − 2Mr + Q²")
X("P̃₄ es el P₅ del Capítulo 6 con m = 0 y Q_m = 0: el grado baja a cuatro y el coeficiente "
  "principal pasa de m²γ a E².")

# ======================================================================
S("5. Solución exacta con funciones de Lauricella")
X("F_D por su representación integral de Euler (ec. B.3 del apéndice), que es su continuación "
  "analítica para |x| > 1:")
I(r'''fD[a_, b_List, c_, x_List] := Gamma[c]/(Gamma[a] Gamma[c - a]) NIntegrate[s^(a - 1) (1 - s)^(c - a - 1) Times @@ ((1 - x s)^-b), {s, 0, 1},
   WorkingPrecision -> 30, PrecisionGoal -> 18, MaxRecursion -> 30];''')
X("La adaptación de 6.48 al caso m = 0: e₁ = r_D (el punto de máximo acercamiento), tres raíces "
  "restantes en vez de cuatro (F_D⁽⁴⁾ → F_D⁽³⁾ y F_D⁽⁵⁾ → F_D⁽⁴⁾), C(R) con E² en lugar de m²γ y "
  "con (r_D − r_j), y los residuos Resᵢ = rᵢ³(Erᵢ − qQ)/Δ'(rᵢ) = rᵢ²(E − qQ/rᵢ)/B'(rᵢ). El "
  "parámetro J se fija con la condición de retorno J = E(r₀ − σ)/√B(r₀):")
I(r'''DlN[y_] := Dl[y] /. par;
shapLaur[sg_, r0_, R_] := Module[{EE = 1, qQ, JJ, P, rts, e1, ot, C0, xs, ys, S1, tt},
  qQ = sg EE; JJ = (EE r0 - qQ)/Sqrt[Bn[r0]];
  P = Expand[(EE r^2 - qQ r)^2 - DlN[r] JJ^2];
  rts = Sort[r /. NSolve[P == 0, r, Reals, WorkingPrecision -> 40], Greater];
  e1 = rts[[1]]; ot = Rest[rts];
  C0 = Sqrt[(R - e1)/(EE^2 Times @@ (e1 - ot))];
  xs = (R - e1)/(ot - e1); ys = (R - e1)/(hor - e1); S1 = Total[hor];
  tt = 2 C0 (-(1/\[Gamma] /. par) (EE (e1 + S1) - qQ) fD[1/2, {1/2, 1/2, 1/2}, 3/2, xs]
      - EE/(3 \[Gamma] /. par) (R - e1) fD[3/2, {1/2, 1/2, 1/2}, 5/2, xs]
      + Sum[hor[[i]]^3 (EE hor[[i]] - qQ)/DlN'[hor[[i]]]/(e1 - hor[[i]]) fD[1/2, {1, 1/2, 1/2, 1/2}, 3/2, Prepend[xs, ys[[i]]]], {i, 3}]);
  tt - Sqrt[R^2 - r0^2]];''')
F("Δt_S(r₀; R) = t(R) − t(r₀) − √(R² − r₀²)")
X("**Comprobación** contra la cuadratura directa de dt/dr. Con r = r₀ + t² se elimina la "
  "singularidad 1/√ del punto de retorno, y se resta r/√(r² − r₀²), cuya integral es la recta plana:")
I(r'''shapCuad[sg_, r0_, R_] := Module[{JJ = (r0 - sg)/Sqrt[Bn[r0]], P},
  P[y_] := (y^2 - sg y)^2 - DlN[y] JJ^2;
  NIntegrate[2 t (r0 + t^2)^3 (r0 + t^2 - sg)/(DlN[r0 + t^2] Sqrt[P[r0 + t^2]]) - 2 t (r0 + t^2)/Sqrt[(r0 + t^2)^2 - r0^2],
   {t, 0, Sqrt[R - r0]}, WorkingPrecision -> 30, PrecisionGoal -> 15, MaxRecursion -> 30]];''')
I(r'''casos = {{0, 6, 100}, {6/100, 6, 100}, {-6/100, 10, 100}, {3/100, 20, 300}};
compL = Table[{c[[1]], c[[2]], c[[3]], N[shapLaur @@ c, 14], N[shapCuad @@ c, 14]}, {c, casos}];
Grid[Prepend[compL, {"\[Sigma]", "r0", "R", "Lauricella", "cuadratura"}], Frame -> All]''')
I(r'''chequeo["Lauricella = cuadratura (diferencia < 10^-12)", Max[Abs[compL[[All, 4]] - compL[[All, 5]]]] < 10^-12]''')
N("La fórmula vale mientras no haya un horizonte entre r₀ y R (r₀ > r₊ y R < r₊₊ ≈ 998). Las "
  "variables x_j y y₋, y₊ son negativas, y 0 < y₊₊ < 1, así que el integrando de Euler no tiene "
  "polos en [0, 1].")

# ======================================================================
S("6. Límite de campo débil")
X("Se introduce un parámetro de orden ε delante de M, Q², σ y γ, y se desarrolla dt/dr a primer "
  "orden. Primero se escribe dt/dr con f(r) = (1 − σ/r)²/B y la condición de retorno "
  "b² = r₀²f(r₀):")
I(r'''Bs[y_] := 1 - 2 \[Epsilon] M/y + \[Epsilon] Q^2/y^2 - \[Epsilon] \[Gamma] y;
f[y_] := (1 - \[Epsilon] \[Sigma]/y)^2/Bs[y];
dtdrS = (1 - \[Epsilon] \[Sigma]/r)/(Bs[r]^(3/2) Sqrt[f[r] - r0^2 f[r0]/r^2]);
serie = Normal[Series[dtdrS, {\[Epsilon], 0, 1}]] /. \[Epsilon] -> 1;''')
I(r'''propuesta = r/Sqrt[r^2 - r0^2] (1 + (3 M - \[Sigma])/r - 3 Q^2/(2 r^2) + 3 \[Gamma] r/2 - (M - \[Sigma])/(r + r0) - \[Gamma]/2 (r + r0^2/(r + r0)));
chequeo["dt/dr a primer orden", Simplify[serie - propuesta, r > r0 > 0]]''')
F("dt/dr ≃ r/√(r² − r₀²) [1 + (3M − σ)/r − 3Q²/(2r²) + 3γr/2 − (M − σ)/(r + r₀) − (γ/2)(r + r₀²/(r + r₀))]")
X("La función g(r) del factorizado del radicando (el término Q² se cancela):")
I(r'''h1[y_] := 2 (M - \[Sigma])/y - Q^2/y^2 + \[Gamma] y;
chequeo["g = [r²h(r) − r₀²h(r₀)]/(r² − r₀²)",
 (r^2 h1[r] - r0^2 h1[r0])/(r^2 - r0^2) - (2 (M - \[Sigma])/(r + r0) + \[Gamma] (r^2 + r r0 + r0^2)/(r + r0))]''')
SS("Las primitivas")
I(r'''Assuming[R > r0 > 0, {
  chequeo["∫ dr/√(r² − r₀²) = arccosh(R/r₀)", Integrate[1/Sqrt[r^2 - r0^2], {r, r0, R}] - ArcCosh[R/r0]],
  chequeo["∫ dr/(r√(r² − r₀²)) = arccos(r₀/R)/r₀", Integrate[1/(r Sqrt[r^2 - r0^2]), {r, r0, R}] - ArcCos[r0/R]/r0],
  chequeo["d/dr √((r − r₀)/(r + r₀)) = r₀/((r + r₀)√(r² − r₀²))",
   D[Sqrt[(r - r0)/(r + r0)], r] - r0/((r + r0) Sqrt[r^2 - r0^2])]}]''')
SS("Resultado")
I(r'''debil = 2 M ArcCosh[R/r0] + (M - \[Sigma]) Sqrt[(R - r0)/(R + r0)] - 3 Q^2/(2 r0) ArcCos[r0/R] +
   \[Gamma]/2 (R Sqrt[R^2 - r0^2] + r0^2 Sqrt[(R - r0)/(R + r0)]);
valores = {M -> 13/10, \[Sigma] -> 1/5, Q -> 2/5, \[Gamma] -> 1/100, r0 -> 7, R -> 55};
{N[NIntegrate[propuesta - r/Sqrt[r^2 - r0^2] /. valores, {r, 7, 55}, WorkingPrecision -> 30], 15], N[debil /. valores, 15]}''')
F("Δt_S ≃ 2M arccosh(R/r₀) + (M − σ)√((R − r₀)/(R + r₀)) − (3Q²/2r₀) arccos(r₀/R) + (γ/2)[R√(R² − r₀²) + r₀²√((R − r₀)/(R + r₀))]")
X("Para R ≫ r₀, desarrollando en 1/R:")
I(r'''asin = Normal[Series[debil /. R -> 1/x, {x, 0, 0}, Assumptions -> x > 0 && r0 > 0]] /. x -> 1/R;
chequeo["asintótica", Simplify[asin - (2 M Log[2 R/r0] + M - \[Sigma] - 3 Pi Q^2/(4 r0) + \[Gamma] R^2/2 + \[Gamma] r0^2/4), R > 0 && r0 > 0]]''')
F("Δt_S ≃ 2M ln(2R/r₀) + M − σ − 3πQ²/(4r₀) + γR²/2 + γr₀²/4")
N("La carga de la partícula no aparece en el término logarítmico: entra en ṫ con (1 − σ/r) y en "
  "el punto de retorno a través de h(r), y a primer orden esas dos contribuciones al logaritmo, "
  "−σ y +σ, se cancelan. Solo queda el término finito −σ.")
SS("Convergencia: el error es de segundo orden")
X("Partiendo de M = 0.05, Q = 0.08, γ = 2×10⁻⁵ y σ = 0.03 (los mismos valores base del script "
  "de Python), se multiplican M, Q², σ y γ por λ = 1, 1/2, 1/4, 1/8, con r₀ = 10 y R = 200. La "
  "diferencia entre el retardo exacto y el de campo débil debe bajar un factor ≈ 4 en cada paso. "
  "Con los parámetros del capítulo también pasa, pero el cociente se acerca a 4 más despacio "
  "(4.42, 4.19, 4.09), porque γR = 0.2 no es tan chico:")
I(r'''difLam[lam_] := Module[{pl = {M -> lam/20, Q -> Sqrt[lam] 8/100, \[Gamma] -> lam 2/10^5}, sg = lam 3/100, r0v = 10, Rv = 200, JJ, Bl, Dll},
  Bl[y_] := Bfun[y] /. pl; Dll[y_] := y^2 Bl[y]; JJ = (r0v - sg)/Sqrt[Bl[r0v]];
  NIntegrate[2 t (r0v + t^2)^3 (r0v + t^2 - sg)/(Dll[r0v + t^2] Sqrt[((r0v + t^2)^2 - sg (r0v + t^2))^2 - Dll[r0v + t^2] JJ^2]) -
     2 t (r0v + t^2)/Sqrt[(r0v + t^2)^2 - r0v^2], {t, 0, Sqrt[Rv - r0v]}, WorkingPrecision -> 25, PrecisionGoal -> 14] -
   (debil /. pl /. {\[Sigma] -> sg, r0 -> r0v, R -> Rv})];
dl = N[Table[difLam[2^-k], {k, 0, 3}], 6];
{dl, Ratios[dl]^-1}''')

# ======================================================================
S("7. Tabla y figura del retardo (R = 100M)")
I(r'''tabS = Table[{r0v, N[shapCuad[-6/100, r0v, 100], 6], N[shapCuad[0, r0v, 100], 6], N[shapCuad[6/100, r0v, 100], 6],
    N[debil /. par /. {\[Sigma] -> 0, r0 -> r0v, R -> 100}, 6]}, {r0v, {6, 10, 20, 40, 80}}];
Grid[Prepend[tabS, {"r0", "q = \[Minus]0.2", "q = 0", "q = +0.2", "campo d\[EAcute]bil (q = 0)"}], Frame -> All]''')
X("Sin quintaesencia (γ = 0, q = 0), para comparar. La diferencia con la columna q = 0 es casi "
  "constante, unas 5.9M: es el retardo que la quintaesencia acumula a lo largo de todo el camino, γR²/2 + γr₀²/4 ≈ 5M a primer orden más términos cruzados de orden γM:")
I(r'''shapCuadG0[r0_, R_] := Module[{B0, D0, JJ},
  B0[y_] := 1 - 2/y + 9/100/y^2; D0[y_] := y^2 B0[y]; JJ = r0/Sqrt[B0[r0]];
  NIntegrate[2 t (r0 + t^2)^4/(D0[r0 + t^2] Sqrt[(r0 + t^2)^4 - D0[r0 + t^2] JJ^2]) - 2 t (r0 + t^2)/Sqrt[(r0 + t^2)^2 - r0^2],
   {t, 0, Sqrt[R - r0]}, WorkingPrecision -> 25, PrecisionGoal -> 12]];
Grid[Prepend[Table[{tabS[[k, 1]], N[shapCuadG0[tabS[[k, 1]], 100], 6], N[tabS[[k, 3]] - shapCuadG0[tabS[[k, 1]], 100], 4]}, {k, 5}],
  {"r0", "\[Gamma] = 0", "aporte de \[Gamma]"}], Frame -> All]''')
SS("Figura cap8_shapiro")
I(r'''r0s = {6, 8, 10, 14, 20, 28, 40, 55, 70, 85, 95};
datS = Table[Table[{r0v, shapCuad[s, r0v, 100]}, {r0v, r0s}], {s, {-6/100, 0, 6/100}}];
gS1 = Show[ListLinePlot[datS, PlotStyle -> {cNeg, Black, cPos}, AxesLabel -> {"r\:2080/M", "\[CapitalDelta]t_S/M"}, AspectRatio -> 0.8,
    PlotLegends -> Placed[{"q = \[Minus]0.2", "q = 0", "q = +0.2"}, {0.75, 0.8}]],
  Plot[debil /. par /. {\[Sigma] -> 0, r0 -> x, R -> 100}, {x, 6, 99}, PlotStyle -> Directive[Gray, Dashed]],
  ListLinePlot[Table[{r0v, shapCuadG0[r0v, 100]}, {r0v, r0s}], PlotStyle -> Directive[Black, Dotted]], PlotRange -> All];
difQ = Table[Transpose[{r0s, datS[[k, All, 2]] - datS[[2, All, 2]]}], {k, {1, 3}}];
gS2 = Show[ListLinePlot[difQ, PlotStyle -> {cNeg, cPos}, AxesLabel -> {"r\:2080/M", "\[CapitalDelta]t_S(q) \[Minus] \[CapitalDelta]t_S(0)"}, AspectRatio -> 0.8],
  Plot[{0.06 Sqrt[(100 - x)/(100 + x)], -0.06 Sqrt[(100 - x)/(100 + x)]}, {x, 6, 99}, PlotStyle -> {Directive[cNeg, Dashed], Directive[cPos, Dashed]}],
  PlotRange -> All];
GraphicsRow[{gS1, gS2}, ImageSize -> 900]''')
N("Las curvas continuas son el retardo exacto (la cuadratura, que coincide con la forma de "
  "Lauricella a 10⁻¹²). La discontinua gris es el campo débil con q = 0, y la punteada el caso sin "
  "quintaesencia. A la derecha, el efecto de la carga y su aproximación −σ√((R − r₀)/(R + r₀)).")

# ======================================================================
S("8. Conclusión")
X("La factorización, la cuártica crítica y sus límites, la tabla de r_c y b_C, el teorema de la "
  "envolvente, la forma de Lauricella del retardo, el desarrollo de campo débil con sus primitivas "
  "y la asintótica están verificados. Todos coinciden con python/cap8_critica_shapiro.py y con las "
  "tablas de las secciones nuevas del Capítulo 8.")

nb.escribir(AQUI / "Capitulo8_Critica_Shapiro.nb")
