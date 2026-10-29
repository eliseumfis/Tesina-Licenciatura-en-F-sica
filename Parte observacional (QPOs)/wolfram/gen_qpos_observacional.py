#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de QPOs_Observacional.nb: respaldo Mathematica (estilo "Clase 1A comentada") de la
seccion observacional (QPOs gemelos 3:2 y modelo de precesion relativista). Verificado antes en
python/verificacion_qpos.py; el MCMC esta en python/qpos_mcmc.py. Este generador lee
resultados/resumen_qpos.json para escribir los valores de referencia de los chequeos."""
import json
import pathlib
import sys

AQUI = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parent.parent / "wolfram"))   # nbgen.py de la tesina
from nbgen import Cuaderno

RES = json.load(open(AQUI.parent / "resultados" / "resumen_qpos.json", encoding="utf-8"))
nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Confrontación con observaciones — QPOs de microcuásares")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico "
   "rodeado por quintaesencia» · Respaldo del capítulo observacional (modelo de precesión relativista)")
X("Idea: las frecuencias epicíclicas del Capítulo 8 (ec. 8.4) son las que el **modelo de precesión "
  "relativista** (RP, Stella y Vietri) asigna a los dos QPOs de alta frecuencia de las binarias de "
  "rayos X: ν_U = ν_φ (orbital) y ν_L = ν_φ − ν_r (precesión del periastro). En tres microcuásares "
  "la masa se conoce por dinámica, así que las frecuencias observadas restringen Q, qQ y γ.")
X("Convenciones (las del Cap. 8): **Q_m = 0** (movimiento ecuatorial para cualquier q), **m = 1** "
  "(q es la carga específica), **A_t = −Q/r**. En unidades M = 1 se usan x = r/M, Q/M, κ = qQ/M y "
  "γM.")
X("Cada resultado se compara con el texto usando `chequeo[...]` (✔ si la diferencia simplifica a "
  "cero o la condición es verdadera). Todo se verificó antes en Python "
  "(python/verificacion_qpos.py) y el MCMC está en python/qpos_mcmc.py.")

# ======================================================================
S("0. Preparación")
I(r'''ClearAll["Global`*"]''')
I(r'''$Assumptions = {r > 0, M > 0, Q >= 0, \[Gamma] >= 0, J > 0, En > 0, w > 1, q \[Element] Reals};''')
I(r'''chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]''')
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 620};
SetOptions[#, Sequence @@ estilo, GridLines -> None] & /@ {Plot, ListPlot, ListLinePlot, Histogram};
cGRO = RGBColor[0.12, 0.35, 0.65]; cXTE = RGBColor[0.75, 0.22, 0.17]; cGRS = RGBColor[0.18, 0.55, 0.34];
colores = {cGRO, cXTE, cGRS};''')

# ======================================================================
S("1. Datos observacionales")
X("Tabla 1 de Stefanov y Tasheva (2022, Rom. Rep. Phys.), que compila las frecuencias de Remillard et "
  "al. (2002), McClintock et al. (2006) y Motta et al. (2014), y las masas dinámicas de Beer y "
  "Podsiadlowski (2002), Orosz et al. (2011) y Reid et al. (2014):")
I(r'''fuentes = {"GRO J1655-40", "XTE J1550-564", "GRS 1915+105"};
datos = <|
   "GRO J1655-40" -> <|"nuU" -> 441., "snuU" -> 2., "nuL" -> 298., "snuL" -> 4., "M" -> 5.4, "sMm" -> 0.3, "sMp" -> 0.3|>,
   "XTE J1550-564" -> <|"nuU" -> 276., "snuU" -> 3., "nuL" -> 184., "snuL" -> 5., "M" -> 9.1, "sMm" -> 0.6, "sMp" -> 0.6|>,
   "GRS 1915+105" -> <|"nuU" -> 168., "snuU" -> 3., "nuL" -> 113., "snuL" -> 5., "M" -> 12.4, "sMm" -> 1.8, "sMp" -> 2.0|>|>;
Dataset[datos]''')
N("La masa de GRS 1915+105 tiene error asimétrico (+2.0/−1.8), así que su prior es una gaussiana "
  "partida. Para GRO J1655-40 existe otra estimación, 6.30 ± 0.27 M☉ (Orosz); aquí se usa 5.4 ± 0.3, "
  "igual que Motta et al. (2014).")

# ======================================================================
S("2. Órbitas circulares en forma cerrada")
X("Con m = 1 la ecuación radial es ṙ² = R(r) (ec. 8.2). Una órbita circular cumple **R = R' = 0**. El "
  "truco es usar w = √(1 + J²/r²): la condición R = 0 da E − qQ/r = √B w, y sustituyendo en R' sale "
  "una **cuadrática** en w.")
I(r'''Bfun[y_] := 1 - 2 M/y + Q^2/y^2 - \[Gamma] y;
Rfun[y_] := (En - q Q/y)^2 - Bfun[y] (1 + J^2/y^2);
susW = {En -> Sqrt[Bfun[r]] w + q Q/r, J -> r Sqrt[w^2 - 1]};
aC = D[Bfun[r], r] - 2 Bfun[r]/r; bC = -2 q Q Sqrt[Bfun[r]]/r^2; cC = 2 Bfun[r]/r;
chequeo["R = 0 se cumple id\[EAcute]nticamente con E = \[Sqrt]B w + qQ/r", Rfun[r] /. susW]''')
I(r'''chequeo["R' = -(a w^2 + \[Beta] w + c)", (D[Rfun[y], y] /. y -> r /. susW) + (aC w^2 + bC w + cC)]''')
F("a w² + β w + c = 0,   a = B' − 2B/r,   β = −2qQ√B/r²,   c = 2B/r")
F("w₀ = (−β − √(β² − 4ac))/(2a),   E₀ = √B w₀ + qQ/r,   J₀² = r²(w₀² − 1)")
X("Fuera de la esfera de fotones a < 0 < c. El producto de las raíces, c/a, es negativo, así que hay "
  "**una sola** raíz positiva: la de arriba (numerador y denominador negativos).")
I(r'''R2tes = 2 (2 M - 2 En q Q + \[Gamma] J^2)/r^3 + 6 (q^2 Q^2 - J^2 - Q^2)/r^4 + 24 M J^2/r^5 - 20 Q^2 J^2/r^6;
chequeo["R'' = ec. 8.5 con m = 1", D[Rfun[r], {r, 2}] - R2tes]''')
SS("Límite de Schwarzschild")
I(r'''w0S = Simplify[(-bC - Sqrt[bC^2 - 4 aC cC])/(2 aC) /. {Q -> 0, \[Gamma] -> 0}, r > 3 M];
{chequeo["J0^2 = M r^2/(r - 3M)", r^2 (w0S^2 - 1) - M r^2/(r - 3 M)],
 chequeo["E0^2 = (r - 2M)^2/(r(r - 3M))", (Sqrt[1 - 2 M/r] w0S)^2 - (r - 2 M)^2/(r (r - 3 M))]}''')

# ======================================================================
S("3. Frecuencias epicíclicas")
F("Ω_φ = J₀ B/(r²(E₀ − qQ/r)) = J₀√B/(r² w₀),    Ω_r = B/(E₀ − qQ/r) · √(−R''/2)        (ec. 8.4)")
X("Función numérica en unidades M = 1 (k ≡ κ = qQ/M, G ≡ γM). Devuelve `Missing[]` si la órbita no "
  "existe o no es estable (R'' ≥ 0):")
I(r'''circ[x_?NumericQ, Qh_, k_, G_] := Module[{B0, dB, a, b, c, w0, X0, E0, J0, R2},
   B0 = 1 - 2/x + Qh^2/x^2 - G x; dB = 2/x^2 - 2 Qh^2/x^3 - G;
   If[B0 <= 0, Return[Missing[]]];
   a = dB - 2 B0/x; b = -2 k Sqrt[B0]/x^2; c = 2 B0/x;
   If[a >= 0, Return[Missing[]]];
   w0 = (-b - Sqrt[b^2 - 4 a c])/(2 a); If[w0 <= 1, Return[Missing[]]];
   X0 = Sqrt[B0] w0; E0 = X0 + k/x; J0 = x Sqrt[w0^2 - 1];
   R2 = 2 (2 - 2 E0 k + G J0^2)/x^3 + 6 (k^2 - J0^2 - Qh^2)/x^4 + 24 J0^2/x^5 - 20 Qh^2 J0^2/x^6;
   If[R2 >= 0, Return[Missing[]]];
   {E0, J0, J0 B0/(x^2 X0), Sqrt[-R2/2] B0/X0}];
circ[8., 0.4, 0.3, 0.001]''')
I(r'''With[{o = circ[8., 0, 0, 0]}, chequeo["Schwarzschild: \[CapitalOmega]_r = \[CapitalOmega]_\[Phi] \[Sqrt](1 - 6/x)", Abs[o[[4]] - o[[3]] Sqrt[1 - 6/8.]] < 10^-14]]''')
I(r'''{chequeo["ISCO de Schwarzschild en x = 6", MissingQ[circ[5.999, 0, 0, 0]] && ! MissingQ[circ[6.001, 0, 0, 0]]],
 With[{o = circ[8., 0.6, 0, 0]}, chequeo["RN neutro: \[CapitalOmega]_\[Phi]^2 = (x - Q^2)/x^4", Abs[o[[3]]^2 - (8 - 0.36)/8^4] < 10^-14]]}''')
SS("Frecuencia vertical: Ω_θ = Ω_φ")
X("En el Hamiltoniano H = ½ g^{μν}(p_μ − qA_μ)(p_ν − qA_ν) la única dependencia en θ es el término "
  "J²/(2r² sin²θ), porque A_μ sólo tiene componente t. La frecuencia vertical en tiempo propio es "
  "ω_θ² = g^{θθ} ∂²_θ H:")
I(r'''H = 1/2 (-(pt + q Q/r)^2/Bfun[r] + Bfun[r] pr^2 + pth^2/r^2 + J^2/(r^2 Sin[\[Theta]]^2));
w\[Theta]2 = (1/r^2) D[H, {\[Theta], 2}] /. \[Theta] -> Pi/2;
chequeo["\[Omega]_\[Theta]^2 = J^2/r^4 = (d\[Phi]/d\[Tau])^2", w\[Theta]2 - J^2/r^4]''')
N("Como ω_θ = dφ/dτ, al pasar a t queda **Ω_θ = Ω_φ**: no hay precesión nodal. Es la simetría "
  "esférica (una órbita inclinada es otra órbita circular alrededor de un eje un poco distinto). Por "
  "eso el QPO de baja frecuencia (Lense–Thirring en el modelo RP) no se puede explicar sin rotación, y "
  "aquí sólo se ajusta el par de alta frecuencia. La integración 4D en Python lo confirma a ~10⁻⁵.")
F("p_t = −E  y  p_t − qA_t = −E + qQ/r  ⇒  (p_t − qA_t)² = (E − qQ/r)²   (con A_t = −Q/r)")

# ======================================================================
S("4. De Ω a hertz y el «problema de la masa»")
X("ν = Ω c³/(2π G M). Con G M☉/c³ = 4.925490947 μs:")
I(r'''TSUN = 4.925490947*^-6; nu0 = 1/(2 Pi TSUN)''')
X("La razón ν_U/ν_L = 3/2 fija el radio. En Schwarzschild, ν_φ/(ν_φ − ν_r) = 3/2 ⇔ 1 − 6/x = 1/9 ⇔ "
  "x = 6.75. Ahí ν_U·M queda fijo, y la masa que predice el modelo RP es M = (ν_U M)/ν_U:")
I(r'''x32[Qh_, k_, G_] := Module[{f, g, i},
   f[x_?NumericQ] := With[{o = circ[x, Qh, k, G]}, If[MissingQ[o], Indeterminate, o[[3]]/(o[[3]] - o[[4]]) - 3/2]];
   g = Table[{x, f[x]}, {x, 2., 30., 0.01}];
   i = SelectFirst[Range[Length[g] - 1], NumericQ[g[[#, 2]]] && NumericQ[g[[# + 1, 2]]] && g[[#, 2]] g[[# + 1, 2]] < 0 &];
   If[MissingQ[i], Missing[], x /. FindRoot[f[x], {x, g[[i, 1]], g[[i + 1, 1]]}, Method -> "Brent"]]];
nuM[Qh_?NumericQ, k_?NumericQ, G_?NumericQ] := With[{x = x32[Qh, k, G]}, If[MissingQ[x], Missing[], nu0 circ[x, Qh, k, G][[3]]]];
{x32[0, 0, 0], nuM[0, 0, 0]}''')
I(r'''Grid[Prepend[Table[{s, NumberForm[nuM[0, 0, 0]/datos[s, "nuU"], 4], datos[s, "M"]}, {s, fuentes}],
  {"fuente", "M_RP (Schwarzschild)", "M din\[AAcute]mica"}], Frame -> All]''')
I(r'''chequeo["\[Nu]_U M = 1842.5 Hz M\[CircleDot] en Schwarzschild (x = 27/4)", Abs[x32[0, 0, 0] - 27/4] < 10^-9 && Abs[nuM[0, 0, 0] - 1842.5] < 0.1]''')
N("Las tres masas RP de Schwarzschild (4.18, 6.68 y 10.97 M☉) quedan **por debajo** de las dinámicas. "
  "Es el conocido problema de la masa del modelo RP (Stefanov y Tasheva 2022). En Kerr se resuelve "
  "con el spin; la pregunta de este capítulo es qué hacen Q, qQ y γ.")
SS("Figura 9.1 — ν_U M en la condición 3:2")
I(r'''banda[s_] := {Opacity[0.15], colores[[Position[fuentes, s][[1, 1]]]],
   Rectangle[{-10, datos[s, "nuU"] (datos[s, "M"] - datos[s, "sMm"])}, {10, datos[s, "nuU"] (datos[s, "M"] + datos[s, "sMp"])}]};
panel[f_, rango_, lab_, tit_] := Plot[f[v], Evaluate[Flatten[{v, rango}]], Frame -> True, PlotRange -> {1200, 3200},
   PlotStyle -> Directive[Black, AbsoluteThickness[2]], FrameLabel -> {lab, "\!\(\*SubscriptBox[\(\[Nu]\), \(U\)]\) M [Hz M\[CircleDot]]"},
   Prolog -> (banda /@ fuentes), PlotLabel -> tit, ImageSize -> 330, PlotPoints -> 25, MaxRecursion -> 1];
fig91 = GraphicsRow[{panel[nuM[#, 0, 0] &, {0, 0.97}, "Q/M", "carga del agujero negro"],
   panel[nuM[0, #, 0] &, {-1.5, 0.6}, "qQ/M", "acoplamiento de Coulomb"],
   panel[nuM[0, 0, #] &, {0, 0.0035}, "\[Gamma]M", "quintaesencia"]}, ImageSize -> 1000]''')
X("Lectura: **Q** sube ν_U M (más masa para las mismas frecuencias); un acoplamiento de Coulomb "
  "**atractivo (qQ < 0)** también la sube, pero se satura cerca de 2300 Hz M☉; **γ la baja**. La "
  "quintaesencia empeora la tensión y además, para γM ≳ 0.0035, ya no existe una órbita estable con "
  "razón 3:2.")

# ======================================================================
S("5. Ajuste: χ² y mejor ajuste")
X("La verosimilitud es gaussiana en ν_U y ν_L, y la masa dinámica entra como prior gaussiano (partido "
  "para GRS 1915+105). Se minimiza χ² = −2 ln(posterior):")
I(r'''chi2[s_, Mm_?NumericQ, x_?NumericQ, Qh_, k_, G_] := Module[{o = circ[x, Qh, k, G], d = datos[s], nuU, nuL, sM},
   If[MissingQ[o], Return[10.^10]];
   nuU = nu0 o[[3]]/Mm; nuL = nu0 (o[[3]] - o[[4]])/Mm; sM = If[Mm > d["M"], d["sMp"], d["sMm"]];
   ((nuU - d["nuU"])/d["snuU"])^2 + ((nuL - d["nuL"])/d["snuL"])^2 + ((Mm - d["M"])/sM)^2];''')
SS("Schwarzschild (2 parámetros: M, x)")
I(r'''ajusteS = Table[With[{m0 = nuM[0, 0, 0]/datos[s, "nuU"]},
    FindMinimum[chi2[s, Mm, x, 0, 0, 0], {{Mm, m0}, {x, 27/4}}, Method -> "PrincipalAxis"]], {s, fuentes}];
Grid[Prepend[Table[{fuentes[[i]], NumberForm[ajusteS[[i, 1]], 4], NumberForm[Mm /. ajusteS[[i, 2]], 4], NumberForm[x /. ajusteS[[i, 2]], 4]}, {i, 3}],
  {"fuente", "\[Chi]\.b2 m\[IAcute]n", "M", "r/M"}], Frame -> All]''')
chiS = [RES[s]["S"]["chi2_min"] for s in ("GRO J1655-40", "XTE J1550-564", "GRS 1915+105")]
I(r'''chequeo["\[Chi]\.b2_min de Schwarzschild coincide con el MCMC de Python (%s)",
  Max[Abs[ajusteS[[All, 1]] - {%s}]] < 0.05]''' % (", ".join(f"{c:.2f}" for c in chiS), ", ".join(f"{c:.6f}" for c in chiS)))
N("Con 3 «datos» (ν_U, ν_L, M_din) y 2 parámetros queda 1 grado de libertad. Un χ² ≈ 15 (GRO J1655-40) "
  "o ≈ 15 (XTE J1550-564) (p ≈ 10⁻⁴, ~3.9σ) es una tensión fuerte con Schwarzschild; GRS 1915+105 es compatible "
  "por su masa más incierta.")
SS("Modelo completo (M, x, Q/M, qQ/M, γM)")
best = {s: RES[s]["Full"]["mejor"] for s in RES}
filas = ", ".join("{%.6f, %.6f, %.6f, %.6f, %.8f}" % (b["M"], b["x"], b["Q"], b["k"], b["G"]) for b in best.values())
I(r'''mejorFull = {%s};
Table[chi2[fuentes[[i]], Sequence @@ mejorFull[[i]]], {i, 3}]''' % filas)
I(r'''chequeo["el modelo completo ajusta las tres fuentes (\[Chi]\.b2 < 0.5)", Max[Table[chi2[fuentes[[i]], Sequence @@ mejorFull[[i]]], {i, 3}]] < 0.5]''')
N("Con 5 parámetros y 3 datos el modelo completo siempre puede ajustar: lo informativo no es el χ² "
  "mínimo, sino **qué región** del espacio de parámetros queda permitida. Eso lo da el MCMC.")

# ======================================================================
S("6. Posteriores del MCMC (emcee)")
X("El MCMC se corrió en Python (python/qpos_mcmc.py: 40 caminantes; 30 000 pasos, 5000 de burn-in y "
  "thin 20, o 100 000 / 10 000 / 60 en el modelo completo; más de 50 tiempos de autocorrelación en "
  "todos los casos). Las cadenas del modelo completo se exportaron a CSV y aquí sólo se visualizan:")
I(r'''dir = FileNameJoin[{NotebookDirectory[], "..", "resultados"}];
cad = AssociationMap[Import[FileNameJoin[{dir, "posterior_Full_" <> StringReplace[#, {" " -> "_", "+" -> "p"}] <> ".csv"}], "Data"] &, fuentes];
Dimensions /@ cad''')
N("Columnas del CSV: M, r/M, Q/M, qQ/M, γM (una fila por muestra; la primera fila es el encabezado y "
  "se descarta con `Rest`).")
I(r'''nom = {"M [M\[CircleDot]]", "r/M", "Q/M", "qQ/M", "\[Gamma]M"};
Grid[Prepend[Table[Join[{s}, Table[With[{c = Rest[cad[s]][[All, j]]},
      Row[{NumberForm[Median[c], 3], Subsuperscript["", "-" <> ToString@NumberForm[Median[c] - Quantile[c, 0.16], 2], "+" <> ToString@NumberForm[Quantile[c, 0.84] - Median[c], 2]]}]], {j, 5}]], {s, fuentes}],
  Prepend[nom, "fuente"]], Frame -> All]''')
SS("Figura 9.3 — marginales")
I(r'''marg[j_, rango_] := Histogram[Table[Rest[cad[s]][[All, j]], {s, fuentes}], {rango[[1]], rango[[2]], (rango[[2]] - rango[[1]])/40}, "PDF",
   ChartStyle -> (Directive[Opacity[0.45], #] & /@ colores), Frame -> True, FrameLabel -> {nom[[j]], "densidad"}, ImageSize -> 320,
   ChartLegends -> If[j == 5, fuentes, None]];
GraphicsRow[{marg[3, {0, 1}], marg[4, {-2, 1}], marg[5, {0, 0.01}]}, ImageSize -> 1000]''')
SS("Figura 9.4 — plano (Q/M, qQ/M)")
I(r'''ListPlot[Table[RandomSample[Rest[cad[s]], 1500][[All, {3, 4}]], {s, fuentes}], PlotStyle -> (Directive[Opacity[0.25], PointSize[0.006], #] & /@ colores),
  Frame -> True, FrameLabel -> {"Q/M", "qQ/M"}, PlotRange -> {{0, 1}, {-2, 1}}, PlotLegends -> fuentes,
  Epilog -> {Black, PointSize[0.02], Point[{0, 0}], Text["Schwarzschild", {0.02, 0.12}, {-1, 0}]}]''')
X("La degeneración es clara: el par (Q, qQ) se mueve a lo largo de una banda donde la carga del "
  "agujero negro (que sube la masa) compensa un acoplamiento de Coulomb repulsivo (que la baja), o "
  "viceversa. Schwarzschild (Q = qQ = 0) queda fuera de la región de 2σ para GRO J1655-40 y XTE "
  "J1550-564.")

# ======================================================================
S("7. Resumen")
X("• Las frecuencias del Cap. 8 dan una forma cerrada para las órbitas circulares cargadas (cuadrática "
  "en w = √(1 + J²/r²)) y **Ω_θ = Ω_φ** exacto: sin precesión nodal.")
X("• Con la masa dinámica como prior, Schwarzschild no ajusta GRO J1655-40 ni XTE J1550-564 dentro del "
  "modelo RP.")
X("• **Q/M ~ 0.8** (o un acoplamiento qQ < 0) resuelve la tensión; **γ** la empeora y queda acotada "
  "por arriba.")
X("• Limitaciones: sin rotación (el QPO de baja frecuencia queda fuera), el modelo RP es sólo uno de "
  "varios (resonancia epicíclica, etc.) y una Q/M ~ 0.8 macroscópica es astrofísicamente "
  "improbable, salvo como parámetro efectivo de una teoría alternativa.")

nb.escribir(AQUI / "QPOs_Observacional.nb")
