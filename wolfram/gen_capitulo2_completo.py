#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo2_Completo.nb: cuaderno comentado (estilo "Clase 1A
comentada") del Capitulo 2 de la tesina (Geometria de Fondo), ecs. 2.1-2.43 y
Figs. 2.1-2.6. Todas las identidades se verificaron antes en
python/verificacion_capitulo2.py y en el kernel Wolfram."""
import pathlib
from nbgen import Cuaderno

AQUI = pathlib.Path(__file__).resolve().parent
nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Capítulo 2 — Geometría de fondo")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico "
   "rodeado por quintaesencia» · Respaldo de las ecuaciones 2.1–2.43 y Figuras 2.1–2.6")
X("Idea del capítulo: construir **desde primeros principios** el espacio-tiempo donde se mueven "
  "las partículas del resto de la tesina. Se parte de la acción de **Einstein-Maxwell** más un "
  "fluido de **quintaesencia** tipo Kiselev, se calcula la curvatura de un ansatz estático y "
  "esféricamente simétrico, se escriben las fuentes (el campo de un agujero negro **diónico**, con "
  "carga eléctrica Q_e y magnética Q_m, y el fluido), y se resuelven las ecuaciones de Einstein. "
  "El resultado es la función lapso B(r) = 1 − 2M/r + Q²/r² − γr, que puede tener **tres "
  "horizontes**: de Cauchy, de eventos y cosmológico. El capítulo termina con su forma cerrada "
  "(Cardano) y con los casos extremos en que dos o tres horizontes se funden.")
X("Cada resultado se compara con la ecuación impresa en la tesina usando `chequeo[...]`, que "
  "responde ✔ si la diferencia simplifica a cero. Las mismas identidades se verificaron antes en "
  "Python (python/verificacion_capitulo2.py).")

# ======================================================================
S("0. Preparación")
X("Se borran todas las definiciones previas, para que el cuaderno no dependa de lo que se haya "
  "evaluado antes en la sesión.")
I(r'''ClearAll["Global`*"]''')
X("`$Assumptions` son los supuestos que usan por defecto `Simplify` y `FullSimplify`. "
  "Físicamente: r > 0 (fuera de la singularidad), 0 < θ < π (fuera del eje polar, donde las "
  "coordenadas esféricas son singulares), M, Q, γ > 0, cargas reales, y w_q < 0 (la quintaesencia "
  "tiene presión negativa).")
I(r'''$Assumptions = {r > 0, 0 < \[Theta] < Pi, M > 0, Q > 0, Qe \[Element] Reals, Qm \[Element] Reals,
   \[Gamma] > 0, wq < 0};''')
X("`chequeo[etiqueta, expr]` simplifica `expr` (o una lista de expresiones) y devuelve ✔ si todo "
  "da 0 (o True). Si no, devuelve ⚠ junto con el residuo, para ver qué falló.")
I(r'''chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]''')
X("`ver[expr]` es solo para **mostrar** resultados en notación matemática (`TraditionalForm`), "
  "con subíndices reales: w_q, γ_w, Q_e, Q_m, N_q. Nunca se usa dentro de un cálculo.")
I(r'''vis = {wq -> Subscript["w", "q"], \[Gamma]w -> Subscript["\[Gamma]", "w"], Qe -> Subscript["Q", "e"],
   Qm -> Subscript["Q", "m"], Nq -> Subscript["N", "q"]};
ver[expr_] := TraditionalForm[expr /. vis]''')
X("Estilo de los gráficos de la tesina: texto en **EB Garamond** y **sin grillas**. Colores de "
  "los horizontes: verde para r₋ (Cauchy), rojo para r₊ (eventos) y azul para r₊₊ (cosmológico).")
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 620};
SetOptions[#, Sequence @@ estilo, GridLines -> None] & /@ {Plot, ListLinePlot, ParametricPlot};
SetOptions[#, Sequence @@ estilo] & /@ {Plot3D, ParametricPlot3D, RevolutionPlot3D};
cCauchy = Darker[Green, 0.2]; cEventos = RGBColor[0.85, 0.1, 0.1]; cCosmo = RGBColor[0.1, 0.25, 0.85];''')
X("Parámetros por defecto de la tesina, como números **exactos** (racionales): M = 1, Q = 0.8 "
  "con Q_e = 0.48 y Q_m = 0.64, γ = 0.05.")
I(r'''par = {M -> 1, Q -> 4/5, Qe -> 12/25, Qm -> 16/25, \[Gamma] -> 1/20};
chequeo["Qe^2 + Qm^2 = Q^2", (Qe^2 + Qm^2 - Q^2) /. par]''')

# ======================================================================
S("1. La acción de partida (sección 2.1)")
X("La dinámica del espacio-tiempo y del campo electromagnético del agujero negro viene de la "
  "acción de **Einstein-Maxwell** en unidades geometrizadas gaussianas (G = c = 1). R es el escalar "
  "de Ricci y F_μν = ∂_μA_ν − ∂_νA_μ el tensor electromagnético.")
F("S = ∫ d⁴x √(−g) [ R/(16π) − F_μν F^μν/(16π) ] + S_quintaesencia        (2.1)")
X("La quintaesencia no se describe con un lagrangiano explícito: siguiendo a **Kiselev (2003)** "
  "se introduce directamente su tensor energía-momento fenomenológico, como un fluido anisótropo "
  "(sección 4). Es el procedimiento estándar en la literatura (Nam 2018, Benavides-Gallego et al. "
  "2020, Khan et al. 2021).")
X("Al variar la acción respecto de la métrica se usan dos identidades. Se verifican sobre una "
  "métrica **genérica** 4×4 simétrica: `h` es la métrica inversa g^μν con 10 componentes "
  "independientes `hh[i, j]`, y `gL = Inverse[h]` es g_μν.")
I(r'''h = Table[If[i <= j, hh[i, j], hh[j, i]], {i, 4}, {j, 4}];
gL = Inverse[h];
sqrtmg = 1/Sqrt[-Det[h]];''')
N("Se usa √(−g) = 1/√(−det g^μν), porque det g_μν = 1/det g^μν. Es la misma cantidad, pero mucho "
  "más rápida de derivar que el determinante de la inversa simbólica.")
SS("Variación del determinante")
F("δ√(−g) = −½ √(−g) g_μν δg^μν")
X("Al derivar respecto de una componente fuera de la diagonal, hh[i, j] aparece dos veces (como "
  "g^ij y como g^ji), de ahí el factor (2 − δ_ij). La comparación se evalúa en una métrica "
  "lorentziana exacta cualquiera, para no simplificar expresiones enormes.")
I(r'''var1 = Table[D[sqrtmg, hh[i, j]] - (2 - KroneckerDelta[i, j]) (-1/2) sqrtmg gL[[i, j]], {i, 4}, {j, i, 4}];
chequeo["\[Delta]Sqrt[-g] = -1/2 Sqrt[-g] g_\[Mu]\[Nu] \[Delta]g^\[Mu]\[Nu]  (10 componentes)",
  Simplify[Flatten[var1] /. hh[i_, j_] :> If[i == j, If[i == 1, -2, 2], 0] + 1/(i + j + 3)]]''')
SS("Variación del invariante de Maxwell")
F("δ(F_αβ F^αβ) = 2 F_μα F_ν^α δg^μν")
X("`f` es un tensor antisimétrico genérico F_μν, y F² = g^ac g^bd F_ab F_cd.")
I(r'''f = Table[Which[i < j, ff[i, j], i > j, -ff[j, i], True, 0], {i, 4}, {j, 4}];
F2gen = Sum[h[[a, c]] h[[b, d]] f[[a, b]] f[[c, d]], {a, 4}, {b, 4}, {c, 4}, {d, 4}];
var2 = Table[Expand[D[F2gen, hh[i, j]] - (2 - KroneckerDelta[i, j]) 2 Sum[f[[i, a]] f[[j, b]] h[[a, b]], {a, 4}, {b, 4}]], {i, 4}, {j, i, 4}];
chequeo["\[Delta](F^2) = 2 F_\[Mu]\[Alpha] F_\[Nu]^\[Alpha] \[Delta]g^\[Mu]\[Nu]", Flatten[var2]]''')
X("Con estas dos identidades, T_μν = −(2/√(−g)) δS_EM/δg^μν, con S_EM = −(1/16π)∫√(−g) F², da el "
  "tensor energía-momento de Maxwell (ec. 2.14). Aquí FF, F2sym y gmn son símbolos que representan "
  "F_μα F_ν^α, F² y g_μν.")
I(r'''TdesdeAccion = -2/sqrtmg (-1/(16 Pi)) (sqrtmg 2 FF + F2sym (-1/2) sqrtmg gmn);
chequeo["2.14  T_\[Mu]\[Nu] = (1/4\[Pi])[F_\[Mu]\[Alpha] F_\[Nu]^\[Alpha] - 1/4 g_\[Mu]\[Nu] F^2]", TdesdeAccion - 1/(4 Pi) (FF - 1/4 gmn F2sym)]''')
X("Variando el término de Einstein-Hilbert se obtiene √(−g) G_μν/(16π), y variando respecto de A_μ, "
  "las ecuaciones de Maxwell. Q_e y Q_m son cargas puntuales en r = 0; Q_m tiene además el origen "
  "topológico de un monopolo (Apéndice C).")
F("G_μν = R_μν − ½ g_μν R = 8π (T^EM_μν + T^q_μν)        (2.2)")
F("∇_μ F^μν = 0        (2.3)")

# ======================================================================
S("2. Curvatura del ansatz estático y esféricamente simétrico (sección 2.2.1)")
X("Se busca una solución **estática** (nada depende de t) y **esféricamente simétrica**, con "
  "g_tt g_rr = −1. Conviene escribir B(r) = 1 − 2m(r)/r, donde m(r) hace el papel de la masa "
  "contenida hasta el radio r.")
F("ds² = −B(r) dt² + dr²/B(r) + r²(dθ² + sin²θ dφ²)        (2.4)")
I(r'''x = {t, r, \[Theta], \[Phi]};
g = DiagonalMatrix[{-B[r], 1/B[r], r^2, r^2 Sin[\[Theta]]^2}];
gi = Simplify[Inverse[g]];
{ver[MatrixForm[g]], ver[MatrixForm[gi]]}''')
I(r'''chequeo["g_tt g_rr = -1", g[[1, 1]] g[[2, 2]] + 1]''')
SS("Símbolos de Christoffel (ecs. 2.5–2.7)")
F("Γ^a_bc = ½ g^ad (∂_c g_db + ∂_b g_dc − ∂_d g_bc)")
X("`Table[..., {a, 4}, {b, 4}, {c, 4}]` arma el arreglo de 4×4×4 = 64 componentes. `chr[[a, b, c]]` "
  "es Γ^a_bc, con los índices en el orden (t, r, θ, φ).")
I(r'''chr = Table[Simplify[1/2 Sum[gi[[a, d]] (D[g[[d, b]], x[[c]]] + D[g[[d, c]], x[[b]]] - D[g[[b, c]], x[[d]]]), {d, 4}]],
   {a, 4}, {b, 4}, {c, 4}];''')
X("Los símbolos **no nulos** (con b ≤ c, porque Γ^a_bc es simétrico en b, c). `Flatten[..., 2]` "
  "aplana dos niveles de la tabla y `Select` se queda con los distintos de cero.")
I(r'''noNulos = Select[Flatten[Table[{x[[a]], x[[b]], x[[c]], chr[[a, b, c]]}, {a, 4}, {b, 4}, {c, b, 4}], 2], Last[#] =!= 0 &];
Grid[{Subsuperscript["\[CapitalGamma]", Row[{#2, #3}], #1], "=", ver[#4]} & @@@ noNulos, Alignment -> Left]''')
F("Γ^t_tr = B'/(2B),   Γ^r_tt = BB'/2,   Γ^r_rr = −B'/(2B)        (2.5)")
F("Γ^r_θθ = −rB,   Γ^r_φφ = −rB sin²θ,   Γ^θ_rθ = 1/r        (2.6)")
F("Γ^θ_φφ = −sin θ cos θ,   Γ^φ_rφ = 1/r,   Γ^φ_θφ = cot θ        (2.7)")
I(r'''Bp = B'[r]; Bpp = B''[r];
Column[{chequeo["2.5", {chr[[1, 1, 2]] - Bp/(2 B[r]), chr[[2, 1, 1]] - B[r] Bp/2, chr[[2, 2, 2]] + Bp/(2 B[r])}],
  chequeo["2.6", {chr[[2, 3, 3]] + r B[r], chr[[2, 4, 4]] + r B[r] Sin[\[Theta]]^2, chr[[3, 2, 3]] - 1/r}],
  chequeo["2.7", {chr[[3, 4, 4]] + Sin[\[Theta]] Cos[\[Theta]], chr[[4, 2, 4]] - 1/r, chr[[4, 3, 4]] - Cot[\[Theta]]}],
  chequeo["son exactamente 9 (ninguno extra)", Length[noNulos] == 9]}]''')
SS("Tensor de Ricci (ecs. 2.8–2.10)")
F("R_bc = ∂_a Γ^a_bc − ∂_c Γ^a_ba + Γ^a_ad Γ^d_bc − Γ^a_cd Γ^d_ba")
I(r'''ric = Table[Simplify[Sum[D[chr[[a, b, c]], x[[a]]] - D[chr[[a, b, a]], x[[c]]] +
      Sum[chr[[a, a, d]] chr[[d, b, c]] - chr[[a, c, d]] chr[[d, b, a]], {d, 4}], {a, 4}]], {b, 4}, {c, 4}];
ricMix = Simplify[gi . ric];
{ver[MatrixForm[ric]], ver[MatrixForm[ricMix]]}''')
X("`ricMix = gi . ric` sube el primer índice: R^μ_ν = g^μα R_αν. Las componentes mixtas son las "
  "más cómodas porque la métrica es diagonal.")
F("R_tt = BB''/2 + BB'/r,   R^t_t = −(B''/2 + B'/r)        (2.8)")
F("R_rr = −B''/(2B) − B'/(rB),   R^r_r = R^t_t        (2.9)")
F("R_θθ = 1 − B − rB',   R^θ_θ = (1 − B − rB')/r² = R^φ_φ        (2.10)")
I(r'''Column[{chequeo["R_\[Mu]\[Nu] es diagonal", ric - DiagonalMatrix[Diagonal[ric]]],
  chequeo["2.8", {ric[[1, 1]] - (B[r] Bpp/2 + B[r] Bp/r), ricMix[[1, 1]] + (Bpp/2 + Bp/r)}],
  chequeo["2.9", {ric[[2, 2]] - (-Bpp/(2 B[r]) - Bp/(r B[r])), ricMix[[2, 2]] - ricMix[[1, 1]]}],
  chequeo["2.10", {ric[[3, 3]] - (1 - B[r] - r Bp), ricMix[[3, 3]] - (1 - B[r] - r Bp)/r^2, ricMix[[4, 4]] - ricMix[[3, 3]]}]}]''')
N("La igualdad R^t_t = R^r_r vale para **cualquier** B(r): es una propiedad puramente geométrica "
  "del ansatz g_tt g_rr = −1. Para que las ecuaciones de Einstein sean consistentes, la fuente "
  "también debe cumplir T^t_t = T^r_r. Ésta es la justificación geométrica (y no sólo "
  "fenomenológica) del ansatz de Kiselev de la sección 4.")
SS("Escalar de Ricci y tensor de Einstein (ecs. 2.11–2.13)")
I(r'''Rsc = Simplify[Tr[ricMix]];
ein = Simplify[ricMix - IdentityMatrix[4] Rsc/2];
{ver[Rsc], ver[MatrixForm[ein]]}''')
F("R = 2R^t_t + 2R^θ_θ = −B'' − 2B'/r + 2(1 − B − rB')/r²        (2.11)")
F("G^t_t = G^r_r = (B + rB' − 1)/r²,    G^θ_θ = G^φ_φ = B''/2 + B'/r        (2.12–2.13)")
I(r'''Column[{chequeo["2.11", {Rsc - (2 ricMix[[1, 1]] + 2 ricMix[[3, 3]]), Rsc - (-Bpp - 2 Bp/r + 2 (1 - B[r] - r Bp)/r^2)}],
  chequeo["2.12", {ein[[1, 1]] - (B[r] + r Bp - 1)/r^2, ein[[2, 2]] - ein[[1, 1]]}],
  chequeo["2.13", {ein[[3, 3]] - (Bpp/2 + Bp/r), ein[[4, 4]] - ein[[3, 3]]}]}]''')
X("Con B = 1 − 2m(r)/r, la componente tt queda en términos de la masa: G^t_t = −2m'(r)/r². Es la "
  "**única** ecuación que hace falta para determinar m(r) y, por lo tanto, B(r). Se reemplaza B "
  "por una función pura (`Function`), para que también se reemplacen B' y B''.")
I(r'''Gttm = Simplify[ein[[1, 1]] /. B -> Function[rr, 1 - 2 m[rr]/rr]];
{ver[Gttm], chequeo["2.12  G^t_t = -2 m'(r)/r^2", Gttm + 2 m'[r]/r^2]}''')
X("Chequeo de consistencia: la **identidad de Bianchi** contraída ∇_μ G^μ_ν = 0 debe cumplirse "
  "idénticamente. `divT` calcula la divergencia covariante de un tensor mixto T^μ_ν, y se reutiliza "
  "más abajo para la conservación de las fuentes.")
I(r'''divT[T_] := Table[Simplify[Sum[D[T[[mu, nu]], x[[mu]]], {mu, 4}] +
     Sum[chr[[mu, mu, l]] T[[l, nu]] - chr[[l, mu, nu]] T[[mu, l]], {mu, 4}, {l, 4}]], {nu, 4}];
chequeo["Bianchi: \[Del]_\[Mu] G^\[Mu]_\[Nu] = 0", divT[ein]]''')

# ======================================================================
S("3. El campo electromagnético de la fuente diónica (sección 2.2.2)")
X("Se fija el cuadripotencial de un agujero negro con carga eléctrica Q_e y magnética Q_m "
  "(Q² ≡ Q_e² + Q_m²). A_t = −Q_e/r es el potencial de Coulomb; A_φ = −Q_m cos θ es el del "
  "**monopolo**, singular sobre el eje (cuerda de Dirac, Apéndice C).")
F("A_t = −Q_e/r,    A_φ = −Q_m cos θ,    A_r = A_θ = 0        (2.15)")
I(r'''A = {-Qe/r, 0, 0, -Qm Cos[\[Theta]]};
F = Table[D[A[[b]], x[[a]]] - D[A[[a]], x[[b]]], {a, 4}, {b, 4}];
Fup = Simplify[gi . F . gi];
{ver[MatrixForm[F]], ver[MatrixForm[Fup]]}''')
X("`F` es F_μν (índices abajo) y `Fup = gi . F . gi` es F^μν = g^μα g^νβ F_αβ. Sólo hay dos "
  "componentes independientes: un campo eléctrico radial y un campo magnético radial, compatibles "
  "con la estaticidad y la simetría esférica.")
F("F_tr = −∂_r A_t = −Q_e/r²,    F_θφ = ∂_θ A_φ = Q_m sin θ        (2.16)")
I(r'''Column[{chequeo["2.16", {F[[1, 2]] + Qe/r^2, F[[3, 4]] - Qm Sin[\[Theta]]}],
  chequeo["solo F_tr y F_\[Theta]\[Phi] (y sus antisim\[EAcute]tricas) son no nulas", Count[Flatten[F], Except[0]] == 4]}]''')
X("En base ortonormal, E^r = Q_e/r² y B^r = Q_m/r²: Coulomb eléctrico y magnético.")
I(r'''Simplify[{-F[[1, 2]], F[[3, 4]]/(r^2 Sin[\[Theta]])}]''')
X("El invariante F_μν F^μν. La parte eléctrica contribuye con signo negativo (porque g^tt g^rr = −1) "
  "y la magnética con signo positivo.")
I(r'''F2 = Simplify[Sum[F[[a, b]] Fup[[a, b]], {a, 4}, {b, 4}]];
{ver[F2], chequeo["2.17", F2 - 2 (Qm^2 - Qe^2)/r^4]}''')
F("F_μν F^μν = 2F_tr F^tr + 2F_θφ F^θφ = 2(Q_m² − Q_e²)/r⁴        (2.17)")
X("El tensor energía-momento mixto T^μ_ν = (1/4π)[F^μα F_να − ¼ δ^μ_ν F²]. `Fup . Transpose[F]` es "
  "la contracción F^μα F_να.")
I(r'''TEM = Simplify[1/(4 Pi) (Fup . Transpose[F] - IdentityMatrix[4] F2/4)];
ver[MatrixForm[TEM]]''')
F("T^EM t_t = T^EM r_r = −(Q_m² + Q_e²)/(8π r⁴),    T^EM θ_θ = T^EM φ_φ = −T^EM t_t        (2.18–2.19)")
I(r'''Column[{chequeo["T^EM es diagonal", TEM - DiagonalMatrix[Diagonal[TEM]]],
  chequeo["2.18", {TEM[[1, 1]] + (Qm^2 + Qe^2)/(8 Pi r^4), TEM[[2, 2]] - TEM[[1, 1]]}],
  chequeo["2.19", {TEM[[3, 3]] + TEM[[1, 1]], TEM[[4, 4]] - TEM[[3, 3]]}],
  chequeo["traza nula (el campo de Maxwell es conforme)", Tr[TEM]]}]''')
N("Sólo aparece la combinación Q² = Q_e² + Q_m²: gravitacionalmente, una carga eléctrica y una "
  "magnética son indistinguibles. Se distinguen en el movimiento de una partícula **cargada** "
  "(Capítulo 3).")
X("Comprobaciones físicas: Maxwell en el vacío (fuera del origen), la identidad dF = 0 (fuera de la "
  "cuerda de Dirac) y la conservación ∇_μ T^μ_ν = 0 para B(r) arbitraria.")
I(r'''sqrtg = Simplify[Sqrt[-Det[g]], 0 < \[Theta] < Pi];
Column[{chequeo["Sqrt[-g] = r^2 sin\[Theta]", sqrtg - r^2 Sin[\[Theta]]],
  chequeo["2.3  \[Del]_\[Mu] F^\[Mu]\[Nu] = 0", Table[Sum[D[sqrtg Fup[[mu, nu]], x[[mu]]], {mu, 4}], {nu, 4}]],
  chequeo["dF = 0", Flatten@Table[D[F[[b, c]], x[[a]]] + D[F[[c, a]], x[[b]]] + D[F[[a, b]], x[[c]]], {a, 4}, {b, 4}, {c, 4}]],
  chequeo["\[Del]_\[Mu] T^EM \[Mu]_\[Nu] = 0", divT[TEM]]}]''')

# ======================================================================
S("4. El fluido de quintaesencia de Kiselev (sección 2.2.3)")
X("Por la sección 2, la geometría exige T^t_t = T^r_r. Siguiendo a Kiselev se define "
  "T^q t_t = T^q r_r = −ρ_q(r), es decir **p_r = −ρ_q** (tensión radial pura). Por simetría esférica "
  "T^q θ_θ = T^q φ_φ = p_θ(r). El parámetro de estado w_q se define con la **presión promedio** sobre "
  "las tres direcciones.")
F("T^q t_t = T^q r_r = −ρ_q(r)        (2.20)")
F("p_q = (p_r + 2p_θ)/3 = w_q ρ_q        (2.21)")
I(r'''solPth = Solve[(-\[Rho][r] + 2 p\[Theta])/3 == wq \[Rho][r], p\[Theta]][[1]];
{ver[solPth], chequeo["2.22  p_\[Theta] = (1 + 3w_q) \[Rho]_q/2", (p\[Theta] /. solPth) - (1 + 3 wq) \[Rho][r]/2]}''')
F("p_θ = ½ (1 + 3w_q) ρ_q        (2.22)")
X("Conservación de la energía-momento del fluido. Se calcula ∇_μ T^μ_ν para un fluido anisótropo "
  "**genérico**, diag(−ρ, p_r, p_θ, p_θ): sólo la componente radial es no trivial (es el equilibrio "
  "hidrostático, la ecuación de Tolman-Oppenheimer-Volkoff anisótropa).")
I(r'''Tq = DiagonalMatrix[{-\[Rho][r], pr[r], pth[r], pth[r]}];
consq = divT[Tq];
Column[{ver[consq[[2]] == 0], chequeo["las componentes t, \[Theta], \[Phi] son cero", consq[[{1, 3, 4}]]],
  chequeo["2.23", consq[[2]] - (pr'[r] + Bp/(2 B[r]) (\[Rho][r] + pr[r]) + 2/r (pr[r] - pth[r]))]}]''')
F("dp_r/dr + (B'/2B)(ρ_q + p_r) + (2/r)(p_r − p_θ) = 0        (2.23)")
X("Con p_r = −ρ_q, el término gravitacional B'/(2B) desaparece (porque ρ + p_r = 0) y queda una "
  "ecuación diferencial **lineal de primer orden** para ρ_q. `DSolve` la resuelve; la constante "
  "de integración C[1] es la normalización N_q.")
I(r'''eqRho = Simplify[consq[[2]] /. {pr -> Function[rr, -\[Rho][rr]], pth -> Function[rr, (1 + 3 wq) \[Rho][rr]/2]}];
solRho = DSolve[eqRho == 0, \[Rho][r], r][[1]] /. C[1] -> Nq;
{ver[eqRho == 0], ver[solRho]}''')
F("dρ_q/dr = −3(1 + w_q) ρ_q / r    ⇒    ρ_q(r) = N_q r^(−3(1+w_q))        (2.24)")
I(r'''chequeo["2.24  ley de potencias de Kiselev", PowerExpand[(\[Rho][r] /. solRho) - Nq r^(-3 (1 + wq))]]''')

# ======================================================================
S("5. La función de masa m(r) y la función lapso B(r) (sección 2.2.4)")
X("Se junta todo en la ecuación tt de Einstein: G^t_t = 8π(T^EM t_t + T^q t_t), con G^t_t = −2m'/r².")
I(r'''eq225 = Gttm == 8 Pi (-Q^2/(8 Pi r^4) - Nq r^(-3 (1 + wq)));
ver[eq225]''')
F("−2m'(r)/r² = 8π[−Q²/(8πr⁴) − ρ_q(r)] = −Q²/r⁴ − 8πN_q r^(−3(1+w_q))        (2.25)")
X("Cada sector se integra por separado. Sector **electromagnético**: la constante de integración "
  "se absorbe en la masa M.")
I(r'''mEMsol = m[r] /. DSolve[m'[r] == Q^2/(2 r^2), m[r], r][[1]];
{ver[mEMsol], chequeo["2.26  m_EM(r) = -Q^2/(2r)", (mEMsol /. C[1] -> 0) + Q^2/(2 r)]}''')
F("m'_EM(r) = Q²/(2r²)    ⇒    m_EM(r) = −Q²/(2r)        (2.26)")
X("Sector de **quintaesencia**: se toma **sin** constante aditiva, para que el fluido no "
  "renormalice la masa asintótica M (Nam 2018).")
I(r'''mqsol = m[r] /. DSolve[m'[r] == 4 Pi Nq r^(-1 - 3 wq), m[r], r][[1]];
{ver[mqsol], chequeo["2.27  m_q(r) = -4\[Pi]N_q r^(-3w_q)/(3w_q)", (mqsol /. C[1] -> 0) + 4 Pi Nq r^(-3 wq)/(3 wq)]}''')
F("m'_q(r) = 4πN_q r^(−1−3w_q)    ⇒    m_q(r) = −4πN_q r^(−3w_q)/(3w_q)        (2.27)")
X("La masa total, obtenida resolviendo 2.25 de una sola vez, con C[1] = M:")
I(r'''msol = m[r] /. DSolve[eq225, m[r], r][[1]] /. C[1] -> M;
mr = M - Q^2/(2 r) - 4 Pi Nq r^(-3 wq)/(3 wq);
Column[{ver[m[r] == msol], chequeo["2.28", msol - mr],
  chequeo["lim_{r->oo} [m(r) - m_q(r)] = M", Limit[mr - (-4 Pi Nq r^(-3 wq)/(3 wq)), r -> Infinity] - M]}]''')
F("m(r) = M − Q²/(2r) − 4πN_q r^(−3w_q)/(3w_q)        (2.28)")
X("Con B = 1 − 2m/r, y definiendo la normalización física γ_w ≡ −8πN_q/(3w_q):")
I(r'''Bgen = 1 - 2 mr/r;
regNq = Nq -> -3 wq \[Gamma]w/(8 Pi);
Bw = Simplify[Bgen /. regNq];
Column[{ver[B[r] == Expand[Bgen]], ver[B[r] == Bw],
  chequeo["2.29", Bgen - (1 - 2 M/r + Q^2/r^2 + 8 Pi Nq/(3 wq) r^(-3 wq - 1))],
  chequeo["2.30", (-8 Pi Nq/(3 wq) /. regNq) - \[Gamma]w],
  chequeo["2.31", Bw - (1 - 2 M/r + Q^2/r^2 - \[Gamma]w/r^(3 wq + 1))]}]''')
F("B(r) = 1 − 2M/r + Q²/r² + 8πN_q r^(−3w_q−1)/(3w_q)        (2.29)")
F("γ_w ≡ −8πN_q/(3w_q)    ⇔    N_q = −3w_q γ_w/(8π)        (2.30)")
F("B(r) = 1 − 2M/r + Q²/r² − γ_w / r^(3w_q+1),    ρ_q(r) = −(3w_q γ_w/8π) r^(−3(1+w_q))        (2.31)")
X("**Chequeo adicional** (no está escrito en la tesina): la ecuación θθ de Einstein "
  "G^θ_θ = 8π(T^EM θ_θ + p_θ) **no se usó** para obtener B(r), así que debe cumplirse sola. Se "
  "verifican las 16 componentes de G^μ_ν = 8π(T^EM + T^q)^μ_ν para cualquier w_q. Como B depende "
  "de Q y T^EM de Q_e, Q_m, se impone Q = √(Q_e² + Q_m²).")
I(r'''ecsEinstein = Simplify[(ein /. B -> Function[rr, Evaluate[Bw /. r -> rr]]) -
    8 Pi (TEM + DiagonalMatrix[{-1, -1, (1 + 3 wq)/2, (1 + 3 wq)/2}] Nq r^(-3 (1 + wq)) /. regNq)];
chequeo["G^\[Mu]_\[Nu] = 8\[Pi](T^EM + T^q)^\[Mu]_\[Nu]: las 16 componentes", PowerExpand[Flatten[ecsEinstein] /. Q -> Sqrt[Qe^2 + Qm^2]]]''')
X("Casos particulares de 2.31 (Kiselev 2003): w_q = −1/3 da un término constante (nube de "
  "cuerdas), w_q = −2/3 el término lineal −γr de esta tesina y w_q = −1 el término de **de Sitter** "
  "−γr² (constante cosmológica efectiva Λ = 3γ).")
I(r'''TableForm[Table[{wv, Simplify[Bw /. wq -> wv], Simplify[(-3 wq \[Gamma]w/(8 Pi) r^(-3 (1 + wq))) /. wq -> wv]}, {wv, {-1/3, -1/2, -2/3, -1}}],
  TableHeadings -> {None, {"w_q", "B(r)", "\[Rho]_q(r)"}}] // ver''')

# ======================================================================
S("6. El caso w_q = −2/3 (sección 2.2.5)")
X("Se sustituye w_q = −2/3 y se renombra γ_w → γ. Es el mismo valor que usan Benavides-Gallego "
  "et al. (2020), y la métrica que estudian Villanueva et al. (2026) para fotones (m = 0).")
I(r'''B32 = Simplify[Bw /. {wq -> -2/3, \[Gamma]w -> \[Gamma]}];
{ver[B[r] == Expand[B32]], chequeo["2.32", B32 - (1 - 2 M/r + Q^2/r^2 - \[Gamma] r)]}''')
F("B(r) = 1 − 2M/r + Q²/r² − γr        (2.32)")
X("Densidad y presiones del fluido para w_q = −2/3:")
I(r'''rhoq = Simplify[(-3 wq \[Gamma]w/(8 Pi) r^(-3 (1 + wq))) /. {wq -> -2/3, \[Gamma]w -> \[Gamma]}];
prq = -rhoq; pthq = (1 + 3 wq) rhoq/2 /. wq -> -2/3;
Column[{ver[{"\[Rho]_q" == rhoq, "p_r" == prq, "p_\[Theta]" == pthq}],
  chequeo["2.33\[Dash]2.35", {rhoq - \[Gamma]/(4 Pi r), prq + \[Gamma]/(4 Pi r), pthq + \[Gamma]/(8 Pi r)}],
  chequeo["p_r + 2p_\[Theta] = 3w_q \[Rho]_q", prq + 2 pthq - 3 (-2/3) rhoq]}]''')
F("ρ_q = γ/(4πr),    p_r = −γ/(4πr),    p_θ = −ρ_q/2 = −γ/(8πr)        (2.33–2.35)")
N("ρ_q > 0 para γ > 0, y las dos presiones son negativas (tensiones), con p_θ igual a la mitad de "
  "p_r. El fluido es **anisótropo**: la presión no es igual en todas las direcciones.")
X("La parte de quintaesencia de la masa crece como r²: por eso m(r) **no** tiende a M, sino que "
  "m(r) − m_q(r) → M.")
I(r'''mq32 = Simplify[(-4 Pi Nq r^(-3 wq)/(3 wq)) /. regNq /. {wq -> -2/3, \[Gamma]w -> \[Gamma]}];
Column[{ver["m_q" == mq32], chequeo["m_q(r) = (\[Gamma]/2) r^2", mq32 - \[Gamma] r^2/2],
  chequeo["B = 1 - 2[M + m_EM + m_q]/r reproduce 2.32", 1 - 2 (M - Q^2/(2 r) + mq32)/r - B32]}]''')

SS("Figura 2.1 — Descomposición de la función de masa")
X("Horizontes con los parámetros por defecto: las raíces positivas de r²B(r) = 0 (`NSolve` sobre "
  "los reales). `Bn` es B(r) numérica.")
I(r'''Bn[rr_] = B32 /. par /. r -> rr;
{rmV, rpV, rppV} = Sort[r /. NSolve[Numerator[Together[B32 /. par]] == 0 && r > 0, r, Reals]]''')
I(r'''{mT, mRN, mQ} = {M - Q^2/(2 r) + \[Gamma] r^2/2, M - Q^2/(2 r), \[Gamma] r^2/2} /. par;
fig21 = Plot[{mT, mRN, mQ}, {r, 0.15, 8}, Frame -> True, Axes -> False,
  PlotStyle -> {{Black, AbsoluteThickness[2]}, {cCosmo, Dashed}, {Darker@Green, DotDashed}},
  PlotRange -> {{0, 8}, {-2.2, 3.2}}, FrameLabel -> {Style["r", Italic], Style["m(r)", Italic]},
  PlotLegends -> Placed[LineLegend[{"m(r) = M + m_EM(r) + m_q(r)", "M + m_EM(r) = M \[Minus] Q\.b2/(2r)",
      "m_q(r) = (\[Gamma]/2) r\.b2   (w_q = \[Minus]2/3)"}], {0.33, 0.82}],
  Epilog -> {Gray, Dotted, Line[{{0, 1}, {8, 1}}], Text["M", {7.7, 1.2}],
    Gray, Dashed, Line[{{rmV, -2.2}, {rmV, 3.2}}], Line[{{rpV, -2.2}, {rpV, 3.2}}],
    Text[Subscript["r", "\[Minus]"], {rmV + 0.2, -1.9}], Text[Subscript["r", "+"], {rpV + 0.2, -1.9}]},
  PlotLabel -> "Descomposici\[OAcute]n de m(r)  (M = 1, Q = 0.8, \[Gamma] = 0.05)"]''')
SS("Figura 2.2 — Densidad y presiones de quintaesencia")
X("`Evaluate` fuerza a que la lista de funciones se evalúe antes de graficar, para que `Plot` "
  "reconozca tres curvas distintas y les asigne sus estilos.")
I(r'''fig22 = Plot[Evaluate[{rhoq, prq, pthq} /. par], {r, 0.3, 6}, Frame -> True, Axes -> False,
  PlotStyle -> {{cCosmo, AbsoluteThickness[2]}, {cEventos, Dashed}, {Darker@Green, DotDashed}},
  PlotRange -> {-0.03, 0.03}, FrameLabel -> {Style["r", Italic], None},
  PlotLegends -> Placed[LineLegend[{"\[Rho]_q(r) = \[Gamma]/(4\[Pi]r)", "p_r(r) = \[Minus]\[Rho]_q(r)", "p_\[Theta](r) = \[Minus]\[Rho]_q(r)/2"}], {0.8, 0.8}],
  Epilog -> {Gray, Dotted, Line[{{0, 0}, {6, 0}}]},
  PlotLabel -> "Densidad y presiones de quintaesencia (w_q = \[Minus]2/3, \[Gamma] = 0.05)"]''')

# ======================================================================
S("7. Comportamiento de B(r) (sección 2.3)")
X("B(r) combina tres términos que compiten: cerca del origen domina +Q²/r² (diverge más rápido "
  "que −2M/r), así que B → +∞ como en Reissner-Nordström. A grandes r domina −γr y B → −∞: el "
  "espacio-tiempo **no es asintóticamente plano**. Sin quintaesencia (γ = 0) se recupera B → 1.")
I(r'''Column[{chequeo["r -> 0+: B -> +oo", Limit[B32, r -> 0, Direction -> "FromAbove"] == Infinity],
  chequeo["r -> oo: B -> -oo", Limit[B32, r -> Infinity] == -Infinity],
  chequeo["\[Gamma] = 0 (Reissner-Nordstr\[ODoubleDot]m): B -> 1", Limit[B32 /. \[Gamma] -> 0, r -> Infinity] - 1],
  chequeo["r^2 B(r) = -\[Gamma] r^3 + r^2 - 2Mr + Q^2", Expand[r^2 B32] - (-\[Gamma] r^3 + r^2 - 2 M r + Q^2)]}]''')
X("Esta competencia es la razón geométrica de que B(r) = 0 pueda tener hasta **tres** raíces "
  "positivas, en vez de las dos de Reissner-Nordström: r²B(r) es una **cúbica** en r.")
SS("Figura 2.3 — Función lapso para tres valores de γ")
I(r'''Bf[rr_, mm_, qq_, gg_] := 1 - 2 mm/rr + qq^2/rr^2 - gg rr;
fig23 = Plot[{Bf[r, 1, 0.8, 0], Bf[r, 1, 0.8, 0.05], Bf[r, 1, 0.8, 0.1]}, {r, 0.05, 20},
  Frame -> True, Axes -> False, PlotRange -> {{0, 20}, {-1, 2.5}},
  PlotStyle -> {{Black, Dotted, AbsoluteThickness[2]}, {cEventos, AbsoluteThickness[2]}, {cCosmo, AbsoluteThickness[2]}},
  FrameLabel -> {Style["r", Italic], Style["B(r)", Italic]},
  PlotLegends -> Placed[LineLegend[{"(Q, \[Gamma]) = (0.8, 0)", "(0.8, 0.05)", "(0.8, 0.1)"}], {0.82, 0.8}],
  Epilog -> {Gray, Line[{{0, 0}, {20, 0}}], Black, PointSize[0.012], Point[{#, 0} & /@ {rmV, rpV, rppV}],
    Text[Subscript["r", "\[Minus]"], {rmV, -0.15}], Text[Subscript["r", "+"], {rpV + 0.2, -0.15}], Text[Subscript["r", "++"], {rppV, 0.15}]}]''')
X("La curva punteada (γ = 0) es Reissner-Nordström puro: dos horizontes y B → 1. Al activar la "
  "quintaesencia aparece una tercera raíz, el **horizonte cosmológico** r₊₊, y B cae sin cota.")

# ======================================================================
S("8. Horizontes en forma cerrada (sección 2.3.1)")
X("Los horizontes r₋ ≤ r₊ ≤ r₊₊ (Cauchy, eventos, cosmológico) son las raíces de la cúbica "
  "−γr³ + r² − 2Mr + Q² = 0. Se resuelve con el **método trigonométrico de Cardano-Viète**, en la "
  "parametrización de Cárdenas et al. (2021) y Villanueva et al. (2026), con r_γ ≡ 1/(3γ).")
SS("Paso 1: cúbica mónica en R = r/r_γ")
X("Se reemplaza r = r_γ R y se multiplica por −3/r_γ² para que el coeficiente de R³ sea 1. "
  "Después se escribe γ = 1/(3 r_γ), así todo queda en función de r_γ (`rg` en el código).")
I(r'''cub = -\[Gamma] r^3 + r^2 - 2 M r + Q^2;
cubR = Expand[Expand[(cub /. r -> RR/(3 \[Gamma])) (-3 (3 \[Gamma])^2)] /. \[Gamma] -> 1/(3 rg)]''')
I(r'''chequeo["c\[UAcute]bica m\[OAcute]nica: R^3 - 3R^2 + (6M/r_\[Gamma]) R - 3Q^2/r_\[Gamma]^2 = 0", cubR - (RR^3 - 3 RR^2 + 6 M/rg RR - 3 Q^2/rg^2)]''')
SS("Paso 2: cúbica deprimida")
X("Con R = 1 + y desaparece el término cuadrático y queda y³ + p y + q = 0, con p = −3χ² y "
  "χ² ≡ 1 − 2M/r_γ.")
I(r'''dep = Expand[cubR /. RR -> 1 + yy];
{pC, qC} = {Coefficient[dep, yy, 1], Coefficient[dep, yy, 0]};
Column[{ver[dep == 0], chequeo["sin t\[EAcute]rmino en y^2", Coefficient[dep, yy, 2]], chequeo["p = -3\[Chi]^2", pC + 3 (1 - 2 M/rg)]}]''')
SS("Paso 3: solución trigonométrica")
X("Con y = 2χ cos a, la identidad cos 3a = 4cos³a − 3cos a convierte la cúbica en "
  "2χ³ cos 3a + q = 0. Entonces cos 3a = −q/(2χ³) y las tres raíces son a = Ξ₀ − 2πk/3, con "
  "k = 0, 1, 2. Ésta es la razón de que aparezca un arccos dividido por 3.")
I(r'''chi = Sqrt[1 - 2 M/rg];
argXi = -qC/(2 chi^3);
Xi0 = ArcCos[argXi]/3;
yk[k_] := 2 chi Cos[Xi0 - 2 Pi k/3];
Column[{chequeo["y^3 + p y + q = 2\[Chi]^3 cos(3a) + q  con y = 2\[Chi] cos a", Expand[(dep /. yy -> 2 chi cc) - (2 chi^3 (4 cc^3 - 3 cc) + qC)]],
  chequeo["cada y_k es ra\[IAcute]z (k = 0, 1, 2)", Table[2 chi^3 Cos[3 (Xi0 - 2 Pi k/3)] + qC, {k, 0, 2}]],
  chequeo["2.39  argumento del arccos", argXi - (rg^2 - 3 M rg + 3 Q^2/2)/(rg^2 chi^3)]}]''')
F("χ = √(1 − 2M/r_γ),    Ξ₀ = ⅓ arccos[ (r_γ² − 3Mr_γ + 3Q²/2) / (r_γ² χ³) ]        (2.39)")
X("k = 0, 1, 2 dan R₊₊, R₊ y R₋. Para R₊ y R₋ se usa cos(Ξ₀ ∓ 2π/3) = −½cos Ξ₀ ± (√3/2) sin Ξ₀.")
I(r'''{Rpp, Rp, Rm} = {1 + yk[0], 1 + yk[1], 1 + yk[2]};
Column[{chequeo["2.36", Rpp - (1 + 2 chi Cos[Xi0])],
  chequeo["2.37", TrigExpand[Rp - (1 + Sqrt[3] chi Sin[Xi0] - chi Cos[Xi0])]],
  chequeo["2.38", TrigExpand[Rm - (1 - Sqrt[3] chi Sin[Xi0] - chi Cos[Xi0])]]}]''')
F("R₊₊ ≡ r₊₊/r_γ = 1 + 2χ cos Ξ₀        (2.36)")
F("R₊ ≡ r₊/r_γ = 1 + √3 χ sin Ξ₀ − χ cos Ξ₀        (2.37)")
F("R₋ ≡ r₋/r_γ = 1 − √3 χ sin Ξ₀ − χ cos Ξ₀        (2.38)")
SS("Valores numéricos")
X("`horCardano` evalúa la forma cerrada y `horNum` resuelve la cúbica numéricamente, para "
  "compararlas. `_?NumericQ` hace que `horNum` sólo se evalúe con argumentos numéricos.")
I(r'''horCardano[mm_, qq_, gg_] := Module[{rgv = 1/(3 gg), c, xi},
   c = Sqrt[1 - 2 mm/rgv];
   xi = ArcCos[(rgv^2 - 3 mm rgv + 3 qq^2/2)/(rgv^2 c^3)]/3;
   rgv {1 - Sqrt[3] c Sin[xi] - c Cos[xi], 1 + Sqrt[3] c Sin[xi] - c Cos[xi], 1 + 2 c Cos[xi]}];
horNum[mm_?NumericQ, qq_?NumericQ, gg_?NumericQ] := Sort@Select[xx /. NSolve[-gg xx^3 + xx^2 - 2 mm xx + qq^2 == 0, xx, Reals], Positive];
hC = N[horCardano[1, 4/5, 1/20], 15]''')
I(r'''Column[{chequeo["Cardano = NSolve (M = 1, Q = 0.8, \[Gamma] = 0.05)", Chop[hC - horNum[1, 0.8, 0.05], 10^-10]],
  chequeo["valores de la tesina: 0.397391, 1.810343, 17.792266", Chop[Round[hC, 10^-6] - {0.397391, 1.810343, 17.792266}, 10^-9]]}]''')
X("Prueba más exigente: 300 puntos (Q, γ) al azar; se guardan los que tienen tres horizontes y se "
  "compara la fórmula con la solución numérica en todos ellos.")
I(r'''muestra = Select[Table[{RandomReal[{0.05, 1.}], RandomReal[{0.005, 0.13}]}, {300}], Length[horNum[1, #[[1]], #[[2]]]] == 3 &];
chequeo["Cardano = NSolve en " <> ToString[Length[muestra]] <> " puntos aleatorios",
  Chop[Max[Abs[horCardano[1, #[[1]], #[[2]]] - horNum[1, #[[1]], #[[2]]]] & /@ muestra], 10^-8]]''')
SS("Factorización de B(r)")
X("Si r₋, r₊ y r₊₊ son las raíces, −γr³ + r² − 2Mr + Q² = −γ(r − r₋)(r − r₊)(r − r₊₊). Igualando "
  "coeficientes salen las **relaciones de Viète**, y con ellas la forma factorizada de B(r).")
I(r'''vieta = {rm + rp + rpp == 1/\[Gamma], rm rp + rm rpp + rp rpp == 2 M/\[Gamma], rm rp rpp == Q^2/\[Gamma]};
B240 = (r - rm) (r - rp) (rpp - r)/(3 (1/(3 \[Gamma])) r^2);
With[{S1 = rm + rp + rpp, e2 = rm rp + rm rpp + rp rpp, e3 = rm rp rpp}, reglaV = {\[Gamma] -> 1/S1, M -> e2/(2 S1), Q -> Sqrt[e3/S1]}];
Column[{chequeo["Vi\[EGrave]te con los valores num\[EAcute]ricos", Chop[N[(Subtract @@@ vieta) /. Thread[{rm, rp, rpp} -> hC] /. par], 10^-10]],
  chequeo["2.40 (simb\[OAcute]lico, usando Vi\[EGrave]te)", Simplify[(B32 - B240) /. reglaV, rm > 0 && rp > 0 && rpp > 0]]}]''')
F("B(r) = (r − r₋)(r − r₊)(r₊₊ − r) / (3 r_γ r²)        (2.40)")
N("La forma 2.40 muestra el **signo** de B en cada región: B > 0 para r < r₋ y para r₊ < r < r₊₊ "
  "(regiones estáticas), y B < 0 entre r₋ y r₊ y más allá de r₊₊, donde r se vuelve una coordenada "
  "temporal.")

SS("Figura 2.4 — Diagrama de encaje")
X("Se visualiza la geometría de la tajada t = const, θ = π/2, cuyo elemento de línea es "
  "dl² = dr²/B + r²dφ². Se busca una superficie de revolución z(r) en el espacio euclídeo con la "
  "misma geometría: dl² = (1 + z'²)dr² + r²dφ², de donde z'(r) = √(1/B − 1). Esto es real sólo "
  "si B < 1.")
I(r'''bmax = NMaxValue[{Bn[rr], rpV <= rr <= rppV}, rr];
{bmax, chequeo["B(r) < 1 en todo (r+, r++)", bmax < 1]}''')
X("z(r) se obtiene integrando con `NIntegrate`. z' diverge como (r − r_h)^(−1/2) en los dos "
  "horizontes, pero esa singularidad es integrable: la superficie llega con **tangente vertical** "
  "a ambos bordes. Los puntos se reparten con sin², para tener más puntos cerca de los bordes.")
I(r'''zEnc[rr_?NumericQ] := NIntegrate[Sqrt[1/Bn[s] - 1], {s, rpV, rr}];
rTab = rpV + (rppV - rpV) Sin[Subdivide[0, Pi/2, 160]]^2;
zTab = Prepend[zEnc /@ Rest[rTab], 0.];
zInt = Interpolation[Transpose[{rTab, zTab}], InterpolationOrder -> 1];
Last[zTab]''')
I(r'''perfil = ListLinePlot[{Transpose[{rTab, zTab}], Transpose[{-rTab, zTab}]},
   PlotStyle -> Directive[Black, AbsoluteThickness[2]], Frame -> True, Axes -> False, AspectRatio -> 1,
   FrameLabel -> {Style["r", Italic], Style["z(r)", Italic]},
   Epilog -> {PointSize[0.015], cEventos, Point[{{rpV, 0}, {-rpV, 0}}], cCosmo, Point[{{rppV, Last[zTab]}, {-rppV, Last[zTab]}}],
     cEventos, Text[Subscript["r", "+"], {rpV + 1.5, 1.2}], cCosmo, Text[Subscript["r", "++"], {rppV - 1.5, Last[zTab] - 1.5}]},
   PlotLabel -> "Perfil del encaje (corte meridional)", ImageSize -> 420];
superficie = RevolutionPlot3D[zInt[rr], {rr, rpV, rppV}, RevolutionAxis -> "Z", Mesh -> {8, 24},
   PlotStyle -> Opacity[0.9], ColorFunction -> "SunsetColors", AxesLabel -> {"x", "y", "z"},
   PlotLabel -> "Superficie de revoluci\[OAcute]n", ImageSize -> 420];
fig24 = GraphicsRow[{perfil, superficie}, ImageSize -> 900]''')
X("La superficie tiene forma de \"vasija\" cerrada entre r₊ (cuello) y r₊₊ (boca), que es "
  "característica de un espacio-tiempo que no es asintóticamente plano: no hay una región lejana "
  "plana a la que se acerque la superficie.")

# ======================================================================
S("9. Casos extremos: fusión de horizontes (ecs. 2.41–2.43)")
SS("Punto ultraextremal: tres horizontes iguales")
X("Los tres horizontes coinciden cuando la cúbica es un cubo perfecto: −γr³ + r² − 2Mr + Q² = "
  "−γ(r − r₀)³. Se igualan los coeficientes de cada potencia de r (`CoefficientList`).")
I(r'''solTriple = Select[Solve[CoefficientList[cub + \[Gamma] (r - r0)^3, r] == 0, {r0, \[Gamma], Q}], Simplify[(Q /. #) > 0] &]''')
I(r'''Column[{chequeo["2.41  Q_1 = 2\[Sqrt]3 M/3", (Q /. solTriple[[1]]) - 2 Sqrt[3] M/3],
  chequeo["2.42  \[Gamma]_1 = 1/(6M)", (\[Gamma] /. solTriple[[1]]) - 1/(6 M)],
  chequeo["r- = r+ = r++ = 2M", (r0 /. solTriple[[1]]) - 2 M],
  ver[Factor[cub /. solTriple[[1]]]]}]''')
F("Q₁ = 2√3 M/3 ≈ 1.155 M,    γ₁ = 1/(6M),    r₋ = r₊ = r₊₊ = 2M        (2.41–2.42)")
SS("Raíz doble: el discriminante")
X("Dos raíces coinciden cuando se anula el **discriminante** de la cúbica. Resolviendo Δ = 0 para "
  "γ salen dos ramas. `Solve` devuelve cada una con su condición de validez (`ConditionalExpression`).")
I(r'''disc = Factor[Discriminant[cub, r]]''')
I(r'''solG = Solve[disc == 0, \[Gamma]]''')
X("La rama con signo + da la fusión r₊ = r₊₊ (ec. 2.43). La rama con signo − sólo existe para "
  "M < Q < 2M/√3 y da la fusión r₋ = r₊ (agujero negro extremal). Las dos se unen en el punto "
  "ultraextremal.")
I(r'''g2[qq_, s_] := 2/(27 qq^4) (9 M qq^2 - 8 M^3 + s (4 M^2 - 3 qq^2)^(3/2));
Column[{ver[Subscript["\[Gamma]", 2] == g2[Q, 1]],
  chequeo["2.43: \[Gamma]_2 (signo +) anula el discriminante", Simplify[disc /. \[Gamma] -> g2[Q, 1], 0 < Q < 2 M/Sqrt[3]]],
  chequeo["la rama de signo - tambi\[EAcute]n (r- = r+)", Simplify[disc /. \[Gamma] -> g2[Q, -1], 0 < Q < 2 M/Sqrt[3]]],
  chequeo["las dos ramas se unen en (Q_1, \[Gamma]_1)", {g2[2 M/Sqrt[3], 1] - 1/(6 M), g2[2 M/Sqrt[3], -1] - 1/(6 M)}]}]''')
F("γ₂ = (2/27Q⁴) [ 9MQ² − 8M³ + (4M² − 3Q²)^(3/2) ]        (2.43)")
X("Valores críticos de la Fig. 2.5: con Q = 0.8 se funden r₊ y r₊₊ en γ₂ ≈ 0.137, y con γ = 0.05 "
  "se funden r₋ y r₊ en Q_c ≈ 1.028.")
I(r'''g2v = N[g2[4/5, 1] /. M -> 1];
QcV = Q /. FindRoot[(g2[Q, -1] /. M -> 1) == 1/20, {Q, 1.02}];
{g2v, horNum[1, 0.8, g2v - 10^-9], QcV, horNum[1, QcV - 10^-9, 0.05]}''')
SS("Figura 2.5 — Horizontes en función de γ y de Q")
X("`ramas` asigna cada raíz a su color. Con tres raíces son {r₋, r₊, r₊₊}; con una sola, ésta es "
  "la que sobrevive a la fusión: r₋ al variar γ y r₊₊ al variar Q. `Missing[]` marca los huecos, "
  "que `DeleteCases` quita antes de graficar.")
I(r'''ramas[lista_, sobrevive_] := Switch[Length[lista], 3, lista, 1,
   ReplacePart[{Missing[], Missing[], Missing[]}, sobrevive -> First[lista]], _, {Missing[], Missing[], Missing[]}];
datosG = Table[Prepend[ramas[horNum[1, 0.8, gg], 1], gg], {gg, 0.002, 0.16, 0.0005}];
datosQ = Table[Prepend[ramas[horNum[1, qq, 0.05], 3], qq], {qq, 0.005, 1.15, 0.0025}];''')
I(r'''panel[datos_, lbl_, pto_] := ListLinePlot[Table[DeleteCases[datos[[All, {1, k + 1}]], {_, _Missing}], {k, 3}],
   PlotStyle -> {{cCauchy, AbsoluteThickness[2]}, {cEventos, AbsoluteThickness[2]}, {cCosmo, AbsoluteThickness[2]}},
   Frame -> True, Axes -> False, PlotRange -> {All, {0, 20}}, FrameLabel -> {lbl, Style["r", Italic]},
   PlotLegends -> {Subscript["r", "\[Minus]"], Subscript["r", "+"], Subscript["r", "++"]},
   Epilog -> {Black, PointSize[0.015], Point[pto]}, ImageSize -> 440];
fig25 = GraphicsRow[{
   panel[datosG, "\[Gamma]   (Q = 0.8)", {g2v, Mean[Take[horNum[1, 0.8, g2v - 10^-9], -2]]}],
   panel[datosQ, "Q   (\[Gamma] = 0.05)", {QcV, Mean[Take[horNum[1, QcV - 10^-9, 0.05], 2]]}]}, ImageSize -> 920]''')
SS("Figura 2.6 — Estructura de horizontes en el espacio (γ, Q)")
X("Cada hoja se dibuja con la forma de Cardano (2.36–2.38). Sólo está definida donde el argumento "
  "del arccos está en [−1, 1], que es exactamente la región con tres horizontes reales "
  "(`RegionFunction`). `ClippingStyle -> None` evita la \"tapa\" gris donde r₊₊ sale del rango "
  "graficado.")
I(r'''argOK[qq_, gg_] := With[{rgv = 1/(3 gg)}, gg < 1/6 && Abs[(rgv^2 - 3 rgv + 3 qq^2/2)/(rgv^2 (1 - 2/rgv)^(3/2))] <= 1];
hoja[k_, col_] := Plot3D[horCardano[1, qq, gg][[k]], {gg, 0.002, 0.17}, {qq, 0.001, 1.2},
   RegionFunction -> Function[{gg, qq, z}, argOK[qq, gg]], PlotRange -> {0, 22}, ClippingStyle -> None,
   PlotStyle -> Directive[col, Opacity[0.65]], Mesh -> None, PlotPoints -> 40, MaxRecursion -> 2];''')
X("Las curvas de fusión: sobre γ₂(Q) con signo + se funden r₊ y r₊₊ (línea continua), y con signo "
  "− se funden r₋ y r₊ (segmentada). `dobleR` calcula el radio de la raíz doble.")
I(r'''dobleR[qq_?NumericQ, s_] := Module[{z = Sort@Re[xx /. NSolve[-(g2[qq, s] /. M -> 1) xx^3 + xx^2 - 2 xx + qq^2 == 0, xx]]},
   If[s == 1, Mean[Take[z, -2]], Mean[Take[z, 2]]]];
curvaPlus = ParametricPlot3D[{g2[qq, 1] /. M -> 1, qq, dobleR[qq, 1]}, {qq, 0.35, 2/Sqrt[3] - 10^-4},
   PlotStyle -> Directive[Black, AbsoluteThickness[3]], PlotPoints -> 40];
curvaMinus = ParametricPlot3D[{g2[qq, -1] /. M -> 1, qq, dobleR[qq, -1]}, {qq, 1.0005, 2/Sqrt[3] - 10^-4},
   PlotStyle -> Directive[Black, Dashed, AbsoluteThickness[3]], PlotPoints -> 30];''')
I(r'''fig26 = Show[hoja[1, cCauchy], hoja[2, cEventos], hoja[3, cCosmo], curvaPlus, curvaMinus,
  Graphics3D[{Black, Text[Style["\[FivePointedStar]", 24], {1/6, 2/Sqrt[3], 2}]}],
  PlotRange -> {{0, 0.17}, {0, 1.2}, {0, 22}}, BoxRatios -> {1, 1, 0.8},
  AxesLabel -> {"\[Gamma]", "Q", "r"}, ViewPoint -> {2.2, -2.4, 1.4}, ImageSize -> 650,
  PlotLabel -> "Horizontes r\[Minus] (verde), r+ (rojo), r++ (azul);  M = 1"]''')
X("Fuera de la región limitada por las dos curvas, B(r) no tiene tres raíces positivas y la "
  "configuración deja de describir un agujero negro con horizonte cosmológico. La estrella ★ marca "
  "el punto ultraextremal (γ, Q) = (1/6M, 2M/√3), donde r₋ = r₊ = r₊₊ = 2M.")

# ======================================================================
S("10. Resumen")
I(r'''Grid[Prepend[{Style[#1, Gray], Style[ver[#2], 15]} & @@@ {
    {"2.4", "ds\.b2" == -B[r] "dt\.b2" + "dr\.b2"/B[r] + r^2 ("d\[Theta]\.b2" + Sin[\[Theta]]^2 "d\[Phi]\.b2")},
    {"2.12", Subsuperscript["G", t, t] == ein[[1, 1]] == Gttm},
    {"2.13", Subsuperscript["G", \[Theta], \[Theta]] == ein[[3, 3]]},
    {"2.17", "F_\[Mu]\[Nu]F^\[Mu]\[Nu]" == F2},
    {"2.18\[Dash]2.19", Subsuperscript["T", "\[Nu]", "\[Mu]"] == Diagonal[TEM]},
    {"2.24", "\[Rho]_q" == Nq r^(-3 (1 + wq))},
    {"2.28", m[r] == mr},
    {"2.31", B[r] == Bw},
    {"2.32", B[r] == Expand[B32]},
    {"2.33\[Dash]2.35", {"\[Rho]_q", "p_r", "p_\[Theta]"} == {rhoq, prq, pthq}},
    {"2.39", Subscript["\[CapitalXi]", 0] == (Xi0 /. rg -> Subscript["r", "\[Gamma]"])},
    {"2.40", B[r] == (r - Subscript["r", "\[Minus]"]) (r - Subscript["r", "+"]) (Subscript["r", "++"] - r)/(3 Subscript["r", "\[Gamma]"] r^2)},
    {"2.41\[Dash]2.42", {Subscript["Q", 1] == 2 Sqrt[3] M/3, Subscript["\[Gamma]", 1] == 1/(6 M)}},
    {"2.43", Subscript["\[Gamma]", 2] == g2[Q, 1]}},
   {Style["Ec.", Bold], Style["Resultado obtenido", Bold]}],
 Alignment -> Left, Frame -> All, FrameStyle -> LightGray, Spacings -> {2, 1}]''')
X("**Conclusión:** se reprodujeron desde primeros principios todas las ecuaciones del Capítulo 2 "
  "(2.1–2.43) y los valores de las figuras: r₋ = 0.397391, r₊ = 1.810343, r₊₊ = 17.792266 "
  "(M = 1, Q = 0.8, γ = 0.05); γ₂(Q = 0.8) ≈ 0.137 (fusión r₊ = r₊₊), Q_c(γ = 0.05) ≈ 1.028 "
  "(fusión r₋ = r₊) y el punto ultraextremal (Q, γ) = (2M/√3, 1/(6M)) con r = 2M. Resultado "
  "adicional que no está explícito en el texto: la ecuación θθ de Einstein se satisface sola, así "
  "que B(r) resuelve las **cuatro** ecuaciones de campo, no sólo la tt.")

nb.escribir(AQUI / "Capitulo2_Completo.nb")
