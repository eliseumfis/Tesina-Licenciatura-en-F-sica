#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Radiacion_Completo.nb: cuaderno comentado (estilo "Clase 1A comentada", como los
CapituloN_Completo.nb) de la Idea radiacion: fuerza de Landau-Lifshitz + termino de Ricci en el
agujero negro RN + quintaesencia, orbitas circulares, perdidas, tiempo de inspiral y orbita integrada.
Verificado antes en ../python/verificacion_radiacion.py. Usa ../../wolfram/nbgen.py."""
import pathlib
import sys

AQUI = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parent.parent / "wolfram"))
from nbgen import Cuaderno  # noqa: E402

nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Idea radiación — reacción de radiación de una carga en el agujero negro diónico con quintaesencia")
ST("Cuaderno comentado · Respaldo de latex/radiacion.tex (ecs. R.1–R.35) y de las figuras "
   "fig_rad_inspiral, fig_rad_flujos y fig_rad_tiempos")
X("Pregunta: una partícula cargada que orbita el agujero negro está **acelerada** por la fuerza de "
  "Coulomb (y, vista desde lejos, también por la gravedad), así que **radia**. La radiación se lleva "
  "energía y momento angular y la órbita circular decae lentamente hacia la ISCO. Este cuaderno "
  "construye la fuerza de autointeracción local en la reducción de **Landau–Lifshitz**, la evalúa en "
  "órbitas circulares ecuatoriales (Q_m = 0, A_t = −Q/r) y calcula pérdidas, tasa de decaimiento y "
  "tiempo de inspiral.")
X("Unidades: G = c = 1, m = 1 (q es la carga **específica**), M = 1 en los ejemplos. Toda la "
  "autofuerza es proporcional a **ε = q²(m/M)** = q_fís²/(mM), que para un protón o un electrón "
  "alrededor de un agujero negro estelar vale 10⁻²² a 10⁻¹⁹. Las mismas identidades se verificaron "
  "antes en Python (python/verificacion_radiacion.py: 26 chequeos, 0 fallas).")

# ======================================================================
S("0. Preparación")
I(r'''ClearAll["Global`*"]''')
I(r'''$Assumptions = {r > 0, M > 0, Q > 0, \[Gamma] >= 0, J > 0, U > 0, eps > 0, k \[Element] Reals, q \[Element] Reals};''')
I(r'''chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]''')
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 560};
SetOptions[#, Sequence @@ estilo, GridLines -> None] & /@ {Plot, ListPlot, ListLinePlot, ParametricPlot, LogPlot, LogLinearPlot, LogLogPlot};
azul = RGBColor[0.12, 0.35, 0.65]; rojo = RGBColor[0.75, 0.22, 0.17]; verde = RGBColor[0.18, 0.55, 0.34];''')
N("Convenciones del cuaderno: signatura (−,+,+,+), u·u = −1, A_t = −Q/r (la de la tesina, Caps. 3, "
  "6, 7 y Ap. C), energía conservada E = −u_t − qA_t = B u^t + qQ/r. La energía se llama `En` y "
  "la intensidad de la autofuerza `eps`, porque `E` es el número de Euler.")

# ======================================================================
S("1. Geometría: Christoffel y Ricci (ecs. R.12–R.14)")
X("Métrica de la tesina con Q_m = 0: ds² = −B dt² + dr²/B + r² dΩ², con "
  "B(r) = 1 − 2M/r + Q²/r² − γr (Kiselev, w = −2/3). Los símbolos de Christoffel se calculan "
  "con la definición Γ^a_bc = ½ g^ad (∂_c g_db + ∂_b g_dc − ∂_d g_bc):")
I(r'''coords = {t, r, \[Theta], \[Phi]};
Bf[y_] := 1 - 2 M/y + Q^2/y^2 - \[Gamma] y;
g = DiagonalMatrix[{-Bf[r], 1/Bf[r], r^2, r^2 Sin[\[Theta]]^2}]; gi = Inverse[g];
Gam = Table[Simplify[1/2 Sum[gi[[a, d]] (D[g[[d, b]], coords[[c]]] + D[g[[d, c]], coords[[b]]] - D[g[[b, c]], coords[[d]]]), {d, 4}]], {a, 4}, {b, 4}, {c, 4}];
{Gam[[1, 1, 2]], Gam[[2, 1, 1]], Gam[[2, 4, 4]] /. \[Theta] -> Pi/2, Gam[[4, 2, 4]]}''')
X("El resultado son Γ^t_tr = B'/(2B), Γ^r_tt = BB'/2, Γ^r_φφ = −rB y Γ^φ_rφ = 1/r. Son los que "
  "entran en ∇F.")
X("Tensor de Ricci, R_bd = ∂_a Γ^a_bd − ∂_d Γ^a_ba + Γ^a_ae Γ^e_bd − Γ^a_de Γ^e_ba, en forma mixta R^a_b:")
I(r'''Ric = Table[Simplify[Sum[D[Gam[[a, b, d]], coords[[a]]] - D[Gam[[a, b, a]], coords[[d]]] + Sum[Gam[[a, a, e]] Gam[[e, b, d]] - Gam[[a, d, e]] Gam[[e, b, a]], {e, 4}], {a, 4}]], {b, 4}, {d, 4}];
Rmix = Simplify[gi . Ric];
Diagonal[Rmix] // Simplify''')
I(r'''chequeo["R.14  R^t_t = R^r_r = -Q^2/r^4 + \[Gamma]/r,  R^\[Theta]_\[Theta] = R^\[Phi]_\[Phi] = Q^2/r^4 + 2\[Gamma]/r",
  Diagonal[Rmix] - {-Q^2/r^4 + \[Gamma]/r, -Q^2/r^4 + \[Gamma]/r, Q^2/r^4 + 2 \[Gamma]/r, Q^2/r^4 + 2 \[Gamma]/r}]''')
F("R^t_t = R^r_r = −Q²/r⁴ + γ/r,     R^θ_θ = R^φ_φ = Q²/r⁴ + 2γ/r        (R.14)")
N("La parte de Maxwell (±Q²/r⁴) tiene traza nula; la de la quintaesencia da R = 6γ/r. El término "
  "de Ricci de la autofuerza sólo ve la **diferencia** R^φ_φ − R^t_t = 2Q²/r⁴ + γ/r: es la "
  "anisotropía del fondo, porque un fondo con R_ab ∝ g_ab (por ejemplo de Sitter) no aporta nada.")

# ======================================================================
S("2. Campo de Coulomb y sus derivadas covariantes (ecs. R.15–R.16)")
I(r'''Avec = {-Q/r, 0, 0, 0};
Fdn = Table[D[Avec[[b]], coords[[a]]] - D[Avec[[a]], coords[[b]]], {a, 4}, {b, 4}];
Fmix = Simplify[gi . Fdn];
{Fmix[[2, 1]], Fmix[[1, 2]]}''')
F("F_rt = Q/r²,   F^r_t = BQ/r²,   F^t_r = Q/(Br²)        (R.15)")
X("Derivada covariante de un tensor mixto: ∇_l F^a_b = ∂_l F^a_b + Γ^a_lc F^c_b − Γ^c_lb F^a_c. "
  "Con una velocidad ecuatorial genérica u = (u^t, u^r, 0, u^φ) se arman los tres vectores que "
  "necesita la fuerza: T1 = (∇_l F^a_b) u^b u^l, (Fu)^a = F^a_b u^b y (FFu)^a = F^a_b F^b_c u^c.")
I(r'''dF[l_, a_, b_] := D[Fmix[[a, b]], coords[[l]]] + Sum[Gam[[a, l, c]] Fmix[[c, b]] - Gam[[c, l, b]] Fmix[[a, c]], {c, 4}];
uvec = {ut, ur, 0, uph}; ecu = \[Theta] -> Pi/2; gq = g /. ecu;
T1 = Table[Simplify[Sum[dF[l, a, b] uvec[[b]] uvec[[l]], {l, 4}, {b, 4}] /. ecu], {a, 4}];
Fu = Simplify[(Fmix /. ecu) . uvec]; FFu = Simplify[(Fmix /. ecu) . Fu]; Fu2 = Simplify[Fu . gq . Fu];
{T1, FFu} // Simplify''')
I(r'''chequeo["R.16  T1 = (Q u_\[Phi]^2/r - 2Q u_r^2/(r^3 B), -2QB u^r u^t/r^3, 0, QB u^t u^\[Phi]/r^3)",
  T1 - {Q uph^2/r - 2 Q ur^2/(r^3 Bf[r]), -2 Q Bf[r] ur ut/r^3, 0, Q Bf[r] ut uph/r^3}]''')
F("(∇_l F^a_b) u^b u^l = ( Qu_φ²/r − 2Q(u^r)²/(r³B),  −2QB u^r u^t/r³,  0,  QB u^t u^φ/r³ )        (R.16)")

# ======================================================================
S("3. Fuerza de Landau–Lifshitz y término de Ricci (ecs. R.8–R.11)")
X("Ecuación de DeWitt–Brehme–Hobbs (por unidad de masa, ε = q²m/M en unidades de M):")
F("a^μ = qF^μ_ν u^ν + εM [ (2/3) h^μ_ν Da^ν/dτ + (1/3) h^μ_ν R^ν_λ u^λ ] + f^μ_cola,    h^μ_ν = δ^μ_ν + u^μ u_ν        (R.8)")
X("La reducción de **Landau–Lifshitz** reemplaza la a del término de Abraham–Lorentz–Dirac por la "
  "aceleración de Lorentz a = qFu. Derivando, Da/dτ = q(∇F)uu + q²FFu, y proyectando con h "
  "(u·FFu = −(Fu)² porque F es antisimétrica):")
F("f^μ_LL = εM (2/3) [ q (∇_λ F^μ_ν) u^ν u^λ + q² ( F^μ_ν F^ν_λ u^λ − (F_νλ u^λ)(F^ν_κ u^κ) u^μ ) ]        (R.10)")
F("f^μ_Ric = εM (1/3) [ R^μ_ν u^ν + (u·R·u) u^μ ]        (R.11)")
I(r'''Ru = Simplify[(Rmix /. ecu) . uvec]; uRu = Simplify[uvec . gq . Ru];
fLL = Simplify[eps M (2/3 q T1 + 2/3 q^2 (FFu - Fu2 uvec))];
fRic = Simplify[eps M/3 (Ru + uRu uvec)];''')
X("Comprobación clave: ambas fuerzas son **ortogonales a u** si u está normalizada (u·u = −1), así "
  "que conservan la masa en reposo. Se despeja u^t de la normalización:")
I(r'''utn = Sqrt[(1 + ur^2/Bf[r] + r^2 uph^2)/Bf[r]];
{chequeo["u\[CenterDot]f_LL = 0", (uvec . gq . fLL) /. ut -> utn], chequeo["u\[CenterDot]f_Ric = 0", (uvec . gq . fRic) /. ut -> utn]}''')
N("Error que conviene evitar: con signatura (−,+,+,+) el término cuadrático es FFu **menos** (Fu)²u. "
  "Con (+,−,−,−), como en Landau–Lifshitz §76, aparece con signo más porque ahí (Fu)² < 0. El "
  "chequeo de ortogonalidad detecta el signo equivocado de inmediato: en la primera versión del "
  "script de Python daba u·f = 2k²B(u^t)²J²/r⁶ ≠ 0.")

# ======================================================================
S("4. Órbita circular ecuatorial (ecs. R.17–R.22)")
X("En una órbita circular u^r = 0, u^φ = J/r² y B(u^t)² = 1 + J²/r². Con k = qQ:")
I(r'''circ = {ur -> 0, uph -> J/r^2, q -> k/Q, ut -> Sqrt[(1 + J^2/r^2)/Bf[r]]};
uU = U -> Sqrt[(1 + J^2/r^2)/Bf[r]];
{chequeo["R.17  f^t_LL = (2/3)\[Epsilon]M kJ^2/r^5 (1 - kU/r),  f^r_LL = 0,  f^\[Phi]_LL = (2/3)\[Epsilon]M kBUJ/r^5 (1 - kU/r)",
   (fLL /. circ) - (2/3 eps M k {J^2/r^5 (1 - k U/r), 0, 0, Bf[r] U J/r^5 (1 - k U/r)} /. uU)],
 chequeo["R.21  f_Ric = (\[Epsilon]M/3)(2Q^2/r^4 + \[Gamma]/r) (UJ^2/r^2, 0, 0, BU^2 J/r^2)",
   (fRic /. circ) - (eps M/3 (2 Q^2/r^4 + \[Gamma]/r) {U J^2/r^2, 0, 0, J/r^2 Bf[r] U^2} /. uU)]}''')
F("f^t_LL = (2/3)εM (kJ²/r⁵)(1 − kU/r),   f^r_LL = 0,   f^φ_LL = (2/3)εM (kBUJ/r⁵)(1 − kU/r),   U ≡ u^t        (R.17–R.19)")
X("**f^r = 0**: en una órbita circular la fuerza LL es puramente **disipativa** y no desplaza el radio "
  "de equilibrio. Como t y φ son coordenadas de Killing y A_t no depende de t, se tiene "
  "dE/dτ = −f_t = B f^t y dJ/dτ = f_φ = r² f^φ:")
F("dE/dτ|_LL = (2/3) ε k B J²/r⁵ (1 − k u^t/r)        (R.20)")
F("dE/dτ|_Ric = (1/3) ε (J²/r²)(2Q²/r⁴ + γ/r) B u^t  > 0        (R.22)")
X("Y de f ⊥ u con u^r = 0 sale f_t = −Ω f_φ, o sea **dE = Ω dJ**: justo la relación que cumple la "
  "secuencia de órbitas circulares (dE_c/dJ_c = Ω_φ, de derivar R(r) = 0). Por eso una órbita "
  "circular sigue siendo circular mientras decae (régimen adiabático).")
I(r'''Om = (J/r^2)/U;
chequeo["dE/d\[Tau] = \[CapitalOmega] dJ/d\[Tau]  (u\[CenterDot]f = 0 con u^r = 0)", (Bf[r] fLL[[1]] - Om r^2 fLL[[4]]) /. circ /. uU /. U -> Sqrt[(1 + J^2/r^2)/Bf[r]]]''')

SS("Límite plano: fórmula de Liénard exacta")
X("Con M = Q_métrica = γ = 0 (B = 1) y Coulomb atractivo (k < 0), la órbita circular plana cumple "
  "J² = −kUr y U² = 1 + J²/r². La pérdida LL en tiempo t coincide **exactamente** con Liénard, "
  "−dE/dt = (2/3)ε a·a con a·a = k²U²/r⁴ (para movimiento circular el término de Schott se anula):")
I(r'''dEdtPlano = 2/3 k J^2/r^5 (1 - k U/r)/U /. J -> Sqrt[-k U r];
chequeo["L\[IAcute]mite plano = Li\[EAcute]nard", Simplify[(dEdtPlano + 2/3 k^2 U^2/r^4) /. k -> -(U^2 - 1) r/U, U > 1]]''')

# ======================================================================
S("5. Secuencia de órbitas circulares e ISCO")
X("Igual que en el Cap. 8 y en la Parte observacional: w = √(1 + J²/r²) es la raíz de "
  "a w² + β w + c = 0, con a = B' − 2B/r, β = −2k√B/r² y c = 2B/r. Entonces E = √B w + k/r y "
  "u^t = w/√B. La estabilidad se lee de R''(r) (ec. 8.5); la ISCO es donde R'' = 0.")
I(r'''circular[rr_?NumericQ, kk_, Qh_, G_] := Module[{B = 1 - 2/rr + Qh^2/rr^2 - G rr, dB = 2/rr^2 - 2 Qh^2/rr^3 - G, a, be, c, w, Jv},
   a = dB - 2 B/rr; be = -2 kk Sqrt[B]/rr^2; c = 2 B/rr; w = (-be - Sqrt[be^2 - 4 a c])/(2 a); Jv = rr Sqrt[w^2 - 1];
   {Sqrt[B] w + kk/rr, Jv, w/Sqrt[B], Jv/rr^2, Jv/rr^2/(w/Sqrt[B])}];
R2f[rr_?NumericQ, kk_, Qh_, G_] := Module[{c = circular[rr, kk, Qh, G]},
   2 (2 - 2 c[[1]] kk + G c[[2]]^2)/rr^3 + 6 (kk^2 - c[[2]]^2 - Qh^2)/rr^4 + 24 c[[2]]^2/rr^5 - 20 Qh^2 c[[2]]^2/rr^6];
isco[kk_, Qh_, G_] := rr /. FindRoot[R2f[rr, kk, Qh, G] == 0, {rr, 5.8, 7.2}];
circular[724/100, -146/100, 0, 0] // N''')
I(r'''{isco[0, 0, 0], isco[-146/100, 0, 0], isco[-146/100, 3/10, 1/1000], isco[15/100, 3/10, 1/1000]} // N[#, 10] &''')
X("Python dio r_ISCO = 6, 6.436460, 6.393481 y 5.999909: con k < 0 la atracción de Coulomb se suma "
  "a la gravedad y la ISCO se mueve **hacia afuera**.")
I(r'''chequeo["ISCO como en Python", Abs[N[{isco[0, 0, 0], isco[-146/100, 0, 0], isco[-146/100, 3/10, 1/1000]}] - {6, 6.436459901732279, 6.393480777173965}] < 10^-8 // AllTrue[#, TrueQ] &]''')

# ======================================================================
S("6. Pérdidas, decaimiento y tiempo de inspiral (ecs. R.23–R.32)")
X("Pérdidas en tiempo coordenado t (= tiempo de un observador lejano), por unidad de ε:")
I(r'''Bn[rr_, Qh_, G_] := 1 - 2/rr + Qh^2/rr^2 - G rr;
dEdtLL[rr_?NumericQ, kk_, Qh_, G_] := Module[{c = circular[rr, kk, Qh, G]}, 2/3 kk Bn[rr, Qh, G] c[[2]]^2/rr^5 (1 - kk c[[3]]/rr)/c[[3]]];
dEdtRic[rr_?NumericQ, kk_, Qh_, G_] := Module[{c = circular[rr, kk, Qh, G]}, 1/3 c[[2]]^2/rr^2 (2 Qh^2/rr^4 + G/rr) Bn[rr, Qh, G]];
dEdtDip[rr_?NumericQ, kk_, Qh_, G_] := -2/3 circular[rr, kk, Qh, G][[5]]^4 rr^2;
dEcdr[rr_?NumericQ, kk_, Qh_, G_] := With[{h = 10^-6 Max[1, rr]}, (circular[rr + h, kk, Qh, G][[1]] - circular[rr - h, kk, Qh, G][[1]])/(2 h)];
{dEdtLL[7.24, -1.46, 0, 0], dEdtDip[7.24, -1.46, 0, 0], dEdtLL[9.16, -1.46, 0.3, 0.001] + dEdtRic[9.16, -1.46, 0.3, 0.001]}''')
X("(Python: −9.83703·10⁻⁴, −9.50977·10⁻⁴, −3.41517·10⁻⁴.) La estimación **dipolar** "
  "−dE/dt = (2/3)ε Ω⁴r² es la de Larmor con la aceleración coordenada Ω²r. Incluye la gravedad, que "
  "en la autofuerza entra por la **cola** (DeWitt & DeWitt 1964).")
SS("Fracción local en campo débil (ec. R.30)")
X("Para r ≫ M, Ω² ≈ (M − k)/r³ y la aceleración newtoniana total es a_N = −(M − k)/r². El término "
  "LL sólo «ve» la parte de Coulomb k/r², y su potencia es (2/3)ε a_N·a_EM. El cociente es entonces:")
F("Ė_LL / Ė_dip  →  k/(k − M)    (r → ∞)        (R.30)")
I(r'''Table[{kk, dEdtLL[10.^5, kk, 0, 0]/dEdtDip[10.^5, kk, 0, 0], kk/(kk - 1.)}, {kk, {-5, -1.46, -0.3, 0.4}}] // TableForm''')
N("Interpretación: con 0 < k < M (carga repelida, órbita sostenida por la gravedad) el término "
  "local LL **le da energía** a la partícula; la cola lo compensa con creces. Con k = −1.46 (QPOs), "
  "el término local es el 59 % del flujo y la cola el 41 %. Con |k| ≫ M domina LL.")
SS("Decaimiento del radio y tiempo hasta la ISCO")
F("dr/dt = (dE/dt)/(dE_c/dr),     T_ISCO = ∫_{r_ISCO}^{r₀} (dE_c/dr) / |dE/dt| dr        (R.31–R.32)")
X("La integral converge en la ISCO: ahí dE_c/dr → 0 (la órbita circular marginal).")
I(r'''Tinsp[r0_, kk_, Qh_, G_, ep_, dEdt_] := Module[{ri = isco[kk, Qh, G]},
   NIntegrate[-dEcdr[x, kk, Qh, G]/(ep dEdt[x, kk, Qh, G]), {x, ri, r0}, PrecisionGoal -> 8]];
{Tinsp[9, -1.46, 0.3, 0.001, 2 10^-3, dEdtLL], Tinsp[7.24, -1.46, 0, 0, 1, dEdtDip], Tinsp[7.24, -1.46, 0, 0, 1, dEdtLL]}''')
X("(Python: 11935.28, 2.456585 y 2.302433.) En campo débil, con E_c ≈ −(M − k)/(2r):")
F("T_dip ≈ (r₀³ − r_ISCO³) / [4ε(M − k)],     T_LL ≈ (r₀³ − r_ISCO³) / [4ε(−k)]        (R.33–R.34)")
I(r'''With[{kk = -1.46, r1 = 2000., r2 = 3000.},
 {NIntegrate[-dEcdr[x, kk, 0, 0]/dEdtDip[x, kk, 0, 0], {x, r1, r2}]/((r2^3 - r1^3)/(4 (1 - kk))),
  NIntegrate[-dEcdr[x, kk, 0, 0]/dEdtLL[x, kk, 0, 0], {x, r1, r2}]/((r2^3 - r1^3)/(4 (-kk)))}]''')

# ======================================================================
S("7. Órbita integrada con radiación (Fig. fig_rad_inspiral)")
X("Se integra la ecuación completa a^μ = −Γ^μ_αβ u^α u^β + qF^μ_ν u^ν + f^μ_LL en tiempo propio, con "
  "un ε **exagerado** (0.02) para que el inspiral dure unas 20 vueltas. Parámetros: k = −1.46, Q = 0.3, "
  "γ = 0.001, r₀ = 10. Condición inicial: órbita circular exacta.")
I(r'''par = {M -> 1, Q -> 3/10, \[Gamma] -> 1/1000, q -> -146/100/(3/10), eps -> 2/100};
acc = Table[-Sum[Gam[[a, b, c]] uvec[[b]] uvec[[c]], {b, 4}, {c, 4}] + q Fu[[a]] + fLL[[a]], {a, {1, 2, 4}}] /. ecu /. par;
reemp = {r -> rf[\[Tau]], ut -> utf[\[Tau]], ur -> urf[\[Tau]], uph -> upf[\[Tau]]};
c0 = circular[10, -146/100, 3/10, 1/1000] // N; rmas = 1.957864790;
solI = NDSolve[{tf'[\[Tau]] == utf[\[Tau]], rf'[\[Tau]] == urf[\[Tau]], pf'[\[Tau]] == upf[\[Tau]],
    utf'[\[Tau]] == (acc[[1]] /. reemp), urf'[\[Tau]] == (acc[[2]] /. reemp), upf'[\[Tau]] == (acc[[3]] /. reemp),
    tf[0] == 0, rf[0] == 10, pf[0] == 0, utf[0] == c0[[3]], urf[0] == 0, upf[0] == c0[[4]],
    WhenEvent[rf[\[Tau]] < 1.02 rmas, "StopIntegration"]},
   {tf, rf, pf, utf, urf, upf}, {\[Tau], 0, 10^5}, MaxSteps -> Infinity, PrecisionGoal -> 10, AccuracyGoal -> 12];
tauF = (rf /. First[solI])["Domain"][[1, 2]]''')
I(r'''riI = isco[-146/100, 3/10, 1/1000];
tCruce = tf[\[Tau]] /. solI[[1]] /. FindRoot[(rf[\[Tau]] /. solI[[1]]) == riI, {\[Tau], 0.9 tauF, 0, tauF}];
{tCruce, Tinsp[10, -1.46, 0.3, 0.001, 0.02, dEdtLL]}''')
X("(Python: la órbita cruza la ISCO en t = 2389.1; la predicción adiabática es 2340.6. La diferencia "
  "de 2 % es la transición de la ISCO a la caída, que con ε = 0.02 no es despreciable.)")
I(r'''orbita = ParametricPlot[Evaluate[{rf[\[Tau]] Cos[pf[\[Tau]]], rf[\[Tau]] Sin[pf[\[Tau]]]} /. solI[[1]]], {\[Tau], 0, tauF},
   PlotStyle -> Directive[azul, AbsoluteThickness[0.8]], PlotPoints -> 4000, Frame -> True, FrameLabel -> {"x/M", "y/M"},
   Epilog -> {Black, Disk[{0, 0}, rmas], rojo, Dashed, Circle[{0, 0}, riI]}, PlotLabel -> "\[OAcute]rbita con reacci\[OAcute]n de radiaci\[OAcute]n"];
radio = ParametricPlot[Evaluate[{tf[\[Tau]], rf[\[Tau]]} /. solI[[1]]], {\[Tau], 0, tauF}, AspectRatio -> 0.75, Frame -> True,
   PlotStyle -> azul, FrameLabel -> {"t/M", "r/M"}, PlotRange -> All,
   Epilog -> {rojo, Dotted, Line[{{0, riI}, {2600, riI}}], Gray, Line[{{0, rmas}, {2600, rmas}}]}];
GraphicsRow[{orbita, radio}, ImageSize -> 950]''')

# ======================================================================
S("8. Flujos y fracción local (Fig. fig_rad_flujos)")
I(r'''riQ = isco[-146/100, 3/10, 1/1000];
LogPlot[{-dEdtDip[x, -1.46, 0.3, 0.001], -dEdtLL[x, -1.46, 0.3, 0.001], -dEdtLL[x, -1.46, 0.3, 0.001] - dEdtRic[x, -1.46, 0.3, 0.001], dEdtRic[x, -1.46, 0.3, 0.001]},
 {x, riQ + 0.001, 30}, Frame -> True, FrameLabel -> {"r/M", "|dE/dt|/\[Epsilon]"},
 PlotStyle -> {Black, azul, Directive[azul, Dashed], Directive[verde, Dotted]},
 PlotLegends -> {"dipolar (local + cola)", "Landau\[Dash]Lifshitz", "LL + Ricci", "Ricci (ganancia)"}]''')
I(r'''LogLinearPlot[Evaluate[Table[dEdtLL[x, kk, 0, 0]/dEdtDip[x, kk, 0, 0], {kk, {-5, -1.46, -0.5, -0.15, 0.15, 0.5}}]],
 {x, 8, 3000}, Frame -> True, FrameLabel -> {"r/M", "\!\(\*SubscriptBox[\(E\), \(LL\)]\)/\!\(\*SubscriptBox[\(E\), \(dip\)]\)"}, PlotRange -> {-1.2, 4.3},
 Epilog -> {Gray, Dotted, Table[InfiniteLine[{0, kk/(kk - 1)}, {1, 0}], {kk, {-5, -1.46, -0.5, -0.15, 0.15, 0.5}}]},
 PlotLegends -> (Row[{"qQ = ", #}] & /@ {-5, -1.46, -0.5, -0.15, 0.15, 0.5})]''')
N("Las líneas punteadas horizontales son las asíntotas k/(k − 1) de campo débil (ec. R.30), no una "
  "grilla. Cerca de la ISCO el cociente se aparta de la asíntota y, para k = −5, supera 1: la "
  "estimación dipolar es sólo de orden de magnitud en campo fuerte.")

# ======================================================================
S("9. Órdenes de magnitud: protón y electrón (Fig. fig_rad_tiempos)")
X("La carga específica adimensional es q/m = q_SI/(m√(4πε₀G)), y ε = (q/m)²(m/M):")
I(r'''{GN, cl, ech, kC, Msun, mp, me} = {6.6743 10^-11, 2.99792458 10^8, 1.602176634 10^-19, 8.9875517923 10^9, 1.98847 10^30, 1.67262192 10^-27, 9.1093837 10^-31};
qm[m_] := ech Sqrt[kC/GN]/m; epsi[m_, Ms_] := qm[m]^2 m/(Ms Msun); tM[Ms_] := GN Ms Msun/cl^3; anio = 3.15576 10^7;
{qm[mp], qm[me]}''')
I(r'''T0dip = Tinsp[7.24, -1.46, 0, 0, 1, dEdtDip];
Grid[Prepend[Flatten[Table[{f[[1]], p[[1]], ScientificForm[epsi[p[[2]], f[[2]]], 3], ScientificForm[1.46/qm[p[[2]]], 3],
     ScientificForm[T0dip/epsi[p[[2]], f[[2]]] tM[f[[2]]]/anio, 3]},
    {f, {{"GRO J1655-40", 5.4}, {"XTE J1550-564", 9.1}, {"GRS 1915+105", 12.4}}}, {p, {{"prot\[OAcute]n", mp}, {"electr\[OAcute]n", me}}}], 1],
  {"fuente", "part\[IAcute]cula", "\[Epsilon]", "|Q|/M para qQ = -1.46", "T_ISCO desde 7.24 M [a\[NTilde]os]"}], Frame -> All]''')
X("(Python, ordenes_magnitud.py: para GRO J1655-40, ε = 1.93·10⁻²² y T = 1.08·10¹⁰ años con un "
  "protón; ε = 3.53·10⁻¹⁹ y T = 5.9·10⁶ años con un electrón.)")
N("Conclusión para los QPOs: en una vuelta, la frecuencia orbital cambia en una fracción "
  "|ν̇/ν|·P_orb ≈ 10⁻¹⁸ (electrón) o 5·10⁻²² (protón). La reacción de radiación de una partícula "
  "individual **no afecta** las frecuencias del modelo RP. Si los QPOs vinieran de carga "
  "individual con qQ ≈ −1.5, el anillo de electrones duraría unos 10⁶–10⁷ años, mucho más que la "
  "vida de un estado espectral (días a meses). La conclusión cambia sólo para cargas de prueba con "
  "ε ≳ 10⁻⁸ (granos o cuerpos macroscópicos cargados).")

nb.escribir(AQUI / "Radiacion_Completo.nb")
