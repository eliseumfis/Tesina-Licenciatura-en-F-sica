#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo10_Rotacion.nb: respaldo comentado (estilo "Clase 1A comentada") del
Capítulo 10 (agujero negro de Kerr–Newman diónico rodeado por quintaesencia).
Todo se verificó antes en TesinaParte2/cap10_rotacion/python/cap10_verificacion.py, y las celdas
se probaron por secciones en el evaluador Wolfram de la nube (dic-2026)."""
import pathlib
import sys

AQUI = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parents[2] / "wolfram"))     # nbgen.py compartido en wolfram/ de la raíz
from nbgen import Cuaderno

nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I

T("Capítulo 10 — Rotación: Kerr–Newman diónico rodeado por quintaesencia")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico "
   "rodeado por quintaesencia» · Respaldo del Capítulo 10: métrica, sector angular elíptico, "
   "Lauricella con rotación, estados de energía negativa, precesión nodal y QPOs con espín")
X("Qué hay en este cuaderno, en el orden del capítulo:")
X("• la **métrica rotante** de Newman–Janis (variante de Azreg-Aïnou), sus horizontes y la "
  "comparación con de Oliveira y Schmidt (2026);")
X("• el **sector angular**: con a ≠ 0 es una cuártica, el vector de Poincaré deja de conservarse "
  "y la solución exacta usa la función ℘ de Weierstrass, que degenera en el coseno del cap. 5 cuando a → 0;")
X("• el **sector radial**: R(r) sigue siendo de grado 5 y t(r), φ(r) se escriben con las funciones "
  "de Lauricella del cap. 6;")
X("• los **estados de energía negativa** (Dyson y Pereñiguez 2023), con la burbuja flotante sobre el eje;")
X("• la **precesión nodal** a primer orden en a, comparada con Lense–Thirring, y los QPOs de GRO J1655-40.")
X("Convenciones de la tesina: A_t = −Q_e/r, P = Π − qA, Π_t = −E, Π_φ = J, constante de Carter K², "
  "tiempo de Mino dλ = dτ/Σ, m = 1. Cada identidad se comprueba con `chequeo[...]`, que responde ✔ "
  "si la diferencia simplifica a cero.")

# ======================================================================
S("0. Preparación")
I(r'''ClearAll["Global`*"]''')
I(r'''chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]''')
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 560};
SetOptions[#, Sequence @@ estilo, GridLines -> None] & /@ {Plot, ListPlot, ListLinePlot, ContourPlot};
cAzul = RGBColor[0.12, 0.31, 0.75]; cRojo = RGBColor[0.78, 0.13, 0.17];''')
N("La energía se llama `En` porque `E` es el número de Euler. Los nombres no llevan `_` (en "
  "Mathematica `a_b` es un patrón).")

# ======================================================================
S("1. La métrica rotante")
X("Con Σ = r² + a² cos²θ y Δ = r²B(r) + a², la métrica en Boyer–Lindquist y el potencial diónico de "
  "Kerr–Newman (convención A_t = −Q_e/r) son:")
I(r'''Sig = r^2 + a^2 Cos[th]^2;
Dl = -g r^3 + r^2 - 2 M r + Qe^2 + Qm^2 + a^2;
gmet = {{-(Dl - a^2 Sin[th]^2)/Sig, 0, 0, -a Sin[th]^2 (r^2 + a^2 - Dl)/Sig},
        {0, Sig/Dl, 0, 0}, {0, 0, Sig, 0},
        {-a Sin[th]^2 (r^2 + a^2 - Dl)/Sig, 0, 0, Sin[th]^2 ((r^2 + a^2)^2 - a^2 Dl Sin[th]^2)/Sig}};
Apot = {-Qe r/Sig + Qm a Cos[th]/Sig, 0, 0, Qe r a Sin[th]^2/Sig - Qm Cos[th] (r^2 + a^2)/Sig};
chequeo["det g = −Σ² sin²θ (no depende de Δ)", Det[gmet] + Sig^2 Sin[th]^2]''')
I(r'''chequeo["a = 0: diag(−B, 1/B, r², r² sin²θ)",
 (gmet /. a -> 0) - DiagonalMatrix[{-(Dl/r^2), r^2/Dl, r^2, r^2 Sin[th]^2} /. a -> 0]]''')
I(r'''chequeo["identidades: (r²+a²)A_t + aA_φ = −Q_e r,  A_φ + a sin²θ A_t = −Q_m cosθ",
 {(r^2 + a^2) Apot[[1]] + a Apot[[4]] + Qe r, Apot[[4]] + a Sin[th]^2 Apot[[1]] + Qm Cos[th]}]''')
SS("Maxwell sin fuentes para cualquier Δ(r)")
I(r'''xs = {t, r, th, ph};
Fdn = Table[D[Apot[[n]], xs[[m]]] - D[Apot[[m]], xs[[n]]], {m, 4}, {n, 4}];
ginv = Simplify[Inverse[gmet]];
Fup = ginv . Fdn . ginv;
chequeo["∂_μ(√−g F^{μν}) = 0", Table[Sum[D[Sig Sin[th] Fup[[m, n]], xs[[m]]], {m, 4}], {n, 4}]]''')
SS("Comparación con de Oliveira y Schmidt (arXiv:2609.04111, ec. 43)")
X("Su Δ_r con Λ = 0, ω = −2/3 y α = γ es nuestra Δ. Su campo de Faraday, escrito por componentes, "
  "coincide con F = dA:")
I(r'''Xo = Qe (r^2 - a^2 Cos[th]^2) - 2 Qm a r Cos[th];
Yo = 2 Qe a r Cos[th] + Qm (r^2 - a^2 Cos[th]^2);
chequeo["F_rt, F_rφ, F_θt, F_θφ de de Oliveira–Schmidt",
 {Fdn[[2, 1]] - Xo/Sig^2, Fdn[[2, 4]] + a Sin[th]^2 Xo/Sig^2,
  Fdn[[3, 1]] + Sin[th] Yo a/Sig^2, Fdn[[3, 4]] - Sin[th] Yo (r^2 + a^2)/Sig^2}]''')
SS("Horizontes, espín máximo y dr_i/dγ")
I(r'''par = {M -> 1, Qe -> 48/100, Qm -> 64/100, g -> 5/100};
hor[aa_] := Sort[N[r /. NSolve[(Dl /. par /. a -> aa) == 0, r, Reals, WorkingPrecision -> 30], 10]];
Grid[Prepend[Table[Join[{aa}, hor[aa], {N[aa/(hor[aa][[2]]^2 + aa^2), 7]}], {aa, {0, 2/10, 4/10, 6/10}}],
  {"a", "r\[Minus]", "r+", "rc", "\[CapitalOmega]H"}], Frame -> All]''')
I(r'''re = (1 - Sqrt[1 - 6 g M])/(3 g);
amax = Sqrt[2 M re - re^2 + g re^3 - Qe^2 - Qm^2];
N[{re, amax} /. par, 8]''')
X("Derivando Δ(r_i) = 0 respecto de γ: −r_i³ + Δ'(r_i) dr_i/dγ = 0. Con Δ'(r₊) > 0 el horizonte de "
  "eventos **crece** con γ (al revés de lo que afirman de Oliveira y Schmidt):")
I(r'''horg[gg_] := Sort[r /. NSolve[(Dl /. {a -> 4/10, g -> gg} /. par) == 0, r, Reals, WorkingPrecision -> 40]];
With[{h = hor[4/10], dD = D[Dl, r] /. par /. a -> 4/10},
 N[{#^3/(dD /. r -> #) & /@ h, (horg[5/100 + 10^-8] - horg[5/100 - 10^-8])/(2 10^-8)}, 6]]''')
F("dr_i/dγ = r_i³/Δ'(r_i)")
I(r'''{hor[0][[2]], Table[Sort[N[r /. NSolve[(-g r^3 + r^2 - 2 M r + Qe^2 + Qm^2 + a^2 Cos[Pi/2]^2 /. par) == 0, r, Reals]]][[2]], {a, {0, 3/10, 6/10}}]}''')
N("La ergosuperficie del ecuador (g_tt = 0 en θ = π/2) es el horizonte estático r₊ = 1.810343 para "
  "todo a: son las «circunferencias estáticas» independientes de a de de Oliveira y Schmidt.")

# ======================================================================
S("2. Sector angular: la cuártica y la ruptura del cono")
X("Con ξ = cosθ y p = qQ_m, (dξ/dλ)² = (1 − ξ²)Θ(θ) es una cuártica Ξ_a(ξ):")
I(r'''Tth = J - a En (1 - xi^2) + p xi;
Theta = K2 - Tth^2/(1 - xi^2) - a^2 xi^2;
Xia = Expand[Cancel[(1 - xi^2) Theta]];
bk = {a^2 (1 - En^2), -2 a En p, -(K2 + p^2 + a^2 + 2 a En (J - a En)), -2 p (J - a En), K2 - (J - a En)^2};
chequeo["coeficientes b4…b0 de Ξ_a", Xia - bk . {xi^4, xi^3, xi^2, xi, 1}]''')
I(r'''chequeo["a = 0: Ξ(ξ) = −𝒥²ξ² − 2pJξ + K² − J² (cap. 5)", (Xia /. a -> 0) - (-(K2 + p^2) xi^2 - 2 p J xi + K2 - J^2)]''')
SS("El vector de Poincaré deja de conservarse")
X("Con L⃗ = r̂ × dr̂/dλ (usando dθ/dλ y dφ_θ/dλ = T/sin²θ) y L⃗ ⟂ r̂:")
I(r'''chequeo["|𝒥⃗|² = Θ + T²/sin²θ + p² = K² + p² − a² cos²θ", Cancel[Theta + Tth^2/(1 - xi^2) + p^2] - (K2 + p^2 - a^2 xi^2)]
chequeo["𝒥_z = T − p cosθ = J − aE sin²θ", (Tth - p xi) - (J - a En (1 - xi^2))]''')
F("|𝒥⃗|² = K² + q²Q_m² − a² cos²θ,   𝒥_z = J − aE sin²θ,   r̂·𝒥⃗ = −qQ_m")
N("Con a = 0 vuelven |𝒥⃗| = 𝒥 y 𝒥_z = J (cap. 4): el cono de Poincaré. Con a ≠ 0 el módulo y la "
  "componente z oscilan con θ, y el semiángulo cos θ_c = −qQ_m/|𝒥⃗| deja de ser constante.")
SS("Solución exacta con ℘ de Weierstrass")
X("Ejemplo del capítulo: q = 0.5, Q_m = 0.64 (p = 0.32), K = 4, J = 3, E = 0.95 y a = 0.6. Invariantes "
  "g₂, g₃ de la cuártica y solución x(λ) = ξ₊ + Ξ'(ξ₊)/(4℘(λ) − Ξ''(ξ₊)/6), con λ = 0 en ξ₊:")
I(r'''ej = {a -> 6/10, En -> 95/100, J -> 3, K2 -> 16, p -> 32/100};
b = bk /. ej; XiN[x_] := b . {x^4, x^3, x^2, x, 1};
xr = Sort[x /. NSolve[XiN[x] == 0, x, Reals, WorkingPrecision -> 30]];
xp = Select[xr, -1 < # < 1 &][[-1]]; xm = Select[xr, -1 < # < 1 &][[1]];
invariantes[bb_List] := Module[{A0 = bb[[1]], A1 = bb[[2]]/4, A2 = bb[[3]]/6, A3 = bb[[4]]/4, A4 = bb[[5]]},
   {A0 A4 - 4 A1 A3 + 3 A2^2, A0 A2 A4 + 2 A1 A2 A3 - A2^3 - A0 A3^2 - A1^2 A4}];
{g2, g3} = invariantes[b];
d1 = XiN'[xp]; c6 = XiN''[xp]/6;
xW[z_] := xp + d1/(4 WeierstrassP[z, {g2, g3}] - c6);
{N[xr, 8], N[{ArcCos[xp], ArcCos[xm]}/Degree, 7], N[{g2, g3}, 10]}''')
I(r'''sol = NDSolve[{x''[l] == XiN'[x[l]]/2, x[0] == xp, x'[0] == 0}, x, {l, 0, 3},
   WorkingPrecision -> 25, AccuracyGoal -> 18, PrecisionGoal -> 18];
N[Max[Table[Abs[(x[l] /. sol[[1]]) - xW[l]], {l, 1/10, 29/10, 1/5}]], 3]''')
X("El período es el período real de ℘ (2ω₁); en el caso estático era 2π/𝒥:")
I(r'''ek = Sort[y /. NSolve[4 y^3 - g2 y - g3 == 0, y, Reals, WorkingPrecision -> 30], Greater];
{N[2 EllipticK[(ek[[2]] - ek[[3]])/(ek[[1]] - ek[[3]])]/Sqrt[ek[[1]] - ek[[3]]], 10], N[2 NIntegrate[1/Sqrt[XiN[x]], {x, xm, xp}, WorkingPrecision -> 25], 10],
 N[2 Pi/Sqrt[16 + (32/100)^2], 10]}''')
I(r'''Plot[{ArcCos[xW[l]]/Degree, ArcCos[(-(32/100) 3/(16 + (32/100)^2)) +
     4 Sqrt[16 + (32/100)^2 - 9]/(16 + (32/100)^2) Cos[Sqrt[16 + (32/100)^2] l]]/Degree}, {l, 0.01, 6},
 PlotStyle -> {cRojo, Black}, AxesLabel -> {"\[Lambda]", "\[Theta] [\[Degree]]"},
 PlotLegends -> {"a = 0.6 (Weierstrass)", "a = 0 (cap. 5)"}]''')
SS("Límite a → 0: ℘ degenera en una función trigonométrica")
I(r'''Clear[z, Jc, xi0, Am];
{g20, g30} = Simplify[invariantes[bk /. a -> 0 /. K2 -> Jc^2 - p^2]]''')
I(r'''wpdeg = -Jc^2/12 + Jc^2/(4 Sin[Jc z/2]^2);
chequeo["℘ degenerado: ℘'² = 4℘³ − g₂℘ − g₃", D[wpdeg, z]^2 - (4 wpdeg^3 - g20 wpdeg - g30)]
quad = -Jc^2 ((xi - xi0)^2 - Am^2);
chequeo["x(λ) de Weierstrass con a = 0 = ξ₀ + A cos(𝒥λ)  (ec. 5.17)",
 (xi0 + Am) + (D[quad, xi] /. xi -> xi0 + Am)/(4 wpdeg - D[quad, {xi, 2}]/6) - (xi0 + Am Cos[Jc z])]''')
SS("Movimiento azimutal angular: integrales de tercera especie")
X("Cada fracción 1/(1 ∓ ξ) es racional en ℘, y ∫dz/(℘(z) − ℘(v)) = [2ζ(v)z + ln σ(z−v)/σ(z+v)]/℘'(v). "
  "Comprobación con s = ±1, ℘(v_s) = [Ξ''(ξ₊)/6 + sΞ'(ξ₊)/(1 − sξ₊)]/4:")
I(r'''Table[Module[{wv, v, int1, Fz},
   wv = (c6 + s d1/(1 - s xp))/4; v = InverseWeierstrassP[wv, {g2, g3}];
   int1 = NIntegrate[1/(WeierstrassP[z, {g2, g3}] - wv), {z, 3/10, 17/10}, WorkingPrecision -> 20];
   Fz[zz_] := (2 zz WeierstrassZeta[v, {g2, g3}] + Log[WeierstrassSigma[zz - v, {g2, g3}]/WeierstrassSigma[zz + v, {g2, g3}]])/WeierstrassPPrime[v, {g2, g3}];
   {s, N[int1, 15], Chop[N[Fz[17/10] - Fz[3/10], 15]]}], {s, {1, -1}}]''')
I(r'''Table[{N[NIntegrate[1/(1 - s xW[l]), {l, 3/10, 17/10}, WorkingPrecision -> 20], 13],
  N[(14/10)/(1 - s xp) + s d1/(4 (1 - s xp)^2) NIntegrate[1/(WeierstrassP[z, {g2, g3}] - (c6 + s d1/(1 - s xp))/4), {z, 3/10, 17/10}, WorkingPrecision -> 20], 13]}, {s, {1, -1}}]''')

# ======================================================================
S("3. Sector radial: P₅ con rotación y Lauricella")
I(r'''Pc = (r^2 + a^2) En - a J - q Qe r;
Rr = Expand[Pc^2 - Dl (m^2 r^2 + K2)];
{Exponent[Rr, r], Coefficient[Rr, r, 5]}''')
I(r'''P5cap6 = Expand[(En r^2 - q Qe r)^2 - (-g r^3 + r^2 - 2 M r + Qe^2 + Qm^2) (m^2 r^2 + K2)];
chequeo["a = 0: R(r) = P₅(r) del cap. 6 (ec. 6.40)", (Rr /. a -> 0) - P5cap6]''')
X("División N_a/D con D = −r³ + S₁r² − S₂r + S₃ (Δ = γD): el cociente es el mismo del cap. 6.")
I(r'''Dpol = -r^3 + S1 r^2 - S2 r + S3;
Na = Expand[3 rg (r^2 + a^2) Pc];
chequeo["cociente Q_a = −3r_γ[Er + ES₁ − qQ_e]", PolynomialQuotient[Na, Dpol, r] + 3 rg (En r + En S1 - q Qe)]''')
X("Lauricella F_D por su integral de Euler (es su continuación analítica para |x_j| > 1, como en el Ap. B):")
I(r'''fD[aa_, bs_List, cc_, xv_List] := Gamma[cc]/(Gamma[aa] Gamma[cc - aa]) NIntegrate[
   t^(aa - 1) (1 - t)^(cc - aa - 1) Times @@ ((1 - xv t)^(-bs)), {t, 0, 1}, WorkingPrecision -> 25, MaxRecursion -> 20];''')
I(r'''radial[aa_] := Module[{pr, RN, rts, re1, rest, xsv, C, Rf, hz, S1v, rgv, Pn, Dp, Rt, Rp, RR, F4a, F4b, F5v, tL, pL, tQ, pQ, lQ, reb, lamL, lamQ},
  pr = {M -> 1, Qe -> 48/100, Qm -> 64/100, g -> 5/100, q -> 1/2, En -> 4/5, J -> 3, K2 -> 16, m -> 1, a -> aa};
  RN = Rr /. pr; rts = r /. NSolve[RN == 0, r, WorkingPrecision -> 40];
  Rf[x_] := RN /. r -> x;
  reb = Sort[Re[Select[rts, Abs[Im[#]] < 10^-25 &]]];
  hz = Sort[r /. NSolve[(Dl /. pr) == 0, r, Reals, WorkingPrecision -> 40]];
  (* (i) semiperíodo de rebote entre las dos raíces menores *)
  re1 = reb[[1]]; rest = DeleteCases[rts, _?(Abs[# - re1] < 10^-20 &)];
  xsv = (reb[[2]] - re1)/(rest - re1); C = Sqrt[(reb[[2]] - re1)/((5/100) Times @@ (rest - re1))];
  lamL = Re[2 C fD[1/2, {1/2, 1/2, 1/2, 1/2}, 3/2, xsv]];
  lamQ = NIntegrate[1/Sqrt[Rf[x]], {x, reb[[1]], reb[[2]]}, WorkingPrecision -> 25];
  (* (ii) tramo exterior e1 -> e1 + 5 *)
  re1 = reb[[-1]]; RR = re1 + 5; rest = DeleteCases[rts, _?(Abs[# - re1] < 10^-20 &)];
  xsv = (RR - re1)/(rest - re1); C = Sqrt[(RR - re1)/((5/100) Times @@ (rest - re1))];
  S1v = Total[hz]; rgv = 1/(3 5/100);
  Pn[x_] := (x^2 + aa^2) 4/5 - aa 3 - (1/2) (48/100) x;
  Dp[x_] := -3 x^2 + 2 S1v x - (hz[[1]] hz[[2]] + hz[[1]] hz[[3]] + hz[[2]] hz[[3]]);
  Rt = (#^2 + aa^2) Pn[#]/((5/100) Dp[#]) & /@ hz; Rp = aa Pn[#]/((5/100) Dp[#]) & /@ hz;
  F4a = fD[1/2, {1/2, 1/2, 1/2, 1/2}, 3/2, xsv]; F4b = fD[3/2, {1/2, 1/2, 1/2, 1/2}, 5/2, xsv];
  F5v = fD[1/2, {1, 1/2, 1/2, 1/2, 1/2}, 3/2, Prepend[xsv, (RR - re1)/(# - re1)]] & /@ hz;
  tL = 2 C (-3 rgv (4/5 (re1 + S1v) - (1/2) (48/100)) F4a - 4/5 rgv (RR - re1) F4b + Total[Rt/(re1 - hz) F5v]);
  pL = 2 C Total[Rp/(re1 - hz) F5v];
  tQ = NIntegrate[(x^2 + aa^2) Pn[x]/((Dl /. pr) /. r -> x)/Sqrt[Rf[x]], {x, re1, RR}, WorkingPrecision -> 25];
  pQ = If[aa == 0, 0, NIntegrate[aa Pn[x]/((Dl /. pr) /. r -> x)/Sqrt[Rf[x]], {x, re1, RR}, WorkingPrecision -> 25]];
  N[{aa, reb, hz, {lamL, lamQ}, {Re[tL], tQ}, {Re[pL], pQ}, Total[Rp] + 3 rgv aa 4/5}, 12]];''')
I(r'''radial[3/10]''')
I(r'''radial[0]''')
N("Con a = 0 el semiperíodo de rebote es 1.0072544, el del cap. 7, y φ_r = 0. La última entrada "
  "comprueba Σ Res_i^(φ) = −3r_γ aE.")

# ======================================================================
S("4. Estados de energía negativa")
X("Energía mínima (dirigida al futuro) con u^r = u^θ = 0, para J fijo:")
F("E_min = −qA_t + Ω_Z (J − qA_φ) + 𝒩 √(1 + (J − qA_φ)²/g_φφ)")
I(r'''Emin[rr_, tt_, aa_, qe_, qm_, gg_, qq_, JJ_] := Module[{c = Cos[tt], s = Sin[tt], Sg, Dd, At, Aph, W, gpp, om, al, Pp},
  Sg = rr^2 + aa^2 c^2; Dd = rr^2 - 2 rr + aa^2 + qe^2 + qm^2 - gg rr^3;
  At = (-qe rr + qm aa c)/Sg; Aph = (qe rr aa s^2 - qm c (rr^2 + aa^2))/Sg;
  W = (rr^2 + aa^2)^2 - aa^2 Dd s^2; gpp = s^2 W/Sg; om = aa (rr^2 + aa^2 - Dd)/W;
  al = Sqrt[Sg Dd/W]; Pp = JJ - qq Aph;
  -qq At + om Pp + al Sqrt[1 + Pp^2/gpp]];''')
I(r'''Module[{ms, Pt, Pph, gi},
 gi = Inverse[gmet] /. th -> 1;
 ms = {M -> 1, r -> 3, a -> 9/10, Qe -> -85/1000, Qm -> -16/100, g -> 1/1000};
 Pph = 16 - 100 Apot[[4]] /. th -> 1 /. ms;
 Pt = -Emin[3, 1, 9/10, -85/1000, -16/100, 1/1000, 100, 16] - 100 Apot[[1]] /. th -> 1 /. ms;
 N[{(gi[[1, 1]] Pt^2 + 2 gi[[1, 4]] Pt Pph + gi[[4, 4]] Pph^2) /. ms, -1}, 15]]''')
N("La primera componente vale −1: E_min cumple la condición de capa de masa g^{μν}P_μP_ν = −1.")
X("Sobre el eje (θ → 0) sólo llegan partículas con J = −qQ_m, y ahí E_eje = q(Q_e r − aQ_m)/(r² + a²) + √(Δ/(r² + a²)). "
  "Con los parámetros de Dyson y Pereñiguez (Fig. 3) más γ = 0.001 aparece una **burbuja flotante**:")
I(r'''Eeje[rr_, aa_, qe_, qm_, gg_, qq_] := qq (qe rr - aa qm)/(rr^2 + aa^2) + Sqrt[(rr^2 - 2 rr + aa^2 + qe^2 + qm^2 - gg rr^3)/(rr^2 + aa^2)];
{N[Emin[3, 10^-6, 9/10, -85/1000, -16/100, 1/1000, 100, 16] - Eeje[3, 9/10, -85/1000, -16/100, 1/1000, 100], 6],
 Table[{gg, rp = Sort[r /. NSolve[r^2 - 2 r + 81/100 + (85/1000)^2 + (16/100)^2 - gg r^3 == 0, r, Reals]][[If[gg > 0, 2, -1]]],
   Sort[r /. NSolve[Eeje[r, 9/10, -85/1000, -16/100, gg, 100] == 0 && 1 < r < 20, r, Reals]]}, {gg, {0, 1/1000}}]}''')
I(r'''With[{rp = 1.39994},
 ContourPlot[Emin[Sqrt[x^2 + z^2], ArcTan[z, x], 9/10, -85/1000, -16/100, 1/1000, 100, 16], {x, 0.01, 8}, {z, -2, 8},
  Contours -> Range[-0.8, 0, 0.1], ContourShading -> Automatic, ColorFunction -> "SunsetColors",
  RegionFunction -> Function[{x, z, f}, x^2 + z^2 > rp^2 && f < 0], PlotPoints -> 40, AspectRatio -> Automatic,
  FrameLabel -> {"r sin\[Theta]", "r cos\[Theta]"}, PlotLabel -> "J = \[Minus]qQm = 16: burbuja flotante"]]''')
N("Para el mapa se usan (r sinθ, r cosθ), aproximadas: la figura del capítulo usa √(r²+a²) sinθ. "
  "Con los valores por defecto no hay burbujas: aQ_m/Q_e = 1.33a < r₊ para todo a ≤ a_max.")
X("Junto al horizonte cosmológico (valores por defecto, a = 0.6, q = −5, J = 3.2): el lapso se anula y "
  "E_min → qQ_e/r_c + …, negativo si qQ_e < 0:")
I(r'''rc = Sort[r /. NSolve[-5/100 r^3 + r^2 - 2 r + 64/100 + 36/100 == 0, r, Reals]][[3]];
{rc, FindRoot[Emin[r, Pi/2, 6/10, 48/100, 64/100, 5/100, -5, 32/10] == 0, {r, 17.4}][[1, 2]],
 Emin[rc - 10^-8, Pi/2, 6/10, 48/100, 64/100, 5/100, -5, 32/10]}''')

# ======================================================================
S("5. Precesión nodal y Lense–Thirring")
X("Órbita circular ecuatorial de una partícula neutra: Ω = w/(1 + aw) con w² = B'/(2r). Se calcula "
  "Ω_nod = Ω_φ − Ω_θ con Ω_θ² = [J² − a²(E² − 1)]/(r⁴(u^t)²) y se desarrolla a primer orden en a:")
I(r'''Clear[r, a, M, Q, g];
B = 1 - 2 M/r + Q^2/r^2 - g r; mu = 1 - B;
w = Sqrt[D[B, r]/(2 r)]; Om = w/(1 + a w);
ut = 1/Sqrt[B + 2 a mu Om - (r^2 + a^2 (1 + mu)) Om^2];
Ee = ut (B + a mu Om); Jl = ut (-a mu + (r^2 + a^2 (1 + mu)) Om);
Oth = Sqrt[(Jl^2 - a^2 (Ee^2 - 1))/(r^4 ut^2)];
nod1 = Simplify[SeriesCoefficient[Om - Oth, {a, 0, 1}], r > 0 && D[B, r] > 0 && B - r D[B, r]/2 > 0]''')
I(r'''chequeo["Ω_nod = a(1 − B)/r² + O(a²) = a(2M/r³ − Q²/r⁴ + γ/r)", nod1 - mu/r^2]
chequeo["= −g_tφ/g_φφ a primer orden (arrastre)", nod1 - SeriesCoefficient[a mu/(r^2 + a^2 + a^2 mu), {a, 0, 1}]]''')
F("Ω_nod = a[(1 − B)/r² − qQ_e/(r³u^t)] + O(a²),   u^t = (E − qQ_e/r)/B")
X("Comprobación numérica de la versión cargada con a = 10⁻⁶ (Q = 0.3, γ = 0.001, qQ_e = 0.15, r = 9): "
  "se resuelve la órbita circular cargada con la ecuación de equilibrio radial.")
I(r'''nodCargada[aa_, k_, x_, Qv_, gv_] := Module[{Bx, mux, dmu, gtt, gtp, gpp, d0, d1, d2, Wsol, Wv, utv, Lv},
  Bx = 1 - 2/x + Qv^2/x^2 - gv x; mux = 1 - Bx; dmu = -2/x^2 + 2 Qv^2/x^3 + gv;
  {gtt, gtp, gpp} = {-Bx, -aa mux, x^2 + aa^2 + aa^2 mux}; {d0, d1, d2} = {dmu, -aa dmu, 2 x + aa^2 dmu};
  Wsol = W /. NSolve[(d0 + 2 d1 W + d2 W^2)/Sqrt[-(gtt + 2 gtp W + gpp W^2)] == -2 k (1 - aa W)/x^2 && W > 0, W, Reals, WorkingPrecision -> 40];
  Wv = First[Wsol]; utv = 1/Sqrt[-(gtt + 2 gtp Wv + gpp Wv^2)];
  Lv = utv (gtp + gpp Wv) + aa k/x;
  {Wv - Sqrt[(Lv^2 - aa^2 ((-utv (gtt + gtp Wv) + k/x)^2 - 1))/(x^4 utv^2)], utv}];
With[{x = 9, k = 15/100, Qv = 3/10, gv = 1/1000},
 N[{nodCargada[10^-6, k, x, Qv, gv][[1]]/10^-6,
   (2/x^3 - Qv^2/x^4 + gv/x) - k/(x^3 nodCargada[0, k, x, Qv, gv][[2]])}, 9]]''')
SS("GRO J1655-40 (Kerr, mejor ajuste)")
I(r'''nu0 = 1/(2 Pi 4.925490947*^-6);
With[{Mb = 5.3045, ab = 0.28598, x = 5.679},
 {nu0 (1/(x^1.5 + ab)) (1 - Sqrt[1 - 4 ab/x^1.5 + 3 ab^2/x^2])/Mb, nu0 2 ab/x^3/Mb}]''')
N("ν_C exacta = 17.29 Hz (medido: 17.3 ± 0.1 Hz). Lense–Thirring da 19.02 Hz: en r ≈ 5.7M la "
  "corrección de segundo orden en a es del 10 %, así que el ajuste debe usar la fórmula exacta.")

# ======================================================================
S("6. Órbitas: banda angular, regiones de fotones y de partículas cargadas")
X("Respaldo de las figuras cap10_banda_theta, cap10_regiones_fotones(_gamma) y cap10_regiones_cargadas "
  "(script python/cap10_figuras_orbitas.py, que guarda cada figura sólo si pasan sus verificaciones).")
SS("6.1 El cono se abre en una banda: ecuaciones de Hamilton completas")
X("Hamiltoniano H = ½ g^{μν}(Π_μ − qA_μ)(Π_ν − qA_ν) con la inversa del bloque (t, φ) calculada aquí "
  "(no se usa ninguna fórmula cerrada de g^{μν}). Se integran r, θ, P_r, P_θ y se compara con las raíces "
  "de R(r) y de Θ(θ). Parámetros de la figura: Q_e = 0.2, Q_m = 0.6, γ = 0.001, q = −4, E = 0.934, K = 5 "
  "y J = 𝒥 = √(K² + q²Q_m²), que con a = 0 alinea el eje z con 𝒥⃗.")
I(r'''Clear[r, th, a, M, Qe, Qm, g, q, En, J, pr, pt];
Sg = r^2 + a^2 Cos[th]^2; Dl = -g r^3 + r^2 - 2 M r + Qe^2 + Qm^2 + a^2;
blk = Simplify[Inverse[{{-(Dl - a^2 Sin[th]^2)/Sg, -a Sin[th]^2 (r^2 + a^2 - Dl)/Sg},
    {-a Sin[th]^2 (r^2 + a^2 - Dl)/Sg, Sin[th]^2 ((r^2 + a^2)^2 - a^2 Dl Sin[th]^2)/Sg}}]];
At = (-Qe r + Qm a Cos[th])/Sg; Ap = (Qe r a Sin[th]^2 - Qm Cos[th] (r^2 + a^2))/Sg;
Ham = 1/2 ({-En - q At, J - q Ap} . blk . {-En - q At, J - q Ap} + Dl/Sg pr^2 + pt^2/Sg);
pb = {M -> 1, Qe -> 1/5, Qm -> 3/5, g -> 1/1000, q -> -4, En -> 934/1000};
Kb = 5; Jb = Sqrt[Kb^2 + (4 3/5)^2];''')
I(r'''orbita[aa_] := Module[{h, Rr, rts, k, rp, ra, bk, xs, th0, sub, eqs, sol, tf = 1500, Hm, rr, tt, prr, ptt, r0},
  h = Ham /. pb /. {a -> aa, J -> Jb};
  Rr = Expand[((x^2 + aa^2) En - aa Jb - q Qe x)^2 - (Dl /. r -> x /. a -> aa) (x^2 + Kb^2) /. pb];
  rts = Sort[x /. NSolve[Rr == 0 && x > 2 && x < 100, x, Reals, WorkingPrecision -> 30]];
  k = First[Select[Range[Length[rts] - 1], (Rr /. x -> Mean[rts[[# ;; # + 1]]]) > 0 &]];
  {rp, ra} = rts[[k ;; k + 1]]; r0 = (rp + ra)/2;
  bk = {aa^2 (1 - En^2), -2 aa En q Qm, -(Kb^2 + (q Qm)^2 + aa^2 + 2 aa En (Jb - aa En)), -2 q Qm (Jb - aa En), Kb^2 - (Jb - aa En)^2} /. pb;
  xs = Sort[Select[y /. NSolve[bk . {y^4, y^3, y^2, y, 1} == 0, y, Reals, WorkingPrecision -> 30], -1 <= # <= 1 &]];
  th0 = If[aa == 0, ArcCos[-(q Qm /. pb)/Jb], ArcCos[Mean[xs]]];
  sub = {r -> rr[s], th -> tt[s], pr -> prr[s], pt -> ptt[s]};
  eqs = {rr'[s] == D[h, pr] /. sub, tt'[s] == D[h, pt] /. sub, prr'[s] == -D[h, r] /. sub, ptt'[s] == -D[h, th] /. sub,
    rr[0] == r0, tt[0] == th0, prr[0] == Sqrt[Rr /. x -> r0]/((Dl /. pb /. a -> aa) /. r -> r0),
    ptt[0] == Sqrt[Max[0, Chop[(bk . {Cos[th0]^4, Cos[th0]^3, Cos[th0]^2, Cos[th0], 1})/Sin[th0]^2, 10^-25]]]};
  sol = First[NDSolve[eqs, {rr, tt, prr, ptt}, {s, 0, tf}, WorkingPrecision -> 22, AccuracyGoal -> 18,
     PrecisionGoal -> 18, MaxSteps -> Infinity]];
  Hm = Max[Table[Abs[(h /. {r -> rr[s], th -> tt[s], pr -> prr[s], pt -> ptt[s]} /. sol) + 1/2], {s, 0, tf, 2}]];
  {N[{aa, {rp, ra}, MinMax[Table[rr[s] /. sol, {s, 0, tf, 1/2}]], If[aa == 0, th0/Degree, ArcCos[Reverse[xs]]/Degree],
     MinMax[Table[tt[s] /. sol, {s, 0, tf, 1/2}]]/Degree, Hm}, 8],
   ParametricPlot[{rr[s] Sin[tt[s]], rr[s] Cos[tt[s]]} /. sol, {s, 0, tf}, PlotPoints -> 400,
     PlotStyle -> If[aa == 0, cAzul, cRojo], AxesLabel -> {"\[Rho]", "z"}, PlotRange -> {{0, 28}, {-6, 22}},
     Epilog -> {Dotted, Line[{{0, 0}, 30 {Sin[#], Cos[#]}}] & /@ If[aa == 0, {th0}, ArcCos[xs]]}]}];
{o0, g0} = orbita[0]; {o4, g4} = orbita[2/5];
{o0, o4}''')
N("Cada fila: {a, raíces (r_p, r_a), [min r, max r] integrado, ángulos de Θ = 0 en grados, [min θ, max θ] "
  "integrado, max|H + ½|}. Con a = 0 la órbita queda en θ_c = 64.359° (el cono); con a = 0.4 recorre la "
  "banda [48.707°, 85.438°]. max|H + ½| ≈ 3·10⁻¹¹.")
I(r'''GraphicsRow[{g0, g4}, ImageSize -> 900]''')
SS("6.2 Regiones de fotones (Sun et al. 2022, ecs. 17-20, válidas para cualquier Δ(r))")
X("Con ξ = J/E y η = K²/E² (m = 0), R = R' = 0 da ξ y η en función de r; Θ(θ) ≥ 0 es la desigualdad "
  "de la región y el signo de R'' decide la estabilidad. Se comprueba con una Δ genérica:")
I(r'''Clear[Df, xiv, etav];
xi = (r^2 + a^2 - 4 r Df[r]/Df'[r])/a; eta = 16 r^2 Df[r]/Df'[r]^2;
Rph[x_] := ((x^2 + a^2) - a xiv)^2 - Df[x] etav;
chequeo["fotones: R = R' = 0", {Rph[r], D[Rph[x], x] /. x -> r} /. {xiv -> xi, etav -> eta}]
chequeo["Θ ≥ 0  ⇔  16 r² a² Δ sin²θ ≥ (4rΔ − ΣΔ')²",
 a^2 Sin[th]^2 Df'[r]^2 (eta - (xi - a Sin[th]^2)^2/Sin[th]^2) -
  (16 r^2 a^2 Df[r] Sin[th]^2 - (4 r Df[r] - (r^2 + a^2 Cos[th]^2) Df'[r])^2)]
chequeo["R'' = 8(r² + 2rΔ/Δ' − 2r²ΔΔ''/Δ'²)",
 (D[Rph[x], {x, 2}] /. x -> r /. {xiv -> xi, etav -> eta}) - 8 (r^2 + 2 r Df[r]/Df'[r] - 2 r^2 Df[r] Df''[r]/Df'[r]^2)]''')
X("Con a = 0 la región se reduce a esferas de fotones, raíces de 4Δ − rΔ' = 0 (r = 3 en Schwarzschild, "
  "r = 2 en Reissner–Nordström extremo):")
I(r'''Dm[x_] := -g x^3 + x^2 - 2 x + Q^2 + a^2;
{Simplify[4 Dm[r] - r Dm'[r] /. a -> 0], Sort[N[r /. Solve[(4 Dm[r] - r Dm'[r] /. {a -> 0, g -> 0, Q -> 0}) == 0, r]]],
 Sort[N[r /. Solve[(4 Dm[r] - r Dm'[r] /. {a -> 0, g -> 0, Q -> 1}) == 0, r]]]}''')
X("Validación del método con la métrica de Sun et al., que NO es la de esta tesina: su Δ_r = r² + a² − "
  "2Mr⁴/(Q³ + r³) − γr³ corresponde a un monopolo magnético de electrodinámica no lineal. Sus cargas "
  "críticas citadas (Q_c ≈ 0.908 con a = 0.5 y Q_c ≈ 0.493 con a = 0.9) se reproducen; con carga de "
  "Maxwell son √(1 − a²) = 0.866 y 0.436.")
I(r'''Dsun[x_, aa_, QQ_, gg_] := x^2 + aa^2 - 2 x^4/(QQ^3 + x^3) - gg x^3;
qc[aa_] := QQ /. FindRoot[{Dsun[x, aa, QQ, 0] == 0, D[Dsun[y, aa, QQ, 0], y] == 0 /. y -> x}, {x, 1}, {QQ, 0.7}];
{qc[0.5], qc[0.9]}''')
I(r'''regionFotones[aa_, QQ_, gg_, lim_] := Module[{Dx, cond, est},
  Dx[x_] := -gg x^3 + x^2 - 2 x + QQ^2 + aa^2;
  cond[x_, z_] := With[{rr = Sqrt[x^2 + z^2], tt = ArcTan[z, x]},
    Dx[rr] > 0 && 16 rr^2 aa^2 Dx[rr] Sin[tt]^2 >= (4 rr Dx[rr] - (rr^2 + aa^2 Cos[tt]^2) Dx'[rr])^2];
  est[x_, z_] := With[{rr = Sqrt[x^2 + z^2]}, rr^2 + 2 rr Dx[rr]/Dx'[rr] - 2 rr^2 Dx[rr] Dx''[rr]/Dx'[rr]^2 < 0];
  Show[RegionPlot[Dx[Sqrt[x^2 + z^2]] < 0, {x, -lim, lim}, {z, -lim, lim}, PlotStyle -> GrayLevel[0.75], BoundaryStyle -> Gray],
   RegionPlot[cond[Abs[x], z] && ! est[Abs[x], z], {x, -lim, lim}, {z, -lim, lim}, PlotStyle -> Orange, BoundaryStyle -> None, PlotPoints -> 60],
   RegionPlot[cond[Abs[x], z] && est[Abs[x], z], {x, -lim, lim}, {z, -lim, lim}, PlotStyle -> Blue, BoundaryStyle -> None, PlotPoints -> 60],
   Frame -> True, FrameLabel -> {"r sin\[Theta]", "r cos\[Theta]"}, PlotLabel -> Row[{"a = ", aa, ", Q = ", QQ, ", \[Gamma] = ", gg}], ImageSize -> 260]];
GraphicsRow[{regionFotones[0.5, 0.3, 0.001, 4], regionFotones[0.9, 0.3, 0.001, 4], regionFotones[0.5, 0.5, 0.1, 6]}]''')
N("Con a = 0.9 aparece, dentro de r₋, una región con órbitas esféricas estables (azul). Las órbitas que Sun "
  "et al. dibujan entre r₋ y r₊ con a = 0 no existen: allí Δ < 0 y η = 16r²Δ/Δ'² < 0, mientras que con a = 0 "
  "K² = Θ + L²/sin²θ ≥ 0.")
SS("6.3 Órbitas esféricas de una partícula cargada con E fijo")
X("Con E fijo, R = R' = 0 en un radio r da una cuadrática para u = 𝒫(r) = (r² + a²)E − aJ − qQ_e r: "
  "(Δ'/Δ)u² − 2(2rE − qQ_e)u + 2rΔ = 0, y luego K² = u²/Δ − r² y J = [(r² + a²)E − qQ_e r − u]/a. "
  "La órbita llena la banda Θ(θ) ≥ 0, que con qQ_m ≠ 0 no es simétrica respecto del ecuador.")
I(r'''Clear[Dl2, Jv, K2v];
Rc[x_] := ((x^2 + a^2) En - a Jv - q Qe x)^2 - Dl2[x] (x^2 + K2v);
bb = 2 r En - q Qe; uu = Dl2[r] (bb + Sqrt[bb^2 - 2 r Dl2'[r]])/Dl2'[r];
solc = {Jv -> ((r^2 + a^2) En - q Qe r - uu)/a, K2v -> uu^2/Dl2[r] - r^2};
chequeo["cargada: R = R' = 0 con u de la cuadrática", {Rc[r] /. solc, D[Rc[x], x] /. x -> r /. solc}]''')
I(r'''esferica[rr_, aa_, E0_, qq_, qe_, qm_, gg_] := Module[{D0, D1, b0, u0, K2, J0, xs},
  D0 = -gg rr^3 + rr^2 - 2 rr + qe^2 + qm^2 + aa^2; D1 = -3 gg rr^2 + 2 rr - 2; b0 = 2 rr E0 - qq qe;
  u0 = D0 (b0 + Sqrt[b0^2 - 2 rr D1])/D1; K2 = u0^2/D0 - rr^2; J0 = ((rr^2 + aa^2) E0 - qq qe rr - u0)/aa;
  xs = Sort[Select[y /. NSolve[(K2 - (J0 - aa E0 (1 - y^2) + qq qm y)^2/(1 - y^2) - aa^2 y^2) (1 - y^2) == 0, y, Reals], -1 < # < 1 &]];
  {J0, K2, ArcCos[Reverse[xs]]/Degree}];
{esferica[5.302122131201151, 0.4, 0.95, 2, 0.2, 0.6, 0.001], esferica[19.45854526492574, 0.4, 0.95, -2, 0.2, 0.6, 0.001]}''')
N("Coinciden con las órbitas esféricas estables integradas en Python (q = 2: J = 1.5146, K² = 4.3869, "
  "θ ∈ [60.56°, 171.05°]; q = −2: J = 2.6828, K² = 24.9883, θ ∈ [17.56°, 137.23°]): cambiar el signo de q "
  "lleva la banda de un hemisferio al otro.")

nb.escribir(AQUI / "Capitulo10_Rotacion.nb")
