#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Rotacion_KNdQ.nb: respaldo Mathematica (estilo "Clase 1A comentada") de la idea de
rotacion: Kerr-Newman dionico + quintaesencia (Newman-Janis, Toshmatov et al. 2017).
Todo se verifico antes en ../python/verificacion_rotacion_simbolica.py y
../python/verificacion_rotacion_numerica.py. Lee ../resultados/*.json para los valores de referencia
y escribe ../resultados/posterior_GRO3_*.csv (los lee el .nb)."""
import json
import pathlib
import sys
import numpy as np

AQUI = pathlib.Path(__file__).resolve().parent
RESD = AQUI.parent / "resultados"
sys.path.insert(0, str(AQUI.parent.parent / "wolfram"))   # nbgen.py de la tesina
from nbgen import Cuaderno   # noqa: E402

AN = json.load(open(RESD / "analitico_rot.json", encoding="utf-8"))
CON_MCMC = (RESD / "resumen_rot.json").exists() and (RESD / "cadenas_rot.npz").exists()
MC = json.load(open(RESD / "resumen_rot.json", encoding="utf-8")) if CON_MCMC else {}
ch = np.load(RESD / "cadenas_rot.npz") if CON_MCMC else {}
for mod in (("Kerr", "Full") if CON_MCMC else ()):
    C = ch[f"GRO3|{mod}"]
    sel = C[np.random.default_rng(1).choice(len(C), min(len(C), 20000), replace=False)]
    np.savetxt(RESD / f"posterior_GRO3_{mod}.csv", sel, delimiter=",", fmt="%.8g",
               header=",".join(MC[f"GRO3|{mod}"]["parametros"]), comments="")

nb = Cuaderno()
T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I


def fmt(v, n=6):
    return f"{v:.{n}f}"


kerr = MC.get("GRO3|Kerr")
full = MC.get("GRO3|Full")

T("Idea: rotación — Kerr–Newman diónico rodeado de quintaesencia")
ST("Cuaderno comentado · Tesina «Movimiento de partículas cargadas en un agujero negro diónico rodeado "
   "por quintaesencia» · Exploración aparte: qué cambia si el agujero negro rota")
X("Idea: el agujero negro de la tesina es estático, B(r) = 1 − 2M/r + Q²/r² − γr. Con el **algoritmo de "
  "Newman–Janis** (en la versión sin complejificar las funciones de r de Azreg-Aïnou, usada por "
  "**Toshmatov et al. 2017** y por **Benavides-Gallego et al. 2020** y **Sun et al. 2022** para el caso "
  "magnético) se obtiene su versión rotante. Aquí se verifican: la métrica y el potencial vectorial, los "
  "horizontes (incluido el cosmológico), la ergorregión, la separabilidad de Hamilton–Jacobi, las órbitas "
  "circulares ecuatoriales, la ISCO, las tres frecuencias epicíclicas y el ajuste a los QPOs de GRO J1655-40.")
X("Convenciones de la tesina: **L = ½ g_μν ẋ^μ ẋ^ν + q A_μ ẋ^μ**, **A_t(a = 0) = −Q_e/r**, "
  "**A_φ(a = 0) = −Q_m cos θ**, m = 1 (q es la carga específica). La energía se llama `En` (E es el "
  "número de Euler) y el momento angular `L`.")
X("Cada resultado se compara con el texto usando `chequeo[...]` (✔ si la diferencia simplifica a cero). "
  "`chequeoN[...]` hace lo mismo con números (✔ si el error relativo es < 10⁻⁸).")

# ======================================================================
S("0. Preparación")
I(r'''ClearAll["Global`*"]''')
I(r'''$Assumptions = {r > 0, M > 0, a \[Element] Reals, Q >= 0, Qe \[Element] Reals, Qm \[Element] Reals,
   \[Gamma] >= 0, 0 < \[Theta] < Pi, q \[Element] Reals, En \[Element] Reals, L \[Element] Reals};''')
I(r'''chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]
chequeoN[etiqueta_, x_, y_] := Module[{e = Max[Abs[Flatten[{x}] - Flatten[{y}]]/Abs[Flatten[{y}]]]},
  Row[{Style[If[e < 10^-8, "\[Checkmark] ", "\[WarningSign] "], If[e < 10^-8, Darker@Green, Red], Bold],
    etiqueta, "   (error relativo ", ScientificForm[e, 2], ")"}]]''')
I(r'''estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 560};
SetOptions[#, Sequence @@ estilo, GridLines -> None] & /@ {Plot, ListPlot, ListLinePlot, ParametricPlot, RegionPlot};
SetOptions[Plot, Frame -> True, Axes -> False];''')

# ======================================================================
S("1. La métrica rotante")
X("Newman–Janis en el esquema de Azreg-Aïnou: a partir de ds² = −B dt² + dr²/B + r² dΩ² se pasa a "
  "coordenadas de Eddington–Finkelstein, se escribe g^μν con una tétrada nula, se hace u → u − ia cos θ, "
  "r → r + ia cos θ, y en vez de complejificar B(r) se exige que la métrica sea **de tipo Kerr en "
  "Boyer–Lindquist** (g_tr = g_rφ = 0). El resultado sólo depende de dos funciones:")
F("Σ = r² + a² cos²θ,     Δ(r) = r² B(r) + a² = r² − 2Mr + a² + Q² − γ r³        (R.1)")
F("ds² = −(Δ − a² sin²θ)/Σ dt² + Σ/Δ dr² + Σ dθ² − 2a sin²θ (r² + a² − Δ)/Σ dt dφ "
  "+ sin²θ [(r² + a²)² − a² Δ sin²θ]/Σ dφ²        (R.2)")
X("Es la misma forma que Toshmatov et al. (2017) con w = −2/3 (el término de Kiselev −α r^{1−3w} = −γ r³) y "
  "que Sun et al. (2022), ec. (1)–(2), con la carga de Maxwell en vez de la no lineal. "
  "Q² = Q_e² + Q_m² (la métrica sólo ve la carga total).")
I(r'''Sig = r^2 + a^2 Cos[\[Theta]]^2;
Del = r^2 - 2 M r + a^2 + Q^2 - \[Gamma] r^3;
Bst[y_] := 1 - 2 M/y + Q^2/y^2 - \[Gamma] y;
s2 = Sin[\[Theta]]^2;
g = {{-(Del - a^2 s2)/Sig, 0, 0, -a s2 (r^2 + a^2 - Del)/Sig},
   {0, Sig/Del, 0, 0},
   {0, 0, Sig, 0},
   {-a s2 (r^2 + a^2 - Del)/Sig, 0, 0, s2 ((r^2 + a^2)^2 - a^2 Del s2)/Sig}};
X4 = {t, r, \[Theta], \[Phi]};
g // MatrixForm''')
X("**Límites.** Con a = 0 debe volver la métrica de la tesina; con γ = 0, Kerr–Newman en Boyer–Lindquist; "
  "con Q = γ = 0, Kerr.")
I(r'''{chequeo["a = 0: diag(-B, 1/B, r^2, r^2 sin^2)", (g /. a -> 0) - DiagonalMatrix[{-Bst[r], 1/Bst[r], r^2, r^2 s2}]],
 chequeo["\[CapitalDelta] = r^2 B(r) + a^2", Del - (r^2 Bst[r] + a^2)],
 chequeo["\[Gamma] = 0: g_tt de Kerr-Newman", (g[[1, 1]] /. \[Gamma] -> 0) + 1 - (2 M r - Q^2)/Sig],
 chequeo["\[Gamma] = 0: g_t\[Phi] de Kerr-Newman", (g[[1, 4]] /. \[Gamma] -> 0) + a s2 (2 M r - Q^2)/Sig],
 chequeo["\[Gamma] = 0: g_\[Phi]\[Phi] de Kerr-Newman", (g[[4, 4]] /. \[Gamma] -> 0) - s2 (r^2 + a^2 + a^2 s2 (2 M r - Q^2)/Sig)],
 chequeo["Q = \[Gamma] = 0: Kerr, g_tt = -(1 - 2Mr/\[CapitalSigma])", (g[[1, 1]] /. {Q -> 0, \[Gamma] -> 0}) + 1 - 2 M r/Sig]}''')
X("Otra forma útil: la métrica es la de Kerr con una **masa que depende de r**, m(r) = M − Q²/(2r) + γr²/2, "
  "es decir Δ = r² − 2 m(r) r + a². Por eso todo lo que en Kerr depende sólo de Δ(r) (separabilidad, "
  "horizontes) sobrevive.")
I(r'''mR = M - Q^2/(2 r) + \[Gamma] r^2/2;
{chequeo["\[CapitalDelta] = r^2 - 2 m(r) r + a^2", Del - (r^2 - 2 mR r + a^2)],
 chequeo["det g = -\[CapitalSigma]^2 sin^2\[Theta]", Det[g] + Sig^2 s2]}''')
X("La inversa tiene la forma de Kerr con Δ general (se usa en Hamilton–Jacobi):")
I(r'''ginv = {{-((r^2 + a^2)^2 - a^2 Del s2)/(Sig Del), 0, 0, -a (r^2 + a^2 - Del)/(Sig Del)},
   {0, Del/Sig, 0, 0}, {0, 0, 1/Sig, 0},
   {-a (r^2 + a^2 - Del)/(Sig Del), 0, 0, (Del - a^2 s2)/(Sig Del s2)}};
chequeo["g . g^-1 = 1", Simplify[g . ginv] - IdentityMatrix[4]]''')

# ======================================================================
S("2. El potencial vectorial diónico")
X("El potencial de Kerr–Newman con carga eléctrica y magnética (Carter 1968):")
F("A = −(Q_e r/Σ)(dt − a sin²θ dφ) + (Q_m cos θ/Σ)(a dt − (r² + a²) dφ)        (R.3)")
I(r'''Amu = {(-Qe r + a Qm Cos[\[Theta]])/Sig, 0, 0, (Qe r a s2 - Qm Cos[\[Theta]] (r^2 + a^2))/Sig};
{chequeo["a = 0: A_t = -Qe/r (convenci\[OAcute]n de la tesina)", (Amu[[1]] /. a -> 0) + Qe/r],
 chequeo["a = 0: A_\[Phi] = -Qm cos\[Theta]", (Amu[[4]] /. a -> 0) + Qm Cos[\[Theta]]]}''')
X("**¿Sigue siendo solución de Maxwell?** Las ecuaciones sin fuentes son ∂_μ(√−g F^μν) = 0 con "
  "√−g = Σ sin θ. Se comprueba que se cumplen **para cualquier Δ(r)**: Δ se cancela en √−g F^μν. Así que "
  "la quintaesencia no obliga a cambiar el potencial (esto puede tardar unos segundos):")
I(r'''Fdn = Table[D[Amu[[j]], X4[[i]]] - D[Amu[[i]], X4[[j]]], {i, 4}, {j, 4}];
Fup = ginv . Fdn . ginv;
maxwell = Table[Together[Sum[D[Sig Sin[\[Theta]] Fup[[m, n]], X4[[m]]], {m, 4}]], {n, 4}];
chequeo["\[PartialD]_\[Mu](\[Sqrt]-g F^\[Mu]\[Nu]) = 0 (los cuatro \[Nu])", maxwell]''')
N("Lo que **no** es exacto es el lado de Einstein: G_μν − 8πT_μν^(Maxwell) deja un tensor que se "
  "interpreta como un fluido anisótropo efectivo (la 'quintaesencia rotante'); no es el fluido de Kiselev "
  "original salvo en a = 0. Esto es común a todas las métricas de Newman–Janis con materia.")

# ======================================================================
S("3. Horizontes")
X("Los horizontes son los ceros de g^rr = Δ/Σ, es decir de Δ(r). Como Δ = r²B(r) + a², la ecuación es la "
  "**misma cúbica de la tesina con Q² → Q² + a²**:")
F("−γ r³ + r² − 2Mr + (Q² + a²) = 0   ⇒   r_− < r_+ < r_c        (R.4)")
I(r'''chequeo["\[CapitalDelta](r) = (r^2 Bst(r)) con Q^2 -> Q^2 + a^2", Del - (r^2 Bst[r] /. Q -> Sqrt[Q^2 + a^2])]''')
X("Así que las fórmulas de Cardano de la tesina sirven tal cual. El spin acerca r_− y r_+ (como la carga) y "
  "aleja un poco r_c. **Extremo**: Δ = Δ' = 0. De Δ' = −3γr² + 2r − 2M = 0 sale la raíz interior "
  "r_e = (1 − √(1 − 6γM))/(3γ), y el máximo de Q² + a² con horizonte de eventos es")
F("(Q² + a²)_máx = 2M r_e − r_e² + γ r_e³,    r_e = (M/(3γM))(1 − √(1 − 6γM))        (R.5)")
I(r'''re = (1 - Sqrt[1 - 6 \[Gamma] M])/(3 \[Gamma]);
c0max = 2 M re - re^2 + \[Gamma] re^3;
{chequeo["\[CapitalDelta]'(r_e) = 0", (D[Del, r] /. r -> re)],
 Series[c0max /. M -> 1, {\[Gamma], 0, 2}]}''')
X("Con γ → 0 se recupera el resultado de Kerr–Newman, Q² + a² ≤ M², corregido por la quintaesencia: "
  "(Q² + a²)_máx = M² + γM³ + … (la quintaesencia **permite más spin**).")
I(r'''par = {M -> 1, Q -> 0.8, \[Gamma] -> 0.05};
amax = Sqrt[c0max - Q^2] /. par;
hor[aa_] := Sort[N[r /. NSolve[(Del /. par /. a -> aa) == 0 && r > 0, r, Reals]]];
{amax, hor[0], hor[0.3], hor[0.6]}''')
X("Con los parámetros por defecto (Q = 0.8, γ = 0.05): a_máx = " + fmt(AN["defaults"]["a_max"]) +
  ". Con a = 0 vuelven r_− = 0.397391, r_+ = 1.810343, r_c = 17.792266.")
I(r'''chequeoN["a_max (Python: rot_analitico.py)", amax, ''' + repr(AN["defaults"]["a_max"]) + r''']''')
I(r'''Plot[Evaluate[Table[Del /. par /. a -> aa, {aa, {0, 0.3, 0.5, amax, 0.8}}]], {r, 0.05, 20},
 PlotRange -> {-3, 6}, ScalingFunctions -> {"Log", None},
 FrameLabel -> {"r/M", "\[CapitalDelta](r)"},
 PlotLegends -> {"a = 0", "a = 0.3", "a = 0.5", "a = a_max", "a = 0.8 (sin horizonte)"}]''')
I(r'''tabla = Table[{aa, Sequence @@ hor[aa]}, {aa, 0, 0.64, 0.01}];
ListLinePlot[{tabla[[All, {1, 2}]], tabla[[All, {1, 3}]]}, FrameLabel -> {"a/M", "r/M"}, Frame -> True,
 PlotLegends -> {"r_- (Cauchy)", "r_+ (eventos)"}]''')

# ======================================================================
S("4. Ergorregión")
X("El vector de Killing ∂_t deja de ser temporal donde g_tt = 0, es decir Δ = a² sin²θ. Multiplicando por "
  "−Σ es otra vez la cúbica estática, ahora con **Q² → Q² + a² cos²θ**:")
F("−γ r³ + r² − 2Mr + Q² + a² cos²θ = 0        (R.6)")
I(r'''{chequeo["-\[CapitalSigma] g_tt = r^2 Bst con Q^2 -> Q^2 + a^2 cos^2", -Sig g[[1, 1]] - (r^2 Bst[r] /. Q -> Sqrt[Q^2 + a^2 Cos[\[Theta]]^2])],
 chequeo["en el ecuador: g_tt = 0 <=> r = r_+ est\[AAcute]tico (no depende de a)", (Del - a^2 s2 /. \[Theta] -> Pi/2) - r^2 Bst[r]]}''')
X("Consecuencias: (i) en los polos la ergosuperficie toca el horizonte; (ii) en el ecuador está en el "
  "**horizonte de eventos estático** r_E(π/2) = 1.810343 para cualquier a; (iii) hay una **segunda "
  "ergorregión, cosmológica**, entre la raíz grande de (R.6) y r_c: como en Kerr–de Sitter, cerca del "
  "horizonte cosmológico ∂_t también es espacial. Es delgada: ~0.03M con a = 0.64.")
I(r'''With[{aa = 0.64, rp = hor[0.64][[2]]},
 RegionPlot[With[{rr = Sqrt[x^2 + z^2], c = z/Sqrt[x^2 + z^2]},
   (-\[Gamma] rr^3 + rr^2 - 2 M rr + Q^2 + aa^2 c^2 /. par) < 0 && rr > rp], {x, -2.4, 2.4}, {z, -2.4, 2.4},
  PlotPoints -> 80, PlotStyle -> Orange, FrameLabel -> {"r sin\[Theta]/M", "r cos\[Theta]/M"},
  Epilog -> {Black, Disk[{0, 0}, rp]}, PlotLabel -> "Ergorregi\[OAcute]n, a = 0.64"]]''')
X("Velocidad angular del horizonte (arrastre del sistema de referencia): Ω_H = −g_tφ/g_φφ en r_+:")
I(r'''OmegaH = Simplify[(-g[[1, 4]]/g[[4, 4]]) /. \[Gamma] -> (r^2 - 2 M r + a^2 + Q^2)/r^3];
chequeo["\[CapitalOmega]_H = a/(r_+^2 + a^2)", OmegaH - a/(r^2 + a^2)]''')

# ======================================================================
S("5. Hamilton–Jacobi y la constante de Carter")
X("Con P_μ = p_μ − qA_μ, p_t = −E, p_φ = L, la ecuación de Hamilton–Jacobi es g^μν P_μ P_ν = −m² (m = 1). "
  "La clave son dos identidades del potencial (R.3): la combinación que aparece con (r² + a²) sólo depende "
  "de r, y la que aparece con 1/sin²θ sólo de θ:")
I(r'''{chequeo["(r^2 + a^2) A_t + a A_\[Phi] = -Qe r", (r^2 + a^2) Amu[[1]] + a Amu[[4]] + Qe r],
 chequeo["A_\[Phi] + a sin^2\[Theta] A_t = -Qm cos\[Theta]", Amu[[4]] + a s2 Amu[[1]] + Qm Cos[\[Theta]]]}''')
I(r'''Pt = -En - q Amu[[1]]; Pph = L - q Amu[[4]];
Hsig = Sig (ginv[[1, 1]] Pt^2 + 2 ginv[[1, 4]] Pt Pph + ginv[[4, 4]] Pph^2 + ginv[[2, 2]] pr^2 + ginv[[3, 3]] pth^2 + 1);
Rr = ((r^2 + a^2) En - a L - q Qe r)^2;
Th = (L - a En s2 + q Qm Cos[\[Theta]])^2/s2;
chequeo["\[CapitalSigma](g^\[Mu]\[Nu]P P + 1) = -R(r)/\[CapitalDelta] + \[CapitalTheta](\[Theta]) + \[CapitalDelta] p_r^2 + p_\[Theta]^2 + r^2 + a^2 cos^2\[Theta]",
 Hsig - (-Rr/Del + Th + Del pr^2 + pth^2 + r^2 + a^2 Cos[\[Theta]]^2)]''')
X("Separando con la constante de Carter 𝒦:")
F("Δ p_r² = ((r² + a²)E − aL − qQ_e r)²/Δ − r² − 𝒦,     "
  "p_θ² = 𝒦 − (L − aE sin²θ + qQ_m cos θ)²/sin²θ − a² cos²θ        (R.7)")
F("Σ ṙ = ±√R(r),   R(r) = ((r² + a²)E − aL − qQ_e r)² − Δ (r² + 𝒦)        (R.8)")
X("Con a = 0 esto es exactamente la separación de la tesina (Cap. 3): el término angular "
  "(L + qQ_m cos θ)²/sin²θ es el de la ec. 3.22 (allí J ≡ L, K² ≡ 𝒦). **La separabilidad se conserva** "
  "para cualquier Q_e, Q_m, γ (y cualquier w): sólo hace falta que Δ dependa únicamente de r.")
SS("¿Cuándo se pierde?")
X("(1) Si el potencial no se 'rota' con la métrica. Por ejemplo, si se usa el potencial estático "
  "A = (−Q_e/r, 0, 0, −Q_m cos θ) en la métrica rotante, aparece un término cruzado r–θ:")
I(r'''Anr = {-Qe/r, 0, 0, -Qm Cos[\[Theta]]};
Hn = Sig (ginv[[1, 1]] (-En - q Anr[[1]])^2 + 2 ginv[[1, 4]] (-En - q Anr[[1]]) (L - q Anr[[4]]) + ginv[[4, 4]] (L - q Anr[[4]])^2);
cruz = Factor[Together[D[Hn, r, \[Theta]]]]''')
X("Su numerador es proporcional a **a q** (mezcla Q_e a cos²θ / r y Q_m a cos θ / Δ): con rotación y carga "
  "en la partícula ya no hay constante de Carter. (2) Si en Newman–Janis se complejifican las funciones "
  "de r (r → r + ia cos θ dentro de B), m(r) pasa a m(r, θ) y Δ depende de θ: la separabilidad se pierde "
  "incluso para geodésicas neutras (por eso se usa la variante de Azreg-Aïnou). (3) Con el potencial "
  "correcto (R.3) la separabilidad vale siempre, **pero** el plano ecuatorial deja de ser invariante si "
  "qQ_m ≠ 0:")
I(r'''ThFull = -(L - a En s2 + q Qm Cos[\[Theta]])^2/s2 - a^2 Cos[\[Theta]]^2;
chequeo["d\[CapitalTheta]/d\[Theta] (\[Pi]/2) = 2 q Qm (L - a E)", (D[ThFull, \[Theta]] /. \[Theta] -> Pi/2) - 2 q Qm (L - a En)]''')
N("Como en los Caps. 4 y 8: con qQ_m ≠ 0 el movimiento vive en un cono (θ_c ≠ π/2), con o sin rotación. "
  "Para las órbitas ecuatoriales y los QPOs se toma **qQ_m = 0** (Q_m = 0, o una partícula neutra); el "
  "monopolo sigue entrando en la métrica a través de Q².")

# ======================================================================
S("6. Órbitas circulares ecuatoriales")
X("En θ = π/2: g_tt = −B(r), g_tφ = −a(1 − B), g_φφ = r² + a² + a²(1 − B), A_t = −Q_e/r, A_φ = aQ_e/r. "
  "Para una partícula **neutra** la condición de equilibrio radial es g_tt' + 2g_tφ'Ω + g_φφ'Ω² = 0, cuya "
  "raíz prograda tiene forma cerrada:")
F("Ω_K = ±√(Mr − Q² − γr³/2) / (r² ± a√(Mr − Q² − γr³/2))        (R.9)")
I(r'''geq = g /. \[Theta] -> Pi/2;
sq = Sqrt[M r - Q^2 - \[Gamma] r^3/2];
fK[W_] := D[geq[[1, 1]], r] + 2 D[geq[[1, 4]], r] W + D[geq[[4, 4]], r] W^2;
{chequeo["\[CapitalOmega]_K prograda", Together[fK[sq/(r^2 + a sq)]]],
 chequeo["\[CapitalOmega]_K retr\[OAcute]grada", Together[fK[-sq/(r^2 - a sq)]]],
 chequeo["a = 0: \[CapitalOmega]_K^2 = B'/(2r) (tesina)", (sq/r^2)^2 - D[Bst[r], r]/(2 r)]}''')
X("Con a = 0, Q = γ = 0: Ω = √M/r^{3/2}; con γ = 0 es la fórmula de Kerr–Newman. Para una partícula "
  "**cargada** (κ = qQ_e) la condición de Euler–Lagrange para r = cte es")
F("u^t (g_tt' + 2 g_tφ' Ω + g_φφ' Ω²) = −2κ (1 − aΩ)/r²,    (u^t)⁻² = −(g_tt + 2g_tφ Ω + g_φφ Ω²)        (R.10)")
X("Al elevar al cuadrado queda una **cuártica en Ω**; se elige la raíz real que cumple el signo de (R.10) y "
  "está conectada con la kepleriana. Después E = −u^t(g_tt + g_tφΩ) + κ/r y L = u^t(g_tφ + g_φφΩ) + aκ/r.")
I(r'''circ[x0_?NumericQ, a0_, Q0_, k0_, G0_] := Module[{x, aa, QQ, k, G, gg, dg, f, nn, h, Ws, W, ut, En0, L0},
  {x, aa, QQ, k, G} = SetPrecision[{x0, a0, Q0, k0, G0}, 40];
  gg = {geq[[1, 1]], geq[[1, 4]], geq[[4, 4]]} /. {M -> 1, a -> aa, Q -> QQ, \[Gamma] -> G};
  dg = D[gg, r] /. r -> x; gg = gg /. r -> x;
  f = dg[[1]] + 2 dg[[2]] w + dg[[3]] w^2; nn = -(gg[[1]] + 2 gg[[2]] w + gg[[3]] w^2);
  h = k (1 - aa w)/x^2;
  Ws = Select[w /. NSolve[f^2 == 4 h^2 nn, w, Reals, WorkingPrecision -> 30],
    (# > 0 && (nn /. w -> #) > 0 && Abs[(f/Sqrt[nn] + 2 h) /. w -> #] < 10^-12) &];
  W = First[SortBy[Ws, Abs[# - (Sqrt[x - QQ^2 - G x^3/2]/(x^2 + aa Sqrt[x - QQ^2 - G x^3/2]))] &]];
  ut = 1/Sqrt[nn /. w -> W];
  En0 = -ut (gg[[1]] + gg[[2]] W) + k/x; L0 = ut (gg[[2]] + gg[[3]] W) + aa k/x;
  N[<|"W" -> W, "En" -> En0, "L" -> L0, "ut" -> ut|>, 20]]''')
X("**Comprobación independiente**: la órbita debe cumplir R = R' = 0 con R de (R.8) en el ecuador (𝒦 = (L − aE)²).")
I(r'''Req[x_, aa_, QQ_, k_, G_, En0_, L0_] := ((x^2 + aa^2) En0 - aa L0 - k x)^2 - (x^2 - 2 x + aa^2 + QQ^2 - G x^3) (x^2 + (L0 - aa En0)^2);
c1 = circ[9, 0.6, 0.3, 0.15, 0.001];
{c1, Req[y, 0.6, 0.3, 0.15, 0.001, c1["En"], c1["L"]] /. y -> 9, D[Req[y, 0.6, 0.3, 0.15, 0.001, c1["En"], c1["L"]], y] /. y -> 9}''')

# ======================================================================
S("7. ISCO y frecuencias epicíclicas")
X("Con H = ½ g^μν P_μ P_ν, las frecuencias de pequeñas oscilaciones medidas en el infinito son "
  "ω_i² = ∂_i²H/(g_ii (u^t)²). En la órbita circular R = R' = 0, así que sólo sobrevive R'', y la parte "
  "angular de (R.7) da la vertical:")
F("Ω_φ = u^φ/u^t,    Ω_r² = −R''(r)/(2 r⁴ (u^t)²),    Ω_θ² = [L² − a²(E² − 1)]/(r⁴ (u^t)²)        (R.11)")
X("Con a = 0, u^φ = L/r², así que Ω_θ = L/(r² u^t) = Ω_φ: **en el caso estático no hay precesión nodal** "
  "(resultado de la parte observacional). Con a ≠ 0 aparece Ω_nod = Ω_φ − Ω_θ ≈ 2aM/r³ en campo débil: la precesión de **Lense–Thirring**.")
I(r'''freqs[x_, aa_, QQ_, k_, G_] := Module[{c = circ[x, aa, QQ, k, G], En0, L0, ut, R2, gi},
  {En0, L0, ut} = {c["En"], c["L"], c["ut"]};
  R2 = D[Req[y, aa, QQ, k, G, En0, L0], {y, 2}] /. y -> x;
  {c["W"], Sqrt[-R2/(2 x^4 ut^2)], Sqrt[(L0^2 - aa^2 (En0^2 - 1))/(x^4 ut^2)]}]
kerrF[x_, aa_] := With[{Op = 1/(x^(3/2) + aa)},
  {Op, Op Sqrt[1 - 6/x + 8 aa/x^(3/2) - 3 aa^2/x^2], Op Sqrt[1 - 4 aa/x^(3/2) + 3 aa^2/x^2]}]''')
I(r'''{chequeoN["Kerr a = 0.5, r = 7: (\[CapitalOmega]_\[Phi], \[CapitalOmega]_r, \[CapitalOmega]_\[Theta]) vs Okazaki et al. 1987", freqs[7, 0.5, 0, 0, 0], kerrF[7, 0.5]],
 chequeoN["Kerr a = 0.9, r = 4", freqs[4, 0.9, 0, 0, 0], kerrF[4, 0.9]],
 chequeoN["a = 0 cargado: \[CapitalOmega]_\[Theta] = \[CapitalOmega]_\[Phi]", freqs[9, 0, 0.3, 0.15, 0.001][[3]], freqs[9, 0, 0.3, 0.15, 0.001][[1]]]}''')
X("Caso completo verificado en Python contra la **integración directa de las ecuaciones de Hamilton** "
  "(a = 0.6, Q = 0.3, qQ_e = 0.15, γ = 0.001, r = 9M; acuerdo 10⁻⁸):")
I(r'''chequeoN["(\[CapitalOmega]_r, \[CapitalOmega]_\[Theta]) vs Python", Rest[freqs[9, 0.6, 0.3, 0.15, 0.001]], {0.0218182905, 0.0315609090}]''')
SS("ISCO")
X("La ISCO es la raíz triple R = R' = R'' = 0. En Kerr se recupera la fórmula de Bardeen, Press y "
  "Teukolsky (1972).")
I(r'''isco[aa_, QQ_, k_, G_, x0_] := Module[{sol, c, p1, p2, p3, p4, y, e, l},
  {p1, p2, p3, p4} = SetPrecision[{aa, QQ, k, G}, 40];
  c = circ[x0, aa, QQ, k, G];
  sol = FindRoot[{Req[y, p1, p2, p3, p4, e, l] == 0, D[Req[y, p1, p2, p3, p4, e, l], y] == 0, D[Req[y, p1, p2, p3, p4, e, l], {y, 2}] == 0},
    {{y, SetPrecision[x0, 40]}, {e, SetPrecision[c["En"], 40]}, {l, SetPrecision[c["L"], 40]}}, WorkingPrecision -> 30];
  y /. sol]
bpt[aa_] := Module[{Z1 = 1 + (1 - aa^2)^(1/3) ((1 + aa)^(1/3) + (1 - aa)^(1/3)), Z2},
  Z2 = Sqrt[3 aa^2 + Z1^2]; 3 + Z2 - Sqrt[(3 - Z1) (3 + Z1 + 2 Z2)]]
{chequeoN["Kerr a = 0.5: ISCO vs BPT", isco[0.5, 0, 0, 0, 4.2], bpt[0.5]],
 chequeoN["a = 0.4, Q = 0.3, qQ = 0.15, \[Gamma] = 0.001 (Python 4.513383)", isco[0.4, 0.3, 0.15, 0.001, 4.5], 4.513383],
 chequeoN["RN extremo: ISCO = 4M", isco[0, 1, 0, 0, 4.1], 4]}''')
N("Cuidado al citar: el chequeo con Python se pasa a 7 cifras (4.513383), así que el ✔ aquí usa la "
  "tolerancia relativa de 10⁻⁸ sobre un número redondeado; si sale ⚠ con error ~10⁻⁷ es sólo el redondeo.")
X("Tabla (parámetros del Cap. 8: Q = 0.3, γ = 0.001). Con quintaesencia hay también un **radio estable "
  "exterior** (OSCO): las órbitas estables viven en una ventana [ISCO, OSCO]. La rotación agranda la "
  "ventana prograda por los dos lados:")
filas = [[f["q"], f["a"], round(f["isco_pro"], 5), round(f["osco_pro"], 4), round(f["isco_retro"], 5),
          round(f["osco_retro"], 4)] for f in AN["isco_cap8"]]
I("TableForm[" + str(filas).replace("[", "{").replace("]", "}").replace("e-", "*^-") +
  ''', TableHeadings -> {None, {"q", "a", "ISCO pro", "OSCO pro", "ISCO retro", "OSCO retro"}}]''')
I(r'''dat = Table[Prepend[32312.5/5.4 freqs[x, 0.29, 0.3, 0.15, 0.001], x], {x, 5., 22.5, 0.25}];
ListLogLogPlot[{dat[[All, {1, 2}]], dat[[All, {1, 3}]], dat[[All, {1, 4}]]}, Joined -> True, Frame -> True,
 BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 560,
 FrameLabel -> {"r/M", "\[Nu] [Hz]  (M = 5.4 M\[CircleDot])"},
 PlotLegends -> {"\[Nu]_\[Phi]", "\[Nu]_r", "\[Nu]_\[Theta]"}, PlotLabel -> "a = 0.29, Q = 0.3, q = 0.5, \[Gamma] = 0.001"]''')

# ======================================================================
if CON_MCMC:
    S("8. QPOs de GRO J1655-40 con spin")
    X("Modelo de precesión relativista completo (Stella y Vietri 1998–1999): ν_U = ν_φ, ν_L = ν_φ − ν_r y, "
      "ahora que hay rotación, el QPO de **baja frecuencia** tipo C es la precesión nodal ν_C = ν_φ − ν_θ. "
      "Motta et al. (2014) midieron los tres a la vez: **ν_C = 17.3 ± 0.1 Hz, ν_L = 298 ± 4 Hz, "
      "ν_U = 441 ± 2 Hz** y obtuvieron, en Kerr, M = 5.31 ± 0.07 M☉, a = 0.290 ± 0.003, r = 5.68 ± 0.04 M.")
    N("El encargo mencionaba 28.3 Hz para el QPO de baja frecuencia; el valor de Motta et al. (2014) es "
      "17.3 Hz (con su solución de Kerr el modelo da 17.5 Hz). En python/rot_mcmc.py el caso 'Kerr_C28' muestra "
      "lo que pasaría con 28.3 Hz: a ≈ " + f"{MC['GRO3|Kerr_C28']['a']['mediana']:.3f}" + ".")
    I(r'''nu0 = 32312.5;
    rp[Mbh_, x_, aa_, QQ_, k_, G_] := With[{f = freqs[x, aa, QQ, k, G]}, nu0/Mbh {f[[1]], f[[1]] - f[[2]], f[[1]] - f[[3]]}];
    rp[5.31, 5.68, 0.290, 0, 0, 0]''')
    mk = kerr["mejor"]
    X(f"Resultado del MCMC (emcee, prior M = 5.4 ± 0.3 M☉) en Kerr: M = {kerr['M']['mediana']:.3f} "
      f"(+{kerr['M']['mas']:.3f}/−{kerr['M']['menos']:.3f}), a = {kerr['a']['mediana']:.4f} "
      f"(+{kerr['a']['mas']:.4f}/−{kerr['a']['menos']:.4f}), r = {kerr['x']['mediana']:.3f} M; "
      f"χ²_mín = {kerr['chi2_min']:.2f}. Las frecuencias del mejor ajuste:")
    I(f"rp[{mk['M']}, {mk['x']}, {mk['a']}, 0, 0, 0]")
    I(r'''post = Import[FileNameJoin[{NotebookDirectory[], "..", "resultados", "posterior_GRO3_Kerr.csv"}], "CSV", HeaderLines -> 1];
    {Histogram[post[[All, 3]], 80, "PDF", FrameLabel -> {"a/M", "densidad"}, Frame -> True,
      Epilog -> {Red, Line[{{0.29, 0}, {0.29, 1000}}]}, PlotLabel -> "Kerr: posterior del spin"],
     ListPlot[post[[;; ;; 4, {3, 1}]], PlotStyle -> PointSize[0.003], FrameLabel -> {"a/M", "M [M\[CircleDot]]"}, Frame -> True]}''')
    fx = full
    X(f"Modelo completo (M, r, a, Q, qQ, γ): χ²_mín = {fx['chi2_min']:.2f}; a = {fx['a']['mediana']:.3f} "
      f"(+{fx['a']['mas']:.3f}/−{fx['a']['menos']:.3f}), Q/M < {fx['Q']['p95']:.2f}, "
      f"γM < {fx['G']['p95']:.1e} (95 %). Con tres frecuencias + la masa y seis parámetros el problema está "
      "degenerado, pero ν_C fija a con mucha fuerza: el spin es el parámetro que mejor se mide.")
    I(r'''postF = Import[FileNameJoin[{NotebookDirectory[], "..", "resultados", "posterior_GRO3_Full.csv"}], "CSV", HeaderLines -> 1];
    Grid[{{Histogram[postF[[All, 3]], 80, "PDF", FrameLabel -> {"a/M", ""}, Frame -> True],
       Histogram[postF[[All, 4]], 80, "PDF", FrameLabel -> {"Q/M", ""}, Frame -> True]},
      {Histogram[postF[[All, 5]], 80, "PDF", FrameLabel -> {"qQ/M", ""}, Frame -> True],
       Histogram[10^3 postF[[All, 6]], 80, "PDF", FrameLabel -> {"10^3 \[Gamma]M", ""}, Frame -> True]}}]''')

else:
    S("8. QPOs de GRO J1655-40 con spin")
    N("Pendiente: correr python/rot_mcmc.py y volver a generar este cuaderno.")

nb.escribir(AQUI / "Rotacion_KNdQ.nb")
