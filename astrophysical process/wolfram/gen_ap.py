#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Genera los cuatro cuadernos comentados de 'astrophysical process' (estilo Clase 1A comentada)
con ../../wolfram/nbgen.py. Cada resultado se verifico antes en ../python/verificacion.py."""
import pathlib
import sys

AQUI = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parent.parent / "wolfram"))
from nbgen import Cuaderno  # noqa: E402

PREP = r'''ClearAll["Global`*"]
chequeo[etiqueta_, expr_] := Module[{s = FullSimplify[expr]},
  If[s === 0 || s === True || (ListQ[s] && Union[Flatten[{s}]] === {0}) || (ListQ[s] && Union[Flatten[{s}]] === {True}),
   Row[{Style["\[Checkmark] ", Darker@Green, Bold], etiqueta}],
   Row[{Style["\[WarningSign] ", Red, Bold], etiqueta, "   residuo: ", s}]]]
estilo = {BaseStyle -> {FontFamily -> "EB Garamond", FontSize -> 14}, ImageSize -> 600, Frame -> True, GridLines -> None};
cRojo = RGBColor[0.75, 0.22, 0.17]; cAzul = RGBColor[0.12, 0.35, 0.65]; cVerde = RGBColor[0.18, 0.55, 0.34];'''

METRICA = r'''Bf[r_] := 1 - 2 M/r + Q^2/r^2 - \[Gamma] r;
coords = {t, r, \[Theta], \[Phi]};
gdn = DiagonalMatrix[{-Bf[r], 1/Bf[r], r^2, r^2 Sin[\[Theta]]^2}];
gup = Inverse[gdn];
sqrtg = r^2 Sin[\[Theta]];
parDef = {M -> 1, Q -> 4/5, Qe -> 12/25, Qm -> 16/25, \[Gamma] -> 1/20, q -> 1/2, m -> 1};
parCap8 = {M -> 1, Q -> 3/10, Qe -> 18/100, Qm -> 24/100, \[Gamma] -> 1/1000, q -> 1/2, m -> 1};'''


def ap1():
    nb = Cuaderno(); T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I
    T("AP1 — Momento angular del campo y vector de Poincaré")
    ST("Astrophysical Processes aplicado a la tesina · Respaldo del Documento 1 (chequeos AP1.x)")
    X("Objetivo: mostrar que el término **−qQ_m r̂** del vector de Poincaré J⃗ = L⃗ − qQ_m r̂ es el "
      "**momento angular del campo electromagnético** cruzado carga–monopolo (Thomson 1904), y calcular "
      "qué fracción de él queda fuera de los horizontes en el agujero negro diónico con quintaesencia.")
    S("0. Preparación")
    X("`chequeo` responde ✔ si la expresión simplifica a cero (o a True). Se definen la métrica y los "
      "dos juegos de parámetros: por defecto y Cap. 8.")
    I(PREP); I(METRICA)
    S("1. La identidad vectorial (AP1.3)")
    X("Monopolo g en el origen, campo eléctrico **arbitrario** E⃗(x⃗). Se compara r⃗ × (E⃗ × B⃗) con "
      "g (E⃗·∇) r̂ componente a componente.")
    I(r'''X3 = {x, y, z}; rr = Sqrt[x^2 + y^2 + z^2]; rh = X3/rr;
Ev = {E1[x, y, z], E2[x, y, z], E3[x, y, z]}; Bv = g X3/rr^3;
lhs = Cross[X3, Cross[Ev, Bv]];
rhs = Table[g Sum[Ev[[j]] D[rh[[i]], X3[[j]]], {j, 3}], {i, 3}];
chequeo["AP1.3  r \[Times] (E \[Times] B) = g (E\[CenterDot]\[Del]) r\[CircumflexAccent]", Simplify[lhs - rhs]]''')
    F("r⃗ × (E⃗ × B⃗) = g (E⃗·∇) r̂        (3.3)")
    X("Integrando por partes con la ley de Gauss ∇·E⃗ = 4πq δ³(r⃗ − r⃗_q), el término de volumen da −qg r̂_q.")
    S("2. Momento angular dentro de una esfera de radio R")
    X("Carga en z = a. Fórmula cerrada (ec. 3.9) contra una integración numérica directa de "
      "(1/4π) ∫ (r⃗ × (E⃗ × B⃗))_z en la bola, en coordenadas esféricas (ya integrado en φ).")
    I(r'''LzCerrada[R_, a_] := If[R > a, -(1 - 2 a/(3 R)), -R^2/(3 a^2)];
dens[r_, th_, a_] := Module[{dx = r Sin[th], dz = r Cos[th] - a, d3, Ex, Ez},
   d3 = (dx^2 + dz^2)^(3/2); Ex = dx/d3; Ez = dz/d3;
   1/2 (Ez - Cos[th] (Sin[th] Ex + Cos[th] Ez)) r Sin[th]];
LzNum[R_, a_] := If[R > a,
   NIntegrate[dens[r, th, a], {r, 0, a, R}, {th, 0, Pi}, Method -> "LocalAdaptive", PrecisionGoal -> 7],
   NIntegrate[dens[r, th, a], {r, 0, R}, {th, 0, Pi}, PrecisionGoal -> 7]];
tabla = Table[{R, LzCerrada[R, 1.], LzNum[R, 1.]}, {R, {0.5, 0.9, 1.6, 4.}}];
TableForm[tabla, TableHeadings -> {None, {"R/a", "cerrada", "num\[EAcute]rica"}}]''')
    I(r'''chequeo["AP1.6  cerrada = cuadratura (4 radios)", Max[Abs[tabla[[All, 2]] - tabla[[All, 3]]]] < 10^-5]''')
    I(r'''Plot[-LzCerrada[R, 1], {R, 0, 8}, Sequence @@ estilo, PlotStyle -> {Black, AbsoluteThickness[2]},
 Epilog -> {cRojo, PointSize[0.015], Point[{#[[1]], -#[[3]]} & /@ tabla], Gray, Dashed, Line[{{0, 1}, {8, 1}}]},
 FrameLabel -> {"R/a", "-L_z(R)/qg"}, PlotLabel -> "Momento angular del campo dentro de la esfera"]''')
    S("3. Espacio curvo: T^t_φ y la ecuación de Maxwell (AP1.10–AP1.13)")
    I(r'''A = {-Phi[r, \[Theta]], 0, 0, -Qm Cos[\[Theta]]};
Fdn = Table[D[A[[b]], coords[[a]]] - D[A[[a]], coords[[b]]], {a, 4}, {b, 4}];
Fup = gup . Fdn . gup;
Ttphi = Sum[Fup[[1, al]] Fdn[[4, al]], {al, 4}]/(4 Pi);
chequeo["AP1.10  sqrt(-g) T^t_\[Phi] = (Qm/4\[Pi]) sin^2\[Theta] \[PartialD]_\[Theta]\[CapitalPhi]/B", sqrtg Ttphi - Qm/(4 Pi) Sin[\[Theta]]^2 D[Phi[r, \[Theta]], \[Theta]]/Bf[r]]''')
    I(r'''gauss = Sum[D[sqrtg Fup[[i, 1]], coords[[i]]], {i, 2, 4}];
chequeo["AP1.11  Gauss curvo", gauss - (Sin[\[Theta]] D[r^2 D[Phi[r, \[Theta]], r], r] + D[Sin[\[Theta]] D[Phi[r, \[Theta]], \[Theta]], \[Theta]]/Bf[r])]''')
    I(r'''chequeo["AP1.13  \[Integral] sin^2\[Theta] dP_l/d\[Theta] = -(4/3) \[Delta]_l1",
 Table[Integrate[Sin[\[Theta]]^2 D[LegendreP[l, Cos[\[Theta]]], \[Theta]], {\[Theta], 0, Pi}], {l, 0, 5}] - {0, -4/3, 0, 0, 0, 0}]''')
    F("J_z^campo = −(2Q_m/3) ∫ Φ₁(r)/B(r) dr = −qQ_m (1 − κ₊ − κ₊₊)        (4.8, 4.9)")
    S("4. Schwarzschild exacto (AP1.16–AP1.18)")
    I(r'''BS = 1 - 2 M/r; ode[f_] := D[r^2 D[f, r], r] - 2 f/BS;
PhiIn = r - 2 M; PhiOut = (r - 2 M) Log[1 - 2 M/r] + 2 M - 2 M^2/r;
Column[{chequeo["AP1.16  \[CapitalPhi]_in = r - 2M", ode[PhiIn]],
  chequeo["AP1.17  \[CapitalPhi]_out", ode[PhiOut]],
  chequeo["AP1.18  r^2 W = -4M^3", r^2 (PhiIn D[PhiOut, r] - D[PhiIn, r] PhiOut) + 4 M^3],
  Series[PhiOut /. M -> 1, {r, Infinity, 3}]}]''')
    I(r'''kappaS[r0_] := (r0 - 2) Log[1 - 2/r0] + 2 - 2/r0;
LogLinearPlot[kappaS[r0], {r0, 2.001, 100}, Sequence @@ estilo, PlotStyle -> {cRojo, AbsoluteThickness[2]},
 FrameLabel -> {"r0/M", "\[Kappa]_+"}, PlotLabel -> "Fracci\[OAcute]n absorbida por el horizonte (Schwarzschild exacto)"]''')
    S("5. Juego por defecto: modo dipolar numérico y fracciones")
    X("Se resuelve (r²Φ₁′)′ − 2Φ₁/B = −3q δ(r − r₀) con Φ₁(r₊) = Φ₁(r₊₊) = 0. Cada solución homogénea se "
      "arranca en su horizonte con Φ₁′ = 1 (y el término siguiente de la serie) y se empalma en r₀.")
    I(r'''hor = Sort[r /. NSolve[(r^2 Bf[r] /. parDef) == 0 && r > 0, r, WorkingPrecision -> 30]]
{rp, rpp} = hor[[{2, 3}]];''')
    I(r'''solH[rh_, sg_, r0_] := Module[{eps = 10^-8 rh, Bp = (D[Bf[r], r] /. parDef) /. r -> rh},
   NDSolveValue[{f'[r] == y[r]/r^2, y'[r] == 2 f[r]/(Bf[r] /. parDef), f[rh + sg eps] == sg eps,
     y[rh + sg eps] == rh^2 + 2/Bp sg eps}, {f, y}, {r, rh + sg eps, r0}, WorkingPrecision -> 25, PrecisionGoal -> 14]];
kappas[r0_] := Module[{a, b, c1, c2, qq = 1/2},
   a = solH[rp, 1, r0]; b = solH[rpp, -1, r0];
   {c1, c2} = LinearSolve[{{a[[1]][r0], -b[[1]][r0]}, {-a[[2]][r0], b[[2]][r0]}}, {0, -3 qq}];
   {c1 rp^2/(3 qq), -c2 rpp^2/(3 qq)}];
TableForm[Table[Prepend[N[#, 6], r0] &@{Sequence @@ kappas[r0], 1 - Total[kappas[r0]]}, {r0, {3, 6, 10}}],
 TableHeadings -> {None, {"r0", "\[Kappa]+", "\[Kappa]++", "fracci\[OAcute]n en el campo"}}]''')
    N("Python (verificacion.py) da para r₀ = 3, 6, 10: fracción en el campo 0.8683, 0.9108, 0.8018 "
      "(κ₊ = 0.1163, 0.0152, 0.0030; κ₊₊ = 0.0154, 0.0740, 0.1951).")
    nb.escribir(AQUI / "AP1_MomentoAngularCampo.nb")


def ap2():
    nb = Cuaderno(); T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I
    T("AP2 — Invariantes, dualidad y transformaciones")
    ST("Astrophysical Processes aplicado a la tesina · Respaldo del Documento 2 (chequeos AP2.x)")
    S("0. Preparación"); I(PREP); I(METRICA)
    S("1. Tensor de Faraday del dión e invariantes (AP2.3, AP2.4)")
    I(r'''Ad = {-Qe/r, 0, 0, -Qm Cos[\[Theta]]};
Fd = Table[D[Ad[[b]], coords[[a]]] - D[Ad[[a]], coords[[b]]], {a, 4}, {b, 4}];
Fdu = gup . Fd . gup;
I1 = Simplify[Total[Fd Fdu, 2]];
dual = Table[1/2 Sum[-LeviCivitaTensor[4][[a, b, c, d]]/sqrtg Fd[[c, d]], {c, 4}, {d, 4}], {a, 4}, {b, 4}];
I2 = Simplify[Total[Fd dual, 2]];
Column[{chequeo["AP2.3  F_\[Mu]\[Nu]F^\[Mu]\[Nu] = 2(Qm^2-Qe^2)/r^4", I1 - 2 (Qm^2 - Qe^2)/r^4],
  chequeo["AP2.4  F_\[Mu]\[Nu] *F^\[Mu]\[Nu] = 4 Qe Qm/r^4", I2 - 4 Qe Qm/r^4],
  chequeo["AP2.6  E_r = F_rt = Qe/r^2", Fd[[2, 1]] - Qe/r^2],
  chequeo["AP2.7  B_r = F_\[Theta]\[Phi]/(r^2 sin\[Theta]) = Qm/r^2", Fd[[3, 4]]/(r^2 Sin[\[Theta]]) - Qm/r^2]}]''')
    I(r'''T00 = (Sum[Fdu[[1, a]] Fd[[1, a]], {a, 4}] - I1/4)/(4 Pi);
chequeo["AP2.9  T^t_t = -Q^2/(8\[Pi] r^4): solo depende de Qe^2+Qm^2", T00 + (Qe^2 + Qm^2)/(8 Pi r^4)]''')
    I(r'''Plot[{-Cos[2 b], Sin[2 b]}, {b, 0, Pi/2}, Sequence @@ estilo, PlotStyle -> {cAzul, cRojo},
 FrameLabel -> {"\[Beta]_d", "invariante normalizado"}, PlotLegends -> {"(Qm^2-Qe^2)/Q^2", "2QeQm/Q^2"},
 Epilog -> {Gray, Dashed, Line[{{ArcTan[12/25, 16/25], -1}, {ArcTan[12/25, 16/25], 1}}]}]''')
    S("2. Dualidad: los invariantes k y μ (AP2.16, AP2.17)")
    I(r'''rot = {{Cos[\[Alpha]], -Sin[\[Alpha]]}, {Sin[\[Alpha]], Cos[\[Alpha]]}};
{qe2, qm2} = rot . {q, 0}; {Qe2, Qm2} = rot . {Qe, Qm};
Column[{chequeo["k = qe Qe + qm Qm invariante", qe2 Qe2 + qm2 Qm2 - q Qe],
  chequeo["\[Mu] = qe Qm - qm Qe invariante", qe2 Qm2 - qm2 Qe2 - q Qm]}]''')
    S("3. Campos en el sistema de la partícula (AP2.12–AP2.14)")
    I(r'''gm = 1/Sqrt[1 - v^2];
U = {gm/Sqrt[Bf[r]], 0, 0, gm v/(r Sin[\[Theta]])};
Ep = Fd . U;
chequeo["AP2.14  |E'|^2 = \[Gamma]^2 (Qe^2 + v^2 Qm^2)/r^4", Simplify[Ep . gup . Ep - gm^2 (Qe^2 + v^2 Qm^2)/r^4, 0 < v < 1 && r > 0]]''')
    I(r'''{EE, BB} = {Qe/r^2, Qm/r^2};
Eprime = {gm EE, gm v BB}; Bprime = {gm BB, -gm v EE};
Column[{chequeo["AP2.12  E'^2 - B'^2 = E^2 - B^2", Eprime . Eprime - Bprime . Bprime - (EE^2 - BB^2)],
  chequeo["AP2.13  E'\[CenterDot]B' = E\[CenterDot]B", Eprime . Bprime - EE BB]}]''')
    S("4. Corrimiento y radio estático")
    I(r'''rs = r /. FindRoot[(D[Bf[r], r] /. parDef) == 0, {r, 6}, WorkingPrecision -> 20]
{rs, Bf[rs] /. parDef}''')
    N("Python: r_s = 5.976322, B(r_s) = 0.384449 (por defecto); r_s = 44.676, B = 0.91060 (Cap. 8).")
    F("g = √(B(r)/B(r_obs)) / [γ (1 − v cos ψ)];   I_ν/ν³ invariante  ⇒  I_obs = g⁴ I_em")
    nb.escribir(AQUI / "AP2_InvariantesTransformaciones.nb")


def ap3():
    nb = Cuaderno(); T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I
    T("AP3 — Larmor covariante en el agujero negro diónico")
    ST("Astrophysical Processes aplicado a la tesina · Respaldo del Documento 3 (chequeos AP3.x)")
    S("0. Preparación"); I(PREP); I(METRICA)
    S("1. a^μ = (q/m) F^μ_ν u^ν y su norma (AP3.6)")
    I(r'''Ad = {-Qe/r, 0, 0, -Qm Cos[\[Theta]]};
Fd = Table[D[Ad[[b]], coords[[a]]] - D[Ad[[a]], coords[[b]]], {a, 4}, {b, 4}];
u = {td, rd, thd, phd};
au = (q/m) gup . Fd . u;
a2 = Simplify[au . gdn . au];
chequeo["AP3.6", a2 - (q/m)^2 (Qe^2/r^4 (Bf[r] td^2 - rd^2/Bf[r]) + Qm^2/r^2 (thd^2 + Sin[\[Theta]]^2 phd^2))]''')
    S("2. Uso de las constantes de movimiento (AP3.8–AP3.9)")
    I(r'''reglas = {td -> X/Bf[r], rd^2 -> X^2 - Bf[r] (1 + K^2/r^2)};
ele = Simplify[(Bf[r] td^2 - rd^2/Bf[r]) /. reglas];
chequeo["AP3.8  B tdot^2 - rdot^2/B = 1 + K^2/r^2", ele - (1 + K^2/r^2)]''')
    F("a_μ a^μ = (q/m)² [ Q_e²/r⁴ + Q² K²/r⁶ ]   (cualquier órbita)        (2.4)")
    S("3. Verificación con una órbita 3D integrada (Lorentz completo)")
    I(r'''p8 = parCap8 /. Rule[a_, b_] :> Rule[a, N[b]];
B8[r_] = Bf[r] /. p8; k8 = q Qe /. p8; mu8 = q Qm /. p8;
r0 = 12.; K0 = 4.3; th0 = Pi/2 - 0.3; rd0 = 0.02; thd0 = 0.3 K0/r0^2;
phd0 = Sqrt[K0^2/r0^4 - thd0^2]/Sin[th0]; X0 = Sqrt[rd0^2 + B8[r0] (1 + K0^2/r0^2)];
eqs = {t''[s] == -B8'[r[s]]/B8[r[s]] t'[s] r'[s] + k8/(B8[r[s]] r[s]^2) r'[s],
   r''[s] == -B8[r[s]] B8'[r[s]]/2 t'[s]^2 + B8'[r[s]]/(2 B8[r[s]]) r'[s]^2 + B8[r[s]] r[s] (\[Theta]'[s]^2 + Sin[\[Theta][s]]^2 \[Phi]'[s]^2) + B8[r[s]] k8/r[s]^2 t'[s],
   \[Theta]''[s] == -2/r[s] r'[s] \[Theta]'[s] + Sin[\[Theta][s]] Cos[\[Theta][s]] \[Phi]'[s]^2 + mu8 Sin[\[Theta][s]] \[Phi]'[s]/r[s]^2,
   \[Phi]''[s] == -2/r[s] r'[s] \[Phi]'[s] - 2 Cot[\[Theta][s]] \[Theta]'[s] \[Phi]'[s] - mu8/(Sin[\[Theta][s]] r[s]^2) \[Theta]'[s],
   t[0] == 0, r[0] == r0, \[Theta][0] == th0, \[Phi][0] == 0, t'[0] == X0/B8[r0], r'[0] == rd0, \[Theta]'[0] == thd0, \[Phi]'[0] == phd0};
sol = First@NDSolve[eqs, {t, r, \[Theta], \[Phi]}, {s, 0, 400}, PrecisionGoal -> 11, AccuracyGoal -> 12, MaxSteps -> Infinity];''')
    I(r'''a2num[s_] := ((q/m)^2 /. p8) ((Qe^2 /. p8)/r[s]^4 (B8[r[s]] t'[s]^2 - r'[s]^2/B8[r[s]]) + (Qm^2 /. p8)/r[s]^2 (\[Theta]'[s]^2 + Sin[\[Theta][s]]^2 \[Phi]'[s]^2)) /. sol;
a2cer[s_] := ((q/m)^2 /. p8) ((Qe^2 /. p8)/r[s]^4 + (Q^2 /. p8) K0^2/r[s]^6) /. sol;
err = Max[Table[Abs[a2num[s]/a2cer[s] - 1], {s, 0, 400, 8}]];
chequeo["AP3.9  f\[OAcute]rmula cerrada vs \[OAcute]rbita 3D (error < 10^-7)", err < 10^-7]''')
    I(r'''Plot[{2/3 a2cer[s] 10^5}, {s, 0, 400}, Sequence @@ estilo, PlotStyle -> cRojo,
 FrameLabel -> {"\[Tau]/M", "P\[CircumflexAccent] \[Times] 10^5"}, PlotLabel -> "Potencia de Larmor a lo largo de una \[OAcute]rbita con nutaci\[OAcute]n"]''')
    S("4. Órbitas circulares (cuadrática en w)")
    I(r'''circ[rr_, pp_] := Module[{b = Bf[r] /. pp /. r -> rr, db = D[Bf[r], r] /. pp /. r -> rr, k = q Qe /. pp, w, K, Em},
   w = Max[w /. NSolve[(db - 2 b/rr) w^2 - 2 k Sqrt[b]/rr^2 w + 2 b/rr == 0, w, Reals]];
   K = rr Sqrt[w^2 - 1]; Em = k/rr + Sqrt[b] w;
   {Em, K, w, K/(rr w), ((q^2 /. pp) ((Qe^2 /. pp)/rr^4 + (Q^2 /. pp) K^2/rr^6))}];
TableForm[Table[N[circ[rr, parCap8], 6], {rr, {6, 10, 20}}], TableHeadings -> {{6, 10, 20}, {"E", "K", "w = \[Gamma]", "v", "a^2 M^2"}}]''')
    N("Python: r = 6 → E = 0.941134, K = 3.24985, a²M² = 1.13433·10⁻⁵;  r = 10 → 0.951381, 3.50534, 1.08647·10⁻⁶.")
    I(r'''LogLogPlot[{circ[rr, parCap8][[5]]}, {rr, 3.0, 40}, Sequence @@ estilo, PlotStyle -> {Black, AbsoluteThickness[2]},
 FrameLabel -> {"r/M", "a^2 M^2"}, PlotLabel -> "Aceleraci\[OAcute]n propia en las \[OAcute]rbitas circulares (juego Cap. 8)"]''')
    F("dE_rad/dt = B(r) P,    P_rec(r_s) = P B(r)/B(r_s)")
    nb.escribir(AQUI / "AP3_LarmorCovariante.nb")


def ap4():
    nb = Cuaderno(); T, ST, S, SS, X, F, N, I = nb.T, nb.ST, nb.S, nb.SS, nb.X, nb.F, nb.N, nb.I
    T("AP4 — Ciclo-sincrotrón sobre el cono de Poincaré")
    ST("Astrophysical Processes aplicado a la tesina · Respaldo del Documento 4 (chequeos AP4.x)")
    S("0. Preparación"); I(PREP)
    S("1. Equilibrio sobre el cono y girofrecuencia (AP4.2, AP4.5)")
    I(r'''Jm = Sqrt[K^2 + mu^2]; cth = -mu/Jm; sth = K/Jm; phd = Jm/r^2;
Column[{chequeo["AP4.2  r^2 sin\[Theta]c cos\[Theta]c \[Phi]'^2 + \[Mu] sin\[Theta]c \[Phi]' = 0", r^2 sth cth phd^2 + mu sth phd],
  chequeo["AP4.5  \[CapitalOmega]_loc/\[Omega]_B = (\[Phi]'/\[Gamma])/(\[Mu]/(\[Gamma] r^2)) = 1/|cos\[Theta]c|", Simplify[(phd/g)/(mu/(g r^2)) - 1/Abs[cth], mu > 0 && K > 0]]}]''')
    S("2. Fórmula de Schott (AP4.10, AP4.11)")
    X("Se usa J′_ν = (J_{ν−1} − J_{ν+1})/2 y la serie exacta ∫₀ˣ J_ν = 2 Σ_k J_{ν+2k+1}(x), que converge "
      "rápido porque x = 2nβ < 2n (mucho más rápido que NIntegrate).")
    I(r'''dJ[nu_, x_] := (BesselJ[nu - 1, x] - BesselJ[nu + 1, x])/2;
intJ[nu_, x_?NumericQ] := 2 Total[BesselJ[nu + 2 Range[0, 60] + 1, x]];
Pn[n_, b_] := n/b (2 b^2 dJ[2 n, 2 n b] - (1 - b^2) intJ[2 n, 2 n b]);
Ptot[b_] := 2/3 b^2/(1 - b^2)^2;
TableForm[Table[{b, Total[Table[Pn[n, b], {n, 1, If[b < 0.6, 60, 150]}]], Ptot[b]}, {b, {0.2, 0.5, 0.8}}],
 TableHeadings -> {None, {"\[Beta]", "\[Sum] P_n", "(2/3)\[Gamma]^4\[Beta]^2"}}]''')
    I(r'''chequeo["AP4.11  \[Beta] -> 0: P_1 -> (2/3)\[Beta]^2", Abs[Pn[1, 0.01]/(2/3 0.01^2) - 1] < 10^-3]''')
    S("3. Envolvente sincrotrón (AP4.13, AP4.14)")
    I(r'''Fs[x_?NumericQ] := x NIntegrate[BesselK[5/3, s], {s, x, Infinity}];
Gs[x_] := x BesselK[2/3, x];
{NIntegrate[s^2/2 BesselK[5/3, s], {s, 0, Infinity}], 8 Pi/(9 Sqrt[3.])}  (* \[Integral]F dx, intercambiando el orden *)''')
    I(r'''b = 0.99; gg = 1/Sqrt[1 - b^2];
Table[{n, Pn[n, b]/(Sqrt[3]/(2 Pi) gg Fs[n/(1.5 gg^3)])}, {n, {5, 20, 60}}] // TableForm''')
    N("Python: cocientes Schott/envolvente = 0.953, 0.981, 0.989 en n = 5, 20, 60.")
    I(r'''LogLinearPlot[{Fs[x], Gs[x], Gs[x]/Fs[x]}, {x, 0.001, 8}, Sequence @@ estilo, PlotRange -> {0, 1.05},
 PlotStyle -> {Black, cAzul, {cRojo, Dashed}}, PlotLegends -> {"F(x)", "G(x)", "\[CapitalPi] = G/F"},
 FrameLabel -> {"x = \[Omega]/\[Omega]c", ""}, PlotLabel -> "Funciones del sincrotr\[OAcute]n"]''')
    S("4. Números físicos (M = 10 M_sun)")
    I(r'''tM = 6.674*^-11 10 1.98847*^30/2.99792458*^8^3;
nuB[r_, mu_] := mu/(2 Pi r^2)/tM;
{tM, nuB[6, 0.12]}''')
    N("Python: GM/c³ = 49.26 μs; ν_B(r = 6, μ = 0.12) = 10.77 Hz; fundamental de la ISCO en r_s: 220 Hz.")
    nb.escribir(AQUI / "AP4_CicloSincrotron.nb")


if __name__ == "__main__":
    ap1(); ap2(); ap3(); ap4()
    print("ok")
