# -*- coding: utf-8 -*-
"""Genera RefsCaps_1_2_4_5_7_Apendices.nb, respaldo Mathematica de
refs_caps_1_2_4_5_7_apendices.tex (verificado antes en ../python/refs_caps_verificacion.py).
Uso (desde la raiz del repositorio):
    python TesinaParte2/caps_1_2_4_5_7_apendices/wolfram/gen_refs_caps.py
"""
import pathlib
import sys

AQUI = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(AQUI.parents[2] / "wolfram"))      # wolfram/nbgen.py (herramienta compartida)
from nbgen import Cuaderno

nb = Cuaderno()
nb.T("Respaldo: citas nuevas de los caps. 1, 2, 4, 5, 7 y apéndices")
nb.ST("Rindler ↔ quintaesencia, cono desarrollado, ergoesfera generalizada y fuerzas de marea")
nb.X("Convención de la tesina: **A_t = −Q_e/r**, **A_φ = −Q_m cos θ**, tiempo de Mino **dλ = dτ/r²**. "
     "Se usa `En` para la energía (no `E`). Cada sección se puede evaluar por separado.")
nb.I(r'''
Bf[r_, M_, Q_, gam_] := 1 - 2 M/r + Q^2/r^2 - gam r;
Vmas[r_, q_, Qe_, M_, Q_, gam_, m_, K_] := q Qe/r + Sqrt[Bf[r, M, Q, gam] (m^2 + K^2/r^2)];
''')

# ---------------------------------------------------------------------------
nb.S("1. Cap. 2: término de Rindler y deflexión débil")
nb.X("Grumiller (2010) y Carloni, Grumiller y Preis (2011) usan **K² = 1 − 2M/r + 2ar**. "
     "Comparando con **B(r) = 1 − 2M/r + Q²/r² − γr** se obtiene la aceleración de Rindler equivalente.")
nb.I(r'''
solA = Solve[1 - 2 M/r + 2 a r == 1 - 2 M/r - gam r, a][[1]]
''')
nb.X("Su corrección a la deflexión, **4M/r₀ (1 − a r₀²/2M)**, con ese valor de **a**:")
nb.I(r'''
Simplify[(4 M/r0 (1 - a r0^2/(2 M)) /. solA) - (4 M/r0 + gam r0)]
''')
nb.X("Chequeo numérico de la deflexión de un fotón con **Q = 0**: (du/dφ)² = 1/b² − u² + 2Mu³ + γu.")
nb.I(r'''
deflex[M_, gam_, b_] := Module[{F, uD},
  F[u_] := 1/b^2 - u^2 + 2 M u^3 + gam u;
  uD = u /. FindRoot[F[u] == 0, {u, 1/b}, WorkingPrecision -> 30];
  2 NIntegrate[2 uD s/Sqrt[F[uD (1 - s^2)]], {s, 0, 1}, WorkingPrecision -> 30, PrecisionGoal -> 15] - Pi];
{deflex[1, 10^-6, 10^3], N[4/10^3 + 10^-6 10^3]}
''')
nb.N("La diferencia es de segundo orden (≈ 15πM²/4b² ≈ 1.2×10⁻⁵): la corrección lineal es la misma, 4M/b + γb. "
     "En unidades físicas a = −γc²/2; la cota de radar |a| < 3 nm/s² da |γ| ≲ 6.7×10⁻²⁶ m⁻¹.")
nb.I(r'''
2 3*^-9/299792458.^2
''')
nb.X("Gravedad conforme de Weyl (Villanueva y Olivares 2013): **B = 1 − (2 − 3γ_W)/r − 3γ_W + γ_W r − k r²**, "
     "con el término lineal de signo opuesto (+γ_W r).")

# ---------------------------------------------------------------------------
nb.S("2. Cap. 5: el cono desarrollado (Lynden-Bell y Nouri-Zonoz)")
nb.X("Parámetros de la Fig. 4.2: M = 1, Q_e = 0.48, Q_m = 0.64, γ = 0.001, m = 1, q = −6, K = 10.")
nb.I(r'''
pars = {M -> 1, Qe -> 48/100, Qm -> 64/100, Q -> 8/10, gam -> 1/1000, m -> 1, q -> -6, K -> 10};
Jcal = Sqrt[K^2 + q^2 Qm^2] /. pars;
{sinThc, cosThc} = {K/Jcal, -q Qm/Jcal} /. pars;
{N[Jcal], N[ArcCos[cosThc]/Degree], N[sinThc]}
''')
nb.X("Órbita circular estable (sec. 8.2.1): **R = R′ = 0** con **R = (En − qQe/r)² − B (m² + K²/r²)**.")
nb.I(r'''
Rf[r_, En_] := ((En - q Qe/r)^2 - Bf[r, M, Q, gam] (m^2 + K^2/r^2)) /. pars;
sol0 = FindRoot[{Rf[r, En] == 0, D[Rf[r, En], r] == 0}, {{r, 23.7}, {En, 0.904}}, WorkingPrecision -> 30];
r0 = r /. sol0; En0 = En /. sol0;
wlam = r0^2 Sqrt[-(D[Rf[r, En0], {r, 2}] /. r -> r0)/2];
{r0, En0, 2 Pi (Jcal/wlam - 1), 2 Pi (K/wlam - 1) /. pars}
''')
nb.N("Δψ = 2.84137 rad coincide con la ec. 8.8 de la tesina. La segunda cifra es el avance en el plano desarrollado.")
nb.X("Órbita ligada de la figura: **En = 0.905558** (la leyenda dice 0.9056) da rp = 20.21 y ra = 28.60. "
     "Período radial en tiempo de Mino **Λ_r = 2∫ dr/√P₅** con **P₅ = r²[(En r − qQe)² − B(m²r² + K²)]**.")
nb.I(r'''
EnF = 905558/1000000;
P5f[r_] := (r^2 ((EnF r - q Qe)^2 - Bf[r, M, Q, gam] (m^2 r^2 + K^2))) /. pars;
{rp, ra} = r /. {FindRoot[P5f[r] == 0, {r, 20.2}, WorkingPrecision -> 30], FindRoot[P5f[r] == 0, {r, 28.6}, WorkingPrecision -> 30]};
Lr = 2 NIntegrate[1/Sqrt[P5f[(ra + rp)/2 + (ra - rp)/2 Cos[chi]]/(((ra - rp)/2)^2 Sin[chi]^2)], {chi, 0, Pi},
   WorkingPrecision -> 30, PrecisionGoal -> 14];
dpsi = Jcal Lr - 2 Pi; dpsit = (K /. pars) Lr - 2 Pi;
{rp, ra, Lr, dpsi, dpsit, (dpsi + 2 Pi) sinThc - (dpsit + 2 Pi), N[2 Pi (1 - sinThc)], N[2 Pi (1/sinThc - 1)]}
''')
nb.N("Sobre el cono, el azimut alrededor de 𝒥 avanza con dψ/dλ = 𝒥. Al desarrollar el cono, el ángulo plano es "
     "ψ̃ = ψ sin θ_c y avanza con dψ̃/dλ = K: la órbita desarrollada es la órbita plana con momento angular K. "
     "La brecha del cono desarrollado es 2π(1 − sin θ_c) ≈ 0.4176 rad (23.9°).")
nb.X("Chequeo independiente en un marco inclinado (**J = 6**): se integran las ecuaciones angulares de Euler-Lagrange en λ "
     "y se mide el giro de r̂ alrededor de 𝒥.")
nb.I(r'''
Jz = 6; th0 = 6/5;
sAng = NDSolve[{th''[l] == Sin[th[l]] Cos[th[l]] ph'[l]^2 + (q Qm /. pars) Sin[th[l]] ph'[l],
    ph'[l] == (Jz + (q Qm /. pars) Cos[th[l]])/Sin[th[l]]^2, th[0] == th0, ph[0] == 3/10,
    th'[0] == Sqrt[(K^2 /. pars) - (Jz + (q Qm /. pars) Cos[th0])^2/Sin[th0]^2]}, {th, ph}, {l, 0, 3},
   WorkingPrecision -> 25, PrecisionGoal -> 14, AccuracyGoal -> 14];
rhat[l_] := {Sin[th[l]] Cos[ph[l]], Sin[th[l]] Sin[ph[l]], Cos[th[l]]} /. sAng[[1]];
Jv[l_] := Cross[rhat[l], D[rhat[x], x] /. x -> l] - (q Qm /. pars) rhat[l];
{Jv[0.], Jv[2.5], Norm[Jv[1.]] - Jcal, rhat[1.7].Jv[0.]}
''')
nb.I(r'''
e3 = Jv[0.]/Norm[Jv[0.]];
tasa[l_] := e3.Cross[rhat[l], D[rhat[x], x] /. x -> l]/(1 - (rhat[l].e3)^2);
{tasa[0.4], tasa[2.2], N[Jcal], tasa[1.3] sinThc}
''')
nb.N("dψ/dλ = 𝒥 = 10.7119 y dψ̃/dλ = K = 10, como en la verificación en Python.")
nb.X("Figura: órbita desarrollada en el plano (r, ψ̃) con la brecha del cono.")
nb.I(r'''
sR = NDSolve[{rr''[l] == D[P5f[x], x]/2 /. x -> rr[l], rr[0] == rp, rr'[0] == 0}, rr, {l, 0, 4 Lr}];
Show[ParametricPlot[Evaluate[rr[l] {Cos[(K /. pars) l], Sin[(K /. pars) l]} /. sR], {l, 0, 4 Lr},
   PlotStyle -> Blue, AspectRatio -> 1, Frame -> True, PlotRange -> 31],
 Graphics[{GrayLevel[0.85], Disk[{0, 0}, 31, {2 Pi sinThc, 2 Pi}], Black, Dashed,
   Line[{{0, 0}, {31, 0}}], Line[{{0, 0}, 31 {Cos[2 Pi sinThc], Sin[2 Pi sinThc]}}]}],
 ParametricPlot[Evaluate[rr[l] {Cos[(K /. pars) l], Sin[(K /. pars) l]} /. sR], {l, 0, 4 Lr}, PlotStyle -> Blue]]
''')

# ---------------------------------------------------------------------------
nb.S("3. Cap. 7: ergoesfera generalizada")
nb.X("Parámetros por defecto (M = 1, Q = 0.8, Q_e = 0.48, γ = 0.05, m = 1). Con **qQ_e < 0**, "
     "**V₊(r₊) = qQ_e/r₊ < 0**. La región V₊ < 0 está acotada por **B (m²r² + K²) = q²Q_e²**.")
nb.I(r'''
def = {M -> 1, Q -> 8/10, Qe -> 48/100, gam -> 1/20, m -> 1};
hor = Sort[r /. NSolve[(r^2 Bf[r, M, Q, gam] /. def) == 0 && r > 0, r, WorkingPrecision -> 20]]
''')
nb.I(r'''
rErgo[qq_, KK_] := r /. FindRoot[(Bf[r, M, Q, gam] (m^2 r^2 + KK^2) /. def) == (qq Qe /. def)^2,
    {r, hor[[2]] + 0.05 + 0.4 Abs[qq]}, WorkingPrecision -> 20];
Table[{qq, N[qq (Qe /. def)/hor[[2]]], rErgo[qq, 0]}, {qq, {-1/2, -1, -2, -4}}]
''')
nb.I(r'''
{rErgo[-1, 4], NMaximize[{r^2 Bf[r, M, Q, gam] /. def, hor[[2]] < r < hor[[3]]}, r],
 Sqrt[First[NMaximize[{r^2 Bf[r, M, Q, gam] /. def, hor[[2]] < r < hor[[3]]}, r]]]/(Qe /. def)}
''')
nb.N("Para |q| > 12.2 toda la región estática r₊ < r < r₊₊ admite estados de energía negativa (con K = 0).")
nb.I(r'''
Plot[Evaluate[Table[Vmas[r, qq, Qe, M, Q, gam, m, 0] /. def, {qq, {0, -1, -2, -4}}]], {r, hor[[2]], hor[[3]]},
 PlotRange -> {-1.2, 1}, Frame -> True, FrameLabel -> {"r", "V+(r), K=0"},
 PlotLegends -> {"q=0", "q=-1", "q=-2", "q=-4"}, Epilog -> {Gray, Line[{{0, 0}, {20, 0}}]}]
''')

# ---------------------------------------------------------------------------
nb.S("4. Cap. 7: fuerzas de marea en caída radial")
nb.X("Riemann de la métrica estática y sus componentes de marea en el marco ortonormal estático.")
nb.I(r'''
f[r_] := 1 - 2 M/r + Q^2/r^2 - gam r;
xs = {t, r, th, ph}; g = DiagonalMatrix[{-f[r], 1/f[r], r^2, r^2 Sin[th]^2}]; gi = Inverse[g];
Chr = Table[Sum[gi[[a, d]] (D[g[[d, b]], xs[[c]]] + D[g[[d, c]], xs[[b]]] - D[g[[b, c]], xs[[d]]]), {d, 4}]/2,
   {a, 4}, {b, 4}, {c, 4}];
Riem[a_, b_, c_, d_] := D[Chr[[a, b, d]], xs[[c]]] - D[Chr[[a, b, c]], xs[[d]]] +
   Sum[Chr[[a, c, k]] Chr[[k, b, d]] - Chr[[a, d, k]] Chr[[k, b, c]], {k, 4}];
{Simplify[Riem[2, 1, 2, 1]/f[r] - f''[r]/2], Simplify[Riem[3, 1, 3, 1]/f[r] - f'[r]/(2 r)]}
''')
nb.I(r'''
Ar = Expand[-f''[r]/2]
At = Expand[-f'[r]/(2 r)]
''')
nb.N("La componente radial no depende de γ (el término lineal tiene segunda derivada nula). Con Q = 0 se recuperan las "
     "ecs. (4.4a)–(4.4c) de Uniyal et al. con ε = −2/3.")
nb.I(r'''
{Solve[Ar == 0, r], NSolve[(At /. {M -> 1, Q -> 8/10, gam -> 1/20}) == 0 && r > 0, r], Solve[(At /. Q -> 0) == 0, r]}
''')
nb.X("Partícula cargada (m = 1, K = 0): con la familia de Killing (traslaciones en t y rotaciones), "
     "**A_r = ½ d²/dr²[(En − qQe/r)² − B]** y **A_⊥ = r̈/r**.")
nb.I(r'''
W = ((En - q Qe/r)^2 - f[r])/2; rdd = D[W, r];
{Simplify[D[rdd, r] - (Ar - 2 En q Qe/r^3 + 3 q^2 Qe^2/r^4)], Simplify[rdd/r - (At + (En - q Qe/r) q Qe/r^3)]}
''')
nb.I(r'''
Plot[{r^3 Ar /. {M -> 1, Q -> 8/10}, r^3 At /. {M -> 1, Q -> 8/10, gam -> 1/20}}, {r, 0.3, 20},
 ScalingFunctions -> {"Log", None}, PlotRange -> {-3, 3}, Frame -> True,
 PlotLegends -> {"r^3 A_r", "r^3 A_perp"}, FrameLabel -> {"r", ""}]
''')

# ---------------------------------------------------------------------------
nb.S("5. Cap. 5: proyección sobre el cono y cuatro vistas (integración independiente)")
nb.X("Respaldo de **cap5_proyeccion_cono** y **cap5_cuatro_vistas** (../python/cap5_proyeccion_vistas.py). "
     "Las órbitas NO salen de la separación de variables: se integran las ecuaciones de Hamilton del superhamiltoniano "
     "completo en tiempo propio, en el marco original (J_z ≠ 𝒥). Parámetros de la Fig. 4.2: "
     "M = 1, Q_e = 0.48, Q_m = 0.64, γ = 0.001, m = 1.")
nb.I(r"""
Bc[r_] := 1 - 2/r + (8/10)^2/r^2 - r/1000;
Hc[r_, th_, pr_, pth_, En_, J_, q_] := 1/2 (-(En - q (48/100)/r)^2/Bc[r] + Bc[r] pr^2 + pth^2/r^2 +
     (J + q (64/100) Cos[th])^2/(r^2 Sin[th]^2));
Veff[r_, th_, J_, q_] := q (48/100)/r + Sqrt[Bc[r] (1 + (J + q (64/100) Cos[th])^2/(r^2 Sin[th]^2))];
orbita[q_, K_, En_, J_, r0_, th0_, tfin_] := First@NDSolve[{
    r'[s] == Bc[r[s]] pr[s], th'[s] == pth[s]/r[s]^2,
    ph'[s] == (J + q (64/100) Cos[th[s]])/(r[s]^2 Sin[th[s]]^2),
    pr'[s] == -D[Hc[x, th[s], pr[s], pth[s], En, J, q], x] /. x -> r[s],
    pth'[s] == -D[Hc[r[s], y, pr[s], pth[s], En, J, q], y] /. y -> th[s],
    r[0] == r0, th[0] == th0, ph[0] == 0, pr[0] == 0,
    pth[0] == Sqrt[K^2 - (J + q (64/100) Cos[th0])^2/Sin[th0]^2]},
   {r, th, ph, pr, pth}, {s, 0, tfin}, WorkingPrecision -> 20, PrecisionGoal -> 12, AccuracyGoal -> 12,
   MaxSteps -> Infinity];
retorno[q_, K_, En_, r0_] := r /. FindRoot[(En - q (48/100)/r)^2 - Bc[r] (1 + K^2/r^2) == 0, {r, r0},
    WorkingPrecision -> 20];
""")
nb.X("**Figura de la proyección.** Órbita de la Fig. 4.2 (q = −6, K = 10, En = 0.905558), con J_z = 5 en el marco "
     "original. En el marco z ∥ 𝒥, todos los puntos deben cumplir r̂·ê₃ = cos θ_c: la proyección (ρ, z) es una recta.")
nb.I(r"""
q = -6; K = 10; En = 905558/1000000; J = 5;
Jcal = Sqrt[K^2 + q^2 (64/100)^2]; thc = ArcCos[-q (64/100)/Jcal];
rp = retorno[q, K, En, 20.2]; ra = retorno[q, K, En, 28.6];
sol = orbita[q, K, En, J, rp, thc, 3000];
rh[s_] := {Sin[th[s]] Cos[ph[s]], Sin[th[s]] Sin[ph[s]], Cos[th[s]]} /. sol;
Lv[s_] := (pth[s] {-Sin[ph[s]], Cos[ph[s]], 0} - (J + q (64/100) Cos[th[s]])/Sin[th[s]] *
      {Cos[th[s]] Cos[ph[s]], Cos[th[s]] Sin[ph[s]], -Sin[th[s]]}) /. sol;
Jv[s_] := Lv[s] - q (64/100) rh[s];
e3 = Jv[0]/Norm[Jv[0]];
{"thetac (grados)" -> N[thc/Degree], "rp, ra" -> N[{rp, ra}],
 "max|rhat.e3 - cos thc|" -> Max[Table[Abs[rh[s].e3 - Cos[thc]], {s, 0, 3000, 5}]],
 "max|H + 1/2|" -> Max[Table[Abs[Hc[r[s], th[s], pr[s], pth[s], En, J, q] + 1/2] /. sol, {s, 0, 3000, 25}]],
 "deriva de Jcal" -> Max[Abs[Jv[2500] - Jv[0]]], "|Jcal| - sqrt(K^2+q^2Qm^2)" -> Norm[Jv[0]] - N[Jcal],
 "J_z" -> Jv[0][[3]]}
""")
nb.N("Valores en la nube: θ_c = 68.9932°, r_p = 20.21054, r_a = 28.59592, desvío de la recta 3×10⁻⁸, "
     "|H + 1/2| 6×10⁻⁹, deriva de 𝒥 4×10⁻⁹, J_z = 5. Python (DOP853, rtol 10⁻¹²) da desvío 5×10⁻¹².")
nb.I(r"""
e1 = Normalize[Cross[e3, {0, 0, 1}]]; e2 = Cross[e3, e1];
pts = Table[(r[s] /. sol) rh[s], {s, 0, 3000, 1}];
Show[ListLinePlot[{Norm[{#.e1, #.e2}], #.e3} & /@ pts, PlotStyle -> Thick],
 Plot[x Cot[thc], {x, 0, 30}, PlotStyle -> Dashed], AspectRatio -> Automatic, Frame -> True,
 FrameLabel -> {"rho", "z"}, PlotRange -> {{0, 32}, {-4, 30}}]
""")
nb.X("**Cuatro vistas.** Para q = 0 (K = 3.7, En = 0.9535) y q = +1 (K = 2.6, En = 0.97), con J_z = 0.55 𝒥 y θ₀ = θ_c. "
     "La órbita debe quedar en r_p ≤ r ≤ r_a, en la banda θ₁ ≤ θ ≤ θ₂ con θ₁,₂ = |θ_c ∓ arccos(J/𝒥)|, "
     "y cumplir En ≥ V_eff(r, θ) en todo momento. q = +2 no tiene órbitas ligadas con estos parámetros.")
nb.I(r"""
caso[q_, K_, En_, rg_, tfin_] := Module[{Jc, J, thc, al, rp, ra, sol, vals},
  Jc = Sqrt[K^2 + q^2 (64/100)^2]; J = 55/100 Jc; thc = ArcCos[-q (64/100)/Jc]; al = ArcCos[J/Jc];
  rp = retorno[q, K, En, rg[[1]]]; ra = retorno[q, K, En, rg[[2]]];
  sol = orbita[q, K, En, J, rp, thc, tfin];
  vals = Table[{r[s], th[s], pr[s], pth[s]} /. sol, {s, 0, tfin, tfin/3000}];
  {"q" -> q, "rp, ra" -> N[{rp, ra}], "r min, max" -> N[MinMax[vals[[All, 1]]]],
   "banda (grados)" -> N[{Abs[thc - al], thc + al}/Degree], "theta min, max" -> N[MinMax[vals[[All, 2]]]/Degree],
   "max|H + 1/2|" -> Max[Abs[Hc[#1, #2, #3, #4, En, J, q] + 1/2] & @@@ vals],
   "min(En - Veff)" -> Min[En - (Veff[#1, #2, J, q] & @@@ vals)]}];
{caso[0, 37/10, 9535/10000, {8.7, 17.4}, 1500], caso[1, 26/10, 97/100, {10.2, 13.9}, 1500]}
""")
nb.N("Valores en la nube: q = 0: r ∈ [8.68934, 17.45733], banda [33.367°, 146.633°], min(En − V_eff) = 1.5×10⁻⁵. "
     "q = +1: r ∈ [10.24264, 13.86043], banda [47.196°, 160.462°], min(En − V_eff) = 2.4×10⁻⁶. Coinciden con Python.")
nb.I(r"""
With[{q = 1, J = 55/100 Sqrt[(26/10)^2 + (64/100)^2], En = 97/100},
 RegionPlot[Sqrt[x^2 + z^2] > 1.61 && Veff[Sqrt[x^2 + z^2], ArcCos[z/Sqrt[x^2 + z^2]], J, q] <= En, {x, 0.01, 38}, {z, -38, 38},
  AspectRatio -> Automatic, PlotPoints -> 80, FrameLabel -> {"rho", "z"}]]
""")

nb.escribir(AQUI / "RefsCaps_1_2_4_5_7_Apendices.nb")
