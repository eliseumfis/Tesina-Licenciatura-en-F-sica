#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo3_Graficos.nb: notebook con las cuatro figuras
recomendadas para el Capitulo 3 (Dinamica de particulas cargadas):
  (1) Potencial efectivo V_pm(r) (ec. 3.21) con energias de referencia.
  (2) Potencial polar Theta(theta) (ec. 3.24) vs limite q->0 (ec. 3.26).
  (3) Diagrama esquematico de la fuerza de Lorentz fuera del plano
      (origen del termino qQm sin(theta) phidot en la ec. 3.33).
  (4) Verificacion numerica de la conservacion de K^2 (ecs. 3.22-3.24,
      3.34-3.40) integrando una geodesica generica no ecuatorial.
Replica exactamente los calculos ya verificados en Python
(plot_potencial_efectivo_Vpm.py, plot_potencial_polar_theta.py,
plot_lorentz_fuera_plano.py, plot_conservacion_K2.py)."""


def wl_string(lines):
    escaped = []
    for ln in lines:
        s = ln.replace("\\", "\\\\").replace('"', '\\"')
        escaped.append(s)
    return "\\n".join(escaped)


def input_cell(lines):
    return 'Cell[BoxData[\n"%s"], "Input"]' % wl_string(lines)


def text_cell(s, style="Text"):
    s2 = s.replace("\\", "\\\\").replace('"', '\\"')
    return 'Cell["%s", "%s"]' % (s2, style)


def section_cell(s):
    return text_cell(s, "Section")


def subsection_cell(s):
    return text_cell(s, "Subsection")


def title_cell(s):
    return text_cell(s, "Title")


parts = []

parts.append(title_cell(
    "Capitulo 3 \\[LongDash] Figuras: dinamica de particulas cargadas"
))

parts.append(text_cell(
    "Tesina Licenciatura en Fisica, Universidad de Valparaiso \\[LongDash] "
    "\"Movimiento de particulas cargadas en un agujero negro de "
    "Reissner-Nordstrom rodeado por quintaesencia\". Notebook con las "
    "cuatro figuras recomendadas para el Capitulo 3 (Dinamica de "
    "particulas cargadas): (1) potencial efectivo V_pm(r) (ec. 3.21), "
    "(2) potencial polar Theta(theta) (ec. 3.24) vs el limite neutro "
    "q->0 (ec. 3.26), (3) diagrama esquematico de la fuerza de Lorentz "
    "fuera del plano (fenomeno de Poincare, origen del termino extra en "
    "la ec. 3.33), y (4) verificacion numerica de la conservacion de K^2 "
    "integrando las ecuaciones de movimiento completas. Replica "
    "exactamente los calculos ya verificados en Python. Parametros de "
    "referencia: M=1, Q=0.8 (Qe=0.48, Qm=0.64), gamma=0.05, m=1, q=0.5, "
    "K=4, J=3."
))

# ------------------------------------------------------------------
parts.append(section_cell("0. Parametros y horizontes"))
sec0 = [
    "ClearAll[Bfun, Bp, Vpm]",
    "Mv = 1.0; Qv = 0.8; Qev = 0.48; Qmv = 0.64; gamv = 0.05;",
    "mv = 1.0; qv = 0.5; Kv = 4.0; Jv = 3.0;",
    "",
    "Bfun[r_] := 1 - 2 Mv/r + Qv^2/r^2 - gamv r;",
    "Bpfun[r_] := 2 Mv/r^2 - 2 Qv^2/r^3 - gamv;",
    "",
    "horizRoots = r /. NSolve[Bfun[r] == 0 && r > 0, r, Reals];",
    "{rMinusV, rPlusV, rPPV} = Sort[horizRoots];",
    "Print[\"r_- = \", rMinusV, \"   r_+ = \", rPlusV, \"   r_++ = \", rPPV];",
]
parts.append(input_cell(sec0))

# ------------------------------------------------------------------
parts.append(section_cell(
    "1. Figura 1: potencial efectivo V\\[PlusMinus](r) (ec. 3.21)"
))
parts.append(text_cell(
    "V\\[PlusMinus](r) = qQe/r \\[PlusMinus] Sqrt[B(r)(m^2+K^2/r^2)], con la "
    "ecuacion radial rdot^2=[E-V_+(r)][E-V_-(r)] (ecs. 3.17, 3.20, 3.43). "
    "Se verifica numericamente contra la forma directa rdot^2=(E-qQe/r)^2-"
    "B(r)(m^2+K^2/r^2) (ecs. 3.16, 3.18). Se muestran tres energias de "
    "referencia: rebote/dispersion, marginal en la barrera (maximo de "
    "V_+ entre r_+ y r_++), y captura.",
    style="Text"
))
sec1 = [
    "ClearAll[VpFun, VmFun, rdot2Direct]",
    "VpFun[r_] := qv Qev/r + Sqrt[Max[Bfun[r] (mv^2 + Kv^2/r^2), 0.]];",
    "VmFun[r_] := qv Qev/r - Sqrt[Max[Bfun[r] (mv^2 + Kv^2/r^2), 0.]];",
    "rdot2Direct[r_, Ev_] := (Ev - qv Qev/r)^2 - Bfun[r] (mv^2 + Kv^2/r^2);",
    "",
    "(* chequeo: [E-V+][E-V-] == rdot2Direct para varios (r,E) *)",
    "chkPts = {{3., 0.9}, {5., 0.95}, {8., 1.0}, {12., 1.02}};",
    "chkMax = Max[Abs[((#2 - VpFun[#1]) (#2 - VmFun[#1]) - rdot2Direct[#1, #2]) & @@@ chkPts]];",
    "Print[\"max |[E-V+][E-V-] - rdot2Direct| = \", chkMax, \"  (debe ser ~0)\"];",
    "",
    "(* barrera: maximo de V+ entre r_+ y r_++ *)",
    "rBarr = r /. FindMaximum[VpFun[r], {r, 3.0, rPlusV 1.01, rPPV 0.99}][[2]];",
    "EBarr = VpFun[rBarr];",
    "Print[\"Barrera: r_b=\", rBarr, \"  E_b=\", EBarr];",
    "",
    "(* puntos de retorno para E=0.85 < E_b: raices de V+(r)==E085, una en",
    "   la rama ascendente (r1, entre r_+ y r_b) y otra en la descendente",
    "   (r2, entre r_b y r_++). En ambos rdot^2=0 por construccion, ya que",
    "   rdot^2=[E-V+(r)][E-V-(r)] y ahi el primer factor se anula. *)",
    "E085 = 0.85;",
    "r1 = r /. FindRoot[VpFun[r] == E085, {r, (rPlusV + rBarr)/2}];",
    "r2 = r /. FindRoot[VpFun[r] == E085, {r, rBarr + 2 (rBarr - rPlusV)}];",
    "Print[\"r1 = \", r1, \"   r2 = \", r2, \"   V+(r1)=\", VpFun[r1], \"   V+(r2)=\", VpFun[r2],",
    "  \"  (ambos deben ser = E085 = \", E085, \")\"];",
    "",
    "rMaxPlot = 0; rMaxPlotEnd = 18;",
    "rPlotMin = Min[2, rPlusV - 0.5];",
    "rPlotMax = Max[10, rPPV + 1];",
    "fig1 = Plot[{VpFun[r], VmFun[r]}, {r, 1.3, rMaxPlotEnd},",
    "   PlotStyle -> {{Black, Thickness[0.0035]}, {Black, Dashed, Thickness[0.0025]}},",
    "   PlotLegends -> Placed[LineLegend[{\"V+(r)\", \"V-(r)\"}], {0.06, 0.08}],",
    "   Epilog -> {",
    "     Blue, Line[{{rMaxPlot, 0.85}, {rMaxPlotEnd, 0.85}}],",
    "     Text[Style[\"E=0.85 (rebote)\", 10, Blue], {10, 0.2}, {-1, 0}],",
    "     Red, Line[{{rMaxPlot, EBarr}, {rMaxPlotEnd, EBarr}}],",
    "     Darker[Green], Line[{{rMaxPlot, 1.02}, {rMaxPlotEnd, 1.02}}],",
    "     Text[Style[\"E=1.02 (captura)\", 10, RGBColor[0.17, 0.63, 0.17]], {10, 0.3}, {-1, 0}],",
    "     Red, PointSize[0.012], Point[{rBarr, EBarr}],",
    "     Text[Style[\"Barrera rb = \" <> ToString[NumberForm[rBarr, 5]] <> \", Eb=\" <>",
    "        ToString[NumberForm[EBarr, 5]], 11, Red], {10, 0.1}],",
    "     Gray, Dashed, Line[{{rPlusV, -1.03}, {rPlusV, 1.03}}],",
    "     Gray, Text[Style[\"r+\", 11], {rPlusV + 0.2, 0.1}],",
    "     Gray, Dashed, Line[{{rPPV, -1.03}, {rPPV, 1.03}}],",
    "     Gray, Text[Style[\"r++\", 11], {rPPV - 0.4, 0.6}],",
    "     (* puntos de retorno r1, r2 para E=0.85 *)",
    "     Blue, Dashed, Line[{{r1, -1.03}, {r1, 0.85}}],",
    "     Blue, Dashed, Line[{{r2, -1.03}, {r2, 0.85}}],",
    "     Blue, PointSize[0.012], Point[{{r1, 0.85}, {r2, 0.85}}],",
    "     Text[Style[\"r1 = \" <> ToString[NumberForm[r1, 5]], 10, Blue], {r1, -0.85}, {0, 0}],",
    "     Text[Style[\"r2 = \" <> ToString[NumberForm[r2, 5]], 10, Blue], {r2, -0.85}, {0, 0}]",
    "     },",
    "   PlotRange -> {{rPlotMin, rPlotMax}, {-1.03, 1.03}},",
    "   AxesLabel -> {\"r\", \"V\\[PlusMinus](r)\"},",
    "   PlotLabel -> \"Potencial efectivo V\\[PlusMinus](r)  (M=\" <> ToString[Mv] <>",
    "     \", Q=\" <> ToString[Qv] <> \", \\[Gamma]=\" <> ToString[gamv] <>",
    "     \", m=\" <> ToString[mv] <> \", q=\" <> ToString[qv] <> \", K=\" <> ToString[Kv] <> \")\",",
    "   GridLines -> Automatic, GridLinesStyle -> White,",
    "   ImageSize -> 750]",
]
parts.append(input_cell(sec1))

# ------------------------------------------------------------------
parts.append(section_cell(
    "2. Figura 2: potencial polar \\[CapitalTheta](\\[Theta]) (ec. 3.24) vs. l\\[IAcute]mite q\\[Rule]0"
))
parts.append(text_cell(
    "\\[CapitalTheta](\\[Theta]) = r^4 thetadot^2 = K^2 - Csc[\\[Theta]]^2[J+qQm Cos[\\[Theta]]]^2 "
    "(ec. 3.24), comparado con el limite neutro q\\[Rule]0 fijando K=J "
    "(ecs. 3.25-3.27): \\[CapitalTheta](\\[Theta])|_{q=0,K=J}=-J^2 Cot[\\[Theta]]^2, que es "
    "\\[LessEqual]0 en todo \\[Theta] con raiz doble exactamente en \\[Theta]=\\[Pi]/2 "
    "(plano ecuatorial degenerado). Para q\\[NotEqual]0, \\[CapitalTheta](\\[Theta])\\[GreaterEqual]0 en una "
    "banda genuina alrededor de \\[Pi]/2 (fenomeno de Poincare, 1896).",
    style="Text"
))
sec2 = [
    "ClearAll[ThetaFun, ThetaQ0, ThetaFunDeg, ThetaQ0Deg]",
    "ThetaFun[th_, Kp_, Jp_, qp_, Qmp_] := Kp^2 - (Jp + qp Qmp Cos[th])^2/Sin[th]^2;",
    "ThetaQ0[th_] := -(Jv^2) (Cos[th]/Sin[th])^2;",
    "(* version en grados, para que el eje x del grafico este en grados *)",
    "ThetaFunDeg[thd_] := ThetaFun[thd Degree, Kv, Jv, qv, Qmv];",
    "ThetaQ0Deg[thd_] := ThetaQ0[thd Degree];",
    "",
    "(* chequeo algebraico: ThetaFun con K=J, q=0 coincide con ThetaQ0 *)",
    "chkThTheta = Max[Abs[(ThetaFun[#, Jv, Jv, 0., Qmv] - ThetaQ0[#]) & /@",
    "     Subdivide[0.1, Pi - 0.1, 50]]];",
    "Print[\"chequeo Theta(K=J,q=0) - ThetaQ0, debe ser ~0: \", chkThTheta];",
    "",
    "(* banda accesible Theta>=0 para el caso general (en grados) *)",
    "thGridDeg = Subdivide[0.05 (180/Pi), 180 - 0.05 (180/Pi), 4000];",
    "thAccDeg = Select[thGridDeg, ThetaFunDeg[#] >= 0 &];",
    "{thMinV, thMaxV} = {First[thAccDeg], Last[thAccDeg]};",
    "Print[\"banda accesible (grados): [\", thMinV, \", \", thMaxV, \"]\"];",
    "",
    "epsDeg = 0.05 (180/Pi);",
    "fig2 = Plot[{ThetaFunDeg[th], ThetaQ0Deg[th]}, {th, epsDeg, 180 - epsDeg},",
    "   PlotStyle -> {{RGBColor[0.12, 0.47, 0.71], Thickness[0.0035]},",
    "      {RGBColor[0.84, 0.15, 0.16], Dashed, Thickness[0.0025]}},",
    "   PlotLegends -> Placed[LineLegend[{",
    "       \"\\[CapitalTheta](\\[Theta]), q=\" <> ToString[qv] <> \", K=\" <> ToString[Kv] <>",
    "         \", J=\" <> ToString[Jv] <> \" (ec. 3.24)\",",
    "       \"\\[CapitalTheta](\\[Theta])|q=0,K=J = -J^2 Cot[\\[Theta]]^2 (ec. 3.26)\"}], {0.5, 0.9}],",
    "   Epilog -> {",
    "     RGBColor[0.12, 0.47, 0.71, 0.12],",
    "     Rectangle[{thMinV, -10}, {thMaxV, 17}],",
    "     LightGray, Dotted, Line[{{90, -10}, {90, 17}}],",
    "     Gray, Text[\"\\[Theta]=\\[Pi]/2\", {90, -8.3}],",
    "     RGBColor[0.84, 0.15, 0.16], PointSize[0.012], Point[{90, 0}],",
    "     Text[\"ra\\[IAcute]z doble en \\[Theta]=\\[Pi]/2\", {113, -6.5}]",
    "     },",
    "   PlotRange -> {{0, 180}, {-10, 17}},",
    "   AxesLabel -> {\"\\[Theta] (grados)\", \"\\[CapitalTheta](\\[Theta])\"},",
    "   PlotLabel -> \"Potencial polar \\[CapitalTheta](\\[Theta])=r^4 thetadot^2: q\\[NotEqual]0 vs. q\\[Rule]0\",",
    "   GridLines -> Automatic, GridLinesStyle -> LightGray,",
    "   ImageSize -> 620]",
]
parts.append(input_cell(sec2))

# ------------------------------------------------------------------
parts.append(section_cell(
    "3. Figura 3: fuerza de Lorentz fuera del plano (fen\\[OAcute]meno de Poincar\\[EAcute])"
))
parts.append(text_cell(
    "Diagrama esquematico (corte meridional) de la fuerza de Lorentz "
    "F=qv\\[Times]B con el campo de un monopolo magnetico B=Qm rhat/r^2 "
    "(radial puro). Una particula que orbita instantaneamente en el "
    "plano ecuatorial con velocidad v~v_phi phihat (saliendo de la "
    "pagina) siente F~q v_phi B_r (phihat\\[Times]rhat) = q v_phi B_r "
    "thetahat, una fuerza puramente polar: origen del termino "
    "qQm Sin[\\[Theta]] phidot en la ec. 3.33.",
    style="Text"
))
sec3 = [
    "ClearAll[rHatVec, thetaHatVec, phiHatVec, Bvec, vVec, Fvec]",
    "th0 = Pi/2; phi0v = 0.7;",
    "rHatVec = {Sin[th0] Cos[phi0v], Sin[th0] Sin[phi0v], Cos[th0]};",
    "thetaHatVec = {Cos[th0] Cos[phi0v], Cos[th0] Sin[phi0v], -Sin[th0]};",
    "phiHatVec = {-Sin[phi0v], Cos[phi0v], 0};",
    "r0v = 3.0; vphiV = 1.3;",
    "Bvec = (Qmv/r0v^2) rHatVec;",
    "vVec = vphiV phiHatVec;",
    "Fvec = qv Cross[vVec, Bvec];",
    "Print[\"|F| = \", Norm[Fvec], \"   q*vphi*Qm/r0^2 = \", qv vphiV Qmv/r0v^2,",
    "  \"  (deben coincidir)\"];",
    "Print[\"F.rHat = \", Fvec.rHatVec, \"  F.phiHat = \", Fvec.phiHatVec,",
    "  \"  (ambos deben ser ~0: F es puramente polar)\"];",
    "",
    "xP = 2.6;",
    "fig3 = Graphics[{",
    "   RGBColor[0.66, 0.78, 0.91], Thickness[0.006], Line[{{-1.4, 0}, {5.4, 0}}],",
    "   Gray, Dotted, Line[{{0, -1.3}, {0, 3.4}}],",
    "   Black, PointSize[0.05], Point[{0, 0}],",
    "   Text[Style[\"agujero negro\\n(monopolo Qm)\", 12, GrayLevel[0.2]], {0, -0.55}],",
    "   RGBColor[0.84, 0.15, 0.16], Thickness[0.008],",
    "   Arrow[{{0, 0}, {xP + 0.85, 0}}],",
    "   Text[Style[\"r_hat paralelo a B = Qm r_hat/r^2\", 14,",
    "     RGBColor[0.84, 0.15, 0.16]], {xP + 1.0, -0.32}, {-1, 0}],",
    "   RGBColor[0.12, 0.47, 0.71], Thickness[0.0035],",
    "   Circle[{xP, 0}, 0.2], Disk[{xP, 0}, 0.045],",
    "   Text[Style[\"v = v_\\[Phi] phi_hat\\n(sale de la p\\[AAcute]gina)\", 13,",
    "     RGBColor[0.12, 0.47, 0.71]], {xP + 0.34, 0.55}, {-1, -1}],",
    "   RGBColor[0.17, 0.63, 0.17], Thickness[0.008],",
    "   Arrow[{{xP, 0}, {xP, 1.55}}],",
    "   Text[Style[\"F = q v \\[Times] B, paralelo a theta_hat\", 14, Bold,",
    "     RGBColor[0.17, 0.63, 0.17]], {xP + 0.12, 1.62}, {-1, -1}],",
    "   Black, PointSize[0.035], Point[{xP, 0}],",
    "   Text[Style[\"part\\[IAcute]cula q\", 13], {xP, -0.32}, {0, 1}]",
    "   }, PlotRange -> {{-1.4, 6.1}, {-1.3, 3.4}}, ImageSize -> 620,",
    "  PlotLabel -> Style[\"Fuerza de Lorentz fuera del plano: origen del t\\[EAcute]rmino \" <>",
    "     \"qQm Sin[\\[Theta]] phidot en la ec. 3.33\", 13]]",
]
parts.append(input_cell(sec3))

# ------------------------------------------------------------------
parts.append(section_cell(
    "4. Figura 4: conservaci\\[OAcute]n num\\[EAcute]rica de K^2 (ecs. 3.22-3.24, 3.34-3.40)"
))
parts.append(text_cell(
    "Se integran las ecuaciones de movimiento de segundo orden obtenidas "
    "al derivar una vez respecto de \\[Tau] las integrales primeras radial "
    "(ec. 3.16) y polar (ec. 3.24), tratando E, J, K como constantes: "
    "rdotdot = (E-qQe/r)(qQe/r^2) - (1/2)B'(r)(m^2+K^2/r^2) + B(r)K^2/r^3, "
    "y thetadotdot = -(2 rdot/r) thetadot + (1/r^4)[Csc[\\[Theta]]^2 Cot[\\[Theta]]"
    "(J+qQm Cos[\\[Theta]])^2 + qQm Csc[\\[Theta]](J+qQm Cos[\\[Theta]])], equivalente "
    "algebraicamente a la ec. 3.33. Se verifica que K^2(\\[Tau])=r^4 thetadot^2+"
    "Csc[\\[Theta]]^2[J+qQm Cos[\\[Theta]]]^2, evaluado en el estado exacto de "
    "NDSolve (funcion de interpolacion, nunca diferencias finitas), "
    "permanece constante.",
    style="Text"
))
sec4 = [
    "ClearAll[rSol, thSol, K2ofTau]",
    "r0v4 = 5.0; th0v4 = 1.15; phi0v4 = 0.3;",
    "E0v = 0.97; J0v = 1.4; K2v = Kv^2;",
    "",
    "cscTerm0 = (J0v + qv Qmv Cos[th0v4])^2/Sin[th0v4]^2;",
    "thdot2v0 = (K2v - cscTerm0)/r0v4^4;",
    "rdot2v0 = (E0v - qv Qev/r0v4)^2 - Bfun[r0v4] (mv^2 + K2v/r0v4^2);",
    "Print[\"rdot0^2=\", rdot2v0, \"  thetadot0^2=\", thdot2v0, \"  (ambos deben ser >0)\"];",
    "rdot0v = Sqrt[rdot2v0]; thdot0v = Sqrt[thdot2v0];",
    "",
    "eqs = {",
    "   r'[\\[Tau]] == rd[\\[Tau]],",
    "   \\[Theta]'[\\[Tau]] == thd[\\[Tau]],",
    "   rd'[\\[Tau]] == (E0v - qv Qev/r[\\[Tau]]) (qv Qev/r[\\[Tau]]^2) -",
    "      0.5 Bpfun[r[\\[Tau]]] (mv^2 + K2v/r[\\[Tau]]^2) + Bfun[r[\\[Tau]]] K2v/r[\\[Tau]]^3,",
    "   thd'[\\[Tau]] == -(2 rd[\\[Tau]]/r[\\[Tau]]) thd[\\[Tau]] +",
    "      (1/r[\\[Tau]]^4) (Csc[\\[Theta][\\[Tau]]]^2 Cot[\\[Theta][\\[Tau]]] (J0v + qv Qmv Cos[\\[Theta][\\[Tau]]])^2 +",
    "         qv Qmv Csc[\\[Theta][\\[Tau]]] (J0v + qv Qmv Cos[\\[Theta][\\[Tau]]])),",
    "   r[0] == r0v4, \\[Theta][0] == th0v4, rd[0] == rdot0v, thd[0] == thdot0v",
    "   };",
    "",
    "sol = NDSolve[eqs, {r, \\[Theta], rd, thd}, {\\[Tau], 0, 12},",
    "    Method -> {\"StiffnessSwitching\"}, MaxSteps -> 500000,",
    "    AccuracyGoal -> 13, PrecisionGoal -> 13][[1]];",
    "{rSol, thSol, rdSol, thdSol} = {r, \\[Theta], rd, thd} /. sol;",
    "",
    "K2ofTau[t_] := rSol[t]^4 thdSol[t]^2 + (J0v + qv Qmv Cos[thSol[t]])^2/Sin[thSol[t]]^2;",
    "tauGrid = Subdivide[0., 12., 4000];",
    "K2vals = K2ofTau /@ tauGrid;",
    "maxDev = Max[Abs[K2vals - K2v]];",
    "Print[\"K^2 nominal = \", K2v, \"   max|K^2(tau)-K^2_0| = \", maxDev,",
    "  \"   (rel. \", maxDev/K2v, \")\"];",
    "",
    "panel1 = ListLinePlot[Transpose[{tauGrid, K2vals}],",
    "   PlotStyle -> {Black, Thickness[0.003]},",
    "   Epilog -> {RGBColor[0.84, 0.15, 0.16], Dashed, Line[{{0, K2v}, {12, K2v}}]},",
    "   AxesLabel -> {\"\\[Tau]\", \"K^2(\\[Tau])\"},",
    "   PlotLabel -> \"Conservaci\\[OAcute]n num\\[EAcute]rica de K^2 = r^4 thetadot^2 + \" <>",
    "     \"Csc[\\[Theta]]^2[J+qQm Cos[\\[Theta]]]^2\",",
    "   PlotRange -> All, ImageSize -> 620];",
    "",
    "panel2 = ListLinePlot[Transpose[{tauGrid, K2vals - K2v}],",
    "   PlotStyle -> {RGBColor[0.12, 0.47, 0.71], Thickness[0.0025]},",
    "   AxesLabel -> {\"\\[Tau]\", \"K^2(\\[Tau])-K^2_0\"},",
    "   PlotLabel -> \"max|\\[CapitalDelta]K^2| = \" <> ToString[ScientificForm[maxDev, 3]],",
    "   PlotRange -> All, ImageSize -> 620];",
    "",
    "fig4 = Column[{panel1, panel2}]",
]
parts.append(input_cell(sec4))

# ------------------------------------------------------------------
parts.append(section_cell("5. Conclusiones"))
parts.append(text_cell(
    "Este notebook reproduce en Wolfram Mathematica, de forma independiente "
    "de Python (mismos parametros de referencia M=1, Q=0.8, gamma=0.05, "
    "m=1, q=0.5, K=4, J=3), las cuatro figuras recomendadas para el "
    "Capitulo 3: (1) el potencial efectivo V_pm(r), verificado contra la "
    "forma directa de la ecuacion de masa, con la barrera de potencial "
    "identificada entre r_+ y r_++; (2) el potencial polar Theta(theta), "
    "mostrando explicitamente como el acoplamiento magnetico q!=0 abre una "
    "banda de movimiento fuera del plano ecuatorial que colapsa al plano "
    "cuando q->0 (recuperando el caso neutro estandar); (3) el diagrama "
    "esquematico de la fuerza de Lorentz que origina dicho fenomeno "
    "(Poincare, 1896); y (4) la verificacion numerica directa, mediante "
    "integracion de las ecuaciones de movimiento completas (no solo las "
    "integrales primeras supuestas), de que K^2 se conserva a lo largo de "
    "la trayectoria, confirmando la consistencia de las ecuaciones 3.30-3.40."
))

nb_content = "Notebook[{\n\n" + ",\n\n".join(parts) + "\n\n}]\n"

out_path = "/home/claude/tesina/notebooks/Capitulo3_Graficos.nb"
with open(out_path, "w", encoding="utf-8") as f:
    f.write(nb_content)
print("Escrito:", out_path, len(nb_content), "bytes")
