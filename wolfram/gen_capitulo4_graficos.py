#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo4_Graficos.nb: notebook con las cinco figuras
recomendadas para el Capitulo 4 (Vector conservado de Poincare):
  (1) Diagrama del vector de Poincare J = L - qQm rhat (ecs. 4.9-4.14).
  (2) Componentes cartesianas de L(tau) (oscila) vs J(tau) (constante).
  (3) El cono invariante theta_c en dos marcos de referencia (J vs z).
  (4) theta_c en funcion de la carga q (ecs. 4.19-4.20), limite q->0.
  (5) Theta(theta) con raiz doble en theta_c (marco de J) vs Theta
      original (marco z canonico).
Replica exactamente los calculos ya verificados en Python
(plot_vector_poincare_diagrama.py, plot_L_vs_J_componentes.py,
plot_cono_invariante_3d.py, plot_theta_c_vs_q.py,
plot_Theta_raiz_doble.py)."""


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


def title_cell(s):
    return text_cell(s, "Title")


parts = []

parts.append(title_cell(
    "Capitulo 4 \\[LongDash] Figuras: vector conservado de Poincare"
))

parts.append(text_cell(
    "Tesina Licenciatura en Fisica, Universidad de Valparaiso \\[LongDash] "
    "\"Movimiento de particulas cargadas en un agujero negro de "
    "Reissner-Nordstrom rodeado por quintaesencia\". Notebook con las "
    "cinco figuras recomendadas para el Capitulo 4 (Vector conservado de "
    "Poincare): (1) diagrama del vector J=L-qQm rhat (ecs. 4.9-4.14), "
    "(2) componentes cartesianas de L(tau) vs J(tau), (3) el cono "
    "invariante theta_c en el marco de J vs el marco z original, "
    "(4) theta_c en funcion de la carga q y el limite q->0, y "
    "(5) Theta(theta) con raiz doble exactamente en theta_c. Replica "
    "exactamente los calculos ya verificados en Python. Parametros de "
    "referencia: M=1, Q=0.8 (Qe=0.48, Qm=0.64), gamma=0.05, m=1, q=0.5, "
    "K=4, J=3."
))

# ------------------------------------------------------------------
parts.append(section_cell("0. Parametros"))
sec0 = [
    "ClearAll[rHatV, thHatV, phHatV]",
    "Mv = 1.0; Qv = 0.8; Qev = 0.48; Qmv = 0.64; gamv = 0.05;",
    "mv = 1.0; qv = 0.5; Kv = 4.0; Jv = 3.0;",
    "Jcal = Sqrt[Kv^2 + qv^2 Qmv^2];",
    "Print[\"J_cal = |J vec| = Sqrt[K^2+q^2 Qm^2] = \", Jcal];",
    "",
    "rHatV[th_, ph_] := {Sin[th] Cos[ph], Sin[th] Sin[ph], Cos[th]};",
    "thHatV[th_, ph_] := {Cos[th] Cos[ph], Cos[th] Sin[ph], -Sin[th]};",
    "phHatV[th_, ph_] := {-Sin[ph], Cos[ph], 0};",
]
parts.append(input_cell(sec0))

# ------------------------------------------------------------------
parts.append(section_cell(
    "1. Figura 1: el vector de Poincare J = L - qQm rhat (ecs. 4.9-4.14)"
))
parts.append(text_cell(
    "Como L=r^2 thetadot phihat - r^2 sin(theta) phidot thetahat (ec. 4.3) "
    "es siempre perpendicular a rhat, L y -qQm rhat forman un triangulo "
    "rectangulo cuya hipotenusa es J: esto es exactamente la ec. 4.13, "
    "J^2=|L|^2-2qQm(L.rhat)+q^2Qm^2=|L|^2+q^2Qm^2 (el termino cruzado se "
    "anula). Se verifica |L|=K, L.rhat=0 y |J|=Sqrt[K^2+q^2Qm^2] en un "
    "punto generico de una trayectoria, y se dibuja el triangulo "
    "rectangulo (cateto qQm exagerado para que sea visible).",
    style="Text"
))
sec1 = [
    "ClearAll[LvecV, JvecV]",
    "th0 = 1.15; ph0 = 0.4; r0 = 5.0;",
    "phidot0 = (Jv + qv Qmv Cos[th0])/(r0^2 Sin[th0]^2);",
    "csc2term0 = (Jv + qv Qmv Cos[th0])^2/Sin[th0]^2;",
    "thetadot0 = Sqrt[Max[Kv^2 - csc2term0, 0.]]/r0^2;",
    "",
    "LthetaComp = -r0^2 Sin[th0] phidot0;",
    "LphiComp = r0^2 thetadot0;",
    "LvecV = LthetaComp thHatV[th0, ph0] + LphiComp phHatV[th0, ph0];",
    "",
    "Lmag = Norm[LvecV]; Ldotr = LvecV.rHatV[th0, ph0];",
    "Print[\"|L| = \", Lmag, \"  (debe ser K = \", Kv, \")\"];",
    "Print[\"L.rhat = \", Ldotr, \"  (debe ser ~0)\"];",
    "",
    "JvecV = LvecV - qv Qmv rHatV[th0, ph0];",
    "Jmag = Norm[JvecV];",
    "Print[\"|J| = \", Jmag, \"  (debe ser Sqrt[K^2+q^2Qm^2] = \", Jcal, \")\"];",
    "",
    "magExagg = 4.0;",
    "LmagPlot = Kv; qQmPlot = qv Qmv magExagg;",
    "Ltip = {LmagPlot, 0}; Jtip = {LmagPlot, qQmPlot};",
    "fig1 = Graphics[{",
    "   RGBColor[0.12, 0.47, 0.71], Thickness[0.008], Arrow[{{0, 0}, Ltip}],",
    "   Text[Style[\"L (|L|=K)\", 14, RGBColor[0.12, 0.47, 0.71]], {LmagPlot/2, -0.4}],",
    "   RGBColor[0.84, 0.15, 0.16], Thickness[0.008], Arrow[{Ltip, Jtip}],",
    "   Text[Style[\"-qQm r_hat\", 13, RGBColor[0.84, 0.15, 0.16]], {LmagPlot + 0.25, qQmPlot/2}, {-1, 0}],",
    "   RGBColor[0.17, 0.63, 0.17], Thickness[0.01], Arrow[{{0, 0}, Jtip}],",
    "   Text[Style[\"J = L - qQm r_hat\", 14, Bold, RGBColor[0.17, 0.63, 0.17]],",
    "     {Jtip[[1]]/2 - 0.3, Jtip[[2]]/2 + 0.4}],",
    "   Black, Line[{{LmagPlot - 0.35, 0}, {LmagPlot - 0.35, 0.35}, {LmagPlot, 0.35}}],",
    "   Text[Style[\"J = Sqrt[K^2+q^2Qm^2] = \" <> ToString[NumberForm[Jcal, 5]], 12],",
    "     {Jtip[[1]] + 0.2, Jtip[[2]] + 0.15}, {-1, -1}]",
    "   }, PlotRange -> {{-0.6, LmagPlot + 2.6}, {-2.7, qQmPlot + 1.0}},",
    "  ImageSize -> 620,",
    "  PlotLabel -> Style[\"Vector de Poincare J = L - qQm r_hat (ec. 4.12): \" <>",
    "     \"triangulo rectangulo, J^2=|L|^2+q^2Qm^2 (ec. 4.13)\", 13]]",
]
parts.append(input_cell(sec1))

# ------------------------------------------------------------------
parts.append(section_cell(
    "2. Figura 2: componentes cartesianas de L(tau) vs J(tau)"
))
parts.append(text_cell(
    "Se integra una geodesica generica no ecuatorial (mismas ecuaciones "
    "verificadas en el Capitulo 3) y se construyen L(tau) y J(tau)=L(tau)-"
    "qQm rhat(tau) en coordenadas cartesianas usando la ec. 4.3. Se "
    "verifica que cada componente de L(tau) oscila mientras que cada "
    "componente de J(tau) permanece constante (ec. 4.11: dJ/dtau=0 como "
    "ecuacion vectorial completa, no solo en magnitud).",
    style="Text"
))
sec2 = [
    "ClearAll[rSol2, thSol2, phSol2]",
    "r0v2 = 5.0; th0v2 = 1.15; ph0v2 = 0.3;",
    "E0v2 = 0.97; K2v2 = Kv^2;",
    "",
    "Bfun2[r_] := 1 - 2 Mv/r + Qv^2/r^2 - gamv r;",
    "Bpfun2[r_] := 2 Mv/r^2 - 2 Qv^2/r^3 - gamv;",
    "cscTerm0b = (Jv + qv Qmv Cos[th0v2])^2/Sin[th0v2]^2;",
    "thdot2v0b = (K2v2 - cscTerm0b)/r0v2^4;",
    "rdot2v0b = (E0v2 - qv Qev/r0v2)^2 - Bfun2[r0v2] (mv^2 + K2v2/r0v2^2);",
    "rdot0v2 = Sqrt[rdot2v0b]; thdot0v2 = Sqrt[thdot2v0b];",
    "",
    "eqs2 = {",
    "   r'[\\[Tau]] == rd[\\[Tau]],",
    "   \\[Theta]'[\\[Tau]] == thd[\\[Tau]],",
    "   \\[Phi]'[\\[Tau]] == (Jv + qv Qmv Cos[\\[Theta][\\[Tau]]])/(r[\\[Tau]]^2 Sin[\\[Theta][\\[Tau]]]^2),",
    "   rd'[\\[Tau]] == (E0v2 - qv Qev/r[\\[Tau]]) (qv Qev/r[\\[Tau]]^2) -",
    "      0.5 Bpfun2[r[\\[Tau]]] (mv^2 + K2v2/r[\\[Tau]]^2) + Bfun2[r[\\[Tau]]] K2v2/r[\\[Tau]]^3,",
    "   thd'[\\[Tau]] == -(2 rd[\\[Tau]]/r[\\[Tau]]) thd[\\[Tau]] +",
    "      (1/r[\\[Tau]]^4) (Csc[\\[Theta][\\[Tau]]]^2 Cot[\\[Theta][\\[Tau]]] (Jv + qv Qmv Cos[\\[Theta][\\[Tau]]])^2 +",
    "         qv Qmv Csc[\\[Theta][\\[Tau]]] (Jv + qv Qmv Cos[\\[Theta][\\[Tau]]])),",
    "   r[0] == r0v2, \\[Theta][0] == th0v2, \\[Phi][0] == ph0v2,",
    "   rd[0] == rdot0v2, thd[0] == thdot0v2",
    "   };",
    "",
    "sol2 = NDSolve[eqs2, {r, \\[Theta], \\[Phi], rd, thd}, {\\[Tau], 0, 15},",
    "    Method -> {\"StiffnessSwitching\"}, MaxSteps -> 500000,",
    "    AccuracyGoal -> 13, PrecisionGoal -> 13][[1]];",
    "{rSol2, thSol2, phSol2, rdSol2, thdSol2} = {r, \\[Theta], \\[Phi], rd, thd} /. sol2;",
    "",
    "tauGrid2 = Subdivide[0., 15., 3000];",
    "LcartOf[t_] := Module[{rr, th, ph, thd, phd, Lth, Lph},",
    "   rr = rSol2[t]; th = thSol2[t]; ph = phSol2[t]; thd = thdSol2[t];",
    "   phd = (Jv + qv Qmv Cos[th])/(rr^2 Sin[th]^2);",
    "   Lth = -rr^2 Sin[th] phd; Lph = rr^2 thd;",
    "   Lth thHatV[th, ph] + Lph phHatV[th, ph]];",
    "JcartOf[t_] := LcartOf[t] - qv Qmv rHatV[thSol2[t], phSol2[t]];",
    "",
    "Lvals = LcartOf /@ tauGrid2; Jvals = JcartOf /@ tauGrid2;",
    "LmagVals = Norm /@ Lvals; JmagVals = Norm /@ Jvals;",
    "Print[\"|L(tau)|: min=\", Min[LmagVals], \" max=\", Max[LmagVals], \"  (K=\", Kv, \")\"];",
    "Print[\"|J(tau)|: min=\", Min[JmagVals], \" max=\", Max[JmagVals], \"  (esperado \", Jcal, \")\"];",
    "Jstd = StandardDeviation[Transpose[Jvals]];",
    "Print[\"desviacion estandar componentes J: \", Jstd, \"  (deben ser ~0)\"];",
    "",
    "labelsXYZ = {\"x\", \"y\", \"z\"};",
    "panelsLJ = Table[",
    "   ListLinePlot[{",
    "     Transpose[{tauGrid2, Lvals[[All, i]]}],",
    "     Transpose[{tauGrid2, Jvals[[All, i]]}]},",
    "    PlotStyle -> {{RGBColor[0.12, 0.47, 0.71], Thickness[0.0025]},",
    "       {RGBColor[0.17, 0.63, 0.17], Thickness[0.0035]}},",
    "    PlotLegends -> If[i == 1, LineLegend[{\"L component (oscila)\", \"J component (constante)\"}], None],",
    "    AxesLabel -> {\"\\[Tau]\", labelsXYZ[[i]]},",
    "    PlotLabel -> \"componente \" <> labelsXYZ[[i]], PlotRange -> All, ImageSize -> 620],",
    "   {i, 1, 3}];",
    "fig2 = Column[panelsLJ]",
]
parts.append(input_cell(sec2))

# ------------------------------------------------------------------
parts.append(section_cell(
    "3. Figura 3: el cono invariante \\[Theta]_c en dos marcos de referencia"
))
parts.append(text_cell(
    "Usando tiempo tipo Mino \\[Lambda] (d\\[Lambda]=d\\[Tau]/r^2, ecs. 5.9-5.16), la "
    "precesion angular alrededor del cono es exactamente periodica sin "
    "depender del comportamiento radial: \\[Theta](\\[Lambda])=ArcCos[\\[Xi]0+A Cos[Jcal(\\[Lambda]-\\[Lambda]0)]] "
    "(ec. 5.16). Se verifica que el angulo entre rhat y el eje de J "
    "(direccion media de J(\\[Lambda]) calculada con la ec. 4.3) es EXACTAMENTE "
    "constante = \\[Theta]_c (ec. 4.19-4.20), mientras que el angulo entre rhat y "
    "z nutua entre dos valores (ec. 5.7): misma trayectoria, dos ejes.",
    style="Text"
))
sec3 = [
    "ClearAll[xi0m, Acalm, lamGrid, thLam, phLam]",
    "xi0m = -qv Qmv Jv/Jcal^2;",
    "Acalm = Kv Sqrt[Jcal^2 - Jv^2]/Jcal^2;",
    "Print[\"xi0 = \", xi0m, \"   A = \", Acalm, \"   J_cal = \", Jcal];",
    "",
    "periodM = 2 Pi/Jcal;",
    "nPeriods = 3.2;",
    "lamGrid = Subdivide[0., nPeriods periodM, 20000];",
    "xiLam = xi0m + Acalm Cos[Jcal lamGrid];",
    "thLam = ArcCos[Clip[xiLam, {-1, 1}]];",
    "dphidlam = (Jv + qv Qmv Cos[thLam])/Sin[thLam]^2;",
    "trapzInc = Differences[lamGrid] (Most[dphidlam] + Rest[dphidlam])/2;",
    "phLam = Prepend[Accumulate[trapzInc], 0.];",
    "",
    "posdirLam = Transpose[{Sin[thLam] Cos[phLam], Sin[thLam] Sin[phLam], Cos[thLam]}];",
    "dxidlam = -Acalm Jcal Sin[Jcal lamGrid];",
    "r2thetadot = -dxidlam/Sin[thLam];",
    "r2sinthPhidot = (Jv + qv Qmv Cos[thLam])/Sin[thLam];",
    "LcartLam = Table[",
    "   (-r2sinthPhidot[[i]]) thHatV[thLam[[i]], phLam[[i]]] +",
    "     r2thetadot[[i]] phHatV[thLam[[i]], phLam[[i]]], {i, Length[lamGrid]}];",
    "JcartLam = LcartLam - qv Qmv posdirLam;",
    "",
    "thcFormula = ArcCos[-qv Qmv/Jcal];",
    "JhatM = Normalize[Mean[JcartLam]];",
    "cosThcVals = posdirLam.JhatM;",
    "thcDegVals = ArcCos[Clip[cosThcVals, {-1, 1}]] (180/Pi);",
    "Print[\"angulo(rhat,Jhat): min=\", Min[thcDegVals], \" max=\", Max[thcDegVals],",
    "  \" grados   (formula ec. 4.19-4.20: \", thcFormula (180/Pi), \")\"];",
    "",
    "cosThzVals = posdirLam.{0, 0, 1};",
    "thzDegVals = ArcCos[Clip[cosThzVals, {-1, 1}]] (180/Pi);",
    "Print[\"angulo(rhat,z): min=\", Min[thzDegVals], \" max=\", Max[thzDegVals], \" grados (nutacion)\"];",
    "",
    "(* rotacion Jhat->z (Rodrigues) para dibujar el marco alineado con J *)",
    "rotToZ[vh_] := Module[{z = {0, 0, 1.}, v, s, c, vx},",
    "   v = Cross[vh, z]; s = Norm[v]; c = vh.z;",
    "   If[s < 10^-12, Return[If[c > 0, IdentityMatrix[3], -IdentityMatrix[3]]]];",
    "   vx = {{0, -v[[3]], v[[2]]}, {v[[3]], 0, -v[[1]]}, {-v[[2]], v[[1]], 0}};",
    "   IdentityMatrix[3] + vx + vx.vx ((1 - c)/s^2)];",
    "RmatM = rotToZ[JhatM];",
    "posdirJframe = # . Transpose[RmatM] & /@ posdirLam;",
    "",
    "hcone = 1.15;",
    "coneWire[thcRad_, col_] := Module[{nrim = 100, rim, u},",
    "   u = Subdivide[0., 2 Pi, nrim];",
    "   rim = Transpose[{hcone Sin[thcRad] Cos[u], hcone Sin[thcRad] Sin[u],",
    "       hcone Cos[thcRad] ConstantArray[1, Length[u]]}];",
    "   {col, Line[rim], Table[{col, Line[{{0, 0, 0}, {hcone Sin[thcRad] Cos[uu],",
    "         hcone Sin[thcRad] Sin[uu], hcone Cos[thcRad]}}]}, {uu, Subdivide[0., 2 Pi, 13]}]}];",
    "",
    "trajA = posdirJframe hcone; trajB = posdirLam hcone;",
    "panelA = Graphics3D[{",
    "    coneWire[thcFormula, RGBColor[0.62, 0.79, 0.88]],",
    "    RGBColor[0.84, 0.15, 0.16], Thickness[0.004], Line[trajA],",
    "    Black, PointSize[0.03], Point[{0, 0, 0}]},",
    "   PlotRange -> {{-hcone, hcone}, {-hcone, hcone}, {-0.1, hcone 1.4}},",
    "   Boxed -> False, Axes -> False, ImageSize -> 480,",
    "   ViewPoint -> {1.3, -2.4, 1.6},",
    "   PlotLabel -> Style[\"Marco de J: cono perfecto, \\[Theta]_c=\" <>",
    "      ToString[NumberForm[thcFormula (180/Pi), 5]] <> \" grados, sin nutacion\", 11]];",
    "panelB = Graphics3D[{",
    "    coneWire[Min[thzDegVals] Pi/180, RGBColor[0.62, 0.79, 0.88]],",
    "    coneWire[Max[thzDegVals] Pi/180, RGBColor[0.99, 0.68, 0.38]],",
    "    RGBColor[0.84, 0.15, 0.16], Thickness[0.004], Line[trajB],",
    "    Black, PointSize[0.03], Point[{0, 0, 0}]},",
    "   PlotRange -> {{-hcone, hcone}, {-hcone, hcone}, {-hcone 1.4, hcone 1.4}},",
    "   Boxed -> False, Axes -> False, ImageSize -> 480,",
    "   ViewPoint -> {1.3, -2.4, 1.1},",
    "   PlotLabel -> Style[\"Marco z original: \\[Theta] nutua entre \" <>",
    "      ToString[NumberForm[Min[thzDegVals], 5]] <> \" y \" <>",
    "      ToString[NumberForm[Max[thzDegVals], 5]] <> \" grados (cap. 5)\", 11]];",
    "fig3 = Row[{panelA, panelB}]",
]
parts.append(input_cell(sec3))

# ------------------------------------------------------------------
parts.append(section_cell(
    "4. Figura 4: \\[Theta]_c en funcion de la carga q (ecs. 4.19-4.20)"
))
parts.append(text_cell(
    "cos(\\[Theta]_c) = -qQm/Jcal(q), Jcal(q)=Sqrt[K^2+q^2 Qm^2] (ec. 4.19-4.20). "
    "Muestra como el cono invariante se abre/cierra con q, con el limite "
    "q\\[Rule]0 recuperando \\[Theta]_c\\[Rule]\\[Pi]/2 (plano ecuatorial, ec. 4.17): sin "
    "acoplamiento carga-campo magnetico el vector de Poincare colapsa a L "
    "y el eje invariante vuelve a ser z.",
    style="Text"
))
sec4 = [
    "ClearAll[thetaCofQ]",
    "thetaCofQ[qp_] := ArcCos[-qp Qmv/Sqrt[Kv^2 + qp^2 Qmv^2]] (180/Pi);",
    "thcRefV = thetaCofQ[qv];",
    "Print[\"theta_c(q=\", qv, \") = \", thcRefV, \" grados\"];",
    "thcQ0V = thetaCofQ[10^-9];",
    "Print[\"theta_c(q->0) = \", thcQ0V, \" grados (debe -> 90)\"];",
    "",
    "fig4 = Plot[thetaCofQ[qp], {qp, -4, 4},",
    "   PlotStyle -> {RGBColor[0.17, 0.63, 0.17], Thickness[0.004]},",
    "   Epilog -> {",
    "     LightGray, Dashed, Line[{{-4, 90}, {4, 90}}], Line[{{0, 0}, {0, 180}}],",
    "     RGBColor[0.84, 0.15, 0.16], PointSize[0.02], Point[{qv, thcRefV}],",
    "     Text[Style[\"q=\" <> ToString[qv] <> \", theta_c=\" <>",
    "        ToString[NumberForm[thcRefV, 5]] <> \" (figuras 1-3)\", 11,",
    "       RGBColor[0.84, 0.15, 0.16]], {qv + 0.2, thcRefV + 8}, {-1, 0}],",
    "     Gray, PointSize[0.016], Point[{0, 90}],",
    "     Text[Style[\"q->0: theta_c->90 (plano ecuatorial, cap. 3)\", 11, Gray],",
    "       {-3.9, 70}, {-1, 0}]",
    "     },",
    "   PlotRange -> {{-4, 4}, {0, 180}},",
    "   AxesLabel -> {\"q\", \"\\[Theta]_c (grados)\"},",
    "   PlotLabel -> \"Semiangulo del cono invariante theta_c vs. carga q (ec. 4.19-4.20)\",",
    "   GridLines -> Automatic, GridLinesStyle -> LightGray, ImageSize -> 650]",
]
parts.append(input_cell(sec4))

# ------------------------------------------------------------------
parts.append(section_cell(
    "5. Figura 5: \\[CapitalTheta](\\[Theta]) con ra\\[IAcute]z doble en \\[Theta]_c"
))
parts.append(text_cell(
    "La funcion Theta(theta)=K^2-Csc[theta]^2[J+qQm Cos[theta]]^2 (ec. "
    "3.24/5.1), evaluada con la constante J canonica reemplazada por Jcal "
    "(proyeccion de J vec sobre su propio eje, es decir su magnitud), "
    "tiene una raiz DOBLE exactamente en theta_c: Theta(theta_c;Jcal)=0 y "
    "Theta'(theta_c;Jcal)=0. Se contrasta con Theta(theta) original (J "
    "canonico), que en theta_c no se anula, y con la banda accesible "
    "original [theta1,theta2] (ecs. 5.6-5.7).",
    style="Text"
))
sec5 = [
    "ClearAll[ThetaOfTh]",
    "ThetaOfTh[th_, Jp_] := Kv^2 - (Jp + qv Qmv Cos[th])^2/Sin[th]^2;",
    "thcRad5 = ArcCos[-qv Qmv/Jcal];",
    "ThetaRotAtC = ThetaOfTh[thcRad5, Jcal];",
    "dThetaRotAtC = (ThetaOfTh[thcRad5 + 10^-6, Jcal] - ThetaOfTh[thcRad5 - 10^-6, Jcal])/(2 10^-6);",
    "ThetaOrigAtC = ThetaOfTh[thcRad5, Jv];",
    "Print[\"Theta_rot(theta_c;Jcal) = \", ThetaRotAtC, \"  (debe ser ~0)\"];",
    "Print[\"dTheta_rot/dtheta(theta_c) = \", dThetaRotAtC, \"  (debe ser ~0)\"];",
    "Print[\"Theta_orig(theta_c;J canonico) = \", ThetaOrigAtC, \"  (NO es cero)\"];",
    "",
    "xi05 = -qv Qmv Jv/Jcal^2; Acal5 = Kv Sqrt[Jcal^2 - Jv^2]/Jcal^2;",
    "theta1V = ArcCos[xi05 - Acal5] (180/Pi);",
    "theta2V = ArcCos[xi05 + Acal5] (180/Pi);",
    "Print[\"banda accesible original: [\", theta2V, \", \", theta1V, \"] grados\"];",
    "",
    "fig5 = Plot[{ThetaOfTh[th Degree, Jv], ThetaOfTh[th Degree, Jcal]}, {th, 20, 160},",
    "   PlotStyle -> {{Gray, Dashed, Thickness[0.0025]},",
    "      {RGBColor[0.17, 0.63, 0.17], Thickness[0.0035]}},",
    "   PlotLegends -> Placed[LineLegend[{",
    "       \"\\[CapitalTheta](\\[Theta]) original, J=\" <> ToString[Jv] <> \" (ec. 3.24)\",",
    "       \"\\[CapitalTheta](\\[Theta]) marco J, J->Jcal=\" <> ToString[NumberForm[Jcal, 5]]}], {0.7, 0.15}],",
    "   Epilog -> {",
    "     RGBColor[0.12, 0.47, 0.71, 0.09], Rectangle[{theta2V, -6}, {theta1V, 1.2}],",
    "     RGBColor[0.84, 0.15, 0.16], PointSize[0.02], Point[{thcRad5 (180/Pi), 0}],",
    "     Text[Style[\"theta_c=\" <> ToString[NumberForm[thcRad5 (180/Pi), 6]] <>",
    "        \", raiz doble\", 11, RGBColor[0.84, 0.15, 0.16]],",
    "       {thcRad5 (180/Pi) - 5, -2.8}, {1, 0}]",
    "     },",
    "   PlotRange -> {{20, 160}, {-6, 1.2}},",
    "   AxesLabel -> {\"\\[Theta] (grados)\", \"\\[CapitalTheta](\\[Theta])\"},",
    "   PlotLabel -> \"Theta(theta) con raiz doble en theta_c: cono como orbita polar limite\",",
    "   GridLines -> Automatic, GridLinesStyle -> LightGray, ImageSize -> 650]",
]
parts.append(input_cell(sec5))

# ------------------------------------------------------------------
parts.append(section_cell("6. Conclusiones"))
parts.append(text_cell(
    "Este notebook reproduce en Wolfram Mathematica, de forma independiente "
    "de Python (mismos parametros de referencia M=1, Q=0.8, gamma=0.05, "
    "m=1, q=0.5, K=4, J=3), las cinco figuras recomendadas para el "
    "Capitulo 4: (1) el vector de Poincare J=L-qQm rhat como hipotenusa de "
    "un triangulo rectangulo con L; (2) la conservacion vectorial completa "
    "de J(tau) frente a las oscilaciones de L(tau); (3) el cono invariante "
    "theta_c, mostrando que la trayectoria es un cono geometrico perfecto "
    "alrededor de J y que la nutacion aparente del Capitulo 5 es solo un "
    "efecto de medir theta desde el eje z original; (4) la dependencia de "
    "theta_c con la carga q, recuperando el plano ecuatorial cuando q->0; "
    "y (5) la raiz doble de Theta(theta) en theta_c, que muestra "
    "algebraicamente por que el cono es el caso limite (degenerado, sin "
    "nutacion) del movimiento angular general."
))

nb_content = "Notebook[{\n\n" + ",\n\n".join(parts) + "\n\n}]\n"

out_path = "/home/claude/tesina/notebooks/Capitulo4_Graficos.nb"
with open(out_path, "w", encoding="utf-8") as f:
    f.write(nb_content)
print("Escrito:", out_path, len(nb_content), "bytes")
