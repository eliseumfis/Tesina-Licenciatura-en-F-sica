#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo5_Graficos.nb: notebook con las cuatro figuras
recomendadas para el Capitulo 5 (Movimiento angular theta):
  (1) Xi(xi) como parabola en xi=cos(theta) (ecs. 5.3-5.7).
  (2) xi(lambda) oscilador armonico simple vs theta(lambda) no sinusoidal
      (ecs. 5.9-5.18).
  (3) theta1(q), theta2(q): banda de nutacion vs carga q, con el caso
      especial K=J (ec. 5.17) contrastado con K!=J fijos.
  (4) trayectoria angular completa sobre la esfera (nutacion + precesion),
      con el hallazgo verificado de que el avance neto de phi por
      periodo de nutacion es exactamente 2*pi.
Replica exactamente los calculos ya verificados en Python
(plot_Xi_xi_cuadratica.py, plot_theta_lambda_vs_xi_lambda.py,
plot_theta12_vs_q.py, plot_trayectoria_esferica_nutacion.py)."""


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
    "Capitulo 5 \\[LongDash] Figuras: movimiento angular theta"
))

parts.append(text_cell(
    "Tesina Licenciatura en Fisica, Universidad de Valparaiso \\[LongDash] "
    "\"Movimiento de particulas cargadas en un agujero negro de "
    "Reissner-Nordstrom rodeado por quintaesencia\". Notebook con las "
    "cuatro figuras recomendadas para el Capitulo 5 (Movimiento angular "
    "theta): (1) Xi(xi) como parabola en xi=cos(theta), (2) xi(lambda) "
    "oscilador armonico simple vs theta(lambda) no sinusoidal, (3) la "
    "banda de nutacion theta1(q),theta2(q) y el caso especial K=J, y "
    "(4) la trayectoria angular completa sobre la esfera con el hallazgo "
    "verificado de que el avance neto de phi por periodo de nutacion es "
    "exactamente 2*pi. Replica exactamente los calculos ya verificados "
    "en Python. Parametros de referencia: M=1, Q=0.8 (Qe=0.48, Qm=0.64), "
    "gamma=0.05, m=1, q=0.5, K=4, J=3."
))

# ------------------------------------------------------------------
parts.append(section_cell("0. Parametros"))
sec0 = [
    "ClearAll[ThetaOfTh, XiFormula, XiDirect]",
    "Kv = 4.0; Jv = 3.0; qv = 0.5; Qmv = 0.64;",
    "Jcal = Sqrt[Kv^2 + qv^2 Qmv^2];",
    "Print[\"J_cal = \", Jcal];",
    "",
    "ThetaOfTh[th_] := Kv^2 - (Jv + qv Qmv Cos[th])^2/Sin[th]^2;",
]
parts.append(input_cell(sec0))

# ------------------------------------------------------------------
parts.append(section_cell(
    "1. Figura 1: \\[CapitalXi](\\[Xi]) como par\\[AAcute]bola en \\[Xi]=Cos[\\[Theta]] (ecs. 5.3-5.7)"
))
parts.append(text_cell(
    "Definiendo Xi(xi)=(1-xi^2) Theta(theta) con xi=Cos(theta), la funcion "
    "trigonometrica Theta(theta) (ec. 3.24/5.1) se vuelve una parabola "
    "hacia abajo en xi: Xi(xi)=-Jcal^2 xi^2-2 qQm J xi+(K^2-J^2) (ec. "
    "5.5). Sus raices xi_pm=[-qQm J +- K Sqrt(Jcal^2-J^2)]/Jcal^2 (ec. "
    "5.6) acotan la banda accesible [theta1,theta2] (ec. 5.7). Se "
    "verifica la identidad algebraica Xi(xi)=(1-xi^2)Theta(ArcCos(xi)) y "
    "que las raices coinciden con las de Theta(theta) por busqueda "
    "directa.",
    style="Text"
))
sec1 = [
    "ClearAll[XiFormula, XiDirect]",
    "XiFormula[xi_] := -Jcal^2 xi^2 - 2 qv Qmv Jv xi + (Kv^2 - Jv^2);",
    "XiDirect[xi_] := (1 - xi^2) ThetaOfTh[ArcCos[xi]];",
    "",
    "chkXi = Max[Abs[(XiFormula[#] - XiDirect[#]) & /@ Subdivide[-0.95, 0.95, 40]]];",
    "Print[\"chequeo Xi_formula - Xi_direct, debe ser ~0: \", chkXi];",
    "",
    "xi0m = -qv Qmv Jv/Jcal^2;",
    "Acalm = Kv Sqrt[Jcal^2 - Jv^2]/Jcal^2;",
    "xiPlus = xi0m + Acalm; xiMinus = xi0m - Acalm;",
    "theta1F = ArcCos[xiMinus] (180/Pi); theta2F = ArcCos[xiPlus] (180/Pi);",
    "Print[\"xi0=\", xi0m, \"  A=\", Acalm, \"  theta1=\", theta1F, \"  theta2=\", theta2F];",
    "",
    "rootsDirect = th /. NSolve[ThetaOfTh[th] == 0 && 0 < th < Pi, th, Reals];",
    "Print[\"raices directas de Theta(theta) (grados): \", (180/Pi) rootsDirect];",
    "",
    "fig1 = Plot[XiFormula[xi], {xi, -1, 1},",
    "   PlotStyle -> {RGBColor[0.12, 0.47, 0.71], Thickness[0.0035]},",
    "   PlotLegends -> Placed[LineLegend[{\"Xi(xi)=-Jcal^2 xi^2-2 qQm J xi+(K^2-J^2)  (ec. 5.5)\"}], {0.5, 0.15}],",
    "   Epilog -> {",
    "     RGBColor[0.12, 0.47, 0.71, 0.09], Rectangle[{xiMinus, -30}, {xiPlus, 10}],",
    "     RGBColor[0.84, 0.15, 0.16], PointSize[0.02], Point[{{xiMinus, 0}, {xiPlus, 0}}],",
    "     Text[Style[\"xi_- = \" <> ToString[NumberForm[xiMinus, 4]] <>",
    "        \"\\ntheta1=\" <> ToString[NumberForm[theta1F, 5]], 10, RGBColor[0.84, 0.15, 0.16]],",
    "       {xiMinus, 6}],",
    "     Text[Style[\"xi_+ = \" <> ToString[NumberForm[xiPlus, 4]] <>",
    "        \"\\ntheta2=\" <> ToString[NumberForm[theta2F, 5]], 10, RGBColor[0.84, 0.15, 0.16]],",
    "       {xiPlus, 6}],",
    "     Gray, Dashed, Line[{{xi0m, -30}, {xi0m, XiFormula[xi0m]}}],",
    "     Text[Style[\"vertice xi0=\" <> ToString[NumberForm[xi0m, 4]], 10, Gray],",
    "       {xi0m, XiFormula[xi0m] + 2}]",
    "     },",
    "   PlotRange -> {{-1, 1}, {-30, 10}},",
    "   AxesLabel -> {\"\\[Xi]=Cos[\\[Theta]]\", \"\\[CapitalXi](\\[Xi])\"},",
    "   PlotLabel -> \"Xi(xi)=(1-xi^2)Theta(theta): forma cuadratica del movimiento polar (ecs. 5.3-5.7)\",",
    "   GridLines -> Automatic, GridLinesStyle -> LightGray, ImageSize -> 650]",
]
parts.append(input_cell(sec1))

# ------------------------------------------------------------------
parts.append(section_cell(
    "2. Figura 2: \\[Xi](\\[Lambda]) oscilador arm\\[OAcute]nico vs. \\[Theta](\\[Lambda]) no sinusoidal"
))
parts.append(text_cell(
    "En tiempo tipo Mino (dlambda=dtau/r^2), (dxi/dlambda)^2=Xi(xi) es "
    "exactamente un oscilador armonico simple: xi(lambda)=xi0+A "
    "Cos[Jcal(lambda-lambda0)] (ec. 5.9-5.16). theta(lambda)=ArcCos[xi(lambda)] "
    "tiene el MISMO periodo omega_theta=2 pi/Jcal (ec. 5.18) pero NO es "
    "sinusoidal (deformada por el ArcCos). Se verifica la identidad "
    "(dxi/dlambda)^2=Xi(xi) y que theta(lambda0)=theta(lambda0+periodo).",
    style="Text"
))
sec2 = [
    "period5 = 2 Pi/Jcal;",
    "Print[\"periodo omega_theta = 2 pi/Jcal = \", period5];",
    "",
    "lamChk = Subdivide[0.1, 5.3, 8];",
    "xiChk = xi0m + Acalm Cos[Jcal lamChk];",
    "dxidlamChk = -Acalm Jcal Sin[Jcal lamChk];",
    "devA = Max[Abs[dxidlamChk^2 - XiFormula[xiChk]]];",
    "Print[\"max |(dxi/dlam)^2 - Xi(xi)|, debe ser ~0: \", devA];",
    "",
    "lam0chk = 0.73;",
    "xiA = xi0m + Acalm Cos[Jcal lam0chk]; xiB = xi0m + Acalm Cos[Jcal (lam0chk + period5)];",
    "Print[\"theta(lambda0)=\", ArcCos[xiA] (180/Pi), \"  theta(lambda0+periodo)=\", ArcCos[xiB] (180/Pi),",
    "  \"  (deben coincidir)\"];",
    "",
    "nPeriodsPlot = 2.5;",
    "xiOfLam[lam_] := xi0m + Acalm Cos[Jcal lam];",
    "thOfLamDeg[lam_] := ArcCos[Clip[xiOfLam[lam], {-1, 1}]] (180/Pi);",
    "",
    "panelXi = Plot[xiOfLam[lam], {lam, 0, nPeriodsPlot period5},",
    "   PlotStyle -> {RGBColor[0.12, 0.47, 0.71], Thickness[0.0035]},",
    "   Epilog -> {Table[{LightGray, Dashed, Line[{{n period5, -1}, {n period5, 1}}]},",
    "       {n, 0, Ceiling[nPeriodsPlot]}]},",
    "   AxesLabel -> {\"\\[Lambda]\", \"\\[Xi](\\[Lambda])\"},",
    "   PlotLabel -> \"xi(lambda)=xi0+A Cos[Jcal(lambda-lambda0)]: SHM exacto (ec. 5.16)\",",
    "   PlotRange -> All, ImageSize -> 620];",
    "",
    "panelTheta = Plot[thOfLamDeg[lam], {lam, 0, nPeriodsPlot period5},",
    "   PlotStyle -> {RGBColor[0.84, 0.15, 0.16], Thickness[0.0035]},",
    "   Epilog -> {Table[{LightGray, Dashed, Line[{{n period5, 0}, {n period5, 180}}]},",
    "       {n, 0, Ceiling[nPeriodsPlot]}]},",
    "   AxesLabel -> {\"\\[Lambda]\", \"\\[Theta](\\[Lambda]) (grados)\"},",
    "   PlotLabel -> \"theta(lambda)=ArcCos[xi(lambda)]: mismo periodo, NO sinusoidal\",",
    "   PlotRange -> All, ImageSize -> 620];",
    "",
    "fig2 = Row[{panelXi, panelTheta}]",
]
parts.append(input_cell(sec2))

# ------------------------------------------------------------------
parts.append(section_cell(
    "3. Figura 3: banda de nutaci\\[OAcute]n \\[Theta]1(q), \\[Theta]2(q)"
))
parts.append(text_cell(
    "Con K y J fijos y DISTINTOS (los valores de referencia K=4, J=3), el "
    "limite q->0 NO colapsa la banda [theta1,theta2] a 90 grados: converge "
    "a la banda fija de una orbita plana inclinada (arccos(+-Sqrt[K^2-J^2]/K)), "
    "porque el vector de Poincare se reduce al momento angular ordinario L, "
    "que en el caso neutro se conserva como vector completo pero puede "
    "estar inclinado respecto a z si K!=J. Solo en el caso especial K=J "
    "(usado tambien en el capitulo 3 para el chequeo Theta|q=0,K=J) el "
    "limite q->0 da exactamente 90 grados (ec. 5.17). Se verifican "
    "numericamente ambos casos.",
    style="Text"
))
sec3 = [
    "theta12Deg[Kp_, Jp_, qp_] := Module[{Jc, x0, Ac, t1, t2},",
    "   Jc = Sqrt[Kp^2 + qp^2 Qmv^2];",
    "   x0 = -qp Qmv Jp/Jc^2;",
    "   Ac = Kp Sqrt[Max[Jc^2 - Jp^2, 0.]]/Jc^2;",
    "   t1 = ArcCos[Clip[x0 - Ac, {-1, 1}]] (180/Pi);",
    "   t2 = ArcCos[Clip[x0 + Ac, {-1, 1}]] (180/Pi);",
    "   {t1, t2}];",
    "",
    "{th1Ref, th2Ref} = theta12Deg[Kv, Jv, qv];",
    "Print[\"K=\", Kv, \", J=\", Jv, \", q=\", qv, \": theta1=\", th1Ref, \"  theta2=\", th2Ref];",
    "",
    "{th1Q0, th2Q0} = theta12Deg[Kv, Jv, 10^-9];",
    "predBand = Sqrt[Kv^2 - Jv^2]/Kv;",
    "th1Pred = ArcCos[-predBand] (180/Pi); th2Pred = ArcCos[predBand] (180/Pi);",
    "Print[\"limite q->0 (K!=J): theta1=\", th1Q0, \" (predicho \", th1Pred,",
    "  \")  theta2=\", th2Q0, \" (predicho \", th2Pred, \")\"];",
    "",
    "{th1KJ0, th2KJ0} = theta12Deg[Kv, Kv, 10^-9];",
    "Print[\"caso especial K=J: limite q->0 da theta1=\", th1KJ0, \"  theta2=\", th2KJ0, \" (deben ser 90)\"];",
    "",
    "fig3 = Plot[{First[theta12Deg[Kv, Jv, qp]], Last[theta12Deg[Kv, Jv, qp]]}, {qp, 0.0001, 4},",
    "   PlotStyle -> {{RGBColor[0.12, 0.47, 0.71], Thickness[0.0035]},",
    "      {RGBColor[0.84, 0.15, 0.16], Thickness[0.0035]}},",
    "   PlotLegends -> Placed[LineLegend[{\"theta1(q) (cota superior)\", \"theta2(q) (cota inferior)\"}], {0.25, 0.85}],",
    "   Epilog -> {LightGray, Dashed, Line[{{0, 90}, {4, 90}}],",
    "     Gray, Text[\"K=\" <> ToString[Kv] <> \", J=\" <> ToString[Jv] <>",
    "        \": el limite q->0 NO da 90 grados\", {2, 20}]},",
    "   PlotRange -> {{0, 4}, {0, 180}},",
    "   AxesLabel -> {\"q\", \"\\[Theta]1,\\[Theta]2 (grados)\"},",
    "   PlotLabel -> \"Banda de nutacion vs. carga q (ecs. 5.6-5.7)\",",
    "   GridLines -> Automatic, GridLinesStyle -> LightGray, ImageSize -> 650]",
]
parts.append(input_cell(sec3))

# ------------------------------------------------------------------
parts.append(section_cell(
    "4. Figura 4: trayectoria angular completa sobre la esfera"
))
parts.append(text_cell(
    "Integrando dphi/dlambda=Csc[theta]^2[J+qQm Cos[theta]] (ec. 3.28, "
    "independiente de r en tiempo de Mino) junto con theta(lambda) (ec. "
    "5.16), se traza la trayectoria angular completa. Hallazgo verificado "
    "con cuadratura de alta precision: el promedio de dphi/dlambda en UN "
    "periodo de nutacion es EXACTAMENTE Jcal, por lo que el avance neto "
    "de phi por periodo es EXACTAMENTE 2 pi -- la trayectoria casi se "
    "cierra sobre si misma tras un solo periodo de nutacion.",
    style="Text"
))
sec4 = [
    "avgDphidlam = NIntegrate[",
    "    (Jv + qv Qmv (xi0m + Acalm Cos[u]))/(1 - (xi0m + Acalm Cos[u])^2),",
    "    {u, 0, 2 Pi}, WorkingPrecision -> 20, PrecisionGoal -> 14] / (2 Pi);",
    "Print[\"<dphi/dlambda> en un periodo de nutacion = \", avgDphidlam, \"  (Jcal=\", Jcal, \")\"];",
    "",
    "nPeriods4 = 3.0;",
    "lamGrid4 = Subdivide[0., nPeriods4 period5, 6000];",
    "xiLam4 = xi0m + Acalm Cos[Jcal lamGrid4];",
    "thLam4 = ArcCos[Clip[xiLam4, {-1, 1}]];",
    "dphidlam4 = (Jv + qv Qmv Cos[thLam4])/Sin[thLam4]^2;",
    "trapzInc4 = Differences[lamGrid4] (Most[dphidlam4] + Rest[dphidlam4])/2;",
    "phLam4 = Prepend[Accumulate[trapzInc4], 0.];",
    "",
    "posdir4 = Transpose[{Sin[thLam4] Cos[phLam4], Sin[thLam4] Sin[phLam4], Cos[thLam4]}];",
    "",
    "rimCap[thDeg_, col_] := Module[{u = Subdivide[0., 2 Pi, 150], thr},",
    "   thr = thDeg Degree;",
    "   {col, Dashed, Line[Transpose[{Sin[thr] Cos[u], Sin[thr] Sin[u], Cos[thr] ConstantArray[1, Length[u]]}]]}];",
    "",
    "fig4a = Graphics3D[{",
    "    GrayLevel[0.9], Opacity[0.35], Sphere[{0, 0, 0}, 1],",
    "    rimCap[theta1F, RGBColor[0.84, 0.15, 0.16]],",
    "    rimCap[theta2F, RGBColor[0.12, 0.47, 0.71]],",
    "    RGBColor[0.17, 0.63, 0.17], Thickness[0.003], Line[posdir4],",
    "    Black, PointSize[0.03], Point[{0, 0, 0}]},",
    "   Boxed -> False, Axes -> False, ImageSize -> 480,",
    "   ViewPoint -> {1.3, -2.4, 1.1},",
    "   PlotLabel -> Style[\"Nutacion + precesion: la orbita casi se cierra tras 1 periodo\", 11]];",
    "",
    "fig4b = Plot[ArcCos[Clip[xi0m + Acalm Cos[Jcal lam], {-1, 1}]] (180/Pi), {lam, 0, nPeriods4 period5},",
    "   PlotStyle -> {RGBColor[0.17, 0.63, 0.17], Thickness[0.003]},",
    "   Epilog -> {RGBColor[0.84, 0.15, 0.16], Dashed, Line[{{0, theta1F}, {nPeriods4 period5, theta1F}}],",
    "     RGBColor[0.12, 0.47, 0.71], Dashed, Line[{{0, theta2F}, {nPeriods4 period5, theta2F}}]},",
    "   AxesLabel -> {\"\\[Lambda]\", \"\\[Theta](\\[Lambda]) (grados)\"},",
    "   PlotLabel -> \"Verificacion: theta(lambda) nunca sale de [theta2,theta1]\",",
    "   PlotRange -> {{0, nPeriods4 period5}, {0, 180}}, ImageSize -> 480];",
    "",
    "fig4 = Row[{fig4a, fig4b}]",
]
parts.append(input_cell(sec4))

# ------------------------------------------------------------------
parts.append(section_cell("5. Conclusiones"))
parts.append(text_cell(
    "Este notebook reproduce en Wolfram Mathematica, de forma independiente "
    "de Python (mismos parametros de referencia M=1, Q=0.8, gamma=0.05, "
    "m=1, q=0.5, K=4, J=3), las cuatro figuras recomendadas para el "
    "Capitulo 5: (1) la reduccion cuadratica Xi(xi), que muestra por que "
    "el problema se resuelve tan limpiamente en la variable xi=Cos(theta); "
    "(2) la solucion cerrada en tiempo de Mino, mostrando que xi(lambda) "
    "es un oscilador armonico simple exacto mientras que theta(lambda) es "
    "periodico pero no sinusoidal; (3) la banda de nutacion theta1(q), "
    "theta2(q), mostrando que el limite q->0 solo recupera el plano "
    "ecuatorial en el caso especial K=J, no en general; y (4) la "
    "trayectoria angular completa, con el hallazgo verificado de que el "
    "avance neto de phi por periodo de nutacion es EXACTAMENTE 2 pi, "
    "consecuencia de que <dphi/dlambda> en un periodo coincide "
    "exactamente con Jcal."
))

nb_content = "Notebook[{\n\n" + ",\n\n".join(parts) + "\n\n}]\n"

out_path = "/home/claude/tesina/notebooks/Capitulo5_Graficos.nb"
with open(out_path, "w", encoding="utf-8") as f:
    f.write(nb_content)
print("Escrito:", out_path, len(nb_content), "bytes")
