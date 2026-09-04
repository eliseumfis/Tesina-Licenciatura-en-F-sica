#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo2_Graficos.nb: notebook con las dos figuras
recomendadas para el Capitulo 2 (Geometria de Fondo) que el usuario pidio
crear en Mathematica:
  (4) Descomposicion de la funcion de masa m(r) = M + m_EM(r) + m_q(r)
      (ecs. 2.26-2.28, caso wq=-2/3).
  (5) Diagrama de encaje (embedding diagram) de la tajada t=const,
      theta=pi/2, superficie de revolucion en (r_+, r_++).
Replica exactamente los calculos ya verificados en Python
(plot_mr_decomposicion.py y plot_embedding_diagram.py)."""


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
    "Capitulo 2 \\[LongDash] Figuras: descomposicion de m(r) y diagrama "
    "de encaje"
))

parts.append(text_cell(
    "Tesina Licenciatura en Fisica, Universidad de Valparaiso \\[LongDash] "
    "\"Movimiento de particulas cargadas en un agujero negro de "
    "Reissner-Nordstrom rodeado por quintaesencia\". Notebook con las dos "
    "figuras recomendadas para el Capitulo 2 (Geometria de Fondo): (4) "
    "descomposicion de la funcion de masa m(r)=M+m_EM(r)+m_q(r) (ecuaciones "
    "2.26-2.28, caso w_q=-2/3), y (5) el diagrama de encaje (embedding "
    "diagram) de la tajada espacial t=const, theta=pi/2, como superficie "
    "de revolucion entre el horizonte de eventos r_+ y el horizonte de "
    "quintaesencia r_++. Replica exactamente los calculos ya verificados "
    "en Python (plot_mr_decomposicion.py y plot_embedding_diagram.py). "
    "Parametros de referencia: M=1, Q=0.8, gamma=0.05."
))

# ------------------------------------------------------------------
parts.append(section_cell("1. Parametros, B(r) y horizontes (ecs. 2.32, 2.34-2.38)"))
sec1 = [
    "ClearAll[Bfun, mEM, mq, mtot]",
    "Mv = 1.0; Qv = 0.8; gamv = 0.05;",
    "",
    "Bfun[r_] := 1 - 2 Mv/r + Qv^2/r^2 - gamv r;",
    "",
    "(* horizontes: raices reales positivas de B(r)=0, ec. 2.38 *)",
    "horizRoots = r /. NSolve[Bfun[r] == 0 && r > 0, r, Reals];",
    "{rMinusV, rPlusV, rPPV} = Sort[horizRoots];",
    "Print[\"r_- = \", rMinusV, \"   r_+ = \", rPlusV, \"   r_++ = \", rPPV];",
]
parts.append(input_cell(sec1))

# ------------------------------------------------------------------
parts.append(section_cell(
    "2. Figura (4): descomposicion de la funcion de masa m(r) (ecs. 2.26-2.28)"
))
parts.append(text_cell(
    "Para w_q=-2/3: m_EM(r)=-Q^2/(2r) (ec. 2.26) y m_q(r)=(gamma/2) r^2 "
    "(ec. 2.27 con 2.30, -3 w_q = 2). Se verifica que m(r)=M+m_EM(r)+m_q(r) "
    "reproduce B(r)=1-2m(r)/r exactamente la ec. 2.32.",
    style="Text"
))
sec2 = [
    "ClearAll[mEM, mq, mtot, BfromM]",
    "mEM[r_] := -Qv^2/(2 r);",
    "mq[r_] := (gamv/2) r^2;",
    "mtot[r_] := Mv + mEM[r] + mq[r];",
    "BfromM[r_] := 1 - 2 mtot[r]/r;",
    "",
    "(* chequeo de consistencia con Bfun, ec. 2.32 *)",
    "consistencyCheck = Max[Abs[(BfromM[#] - Bfun[#]) & /@ {0.5, 1., 2., 5., 10.}]];",
    "Print[\"maximo |B_from_m - B_directo| = \", consistencyCheck,",
    "  \"  (debe ser ~0)\"];",
    "",
    "fig4 = Plot[{mtot[r], Mv + mEM[r], mq[r]}, {r, 0.15, 8},",
    "   PlotStyle -> {{Black, Thickness[0.0035]},",
    "      {RGBColor[0.12, 0.47, 0.71], Dashed, Thickness[0.0025]},",
    "      {RGBColor[0.17, 0.63, 0.17], Dotdashed, Thickness[0.0025]}},",
    "   PlotLegends -> Placed[",
    "     LineLegend[{\"m(r) = M + m_EM(r) + m_q(r)\",",
    "        \"M + m_EM(r) = M - Q^2/(2 r)\",",
    "        \"m_q(r) = (\\[Gamma]/2) r^2   (w_q = -2/3)\"}],",
    "     {0.28, 0.85}],",
    "   Epilog -> {",
    "     Dotted, Gray, Line[{{0.15, Mv}, {8, Mv}}],",
    "     Dotted, LightGray, Line[{{rMinusV, -2}, {rMinusV, 3.2}}],",
    "     Dotted, LightGray, Line[{{rPlusV, -2}, {rPlusV, 3.2}}],",
    "     Darker[Red], Text[\"r-\", {rMinusV, -1.7}],",
    "     Darker[Red], Text[\"r+\", {rPlusV, -1.7}],",
    "     Gray, Text[\"M\", {7.7, Mv + 0.22}]",
    "     },",
    "   PlotRange -> {{0.15, 8}, {-2, 3.2}},",
    "   AxesLabel -> {\"r\", \"m(r)\"},",
    "   PlotLabel -> \"Descomposici\\[OAcute]n de la funci\\[OAcute]n de masa \" <>",
    "     \"m(r)   (M=\" <> ToString[Mv] <> \", Q=\" <> ToString[Qv] <>",
    "     \", \\[Gamma]=\" <> ToString[gamv] <> \")\",",
    "   GridLines -> Automatic, GridLinesStyle -> LightGray,",
    "   ImageSize -> 620]",
]
parts.append(input_cell(sec2))

# ------------------------------------------------------------------
parts.append(section_cell(
    "3. Figura (5): diagrama de encaje (embedding diagram)"
))
parts.append(text_cell(
    "Tajada espacial t=const, theta=pi/2 de la ec. 2.4: ds^2_slice = "
    "dr^2/B(r) + r^2 dphi^2. Encajada como superficie de revolucion "
    "z=z(r) en R^3 plano: dz^2+dr^2+r^2 dphi^2 = (1+z'(r)^2) dr^2 + "
    "r^2 dphi^2, de donde z'(r)=Sqrt[1/B(r)-1], valido donde B(r)<1. Se "
    "verifica numericamente que B(r)<1 en TODO el intervalo (r_+,r_++) "
    "(dominio de comunicacion exterior de este espacio-tiempo, que no es "
    "asintoticamente plano por la quintaesencia), y B(r)->0 en ambos "
    "extremos, por lo que z'(r)->\\[Infinity] en los dos bordes (tangente "
    "vertical): la superficie resultante tiene forma de \\[OpenCurlyDoubleQuote]"
    "vasija\\[CloseCurlyDoubleQuote] con cuello angosto en r_+ y boca ancha "
    "en r_++. La singularidad integrable de z'(r) en ambos extremos se "
    "regulariza con la sustitucion r = r_+ + (r_++-r_+) Sin[\\[Theta]]^2, "
    "\\[Theta]\\[Element][0,\\[Pi]/2].",
    style="Text"
))
sec3a = [
    "ClearAll[thetaGrid, tGrid, rGrid, drdthetaGrid, bValsGrid, ",
    "  integrandGrid, zGrid, zOfR]",
    "",
    "(* chequeo: B(r) < 1 en todo (r_+, r_++) *)",
    "rChkGrid = Subdivide[rPlusV (1 + 10^-4), rPPV (1 - 10^-4), 4000];",
    "bChkVals = Bfun /@ rChkGrid;",
    "Print[\"B(r) en (r_+,r_++): min=\", Min[bChkVals], \"  max=\", Max[bChkVals],",
    "  \"  (ambos deben ser < 1)\"];",
    "",
    "(* IMPORTANTE: el grid NO toca theta=0 ni theta=Pi/2 exactamente, para",
    "   nunca evaluar Bfun justo en un horizonte (ahi Bfun[r]==0. exacto y",
    "   1/0. da ComplexInfinity en Mathematica, que rompe Clip/Listable y",
    "   contamina todo el calculo -- a diferencia de numpy, que solo da un",
    "   nan silencioso reemplazable). Se usa un epsilon chico y luego se",
    "   agregan a mano los puntos exactos r=r_+ (z=0) y r=r_++ (extremo). *)",
    "nTheta = 4000; epsTh = 10^-6;",
    "thetaGrid = Subdivide[epsTh, Pi/2 - epsTh, nTheta];",
    "tGrid = Sin[thetaGrid]^2;",
    "rGrid = rPlusV + (rPPV - rPlusV) tGrid;",
    "drdthetaGrid = (rPPV - rPlusV) 2 Sin[thetaGrid] Cos[thetaGrid];",
    "bValsGrid = Bfun /@ rGrid;",
    "integrandGrid = Sqrt[Clip[1/bValsGrid - 1, {0., Infinity}]] drdthetaGrid;",
    "",
    "(* integracion acumulada (trapecio) de theta_1 a cada theta_i *)",
    "zInner = FoldList[Plus, 0.,",
    "   MovingAverage[integrandGrid, 2] Differences[thetaGrid]];",
    "",
    "(* se cierran los extremos exactos a mano: z=0 en r_+, y en r_++ se",
    "   suma el ultimo tramo (theta_n a Pi/2) aproximado por el valor del",
    "   integrando en el ultimo punto interior (el epsilon es tan chico",
    "   que el error de este cierre es despreciable) *)",
    "zLastSegment = integrandGrid[[-1]] epsTh;",
    "rGrid = Prepend[Append[rGrid, rPPV], rPlusV];",
    "zGrid = Prepend[Append[zInner, Last[zInner] + zLastSegment], 0.];",
    "",
    "Print[\"altura total del encaje (z_max - z_min) = \", Last[zGrid] - First[zGrid]];",
    "",
    "zOfR = Interpolation[Transpose[{rGrid, zGrid}], InterpolationOrder -> 1];",
]
parts.append(input_cell(sec3a))

sec3b = [
    "(* panel izquierdo: perfil meridional (r,z), con su espejo -r *)",
    "profilePlot = ListLinePlot[{",
    "    Transpose[{rGrid, zGrid}], Transpose[{-rGrid, zGrid}]},",
    "   PlotStyle -> {{Black, Thickness[0.004]}, {Black, Thickness[0.004]}},",
    "   Epilog -> {",
    "     Darker[Red], PointSize[0.012],",
    "     Point[{{rPlusV, First[zGrid]}, {-rPlusV, First[zGrid]}}],",
    "     Text[\"r+\", {rPlusV, First[zGrid] - 1.3}],",
    "     Darker[Blue], Point[{{rPPV, Last[zGrid]}, {-rPPV, Last[zGrid]}}],",
    "     Text[\"r++\", {rPPV, Last[zGrid] + 1.3}]",
    "     },",
    "   AxesLabel -> {\"r\", \"z(r)\"},",
    "   PlotLabel -> \"Perfil del encaje (corte meridional)\",",
    "   AspectRatio -> 1, ImageSize -> 420];",
    "",
    "(* panel derecho: superficie de revolucion, RevolutionPlot3D revoluciona",
    "   la curva (r, z(r)) alrededor del eje z tomando r como radio *)",
    "revPlot = RevolutionPlot3D[zOfR[r], {r, rPlusV, rPPV},",
    "   RevolutionAxis -> \"Z\", Mesh -> {2, 30}, MeshStyle -> White,",
    "   ColorFunction -> \"Rainbow\", ColorFunctionScaling -> True,",
    "   PlotStyle -> Opacity[0.95],",
    "   Boxed -> True, Axes -> True, AxesLabel -> {\"x\", \"y\", \"z\"},",
    "   PlotLabel -> \"Superficie de revoluci\\[OAcute]n\",",
    "   ViewPoint -> {1.5, -2.2, 1.1}, ImageSize -> 420];",
    "",
    "fig5 = GraphicsRow[{profilePlot, revPlot}, ImageSize -> 900,",
    "   PlotLabel -> Style[",
    "     \"Diagrama de encaje de la tajada t=const, \\[Theta]=\\[Pi]/2   \" <>",
    "     \"(M=\" <> ToString[Mv] <> \", Q=\" <> ToString[Qv] <>",
    "     \", \\[Gamma]=\" <> ToString[gamv] <> \";  r_+=\" <>",
    "     ToString[NumberForm[rPlusV, 5]] <> \" rojo, r_++=\" <>",
    "     ToString[NumberForm[rPPV, 6]] <> \" azul)\", 13]]",
]
parts.append(input_cell(sec3b))

# ------------------------------------------------------------------
parts.append(section_cell(
    "4. Densidad y presiones de quintaesencia \\[Rho]_q(r), p_r(r), p_\\[Theta](r) (ec. 2.33)"
))
parts.append(text_cell(
    "Para w_q=-2/3 (ec. 2.33): \\[Rho]_q(r)=\\[Gamma]/(4\\[Pi]r), p_r(r)=-\\[Rho]_q(r), "
    "p_\\[Theta](r)=-\\[Rho]_q(r)/2=-\\[Gamma]/(8\\[Pi]r). Este es el tercer grafico "
    "recomendado (junto con los de las secciones 2 y 3) para ilustrar la anisotropia "
    "del fluido de quintaesencia: la presion radial es exactamente opuesta a la "
    "densidad (p_r=-\\[Rho]_q, tension pura, caracteristica del ansatz de Kiselev), "
    "mientras que la presion tangencial es la mitad de eso.",
    style="Text"
))
sec4 = [
    "ClearAll[rhoQ, prQ, pthetaQ]",
    "rhoQ[r_] := gamv/(4 Pi r);",
    "prQ[r_] := -rhoQ[r];",
    "pthetaQ[r_] := -rhoQ[r]/2;",
    "",
    "(* chequeo de consistencia: p_r+2 p_theta debe dar 3 wq rhoQ con wq=-2/3 *)",
    "wqCheck = Max[Abs[(prQ[#] + 2 pthetaQ[#] - 3 (-2/3) rhoQ[#]) & /@ {0.5, 1., 3., 10.}]];",
    "Print[\"chequeo (p_r+2p_theta)-3 wq rhoQ (wq=-2/3), debe ser ~0: \", wqCheck];",
    "",
    "fig4b = Plot[{rhoQ[r], prQ[r], pthetaQ[r]}, {r, 0.15, 8},",
    "   PlotStyle -> {{RGBColor[0.58, 0.4, 0.74], Thickness[0.0035]},",
    "      {RGBColor[0.84, 0.15, 0.16], Dashed, Thickness[0.0025]},",
    "      {RGBColor[1.0, 0.5, 0.05], Dotdashed, Thickness[0.0025]}},",
    "   PlotLegends -> Placed[",
    "     LineLegend[{\"\\[Rho]_q(r) = \\[Gamma]/(4\\[Pi] r)\",",
    "        \"p_r(r) = -\\[Rho]_q(r)\",",
    "        \"p_\\[Theta](r) = -\\[Rho]_q(r)/2\"}],",
    "     {0.78, 0.82}],",
    "   Epilog -> {",
    "     Dotted, LightGray, Line[{{rMinusV, -0.3}, {rMinusV, 0.3}}],",
    "     Dotted, LightGray, Line[{{rPlusV, -0.3}, {rPlusV, 0.3}}],",
    "     Darker[Red], Text[\"r-\", {rMinusV, -0.26}],",
    "     Darker[Red], Text[\"r+\", {rPlusV, -0.26}]",
    "     },",
    "   PlotRange -> {{0.15, 8}, {-0.3, 0.3}},",
    "   AxesLabel -> {\"r\", \"\"},",
    "   PlotLabel -> \"Densidad y presiones de quintaesencia (w_q=-2/3)   \" <>",
    "     \"(\\[Gamma]=\" <> ToString[gamv] <> \")\",",
    "   GridLines -> Automatic, GridLinesStyle -> LightGray,",
    "   ImageSize -> 620]",
]
parts.append(input_cell(sec4))

# ------------------------------------------------------------------
parts.append(section_cell("5. Conclusiones"))
parts.append(text_cell(
    "Este notebook reproduce en Wolfram Mathematica, de forma independiente "
    "de Python (mismos parametros de referencia M=1, Q=0.8, gamma=0.05), "
    "las tres figuras recomendadas para el Capitulo 2: (1) la descomposicion "
    "de m(r) en su parte electromagnetica (que recupera Reissner-Nordstrom, "
    "M+m_EM(r)->M para r->\\[Infinity]) y su parte de quintaesencia "
    "(m_q(r)~r^2, que crece sin cota y domina a grandes r, por lo cual "
    "m(r) NO tiende a M -- consistente con la identidad correcta de la "
    "literatura lim[m(r)-m_q(r)]=M); (2) el diagrama de encaje de la "
    "tajada ecuatorial, verificando numericamente que B(r)<1 en todo el "
    "intervalo (r_+,r_++) (por lo que el encaje cubre exactamente ese "
    "dominio completo) y que la superficie resultante tiene tangente "
    "vertical en ambos horizontes, dando la forma caracteristica de "
    "\\[OpenCurlyDoubleQuote]vasija\\[CloseCurlyDoubleQuote] cerrada por los "
    "dos extremos, propia de este espacio-tiempo no asintoticamente plano; y "
    "(3) la densidad y las dos presiones de quintaesencia (radial y "
    "tangencial) juntas en un solo grafico, mostrando explicitamente la "
    "anisotropia del fluido de Kiselev: p_r(r)=-\\[Rho]_q(r) (tension pura, "
    "por construccion) mientras que p_\\[Theta](r) es solo la mitad de eso "
    "en magnitud y con el mismo signo, verificado contra la identidad "
    "p_r+2p_\\[Theta]=3 w_q \\[Rho]_q con w_q=-2/3."
))

nb_content = "Notebook[{\n\n" + ",\n\n".join(parts) + "\n\n}]\n"

out_path = "/home/claude/tesina/notebooks/Capitulo2_Graficos.nb"
with open(out_path, "w", encoding="utf-8") as f:
    f.write(nb_content)
print("Escrito:", out_path, len(nb_content), "bytes")
