#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo8_Graficos.nb: notebook con las cuatro figuras del
Capitulo 8 (Observables y pruebas astrofisicas, ecs. 8.1-8.14), replicando
en Mathematica las figuras ya presentadas en el borrador del capitulo:
  (1) Precesion del periastro Delta_phi(r0) para q in {-0.3,0,0.3}.
  (2) Deflexion de una particula ultrarelativista delta_phi(b) para
      q in {-0.3,0,0.3}, comparada con el limite debil 4M/b.
  (3) Radio de la esfera de fotones r_ph(Qe) para tres valores de gamma,
      mas el bloque numerico de la ISCO.
  (4) Retardo de Shapiro Delta_t(r0) y Delta_t(q).
Todas las formulas se verificaron primero en Python (ver
verificacion_capitulo8.py) antes de escribir este generador. Incluye un
bloque de "hallazgo a revisar" sobre la constante aditiva del limite
clasico del retardo de Shapiro (el texto dice +2M, la verificacion sugiere
+M, formula estandar de Weinberg)."""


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
    "Capitulo 8 \\[LongDash] Observables y pruebas astrofisicas"
))

parts.append(text_cell(
    "Tesina Licenciatura en Fisica, Universidad de Valparaiso \\[LongDash] "
    "\"Movimiento de particulas cargadas en un agujero negro de "
    "Reissner-Nordstrom rodeado por quintaesencia\". Notebook con las "
    "cuatro figuras del Capitulo 8 (Observables y pruebas astrofisicas, "
    "ecs. 8.1-8.14), restringido al plano ecuatorial (Qm=0, K=J): (1) "
    "precesion del periastro, (2) deflexion de una particula "
    "ultrarelativista, (3) radio de la esfera de fotones + ISCO, (4) "
    "retardo de Shapiro. Todas las formulas se verificaron primero en "
    "Python (verificacion_capitulo8.py) antes de escribirse aqui. "
    "Parametros de referencia del capitulo: M=1, Q=Qe=0.3, gamma=0.001, "
    "J=3.6 (distintos de los defaults m=1,M=1,q=0.5,gamma=0.05,Q=0.8 de "
    "los capitulos 4-7, porque este capitulo usa los parametros de "
    "Cardenas et al. 2021 para comparar con la literatura)."
))

# ------------------------------------------------------------------
parts.append(section_cell("0. Parametros"))
sec0 = [
    "Mv = 1.0; Qv = 0.3; gammav = 0.001; Jv = 3.6; mv = 1.0;",
    "",
    "Bfun[r_, Qp_: Qv, gp_: gammav] := 1 - 2 Mv/r + Qp^2/r^2 - gp r;",
    "Veff[r_, qp_, Jp_: Jv, Qp_: Qv, gp_: gammav] :=",
    "  qp Qp/r + Sqrt[Bfun[r, Qp, gp] (mv^2 + Jp^2/r^2)];",
    "Rfun[r_, Ep_, qp_, Jp_: Jv, Qp_: Qv, gp_: gammav] :=",
    "  (Ep - qp Qp/r)^2 - Bfun[r, Qp, gp] (mv^2 + Jp^2/r^2);",
]
parts.append(input_cell(sec0))

# ------------------------------------------------------------------
parts.append(section_cell(
    "1. Figura 8.1: precesi\\[OAcute]n del periastro"
))
parts.append(text_cell(
    "Una orbita circular de radio r0 requiere R(r0)=0, R'(r0)=0 (ec. "
    "8.3), equivalente a un extremo de V+(r)=qQ/r+Sqrt[B(r)(m^2+J^2/r^2)] "
    "(ec. 8.2 y bajo la ecuacion 8.3). La precesion por periodo radial es "
    "Delta_phi=2 pi (J/(r0^2 Sqrt[-R''(r0)/2]) - 1) (ec. 8.7). Se "
    "encuentran e imprimen los tres radios circulares para q=0 (dos "
    "inestables, uno estable) y se verifica R''(r0)<0 en el estable.",
    style="Text"
))
sec1 = [
    "circularOrbits[qp_, Jp_: Jv] := Module[{rs, vals, dv, sc, roots = {}, r0},",
    "   rs = Subdivide[2.0, 60.0, 4000];",
    "   vals = Veff[#, qp, Jp] & /@ rs;",
    "   dv = Differences[vals]/Differences[rs];",
    "   sc = Position[Sign[dv], x_ /; x != Sign[dv[[1]]], {1}, Heads -> False];",
    "   Do[",
    "     r0 = Quiet[FindRoot[",
    "        (Veff[r + 10^-6, qp, Jp] - Veff[r - 10^-6, qp, Jp])/(2 10^-6) == 0,",
    "        {r, rs[[i]]}][[1, 2]]];",
    "     AppendTo[roots, r0],",
    "     {i, Flatten[sc]}];",
    "   DeleteDuplicates[Sort[roots], Abs[#1 - #2] < 0.01 &]];",
    "",
    "roots0 = circularOrbits[0.0];",
    "Print[\"orbitas circulares (q=0): r0 = \", roots0];",
    "",
    "r0stable = roots0[[2]];",
    "E0stable = Veff[r0stable, 0.0];",
    "Rpp0 = D[Rfun[r, E0stable, 0.0], {r, 2}] /. r -> r0stable // N;",
    "Print[\"r0 estable = \", r0stable, \"  E0 = \", E0stable, \"  R''(r0) = \", Rpp0,",
    "  If[Rpp0 < 0, \"  (ESTABLE)\", \"  (INESTABLE -- revisar)\"]];",
    "",
    "deltaPhi[r0_, qp_, Jp_: Jv] := Module[{Rpp2},",
    "   Rpp2 = D[Rfun[r, Veff[r0, qp, Jp], qp, Jp], {r, 2}] /. r -> r0 // N;",
    "   If[Rpp2 >= 0, Missing[],",
    "    2 Pi (Jp/(r0^2 Sqrt[-Rpp2/2]) - 1)]];",
    "",
    "Print[\"Delta_phi en r0 estable (q=0) = \", deltaPhi[r0stable, 0.0], \" rad\"];",
    "",
    "stableBranch[qp_] := Module[{r0s, rGrid, dphis},",
    "   rGrid = Subdivide[7.0, 25.0, 300];",
    "   dphis = Quiet[deltaPhi[#, qp] & /@ rGrid];",
    "   Select[Transpose[{rGrid, dphis}], NumericQ[#[[2]]] && #[[2]] > 0 && #[[2]] < 25 &]];",
    "",
    "fig1 = ListLinePlot[",
    "   {stableBranch[-0.3], stableBranch[0.0], stableBranch[0.3]},",
    "   PlotStyle -> {RGBColor[0.12, 0.47, 0.71], Black, RGBColor[0.84, 0.15, 0.16]},",
    "   PlotLegends -> Placed[LineLegend[{\"q=-0.3\", \"q=0\", \"q=0.3\"}], {0.85, 0.75}],",
    "   AxesLabel -> {\"r0/M\", \"\\[CapitalDelta]\\[Phi] (rad)\"},",
    "   PlotLabel -> \"Precesi\\[OAcute]n del periastro (ec. 8.7)\",",
    "   PlotRange -> {{7, 25}, {0, 25}}, ImageSize -> 650]",
]
parts.append(input_cell(sec1))

# ------------------------------------------------------------------
parts.append(section_cell(
    "2. Figura 8.2: deflexi\\[OAcute]n de una part\\[IAcute]cula ultrarelativista"
))
parts.append(text_cell(
    "En el limite m->0, (du/dphi)^2=1/b^2+(gamma-2EqQ/J^2)u+(q^2Q^2/J^2-1)u^2"
    "+2Mu^3-Q^2u^4 (ec. 8.9), con b=J/E (se usa E=1). El angulo de "
    "deflexion es delta_phi=2 Integral_0^umax du/Sqrt[...] - pi (ec. "
    "8.10), con umax la primera raiz positiva del integrando. Se usa la "
    "sustitucion u=umax Sin[t]^2 para regularizar la raiz cuadrada en el "
    "punto de retorno antes de integrar numericamente.",
    style="Text"
))
sec2 = [
    "integrandDefl[u_, b_, Qp_, gp_, qp_, Ep_: 1.0] := Module[{Jp = b Ep},",
    "   1/b^2 + (gp - 2 Ep qp Qp/Jp^2) u + (qp^2 Qp^2/Jp^2 - 1) u^2 + 2 Mv u^3 - Qp^2 u^4];",
    "",
    "findUmax[b_, Qp_, gp_, qp_] := Module[{us, vals, sc},",
    "   us = Subdivide[10^-8, 1/2.5, 2000];",
    "   vals = integrandDefl[#, b, Qp, gp, qp] & /@ us;",
    "   sc = First[Position[Sign[vals], x_ /; x != Sign[vals[[1]]], {1}, 1, Heads -> False]][[1]];",
    "   u /. FindRoot[integrandDefl[u, b, Qp, gp, qp] == 0, {u, us[[sc - 1]], us[[sc]]}]];",
    "",
    "deflectionOf[b_, Qp_, gp_, qp_] := Module[{umax, integrand},",
    "   umax = findUmax[b, Qp, gp, qp];",
    "   integrand[t_] := Module[{u = umax Sin[t]^2, val},",
    "     val = Max[integrandDefl[u, b, Qp, gp, qp], 0.];",
    "     If[val <= 0, 0., 2 umax Sin[t] Cos[t]/Sqrt[val]]];",
    "   2 NIntegrate[integrand[t], {t, 0, Pi/2}, WorkingPrecision -> 20] - Pi];",
    "",
    "Print[\"checkpoint q=Q=gamma=0 -> 4M/b:\"];",
    "Do[",
    "  d = deflectionOf[b, 0.0, 0.0, 0.0];",
    "  Print[\"  b=\", b, \"  deflexion=\", d, \"  4M/b=\", 4 Mv/b, \"  razon=\", d/(4 Mv/b)],",
    "  {b, {50, 200, 800}}];",
    "",
    "bGrid = Table[10^x, {x, Log10[30], Log10[1000], 0.08}];",
    "fig2curve[qp_] := Transpose[{bGrid, deflectionOf[#, Qv, gammav, qp] & /@ bGrid}];",
    "",
    "fig2 = LogLogPlot[4 Mv/b, {b, 30, 1000},",
    "   PlotStyle -> {Black, Dashed},",
    "   Epilog -> {",
    "     RGBColor[0.12, 0.47, 0.71], Line[Log10 /@ fig2curve[-0.3]],",
    "     RGBColor[0.84, 0.15, 0.16], Line[Log10 /@ fig2curve[0.3]]},",
    "   AxesLabel -> {\"b/M\", \"\\[Delta]\\[Phi] (rad)\"},",
    "   PlotLabel -> \"Deflexi\\[OAcute]n ultrarelativista (ec. 8.10) vs. l\\[IAcute]mite d\\[EAcute]bil 4M/b\",",
    "   ImageSize -> 650]",
]
parts.append(input_cell(sec2))

# ------------------------------------------------------------------
parts.append(section_cell(
    "3. Figura 8.3: esfera de fotones + ISCO"
))
parts.append(text_cell(
    "Orbita fotonica circular (q=m=0): 4Q^2 u_ph^3-6M u_ph^2+2u_ph-gamma=0 "
    "(ec. 8.11), independiente de b. Para Q=gamma=0 da u_ph=1/(3M) "
    "(Schwarzschild); para gamma=0 se reduce a la cuadratica de "
    "Reissner-Nordstrom puro. La ISCO (ec. 8.13) resuelve simultaneamente "
    "R=R'=R''=0; se encuentra por biseccion sobre J buscando donde las dos "
    "raices circulares interiores se funden.",
    style="Text"
))
sec3 = [
    "photonEq[u_, Qp_, gp_] := 4 Qp^2 u^3 - 6 Mv u^2 + 2 u - gp;",
    "",
    "uSchw = u /. FindRoot[photonEq[u, 0.0, 0.0] == 0, {u, 0.3}];",
    "Print[\"Q=gamma=0: r_ph=\", 1/uSchw, \"  (esperado 3M=\", 3 Mv, \")\"];",
    "",
    "uRN = u /. FindRoot[photonEq[u, 0.3, 0.0] == 0, {u, 0.3}];",
    "rphRNformula = (3 Mv + Sqrt[9 Mv^2 - 8 0.3^2])/2;",
    "Print[\"gamma=0, Q=0.3: r_ph (cubica)=\", 1/uRN, \"  formula RN=\", rphRNformula];",
    "",
    "rphOf[Qe_, gp_] := Module[{u},",
    "   u = u /. FindRoot[photonEq[u, Qe, gp] == 0, {u, 0.3}];",
    "   1/u];",
    "",
    "fig3 = Plot[{rphOf[Qe, 0.0], rphOf[Qe, 0.02], rphOf[Qe, 0.05]}, {Qe, 0, 0.9},",
    "   PlotStyle -> {Black, RGBColor[0.12, 0.47, 0.71], RGBColor[0.84, 0.15, 0.16]},",
    "   PlotLegends -> Placed[LineLegend[{\"\\[Gamma]=0\", \"\\[Gamma]=0.02\", \"\\[Gamma]=0.05\"}], {0.8, 0.8}],",
    "   AxesLabel -> {\"Qe/M\", \"r_ph/M\"},",
    "   PlotLabel -> \"Radio de la esfera de fotones (ec. 8.11)\",",
    "   ImageSize -> 650];",
    "",
    "(* ISCO: biseccion sobre J buscando la fusion de las dos raices interiores *)",
    "dVdrIsco[r_, Jp_] := (Veff[r + 10^-6, 0.0, Jp] - Veff[r - 10^-6, 0.0, Jp])/(2 10^-6);",
    "nInnerRoots[Jp_] := Module[{rs, vals, sc},",
    "   rs = Subdivide[2.0, 20.0, 2000];",
    "   vals = dVdrIsco[#, Jp] & /@ rs;",
    "   Length[Position[Sign[vals], x_ /; x != Sign[vals[[1]]], {1}, Heads -> False]]];",
    "",
    "{loJ, hiJ} = {3.0, 3.6};",
    "Do[",
    "  midJ = (loJ + hiJ)/2;",
    "  If[nInnerRoots[midJ] >= 2, hiJ = midJ, loJ = midJ],",
    "  {40}];",
    "Jisco = loJ;",
    "rsIsco = Subdivide[2.0, 20.0, 4000];",
    "valsIsco = dVdrIsco[#, Jisco + 10^-4] & /@ rsIsco;",
    "scIsco = Flatten[Position[Sign[valsIsco], x_ /; x != Sign[valsIsco[[1]]], {1}, Heads -> False]];",
    "rootsIsco = (r /. FindRoot[dVdrIsco[r, Jisco + 10^-4] == 0, {r, rsIsco[[#]]}]) & /@ scIsco;",
    "Print[\"J_isco (biseccion) ~ \", Jisco, \"  (texto: ~3.395)\"];",
    "Print[\"r_isco (raices fundiendose) ~ \", Mean[rootsIsco], \"  (texto: ~6.0M)\"];",
]
parts.append(input_cell(sec3))

# ------------------------------------------------------------------
parts.append(section_cell(
    "4. Figura 8.4: retardo de Shapiro"
))
parts.append(text_cell(
    "t(R)-t(r0)=Integral_r0^R (E-qQ/r)/(B(r) Sqrt[(E-qQ/r)^2-B(r)J^2/r^2]) dr "
    "(ec. 8.14, con J fijado por la condicion de punto de retorno en r0). "
    "Delta_t resta el tiempo de propagacion en linea recta Sqrt[R^2-r0^2]. "
    "Se usa la sustitucion r=r0+x^2 para regularizar la raiz en r0. "
    "\\[LongDash] HALLAZGO A REVISAR: el limite clasico citado en el texto "
    "para q=Q=gamma=0, r0<<R es Delta_t~2M ln(2R/r0)+2M; la verificacion "
    "en Python (verificacion_capitulo8.py) sugiere que la constante "
    "aditiva correcta es +M (formula estandar de Weinberg/PPN, "
    "Delta_t=2M ln[(R+Sqrt[R^2-r0^2])/r0]+M Sqrt[(R-r0)/(R+r0)] -> "
    "2M ln(2R/r0)+M), verificada aqui tambien.",
    style="Text"
))
sec4 = [
    "shapiroDt[r0_, Robs_, Qp_, gp_, qp_, Ep_: 1.0] := Module[{Br0, Jp, integrand, g, xmax, integral, straight},",
    "   Br0 = Bfun[r0, Qp, gp];",
    "   Jp = r0 (Ep - qp Qp/r0)/Sqrt[Br0];",
    "   integrand[r_] := Module[{Br = Bfun[r, Qp, gp], val},",
    "     val = Max[(Ep - qp Qp/r)^2 - Br Jp^2/r^2, 0.];",
    "     If[val <= 0, 0., (Ep - qp Qp/r)/(Br Sqrt[val])]];",
    "   g[x_] := 2 x integrand[r0 + x^2];",
    "   xmax = Sqrt[Robs - r0];",
    "   integral = NIntegrate[g[x], {x, 0, xmax}, WorkingPrecision -> 20, PrecisionGoal -> 12];",
    "   straight = Sqrt[Robs^2 - r0^2];",
    "   integral - straight];",
    "",
    "weinbergShapiro[r0_, Robs_] := 2 Mv Log[(Robs + Sqrt[Robs^2 - r0^2])/r0] + Mv Sqrt[(Robs - r0)/(Robs + r0)];",
    "",
    "Print[\"comparacion en r0=1000M, R=10^6 M (q=Q=gamma=0):\"];",
    "dtBig = shapiroDt[1000., 10.^6, 0.0, 0.0, 0.0];",
    "wBig = weinbergShapiro[1000., 10.^6];",
    "naiveBig = 2 Mv Log[2 10.^6/1000.] + 2 Mv;",
    "Print[\"  numerico=\", dtBig, \"  Weinberg(+M)=\", wBig, \"  '+2M'=\", naiveBig];",
    "Print[\"  |numerico-Weinberg|=\", Abs[dtBig - wBig], \"  |numerico-'+2M'|=\", Abs[dtBig - naiveBig]];",
    "",
    "fig4a = Plot[shapiroDt[r0, 300., Qv, gammav, 0.0], {r0, 10, 60},",
    "   PlotStyle -> {Black, Thickness[0.003]},",
    "   AxesLabel -> {\"r0/M\", \"\\[CapitalDelta]t/M\"},",
    "   PlotLabel -> \"Retardo de Shapiro vs. r0 (q=0)\", ImageSize -> 420];",
    "",
    "fig4b = Plot[shapiroDt[30., 300., Qv, gammav, qp], {qp, -0.4, 0.4},",
    "   PlotStyle -> {RGBColor[0.84, 0.15, 0.16], Thickness[0.003]},",
    "   AxesLabel -> {\"q\", \"\\[CapitalDelta]t/M (r0=30M)\"},",
    "   PlotLabel -> \"Retardo de Shapiro vs. q\", ImageSize -> 420];",
    "",
    "fig4 = Row[{fig4a, fig4b}]",
]
parts.append(input_cell(sec4))

# ------------------------------------------------------------------
parts.append(section_cell("5. S\\[IAcute]ntesis y conclusiones"))
parts.append(text_cell(
    "Este notebook reproduce en Wolfram Mathematica, de forma independiente "
    "de Python (mismos parametros del capitulo: M=1, Q=0.3, gamma=0.001, "
    "J=3.6), las cuatro figuras del Capitulo 8: (1) precesion del "
    "periastro con su formula epiciclica (ec. 8.7), verificada tambien "
    "contra integracion no lineal completa de la orbita en Python; (2) "
    "deflexion de una particula ultrarelativista (ecs. 8.9-8.10), "
    "verificada contra el limite fotonico estandar 4M/b y la correccion "
    "de Reissner-Nordstrom 15*pi/4 M^2-4Q^2; (3) el radio de la esfera de "
    "fotones (ec. 8.11), verificado contra Schwarzschild (Q=0) y "
    "Reissner-Nordstrom puro (formula cuadratica cerrada), mas el bloque "
    "numerico de la ISCO (ec. 8.13); y (4) el retardo de Shapiro (ec. "
    "8.14). "
    "\\[LongDash] Nota importante: la verificacion en Python de la Seccion "
    "4 sugiere que la constante aditiva del limite clasico de Shapiro "
    "citada en el borrador del capitulo (+2M) deberia ser +M (formula "
    "estandar de Weinberg/PPN Delta_t=2M ln[(R+Sqrt[R^2-r0^2])/r0]+M "
    "Sqrt[(R-r0)/(R+r0)], que para R>>r0 da 2M ln(2R/r0)+M); esto NO "
    "afecta las figuras (construidas con la formula exacta ec. 8.14, "
    "verificada correcta), solo el limite asintotico citado en el texto "
    "-- se recomienda confirmarlo con el asesor antes de cerrar el "
    "capitulo."
))

nb_content = "Notebook[{\n\n" + ",\n\n".join(parts) + "\n\n}]\n"

out_path = "/home/claude/tesina/notebooks/Capitulo8_Graficos.nb"
with open(out_path, "w", encoding="utf-8") as f:
    f.write(nb_content)
print("Escrito:", out_path, len(nb_content), "bytes")
