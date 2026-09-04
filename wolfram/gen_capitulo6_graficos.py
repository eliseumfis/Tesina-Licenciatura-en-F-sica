#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Capitulo6_Graficos.nb: notebook con las cuatro figuras
recomendadas para el Capitulo 6 (Movimiento azimutal phi y temporal t):
  (1) phi(lambda): forma cerrada (ecs. 6.9-6.14) vs integracion numerica
      directa de dphi/dlambda.
  (2) dt/dlambda(r): perfil racional con polos simples en los tres
      horizontes (ecs. 6.15-6.18, 6.40).
  (3) Residuos Res_-, Res_+, Res_++ vs energia E (ecs. 6.37-6.39).
  (4) Trayectoria completa (r,theta,phi,t)(lambda): sector radial integrado
      numericamente (sin necesidad de las funciones de Lauricella del
      capitulo 7) + sectores angular/azimutal/temporal de este capitulo.
Replica exactamente los calculos ya verificados en Python
(plot_phi_lambda_cerrada_vs_numerica.py, plot_dt_dlambda_horizontes.py,
plot_residuos_vs_E.py, plot_trayectoria_completa_r_t_phi.py)."""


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
    "Capitulo 6 \\[LongDash] Figuras: movimiento azimutal phi y temporal t"
))

parts.append(text_cell(
    "Tesina Licenciatura en Fisica, Universidad de Valparaiso \\[LongDash] "
    "\"Movimiento de particulas cargadas en un agujero negro de "
    "Reissner-Nordstrom rodeado por quintaesencia\". Notebook con las "
    "cuatro figuras recomendadas para el Capitulo 6 (Movimiento azimutal "
    "phi y temporal t): (1) phi(lambda) en forma cerrada vs integracion "
    "numerica, (2) el perfil racional dt/dlambda(r) con sus tres polos "
    "en los horizontes, (3) los residuos en cada horizonte vs energia E, "
    "y (4) una trayectoria completa (r,theta,phi,t)(lambda) combinando "
    "los tres sectores. Replica exactamente los calculos ya verificados "
    "en Python. Parametros de referencia: M=1, Q=0.8 (Qe=0.48, Qm=0.64), "
    "gamma=0.05, m=1, q=0.5, K=4, J=3."
))

# ------------------------------------------------------------------
parts.append(section_cell("0. Parametros y horizontes"))
sec0 = [
    "ClearAll[Bfun]",
    "Mv = 1.0; Qv = 0.8; gammav = 0.05; Qev = 0.48; Qmv = 0.64;",
    "mv = 1.0; qv = 0.5; Kv = 4.0; Jv = 3.0;",
    "",
    "horRoots = r /. NSolve[-gammav r^3 + r^2 - 2 Mv r + Qv^2 == 0, r, Reals];",
    "horRoots = Sort[horRoots];",
    "{rm, rp, rpp} = horRoots;",
    "Print[\"horizontes: r-=\", rm, \"  r+=\", rp, \"  r++=\", rpp];",
    "",
    "Jcal = Sqrt[Kv^2 + qv^2 Qmv^2];",
    "xi0m = -qv Qmv Jv/Jcal^2;",
    "Acalm = Kv Sqrt[Jcal^2 - Jv^2]/Jcal^2;",
    "period5 = 2 Pi/Jcal;",
    "Print[\"Jcal=\", Jcal, \"  xi0=\", xi0m, \"  A=\", Acalm, \"  periodo angular=\", period5];",
]
parts.append(input_cell(sec0))

# ------------------------------------------------------------------
parts.append(section_cell(
    "1. Figura 1: \\[Phi](\\[Lambda]) forma cerrada vs. integraci\\[OAcute]n num\\[EAcute]rica"
))
parts.append(text_cell(
    "De d\\[Phi]/d\\[Lambda]=csc^2(theta)[J+qQm cos(theta)] (ec. 6.1) e "
    "integrando con la sustitucion psi=Jcal(lambda-lambda0) y la formula "
    "estandar de Gradshteyn-Ryzhik (ec. 6.11), se obtiene la forma cerrada "
    "(ecs. 6.9-6.14). Se verifica contra la integracion numerica directa "
    "de dphi/dlambda (mismo metodo que la Figura 4 del capitulo 5), "
    "desenrollando (Unwrap) la rama del ArcTan cada vez que su argumento "
    "cruza un polo (periodo pi, no 2pi).",
    style="Text"
))
sec1 = [
    "alpham = 1 - xi0m; alphap = 1 + xi0m; Av = Acalm;",
    "",
    "nPeriods1 = 3.0;",
    "lamGrid1 = Subdivide[0., nPeriods1 period5, 8000];",
    "psiGrid1 = Jcal lamGrid1;",
    "xiGrid1 = xi0m + Acalm Cos[psiGrid1];",
    "",
    "uGrid1 = Jv + qv Qmv xiGrid1;",
    "dphidlamGrid1 = uGrid1/(1 - xiGrid1^2);",
    "trapzInc1 = Differences[lamGrid1] (Most[dphidlamGrid1] + Rest[dphidlamGrid1])/2;",
    "phiNum1 = Prepend[Accumulate[trapzInc1], 0.];",
    "",
    "(* el salto de la rama principal de ArcTan mide pi, no 2 pi; se ",
    " duplica el angulo antes de llamar a Unwrap (que asume period. 2pi ",
    " por defecto) y se divide por 2 al final -- mismo resultado que ",
    " np.unwrap(..., period=np.pi) usado en la verificacion Python. *)",
    "t1raw = ArcTan[Sqrt[(alpham + Av)/(alpham - Av)] Tan[psiGrid1/2]];",
    "t1unw = Unwrap[2 t1raw]/2;",
    "t2raw = ArcTan[Sqrt[(alphap - Av)/(alphap + Av)] Tan[psiGrid1/2]];",
    "t2unw = Unwrap[2 t2raw]/2;",
    "",
    "coef1v = (Jv + qv Qmv)/(Jcal Sqrt[alpham^2 - Av^2]);",
    "coef2v = (Jv - qv Qmv)/(Jcal Sqrt[alphap^2 - Av^2]);",
    "phiCerr1 = coef1v t1unw + coef2v t2unw;",
    "phiCerr1 = phiCerr1 - First[phiCerr1];",
    "",
    "diff1 = Max[Abs[phiCerr1 - phiNum1]];",
    "Print[\"diferencia maxima phi_cerrada - phi_numerica = \", diff1, \" rad\"];",
    "",
    "fig1a = ListLinePlot[Transpose[{lamGrid1, phiNum1}],",
    "   PlotStyle -> {GrayLevel[0.4], Thickness[0.006]},",
    "   PlotLegends -> Placed[LineLegend[{\"integracion numerica directa\"}], {0.25, 0.85}],",
    "   AxesLabel -> {\"\\[Lambda]\", \"\\[Phi](\\[Lambda])\"},",
    "   PlotLabel -> \"phi(lambda): forma cerrada (ecs. 6.9-6.14) vs. numerica\",",
    "   ImageSize -> 620];",
    "",
    "fig1b = ListLinePlot[Transpose[{lamGrid1, phiCerr1}],",
    "   PlotStyle -> {RGBColor[0.84, 0.15, 0.16], Thickness[0.0025], Dashing[0.02]}];",
    "",
    "fig1 = Show[fig1a, fig1b]",
]
parts.append(input_cell(sec1))

# ------------------------------------------------------------------
parts.append(section_cell(
    "2. Figura 2: perfil de dt/d\\[Lambda](r) \\[LongDash] polos en los horizontes"
))
parts.append(text_cell(
    "dt/dlambda = N(r)/D(r) (ecs. 6.15-6.18) con D(r)=(r-r_-)(r-r_+)(r_++-r) "
    "(ec. 6.16, notese el ultimo factor invertido) tiene tres polos simples "
    "exactamente en los horizontes. Se verifica que la forma racional cruda "
    "coincide, a precision de maquina, con la descomposicion en fracciones "
    "parciales Q(r)+Res_-/(r-r_-)+Res_+/(r-r_+)+Res_++/(r-r_++) (ec. 6.40), "
    "usando E=0.85 (energia de referencia de esta figura y de la Figura 4).",
    style="Text"
))
sec2 = [
    "Ev = 0.85;",
    "rgammav = 1/(3 gammav);",
    "S1v = rm + rp + rpp;",
    "",
    "Dcal[r_] := (r - rm) (r - rp) (rpp - r);",
    "Dcalp[r_] := (r - rp) (rpp - r) + (r - rm) (rpp - r) - (r - rm) (r - rp);",
    "Ncal[r_] := 3 rgammav r^2 (Ev r^2 - qv Qev r);",
    "dtdlamRaw[r_] := Ncal[r]/Dcal[r];",
    "",
    "ResM = Ncal[rm]/Dcalp[rm]; ResP = Ncal[rp]/Dcalp[rp]; ResPP = Ncal[rpp]/Dcalp[rpp];",
    "Print[\"Res(r-)=\", ResM, \"  Res(r+)=\", ResP, \"  Res(r++)=\", ResPP];",
    "",
    "dtdlamPartial[r_] := -3 rgammav (Ev r + Ev S1v - qv Qev) + ResM/(r - rm) + ResP/(r - rp) + ResPP/(r - rpp);",
    "",
    "testPts = {0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 12.0, 16.0, 20.0, 30.0};",
    "maxDiff2 = Max[Abs[(dtdlamRaw[#] - dtdlamPartial[#]) & /@ testPts]];",
    "Print[\"diferencia maxima raw vs. fracciones parciales: \", maxDiff2];",
    "",
    "eps2 = 0.001;",
    "fig2 = Plot[dtdlamRaw[r], {r, 0.15, 30},",
    "   Exclusions -> {r == rm, r == rp, r == rpp},",
    "   PlotStyle -> {RGBColor[0.17, 0.63, 0.17], Thickness[0.003]},",
    "   PlotRange -> {{0.15, 30}, {-400, 400}},",
    "   Epilog -> {RGBColor[0.84, 0.15, 0.16], Dashed,",
    "     Line[{{rm, -400}, {rm, 400}}], Line[{{rp, -400}, {rp, 400}}], Line[{{rpp, -400}, {rpp, 400}}],",
    "     Text[Style[\"r_-\", 12, RGBColor[0.84, 0.15, 0.16]], {rm, 380}],",
    "     Text[Style[\"r_+\", 12, RGBColor[0.84, 0.15, 0.16]], {rp, 380}],",
    "     Text[Style[\"r_++\", 12, RGBColor[0.84, 0.15, 0.16]], {rpp, 380}]},",
    "   AxesLabel -> {\"r\", \"dt/d\\[Lambda]\"},",
    "   PlotLabel -> \"Perfil de dt/dlambda(r): polos simples en los tres horizontes (E=\" <> ToString[Ev] <> \")\",",
    "   ImageSize -> 650]",
]
parts.append(input_cell(sec2))

# ------------------------------------------------------------------
parts.append(section_cell(
    "3. Figura 3: residuos vs. energ\\[IAcute]a E"
))
parts.append(text_cell(
    "Res_i(E) es exactamente lineal en E (ecs. 6.37-6.39), ya que N(r_i) es "
    "lineal en E a r_i fijo y D'(r_i) no depende de E. Se verifica ajustando "
    "una recta y comprobando que el residuo del ajuste es ~0.",
    style="Text"
))
sec3 = [
    "ResMofE[Ep_] := -3 rgammav rm^3 (Ep rm - qv Qev)/((rp - rm) (rpp - rm));",
    "ResPofE[Ep_] := 3 rgammav rp^3 (Ep rp - qv Qev)/((rp - rm) (rpp - rp));",
    "ResPPofE[Ep_] := -3 rgammav rpp^3 (Ep rpp - qv Qev)/((rpp - rm) (rpp - rp));",
    "",
    "fitCheck[fn_] := Module[{Es, vals, fit},",
    "   Es = Subdivide[0.2, 2.0, 60];",
    "   vals = fn /@ Es;",
    "   fit = Fit[Transpose[{Es, vals}], {1, E1}, E1];",
    "   Max[Abs[vals - (fit /. E1 -> #) & /@ Es]]];",
    "",
    "Print[\"residuo ajuste lineal Res(r-): \", fitCheck[ResMofE]];",
    "Print[\"residuo ajuste lineal Res(r+): \", fitCheck[ResPofE]];",
    "Print[\"residuo ajuste lineal Res(r++): \", fitCheck[ResPPofE]];",
    "",
    "panelR[fn_, lbl_, col_] := Plot[fn[Ep], {Ep, 0.2, 2.0},",
    "   PlotStyle -> {col, Thickness[0.003]},",
    "   Epilog -> {Black, PointSize[0.02], Point[{0.85, fn[0.85]}]},",
    "   AxesLabel -> {\"E\", \"residuo\"}, PlotLabel -> lbl, ImageSize -> 380];",
    "",
    "fig3 = Row[{panelR[ResMofE, \"Res(r_-)\", RGBColor[0.58, 0.4, 0.74]],",
    "    panelR[ResPofE, \"Res(r_+)\", RGBColor[0.12, 0.47, 0.71]],",
    "    panelR[ResPPofE, \"Res(r_++)\", RGBColor[0.17, 0.63, 0.17]]}]",
]
parts.append(input_cell(sec3))

# ------------------------------------------------------------------
parts.append(section_cell(
    "4. Figura 4: trayectoria completa (r,\\[Theta],\\[Phi],t)(\\[Lambda])"
))
parts.append(text_cell(
    "Se integra el sector radial (dr/dlambda)^2=P5(r) (ec. 7.5) de forma "
    "puramente numerica (r''=P5'(r)/2, sin necesidad de las funciones de "
    "Lauricella del capitulo 7), eligiendo E=0.999995*E_crit donde E_crit "
    "es la energia critica (biseccion sobre el numero de raices reales de "
    "P5) que hace coincidir dos raices en una barrera radial. La particula "
    "sale desde el turning point r_b con un escape casi-marginal (varias "
    "oscilaciones angulares visibles cerca de la barrera antes de escapar), "
    "enteramente dentro de la Zona III (sin cruzar horizontes, evitando asi "
    "los polos de dt/dlambda). Se combina con theta(lambda) (cap. 5) y "
    "phi(lambda) (secc. 1) para obtener la trayectoria completa.",
    style="Text"
))
sec4 = [
    "P5coeffs[Ep_] := {mv^2 gammav, (Ep^2 - mv^2), (2 mv^2 Mv + Kv^2 gammav - 2 Ep qv Qev),",
    "    -(mv^2 Qv^2 + Kv^2 - qv^2 Qev^2), 2 Mv Kv^2, -Kv^2 Qv^2};",
    "P5fun[r_, Ep_] := Dot[P5coeffs[Ep], {r^5, r^4, r^3, r^2, r, 1}];",
    "P5pfun[r_, Ep_] := Dot[{5, 4, 3, 2, 1} P5coeffs[Ep][[1 ;; 5]], {r^4, r^3, r^2, r, 1}];",
    "",
    "nRealRoots[Ep_] := Length[Select[r /. NSolve[P5fun[r, Ep] == 0, r], Element[#, Reals] &]];",
    "",
    "{loE, hiE} = {0.90, 0.94};",
    "Do[",
    "  midE = (loE + hiE)/2;",
    "  If[nRealRoots[midE] >= 3, loE = midE, hiE = midE],",
    "  {60}];",
    "Ecrit = loE;",
    "rootsCrit = r /. NSolve[P5fun[r, Ecrit] == 0, r];",
    "rBarrera = Max[Select[rootsCrit, Element[#, Reals] &]];",
    "Print[\"E_crit=\", Ecrit, \"  r_barrera=\", rBarrera];",
    "",
    "Ev4 = 0.999995 Ecrit;",
    "rootsE4 = Select[r /. NSolve[P5fun[r, Ev4] == 0, r], Element[#, Reals] &];",
    "rb4 = Max[rootsE4];",
    "Print[\"E=\", Ev4, \"  turning point r_b=\", rb4];",
    "",
    "rcut4 = 8.0;",
    "solR = NDSolve[{rr''[lam] == 0.5 P5pfun[rr[lam], Ev4], rr[0] == rb4, rr'[0] == 0,",
    "     WhenEvent[rr[lam] >= rcut4, \"StopIntegration\"]},",
    "    rr, {lam, 0, 200}, MaxStepSize -> 0.005];",
    "lamMax4 = rr[\"Domain\"] /. solR[[1]] // First // Last;",
    "Print[\"lambda_max (hasta r=\", rcut4, \") = \", lamMax4];",
    "",
    "lamGrid4 = Subdivide[0., lamMax4, 4000];",
    "rLam4 = rr[lamGrid4] /. solR[[1]];",
    "",
    "constraintDiff4 = Max[Abs[(D[rr[lam], lam] /. solR[[1]] /. lam -> #)^2 - P5fun[rr[#] /. solR[[1]], Ev4] & /@ lamGrid4]];",
    "Print[\"verificacion (dr/dlambda)^2=P5(r): diferencia maxima = \", constraintDiff4];",
    "",
    "xiLam4 = xi0m + Acalm Cos[Jcal lamGrid4];",
    "thLam4 = ArcCos[Clip[xiLam4, {-1, 1}]];",
    "uLam4 = Jv + qv Qmv xiLam4;",
    "dphidlam4 = uLam4/(1 - xiLam4^2);",
    "trapzInc4 = Differences[lamGrid4] (Most[dphidlam4] + Rest[dphidlam4])/2;",
    "phiLam4 = Prepend[Accumulate[trapzInc4], 0.];",
    "",
    "dtdlam4 = Ncal[rLam4]/Dcal[rLam4];",
    "trapzIncT4 = Differences[lamGrid4] (Most[dtdlam4] + Rest[dtdlam4])/2;",
    "tLam4 = Prepend[Accumulate[trapzIncT4], 0.];",
    "Print[\"t(lambda) monotona creciente: \", And @@ Thread[Differences[tLam4] > 0]];",
    "",
    "posXYZ4 = Transpose[{rLam4 Sin[thLam4] Cos[phiLam4], rLam4 Sin[thLam4] Sin[phiLam4], rLam4 Cos[thLam4]}];",
    "",
    "fig4a = ListLinePlot[Transpose[{lamGrid4, rLam4}], PlotStyle -> {RGBColor[0.17, 0.63, 0.17], Thickness[0.003]},",
    "   AxesLabel -> {\"\\[Lambda]\", \"r(\\[Lambda])\"}, PlotLabel -> \"Sector radial: escape casi-marginal\", ImageSize -> 420];",
    "fig4b = ListLinePlot[Transpose[{lamGrid4, tLam4}], PlotStyle -> {RGBColor[0.58, 0.4, 0.74], Thickness[0.003]},",
    "   AxesLabel -> {\"\\[Lambda]\", \"t(\\[Lambda])\"}, PlotLabel -> \"Sector temporal: t(\\[Lambda]) mon\\[OAcute]tona\", ImageSize -> 420];",
    "fig4c = Graphics3D[{GrayLevel[0.85], Opacity[0.4], Sphere[{0, 0, 0}, rp],",
    "    RGBColor[0.17, 0.63, 0.17], Thickness[0.004], Line[posXYZ4]},",
    "   Boxed -> False, Axes -> False, ImageSize -> 420, ViewPoint -> {1.3, -2.4, 1.1},",
    "   PlotLabel -> Style[\"Trayectoria 3D completa (esfera = r_+)\", 11]];",
    "",
    "fig4 = Row[{fig4a, fig4b, fig4c}]",
]
parts.append(input_cell(sec4))

# ------------------------------------------------------------------
parts.append(section_cell("5. Conclusiones"))
parts.append(text_cell(
    "Este notebook reproduce en Wolfram Mathematica, de forma independiente "
    "de Python (mismos parametros de referencia M=1, Q=0.8, gamma=0.05, "
    "m=1, q=0.5, K=4, J=3), las cuatro figuras recomendadas para el "
    "Capitulo 6: (1) la forma cerrada de phi(lambda) (ecs. 6.9-6.14), "
    "verificada contra integracion numerica directa; (2) el perfil racional "
    "dt/dlambda(r), con sus tres polos simples exactamente en los "
    "horizontes, verificado contra su descomposicion en fracciones "
    "parciales (ec. 6.40); (3) la linealidad exacta de los residuos "
    "Res_-, Res_+, Res_++ en la energia E; y (4) una trayectoria completa "
    "(r,theta,phi,t)(lambda) que combina el sector radial (integrado "
    "numericamente, sin necesidad de las funciones de Lauricella del "
    "capitulo 7) con los sectores angular, azimutal y temporal ya resueltos "
    "en forma cerrada en los capitulos 5 y 6."
))

nb_content = "Notebook[{\n\n" + ",\n\n".join(parts) + "\n\n}]\n"

out_path = "/home/claude/tesina/notebooks/Capitulo6_Graficos.nb"
with open(out_path, "w", encoding="utf-8") as f:
    f.write(nb_content)
print("Escrito:", out_path, len(nb_content), "bytes")
