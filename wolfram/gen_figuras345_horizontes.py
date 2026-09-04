#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de Figuras345_Horizontes.nb: respaldo Wolfram Mathematica,
pedagogico y autocontenido, de las Figuras 3, 4 y 5 de
procedimiento_orbitas_generales_3 CON LOS HORIZONTES (Cauchy r_-, eventos
r_+, y cosmologico r_++ donde tiene sentido) dibujados en todos los
paneles. Sigue el patron ya usado en este proyecto (celdas
Cell[BoxData["..."],"Input"] en texto plano, sin RowBox). Es el
companero en Mathematica de python/plot_figuras_345_horizontes.py (mismas
formulas, mismos parametros por defecto, mismo criterio de horizontes).
No se ejecuta aca (no hay wolframscript en ningun entorno de este
proyecto); verificado por consistencia cruzada con el script de Python
(mismas formulas, mismo patron numerico r''=P5'(r)/2 ya validado)."""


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
    "Figuras 3, 4 y 5 con horizontes \\[LongDash] respaldo pedag\\[OAcute]gico"
))

parts.append(text_cell(
    "Tesina Licenciatura en Fisica, Universidad de Valparaiso \\[LongDash] "
    "\"Movimiento de particulas cargadas en un agujero negro de "
    "Reissner-Nordstrom dionico rodeado por quintaesencia\" (w_q=-2/3). "
    "QUE HACE ESTE NOTEBOOK: reproduce las Figuras 3 (trayectorias "
    "proyectadas (x,y) para los 4 regimenes), 4 (trayectoria 3D del "
    "regimen marginal sobre el cono de Poincare) y 5 (analogos fotonicos "
    "OFK/OSK/COFK/COSK) del documento procedimiento_orbitas_generales_3, "
    "agregando en TODOS los paneles, como minimo, el horizonte de Cauchy "
    "r_- (punteado) y el horizonte de eventos r_+ (trazo discontinuo). El "
    "horizonte cosmologico r_++ (trazo-punto) se agrega solo en los "
    "paneles cuyo rango visible en r llega lo bastante lejos (los "
    "paneles zoomeados cerca de r_U, como el regimen marginal o "
    "COFK/COSK, lo omiten para no arruinar la escala). ES AUTOCONTENIDO: "
    "no depende de ningun otro notebook de este proyecto. COMO USARLO: "
    "abrir y evaluar todas las celdas en orden (Evaluation > Evaluate "
    "Notebook); al final se exportan 3 PDFs a la misma carpeta del "
    "notebook. COMO CAMBIAR PARAMETROS: todos los parametros fisicos y "
    "las energias/epsilons de cada regimen estan agrupados y comentados "
    "en la Seccion 0, mas abajo; no hace falta tocar nada mas. Formulas "
    "ya verificadas numericamente en python/verificacion_orbitas_generales.py "
    "y en plot_figuras_345_horizontes.py (verificacion cruzada Python/Mathematica)."
))

# ------------------------------------------------------------------
parts.append(section_cell("0. Par\\[AAcute]metros (cambialos ac\\[AAcute])"))
sec0 = [
    "(* --- parametros fisicos: masa/cargas del agujero negro, parametro *)",
    "(* de quintaesencia, masa/carga de la particula de prueba, y las   *)",
    "(* constantes de movimiento K (Carter generalizada) y J (momento   *)",
    "(* angular azimutal canonico). Cambialos aca si queres explorar    *)",
    "(* otro caso. *)",
    "Mv = 1.0; Qv = 0.8; gammav = 0.05; Qev = 0.48; Qmv = 0.64;",
    "mv = 1.0; qv = 0.5; Kv = 4.0; Jv = 3.0;",
    "Print[\"Qe^2+Qm^2 = \", Qev^2 + Qmv^2, \"  (debe ser Q^2 = \", Qv^2, \")\"];",
    "",
    "(* --- energias de referencia por regimen (cambialas aca) --- *)",
    "EaRebote = 0.80;         (* (a) rebote/ligada y (b) dispersion: mismo E, dos ramas de P5 *)",
    "EdCaptura = 0.96;        (* (d) captura -- debe ser mayor que E_U(K), ver Seccion 2 *)",
    "epsMarginal = 10.0^-6;   (* (c)/COFK/COSK: distancia relativa a r_U via WhenEvent, ver Seccion 3 *)",
    "offsetMarginal = 0.2;    (* (c)/COFK/COSK: distancia inicial (en r) al arrancar desde/hacia r_U *)",
    "EListDispersion = {0.70, 0.78, 0.83, 0.86};   (* curva de energias, paneles OFK/OSK *)",
    "epsStopListMarginal = {10.0^-3, 10.0^-5, 10.0^-6};  (* curva de cortes, paneles COFK/COSK *)",
]
parts.append(input_cell(sec0))

# ------------------------------------------------------------------
parts.append(section_cell(
    "1. F\\[IAcute]sica: B(r), horizontes, P5(r), V_eff(r,K), r_U(K)/E_U(K)"
))
parts.append(text_cell(
    "Formulas ya verificadas en el resto del proyecto (ver "
    "verificacion_orbitas_generales.py); aca solo se reutilizan. "
    "(dr/dlambda)^2=P5(r); se integra la EDO de 2do orden equivalente "
    "r''=P5'(r)/2 (patron numerico robusto de este proyecto, evita la "
    "ambiguedad de signo de r'=+-Sqrt[P5(r)] en los puntos de retorno)."
))
sec1 = [
    "Bfun[r_] := 1 - 2 Mv/r + Qv^2/r^2 - gammav r;",
    "",
    "(* Horizontes: raices de B(r)=0. Hay hasta 3 raices reales positivas: *)",
    "(* r_- (Cauchy) < r_+ (eventos) < r_++ (cosmologico, por la           *)",
    "(* quintaesencia). *)",
    "horRoots = Sort[r /. NSolve[-gammav r^3 + r^2 - 2 Mv r + Qv^2 == 0, r, Reals]];",
    "{rMinus, rPlus, rPP} = horRoots;",
    "Print[\"Horizontes: r_-(Cauchy)=\", rMinus, \"   r_+(eventos)=\", rPlus,",
    "    \"   r_++(cosmologico)=\", rPP];",
    "",
    "P5coeffs[Ep_, Kp_: Kv] := {mv^2 gammav, (Ep^2 - mv^2),",
    "    (2 mv^2 Mv + Kp^2 gammav - 2 Ep qv Qev),",
    "    -(mv^2 Qv^2 + Kp^2 - qv^2 Qev^2), 2 Mv Kp^2, -Kp^2 Qv^2};",
    "P5fun[r_, Ep_, Kp_: Kv] := Dot[P5coeffs[Ep, Kp], {r^5, r^4, r^3, r^2, r, 1}];",
    "P5pfun[r_, Ep_, Kp_: Kv] := Dot[{5, 4, 3, 2, 1} P5coeffs[Ep, Kp][[1 ;; 5]], {r^4, r^3, r^2, r, 1}];",
    "realRootsPhysical[Ep_, Kp_: Kv] := Sort[Select[r /. NSolve[P5fun[r, Ep, Kp] == 0, r],",
    "     Element[#, Reals] &]];",
    "",
    "Veff[r_, Kp_: Kv] := qv Qev/r + Sqrt[Max[Bfun[r] (mv^2 + Kp^2/r^2), 0]];",
    "resRU = NMaximize[{Veff[r, Kv], rPlus*1.0001 <= r <= rPP*0.9999}, r];",
    "rUest = r /. Last[resRU];",
    "resRUf = FindMaximum[{Veff[r, Kv], rPlus*1.0001 <= r <= rPP*0.9999}, {r, rUest}];",
    "rU = r /. Last[resRUf]; EU = First[resRUf];",
    "Print[\"Barrera del potencial efectivo: r_U(K=\", Kv, \") = \", rU,",
    "    \"   E_U(K=\", Kv, \") = \", EU];",
    "",
    "(* Cono de Poincare: theta(lambda) (ec. 5.16) cerrada, sin problema de *)",
    "(* rama; phi(lambda) por cuadratura acumulada de dphi/dlambda (mas    *)",
    "(* robusta que la forma cerrada ec. 6.14 para lambda-rangos largos). *)",
    "Jcal = Sqrt[Kv^2 + qv^2 Qmv^2];",
    "xi0m = -qv Qmv Jv/Jcal^2;",
    "Acalm = Kv Sqrt[Jcal^2 - Jv^2]/Jcal^2;",
    "thetaOfLam[lam_] := ArcCos[Clip[xi0m + Acalm Cos[Jcal lam], {-1, 1}]];",
    "phiOfLamQuad[lamGrid_] := Module[{thG, xiG, uG, dphidlamG, trapzInc},",
    "   thG = thetaOfLam /@ lamGrid;",
    "   xiG = Cos /@ thG;",
    "   uG = Jv + qv Qmv xiG;",
    "   dphidlamG = uG/(1 - xiG^2);",
    "   trapzInc = Differences[lamGrid] (Most[dphidlamG] + Rest[dphidlamG])/2;",
    "   Prepend[Accumulate[trapzInc], 0.]];",
    "",
    "(* Nota: lamGrid usa el DOMINIO REAL de la solucion (ifun[\"Domain\"]), *)",
    "(* no el lamMax pedido -- si un evento (opts) corta la integracion    *)",
    "(* antes, evaluar mas alla del dominio real daria 'InterpolatingFunc- *)",
    "(* tion::dmval' (extrapolacion) en vez de un corte limpio. *)",
    "trajectoryXY[Ep_, r0_, rdot0_, lamMax_, opts___] := Module[",
    "   {sol, ifun, lamEnd, lamGrid, rLam, phiLam},",
    "   sol = NDSolve[{rr''[lam] == 0.5 P5pfun[rr[lam], Ep], rr[0] == r0, rr'[0] == rdot0},",
    "     rr, {lam, 0, lamMax}, MaxStepSize -> 0.01, MaxSteps -> 100000, opts];",
    "   ifun = rr /. sol[[1]];",
    "   lamEnd = ifun[\"Domain\"][[1, 2]];",
    "   lamGrid = Subdivide[0., lamEnd, 4000];",
    "   rLam = ifun[lamGrid];",
    "   phiLam = phiOfLamQuad[lamGrid];",
    "   {lamGrid, rLam, phiLam}];",
]
parts.append(input_cell(sec1))

# ------------------------------------------------------------------
parts.append(section_cell(
    "2. Horizontes: helpers de dibujo (c\\[IAcute]rculos 2D y esferas 3D)"
))
parts.append(text_cell(
    "horizonEpilog2D[rLim] dibuja, como minimo, r_- y r_+ (siempre); "
    "r_++ se agrega solo si entra en el rango visible (o si se fuerza "
    "con showCosmo->True/False). Los mismos estilos de linea se usan en "
    "las 3 figuras para que se lean igual en todo el documento."
))
sec2 = [
    "horizonStyle = <|\"rMinus\" -> {GrayLevel[0.45], Dotted}, ",
    "   \"rPlus\" -> {GrayLevel[0.45], Dashed}, \"rPP\" -> {GrayLevel[0.45], DotDashed}|>;",
    "",
    "horizonEpilog2D[rLim_, showCosmo_: Automatic] := Module[{sc},",
    "   sc = If[showCosmo === Automatic, rPP <= 1.05 rLim, showCosmo];",
    "   Join[",
    "    {Sequence @@ horizonStyle[\"rMinus\"], Circle[{0, 0}, rMinus]},",
    "    {Sequence @@ horizonStyle[\"rPlus\"], Circle[{0, 0}, rPlus]},",
    "    If[sc, {Sequence @@ horizonStyle[\"rPP\"], Circle[{0, 0}, rPP]}, {}]]];",
    "",
    "(* esferas translucidas para la figura 3D (un circulo no comunica    *)",
    "(* bien, en 3D, que es una superficie esferica completa) *)",
    "horizonSpheres3D[showCosmo_: False] := Join[",
    "   {Opacity[0.16], RGBColor[0.55, 0.34, 0.29], Sphere[{0, 0, 0}, rMinus]},",
    "   {Opacity[0.10], GrayLevel[0.5], Sphere[{0, 0, 0}, rPlus]},",
    "   If[showCosmo, {Opacity[0.04], RGBColor[0.74, 0.74, 0.13], Sphere[{0, 0, 0}, rPP]}, {}]];",
]
parts.append(input_cell(sec2))

# ------------------------------------------------------------------
parts.append(section_cell(
    "3. Figura 3: trayectorias proyectadas (x,y), 4 reg\\[IAcute]menes"
))
sec3 = [
    "(* (a) rebote/ligada: rama interior de P5 (dos raices menores) *)",
    "rootsA = realRootsPhysical[EaRebote];",
    "{lamA, rA, phiA} = trajectoryXY[EaRebote, rootsA[[1]], 0, 60];",
    "xyA = Transpose[{rA Cos[phiA], rA Sin[phiA]}];",
    "figA = ListLinePlot[xyA, PlotStyle -> {RGBColor[0.12, 0.47, 0.71], Thickness[0.0012]},",
    "   AspectRatio -> 1, PlotRange -> 1.15 rootsA[[2]] {{-1, 1}, {-1, 1}},",
    "   Epilog -> horizonEpilog2D[1.15 rootsA[[2]]],",
    "   PlotLabel -> \"(a) Rebote/ligada, E=\" <> ToString[EaRebote], ImageSize -> 380];",
    "",
    "(* (b) dispersion/flyby: rama exterior, llega cerca de r_++ y vuelve *)",
    "rFar = 0.97 rPP;",
    "{lamHalf, rHalf, phiHalfDummy} = trajectoryXY[EaRebote, rootsA[[3]], 0, 40,",
    "    Method -> {\"EventLocator\", \"Event\" -> rr[lam] - rFar, \"EventAction\" -> \"StopIntegration\"}];",
    "lamB = Join[-Reverse[lamHalf], Rest[lamHalf]];",
    "rB = Join[Reverse[rHalf], Rest[rHalf]];",
    "phiB = phiOfLamQuad[lamB];",
    "xyB = Transpose[{rB Cos[phiB], rB Sin[phiB]}];",
    "figB = ListLinePlot[xyB, PlotStyle -> {RGBColor[0.58, 0.40, 0.74], Thickness[0.0015]},",
    "   AspectRatio -> 1, PlotRange -> 1.05 rPP {{-1, 1}, {-1, 1}},",
    "   Epilog -> horizonEpilog2D[1.05 rPP],",
    "   PlotLabel -> \"(b) Dispersion/flyby, E=\" <> ToString[EaRebote], ImageSize -> 380];",
    "",
    "(* (c) marginal/critica: E=E_U EXACTO (no E_U(1-eps): arrancar en el   *)",
    "(* punto de retorno con E<E_U abre un pozo prohibido angosto cerca de *)",
    "(* r_U y produce un rebote casi instantaneo -- problema ya reportado  *)",
    "(* y diagnosticado en este proyecto). En cambio, con E=E_U exacto     *)",
    "(* r_U es un punto fijo genuino de la EDO: se arranca a una distancia*)",
    "(* moderada 'offsetMarginal' y se corta con WhenEvent ANTES de que el*)",
    "(* paso colapse, sin pedir WorkingPrecision fuera de lo que sostienen*)",
    "(* los datos de entrada (que es lo que fallaba antes). *)",
    "marginalTrajectory[sign_, offset_, epsStop_, lamMax_] := Module[",
    "   {r0, rdot0, sol, ifun, lamEnd, lamGrid, rLam, phiLam},",
    "   r0 = rU + sign offset;",
    "   rdot0 = -sign Sqrt[Max[P5fun[r0, EU], 0]];",
    "   sol = NDSolve[{rr''[lam] == 0.5 P5pfun[rr[lam], EU], rr[0] == r0, rr'[0] == rdot0,",
    "       WhenEvent[Abs[rr[lam] - rU] < epsStop, \"StopIntegration\"]},",
    "     rr, {lam, 0, lamMax}, MaxStepSize -> 0.02, MaxSteps -> 100000];",
    "   ifun = rr /. sol[[1]];",
    "   lamEnd = ifun[\"Domain\"][[1, 2]];",
    "   lamGrid = Subdivide[0., lamEnd, 3000];",
    "   rLam = ifun[lamGrid];",
    "   phiLam = phiOfLamQuad[lamGrid];",
    "   {lamGrid, rLam, phiLam}];",
    "",
    "{lamC, rC, phiC} = marginalTrajectory[1, offsetMarginal, epsMarginal, 20];",
    "xyC = Transpose[{rC Cos[phiC], rC Sin[phiC]}];",
    "circRU = Table[{rU Cos[t], rU Sin[t]}, {t, 0., 2 Pi, 2 Pi/200}];",
    "figC = ListLinePlot[xyC, PlotStyle -> {RGBColor[0.84, 0.15, 0.16], Thickness[0.0008]},",
    "   AspectRatio -> 1, PlotRange -> 3.6 {{-1, 1}, {-1, 1}},",
    "   Epilog -> Join[horizonEpilog2D[3.6, False], {GrayLevel[0.55], Dotted, Line[circRU]}],",
    "   PlotLabel -> \"(c) Marginal/critica, E~E_U=\" <> ToString[EU], ImageSize -> 380];",
    "",
    "(* (d) captura: arranca justo fuera de r_+ y cruza hasta r_++ *)",
    "r0D = rPlus*1.0005;",
    "rdot0D = Sqrt[P5fun[r0D, EdCaptura]];",
    "{lamD, rD, phiD} = trajectoryXY[EdCaptura, r0D, rdot0D, 200,",
    "    Method -> {\"EventLocator\", \"Event\" -> rr[lam] - rPP*0.999, \"EventAction\" -> \"StopIntegration\"}];",
    "xyD = Transpose[{rD Cos[phiD], rD Sin[phiD]}];",
    "figD = ListLinePlot[xyD, PlotStyle -> {RGBColor[0.17, 0.63, 0.17], Thickness[0.0012]},",
    "   AspectRatio -> 1, PlotRange -> 1.05 rPP {{-1, 1}, {-1, 1}},",
    "   Epilog -> horizonEpilog2D[1.05 rPP],",
    "   PlotLabel -> \"(d) Captura, E=\" <> ToString[EdCaptura], ImageSize -> 380];",
    "",
    "figura3 = GraphicsGrid[{{figA, figB}, {figC, figD}}, Spacings -> {30, 30},",
    "   PlotLabel -> Style[\"Figura 3: trayectorias proyectadas (x,y), horizontes r_- (punteado), \" <>",
    "     \"r_+ (discontinuo), r_++ (donde corresponde, trazo-punto)\", 12]]",
]
parts.append(input_cell(sec3))

# ------------------------------------------------------------------
parts.append(section_cell(
    "4. Figura 4: trayectoria 3D completa (r\\[EAcute]gimen marginal)"
))
sec4 = [
    "{lam4, r4, phi4} = marginalTrajectory[1, offsetMarginal, epsMarginal, 20];",
    "th4 = thetaOfLam /@ lam4;",
    "Print[\"[Figura 4] theta oscila entre \", Min[th4] 180/Pi, \" y \", Max[th4] 180/Pi, \" grados\"];",
    "",
    "x4 = r4 Sin[th4] Cos[phi4]; y4 = r4 Sin[th4] Sin[phi4]; z4 = r4 Cos[th4];",
    "hcone = 1.05 Max[r4];",
    "conoRim[thLim_] := Table[{hcone Sin[thLim] Cos[u], hcone Sin[thLim] Sin[u], hcone Cos[thLim]},",
    "    {u, 0., 2 Pi, 2 Pi/220}];",
    "",
    "(* horizontes como esferas SIEMPRE r_- y r_+; r_++ (~rPP) queda muy   *)",
    "(* por fuera de esta escala (que merodea cerca de r_U~3), asi que se *)",
    "(* omite -- cambia showCosmoFig4 a True si tu propio K/J/E explora   *)",
    "(* radios mayores. *)",
    "showCosmoFig4 = False;",
    "",
    "figura4 = Graphics3D[Join[",
    "   {RGBColor[0.62, 0.79, 0.88], Thickness[0.0015], Line[conoRim[Min[th4]]]},",
    "   {RGBColor[0.99, 0.68, 0.38], Dashed, Thickness[0.0015], Line[conoRim[Max[th4]]]},",
    "   horizonSpheres3D[showCosmoFig4],",
    "   {RGBColor[0.84, 0.15, 0.16], Thickness[0.0012], Line[Transpose[{x4, y4, z4}]]},",
    "   {Black, PointSize[0.015], Point[{x4[[1]], y4[[1]], z4[[1]]}]},",
    "   {GrayLevel[0.4], Dotted, Line[{{0, 0, 0}, {0, 0, 1.1 hcone}}]}],",
    "  Boxed -> False, Axes -> False, ImageSize -> 520, ViewPoint -> {1.3, -2.4, 1.1},",
    "  PlotLabel -> Style[\"Figura 4: trayectoria 3D sobre el cono de Poincare (regimen marginal); \" <>",
    "    \"horizontes r_-, r_+ (esferas translucidas)\", 12]]",
]
parts.append(input_cell(sec4))

# ------------------------------------------------------------------
parts.append(section_cell(
    "5. Figura 5: an\\[AAcute]logos OFK/OSK/COFK/COSK"
))
parts.append(text_cell(
    "OFK<->dispersion (unico punto de retorno e1>r_U, vuelve casi hasta "
    "r_++); OSK<->mitad infalling de la rama rebote (desde el punto de "
    "retorno mayor hacia r_+); COFK/COSK<->las dos mitades de la rama "
    "marginal, acercandose a r_U desde afuera y desde adentro."
))
sec5 = [
    "ofkColors = ColorData[\"Rainbow\"] /@ Subdivide[0.05, 0.85, Length[EListDispersion] - 1];",
    "",
    "(* OFK: dispersion, varias energias *)",
    "ofkCurve[Ep_] := Module[{rts, e1, lamH, rH, phiH, lamFull, rFull, phiFull},",
    "   rts = realRootsPhysical[Ep]; e1 = Last[rts];",
    "   {lamH, rH, phiH} = trajectoryXY[Ep, e1, 0, 40,",
    "      Method -> {\"EventLocator\", \"Event\" -> rr[lam] - rFar, \"EventAction\" -> \"StopIntegration\"}];",
    "   lamFull = Join[-Reverse[lamH], Rest[lamH]];",
    "   rFull = Join[Reverse[rH], Rest[rH]];",
    "   phiFull = phiOfLamQuad[lamFull];",
    "   Transpose[{rFull Cos[phiFull], rFull Sin[phiFull]}]];",
    "figOFK = ListLinePlot[ofkCurve /@ EListDispersion, PlotStyle -> ofkColors,",
    "   PlotLegends -> EListDispersion, AspectRatio -> 1,",
    "   PlotRange -> 1.05 rPP {{-1, 1}, {-1, 1}}, Epilog -> horizonEpilog2D[1.05 rPP],",
    "   PlotLabel -> \"OFK-analogo: dispersion\", ImageSize -> 380];",
    "",
    "(* OSK: primer tramo infalling de la rama rebote *)",
    "oskCurve[Ep_] := Module[{rts, rLo, rHi, lamH, rH, phiFull},",
    "   rts = realRootsPhysical[Ep]; {rLo, rHi} = rts[[1 ;; 2]];",
    "   {lamH, rH, phiFull} = trajectoryXY[Ep, rHi, 0, 40,",
    "      Method -> {\"EventLocator\", \"Event\" -> rr[lam] - (rLo + 10^-4), \"EventAction\" -> \"StopIntegration\"}];",
    "   phiFull = phiOfLamQuad[-lamH];",
    "   Transpose[{rH Cos[Reverse[phiFull]], rH Sin[Reverse[phiFull]]}]];",
    "rOskLim = 1.15 realRootsPhysical[Last[EListDispersion]][[2]];",
    "figOSK = ListLinePlot[oskCurve /@ EListDispersion, PlotStyle -> ofkColors,",
    "   PlotLegends -> EListDispersion, AspectRatio -> 1,",
    "   PlotRange -> rOskLim {{-1, 1}, {-1, 1}}, Epilog -> horizonEpilog2D[rOskLim],",
    "   PlotLabel -> \"OSK-analogo: primer tramo infalling\", ImageSize -> 380];",
    "",
    "(* COFK/COSK: aproximacion a r_U desde afuera/adentro, reusando       *)",
    "(* marginalTrajectory (Seccion 3) con el mismo offsetMarginal y      *)",
    "(* variando solo epsStop. *)",
    "cofkCurve[epsStopv_] := Module[{lamH, rH, phiH},",
    "   {lamH, rH, phiH} = marginalTrajectory[1, offsetMarginal, epsStopv, 20];",
    "   Transpose[{rH Cos[phiH], rH Sin[phiH]}]];",
    "limCOFK = 1.15 Max[4.0, rU*1.3];",
    "figCOFK = ListLinePlot[cofkCurve /@ epsStopListMarginal, AspectRatio -> 1,",
    "   PlotLegends -> epsStopListMarginal, PlotRange -> limCOFK {{-1, 1}, {-1, 1}},",
    "   Epilog -> Join[horizonEpilog2D[limCOFK, False], {GrayLevel[0.55], Dotted, Line[circRU]}],",
    "   PlotLabel -> \"COFK-analogo: aproximacion a r_U desde AFUERA\", ImageSize -> 380];",
    "",
    "coskCurve[epsStopv_] := Module[{lamH, rH, phiH},",
    "   {lamH, rH, phiH} = marginalTrajectory[-1, offsetMarginal, epsStopv, 20];",
    "   Transpose[{rH Cos[phiH], rH Sin[phiH]}]];",
    "limCOSK = 1.1 rU;",
    "figCOSK = ListLinePlot[coskCurve /@ epsStopListMarginal, AspectRatio -> 1,",
    "   PlotLegends -> epsStopListMarginal, PlotRange -> limCOSK {{-1, 1}, {-1, 1}},",
    "   Epilog -> Join[horizonEpilog2D[limCOSK, False], {GrayLevel[0.55], Dotted, Line[circRU]}],",
    "   PlotLabel -> \"COSK-analogo: aproximacion a r_U desde ADENTRO\", ImageSize -> 380];",
    "",
    "figura5 = GraphicsGrid[{{figOFK, figOSK}, {figCOFK, figCOSK}}, Spacings -> {30, 30},",
    "   PlotLabel -> Style[\"Figura 5: analogos OFK/OSK/COFK/COSK, con horizontes\", 12]]",
]
parts.append(input_cell(sec5))

# ------------------------------------------------------------------
parts.append(section_cell("6. Exportar las 3 figuras a PDF"))
sec6 = [
    "outDir = DirectoryName[NotebookFileName[]];",
    "Export[FileNameJoin[{outDir, \"orbitas_generales_trayectorias_xy.pdf\"}], figura3];",
    "Export[FileNameJoin[{outDir, \"orbitas_generales_cono_3d.pdf\"}], figura4];",
    "Export[FileNameJoin[{outDir, \"orbitas_generales_ofk_osk_cofk_cosk.pdf\"}], figura5];",
    "Print[\"Figuras exportadas en: \", outDir];",
]
parts.append(input_cell(sec6))

parts.append(text_cell(
    "FIN. Resumen: este notebook reconstruye las Figuras 3, 4 y 5 con "
    "horizontes agregados (r_- y r_+ siempre; r_++ donde corresponde), a "
    "partir de los mismos parametros y formulas ya verificados del "
    "proyecto, sin depender de ningun otro notebook. Verificado por "
    "consistencia cruzada con plot_figuras_345_horizontes.py (mismas "
    "formulas, mismo patron numerico r''=P5'(r)/2, mismo criterio de "
    "horizontes). No fue ejecutado (no hay wolframscript disponible en "
    "ningun entorno de este proyecto)."
))

nb_content = "Notebook[{\n\n" + ",\n\n".join(parts) + "\n\n}]\n"

for op, cl, name in [("(", ")", "parentesis"), ("[", "]", "corchetes"), ("{", "}", "llaves")]:
    print(f"balance {name}: {op}={nb_content.count(op)}  {cl}={nb_content.count(cl)}  "
          f"{'OK' if nb_content.count(op)==nb_content.count(cl) else 'DESBALANCEADO'}")

import os
out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "Figuras345_Horizontes.nb")
with open(out_path, "w", encoding="utf-8") as f:
    f.write(nb_content)
print("Escrito:", out_path, len(nb_content), "bytes")
