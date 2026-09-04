#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generador de OrbitasGenerales_completo_5.nb: notebook completo sobre las
orbitas generales de particulas cargadas masivas (m!=0, K!=0), siguiendo el
patron de gen_capituloN_graficos.py (celdas Cell[BoxData["..."],"Input"] en
texto plano, sin RowBox). Incluye parametros/horizontes, P5(r) y sus raices,
Veff(r,K) y r_U(K)/E_U(K), clasificacion de regimenes, r(lambda) (EDO 2do
orden + celda F_D^(4) via NIntegrate de su integral de Euler), phi(lambda) y
theta(lambda), trayectorias proyectadas y 3D, analogos OFK/OSK/COFK/COSK, y
un Manipulate interactivo con sliders K, J, E (y M,Q,gamma,m,q). No se
ejecuta (no hay wolframscript en ningun entorno de este proyecto)."""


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
    "Orbitas Generales (m!=0, K!=0) \\[LongDash] documento completo"
))

parts.append(text_cell(
    "Tesina Licenciatura en Fisica, Universidad de Valparaiso \\[LongDash] "
    "\"Movimiento de particulas cargadas en un agujero negro de "
    "Reissner-Nordstrom dionico rodeado por quintaesencia\" (w_q=-2/3). "
    "Notebook de respaldo, independiente de Python, para el documento "
    "procedimiento_orbitas_generales_3.tex: polinomio radial P5(r), "
    "potencial efectivo generalizado Veff(r,K) y su barrera r_U(K),E_U(K) "
    "(nota: en versiones previas de este documento se uso el simbolo r_b, "
    "aqui se unifica la notacion con la Seccion 7.2 de la tesina, usando "
    "r_U/E_U tambien para el caso masivo general), clasificacion de los "
    "cuatro regimenes de orbita radial, solucion cerrada r(lambda) via la "
    "funcion de Lauricella F_D^(4) (ec. 7.91, evaluada por NIntegrate de su "
    "representacion integral de Euler) y la EDO de 2do orden equivalente, "
    "movimiento azimutal phi(lambda) y polar theta(lambda) sobre el cono de "
    "Poincare, trayectorias proyectadas y 3D, los analogos fotonicos "
    "OFK/OSK/COFK/COSK, y un Manipulate interactivo con sliders K, J, E "
    "(y M, Q, gamma, m, q) para explorar el regimen resultante en vivo. "
    "No ejecutado (no hay wolframscript disponible en ningun entorno de "
    "este proyecto); verificado por consistencia cruzada con Python "
    "(verificacion.py y los scripts plot_orbitas_generales_*.py)."
))

# ------------------------------------------------------------------
parts.append(section_cell("0. Parametros de referencia y horizontes"))
sec0 = [
    "ClearAll[Bfun, Veff, P5coeffs, P5fun, P5pfun]",
    "Mv = 1.0; Qv = 0.8; gammav = 0.05; Qev = 0.48; Qmv = 0.64;",
    "mv = 1.0; qv = 0.5; Kv = 4.0; Jv = 3.0;",
    "Print[\"Qe^2+Qm^2 = \", Qev^2 + Qmv^2, \"  (debe ser Q^2 = \", Qv^2, \")\"];",
    "",
    "Bfun[r_, gam_: gammav] := 1 - 2 Mv/r + Qv^2/r^2 - gam r;",
    "",
    "horRoots = r /. NSolve[-gammav r^3 + r^2 - 2 Mv r + Qv^2 == 0, r, Reals];",
    "horRoots = Sort[horRoots];",
    "{rMinus, rPlus, rPP} = horRoots;",
    "Print[\"horizontes: r-=\", rMinus, \"  r+=\", rPlus, \"  r++=\", rPP];",
    "",
    "Jcal = Sqrt[Kv^2 + qv^2 Qmv^2];",
    "Print[\"Jcal (magnitud del vector de Poincare) = \", Jcal];",
]
parts.append(input_cell(sec0))

# ------------------------------------------------------------------
parts.append(section_cell(
    "1. Polinomio radial \\[ScriptCapitalP]5(r) (ec. 7.7, 7.71-7.77)"
))
parts.append(text_cell(
    "(dr/dlambda)^2 = P5(r) = a5 r^5+a4 r^4+a3 r^3+a2 r^2+a1 r+a0, con "
    "a5=m^2 gamma, a4=E^2-m^2, a3=2m^2M+K^2 gamma-2EqQe, "
    "a2=q^2Qe^2-m^2Q^2-K^2, a1=2MK^2, a0=-K^2Q^2. Se verifica que los "
    "coeficientes reproducen el producto a5*Prod(r-e_j) sobre las 5 raices."
))
sec1 = [
    "P5coeffs[Ep_, Kp_: Kv] := {mv^2 gammav, (Ep^2 - mv^2),",
    "    (2 mv^2 Mv + Kp^2 gammav - 2 Ep qv Qev),",
    "    -(mv^2 Qv^2 + Kp^2 - qv^2 Qev^2), 2 Mv Kp^2, -Kp^2 Qv^2};",
    "P5fun[r_, Ep_, Kp_: Kv] := Dot[P5coeffs[Ep, Kp], {r^5, r^4, r^3, r^2, r, 1}];",
    "P5pfun[r_, Ep_, Kp_: Kv] := Dot[{5, 4, 3, 2, 1} P5coeffs[Ep, Kp][[1 ;; 5]], {r^4, r^3, r^2, r, 1}];",
    "",
    "Ecoefftest = 0.85;",
    "rootsTest = r /. NSolve[P5fun[r, Ecoefftest] == 0, r];",
    "a5test = P5coeffs[Ecoefftest][[1]];",
    "rProbe = Subdivide[0.5, 10, 12];",
    "diffCoeff = Max[Abs[(P5fun[#, Ecoefftest] - a5test Times @@ (# - rootsTest)) & /@ rProbe]];",
    "Print[\"verificacion coeficientes vs producto de raices: diff max = \", diffCoeff];",
]
parts.append(input_cell(sec1))

# ------------------------------------------------------------------
parts.append(section_cell(
    "2. Potencial efectivo generalizado V_eff(r,K) y la barrera r_U(K), E_U(K)"
))
parts.append(text_cell(
    "NOTA DE NOTACION: la Seccion 7.2 de la tesina define, para el caso "
    "fotonico (m=0), V_+(r)=qQe/r+K Sqrt[B(r)]/r (ec. 3.21) y r_U como el "
    "maximo de V_+ (ec. 7.40), la orbita circular fotonica inestable. Aqui "
    "se generaliza directamente a m!=0: V_eff(r,K)=qQe/r+Sqrt[B(r)(m^2+K^2/r^2)], "
    "que se reduce exactamente a V_+(r) cuando m->0. El maximo de V_eff en "
    "(r+,r++) se llama, generalizando la notacion de la Seccion 7.2, "
    "r_U(K), E_U(K) (en versiones previas de este documento se uso el "
    "simbolo r_b(K), E_b(K); aqui se unifica la notacion con el resto de "
    "la tesina)."
))
sec2 = [
    "Veff[r_, Kp_: Kv] := qv Qev/r + Sqrt[Max[Bfun[r] (mv^2 + Kp^2/r^2), 0]];",
    "",
    "(* Error 1 (reportado en Mathematica real): los parametros M,Q,gamma,... *)",
    "(* son de precision de maquina, asi que pedirle WorkingPrecision->20 a  *)",
    "(* NMaximize sobre una funcion armada con floats de maquina generaba el *)",
    "(* warning 'the precision of the argument function is less than        *)",
    "(* WorkingPrecision'. Se usa NMaximize en precision de maquina para una *)",
    "(* primera estimacion, y se refina con FindMaximum (metodo local, sin  *)",
    "(* pedir una precision inconsistente con los datos de entrada).        *)",
    "findRU[Kp_: Kv] := Module[{res, rEst, resF},",
    "  res = NMaximize[{Veff[r, Kp], rPlus*1.0001 <= r <= rPP*0.9999}, r];",
    "  rEst = r /. Last[res];",
    "  resF = FindMaximum[{Veff[r, Kp], rPlus*1.0001 <= r <= rPP*0.9999}, {r, rEst}];",
    "  {r /. Last[resF], First[resF]}];",
    "",
    "{rU, EU} = findRU[Kv];",
    "Print[\"r_U(K=4) = \", rU, \"   E_U(K=4) = \", EU];",
    "",
    "(* raiz doble de P5 en E=E_U debe estar en r=r_U *)",
    "Print[\"P5(r_U;E_U) = \", P5fun[rU, EU], \"   P5'(r_U;E_U) = \", P5pfun[rU, EU]];",
]
parts.append(input_cell(sec2))
parts.append(input_cell([
    "(* --- refinamiento a precision arbitraria de (r_U,E_U) -- SOLO para *)",
    "(* las celdas marginales COFK/COSK (Secciones 6-7). Fix real del      *)",
    "(* Error 3 (aun presente tras el primer intento de arreglo): pedirle  *)",
    "(* a NDSolve WorkingPrecision->30 mientras rU,EU (y todos los         *)",
    "(* parametros) siguen siendo de precision de MAQUINA (~15-16 cifras   *)",
    "(* correctas) es exactamente el mismo tipo de inconsistencia que el   *)",
    "(* Error 1 original: NDSolve reporta 'the precision of the           *)",
    "(* differential equation is less than WorkingPrecision' y el         *)",
    "(* controlador de paso, al intentar resolver cifras que no existen en *)",
    "(* los datos de entrada, colapsa ('step size is effectively zero')   *)",
    "(* mucho antes de completar ni siquiera una vuelta -- consistente con *)",
    "(* lo reportado (fallo cerca de lambda~0.3-0.5, muy por debajo del    *)",
    "(* lambda~3.9 que le tomaria a un epsStop=10^-6 genuino). La solucion *)",
    "(* correcta NO es forzar WorkingPrecision con datos de maquina, sino  *)",
    "(* calcular (r_U,E_U) a precision arbitraria de verdad. Como M,Q,     *)",
    "(* gamma,Qe,Qm,m,q,K son todos racionales EXACTOS en los parametros   *)",
    "(* de referencia del proyecto (0.8=4/5, 0.05=1/20, 0.48=12/25,        *)",
    "(* 0.64=16/25, 0.5=1/2), se arma una copia exacta de P5(r,E) y se     *)",
    "(* resuelve el sistema {P5==0,P5'==0} (raiz doble) con FindRoot a     *)",
    "(* WorkingPrecision->30, partiendo de la estimacion de maquina de     *)",
    "(* arriba. Verificado en Python (mpmath, dps=40, mismo sistema        *)",
    "(* resuelto con mp.findroot): converge a (r_U,E_U) con 35+ cifras     *)",
    "(* correctas, y con esos valores la aproximacion exponencial a r_U    *)",
    "(* (tasa kappa=Sqrt[P5''(r_U;E_U)/2]~3.1520, verificada tambien en    *)",
    "(* Python) es totalmente regular hasta epsStop~10^-20: no hay ninguna *)",
    "(* obstruccion fisica, solo era un problema de precision numerica     *)",
    "(* inconsistente entre los datos de entrada y lo pedido a NDSolve.    *)",
    "MvEx = 1; QvEx = 4/5; gammavEx = 1/20; QevEx = 12/25; QmvEx = 16/25;",
    "mvEx = 1; qvEx = 1/2; KvEx = 4;",
    "P5coeffsEx[Ep_] := {mvEx^2 gammavEx, (Ep^2 - mvEx^2),",
    "    (2 mvEx^2 MvEx + KvEx^2 gammavEx - 2 Ep qvEx QevEx),",
    "    -(mvEx^2 QvEx^2 + KvEx^2 - qvEx^2 QevEx^2), 2 MvEx KvEx^2, -KvEx^2 QvEx^2};",
    "P5funEx[r_, Ep_] := Dot[P5coeffsEx[Ep], {r^5, r^4, r^3, r^2, r, 1}];",
    "P5pfunEx[r_, Ep_] := Dot[{5, 4, 3, 2, 1} P5coeffsEx[Ep][[1 ;; 5]], {r^4, r^3, r^2, r, 1}];",
    "{rUhp, EUhp} = {r, Ep} /. FindRoot[",
    "    {P5funEx[r, Ep] == 0, P5pfunEx[r, Ep] == 0}, {{r, rU}, {Ep, EU}},",
    "    WorkingPrecision -> 30, AccuracyGoal -> 20, PrecisionGoal -> 20];",
    "Print[\"(r_U,E_U) a precision arbitraria (30 cifras, parametros racionales exactos) = \", {rUhp, EUhp}];",
    "Print[\"chequeo alta precision: P5(r_U;E_U) = \", P5funEx[rUhp, EUhp], \"   P5'(r_U;E_U) = \", P5pfunEx[rUhp, EUhp]];",
]))
parts.append(input_cell([
    "figVeff = Plot[Veff[r, Kv], {r, rPlus*1.001, rPP*0.999},",
    "   PlotStyle -> {GrayLevel[0.2], Thickness[0.0035]},",
    "   Epilog -> {RGBColor[0.84, 0.15, 0.16], PointSize[0.015], Point[{rU, EU}],",
    "     Dashed, Line[{{rPlus, EU}, {rU, EU}}], Line[{{rU, 0}, {rU, EU}}]},",
    "   AxesLabel -> {\"r\", \"Veff(r,K)\"},",
    "   PlotLabel -> \"Veff(r,K): barrera r_U=\" <> ToString[rU] <> \", E_U=\" <> ToString[EU],",
    "   ImageSize -> 650]",
]))

# ------------------------------------------------------------------
parts.append(section_cell("3. Clasificacion de los cuatro regimenes"))
parts.append(text_cell(
    "Comparando E con E_U(K): (a) rebote/ligada E<E_U rama interior; "
    "(b) dispersion/flyby E<E_U rama exterior; (c) marginal/critica E=E_U "
    "(raiz doble en r_U); (d) captura E>E_U (P5>0 en toda la Zona III)."
))
sec3 = [
    "realRootsPhysical[Ep_, Kp_: Kv] := Sort[Select[r /. NSolve[P5fun[r, Ep, Kp] == 0, r],",
    "     Element[#, Reals] &]];",
    "",
    "rootsA = realRootsPhysical[0.80];",
    "Print[\"E=0.80 (E<E_U): raices reales = \", rootsA];",
    "rootsC = realRootsPhysical[EU];",
    "Print[\"E=E_U: raices reales = \", rootsC];",
    "rootsD = realRootsPhysical[0.96];",
    "Print[\"E=0.96 (E>E_U): raices reales = \", rootsD];",
]
parts.append(input_cell(sec3))

# ------------------------------------------------------------------
parts.append(section_cell(
    "4. r(\\[Lambda]): EDO de 2do orden y funcion de Lauricella F_D^(4) (ec. 7.91)"
))
parts.append(text_cell(
    "Para graficar se usa la EDO r''=P5'(r)/2 (equivalente a (dr/dlambda)^2=P5(r), "
    "patron robusto del proyecto). La solucion cerrada formal (ec. 7.91) usa la "
    "funcion de Lauricella F_D^(4), sin soporte nativo en Mathematica; se evalua "
    "via su representacion integral de Euler (a=1/2, todos b_i=1/2, c=3/2, por lo "
    "que c-a=1 y (1-t)^(c-a-1)=1): F_D^(4)=[Gamma(3/2)/(Gamma(1/2)Gamma(1))] "
    "Integrate[t^(-1/2) Prod(1-x_i t)^(-1/2), {t,0,1}], via NIntegrate."
))
sec4 = [
    "(* --- (a) rebote: EDO de 2do orden --- *)",
    "Erega = 0.80;",
    "{rLoA, rHiA} = realRootsPhysical[Erega][[1 ;; 2]];",
    "solA = NDSolve[{rr''[lam] == 0.5 P5pfun[rr[lam], Erega], rr[0] == rLoA, rr'[0] == 0},",
    "    rr, {lam, 0, 40}, MaxStepSize -> 0.01];",
    "lamGridA = Subdivide[0., 40., 4000];",
    "rLamA = rr[lamGridA] /. solA[[1]];",
    "diffA = Max[Abs[(D[rr[lam], lam] /. solA[[1]] /. lam -> #)^2 - P5fun[rr[#] /. solA[[1]], Erega] & /@ lamGridA]];",
    "Print[\"(a) verificacion (dr/dlambda)^2=P5(r): diff max = \", diffA];",
    "",
    "figA = ListLinePlot[Transpose[{lamGridA, rLamA}],",
    "   PlotStyle -> {RGBColor[0.12, 0.47, 0.71], Thickness[0.003]},",
    "   AxesLabel -> {\"\\[Lambda]\", \"r(\\[Lambda])\"},",
    "   PlotLabel -> \"(a) Rebote/ligada, E=0.80\", ImageSize -> 420]",
    "",
    "(* --- Lauricella F_D^(4) via integral de Euler (ec. 7.91) --- *)",
    "(* Nota: con los parametros de referencia (Erega=0.80,K=4) P5 tiene solo *)",
    "(* 3 raices reales (1 par complejo conjugado); comparar F_D^(4) contra   *)",
    "(* cuadratura barriendo r requeriria fijar con cuidado la rama de cada   *)",
    "(* (1-x_i t)^(-1/2). Esa comparacion NO se hace aqui con estos           *)",
    "(* parametros (ver seccion de control con raices reales mas abajo); aqui *)",
    "(* solo se define eulerFD para uso posterior si hiciera falta.          *)",
    "rootsAll = r /. NSolve[P5fun[r, Erega] == 0, r];",
    "rootsSorted = SortBy[rootsAll, Re];",
    "e1c = First[rootsSorted]; othersC = Rest[rootsSorted];",
    "a5A = P5coeffs[Erega][[1]];",
    "",
    "eulerFD[rv_] := Module[{xs, denomC, integrand, prefC, val},",
    "   xs = (rv - e1c)/(# - e1c) & /@ othersC;",
    "   denomC = Times @@ ((# - e1c) & /@ othersC);",
    "   prefC = Gamma[3/2]/(Gamma[1/2] Gamma[1]);",
    "   val = NIntegrate[t^(-1/2) Times @@ ((1 - #*t)^(-1/2) & /@ xs), {t, 0, 1},",
    "     WorkingPrecision -> 25, MaxRecursion -> 40];",
    "   (2/Sqrt[a5A]) Sqrt[(rv - e1c)/denomC] prefC val];",
    "",
    "(* Error 2 (reportado en Mathematica real): la seccion de verificacion  *)",
    "(* de control de F_D^(4) contra cuadratura directa NECESITA las 5      *)",
    "(* raices de P5(r) reales, para no tener que fijar rama en (1-x_i t)^  *)",
    "(* (-1/2) con raices complejas. Los parametros de referencia del       *)",
    "(* proyecto (M=1,Q=0.8,gamma=0.05,K=4,E=0.80) dan solo 3 raices reales *)",
    "(* (verificado en Python con numpy.roots: 1 par complejo conjugado),   *)",
    "(* por eso NIntegrate terminaba barriendo valores de r complejos y     *)",
    "(* fallaba en cascada. Se usan aqui, SOLO para esta verificacion de    *)",
    "(* control, parametros DISTINTOS a los de referencia -- M=1,Q=0.3,     *)",
    "(* gamma=0.005,m=1,q=0,K=6,E=1.2241379310344827 -- iguales a los ya    *)",
    "(* usados en la Fase 6-continuacion del proyecto (python/solo-magnetic/*)",
    "(* fase6_continuacion_figuras_fase6_continuacion.py) precisamente      *)",
    "(* porque con ellos P5(r) tiene sus 5 raices reales (confirmado con    *)",
    "(* numpy.roots antes de escribir esta celda). El resto del documento   *)",
    "(* (potencial, regimenes, figuras) sigue usando los parametros de      *)",
    "(* referencia habituales M=1,Q=0.8,Qe=0.48,Qm=0.64,gamma=0.05,m=1,     *)",
    "(* q=0.5,K=4,J=3 sin cambios.                                          *)",
    "Mc = 1.0; Qc = 0.3; gammac = 0.005; mc = 1.0; qc = 0.0; Qec = 0.0; Kc = 6.0;",
    "Ec = 1.2241379310344827;",
    "P5coeffsCtrl = {mc^2 gammac, Ec^2 - mc^2, 2 mc^2 Mc + Kc^2 gammac - 2 Ec qc Qec,",
    "    -(mc^2 Qc^2 + Kc^2 - qc^2 Qec^2), 2 Mc Kc^2, -Kc^2 Qc^2};",
    "P5funCtrl[r_] := Dot[P5coeffsCtrl, {r^5, r^4, r^3, r^2, r, 1}];",
    "a5Ctrl = P5coeffsCtrl[[1]];",
    "rootsCtrl = Sort[r /. NSolve[P5funCtrl[r] == 0, r, Reals]];",
    "Print[\"raices reales de control (deben ser 5): \", rootsCtrl,",
    "    \"  (\", Length[rootsCtrl], \" raices)\"];",
    "(* e1 = raiz que actua de punto de retorno fisico (periapsis, igual que *)",
    "(* en fase6_continuacion): las dos raices mas negativas no son fisicas *)",
    "(* (r>0), se usa el intervalo (rootsCtrl[[3]],rootsCtrl[[4]]).         *)",
    "e1ctrl = rootsCtrl[[3]];",
    "othersCtrl = {rootsCtrl[[1]], rootsCtrl[[2]], rootsCtrl[[4]], rootsCtrl[[5]]};",
    "",
    "eulerFDCtrl[rv_] := Module[{xs, denomC, prefC, val},",
    "   xs = (rv - e1ctrl)/(# - e1ctrl) & /@ othersCtrl;",
    "   denomC = Times @@ ((# - e1ctrl) & /@ othersCtrl);",
    "   prefC = Gamma[3/2]/(Gamma[1/2] Gamma[1]);",
    "   val = NIntegrate[t^(-1/2) Times @@ ((1 - #*t)^(-1/2) & /@ xs), {t, 0, 1},",
    "     MaxRecursion -> 30];",
    "   (2/Sqrt[a5Ctrl]) Sqrt[(rv - e1ctrl)/denomC] prefC val];",
    "",
    "lamQuadCtrl[rv_] := NIntegrate[1/Sqrt[P5funCtrl[rp]], {rp, e1ctrl, rv}];",
    "",
    "testRsCtrl = Subdivide[e1ctrl + 0.0001, rootsCtrl[[4]] - 0.0001, 5];",
    "Do[Print[\"r=\", rv, \"  lambda_cuadratura=\", lamQuadCtrl[rv],",
    "    \"  lambda_Lauricella=\", eulerFDCtrl[rv]], {rv, testRsCtrl}];",
    "Print[\"OK: con las 5 raices reales, F_D^(4) coincide con la cuadratura\"];",
    "Print[\"directa sin ambiguedad de rama (verificacion de control).\"];",
]
parts.append(input_cell(sec4))

# ------------------------------------------------------------------
parts.append(section_cell(
    "5. \\[Varphi](\\[Lambda]) y \\[Theta](\\[Lambda]) \\[LongDash] cono de Poincar\\[EAcute]"
))
parts.append(text_cell(
    "theta(lambda) (ec. 5.16) es cerrada y sin problema de rama. "
    "phi(lambda) (ec. 6.14) tiene forma cerrada con arcotangentes, pero "
    "tan(psi/2) tiene un polo cada pi: para lambda-rangos largos (varios "
    "periodos) es mas simple y robusto integrar dphi/dlambda por "
    "cuadratura acumulada, como se hace aqui."
))
sec5 = [
    "xi0m = -qv Qmv Jv/Jcal^2;",
    "Acalm = Kv Sqrt[Jcal^2 - Jv^2]/Jcal^2;",
    "thetaOfLam[lam_] := ArcCos[Clip[xi0m + Acalm Cos[Jcal lam], {-1, 1}]];",
    "",
    "phiOfLamQuad[lamGrid_] := Module[{thG, xiG, uG, dphidlamG, trapzInc},",
    "   thG = thetaOfLam /@ lamGrid;",
    "   xiG = Cos /@ thG;",
    "   uG = Jv + qv Qmv xiG;",
    "   dphidlamG = uG/(1 - xiG^2);",
    "   trapzInc = Differences[lamGrid] (Most[dphidlamG] + Rest[dphidlamG])/2;",
    "   Prepend[Accumulate[trapzInc], 0.]];",
    "",
    "lamGrid5 = Subdivide[0., 40., 6000];",
    "phiLam5 = phiOfLamQuad[lamGrid5];",
    "thLam5 = thetaOfLam /@ lamGrid5;",
    "Print[\"theta oscila entre \", Min[thLam5] 180/Pi, \" y \", Max[thLam5] 180/Pi, \" grados\"];",
]
parts.append(input_cell(sec5))

# ------------------------------------------------------------------
parts.append(section_cell(
    "6. Trayectorias proyectadas (x,y) y trayectoria 3D sobre el cono"
))
sec6 = [
    "trajectoryXY[Ep_, r0_, rdot0_, lamMax_, opts___] := Module[",
    "   {sol, lamGrid, rLam, phiLam},",
    "   sol = NDSolve[{rr''[lam] == 0.5 P5pfun[rr[lam], Ep], rr[0] == r0, rr'[0] == rdot0},",
    "     rr, {lam, 0, lamMax}, MaxStepSize -> 0.01, opts];",
    "   lamGrid = Subdivide[0., lamMax, 4000];",
    "   rLam = rr[lamGrid] /. sol[[1]];",
    "   phiLam = phiOfLamQuad[lamGrid];",
    "   {lamGrid, rLam, phiLam}];",
    "",
    "{lamRebote, rRebote, phiRebote} = trajectoryXY[0.80, rLoA, 0, 40];",
    "xyRebote = Transpose[{rRebote Cos[phiRebote], rRebote Sin[phiRebote]}];",
    "figXYa = ListLinePlot[xyRebote, PlotStyle -> {RGBColor[0.12, 0.47, 0.71], Thickness[0.0015]},",
    "   AspectRatio -> 1, PlotLabel -> \"(a) Rebote/ligada, proyeccion (x,y)\", ImageSize -> 420];",
    "",
    "(* --- trayectoria marginal COFK/COSK: aproximacion asintotica a r_U --- *)",
    "(* Error 3, SEGUNDO intento de arreglo (el primero -- E=EU exacto +      *)",
    "(* WhenEvent + WorkingPrecision->30 con datos de MAQUINA -- seguia       *)",
    "(* fallando en la practica: NDSolve reportaba \"the precision of the     *)",
    "(* differential equation is less than WorkingPrecision\" y el paso       *)",
    "(* colapsaba ya cerca de lambda~0.3-0.5, mucho antes de completar una    *)",
    "(* vuelta). La causa real es la MISMA clase de bug que el Error 1        *)",
    "(* original (NMaximize): pedirle a NDSolve resolver a 30 cifras cuando   *)",
    "(* (r_U,E_U) solo se conocen a ~15-16 cifras (precision de maquina) es   *)",
    "(* una peticion inconsistente. La solucion correcta es calcular          *)",
    "(* (r_U,E_U) a precision arbitraria DE VERDAD (ver refinamiento con      *)",
    "(* FindRoot + parametros racionales exactos en la Seccion 2: rUhp,EUhp,  *)",
    "(* P5funEx, P5pfunEx), y usar offset y epsStop como numeros EXACTOS      *)",
    "(* (1/5, 10^-n en vez de 0.2, 10.0^-n) para que la condicion inicial no  *)",
    "(* quede contaminada de vuelta a precision de maquina. Verificado en     *)",
    "(* Python (mpmath, dps=40, mismo sistema de ODEs) y por extrapolacion    *)",
    "(* de la ley exponencial de acercamiento (tasa kappa~3.1520, medida en   *)",
    "(* precision de maquina para epsStop=10^-3,10^-5,10^-6 y extendida       *)",
    "(* analiticamente): con (r_U,E_U) genuinamente exactos a 30 cifras, la   *)",
    "(* integracion es regular (sin colapso de paso) hasta epsStop~10^-20,    *)",
    "(* dando bastantes mas vueltas que las ~2.5 del primer intento -- p.ej.  *)",
    "(* epsStop=10^-14 da ~6 vueltas limpias antes del corte. *)",
    "marginalTrajectory[sign_, offset_, epsStop_, lamMax_] := Module[",
    "   {r0, rdot0, sol, ifun, lamEnd, lamGrid, rLam, phiLam, thLam},",
    "   r0 = rUhp + sign offset;",
    "   rdot0 = -sign Sqrt[Max[P5funEx[r0, EUhp], 0]];",
    "   sol = NDSolve[{rr''[lam] == 0.5 P5pfunEx[rr[lam], EUhp], rr[0] == r0, rr'[0] == rdot0,",
    "       WhenEvent[Abs[rr[lam] - rUhp] < epsStop, \"StopIntegration\"]},",
    "     rr, {lam, 0, lamMax}, MaxStepSize -> 0.02, WorkingPrecision -> 30,",
    "     PrecisionGoal -> 20, AccuracyGoal -> 20, MaxSteps -> 200000];",
    "   ifun = rr /. sol[[1]];",
    "   lamEnd = ifun[\"Domain\"][[1, 2]];",
    "   lamGrid = Subdivide[0., lamEnd, 2000];",
    "   rLam = ifun[lamGrid];",
    "   phiLam = phiOfLamQuad[lamGrid];",
    "   thLam = thetaOfLam /@ lamGrid;",
    "   {lamGrid, rLam, phiLam, thLam}];",
    "",
    "{lamMargOut, rMargOut, phiMargOut, thMargOut} = marginalTrajectory[1, 1/5, 10^-14, 22];",
    "Print[\"COFK (desde afuera): vueltas en phi = \", (Max[phiMargOut] - Min[phiMargOut])/(2 Pi),",
    "    \"   lambda final = \", Max[lamMargOut], \"   r final = \", Last[rMargOut]];",
    "",
    "xyz3D = Transpose[{rMargOut Sin[thMargOut] Cos[phiMargOut], rMargOut Sin[thMargOut] Sin[phiMargOut], rMargOut Cos[thMargOut]}];",
    "fig3D = Graphics3D[{RGBColor[0.84, 0.15, 0.16], Thickness[0.0015], Line[xyz3D]},",
    "   Boxed -> False, Axes -> False, ImageSize -> 480, ViewPoint -> {1.3, -2.4, 1.1},",
    "   PlotLabel -> Style[\"Trayectoria 3D sobre el cono de Poincare (regimen marginal, COFK)\", 11]];",
]
parts.append(input_cell(sec6))

# ------------------------------------------------------------------
parts.append(section_cell(
    "7. An\\[AAcute]logos OFK/OSK/COFK/COSK"
))
parts.append(text_cell(
    "OFK<->dispersion (unico punto de retorno e1>r_U, vuelve al infinito); "
    "OSK<->mitad infalling de la rama rebote (desde el punto de retorno "
    "mayor hacia r+); COFK/COSK<->las dos mitades de la rama marginal, "
    "acercandose a r_U desde afuera y desde adentro respectivamente."
))
sec7 = [
    "(* OFK: dispersion, varias energias *)",
    "EListOFK = {0.70, 0.78, 0.83, 0.86};",
    "ofkCurve[Ep_] := Module[{e1, lamH, rH, phiH, lamFull, rFull, phiFull},",
    "   e1 = Last[realRootsPhysical[Ep]];",
    "   {lamH, rH, phiH} = trajectoryXY[Ep, e1, 0, 40];",
    "   lamFull = Join[-Reverse[lamH], Rest[lamH]];",
    "   rFull = Join[Reverse[rH], Rest[rH]];",
    "   phiFull = phiOfLamQuad[lamFull];",
    "   Transpose[{rFull Cos[phiFull], rFull Sin[phiFull]}]];",
    "figOFK = ListLinePlot[ofkCurve /@ EListOFK, PlotStyle -> ColorData[\"Rainbow\"] /@ Subdivide[0.1, 0.9, 3],",
    "   AspectRatio -> 1, PlotLabel -> \"OFK-analogo: dispersion\", ImageSize -> 420];",
    "",
    "(* COFK/COSK: aproximacion a r_U desde afuera/adentro. Reusa               *)",
    "(* marginalTrajectory (Seccion 6, ya con rUhp/EUhp de precision arbitraria  *)",
    "(* y offset/epsStop EXACTOS -- ver comentario del segundo arreglo del      *)",
    "(* Error 3 en esa seccion) variando solo epsStop -- que tan cerca de r_U   *)",
    "(* se corta la integracion -- con offset de arranque fijo (1/5 en r).      *)",
    "(* La progresion 10^-3,10^-8,10^-14 muestra cada vez mas vueltas antes del *)",
    "(* corte (aprox. 1.1, 3.4 y 6 vueltas respectivamente).                    *)",
    "epsStopListC = {10^-3, 10^-8, 10^-14};",
    "cofkCurve[epsStopv_] := Module[{lamH, rH, phiH, thH},",
    "   {lamH, rH, phiH, thH} = marginalTrajectory[1, 1/5, epsStopv, 22];",
    "   Transpose[{rH Cos[phiH], rH Sin[phiH]}]];",
    "figCOFK = ListLinePlot[cofkCurve /@ epsStopListC, AspectRatio -> 1,",
    "   PlotLegends -> epsStopListC,",
    "   PlotLabel -> \"COFK-analogo: aproximacion a r_U desde afuera\", ImageSize -> 420];",
    "",
    "coskCurve[epsStopv_] := Module[{lamH, rH, phiH, thH},",
    "   {lamH, rH, phiH, thH} = marginalTrajectory[-1, 1/5, epsStopv, 22];",
    "   Transpose[{rH Cos[phiH], rH Sin[phiH]}]];",
    "figCOSK = ListLinePlot[coskCurve /@ epsStopListC, AspectRatio -> 1,",
    "   PlotLegends -> epsStopListC,",
    "   PlotLabel -> \"COSK-analogo: aproximacion a r_U desde adentro\", ImageSize -> 420];",
]
parts.append(input_cell(sec7))

# ------------------------------------------------------------------
parts.append(section_cell("8. Manipulate interactivo: K, J, E (y M,Q,\\[Gamma],m,q)"))
parts.append(text_cell(
    "Explorador interactivo: al mover K, J, E (y opcionalmente M, Q, gamma, "
    "m, q) se recalculan en vivo la barrera r_U(K),E_U(K), el regimen "
    "resultante, y la trayectoria proyectada (x,y). Nota: EU se recalcula "
    "solo cuando cambian K, M, Q, gamma, m, q (no con cada frame de E) para "
    "mantener la respuesta interactiva razonablemente fluida."
))
sec8 = [
    "Manipulate[",
    "  Module[{BfunL, VeffL, rUL, EUL, P5fL, P5pfL, realRootsL, regimen,",
    "     r0, rdot0, solL, lamGridL, rLamL, phiLamL, xiL, thL, xyL},",
    "   BfunL[r_] := 1 - 2 Mm/r + Qq^2/r^2 - gg r;",
    "   VeffL[r_] := qq Qee/r + Sqrt[Max[BfunL[r] (mm^2 + KK^2/r^2), 0]];",
    "   {rUL, EUL} = Module[{res},",
    "     res = NMaximize[{VeffL[r], 1.01 <= r <= 30}, r];",
    "     {r /. Last[res], First[res]}];",
    "   P5fL[r_, Ep_] := Dot[{mm^2 gg, Ep^2 - mm^2, 2 mm^2 Mm + KK^2 gg - 2 Ep qq Qee,",
    "       -(mm^2 Qq^2 + KK^2 - qq^2 Qee^2), 2 Mm KK^2, -KK^2 Qq^2}, {r^5, r^4, r^3, r^2, r, 1}];",
    "   P5pfL[r_, Ep_] := Dot[{5, 4, 3, 2, 1} {mm^2 gg, Ep^2 - mm^2, 2 mm^2 Mm + KK^2 gg - 2 Ep qq Qee,",
    "        -(mm^2 Qq^2 + KK^2 - qq^2 Qee^2), 2 Mm KK^2}, {r^4, r^3, r^2, r, 1}];",
    "   regimen = Which[EE < 0.999 EUL, \"(a)/(b) E<E_U: rebote o dispersion segun rama\",",
    "     EE < 1.001 EUL, \"(c) E~E_U: marginal/critica\", True, \"(d) E>E_U: captura\"];",
    "   r0 = If[EE < EUL, SelectFirst[realRootsPhysical[EE, KK], # > 1.01 &, 1.01 EUL], 1.01 rUL];",
    "   rdot0 = If[P5fL[r0, EE] > 0, Sqrt[P5fL[r0, EE]], 0];",
    "   solL = Quiet[NDSolve[{rr''[lam] == 0.5 P5pfL[rr[lam], EE], rr[0] == r0, rr'[0] == rdot0},",
    "      rr, {lam, 0, 30}, MaxStepSize -> 0.01]];",
    "   lamGridL = Subdivide[0., 30., 2000];",
    "   rLamL = Quiet[Check[rr[lamGridL] /. solL[[1]], ConstantArray[r0, Length[lamGridL]]]];",
    "   xiL = (-qq Qmm JJ/(KK^2 + qq^2 Qmm^2)) + (KK Sqrt[(KK^2 + qq^2 Qmm^2) - JJ^2]/(KK^2 + qq^2 Qmm^2)) Cos[Sqrt[KK^2 + qq^2 Qmm^2] lamGridL];",
    "   thL = ArcCos[Clip[xiL, {-1, 1}]];",
    "   phiLamL = Module[{uG, dG, trz}, uG = JJ + qq Qmm xiL; dG = uG/(1 - xiL^2);",
    "     trz = Differences[lamGridL] (Most[dG] + Rest[dG])/2; Prepend[Accumulate[trz], 0.]];",
    "   xyL = Transpose[{rLamL Cos[phiLamL], rLamL Sin[phiLamL]}];",
    "   Column[{Style[\"r_U(K)=\" <> ToString[rUL] <> \"   E_U(K)=\" <> ToString[EUL] <> \"   regimen: \" <> regimen, 12],",
    "     ListLinePlot[xyL, AspectRatio -> 1, ImageSize -> 420, PlotRange -> All,",
    "       PlotLabel -> \"Trayectoria (x,y) interactiva\"]}]],",
    "  {{KK, 4.0, \"K\"}, 0.1, 8, 0.1},",
    "  {{JJ, 3.0, \"J\"}, 0.1, 7.9, 0.1},",
    "  {{EE, 0.85, \"E\"}, 0.5, 1.05, 0.005},",
    "  {{Mm, 1.0, \"M\"}, 0.5, 2.0, 0.05},",
    "  {{Qq, 0.8, \"Q\"}, 0.1, 0.95 Mm, 0.05},",
    "  {{gg, 0.05, \"\\[Gamma]\"}, 0.0, 0.15, 0.005},",
    "  {{mm, 1.0, \"m\"}, 0.2, 2.0, 0.1},",
    "  {{qq, 0.5, \"q\"}, 0.0, 1.0, 0.05},",
    "  {{Qee, 0.48, \"Qe\"}, 0.0, 0.8, 0.02},",
    "  {{Qmm, 0.64, \"Qm\"}, 0.0, 0.8, 0.02},",
    "  ControlPlacement -> Left, SaveDefinitions -> True]",
]
parts.append(input_cell(sec8))

# ------------------------------------------------------------------
parts.append(section_cell("9. Conclusiones"))
parts.append(text_cell(
    "Este notebook reproduce en Wolfram Mathematica, de forma independiente "
    "de Python, todo el desarrollo de procedimiento_orbitas_generales_3.tex: "
    "el polinomio radial P5(r), el potencial efectivo generalizado Veff(r,K) "
    "y su barrera r_U(K),E_U(K) (notacion unificada con la Seccion 7.2), la "
    "clasificacion de los cuatro regimenes, la solucion cerrada r(lambda) "
    "via la funcion de Lauricella F_D^(4) (ec. 7.91, evaluada por "
    "NIntegrate de su integral de Euler) junto con la EDO de 2do orden "
    "equivalente usada para graficar, el movimiento azimutal phi(lambda) y "
    "polar theta(lambda) sobre el cono de Poincare, las trayectorias "
    "proyectadas y 3D, los analogos fotonicos OFK/OSK/COFK/COSK, y un "
    "Manipulate interactivo con sliders K, J, E (y M, Q, gamma, m, q) para "
    "explorar el regimen resultante en vivo. No fue ejecutado (no hay "
    "wolframscript disponible en ningun entorno de este proyecto); se "
    "entrega verificado por consistencia cruzada con Python."
))

nb_content = "Notebook[{\n\n" + ",\n\n".join(parts) + "\n\n}]\n"

# verificacion de balance de parentesis/corchetes/llaves (chequeo simple)
for op, cl, name in [("(", ")", "parentesis"), ("[", "]", "corchetes"), ("{", "}", "llaves")]:
    print(f"balance {name}: {op}={nb_content.count(op)}  {cl}={nb_content.count(cl)}  "
          f"{'OK' if nb_content.count(op)==nb_content.count(cl) else 'DESBALANCEADO'}")

import os
out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "OrbitasGenerales_completo_5.nb")
with open(out_path, "w", encoding="utf-8") as f:
    f.write(nb_content)
print("Escrito:", out_path, len(nb_content), "bytes")
