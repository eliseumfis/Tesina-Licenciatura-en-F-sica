(* ::Package:: *)

(* ============================================================
   Barrido de energ\[IAcute]a para el polinomio c\[UAcute]bico P3(r)
   (ca\[IAcute]da radial pura, K = 0) de una part\[IAcute]cula masiva cargada
   en el fondo de Reissner-Nordstr\[ODoubleDot]m con quintaesencia.

   Par\[AAcute]metros: M=1, Qe=0.48, Qm=0.64 (Q=0.8), \[Gamma]=0.05, m=1, q=0.5
   ============================================================ *)

(* --- Constantes f\[IAcute]sicas --- *)
M = 1; Qe = 0.48; Qm = 0.64; Q2 = Qe^2 + Qm^2; \[Gamma] = 0.05; m = 1; q = 0.5;

(* --- Coeficientes del c\[UAcute]bico (Ec. 7.9 / 7.12) --- *)
a3 = m^2 \[Gamma];
a2[E_] := E^2 - m^2;
a1[E_] := 2 m^2 M - 2 E q Qe;
a0 = -m^2 Q2 + q^2 Qe^2;

P3[r_, E_] := a3 r^3 + a2[E] r^2 + a1[E] r + a0;

(* --- C\[UAcute]bico deprimido y discriminante (Ec. 7.23-7.30) --- *)
Yp[E_] := (a1[E] - a2[E]^2/(2 a3))/a3;
Zp[E_] := (a0 - a2[E] a1[E]/(3 a3) + 2 a2[E]^3/(27 a3^2))/a3;
disc[E_] := -4 Yp[E]^3 - 27 Zp[E]^2;

(* --- Horizontes: ra\[IAcute]ces de \[Gamma] r^3 - r^2 + 2M r - Q^2 = 0 --- *)
horizontes = r /. NSolve[\[Gamma] r^3 - r^2 + 2 M r - Q2 == 0, r, Reals];
horizontes = Sort[horizontes];
{rMinus, rPlus, rPlusPlus} = horizontes;
Print["Horizontes: r- = ", rMinus, ",  r+ = ", rPlus, ",  r++ = ", rPlusPlus];

(* --- Transiciones \[CapitalDelta](E) = 0 --- *)
E1 = E /. FindRoot[disc[E] == 0, {E, 0.7}];
E2 = E /. FindRoot[disc[E] == 0, {E, 1.22}];
Print["Transiciones: E1 = ", E1, ",  E2 = ", E2];

(* ============================================================
   Gr\[AAcute]fico 1: discriminante \[CapitalDelta](E) vs E, mostrando los signos
   ============================================================ *)
plotDisc = Plot[disc[E], {E, 0.01, 2.5},
   PlotStyle -> {Thick, Blue},
   Epilog -> {
     Dashed, Gray, Line[{{0.01, 0}, {2.5, 0}}],
     Red, PointSize[Medium], Point[{E1, 0}], Point[{E2, 0}],
     Black, Text["E\[TraditionalOpenQuote]1", {E1, 0}, {0, -2}],
     Black, Text["E\[TraditionalOpenQuote]2", {E2, 0}, {0, -2}]
   },
   Frame -> True,
   FrameLabel -> {"E", "\[CapitalDelta](E)"},
   PlotLabel -> "Discriminante \[CapitalDelta] = -4Y'^3 - 27Z'^2",
   PlotRange -> All,
   ImageSize -> 500
];

(* ============================================================
   Gr\[AAcute]fico 2: P3(r) para energ\[IAcute]as representativas de cada r\[EAcute]gimen
   ============================================================ *)
energiasRepresentativas = {0.3, 0.6, E1, 0.95, E2, 1.5};
coloresE = {Darker[Green], Orange, Black, Purple, Black, Red};
etiquetas = {
   "E=0.3  (A: tres ra\[IAcute]ces reales)",
   "E=0.6  (A: gap cerr\[AAcute]ndose)",
   "E\[TraditionalOpenQuote]1\[TildeTilde]" <> ToString[NumberForm[E1, 4]] <> "  (colisi\[OAcute]n r2=r3)",
   "E=0.95  (ventana \[CapitalDelta]<0: sin barrera)",
   "E\[TraditionalOpenQuote]2\[TildeTilde]" <> ToString[NumberForm[E2, 4]] <> "  (2\[Degree] cruce, ra\[IAcute]ces extra < 0)",
   "E=1.5  (una sola ra\[IAcute]z f\[IAcute]sica)"
};

plotP3 = Plot[
   Evaluate[Table[P3[r, energiasRepresentativas[[i]]], {i, 6}]],
   {r, 0, 20},
   PlotStyle -> Thread[{coloresE, Thick}],
   PlotLegends -> Placed[etiquetas, Right],
   Epilog -> {
     Dashed, Gray,
     Line[{{rMinus, -3}, {rMinus, 3}}],
     Line[{{rPlus, -3}, {rPlus, 3}}],
     Line[{{rPlusPlus, -3}, {rPlusPlus, 3}}],
     Black,
     Text["r-", {rMinus, 3}, {0, -1}],
     Text["r+", {rPlus, 3}, {0, -1}],
     Text["r++", {rPlusPlus, 3}, {0, -1}]
   },
   Frame -> True,
   FrameLabel -> {"r", "P3(r)"},
   PlotLabel -> "P3(r) para distintas energ\[IAcute]as \[LongDash] cierre de la barrera",
   PlotRange -> {{0, 20}, {-3, 3}},
   GridLines -> {{}, {0}},
   GridLinesStyle -> Directive[Gray, Dashed],
   ImageSize -> 650
];

(* ============================================================
   Gr\[AAcute]fico 3 (zoom): comportamiento cerca del \[UAcute]nico punto de
   retorno f\[IAcute]sico, r peque\[NTilde]o, para ver que persiste en todo E
   ============================================================ *)
plotZoom = Plot[
   Evaluate[Table[P3[r, energiasRepresentativas[[i]]], {i, {1, 3, 4, 6}}]],
   {r, 0, 2},
   PlotStyle -> Thread[{{Darker[Green], Black, Purple, Red}, Thick}],
   PlotLegends -> Placed[etiquetas[[{1, 3, 4, 6}]], Right],
   Epilog -> {Dashed, Gray, Line[{{rMinus, -1}, {rMinus, 1}}],
     Black, Text["r-", {rMinus, 1}, {0, -1}]},
   Frame -> True,
   FrameLabel -> {"r", "P3(r)"},
   PlotLabel -> "Zoom: \[UAcute]nico punto de retorno cerca de r-",
   PlotRange -> {{0, 2}, {-0.3, 0.3}},
   ImageSize -> 550
];

(* --- Mostrar todo junto --- *)
Column[{plotDisc, plotP3, plotZoom}, Spacings -> 2]
