(* ::Package:: *)

(* ============================================================
   Verificacion simbolica -- Fase 0/1 de la tesis
   Geodesicas y orbitas de particulas cargadas en un agujero negro
   magneticamente cargado con quintaesencia

   Este script NO usa ningun paquete de relatividad general (xAct, etc.):
   calcula todo desde cero (metrica -> Christoffel -> Riemann -> Ricci ->
   Einstein) con derivadas explicitas, exactamente como en fase0_fase1.tex,
   para que sea auditable termino a termino.

   Estructura:
     1. Tensor de Einstein general para el ansatz ds^2=-B(r)dt^2+dr^2/B(r)+r^2 dOmega^2
     2. Verificacion de las Ecs. (Gtt=-2m'/r^2) y (Gthth=B''/2+B'/r) del PDF
     3. Tensor electromagnetico del monopolo de Dirac (chequeo del factor 1/4pi)
     4. Tensor de quintaesencia (ansatz de Kiselev), caso w_q general
     5. Solucion de G^t_t = 8 pi T^t_t para B(r) general (sin fijar w_q)
     6. Caso particular w_q=-2/3 -> B(r)=1-2M/r+Q^2/r^2-gamma r
     7. Verificacion cruzada de la ecuacion theta-theta (checkpoint independiente)
     8. Graficas de B(r), rho_q(r) y comparacion de exponentes para varios w_q
   ============================================================ *)

ClearAll["Global`*"];

(* ---------- 0. Coordenadas y metrica generica ---------- *)
coords = {t, r, \[Theta], \[Phi]};
n = Length[coords];

metricGeneric[Bf_] := DiagonalMatrix[{-Bf[r], 1/Bf[r], r^2, r^2 Sin[\[Theta]]^2}];

christoffel[g_, ginv_] := Module[{n = Length[coords], \[CapitalGamma]},
  \[CapitalGamma] = Table[
    Simplify[
     (1/2) Sum[ginv[[a, s]] (D[g[[s, b]], coords[[c]]] + D[g[[s, c]], coords[[b]]] - D[g[[b, c]], coords[[s]]]), {s, n}]
     ],
    {a, n}, {b, n}, {c, n}];
  \[CapitalGamma]
  ];

riemannDown[\[CapitalGamma]_] := Module[{n = Length[coords], Rup},
  Rup = Table[
    Simplify[
     D[\[CapitalGamma][[a, b, d]], coords[[c]]] - D[\[CapitalGamma][[a, b, c]], coords[[d]]] +
      Sum[\[CapitalGamma][[a, c, e]] \[CapitalGamma][[e, b, d]] - \[CapitalGamma][[a, d, e]] \[CapitalGamma][[e, b, c]], {e, n}]
     ],
    {a, n}, {b, n}, {c, n}, {d, n}];
  Rup
  ];

ricciTensor[Rup_, g_] := Module[{n = Length[coords]},
  Table[Simplify[Sum[Rup[[a, b, a, d]], {a, n}]], {b, n}, {d, n}]
  ];

(* ---------- 1. Tensor de Einstein simbolico para B(r) generica ---------- *)
Print["=== 1. Tensor de Einstein para ds^2=-B(r)dt^2+dr^2/B(r)+r^2 dOmega^2 ==="];

B[r_] := Bsym[r]; (* funcion simbolica generica *)
g = metricGeneric[Bsym];
ginv = Inverse[g];
\[CapitalGamma]sym = christoffel[g, ginv];
Rupsym = riemannDown[\[CapitalGamma]sym];
RicciSym = ricciTensor[Rupsym, g];

RicciMixedSym = Simplify[ginv . RicciSym]; (* R^mu_nu *)
RScalarSym = Simplify[Tr[RicciMixedSym]];
EinsteinMixedSym = Simplify[RicciMixedSym - (1/2) IdentityMatrix[n] RScalarSym];

Gtt = EinsteinMixedSym[[1, 1]];
Grr = EinsteinMixedSym[[2, 2]];
Gthth = EinsteinMixedSym[[3, 3]];
Gphph = EinsteinMixedSym[[4, 4]];

Print["G^t_t (calculado) = ", Gtt];
Print["Comparacion con -2 B'[r]/r^2 formula intermedia y con -2m'(r)/r^2:"];
mOfB = r (1 - Bsym[r])/2;
Print["  Chequeo Gtt == -2 D[mOfB,r]/r^2 : ",
  Simplify[Gtt - (-2 D[mOfB, r]/r^2)] === 0];

Print["G^theta_theta (calculado) = ", Gthth];
Print["  Chequeo Gthth == Bsym''[r]/2 + Bsym'[r]/r : ",
  Simplify[Gthth - (D[Bsym[r], {r, 2}]/2 + D[Bsym[r], r]/r)] === 0];

Print["  Chequeo G^r_r == G^t_t (propiedad geometrica del ansatz): ",
  Simplify[Grr - Gtt] === 0];
Print["  Chequeo G^phi_phi == G^theta_theta: ",
  Simplify[Gphph - Gthth] === 0];

(* ---------- 2. Tensor electromagnetico del monopolo de Dirac ---------- *)
Print["\n=== 2. Tensor electromagnetico T^EM_{mu nu} = (1/4pi)[F_{mu a}F_nu^a - 1/4 g_{mu nu}F^2] ==="];

(* F_{theta phi} = Q Sin[theta], unica componente no nula (gauge de Dirac) *)
Fdown = ConstantArray[0, {n, n}];
Fdown[[3, 4]] = Q Sin[\[Theta]];
Fdown[[4, 3]] = -Q Sin[\[Theta]];

Bfix[r_] := 1 - 2 Mm/r + Q^2/r^2 - \[Gamma] r; (* metrica final, para chequeos numericos de esta seccion *)
gFix = metricGeneric[Bfix];
ginvFix = Inverse[gFix];

Fup = Simplify[ginvFix . Fdown . Transpose[ginvFix]]; (* F^{mu nu}, ambos indices arriba *)
F2 = Simplify[Sum[Fdown[[a, b]] Fup[[a, b]], {a, n}, {b, n}]];
Print["F_{mu nu}F^{mu nu} = ", F2, "   (debe ser 2 Q^2/r^4)"];

(* F_nu^{\[Alpha]} = g^{\[Alpha]\[Beta]} F_{nu\[Beta]}, matriz [nu,\[Alpha]] *)
FmixedRaised = Simplify[Fdown . ginvFix];
TemDown = Table[
   Simplify[Sum[Fdown[[\[Mu], a]] FmixedRaised[[\[Nu], a]], {a, n}] -
     (1/4) gFix[[\[Mu], \[Nu]]] F2],
   {\[Mu], n}, {\[Nu], n}] / (4 \[Pi]);

TemMixed = Simplify[ginvFix . TemDown];
Print["T^EM,t_t = ", TemMixed[[1, 1]], "   (debe ser -Q^2/(8 pi r^4))"];
Print["T^EM,theta_theta = ", TemMixed[[3, 3]], "   (debe ser +Q^2/(8 pi r^4))"];
Print["  Chequeo T^EM,t_t == -Q^2/(8 Pi r^4): ",
  Simplify[TemMixed[[1, 1]] - (-Q^2/(8 \[Pi] r^4))] === 0];
Print["  Chequeo T^EM,theta_theta == +Q^2/(8 Pi r^4): ",
  Simplify[TemMixed[[3, 3]] - (Q^2/(8 \[Pi] r^4))] === 0];

(* ---------- 3. Quintaesencia: ansatz de Kiselev, w_q generico ---------- *)
Print["\n=== 3. Quintaesencia (ansatz de Kiselev), w_q generico ==="];

rhoq[r_] := Nq r^(-3 (1 + wq)); (* derivado de la conservacion, ec. (Fase 1, Seccion 5) *)
pr[r_] := -rhoq[r];
pth[r_] := (1/2) (1 + 3 wq) rhoq[r];

(* Verificacion de la ecuacion de conservacion radial:
   d(pr)/dr + (B'/2B)(rho+pr) + (2/r)(pr-pth) = 0   -- debe anularse identicamente *)
consEq = D[pr[r], r] + (D[Bsym[r], r]/(2 Bsym[r])) (rhoq[r] + pr[r]) + (2/r) (pr[r] - pth[r]);
Print["Ecuacion de conservacion (debe simplificar a 0, es identicamente 0 independientemente de B(r) pues el termino con B' se anula): ",
  Simplify[consEq]];

(* ---------- 4. Resolver G^t_t = 8 pi (T_EM + T_q) para m(r), B(r) general ---------- *)
Print["\n=== 4. Resolucion de G^t_t=8 pi T^t_t para B(r) general (sin fijar w_q) ==="];

TtqGeneral = -rhoq[r];
TtEMGeneral = -Q^2/(8 \[Pi] r^4);

(* De G^t_t = -2 m'(r)/r^2 = 8 pi (TtEMGeneral+TtqGeneral)  =>  m'(r) = -4 pi r^2 (TtEMGeneral+TtqGeneral) *)
mSolGeneral = DSolve[D[mFun[r], r] == -4 \[Pi] r^2 (TtEMGeneral + TtqGeneral), mFun[r], r][[1]];
Print["m(r) general (con constante de integracion C[1]) = ", mFun[r] /. mSolGeneral];

(* Fijamos la constante de integracion pidiendo que el termino EM tienda a -Q^2/(2r)
   y el de quintaesencia no aporte constante (m(r) -> M solo por el termino aparte) *)
gammaw = -8 \[Pi] Nq/(3 wq);
Bgeneral[r_] := 1 - 2 Mm/r + Q^2/r^2 - gammaw/r^(3 wq + 1);
Print["B(r) general propuesto = ", Bgeneral[r]];

(* Chequeo directo: sustituir Bgeneral en Gtt simbolico y comparar con 8 pi (T_EM+T_q) con Nq
   reexpresado via gammaw *)
GttOfBgeneral = Simplify[(Bgeneral[r] + r D[Bgeneral[r], r] - 1)/r^2];
sourceGeneral = Simplify[8 \[Pi] (TtEMGeneral + TtqGeneral) /. Nq -> -3 wq gammaw/(8 \[Pi])];
Print["  Chequeo G^t_t[Bgeneral] == 8 pi(T_EM+T_q) : ",
  Simplify[GttOfBgeneral - sourceGeneral] === 0];

(* ---------- 5. Caso particular w_q = -2/3 ---------- *)
Print["\n=== 5. Caso particular w_q=-2/3: recuperacion de B(r)=1-2M/r+Q^2/r^2-gamma r ==="];

BfinalCheck = Simplify[Bgeneral[r] /. {wq -> -2/3, gammaw -> \[Gamma]}];
Print["B(r)|_{w_q=-2/3} = ", BfinalCheck, "   (debe ser 1-2M/r+Q^2/r^2-gamma r con Mm->M)"];
Print["  Chequeo == 1-2Mm/r+Q^2/r^2-\[Gamma] r : ",
  Simplify[BfinalCheck - (1 - 2 Mm/r + Q^2/r^2 - \[Gamma] r)] === 0];

rhoqFinal = Simplify[rhoq[r] /. {wq -> -2/3, Nq -> -3 (-2/3) \[Gamma]/(8 \[Pi])}];
Print["rho_q(r)|_{w_q=-2/3} = ", rhoqFinal, "   (debe ser gamma/(4 pi r))"];
Print["  Chequeo == \[Gamma]/(4 Pi r): ", Simplify[rhoqFinal - \[Gamma]/(4 \[Pi] r)] === 0];

(* ---------- 6. Checkpoint independiente: ecuacion theta-theta con B(r) final ---------- *)
Print["\n=== 6. Checkpoint cruzado: G^theta_theta == 8 pi (T^EM,th_th + p_theta) con B(r) final ==="];

GththFinal = Simplify[D[Bfix[r], {r, 2}]/2 + D[Bfix[r], r]/r];
pthFinal = Simplify[pth[r] /. {wq -> -2/3, Nq -> -3 (-2/3) \[Gamma]/(8 \[Pi])}];
sourceThTh = Simplify[8 \[Pi] (Q^2/(8 \[Pi] r^4) + pthFinal)];
Print["G^theta_theta(B final) = ", GththFinal];
Print["8 pi (T^EM,th_th + p_theta) = ", sourceThTh];
Print["  Coinciden EXACTAMENTE (checkpoint de consistencia, no usado para derivar B(r)): ",
  Simplify[GththFinal - sourceThTh] === 0];

(* ---------- 7. Graficas ---------- *)
Print["\n=== 7. Graficas ==="];

(* 7.1 B(r) para distintos valores de gamma, con M=1,Q=0.3 fijos *)
plotB = Plot[
   Evaluate[Table[(1 - 2/r + 0.3^2/r^2 - g r), {g, {0, 0.01, 0.03, 0.05}}]],
   {r, 0.3, 6},
   PlotLegends -> {"\[Gamma]=0", "\[Gamma]=0.01", "\[Gamma]=0.03", "\[Gamma]=0.05"},
   PlotLabel -> "B(r)=1-2M/r+Q^2/r^2-\[Gamma] r,  M=1, Q=0.3",
   AxesLabel -> {"r", "B(r)"}, PlotRange -> {-1, 1.2}, ImageSize -> 500
   ];

(* 7.2 rho_q(r) para varios w_q, misma normalizacion gamma_w=1, comparando con el caso final *)
rhoqOfWq[wqv_, r_] := (-3 wqv/(8 \[Pi])) r^(-3 (1 + wqv));
plotRho = Plot[
   Evaluate[Table[rhoqOfWq[wv, r], {wv, {-0.9, -0.8, -2/3, -0.5, -0.35}}]],
   {r, 0.3, 5},
   PlotLegends -> {"w_q=-0.9", "w_q=-0.8", "w_q=-2/3 (tesis)", "w_q=-0.5", "w_q=-0.35"},
   PlotLabel -> "\[Rho]_q(r) = N_q r^{-3(1+w_q)},  \[Gamma]_w=1 fijo en cada curva",
   AxesLabel -> {"r", "\[Rho]_q(r)"}, ImageSize -> 500
   ];

(* 7.3 Exponente del termino de quintaesencia vs w_q, marcando el caso lineal *)
plotExp = Plot[3 wqv + 1, {wqv, -1, -1/3},
   Epilog -> {Red, PointSize[0.02], Point[{-2/3, -1}],
     Text["w_q=-2/3 -> exponente=-1 (termino lineal -\[Gamma] r)", {-2/3, -0.7}]},
   AxesLabel -> {"w_q", "exponente de r en B(r)\[LongDash]1"},
   PlotLabel -> "Exponente 3 w_q+1 del termino -\[Gamma]_w/r^{3w_q+1}",
   ImageSize -> 500
   ];

Export["Br_vs_gamma.png", plotB];
Export["rhoq_vs_wq.png", plotRho];
Export["exponente_vs_wq.png", plotExp];
Print["Figuras exportadas: Br_vs_gamma.png, rhoq_vs_wq.png, exponente_vs_wq.png"];

Print["\n=== FIN: todos los checkpoints booleanos de arriba deben leer True. ==="];
