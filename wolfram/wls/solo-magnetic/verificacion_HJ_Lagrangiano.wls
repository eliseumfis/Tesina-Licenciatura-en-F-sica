(* ::Package:: *)

(* ============================================================
   Verificacion simbolica -- Fase 2/3 de la tesis
   Hamilton-Jacobi + verificacion cruzada Lagrangiana
   Geodesicas y orbitas de particulas cargadas en un agujero negro
   magneticamente cargado con quintaesencia

   Estructura:
     1. Separacion de la ecuacion de Hamilton-Jacobi (mass-shell con -qA_mu)
        -> reproduce exactamente las cuatro ecuaciones de primer orden
     2. Checkpoint q->0: Theta(theta) con K=J tiene raiz doble en theta=pi/2
     3. Checkpoint m->0: la ecuacion radial se reduce al caso de fotones (ref. 17)
     4. Formalismo Lagrangiano: Pi_t, Pi_phi, ecuacion de Euler-Lagrange de theta
     5. Demostracion SIMBOLICA de que dK^2/dtau=0 usando la ecuacion de
        Euler-Lagrange de theta (sin asumir separabilidad de HJ)
     6. Recuperacion de la ecuacion radial desde la normalizacion de la
        cuadrivelocidad
     7. Verificacion numerica de trayectorias (integracion de las ecuaciones
        de HJ) para un caso de prueba, graficando r(tau), theta(tau)
   ============================================================ *)

ClearAll["Global`*"];

(* ---------- 0. Metrica y potencial ---------- *)
B[r_] := 1 - 2 Mm/r + Q^2/r^2 - \[Gamma] r;
Aphi[\[Theta]_] := Q (1 - Cos[\[Theta]]);

gdiag = {-B[r], 1/B[r], r^2, r^2 Sin[\[Theta]]^2};
ginvdiag = 1/gdiag;

Print["=== 1. Separacion de la ecuacion de Hamilton-Jacobi ==="];

(* Ansatz de separacion: S = -E t + S1(r) + S2(theta) + J phi.
   Derivadas parciales de S: *)
dSdt = -E;
dSdr = S1f'[r];
dSdth = S2f'[\[Theta]];
dSdphi = Jc;

(* Condicion de capa de masa CORRECTA: g^{mu nu}(dS/dx^mu - q A_mu)(dS/dx^nu - q A_nu) + m^2 = 0 *)
massShell = ginvdiag[[1]] dSdt^2 + ginvdiag[[2]] dSdr^2 + ginvdiag[[3]] dSdth^2 +
   ginvdiag[[4]] (dSdphi - q Aphi[\[Theta]])^2 + m^2;
massShell = Simplify[massShell];
Print["Ecuacion de capa de masa (con -qA_phi): ", massShell];

(* Multiplicar por r^2 y separar *)
eqTimesR2 = Simplify[massShell r^2];
Print["Multiplicada por r^2: ", eqTimesR2];

(* Parte radial: todo excepto los terminos que dependen de theta *)
radialPart = Simplify[eqTimesR2 - (dSdth^2 + (dSdphi - q Aphi[\[Theta]])^2/Sin[\[Theta]]^2)];
thetaPart = Simplify[-(dSdth^2 + (dSdphi - q Aphi[\[Theta]])^2/Sin[\[Theta]]^2)];
Print["Parte que depende solo de r (debe igualar -K^2): ", radialPart];
Print["Parte que depende solo de theta (debe igualar -K^2): ", thetaPart];

(* Resolver S1'(r)^2 y S2'(theta)^2 imponiendo radialPart=-K^2, thetaPart=-K^2 *)
S1primeSq = Simplify[S1f'[r]^2 /. Solve[radialPart == -Ksq, S1f'[r]^2][[1]]];
Print["(S1')^2 = ", S1primeSq, "   [target: (1/B^2)(E^2-B(m^2+K^2/r^2))]"];
targetS1 = (1/B[r]^2) (E^2 - B[r] (m^2 + Ksq/r^2));
Print["  Chequeo (S1')^2 == target: ", Simplify[S1primeSq - targetS1] === 0];

rdotSq = Simplify[B[r]^2 S1primeSq]; (* rdot = B(r) S1', rdot^2 = B^2 (S1')^2 *)
Print["rdot^2 = B(r)^2 (S1')^2 = ", rdotSq];
Print["  Chequeo rdot^2 == E^2 - B(m^2+K^2/r^2): ",
  Simplify[rdotSq - (E^2 - B[r] (m^2 + Ksq/r^2))] === 0];

ThetaOfTheta = Simplify[-thetaPart /. Ksq -> Ksq]; (* Theta(theta) = K^2 - [...]^2/sin^2 *)
ThetaOfTheta = Ksq + thetaPart; (* = Ksq - (dSdth^2+...)  pero dSdth no debe quedar libre: usamos S2'^2=Theta *)
ThetaExpr = Ksq - (dSdphi - q Aphi[\[Theta]])^2/Sin[\[Theta]]^2;
Print["Theta(theta) = K^2 - [J-qQ(1-cos theta)]^2/sin^2(theta) = ", Simplify[ThetaExpr]];

phidot = ginvdiag[[4]] (dSdphi - q Aphi[\[Theta]]);
Print["phidot = ", Simplify[phidot], "   [target: (J-qQ(1-cos theta))/(r^2 sin^2 theta)]"];
Print["  Chequeo: ",
  Simplify[phidot - (Jc - q Q (1 - Cos[\[Theta]]))/(r^2 Sin[\[Theta]]^2)] === 0];

tdot = ginvdiag[[1]] dSdt;
Print["tdot = ", Simplify[tdot], "   [target: E/B(r)]"];
Print["  Chequeo: ", Simplify[tdot - E/B[r]] === 0];

(* ---------- 2. Checkpoint q->0 ---------- *)
Print["\n=== 2. Checkpoint q->0: raiz doble de Theta(theta) en theta=pi/2 con K=J ==="];
ThetaQZero = Simplify[ThetaExpr /. {q -> 0, Ksq -> Jc^2}];
Print["Theta(theta)|_{q=0,K=J} = ", ThetaQZero, "   (target: -J^2 cot^2(theta))"];
Print["  Chequeo == -Jc^2 Cot[theta]^2: ", Simplify[ThetaQZero - (-Jc^2 Cot[\[Theta]]^2)] === 0];
Print["  Theta(pi/2) = ", Simplify[ThetaQZero /. \[Theta] -> Pi/2]];
Print["  Theta'(pi/2) = ", Simplify[D[ThetaQZero, \[Theta]] /. \[Theta] -> Pi/2]];

(* ---------- 3. Checkpoint m->0 (fotones, ref. 17) ---------- *)
Print["\n=== 3. Checkpoint m->0: reduccion al caso de fotones ==="];
radialMZero = Simplify[(E^2 - B[r] (m^2 + Ksq/r^2)) /. m -> 0];
Print["rdot^2 |_{m=0} = ", radialMZero, "   (debe ser E^2 - B(r) K^2/r^2, identico a ref.17 con L->K)"];

(* ---------- 4. Formalismo Lagrangiano ---------- *)
Print["\n=== 4. Lagrangiano: Pi_t, Pi_phi, ecuacion de Euler-Lagrange de theta ==="];

(* Variables dinamicas como funciones de tau *)
Clear[tt, rr, th, ph];
Lag = (1/2) (-B[rr[\[Tau]]] tt'[\[Tau]]^2 + rr'[\[Tau]]^2/B[rr[\[Tau]]] +
      rr[\[Tau]]^2 th'[\[Tau]]^2 + rr[\[Tau]]^2 Sin[th[\[Tau]]]^2 ph'[\[Tau]]^2) +
    q Q (1 - Cos[th[\[Tau]]]) ph'[\[Tau]];

PiT = D[Lag, tt'[\[Tau]]];
Print["Pi_t = ", Simplify[PiT], "   [target: -B(r) tdot]"];

PiPhi = D[Lag, ph'[\[Tau]]];
Print["Pi_phi = ", Simplify[PiPhi], "   [target: r^2 sin^2(theta) phidot + qQ(1-cos theta)]"];

(* Ecuacion de Euler-Lagrange para theta: d/dtau(dL/dth') = dL/dth *)
dLdthp = D[Lag, th'[\[Tau]]];
dLdth = D[Lag, th[\[Tau]]];
ELtheta = D[dLdthp, \[Tau]] - dLdth /. {rr'[\[Tau]] -> rdotSym, rr[\[Tau]] -> rSym,
     th'[\[Tau]] -> thdotSym, th[\[Tau]] -> thSym, ph'[\[Tau]] -> phdotSym,
     rr''[\[Tau]] -> rddotSym, th''[\[Tau]] -> thddotSym};
ELtheta = Simplify[ELtheta];
Print["Ecuacion de Euler-Lagrange de theta (forma bruta): ", ELtheta];

(* Reescribimos a mano en la forma d/dtau(r^2 thdot) = r^2 sin th cos th phidot^2 + qQ sin th phidot,
   y verificamos que es equivalente *)
targetEL = 2 rSym rdotSym thdotSym + rSym^2 thddotSym -
    (rSym^2 Sin[thSym] Cos[thSym] phdotSym^2 + q Q Sin[thSym] phdotSym);
Print["  Chequeo ELtheta == d/dtau(r^2 thdot) - fuente : ",
  Simplify[ELtheta - targetEL] === 0 || Simplify[ELtheta + targetEL] === 0];

(* ---------- 5. Demostracion simbolica de dK^2/dtau = 0 ---------- *)
Print["\n=== 5. Conservacion directa de K (independiente de HJ) ==="];

(* Definimos K2[tau] simbolicamente usando funciones libres r(tau), theta(tau), phi(tau)
   satisfaciendo SOLO: (a) phidot = u/(r^2 sin^2 theta) con u=J-qQ(1-cos theta)
                        (b) la ecuacion de Euler-Lagrange de theta (targetEL=0)
   y demostramos que d/dtau[r^4 thdot^2 + u^2/sin^2 theta] = 0 usando UNICAMENTE (a) y (b),
   sin invocar separabilidad de Hamilton-Jacobi.

   NOTA TECNICA: se evita definir u[th_]:=... como funcion pura, porque Mathematica la
   evaluaria inmediatamente dentro de D[...] y una sustitucion posterior "uConcrete[thSym]->..."
   ya no encontraria el patron. En su lugar, se deriva primero en terminos de Jc (simbolo
   llano) y se sustituye Jc -> rSym^2 Sin[thSym]^2 phdotSym + qQ(1-Cos[thSym]) al final
   (la identidad que define phidot, despejada para Jc). *)

(* Parte 1: d/dtau[r^4 thdot^2] usando la regla de la cadena y la ecuacion de Euler-Lagrange *)
part1 = 2 rSym^2 thdotSym (rSym^2 Sin[thSym] Cos[thSym] phdotSym^2 + q Q Sin[thSym] phdotSym);
part1 = Simplify[part1];
Print["d/dtau[r^4 thdot^2] = ", part1];

(* Parte 2: d/dtau[u(theta)^2/sin^2(theta)] via regla de la cadena, con phidot=u/(r^2 sin^2 theta) *)
uConcrete[th_] := Jc - q Q (1 - Cos[th]);
fTheta = uConcrete[thSym]^2/Sin[thSym]^2; (* concreto en thSym, Jc, q, Q *)
fPrime = D[fTheta, thSym];
part2inJc = fPrime thdotSym; (* aun contiene Jc *)
(* Jc = r^2 sin^2(theta) phidot + qQ(1-cos theta), despejado de la definicion de phidot *)
part2 = Simplify[part2inJc /. Jc -> rSym^2 Sin[thSym]^2 phdotSym + q Q (1 - Cos[thSym])];
Print["d/dtau[u^2/sin^2(theta)] = ", part2];

dK2dtau = Simplify[part1 + part2];
Print["dK^2/dtau = part1 + part2 = ", dK2dtau];
Print["  CHEQUEO CENTRAL -- dK^2/dtau == 0 identicamente: ", dK2dtau === 0 || Simplify[dK2dtau] === 0];

(* ---------- 6. Ecuacion radial desde la normalizacion de la cuadrivelocidad ---------- *)
Print["\n=== 6. Radial desde g_{mu nu} xdot^mu xdot^nu = -m^2 ==="];

r2thdot2 = Ksq - uConcrete[thSym]^2/Sin[thSym]^2; (* = r^4 thdot^2, dividido entre r^2 da r^2 thdot^2 *)
sumaAngular = Simplify[r2thdot2/rSym^2 + rSym^2 Sin[thSym]^2 phdotSym^2 /.
     phdotSym -> uConcrete[thSym]/(rSym^2 Sin[thSym]^2)];
Print["r^2 thdot^2 + r^2 sin^2(theta) phidot^2 = ", sumaAngular, "   (target: K^2/r^2)"];
Print["  Chequeo == Ksq/rSym^2: ", Simplify[sumaAngular - Ksq/rSym^2] === 0];

normEq = -B[rSym] (E/B[rSym])^2 + rdotSym^2/B[rSym] + sumaAngular + m^2 == 0;
rdot2FromNorm = Simplify[rdotSym^2 /. Solve[normEq, rdotSym^2][[1]]];
Print["rdot^2 (despejado de la normalizacion) = ", rdot2FromNorm];
Print["  Chequeo == E^2 - B(r)(m^2+K^2/r^2): ",
  Simplify[rdot2FromNorm - (E^2 - B[rSym] (m^2 + Ksq/rSym^2))] === 0];

(* ---------- 7. Integracion numerica de prueba ---------- *)
Print["\n=== 7. Integracion numerica de trayectoria de prueba ==="];

(* Se usan las ecuaciones de Euler-Lagrange de SEGUNDO orden (obtenidas derivando las
   ecuaciones de primer orden ya verificadas), que son robustas para NDSolve y no
   requieren elegir a mano el signo de una raiz cuadrada en los puntos de retorno:
     r'' = -(1/2) B'(r) (m^2+K^2/r^2) + B(r) K^2/r^3          [de d/dtau(rdot^2)/2]
     theta'' = sin(theta)cos(theta) phidot^2 + qQ sin(theta) phidot/r^2 - 2 rdot thetadot/r
     phidot = (J-qQ(1-cos theta))/(r^2 sin^2 theta)            [algebraica, ec. (67)] *)

Mnum = 1; Qnum = 0.4; \[Gamma]num = 0.02; mnum = 1; qnum = 0.3; Knum2 = 4.5; Jnum = 2.;

Bnum[rv_] := 1 - 2 Mnum/rv + Qnum^2/rv^2 - \[Gamma]num rv;
BnumPrime[rv_] := 2 Mnum/rv^2 - 2 Qnum^2/rv^3 - \[Gamma]num;

phidotNum[rv_, thv_] := (Jnum - qnum Qnum (1 - Cos[thv]))/(rv^2 Sin[thv]^2);

eqs = {
   r''[\[Tau]] == -(1/2) BnumPrime[r[\[Tau]]] (mnum^2 + Knum2/r[\[Tau]]^2) + Bnum[r[\[Tau]]] Knum2/r[\[Tau]]^3,
   \[Theta]''[\[Tau]] == Sin[\[Theta][\[Tau]]] Cos[\[Theta][\[Tau]]] phidotNum[r[\[Tau]], \[Theta][\[Tau]]]^2 +
      qnum Qnum Sin[\[Theta][\[Tau]]] phidotNum[r[\[Tau]], \[Theta][\[Tau]]]/r[\[Tau]]^2 -
      2 r'[\[Tau]] \[Theta]'[\[Tau]]/r[\[Tau]],
   \[Phi]'[\[Tau]] == phidotNum[r[\[Tau]], \[Theta][\[Tau]]],
   r[0] == 6, r'[0] == 0, \[Theta][0] == Pi/2.3, \[Theta]'[0] == 0, \[Phi][0] == 0
   };

sol = NDSolve[eqs, {r, \[Theta], \[Phi]}, {\[Tau], 0, 40}, MaxSteps -> 100000];

trajPlot = ParametricPlot[
   {r[\[Tau]] Sin[\[Theta][\[Tau]]] Cos[\[Phi][\[Tau]]], r[\[Tau]] Sin[\[Theta][\[Tau]]] Sin[\[Phi][\[Tau]]]} /. sol[[1]],
   {\[Tau], 0, 40}, PlotLabel -> "Proyeccion x-y de la trayectoria numerica (prueba)",
   AxesLabel -> {"x", "y"}, ImageSize -> 500
   ];
thetaPlot = Plot[Evaluate[\[Theta][\[Tau]] /. sol[[1]]], {\[Tau], 0, 40},
   PlotLabel -> "theta(tau) -- oscilacion cerca del plano ecuatorial",
   AxesLabel -> {"\[Tau]", "\[Theta]"}, ImageSize -> 500];

Export["trayectoria_xy.png", trajPlot];
Export["theta_vs_tau.png", thetaPlot];
Print["Figuras exportadas: trayectoria_xy.png, theta_vs_tau.png"];
Print["(Integracion numerica de prueba solamente -- la clasificacion completa de \
orbitas y el cono theta_c se hara formalmente en las Fases 4-9.)"];

Print["\n=== FIN: todos los checkpoints booleanos de arriba deben leer True. ==="];
