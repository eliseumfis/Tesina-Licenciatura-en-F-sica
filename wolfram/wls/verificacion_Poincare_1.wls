(* ::Package:: *)

(* ============================================================
   Verificacion simbolica -- Fase 4 de la tesis
   El vector conservado de Poincare J = L - qQ rhat
   Geodesicas y orbitas de particulas cargadas en un agujero negro
   magneticamente cargado con quintaesencia

   Estructura:
     1. Vectores unitarios esfericos y sus derivadas (chequeo de las
        identidades (eq. derivadas-unitarios) del PDF)
     2. Construccion de L = r^2 thetadot phihat - r^2 sin(theta) phidot thetahat
        y verificacion de que Lz = r^2 sin^2(theta) phidot
     3. Demostracion SIMBOLICA (sin atajo vectorial) de dJ/dtau = 0, sustituyendo
        SOLO las ecuaciones de Euler-Lagrange de theta y phi ya verificadas
     4. Forma cerrada: |L|=K, J = sqrt(K^2+q^2Q^2), Jz = J_HJ - qQ
     5. Cierre del cruce HJ<->Poincare: Theta(theta_c)=0 y Theta'(theta_c)=0
     6. Verificacion numerica del cono: integracion de una trayectoria y
        chequeo de que el angulo entre rhat(tau) y J (fijo) es constante
   ============================================================ *)

ClearAll["Global`*"];

(* ---------- 0. Vectores unitarios esfericos ---------- *)
rhat[th_, ph_] := {Sin[th] Cos[ph], Sin[th] Sin[ph], Cos[th]};
thhat[th_, ph_] := {Cos[th] Cos[ph], Cos[th] Sin[ph], -Sin[th]};
phhat[th_, ph_] := {-Sin[ph], Cos[ph], 0};

Print["=== 1. Identidades de derivadas de los vectores unitarios ==="];
(* Derivada total respecto de tau: theta=theta[tau], phi=phi[tau] *)
rhatDot = D[rhat[th[\[Tau]], ph[\[Tau]]], \[Tau]];
thhatDot = D[thhat[th[\[Tau]], ph[\[Tau]]], \[Tau]];
phhatDot = D[phhat[th[\[Tau]], ph[\[Tau]]], \[Tau]];

targetRhatDot = th'[\[Tau]] thhat[th[\[Tau]], ph[\[Tau]]] + Sin[th[\[Tau]]] ph'[\[Tau]] phhat[th[\[Tau]], ph[\[Tau]]];
targetThhatDot = -th'[\[Tau]] rhat[th[\[Tau]], ph[\[Tau]]] + Cos[th[\[Tau]]] ph'[\[Tau]] phhat[th[\[Tau]], ph[\[Tau]]];
targetPhhatDot = -Sin[th[\[Tau]]] ph'[\[Tau]] rhat[th[\[Tau]], ph[\[Tau]]] - Cos[th[\[Tau]]] ph'[\[Tau]] thhat[th[\[Tau]], ph[\[Tau]]];

Print["  Chequeo d(rhat)/dtau == thetadot thhat + sin(theta) phidot phhat : ",
  Simplify[rhatDot - targetRhatDot] === {0, 0, 0}];
Print["  Chequeo d(thhat)/dtau == -thetadot rhat + cos(theta) phidot phhat : ",
  Simplify[thhatDot - targetThhatDot] === {0, 0, 0}];
Print["  Chequeo d(phhat)/dtau == -sin(theta) phidot rhat - cos(theta) phidot thhat : ",
  Simplify[phhatDot - targetPhhatDot] === {0, 0, 0}];

(* ---------- 2. Construccion de L y su componente z ---------- *)
Print["\n=== 2. L = r^2 thetadot phihat - r^2 sin(theta) phidot thhat ==="];

Lvec = rr[\[Tau]]^2 th'[\[Tau]] phhat[th[\[Tau]], ph[\[Tau]]] -
    rr[\[Tau]]^2 Sin[th[\[Tau]]] ph'[\[Tau]] thhat[th[\[Tau]], ph[\[Tau]]];
Lz = Simplify[Lvec[[3]]];
Print["Lz = ", Lz, "   (target: r^2 sin^2(theta) phidot)"];
Print["  Chequeo: ", Simplify[Lz - rr[\[Tau]]^2 Sin[th[\[Tau]]]^2 ph'[\[Tau]]] === 0];

LdotRhat = Simplify[Lvec . rhat[th[\[Tau]], ph[\[Tau]]]];
Print["L . rhat = ", LdotRhat, "   (debe ser 0 identicamente)"];

(* ---------- 3. dJ/dtau = 0 usando SOLO las ecuaciones de Euler-Lagrange ---------- *)
Print["\n=== 3. Conservacion de J = L - qQ rhat, componente a componente ==="];

(* Sustituciones de las ecuaciones de movimiento (Fase 3, verificadas):
   d/dtau(r^2 thetadot) = r^2 sin(theta)cos(theta) phidot^2 + qQ sin(theta) phidot
   d/dtau(r^2 sin^2(theta) phidot) = -qQ sin(theta) thetadot   [de Pi_phi=J=cte] *)

dLvecdtau = D[Lvec, \[Tau]];

(* Reglas: reemplazar las segundas derivadas th''[tau], ph''[tau], rr''[tau], rr'[tau]... por
   las ecuaciones de movimiento. Definimos th''[tau] y ph''[tau] a partir de las EOM: *)
thetaDoubleDotRule = th''[\[Tau]] ->
    (rr[\[Tau]]^2 Sin[th[\[Tau]]] Cos[th[\[Tau]]] ph'[\[Tau]]^2 + qnum Qnum Sin[th[\[Tau]]] ph'[\[Tau]] -
       2 rr[\[Tau]] rr'[\[Tau]] th'[\[Tau]])/rr[\[Tau]]^2;
(* d/dtau(r^2 sin^2 theta phidot) = -qQ sin(theta) thetadot
   => 2 r rdot sin^2 th phidot + 2 r^2 sin th cos th thdot phidot + r^2 sin^2 th ph'' = -qQ sin th thdot
   despejamos ph'': *)
phiDoubleDotRule = ph''[\[Tau]] ->
    (-qnum Qnum Sin[th[\[Tau]]] th'[\[Tau]] - 2 rr[\[Tau]] rr'[\[Tau]] Sin[th[\[Tau]]]^2 ph'[\[Tau]] -
       2 rr[\[Tau]]^2 Sin[th[\[Tau]]] Cos[th[\[Tau]]] th'[\[Tau]] ph'[\[Tau]])/(rr[\[Tau]]^2 Sin[th[\[Tau]]]^2);

dLvecdtauOnShell = Simplify[dLvecdtau /. {thetaDoubleDotRule, phiDoubleDotRule} /. {q -> qnum, Q -> Qnum}];
Print["dL/dtau (sobre las ecuaciones de movimiento) = ", dLvecdtauOnShell];

drhatdtauNum = Simplify[rhatDot /. {q -> qnum, Q -> Qnum}];
targetDLdtau = Simplify[qnum Qnum drhatdtauNum];
Print["qQ d(rhat)/dtau = ", targetDLdtau];

Print["  CHEQUEO CENTRAL -- dL/dtau == qQ d(rhat)/dtau (componente a componente): ",
  Simplify[dLvecdtauOnShell - targetDLdtau] === {0, 0, 0}];

(* ---------- 4. Forma cerrada: |L|=K, J=sqrt(K^2+q^2Q^2) ---------- *)
Print["\n=== 4. |L|=K y J=sqrt(K^2+q^2Q^2) ==="];

(* |L|^2 = r^4 thetadot^2 + Lz^2/sin^2(theta); usar r^4 thetadot^2 = Theta(theta) = K^2 - u^2/sin^2(theta) *)
uExpr = Jc - q Q (1 - Cos[thSym]);
ThetaExpr = Ksq - uExpr^2/Sin[thSym]^2;
L2 = Simplify[ThetaExpr + uExpr^2/Sin[thSym]^2]; (* deberia colapsar a Ksq *)
Print["|L|^2 = Theta(theta) + Lz^2/sin^2(theta) = ", L2, "   (target: Ksq)"];
Print["  Chequeo |L|^2 == Ksq: ", Simplify[L2 - Ksq] === 0];

J2 = Simplify[Ksq + q^2 Q^2]; (* J^2 = |L|^2 + q^2Q^2 *)
Print["J^2 = Ksq + q^2 Q^2 = ", J2];

(* ---------- 5. Cierre del cruce HJ<->Poincare ---------- *)
Print["\n=== 5. Cruce HJ<->Poincare: Theta(theta_c)=0 y Theta'(theta_c)=0 ==="];

(* Marco alineado: Jc(HJ) = Jmag + qQ, con Jmag=Sqrt[Ksq+q^2Q^2] *)
Jmag = Sqrt[Ksq + q^2 Q^2];
costhc = -q Q/Jmag;
sinthc2 = Simplify[1 - costhc^2];
Print["cos(theta_c) = ", costhc, ",  sin^2(theta_c) = ", sinthc2, "  (target: Ksq/Jmag^2)"];
Print["  Chequeo sin^2(theta_c) == Ksq/Jmag^2: ", Simplify[sinthc2 - Ksq/Jmag^2] === 0];

JcAligned = Jmag + q Q; (* J de HJ en el marco alineado *)
uThetaC = Simplify[(uExpr /. Jc -> JcAligned) /. thSym -> ArcCos[costhc]];
Print["u(theta_c) [marco alineado] = ", uThetaC, "   (target: Ksq/Jmag)"];
Print["  Chequeo u(theta_c) == Ksq/Jmag: ", Simplify[uThetaC - Ksq/Jmag] === 0];

ThetaAtThetaC = Simplify[Ksq - uThetaC^2/sinthc2];
Print["Theta(theta_c) = ", ThetaAtThetaC, "   (debe ser 0)"];
Print["  CHEQUEO Theta(theta_c)==0: ", Simplify[ThetaAtThetaC] === 0];

(* Theta'(theta) = 2u(qQ sin^2 + u cos)/sin^3 ; evaluar el corchete en theta_c *)
corchete = Simplify[q Q sinthc2 + uThetaC costhc];
Print["Corchete [qQ sin^2(theta_c) + u(theta_c)cos(theta_c)] = ", corchete, "   (debe ser 0)"];
Print["  CHEQUEO Theta'(theta_c)==0 (via el corchete): ", Simplify[corchete] === 0];

(* ---------- 6. Verificacion numerica del cono ---------- *)
Print["\n=== 6. Verificacion numerica: angulo entre rhat(tau) y J fijo es constante ==="];

Mnum = 1; Qnum = 0.4; \[Gamma]num = 0.02; mnum = 1; qnum = 0.3; Knum2 = 4.5;
JnumAligned = Sqrt[Knum2 + qnum^2 Qnum^2] + qnum Qnum; (* J en marco alineado con el eje z *)

Bnum[rv_] := 1 - 2 Mnum/rv + Qnum^2/rv^2 - \[Gamma]num rv;
BnumPrime[rv_] := 2 Mnum/rv^2 - 2 Qnum^2/rv^3 - \[Gamma]num;
phidotNum[rv_, thv_] := (JnumAligned - qnum Qnum (1 - Cos[thv]))/(rv^2 Sin[thv]^2);

(* Condicion inicial: theta(0) = theta_c exactamente (orbita esferica), thetadot(0)=0 *)
costhcNum = -qnum Qnum/Sqrt[Knum2 + qnum^2 Qnum^2];
thcNum = ArcCos[costhcNum];

eqsNum = {
   r''[\[Tau]] == -(1/2) BnumPrime[r[\[Tau]]] (mnum^2 + Knum2/r[\[Tau]]^2) + Bnum[r[\[Tau]]] Knum2/r[\[Tau]]^3,
   \[Theta]''[\[Tau]] == Sin[\[Theta][\[Tau]]] Cos[\[Theta][\[Tau]]] phidotNum[r[\[Tau]], \[Theta][\[Tau]]]^2 +
      qnum Qnum Sin[\[Theta][\[Tau]]] phidotNum[r[\[Tau]], \[Theta][\[Tau]]]/r[\[Tau]]^2 -
      2 r'[\[Tau]] \[Theta]'[\[Tau]]/r[\[Tau]],
   \[Phi]'[\[Tau]] == phidotNum[r[\[Tau]], \[Theta][\[Tau]]],
   r[0] == 6, r'[0] == 0, \[Theta][0] == thcNum, \[Theta]'[0] == 0, \[Phi][0] == 0
   };

solNum = NDSolve[eqsNum, {r, \[Theta], \[Phi]}, {\[Tau], 0, 40}, MaxSteps -> 100000];

thetaCheckPlot = Plot[Evaluate[(\[Theta][\[Tau]] - thcNum) /. solNum[[1]]], {\[Tau], 0, 40},
   PlotLabel -> "theta(tau) - theta_c  (debe ser ~0: orbita esferica exacta con thetadot(0)=0)",
   AxesLabel -> {"\[Tau]", "\[Theta]-\[Theta]c"}, ImageSize -> 500,
   PlotRange -> All];

Export["cono_theta_c_check.png", thetaCheckPlot];
Print["Figura exportada: cono_theta_c_check.png"];
Print["theta_c numerico = ", N[thcNum], " rad = ", N[thcNum 180/Pi], " grados"];

Print["\n=== FIN: todos los checkpoints booleanos de arriba deben leer True. ==="];
