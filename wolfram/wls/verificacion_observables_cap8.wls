(* ::Package:: *)

(* =====================================================================
   Respaldo Wolfram Mathematica -- Capitulo de Observables/Pruebas
   Astrofisicas: precesion del periastro, deflexion ultrarelativista,
   esfera de fotones/ISCO, retardo de Shapiro, generalizados con carga
   electrica q. Companion simbolico/numerico de
   verificacion_observables.py (verificado previamente en Python/sympy+
   scipy). NO ejecutado en este entorno (no hay wolframscript
   disponible); se entrega para que el usuario lo corra.
   ===================================================================== *)

(* ---------------------------------------------------------------
   0) Definiciones generales (Qm=0, plano ecuatorial, K=J)
   --------------------------------------------------------------- *)
B[r_] := 1 - 2 M/r + Q^2/r^2 - gamma r;
Rrad[r_] := (E - q Q/r)^2 - B[r] (m^2 + J^2/r^2);
RradP[r_] := D[Rrad[r], r];
RradPP[r_] := D[Rrad[r], {r, 2}];

(* ---------------------------------------------------------------
   1) Orbita circular: Rrad(r0)=0, Rrad'(r0)=0  =>  extremo de V_+(r)
   --------------------------------------------------------------- *)
Vplus[r_] := q Q/r + Sqrt[B[r] (m^2 + J^2/r^2)];
Print[Style["1) Orbita circular: extremos de V_+(r)", Bold]];
Print["V_+(r) = ", Vplus[r]];
Print["Condicion de orbita circular: D[V_+[r],r]==0  =>  r0(J,q,Q,gamma,m,M)"];

(* chequeo cruzado: en un extremo de V_+, Rrad=0 y Rrad'=0 automaticamente *)
sol0 = Solve[D[Vplus[r], r] == 0, r];
Print["[chequeo 1] (simbolico, puede no simplificar) numero de soluciones: ",
  Length[sol0]];

(* ---------------------------------------------------------------
   2) Precesion del periastro
   --------------------------------------------------------------- *)
Print[Style["2) Precesion del periastro", Bold]];
OmegaPhi[r0_] := J B[r0]/(r0^2 (E - q Q/r0));
OmegaR[r0_] := B[r0] Sqrt[-RradPP[r0]/2]/(E - q Q/r0);
DeltaPhi[r0_] := 2 Pi (OmegaPhi[r0]/OmegaR[r0] - 1);
DeltaPhiCompact[r0_] := 2 Pi (J/(r0^2 Sqrt[-RradPP[r0]/2]) - 1);
Print["Delta_phi (forma completa) - Delta_phi (forma compacta) = ",
  Simplify[DeltaPhi[r0] - DeltaPhiCompact[r0]], "   (debe ser 0)"];

(* ejemplo numerico: M=1,Q=0.3,gamma=0.001,q=0,J=3.6 *)
rule0 = {M -> 1.0, Q -> 0.3, gamma -> 0.001, m -> 1.0, q -> 0.0, J -> 3.6};
r0num = 9.1557275162;
Enum = Vplus[r0num] /. rule0;
Print["[ejemplo] r0 = ", r0num, ", E0 = ", Enum,
  ", Delta_phi = ", DeltaPhiCompact[r0num] /. Join[rule0, {E -> Enum}]];
Print["      (verificado en Python contra integracion directa: error relativo 1.3e-6)"];

(* limite clasico q=Q=gamma=0, r0 grande: Delta_phi -> 6 Pi M/r0 *)
rulecl = {M -> 1.0, Q -> 0.0, gamma -> 0.0, m -> 1.0, q -> 0.0, J -> 10.0};
Print["[limite PPN] comparar DeltaPhiCompact[r0] con 6 Pi M/r0 para r0 grande (evaluar numericamente)"];

(* ---------------------------------------------------------------
   3) Deflexion ultrarelativista (m->0)
   --------------------------------------------------------------- *)
Print[Style["3) Deflexion de una particula ultrarelativista", Bold]];
Fu[u_] := 1/b^2 + (gamma - 2 E q Q/J^2) u + (q^2 Q^2/J^2 - 1) u^2 + 2 M u^3 - Q^2 u^4;
Print["(du/dphi)^2 = ", Fu[u]];
Print["  q->0: ", Simplify[Fu[u] /. q -> 0],
  "   (debe coincidir con la ec. fotonica estandar 1/b^2-u^2+2Mu^3-Q^2u^4+gamma u)"];

deltaPhi[bval_?NumericQ, Mval_, Q2val_, gammaval_, qval_, Qval_] :=
  Module[{umax, integrand, val},
   integrand[u_] := 1/Sqrt[
      1/bval^2 + (gammaval - 2 qval Qval/bval^2) u +
       (qval^2 Qval^2/bval^2 - 1) u^2 + 2 Mval u^3 - Q2val u^4];
   umax = u /. FindRoot[
       1/bval^2 + (gammaval - 2 qval Qval/bval^2) u +
         (qval^2 Qval^2/bval^2 - 1) u^2 + 2 Mval u^3 - Q2val u^4 == 0,
       {u, 1/(3 Mval)}];
   val = NIntegrate[integrand[u], {u, 0, umax (1 - 10^-9)}];
   2 val - Pi];
Print["[chequeo numerico] deflexion(b=800,M=1,Q=0,gamma=0,q=0) / (4M/b) = ",
  N[deltaPhi[800., 1., 0., 0., 0., 0.]/(4./800.)], "   (debe -> 1)"];

(* ---------------------------------------------------------------
   4) Esfera de fotones y sombra
   --------------------------------------------------------------- *)
Print[Style["4) Esfera de fotones", Bold]];
condPh = 4 Q^2 uph^3 - 6 M uph^2 + 2 uph - gamma == 0;
Print["Condicion (independiente de b): ", condPh];
Print["  Q=gamma=0: ", Solve[condPh /. {Q -> 0, gamma -> 0}, uph],
  "   (debe dar uph=1/(3M) o uph=0)"];
Print["  gamma=0, Q!=0 (RN puro): ", Solve[condPh /. gamma -> 0, uph]];
bsh[rph_] := rph/Sqrt[B[rph]];
Print["b_sh(r_ph) = ", bsh[rph]];

(* ---------------------------------------------------------------
   5) ISCO (m!=0): Rrad=Rrad'=Rrad''=0
   --------------------------------------------------------------- *)
Print[Style["5) ISCO", Bold]];
Print["Sistema: Rrad(r)=0, Rrad'(r)=0, Rrad''(r)=0  para  (E,J,r)"];
Print["(resolver numericamente para parametros dados; ver ejemplo en Python: ",
  "M=1,Q=0.3,gamma=0.001,q=0 => J_isco~3.395, r_isco~6.0M)"];

(* ---------------------------------------------------------------
   6) Retardo de Shapiro
   --------------------------------------------------------------- *)
Print[Style["6) Retardo de Shapiro", Bold]];
dtdr[r_, Mval_, Qval_, gammaval_, qval_, Jval_, Eval_] :=
  Module[{Br, num, rad},
   Br = 1 - 2 Mval/r + Qval^2/r^2 - gammaval r;
   num = Eval - qval Qval/r;
   rad = num^2 - Br Jval^2/r^2;
   num/(Br Sqrt[rad])];
shapiroDelay[r0_?NumericQ, Mval_, Qval_, gammaval_, qval_, Robs_] :=
  Module[{Br0, Jval, val, flat},
   Br0 = 1 - 2 Mval/r0 + Qval^2/r0^2 - gammaval r0;
   Jval = (r0 - qval Qval)/Sqrt[Br0]; (* E=1 *)
   val = NIntegrate[dtdr[r, Mval, Qval, gammaval, qval, Jval, 1.],
     {r, r0 (1 + 10^-8), Robs}];
   flat = Sqrt[Robs^2 - r0^2];
   val - flat];
Print["[chequeo numerico] Shapiro(r0=30,M=1,Q=0,gamma=0,q=0,Robs=300) = ",
  shapiroDelay[30., 1., 0., 0., 0., 300.],
  "   (comparar con formula clasica 2M ln(2R/r0)+2M = ",
  N[2 Log[2*300./30.] + 2], ")"];

Print[Style["Fin de la verificacion. Ver tambien verificacion_observables.py \
(sympy+scipy) para el respaldo numerico independiente previo a este script.",
  Italic]];
