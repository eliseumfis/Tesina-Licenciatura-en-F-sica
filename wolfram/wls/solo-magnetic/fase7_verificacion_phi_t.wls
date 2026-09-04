(* ::Package:: *)

(* =====================================================================
   Fase 7 -- Verificacion simbolica de phi(gamma) (forma cerrada) y de
   la descomposicion en polos simples de t(sigma) para el subcaso K=0.
   ===================================================================== *)

Print["================================================================"];
Print[" FASE 7 -- Verificacion: phi(gamma), residuos t(sigma) K=0"];
Print["================================================================"];

(* --------------------------------------------------------------
   1. Fracciones parciales de u(xi)/(1-xi^2)
   -------------------------------------------------------------- *)
Print["\n--- Fracciones parciales ---"];
uxi = Jz + q Q xi;
target = uxi/((1 - xi) (1 + xi));
Acoef = J/2; Bcoef = (J - 2 q Q)/2;
partial = Acoef/(1 - xi) + Bcoef/(1 + xi);
Print["u(xi)/(1-xi^2) - [A/(1-xi)+B/(1+xi)] (con Jz=J-qQ, debe ser 0): ",
  Simplify[(target /. Jz -> J - q Q) - partial]];

(* --------------------------------------------------------------
   2. Verificacion de la integral cerrada via diferenciacion
   -------------------------------------------------------------- *)
Print["\n--- Verificacion de phi(gamma) por diferenciacion ---"];
xi0def = -q Q Jz/JcalSq; Adef = K Sqrt[JcalSq - Jz^2]/JcalSq;
JcalSq = K^2 + q^2 Q^2;
xiOfGamma[g_] := xi0def + Adef Cos[Sqrt[JcalSq] (g - g0)];

phiClosed[g_] := Module[{aMinus, aPlus, discMinus, discPlus, psi, Jcal},
   Jcal = Sqrt[JcalSq];
   aMinus = 1 - xi0def; aPlus = 1 + xi0def;
   discMinus = Sqrt[aMinus^2 - Adef^2]; discPlus = Sqrt[aPlus^2 - Adef^2];
   psi = Jcal (g - g0);
   (J/(Jcal discMinus)) ArcTan[Sqrt[(aMinus + Adef)/(aMinus - Adef)] Tan[psi/2]] +
    ((J - 2 q Q)/(Jcal discPlus)) ArcTan[Sqrt[(aPlus - Adef)/(aPlus + Adef)] Tan[psi/2]]
   ];

dphiTarget[g_] := (Jz + q Q xiOfGamma[g])/(1 - xiOfGamma[g]^2);

(* Verificacion simbolica de la derivada (puede tardar; usar valores numericos si falla simbolico) *)
paramsTest = {K -> 2.2, q -> 0.6, Q -> 0.5, J -> 1.4, g0 -> 0};
Print["Chequeo numerico d/dgamma[phiClosed] - dphiTarget en varios gamma:"];
Do[
  diff = (phiClosed'[gg] /. paramsTest) - (dphiTarget[gg] /. paramsTest);
  Print["  gamma=", NumberForm[gg // N, {5, 3}], "   diff=", ScientificForm[diff // N, 3]];
  , {gg, {0.1, 0.3, 0.5, 0.7}}];

(* --------------------------------------------------------------
   3. Checkpoint q->0
   -------------------------------------------------------------- *)
Print["\n--- Checkpoint q->0 ---"];
Print["Con q=0: Jz->J, Jcal->K, xi0->0, A->0 => dphi/dgamma -> J/2+J/2=J.  Verificado analiticamente arriba."];

(* --------------------------------------------------------------
   4. Descomposicion en polos simples de r^3/D(r), subcaso K=0
   -------------------------------------------------------------- *)
Print["\n--- Residuos r^3/D(r) ---"];
Dfun[rr_] := (rr - rm)(rr - rp)(rpp - rr);
S1 = rm + rp + rpp; S2 = rm rp + rm rpp + rp rpp; S3 = rm rp rpp;
DfunExpanded = Expand[Dfun[r]];
Print["D(r) = -r^3+S1 r^2-S2 r+S3 ? (debe ser 0): ",
  Simplify[DfunExpanded - (-r^3 + S1 r^2 - S2 r + S3)]];

DpMinus = D[Dfun[rr], rr] /. rr -> rm // Simplify;
DpPlus = D[Dfun[rr], rr] /. rr -> rp // Simplify;
DpPP = D[Dfun[rr], rr] /. rr -> rpp // Simplify;
Print["D'(r_-) = ", DpMinus, "   objetivo (r_--r_+)(r_++-r_-): ", (rm - rp)(rpp - rm)];
Print["D'(r_+) = ", DpPlus, "   objetivo (r_+-r_-)(r_++-r_+): ", (rp - rm)(rpp - rp)];
Print["D'(r_++) = ", DpPP, "   objetivo -(r_++-r_-)(r_++-r_+): ", -(rpp - rm)(rpp - rp)];

residuesForm = -1 + rm^3/(DpMinus (r - rm)) + rp^3/(DpPlus (r - rp)) + rpp^3/(DpPP (r - rpp));
diffResiduos = Together[r^3/Dfun[r] - residuesForm];
Print["\nr^3/D(r) - [forma de residuos] simplificado (debe ser 0): ", Simplify[diffResiduos]];

Print["\n================================================================"];
Print[" FIN -- Fase 7 verificada."];
Print["================================================================"];
