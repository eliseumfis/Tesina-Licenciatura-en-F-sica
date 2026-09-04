(* ::Package:: *)

(* =====================================================================
   Fase 8 -- Verificacion simbolica de las frecuencias epiciclicas y del
   checkpoint de Schwarzschild para la precesion del perihelio.
   ===================================================================== *)

Print["================================================================"];
Print[" FASE 8 -- Verificacion: Omega_phi, Omega_r, checkpoint Schwarzschild"];
Print["================================================================"];

Bfun[r_] := 1 - 2 M/r + Q^2/r^2 - \[Gamma] r;

Veff[r_] := m^2 Bfun[r] + J^2/r^2 Bfun[r];

VeffP = D[Veff[r], r] // Simplify;
VeffPP = D[Veff[r], r, r] // Simplify;

Print["\nVeff'(r) = ", VeffP];
Print["\nVeff''(r) = ", VeffPP];

(* Condicion de orbita circular: Veff'(r0)=0 => J^2 en funcion de r0 *)
J2sol = Solve[VeffP == 0, J^2][[1, 1, 2]] // Simplify;
Print["\nJ^2 (condicion circular) = ", J2sol];

target = m^2 r^3 D[Bfun[r], r]/(2 Bfun[r] - r D[Bfun[r], r]);
Print["Coincide con la formula del documento (debe ser 0): ", Simplify[J2sol - target]];

VeffPPonJ2 = VeffPP /. J^2 -> J2sol // Simplify;
Print["\nVeff''(r0) con J^2 sustituido = ", VeffPPonJ2];

(* --------------------------------------------------------------
   Checkpoint Schwarzschild: Q=gamma=0
   -------------------------------------------------------------- *)
Print["\n--- Checkpoint Schwarzschild (Q=0,gamma=0,m=1) ---"];
J2schw = J2sol /. {Q -> 0, \[Gamma] -> 0} // Simplify;
Print["J^2|_{Schw} = ", J2schw, "   (objetivo: M r^2/(r-3M))"];
Print["Coincide? ", Simplify[J2schw - M r^2/(r - 3 M)] == 0];

OmegaPhiSq = J2sol Bfun[r]^2/(r^4 (m^2 Bfun[r] + J2sol/r^2 Bfun[r])) /. m -> 1 // Simplify;
(* Omega_phi^2 = J^2 B(r)^2 / (E^2 r^4), con E^2=B(r)(m^2+J^2/r^2) *)
OmegaPhiSqSchw = OmegaPhiSq /. {Q -> 0, \[Gamma] -> 0} // Simplify;
Print["\nOmega_phi^2|_{Schw} = ", OmegaPhiSqSchw, "   (objetivo: M/r^3)"];
Print["Coincide? ", Simplify[OmegaPhiSqSchw - M/r^3] == 0];

E2schw = (Bfun[r] (1 + J2schw/r^2)) /. {Q -> 0, \[Gamma] -> 0} // Simplify;
OmegaRSqSchw = (Bfun[r]^2/E2schw) (VeffPPonJ2/2) /. {Q -> 0, \[Gamma] -> 0, m -> 1} // Simplify;
Print["\nOmega_r^2|_{Schw} = ", OmegaRSqSchw];
targetOmegaR = (M/r^3)(1 - 6 M/r) // Simplify;
Print["Objetivo Omega_phi^2 (1-6M/r) = ", targetOmegaR];
Print["Coincide? ", Simplify[OmegaRSqSchw - targetOmegaR] == 0];

(* --------------------------------------------------------------
   Limite de campo debil: Delta_peri -> 6 pi M / r
   -------------------------------------------------------------- *)
Print["\n--- Limite de campo debil ---"];
DeltaPeri = 2 Pi (Sqrt[OmegaPhiSqSchw/OmegaRSqSchw] - 1) // Simplify;
Print["Delta_peri(r) = ", DeltaPeri];
seriesDelta = Series[DeltaPeri, {r, Infinity, 1}] // Normal // Simplify;
Print["Serie para r grande: ", seriesDelta];
Print["Coincide con 6 Pi M/r a orden dominante? ",
  Simplify[Limit[DeltaPeri/(6 Pi M/r), r -> Infinity] - 1] == 0];

Print["\n================================================================"];
Print[" FIN -- Fase 8 verificada."];
Print["================================================================"];
