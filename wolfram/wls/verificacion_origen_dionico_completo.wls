(* ::Package:: *)

(* =====================================================================
   Respaldo Wolfram Mathematica -- Apendice C (version fusionada):
   "El agujero negro dionico: origen electrodinamico de Qe,Qm y el
   monopolo de Dirac".

   Convencion de signo usada (ver references/convenciones_notacion.md
   de la skill wolfram-backup-generator): A_t = -Qe/r, A_phi = -Qm*Cos[theta]
   (misma convencion que fase_Amu_exploracion.tex y el .wls previo
   verificacion_dirac.wls; NO la convencion A_t=+Qe/r usada en
   P3_radial_pura_dionico.nb -- no mezclar).

   Partes 1-4 (NUEVO en esta version fusionada): tensor de campo dionico,
   tensor energia-momento, y solucion completa de Einstein-Maxwell-Kiselev
   para B(r) -- verificado numerica/simbolicamente en Python (sympy) en
   verificacion_origen_dionico_completo.py ANTES de escribirse aqui
   (assert-driven: cada resultado clave tiene su assert en el script de
   Python; acá se reproduce el mismo calculo con las herramientas nativas
   de Mathematica, como chequeo cruzado independiente).

   Parte 5 (SIN CAMBIOS DE CONTENIDO respecto de la version anterior de
   este apendice, ya verificada): cuerda de Dirac, cuantizacion, momento
   angular del campo, Schwinger-Zwanziger.

   NO ejecutado en este entorno (no hay wolframscript disponible); revisado
   con scripts/check_wolfram_syntax.py (balance de parentesis/corchetes/llaves).
   ===================================================================== *)

Print[Style["PARTE 1: Tensor de campo dionico F_{mu nu}", Bold]];

(* Potencial de norma A_mu (ec. 2.15 de la tesina; ver nota de convencion arriba) *)
At[r_] := -Qe/r;
Aphi[theta_] := -Qm Cos[theta];

(* F_{rt} = d_r A_t ,  F_{theta phi} = d_theta A_phi *)
Frt = D[At[r], r];
Fthph = D[Aphi[theta], theta];
Print["F_rt = ", Frt, "   (esperado: Qe/r^2)"];
Print["F_thetaphi = ", Fthph, "   (esperado: Qm*Sin[theta])"];

(* Campos radiales en tetrada ortonormal, metrica general B(r) *)
Er = Frt;                         (* E_rhat = F_that,rhat = F_rt (factores de tetrada se cancelan) *)
Brad = Simplify[Fthph/(r^2 Sin[theta])];
Print["E_rhat = ", Er, "   (esperado Qe/r^2)"];
Print["B_rhat = ", Brad, "   (esperado Qm/r^2)"];

(* Flujo magnetico total a traves de una esfera de radio r *)
flujoB = Integrate[Integrate[Brad r^2 Sin[theta], {theta, 0, Pi}], {phi, 0, 2 Pi}];
Print["Flujo magnetico total = ", flujoB, "   (esperado 4*Pi*Qm =/= 0 => cuerda de Dirac inevitable, Parte 5)"];

Print[Style["PARTE 2: Tensor energia-momento electromagnetico", Bold]];

(* Metrica general estatica y esfericamente simetrica *)
coordsList = {t, r, theta, phi};
gDown = DiagonalMatrix[{-B[r], 1/B[r], r^2, r^2 Sin[theta]^2}];
gUp = Inverse[gDown];

(* F_{mu nu} completo (solo componentes (r,t) y (theta,phi) no nulas) *)
FF = SparseArray[{{2, 1} -> Frt, {1, 2} -> -Frt, {3, 4} -> Fthph, {4, 3} -> -Fthph}, {4, 4}];
FFdense = Normal[FF];

FFup = Table[Sum[gUp[[i, a]] gUp[[j, b]] FFdense[[a, b]], {a, 4}, {b, 4}], {i, 4}, {j, 4}];
F2invariant = Simplify[Sum[FFdense[[i, j]] FFup[[i, j]], {i, 4}, {j, 4}]];
Print["F_{mu nu}F^{mu nu} = ", F2invariant, "   (esperado 2(Qm^2-Qe^2)/r^4)"];

TemDown = Table[
   Simplify[(1/(4 Pi)) (Sum[FFdense[[i, a]] gUp[[a, b]] FFdense[[j, b]], {a, 4}, {b, 4}]
       - (1/4) gDown[[i, j]] F2invariant)],
   {i, 4}, {j, 4}];
TemMixed = Simplify[gUp.TemDown];

Print["T^EM_t^t = ", TemMixed[[1, 1]], "   (esperado -(Qe^2+Qm^2)/(8 Pi r^4))"];
Print["T^EM_r^r = ", TemMixed[[2, 2]]];
Print["T^EM_theta^theta = ", TemMixed[[3, 3]], "   (esperado +(Qe^2+Qm^2)/(8 Pi r^4))"];
Print["T^EM_phi^phi = ", TemMixed[[4, 4]]];
Print["Traza T^EM = ", Simplify[Sum[TemMixed[[i, i]], {i, 4}]], "   (esperado 0)"];

Print[Style["PARTE 3: Ecuaciones de Einstein-Maxwell-Kiselev -- derivacion de B(r)", Bold]];

(* Simbolos de Christoffel y tensor de Einstein via calculo directo (sin paquetes de GR) *)
christoffel[g_, ginv_, coords_] := Module[{n = Length[coords], Gam},
   Gam = Table[
     Simplify[(1/2) Sum[ginv[[a, d]] (D[g[[d, b]], coords[[c]]] + D[g[[d, c]], coords[[b]]] - D[g[[b, c]], coords[[d]]]), {d, n}]],
     {a, n}, {b, n}, {c, n}];
   Gam];

ricciTensor[Gam_, coords_] := Module[{n = Length[coords], Ric},
   Ric = Table[
     Simplify[Sum[D[Gam[[a, b, d]], coords[[a]]] - D[Gam[[a, b, a]], coords[[d]]]
         + Sum[Gam[[a, a, c]] Gam[[c, b, d]] - Gam[[a, d, c]] Gam[[c, b, a]], {c, n}], {a, n}]],
     {b, n}, {d, n}];
   Ric];

GamSym = christoffel[gDown, gUp, coordsList];
RicSym = ricciTensor[GamSym, coordsList];
Rscalar = Simplify[Sum[gUp[[i, j]] RicSym[[i, j]], {i, 4}, {j, 4}]];
EinsteinDown = Simplify[RicSym - (1/2) gDown Rscalar];
EinsteinMixed = Simplify[gUp.EinsteinDown];

Gtt = Simplify[EinsteinMixed[[1, 1]]];
Gthth = Simplify[EinsteinMixed[[3, 3]]];
Print["G^t_t (Christoffel directo, B(r) generico) = ", Gtt];
Print["G^theta_theta (Christoffel directo)        = ", Gthth];

(* Chequeo de libro: Reissner-Nordstrom puro, B(r)=1-2M/r+Qe^2/r^2 => G^t_t=-Qe^2/r^4 *)
RNcheck = Simplify[(Gtt /. {B[r] -> 1 - 2 M/r + Qe^2/r^2,
      Derivative[1][B][r] -> D[1 - 2 M/r + Qe^2/r^2, r]}) + Qe^2/r^4];
Print["Chequeo de libro (RN puro): G^t_t + Qe^2/r^4 = ", RNcheck, "   (debe ser 0)"];

(* Ansatz de quintaesencia de Kiselev, normalizacion propia Gamma (ver nota
   de convencion en el .tex: Kiselev usa 4*Pi*G=1, aqui 8*Pi*G=1 estandar) *)
rhoQ[wq_] := -(3/2) wq Gam0 / r^(3(wq + 1));

TEMtt = -(Qe^2 + Qm^2)/(8 Pi r^4);
fuente[wq_] := TEMtt + rhoQ[wq];

(* (r*B'+B-1)/r^2 = 8*Pi*fuente  <=>  (r*B)' = 1+8*Pi*r^2*fuente ;
   se integra con w_q generico y se particulariza despues *)
uPrime[wq_] := 1 + 8 Pi r^2 fuente[wq];
uGeneral[wq_] := Integrate[uPrime[wq], r] + C1;
Bgeneral[wq_] := Simplify[uGeneral[wq]/r];

Bwq = Simplify[Bgeneral[-2/3]];
Print["B(r) con w_q=-2/3 (constantes C1, Gam0 libres) = ", Bwq];

targetB = 1 - 2 M/r + (Qe^2 + Qm^2)/r^2 - gamma r;
solConsts = Solve[Bwq == targetB, {C1, Gam0}];
Print["Sistema resuelto (C1, Gam0): ", solConsts];
Print["  => C1 debe ser -2M (masa ADM); Gam0 = -gamma/(4 Pi) (conversion de unidades, ver nota en el .tex)"];

BFinal = Simplify[Bwq /. solConsts[[1]]];
Print["B(r) final = ", BFinal, "   (debe coincidir con targetB)"];
Print["Diferencia con B(r) objetivo de la tesina = ", Simplify[BFinal - targetB], "   (esperado 0)"];

Print[Style["PARTE 4: Consistencia de la ecuacion angular (theta-theta)", Bold]];

GththOnSol = Simplify[
   D[targetB, r, r]/2 + D[targetB, r]/r
   ];
wqVal = -2/3;
rhoQfinal = -gamma/(4 Pi r);
TEMthth = (Qe^2 + Qm^2)/(8 Pi r^4);
TquintThth = Simplify[-(1/2) rhoQfinal (3 wqVal + 1)];
rhsAngular = Simplify[8 Pi (TEMthth + TquintThth)];
Print["G^theta_theta[B(r) solucion] = ", GththOnSol];
Print["8*Pi*(T^EM_theta^theta+T^quint_theta^theta) = ", rhsAngular];
Print["Diferencia = ", Simplify[GththOnSol - rhsAngular], "   (esperado 0: ecuacion angular se satisface automaticamente)"];

Print[Style["Chequeo numerico final (parametros de referencia de la tesina)", Bold]];
numCheck = targetB /. {M -> 1, Qe -> 0.48, Qm -> 0.64, gamma -> 0.05, r -> 3};
Print["B(r=3) con M=1,Qe=0.48,Qm=0.64,gamma=0.05 -> ", numCheck, "   (esperado 0.254444...)"];

(* =====================================================================
   PARTE 5 -- sin cambios respecto de la version anterior de este
   apendice (ya verificada en verificacion_dirac.py / verificacion_dirac.wls):
   cuerda de Dirac, cuantizacion, momento angular del campo, y el caso
   dionico completo (Schwinger-Zwanziger).
   ===================================================================== *)

Print[Style["PARTE 5: Cuerda de Dirac, cuantizacion, momento angular del campo", Bold]];

(* 5.1. Potencial global simetrico de la tesina: A_phi = -g*Cos[theta], g=Qm *)
AphiMono[theta_] := -g Cos[theta];
BrFromA[Aph_, theta_, r_] := D[Aph[theta], theta]/(r^2 Sin[theta]);

Print["B_r desde A_phi=-g*Cos[theta]: ", Simplify[BrFromA[AphiMono, theta, r]], "   (esperado g/r^2)"];

(* 5.2. Dos cartas "buenas" de Wu-Yang (relacionadas por corrimiento constante) *)
Aphi1[theta_] := g (1 - Cos[theta]);   (* regular en theta=0 *)
Aphi2[theta_] := -g (1 + Cos[theta]);  (* regular en theta=Pi *)

Print["B_r carta 1 (polo norte): ", Simplify[BrFromA[Aphi1, theta, r]]];
Print["B_r carta 2 (polo sur):   ", Simplify[BrFromA[Aphi2, theta, r]]];
Print["Promedio - Aphi = ", Simplify[(Aphi1[theta] + Aphi2[theta])/2 - AphiMono[theta]], "   (esperado 0)"];
Print["Aphi1 - Aphi = ", Simplify[Aphi1[theta] - AphiMono[theta]], "   (esperado +g)"];
Print["Aphi2 - Aphi = ", Simplify[Aphi2[theta] - AphiMono[theta]], "   (esperado -g)"];

diffCuerda = Simplify[Aphi1[theta] - Aphi2[theta]];
Print["Aphi1 - Aphi2 = ", diffCuerda, "   (esperado 2g, independiente de theta)"];

(* 5.3. Cuantizacion de Dirac desde la fase de Aharonov-Bohm *)
alphaPhase = (q/(hbar c)) diffCuerda 2 Pi;
Print["Fase alpha = ", alphaPhase, "   (imponer alpha = 2*Pi*n)"];
Print["=> condicion de Dirac: q*g = n*hbar*c/2"];

(* 5.4. Momento angular del campo carga-monopolo (chequeo numerico) *)
fieldAngMomentumZ[qval_?NumericQ, gval_?NumericQ, dval_?NumericQ] :=
  Module[{integrand, Lz},
   integrand[rr_, th_] := Module[{x, z, dx, dz, rq, Ex, Ez, Bx, Bz, Sy},
     x = rr Sin[th]; z = rr Cos[th];
     dx = x; dz = z - dval;
     rq = Max[Sqrt[dx^2 + dz^2], 10^-9];
     Ex = qval dx/rq^3; Ez = qval dz/rq^3;
     Bx = gval x/rr^3; Bz = gval z/rr^3;
     Sy = Ez Bx - Ex Bz;
     x Sy rr^2 Sin[th]
     ];
   Lz = (2 Pi/(4 Pi)) NIntegrate[integrand[rr, th],
     {rr, 10^-3, 200}, {th, 10^-3, Pi - 10^-3},
     Method -> "AdaptiveMonteCarlo", MaxPoints -> 200000];
   Lz];
Print["[chequeo numerico] L_z/(q g) para (q,g,d)=(1,1,1): ",
  N[fieldAngMomentumZ[1., 1., 1.]/(1. 1.)], "   (esperado ~ -1)"];

(* 5.5. Schwinger-Zwanziger diadico: Qe se cancela *)
SZcond[q1_, g1_, q2_, g2_] := q1 g2 - q2 g1;
Print["SZ(particula=(q,0), agujero negro=(Qe,Qm)) = ",
  Simplify[SZcond[q, 0, Qe, Qm]], "   (esperado -q*Qm, independiente de Qe)"];

Print[Style["Fin de la verificacion (Partes 1-5). Ver verificacion_origen_dionico_completo.py \
para el respaldo simbolico/numerico independiente en sympy que precedio a este script.", Italic]];
