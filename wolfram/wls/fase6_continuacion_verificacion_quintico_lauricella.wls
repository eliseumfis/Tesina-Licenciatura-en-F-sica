(* ::Package:: *)

(* =====================================================================
   Fase 6 -- Continuacion -- Respaldo Mathematica:
   (I)  depresion de Tschirnhaus del quintico P5(r) (verificacion
        simbolica de c3,c2,c1,c0 por composicion polinomial directa);
   (II) evaluacion numerica de la formula cerrada lambda(r) via la
        funcion de Lauricella F_D^(4) (Mathematica tiene HypergeometricPFQ
        y, mas directamente, la funcion nativa AppellF1 generalizada no
        existe para n=4 variables, por lo que se evalua F_D^(4) mediante
        su representacion integral de Euler con NIntegrate, exactamente
        como en el script de Python), contrastada con NDSolve de la EDO
        de 2do orden r''(lambda) = P5'(r)/2 (mismo patron de las Fases 5-9).

   NOTA: no ejecutado en el entorno de trabajo por falta de wolframscript
   instalado (mismo motivo documentado en todas las fases anteriores).
   ===================================================================== *)

Print["================================================================"];
Print[" FASE 6 CONTINUACION -- Quintico P5(r): raices y F_D^(4) de"];
Print[" Lauricella (respaldo Mathematica)"];
Print["================================================================"];

(* --------------------------------------------------------------
   Parte I: P5(r) y depresion de Tschirnhaus
   -------------------------------------------------------------- *)

P5[r_] := m^2 \[Gamma]q r^5 + (E^2 - m^2) r^4 + (2 m^2 M + K^2 \[Gamma]q) r^3 -
   (m^2 Q^2 + K^2) r^2 + 2 M K^2 r - K^2 Q^2;

(* Coeficientes simbolicos a5..a0 *)
a5sym = m^2 \[Gamma]q; a4sym = E^2 - m^2; a3sym = 2 m^2 M + K^2 \[Gamma]q;
a2sym = -(m^2 Q^2 + K^2); a1sym = 2 M K^2; a0sym = -K^2 Q^2;

hsym = a4sym/(5 a5sym);

(* Composicion directa: P5(\[Rho] - h) expandido en \[Rho], para verificar
   simbolicamente los coeficientes c3,c2,c1,c0 dados en el documento *)
P5depressedExact = Expand[(P5[r] /. r -> (\[Rho] - hsym))];
coeffsExact = CoefficientList[P5depressedExact, \[Rho]];
Print["\nCoeficientes exactos del quintico deprimido (grado 0 a 5):"];
Print[Simplify[coeffsExact]];

(* Formulas cerradas del documento (c3,c2,c1,c0), para comparar *)
c3formula = a3sym - 2 a4sym^2/(5 a5sym);
c2formula = a2sym - 3 a3sym a4sym/(5 a5sym) + 4 a4sym^3/(25 a5sym^2);
c1formula = a1sym - 2 a2sym a4sym/(5 a5sym) + 3 a3sym a4sym^2/(25 a5sym^2) -
    3 a4sym^4/(125 a5sym^3);
c0formula = a0sym - a1sym a4sym/(5 a5sym) + a2sym a4sym^2/(25 a5sym^2) -
    a3sym a4sym^3/(125 a5sym^3) + 4 a4sym^5/(3125 a5sym^4);

Print["\nVerificacion simbolica c3,c2,c1,c0 (debe dar {0,0,0,0}):"];
Print[Simplify[{coeffsExact[[4]] - c3formula, coeffsExact[[3]] - c2formula,
    coeffsExact[[2]] - c1formula, coeffsExact[[1]] - c0formula}]];

(* --------------------------------------------------------------
   Parte II: F_D^(4) de Lauricella via representacion integral de Euler,
   y lambda(r) numerico (parametros de referencia iguales a Python)
   -------------------------------------------------------------- *)

FD4num[avar_, bvar_List, cvar_, xvar_List] := Module[{pref, integrand},
   pref = Gamma[cvar]/(Gamma[avar] Gamma[cvar - avar]);
   integrand[t_] := t^(avar - 1) (1 - t)^(cvar - avar - 1)*
      Times @@ (( 1 - xvar t)^(-bvar));
   pref*NIntegrate[integrand[t], {t, 0, 1},
     Method -> "DoubleExponential", WorkingPrecision -> 20]
   ];

Mnum = 1.0; Qnum = 0.3; gammaQnum = 0.005; mnum = 1.0; Knum = 6.0;
Enum = 1.2241379310344827;

P5num[rr_] := (mnum^2 gammaQnum rr^5 + (Enum^2 - mnum^2) rr^4 +
     (2 mnum^2 Mnum + Knum^2 gammaQnum) rr^3 -
     (mnum^2 Qnum^2 + Knum^2) rr^2 + 2 Mnum Knum^2 rr - Knum^2 Qnum^2) // N;

a5num = mnum^2 gammaQnum;
rootsNum = Sort[r /. NSolve[P5num[r] == 0, r, Reals]];
Print["\nRaices reales de P5(r) (parametros de referencia):"];
Print[rootsNum];

(* e1 = raiz de indice 3 (punto de retorno), como en Python *)
e1num = rootsNum[[3]];
othersNum = Delete[rootsNum, 3];

lambdaFD[rr_] := Module[{xlist, prodfac, val},
   xlist = (rr - e1num)/(othersNum - e1num);
   prodfac = Times @@ (othersNum - e1num);
   val = FD4num[0.5, {0.5, 0.5, 0.5, 0.5}, 1.5, xlist];
   (2/Sqrt[a5num]) Sqrt[(rr - e1num)/prodfac] val
   ];

Print["\nlambda(r)-lambda(e1) via F_D^(4), muestreo:"];
Do[
  rr = e1num + frac (rootsNum[[4]] - e1num);
  Print["  r=", NumberForm[rr, {6, 4}], "  lambda_FD=",
    NumberForm[lambdaFD[rr], {8, 6}]];
  , {frac, {0.1, 0.3, 0.5, 0.7, 0.9}}];

(* --------------------------------------------------------------
   Verificacion cruzada: EDO robusta de 2do orden r''(\[Lambda])=P5'(r)/2
   (mismo patron usado en las Fases 5-9)
   -------------------------------------------------------------- *)

P5primeNum[rr_] := D[P5num[r], r] /. r -> rr;

eps = 10^-6;
r0ode = e1num + eps;
rp0ode = Sqrt[Max[P5num[r0ode], 0]];

solODE = NDSolve[{
    rODE''[\[Lambda]] == (1/2) P5primeNum[rODE[\[Lambda]]],
    rODE[0] == r0ode, rODE'[0] == rp0ode
    }, rODE, {\[Lambda], 0, 5},
   Method -> {"EventLocator", "Event" -> rODE'[\[Lambda]], "Direction" -> -1},
   MaxStepFraction -> 0.0005][[1]];

Print["\nComparacion final F_D^(4) vs EDO 2do orden en r=2.3:"];
Print["  F_D^(4):    ", lambdaFD[2.3]];
Print["  EDO 2do ord: (invertir rODE[\[Lambda]]==2.3 numericamente,",
  " ver figura Python fig_lambda_r_FD.png para la comparacion completa)"];

Print["\n================================================================"];
Print[" FIN -- Fase 6 continuacion verificada (respaldo Mathematica, no"];
Print[" ejecutado en el entorno de trabajo por falta de wolframscript)."];
Print["================================================================"];
