---
name: tesis_parametros_defecto
description: Parámetros numéricos fijados por el usuario (24-08-2026) para TODOS los gráficos de la tesina en adelante. Leer antes de generar cualquier figura o notebook Mathematica nuevo.
type: feedback
sources: [cowork-import]
imported_at: 2026-09-15T08:21:08Z
---

## Regla
Para todos los gráficos de la tesina (Python o Mathematica), usar por
defecto: m=1, M=1, q=0.5, gamma=0.05, Q=0.8, Qe=0.48, Qm=0.64 (chequeo:
Qe^2+Qm^2 = 0.2304+0.4096 = 0.64 = 0.8^2 = Q^2, consistente).

Why: el usuario lo pidió explícitamente ("Quiero que para todos mis
gráficos siempre uses...") al pedir el gráfico de V+(r) del potencial
efectivo radial (24-08-2026), en vez de tener que repetir los valores en
cada pedido.

How to apply: usar estos valores como default en cualquier script Python
o notebook Mathematica nuevo que grafique algo de la tesina, salvo que el
usuario pida explícitamente otros valores para un gráfico puntual. Con
estos valores los horizontes son r_-=0.397391, r_+=1.810343,
r_++=17.792266 (mismos que ya se usaban en las figuras OFK/OSK previas,
que usaban M=1,Q=0.8,gamma=0.05).

## Primer uso: V+(r), caída radial pura (K=0)
Con estos parámetros y K=0 (caída radial pura), V+(r)=qQe/r+Sqrt[B(r)]
tiene una barrera (máximo local) en r_barrier≈5.416879,
V_barrier≈0.662166 (calculado numéricamente resolviendo dV+/dr=0, ver
`Vplus_radial_pura_mathematica.nb` Sec.3 y `V_efectivo_radial_pura_dionico.py`).
Se entregó `fig_Vplus_radial_pura.png` (familia de energías E=0.30, 0.45,
0.60, 0.999·V_barrier, 0.75, mostrando rebote sub-barrera y caída
super-barrera) + respaldo Mathematica (derivación desde la condición de
punto de retorno rdot=0, horizontes vía Cardano, ecuación crítica de la
barrera, checkpoint cruzado contra las raíces de P3(r) — ver
[[tesis_P3_radial_pura]]) + script Python. Usa la convención A_t=+Qe/r ya
establecida en `P3_radial_pura_dionico.nb` (V+(r)=qQe/r+... es consistente
con esa convención, no con la de fase_Amu_exploracion que usa A_t=-Qe/r).

Archivos en el repo: `posibles ploteos/fig_Vplus_radial_pura.png`,
`wolfram/Vplus_radial_pura_mathematica.nb`,
`python/V_efectivo_radial_pura_dionico.py`.

## Segundo uso: "¿si tomo el cuadrado, cambia el gráfico?" (24-08-2026)
El usuario preguntó qué pasa si se eleva al cuadrado la condición de punto
de retorno en vez de graficar V+(r) directamente. Se comparó explícitamente
E=V+(r) (curva + rectas horizontales) contra (E-qQe/r)^2=B(r) (curva B(r)
fija + una familia de curvas (E-qQe/r)^2, una por energía, ya NO
horizontales por el término qQe/r). Verificado numéricamente: los radios de
retorno son EXACTAMENTE los mismos en ambas formas (coinciden a >10
decimales) porque V+(r) es siempre no negativo en el dominio físico, así
que elevar al cuadrado es una transformación inyectiva ahí — la física no
cambia, sólo cambia la forma visual de la comparación (de "curva vs rectas
horizontales" a "dos curvas que se cruzan"). Esta forma al cuadrado es
literalmente rdot^2(r)=(E-qQe/r)^2-B(r), que dividido por r^2 (tras
multiplicar por r^4) es el mismo P3(r) ya usado en
`P3_radial_pura_dionico.nb` — así que "tomar el cuadrado" es volver a la
formulación polinomial original. Entregado `fig_Vplus_vs_cuadrado.png`
(panel doble comparativo) + `python/V_efectivo_radial_pura_al_cuadrado.py`.
