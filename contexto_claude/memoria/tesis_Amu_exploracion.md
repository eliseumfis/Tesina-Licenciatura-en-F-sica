---
name: tesis_Amu_exploracion
description: Reinicio del tratamiento electromagnético (22-08-2026) tras reunión de asesores — exploración exhaustiva de todas las componentes posibles de A_mu, conclusión de que la única generalización es la solución diónica A_t(r)=-Q_e/r. Leer antes de retomar cualquier cálculo sobre el cuadripotencial o si el usuario menciona "diónico"/"carga eléctrica"/componentes de A_mu.
type: project
sources: [cowork-import]
imported_at: 2026-09-15T08:21:08Z
---

## Disparador (22-08-2026)
El usuario tuvo reunión con sus asesores de tesis. Le dijeron que el cuadripotencial
A_mu (hasta ahora solo A_phi = Q(1-cos theta), potencial de Dirac del monopolo
magnético puro, SIN A_t) "tiene más componentes", posiblemente con un 1/r, pero el
usuario no estaba seguro del detalle exacto de lo que se dijo. Pidió explorar TODAS las
posibilidades desde cero ("olvidando por el momento todo lo que llevamos avanzado").

## Qué se hizo
Se construyó, con derivación analítica completa desde primeros principios (simetría
estática + esféricamente simétrica del espacio-tiempo, ecuaciones de Maxwell/Bianchi),
un documento nuevo `fase_Amu_exploracion.tex/.pdf` (9 páginas) que:

1. Demuestra por un argumento de simetría (herencia de Killing vectors + inexistencia
   de campos vectoriales invariantes bajo SO(3) completo en S²) que el campo
   electromagnético estático y esféricamente simétrico más general posible tiene
   EXACTAMENTE dos piezas: F_tr=Q_e/r² (eléctrica, ley de Gauss) y F_θφ=Q_m sinθ
   (magnética, topológica/Bianchi). Ningún F_tθ,F_tφ,F_rθ,F_rφ es posible.
2. Concluye que el ÚNICO candidato físico para el "1/r" mencionado por los asesores es
   una componente A_t(r) = -Q_e/r, es decir: el agujero negro pasaría de ser
   puramente magnético a ser DIÓNICO (carga eléctrica Q_e Y magnética Q_m).
3. Ofrece una explicación alternativa no descartable: en gamma.pdf ec.(16) el
   potencial de Dirac se escribe como campo VECTORIAL FÍSICO (base ortonormal),
   A_φ̂=Q(1-cosθ)/(r sinθ), que SÍ tiene 1/r — pero la componente COVARIANTE que
   realmente entra en el Lagrangiano/HJ (coeficiente de dφ, ec.17/51 de gamma.pdf) es
   A_φ=Q(1-cosθ), SIN 1/r. Pudo ser esto lo que vieron los asesores, sin implicar
   carga eléctrica nueva.
4. Para el caso diónico (Q_e≠0): derivación completa y verificada numéricamente
   (script `verificacion_Amu_dionico.py`, numpy, precisión de máquina) de que:
   - B(r) NO cambia salvo reinterpretar Q²=Q_e²+Q_m² (invariancia de T^t_t bajo
     dualidad electromagnética, aunque F_μνF^μν no sea invariante — cancelación
     exacta verificada, tabla en el documento).
   - El vector de Poincaré 𝒥=L⃗-qQ_m r̂ sigue EXACTAMENTE conservado (la fuerza de
     Coulomb qQ_e/r² r̂ es central, torque nulo siempre) — TODO el bloque angular
     (Fases 4,5,7,8: cono θ_c, θ(γ), ausencia de precesión nodal) sobrevive sin
     cambio alguno.
   - Solo el sector radial (Fase 6) cambia: nuevo polinomio
     𝒫₅^diónico(r)=m²γr⁵+(E²-m²)r⁴+(2Eq Q_e+2m²M+γK²)r³-(m²Q²+K²-q²Q_e²)r²+2MK²r-K²Q²,
     que se reduce exactamente al 𝒫₅ original cuando Q_e→0 (checkpoint verificado).
5. Descarta explícitamente (con demostración, no por conveniencia) que exista una
   componente física A_r nueva (es pura gauge, y además prohibida por el argumento de
   simetría) o que la electrodinámica no lineal (NED, revisada en las refs. de Nam 2018
   y Bronnikov et al.) agregue componentes a A_mu — la NED solo cambiaría B(r), no A_mu.
6. Deja como pregunta abierta para los asesores cuál de las dos hipótesis (aclaración
   notacional del punto 3, vs. generalización real a diónico del punto 4) es la que
   señalaron, remarcando que en AMBOS casos nada del trabajo de las Fases 0-10 se pierde
   (el caso diónico contiene el caso actual como límite exacto Q_e→0).

## Entregables (2026-08-22)
`fase_Amu_exploracion.tex`/`.pdf` (raíz del repo / carpeta `fases/`),
`python/verificacion_Amu_dionico.py` (verificación numpy, ejecutado, todo a precisión
de máquina o ~1e-9 por diferencias finitas), `wolfram/wls/verificacion_Amu_dionico.wls`
(no ejecutado, sin wolframscript en este entorno, verificado por consistencia cruzada
con el .py — balance de paréntesis/corchetes/llaves chequeado programáticamente).

## Estado y próximo paso
Todo el trabajo de las Fases 0-10 sigue siendo válido en cualquiera de los dos
escenarios. Pendiente: que el usuario confirme con sus asesores cuál de las dos
hipótesis es la correcta. Si es la diónica, el trabajo pendiente es acotado: repetir
la Fase 6 (y su continuación hiperelíptica F_D^(4)) con 𝒫₅^diónico(r) en vez de 𝒫₅(r);
el resto de la tesis (incluyendo notebooks companion, figuras OFK/OSK, visualización
del cono de Poincaré) no requeriría cambios estructurales, solo quizás regenerarse con
Q_e≠0 si se desea mostrarlo explícitamente.
