---
name: tesis_capitulo6_figuras
description: Entrega de 4 figuras verificadas para el Capítulo 6 (Movimiento azimutal φ y temporal t, ecs. 6.1-6.52), notebook Mathematica y guía de integración PDF (28-08-2026). Leer antes de retomar el capítulo 6 o el capítulo 7 (movimiento radial, funciones de Lauricella).
type: project
sources: [cowork-import]
imported_at: 2026-09-15T08:21:08Z
---

## Qué se pidió (28-08-2026)
Tras "dame ideas para el capitulo 6 ahora" (con el PDF actualizado
`Tesina_Mauro_Jelvez_9.pdf`, 71 páginas) se propusieron 4 ideas de figura
ligadas a ecuaciones concretas del capítulo 6, y luego "haz todos los
graficos posibles" pidió construirlas todas, siguiendo el mismo patrón de
entrega ya usado en los capítulos 4 y 5 (Python verificado + notebook
Mathematica + guía LaTeX/PDF).

## Contenido del capítulo 6 (para referencia)
§6.1 Movimiento azimutal: dφ/dλ=csc²θ[J+qQm cosθ] (ec. 6.1), resuelto en
forma cerrada vía fracciones parciales en ξ=cosθ y la fórmula estándar de
Gradshteyn-Ryzhik (ecs. 6.9-6.14). §6.2 Movimiento temporal: dt/dλ=(Er²-qQe r)/B(r)
(ec. 6.15), con B(r) factorizado en los tres horizontes (ec. 6.16), da
dt/dλ=𝒩(r)/𝒟(r) (ec. 6.17-6.18) racional en r sola. La solución completa
t(r) requiere dividir 𝒩/𝒟 en fracciones parciales (ec. 6.19-6.40) MÁS
funciones de Lauricella F_D del capítulo 7 (ecs. 6.41-6.52) para la parte
que integra sobre el movimiento radial completo — eso pertenece al
capítulo 7, no se intentó replicar aquí.

## Las 4 figuras entregadas (`/home/claude/tesina/plots/`)
1. `plot_phi_lambda_cerrada_vs_numerica.py` — verifica la forma cerrada
   (ecs. 6.9-6.14, rederivada paso a paso desde 6.9-6.11 para evitar
   errores de transcripción de una imagen de baja resolución) contra
   integración numérica directa de dφ/dλ. Diferencia máxima ~1.4e-8 rad
   (limitada por el trapecio, no por la fórmula). Requirió "desenrollar"
   (unwrap) cada rama de arctan porque tan(ψ/2) tiene un polo cada ψ=π (no
   2π) — se usó `np.unwrap(..., period=np.pi)`.
2. `plot_dt_dlambda_horizontes.py` — perfil racional dt/dλ(r) (ec. 6.17)
   con sus tres polos simples en r_-,r_+,r_++, verificado contra la
   descomposición en fracciones parciales (ec. 6.40) a precisión de
   máquina, con E=0.85 (energía de referencia de esta figura y de la
   Figura 4).
3. `plot_residuos_vs_E.py` — Res_-,Res_+,Res_++ (ecs. 6.37-6.39) vs. E:
   verificado que son EXACTAMENTE lineales en E (residuo de ajuste
   ~1e-12 o menor).
4. `plot_trayectoria_completa_r_t_phi.py` — trayectoria completa
   (r,θ,φ,t)(λ): sector radial integrado numéricamente vía
   (dr/dλ)²=𝒫₅(r) (ec. 7.5, SIN necesidad de Lauricella) combinado con
   θ(λ) (cap. 5) y φ(λ),t(λ) (cap. 6). Energía elegida por bisección:
   E_crit=0.920708 (raíz doble de 𝒫₅ en r_barrera=3.001249, con K=4,
   q=0.5,Qe=0.48), usando E=0.999995·E_crit para un "escape casi-marginal"
   (varias oscilaciones angulares antes de escapar), r_b=3.009227,
   cortado en r=8, enteramente dentro de Zona III (sin cruzar horizontes).

## Hallazgo/corrección importante detectada durante la verificación
Con E=0.85 (parámetros de referencia), la región con 𝒫₅(r)>0 más cercana a
r=0 es (r_-,2.315) — que CONTIENE a r_+=1.810 en su interior, es decir es
una trayectoria que cruza el horizonte (tipo "segunda especie"/OSK), no
una órbita acotada exterior. Como dt/dλ tiene un polo simple exactamente
en r_+ (ec. 6.17), t(λ) divergiría en cada cruce — no se puede graficar
continuo con las coordenadas usadas (requeriría extensión tipo
Eddington-Finkelstein, fuera de alcance). Por eso la Figura 4 usa en
cambio la rama de escape casi-marginal (barrera en r≈3.0, enteramente en
Zona III) descrita arriba.

Además, un primer intento de verificar la ec. 6.40 con
𝒟(r)=(r-r_-)(r-r_+)(r-r_++) (los tres factores en el mismo orden) dio
residuos con el signo global opuesto al de las ecs. 6.37-6.39. Revisando
la ec. 6.16 con cuidado, la definición correcta es 𝒟(r)=(r-r_-)(r-r_+)(r_++-r)
(el ÚLTIMO factor invertido) — con esa definición la verificación numérica
coincide con las ecs. 6.37-6.39 a precisión de máquina. Documentado como
nota para quien transcriba estas ecuaciones a la tesis final.

## Notebook Mathematica y guía LaTeX
`/home/claude/tesina/notebooks/gen_capitulo6_graficos.py` →
`Capitulo6_Graficos.nb` (6 secciones: params+horizontes, 4 figuras,
conclusiones). Verificado balance de paréntesis/corchetes/llaves y ausencia
de escapes prohibidos. Nota técnica: `Unwrap` de Mathematica asume salto
de 2π por defecto (no π), así que se duplica el ángulo antes de
`Unwrap[2*t]/2` en vez de pasar un período explícito.

`/home/claude/tesina/latex_fix/guia_integracion_figuras_cap6.tex` →
`.pdf` (7 secciones: objetivo con nota de alcance + corrección de signo
de 𝒟(r) destacada, resumen, una sección por figura, conclusiones).
Compilado limpio (3 pasadas pdflatex, sin refs indefinidas).

## Entregado
16 archivos (4×[py,png,pdf] + gen+nb + tex+pdf) vía SendUserFile y
commiteados a las carpetas del dispositivo `python/`, `gráficos/`,
`wolfram/`, y raíz del repo — sin rechazos.

## Parámetros usados
Los de referencia del proyecto (M=1,Q=0.8,Qe=0.48,Qm=0.64,γ=0.05,m=1,
q=0.5,K=4,J=3), más E=0.85 (Figuras 2-3, elegido para dar residuos y
polos claros) y E=0.999995·E_crit=0.920704 (Figura 4, elegido por
bisección para el escape casi-marginal). Estilo aplicado: Garamond+mathtext
sin cambios+sin grillas, per [[tesis_estilo_graficos]].
