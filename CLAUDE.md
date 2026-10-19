# Tesina — Licenciatura en Física (Mauro Jélvez)

Título: *Movimiento de partículas cargadas en un agujero negro diónico rodeado por quintaesencia*.
Este repositorio contiene la tesina, sus figuras (Python y Mathematica), el póster y la presentación de defensa.

Este archivo se migró desde el Project de claude.ai "Tesina Licenciatura en Física" (19-10-2026). Todo el contexto acumulado allí está en `contexto_claude/`.

## Instrucciones permanentes (del Project original)

- Necesito al detalle **todos los cálculos analíticos** de absolutamente todo.
- Cada resultado debe tener un **respaldo en Wolfram Mathematica** (.nb o .wls) donde se puedan visualizar los resultados obtenidos.
- Los cálculos deben tener en cuenta siempre **todas las referencias** del proyecto (carpetas `Referencias/`, `Referencias II/` y `referencias.bib`).
- Antes de dar por buena una fórmula nueva, verificarla numéricamente en Python (SymPy/NumPy/mpmath) y recién después traducirla a Mathematica.
- Responder en español.

## Convenciones que no se deben romper

@contexto_claude/memoria/tesis_parametros_defecto.md
@contexto_claude/memoria/tesis_estilo_graficos.md

Notas locales:
- La convención final de la tesina es `A_t(r) = -Qe/r` (Caps. 3, 6, 7 y Ap. C). Algunos notebooks antiguos usaban `+Qe/r`; ver `contexto_claude/revisiones/tesis_revision_matematica_20sep_version_oficial.md`.
- Las rutas de fuentes de `tesis_estilo_graficos.md` (`/home/claude/.fonts/...`) eran del entorno en la nube. En este equipo hay que tener EB Garamond instalada en Windows o apuntar `addfont` a donde estén los .ttf.
- El Cap. 8 usa Q = 0.3 y γ = 0.001 a propósito: con γ = 0.05 no hay órbitas circulares estables.

## Dónde está el contexto (leer según la tarea)

- `contexto_claude/memoria/tesis_flujo_trabajo.md`: hoja de ruta completa, entregables por fase, corpus de referencias, aportes originales y notas técnicas recurrentes. **Leer primero en cualquier tarea grande.**
- `contexto_claude/revisiones/tesis_revision_oficial4_06oct.md`: la revisión más reciente (Oficial 4 → Oficial 5), con la lista de **pendientes**.
- `contexto_claude/revisiones/visualizaciones_resumen_y_erratas.md`: inventario de figuras y animaciones y las erratas verificadas.
- `contexto_claude/revisiones/tesis_revision_matematica_20sep_version_oficial.md`, `contexto_claude/memoria/tesis_revision_matematica_29ago.md` y `..._15sep.md`: revisiones anteriores.
- Por capítulo o apéndice: `contexto_claude/memoria/tesis_capitulo6_figuras.md`, `tesis_capitulo8_figuras.md`, `tesis_capitulo8_observables.md`, `tesis_P3_radial_pura.md`, `tesis_Amu_exploracion.md`, `tesis_apendiceA2_limites.md`, `tesis_apendiceC_dirac.md`, `tesis_apendiceC_dionico_completo.md`.
- Paper de Villanueva (coautoría): `contexto_claude/memoria/tesis_extremos_Rchi_villanueva.md`.
- Póster y defensa: `contexto_claude/memoria/tesina.md` y las carpetas `poster/` y `presentacion_defensa/`.

Las líneas marcadas `[stated]` en los archivos de memoria son cosas que dijo Mauro; el resto son notas de trabajo de sesiones anteriores.
