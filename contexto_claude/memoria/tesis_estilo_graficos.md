---
name: tesis_estilo_graficos
description: Estilo tipográfico y de formato fijado por el usuario (28-08-2026) para TODOS los gráficos de la tesina en adelante. Leer antes de generar cualquier figura Python nueva.
type: feedback
sources: [cowork-import]
imported_at: 2026-09-15T08:21:08Z
---

## Regla
Para todos los gráficos de la tesina en Python/matplotlib, de ahora en
adelante:

1. **Texto plano (títulos, ejes, leyendas, anotaciones) en Garamond**
   (EB Garamond Regular — la variante libre/open-source, ya que la
   propietaria no está disponible en este entorno). Registrar con
   `matplotlib.font_manager.fontManager.addfont(...)` sobre los archivos
   ya descargados en `/home/claude/.fonts/EBGaramond-Variable.ttf` y
   `/home/claude/.fonts/EBGaramond-Italic-Variable.ttf` (fuente variable;
   matplotlib usa la instancia Regular por defecto), y fijar
   `mpl.rcParams["font.family"] = "EB Garamond"`.
2. **Todo lo matemático (cualquier cosa entre `$...$`) se mantiene con el
   mathtext de matplotlib tal como estaba** — NO tocar `mathtext.fontset`
   ni envolver en LaTeX real (`usetex`); mathtext usa su propio set de
   fuentes independiente de `font.family`, así que fijar `font.family` no
   afecta los símbolos matemáticos. El usuario llama a esto "latex" mismo
   sin ser LaTeX real vía `usetex` — no activar `text.usetex=True` salvo
   que lo pida explícitamente (más lento, requiere TeX instalado, y
   cambiaría el aspecto de todos los símbolos matemáticos actuales).
3. **Sin grillas**: no incluir `ax.grid(...)` ni `GridLines->Automatic`
   (Mathematica) en ningún gráfico nuevo. Si una figura ya tenía grid,
   quitarlo al regenerarla.

Why: el usuario pidió explícitamente que se recuerde este estilo
("quiero que recuerdes este estilo de plots para todos los demás, usando
garamound y latex... quiero que dejes de incluir grids") tras ver la
figura `trayectoria_esferica_nutacionN.png` (capítulo 5), que se hizo así
a pedido puntual primero.

How to apply: en cada script nuevo de figura, agregar el bloque de
registro de fuente (addfont sobre los dos .ttf) antes de cualquier
`plt.subplots`/`plt.figure`, fijar `font.family` en `rcParams.update`, y
no llamar a `ax.grid()`. Si se regenera una figura vieja (de capítulos
2-5) a pedido del usuario, aplicar el mismo estilo. No es necesario
recrear TODAS las figuras viejas de oficio — solo aplicar el estilo
nuevo hacia adelante y cuando se edite/regenere una existente.
