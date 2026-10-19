---
name: wolfram-backup-generator
description: Genera scripts de respaldo Wolfram Mathematica (.wls o .nb) a partir de una derivación analítica que ya fue verificada numéricamente en Python, siguiendo las convenciones de este proyecto de tesina (agujero negro magnéticamente cargado con quintaesencia). Usar SIEMPRE que el usuario pida "el código de Wolfram", "el respaldo en Mathematica", "un .wls", "un notebook de Mathematica/.nb", o en general cualquier vez que se termine una derivación analítica nueva (fórmula cerrada, polinomio, checkpoint de caso límite) y haga falta el respaldo visual/simbólico en Mathematica que exige el proyecto — incluso si el usuario no menciona la palabra "Wolfram" explícitamente y solo dice "dame el respaldo" o "el código para visualizarlo". No usar esta skill para escribir figuras en Python (ver thesis-figure-generator) ni para hacer la verificación numérica en sí (ver cross-verification, que debe correr ANTES que esta skill).
---

# Generador de respaldo Wolfram Mathematica

## Por qué existe esta skill

El proyecto exige, para cada resultado analítico, un script de Mathematica que permita
visualizarlo — pero en este entorno de trabajo **no hay `wolframscript` instalado**, así que
todo `.wls`/`.nb` se escribe a mano, en texto plano, sin poder ejecutarlo antes de entregarlo.
Eso significa que la única red de seguridad es: (a) la fórmula ya viene verificada numéricamente
en Python (ver la skill `cross-verification`, que debe correr primero), y (b) una revisión
sintáctica programática antes de entregar el archivo. Esta skill encapsula ambos.

## Flujo de trabajo

1. **No arrancar de cero.** Confirmar que la derivación ya fue verificada numéricamente en
   Python — si no, correr primero la skill `cross-verification`. Un script de Mathematica que
   traduce una fórmula todavía no verificada es, en este proyecto, casi con seguridad un error
   que se va a repetir dos veces (una en Python, otra en Mathematica) en vez de evitarse.

2. **Elegir `.wls` vs `.nb`.**
   - `.wls` (texto plano UTF-8 normal) es el default: más simple y más robusto de generar y de
     revisar a mano, y es lo que se prefiere cuando el contenido no necesita secciones con texto
     explicativo elaborado (Text cells, headers).
   - `.nb` solo si el usuario pide explícitamente un notebook con estructura de secciones. Si se
     genera un `.nb` desde cero (sin frontend de Mathematica), usar celdas de la forma
     `Cell[BoxData["código lineal en string plano"], "Input"]` — NO construir `RowBox`/
     `SuperscriptBox` a mano, es innecesariamente frágil. Cuidado: un string de Mathematica no
     puede contener un salto de línea crudo — cualquier `\n` real del código debe escaparse como
     los dos caracteres `\`+`n` dentro del string, o el `.nb` queda con JSON/sintaxis inválida.

3. **Escribir el código Mathematica.**
   - Reutilizar la notación exacta que ya usa el proyecto para los parámetros (ver
     `references/convenciones_notacion.md`): M, Q (o Qe/Qm si es el caso diónico), γ (o γ_q si
     conviven γ_q y tiempo de Mino λ en el mismo documento), m, q, E, J, K.
   - NO redefinir `\wp` — es el símbolo de Weierstrass, ya built-in en Mathematica; un
     `\newcommand`/`SetAttributes` sobre él da error de "ya definido".
   - Para funciones de Lauricella F_D (u otras hipergeométricas de varias variables) sin acceso a
     rutinas cerradas: implementarlas vía `NIntegrate` sobre su representación integral de Euler,
     igual que se hace en Python con `scipy.integrate.quad` — no asumir que existe una función
     built-in lista, salvo que el usuario confirme la versión de Mathematica que la trae.
   - Para EDOs de segundo orden cerca de puntos de retorno (radiales o angulares): convertir
     siempre `(dx/dτ)² = f(x)` a `x'' = f'(x)/2` en vez de `x' = ±√f(x)` — la forma con raíz
     cuadrada tiene un signo indefinido exactamente en el punto de retorno, que es donde más
     importa que la integración sea estable. Este es el mismo patrón que ya se usa en las
     figuras Python del proyecto (ver `thesis-figure-generator`); mantenerlo consistente entre
     Python y Mathematica es lo que hace que la verificación cruzada tenga sentido.
   - Incluir siempre los checkpoints de casos límite que el proyecto ya usa como prueba de
     consistencia cuando existan reducciones conocidas para la fórmula en cuestión: m→0 (caso
     fotón/nulo), K=0 (caída radial pura / reducción a Weierstrass), q→0 (partícula neutra). Si
     alguno de estos límites tiene una forma cerrada ya establecida en el proyecto (por ejemplo
     el polinomio radial de grado 4 de JOPV para m→0), el script debe reproducirla explícitamente
     y no solo evaluarla numéricamente en un punto.

4. **Verificar la sintaxis antes de entregar.** Como el script no se ejecuta, correr
   `scripts/check_wolfram_syntax.py <archivo>` sobre el resultado final: cuenta balance de
   `()`, `[]`, `{}` y avisa si hay desbalance, y hace un chequeo básico de strings sin cerrar.
   No es una garantía de que el código corra, pero atrapa el tipo de error tipográfico que ya
   ocurrió antes en este proyecto (paréntesis o llaves de más/de menos en fórmulas largas).

5. **Dejar la trazabilidad de la verificación.** En un comentario al inicio del script (línea
   `(* ... *)`), anotar contra qué se verificó numéricamente la fórmula (por ejemplo: "verificado
   en Python vs. cuadratura directa, error ~1e-10, ver `nombre_del_script.py`") y qué checkpoints
   de casos límite se confirmaron. Esto es lo que en el proyecto ya reemplaza a "correrlo y ver
   que no tira error".

## Qué NO hacer

- No confiar en fórmulas "de memoria" para transformaciones polinomiales estándar (depresión de
  Tschirnhaus, resolventes, etc.) al traducirlas a Mathematica — si la skill `cross-verification`
  ya las verificó numéricamente en Python, copiar esos coeficientes exactos, no re-derivarlos de
  cabeza al escribir el código Wolfram.
- No usar el glifo unicode 𝒥 (MATHEMATICAL SCRIPT CAPITAL J) ni símbolos Unicode exóticos en
  nombres de variables Mathematica si el script también va a alimentar figuras que luego se
  comparan con matplotlib (que no soporta ese glifo en la fuente por defecto) — usar `J` o `Jcal`
  como nombre de variable para mantener consistencia entre ambos lados.
- No mezclar convenciones de signo sin dejarlo anotado explícitamente. Este proyecto ya tuvo un
  caso real de dos documentos usando A_t=+Qe/r y A_t=-Qe/r respectivamente — si el script nuevo
  depende de una convención de signo que también existe en otro documento del proyecto, decir
  cuál se está usando en un comentario, y avisar al usuario si detectás una posible
  inconsistencia con un artefacto anterior.

## Recursos

- `references/convenciones_notacion.md` — tabla de la notación de parámetros vigente en el
  proyecto (M, Q, Qe, Qm, γ vs γ_q, tiempo de Mino λ vs γ, E, J, K, m, q) para no reintroducir
  símbolos duplicados o ambiguos.
- `scripts/check_wolfram_syntax.py` — verificador de balance de paréntesis/corchetes/llaves y
  strings sin cerrar para un archivo `.wls` o `.nb` (busca dentro de las celdas `BoxData`).
