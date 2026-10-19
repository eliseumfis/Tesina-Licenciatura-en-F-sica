#!/usr/bin/env python3
"""
Chequeo sintáctico mínimo para archivos .wls / .nb generados a mano en este proyecto,
donde no hay wolframscript disponible para ejecutar y validar el código de verdad.

No garantiza que el código corra en Mathematica -- solo atrapa el tipo de error tipográfico
más común al escribir fórmulas largas a mano: paréntesis/corchetes/llaves desbalanceados y
strings sin cerrar.

Uso:
    python check_wolfram_syntax.py archivo.wls
    python check_wolfram_syntax.py archivo.nb
"""
import re
import sys


def extract_code(text: str, is_notebook: bool) -> str:
    """Para .nb, extrae el contenido de las celdas BoxData["..."] (donde vive el código real).
    Para .wls, el archivo entero es código."""
    if not is_notebook:
        return text
    # Extrae el contenido entre BoxData[" y "] , respetando \" escapados
    pattern = re.compile(r'BoxData\[\s*"((?:[^"\\]|\\.)*)"\s*\]', re.DOTALL)
    matches = pattern.findall(text)
    if not matches:
        print("AVISO: no se encontraron celdas BoxData[\"...\"] -- ¿es realmente un .nb con "
              "celdas en texto plano? Revisando el archivo completo igual.")
        return text
    return "\n".join(matches)


def check_balance(code: str):
    pairs = {')': '(', ']': '[', '}': '{'}
    openers = set(pairs.values())
    closers = set(pairs.keys())
    stack = []
    errors = []
    in_string = False
    escape = False
    for i, ch in enumerate(code):
        if in_string:
            if escape:
                escape = False
            elif ch == '\\':
                escape = True
            elif ch == '"':
                in_string = False
            continue
        if ch == '"':
            in_string = True
            continue
        if ch in openers:
            stack.append((ch, i))
        elif ch in closers:
            if not stack:
                errors.append(f"Cierre '{ch}' sin apertura correspondiente en posición {i}")
            else:
                open_ch, open_pos = stack.pop()
                if pairs[ch] != open_ch:
                    errors.append(
                        f"Desbalance: '{open_ch}' abierto en {open_pos} cerrado con '{ch}' "
                        f"en posición {i}"
                    )
    if in_string:
        errors.append("Archivo termina con un string sin cerrar (comilla doble abierta).")
    for open_ch, open_pos in stack:
        errors.append(f"'{open_ch}' abierto en posición {open_pos} nunca se cerró")
    return errors


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(1)
    path = sys.argv[1]
    is_notebook = path.endswith(".nb")
    with open(path, "r", encoding="utf-8") as f:
        text = f.read()

    code = extract_code(text, is_notebook)
    errors = check_balance(code)

    if errors:
        print(f"❌ {len(errors)} problema(s) de sintaxis encontrados en {path}:")
        for e in errors:
            print(f"  - {e}")
        sys.exit(1)
    else:
        print(f"✅ Balance de paréntesis/corchetes/llaves y strings OK en {path}.")
        print("   (Esto NO garantiza que el código corra -- solo descarta el tipo de error "
              "tipográfico más común. Sigue sin poder ejecutarse: no hay wolframscript en "
              "este entorno.)")


if __name__ == "__main__":
    main()
