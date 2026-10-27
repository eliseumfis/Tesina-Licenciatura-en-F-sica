# -*- coding: utf-8 -*-
"""Utilidades para generar los notebooks comentados CapituloN_Completo.nb,
con el estilo de los cuadernos comentados del curso (p. ej. "Clase 1A
comentada.nb"): celdas de codigo cortas que muestran su resultado, texto
explicativo con **negritas** y `codigo` resaltado, ecuaciones en celdas
DisplayFormula y notas en recuadro naranjo.

Uso:
    from nbgen import Cuaderno
    nb = Cuaderno()
    nb.T("Titulo"); nb.ST("Subtitulo"); nb.S("Seccion"); nb.SS("Subseccion")
    nb.X("texto con **negrita** y `codigo`")
    nb.F("ecuacion en texto plano Unicode   (3.1)")
    nb.N("nota en recuadro")
    nb.I(r'''codigo''')
    nb.escribir(carpeta / "CapituloN_Completo.nb")

Las celdas de codigo se escriben como Cell["...", "Input"] (texto crudo): el
FrontEnd las parsea al evaluarlas (probado en un FrontEnd real). Los caracteres
no ASCII se escapan como \\:xxxx para que el .nb sea ASCII puro."""
import pathlib
import re

AZUL_CODIGO = "RGBColor[0.12, 0.25, 0.55]"
NOTA_OPC = ('Background->RGBColor[1., 0.95, 0.85], CellFrame->{{4, 0}, {0, 0}}, '
            'CellFrameColor->RGBColor[0.9, 0.55, 0.1]')


def esc(s):
    """String de Python -> literal de string de un archivo .nb (ASCII)."""
    out = []
    for ch in s:
        if ch == "\\":
            out.append("\\\\")
        elif ch == '"':
            out.append('\\"')
        elif ch == "\n":
            out.append("\\n")
        elif ord(ch) > 127:
            out.append("\\:%04x" % ord(ch))
        else:
            out.append(ch)
    return "".join(out)


def texto_rico(s):
    """'a **b** `c`' -> TextData[{...}] con StyleBox para negrita y codigo."""
    trozos = re.split(r"(\*\*.+?\*\*|`.+?`)", s)
    if len(trozos) == 1:
        return '"%s"' % esc(s)
    items = []
    for tr in trozos:
        if not tr:
            continue
        if tr.startswith("**"):
            items.append('StyleBox["%s", FontWeight->"Bold"]' % esc(tr[2:-2]))
        elif tr.startswith("`"):
            items.append('StyleBox["%s", FontFamily->"Source Code Pro", FontWeight->"Bold", '
                         'FontColor->%s]' % (esc(tr[1:-1]), AZUL_CODIGO))
        else:
            items.append('"%s"' % esc(tr))
    return "TextData[{%s}]" % ", ".join(items)


class Cuaderno:
    def __init__(self):
        self.celdas = []      # (estilo, contenido)

    def T(self, s):  self.celdas.append(("Title", s))
    def ST(self, s): self.celdas.append(("Subtitle", s))
    def S(self, s):  self.celdas.append(("Section", s))
    def SS(self, s): self.celdas.append(("Subsection", s))
    def X(self, s):  self.celdas.append(("Text", s))
    def F(self, s):  self.celdas.append(("DisplayFormula", s))
    def N(self, s):  self.celdas.append(("Nota", s))
    def I(self, s):  self.celdas.append(("Input", s.strip("\n")))

    def codigo(self):
        """Todo el codigo en orden (para pruebas)."""
        return [s for e, s in self.celdas if e == "Input"]

    def _celda(self, e, s):
        if e == "Input":
            return 'Cell["%s", "Input"]' % esc(s)
        if e == "Nota":
            return 'Cell[%s, "Text", %s]' % (texto_rico(s), NOTA_OPC)
        if e in ("Text", "DisplayFormula"):
            return 'Cell[%s, "%s"]' % (texto_rico(s), e)
        return 'Cell["%s", "%s"]' % (esc(s), e)

    def escribir(self, ruta):
        ruta = pathlib.Path(ruta)
        cuerpo = ",\n\n".join(self._celda(e, s) for e, s in self.celdas)
        nb = ("(* Content-type: application/vnd.wolfram.mathematica *)\n\n"
              "Notebook[{\n" + cuerpo +
              "\n},\nWindowSize->{1100, 900},\nStyleDefinitions->\"Default.nb\"\n]\n")
        ruta.write_text(nb, encoding="ascii")
        src = "".join(self.codigo())
        print(ruta.name, "| celdas:", len(self.celdas), " input:", len(self.codigo()))
        print("balance () [] {}:", src.count("(") - src.count(")"), src.count("[") - src.count("]"),
              src.count("{") - src.count("}"))
