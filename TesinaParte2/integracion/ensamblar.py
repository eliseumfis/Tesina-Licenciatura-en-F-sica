"""Une la tesina oficial con las paginas nuevas, marca cada punto de insercion y agrega la guia inicial."""
import json, pathlib, re, shutil, subprocess, sys
import pymupdf
A = pathlib.Path(__file__).resolve().parent; B = pathlib.Path(sys.argv[1]); PDF = sys.argv[2]; SAL = A/'Tesina_integrada_guia.pdf'
BIN = 'C:/Users/USER/AppData/Local/Programs/MiKTeX/miktex/bin/x64/'
meta = {m['n']: m for m in json.loads((A/'piezas.json').read_text(encoding='utf-8'))}
meta[27] = dict(n=27, f='AGREGAR_a_07-references.bib', t='E', d='Bibliografía', q='Bibliografía completa (en verde, lo nuevo)')
ini = {int(k): v for k, v in json.loads((B/'paginas.json').read_text()).items()}
nue = pymupdf.open(B/'nuevas.pdf'); NN = len(nue); ofi = pymupdf.open(PDF); NO = len(ofi)
fin = {n: (ini[n+1]-1 if n+1 in ini else NN) for n in ini}
COL = {'E': (0.106, 0.478, 0.239), 'O': (0.80, 0.42, 0.05), 'C': (0.45, 0.20, 0.62), 'P': (0.75, 0.10, 0.12)}
NOM = {'E': 'NUEVO', 'O': 'NUEVO (OPCIONAL)', 'C': 'CAMBIO DE FRASES', 'P': 'PENDIENTE'}
# pagina PDF oficial -> [(piezas, y de la marca)]
INS = {13: [([1], 596)], 14: [([2], 521)], 15: [([3], 658)], 25: [([4], 263)], 31: [([5], 702)], 44: [([6], 748)], 47: [([7], 658)],
       54: [([8], 622)], 74: [([9, 10, 11], 357)], 82: [([12, 13], 764)], 84: [([14], None)], 89: [([15], 340)], 97: [([16, 17, 18, 19, 20, 21, 22, 23], 626)],
       109: [([24], 484)], 119: [([25], 464)], 127: [([26], 540)], 132: [([27], None)]}
TRAS = {1: 'el párrafo que termina en «...que motivan esta tesina.»', 2: '«...para el término Qm en la métrica.»', 3: '«...Gradshteyn & Ryzhik (2007).»',
 4: 'la frase «...Villanueva et al. (2026).»', 5: 'la Fig. 2.6, al final del Cap. 2', 6: 'la ec. 4.19', 7: '«...de estas dos formas cerradas.»', 8: '«...el período radial en λ y 2π/J.»',
 9: '«...la única es rU ≈ 5.4169.»', 10: 'N09', 11: 'N10', 12: 'la Fig. 7.6', 13: 'N12, al final del Cap. 7', 14: None, 15: '«...que da 2.84140 rad.»',
 16: 'la Fig. 8.5, al final del Cap. 8', 17: 'N16', 18: 'N17', 19: 'N18', 20: 'N19', 21: 'el Cap. 8', 22: 'el Cap. 9', 23: 'el último capítulo',
 24: 'la ec. A.54', 25: '«...la primera función de Appell F1.»', 26: 'el título C.2.1 (al comienzo)', 27: None}
TRT = {k: v for k, v in TRAS.items()}
ofpag = {n: p for p, L in INS.items() for ns, _ in L for n in ns}
imp = lambda p: p - 9                      # pagina impresa
L = ['g', None]
def orden(g):
    o, pos, po = [], {}, {}
    for p in range(1, NO+1):
        po[p] = g + len(o); o.append(p-1)
        for ns, _ in INS.get(p, []):
            for n in ns:
                pos[n] = g + len(o); o += [NO + k - 1 for k in range(ini[n], fin[n]+1)]
    return o, pos, po
# ------------------------------------------------------------------ guia
esc = lambda s: s.replace('&', r'\&').replace('%', r'\%').replace('_', r'\_').replace('λ', r'$\lambda$').replace('π', r'$\pi$').replace('≈', r'$\approx$').replace('«', '``').replace('»', "''").replace('B < 1', '$B<1$').replace('rU', '$r_U$').replace('r++', '$r_{++}$').replace('Qm', '$Q_m$').replace('-q$Q_m$ r', r'$-qQ_m\hat r$').replace('/J.', '/$\\mathcal{J}$.').replace('2$\\pi$', '$2\\pi$')
def guia(pos, g, tot):
    cn = {'E': 'cE', 'O': 'cO', 'C': 'cC', 'P': 'cP'}
    T = [r'''\documentclass[11pt,letterpaper]{article}\usepackage[utf8]{inputenc}\usepackage[T1]{fontenc}
\usepackage[spanish,es-nodecimaldot,es-noshorthands]{babel}\usepackage{mathpazo}\renewcommand{\sfdefault}{lmss}
\usepackage{amsmath,xcolor,longtable,booktabs,array,colortbl,titlesec,enumitem}\usepackage[letterpaper,margin=62pt,top=60pt,bottom=58pt]{geometry}
\definecolor{cE}{HTML}{1B7A3D}\definecolor{cO}{HTML}{CC6B0D}\definecolor{cC}{HTML}{73339E}\definecolor{cP}{HTML}{BF1A1F}
\titleformat{\section}{\sffamily\bfseries\Large}{}{0pt}{}\setlength{\parindent}{0pt}\setlength{\parskip}{5pt}\pagestyle{empty}
\newcommand{\et}[2]{\textcolor{#1}{\sffamily\bfseries #2}}\raggedright
\begin{document}
{\sffamily\bfseries\LARGE Tesina integrada: guía de dónde va cada cosa}\par\medskip
Este PDF es tu tesina completa (versión oficial, %d páginas) con las páginas nuevas intercaladas en su lugar. Tus páginas no cambiaron: solo tienen marcas de color.

\section{Cómo leerlo}
\begin{itemize}[leftmargin=14pt,itemsep=3pt]
\item \textbf{Página sin borde de color:} es tuya, tal como está hoy.
\item \textbf{Línea de color con la etiqueta ``AQUÍ VA N10'':} es el punto exacto donde se pega la pieza N10.
\item \textbf{Página con franja arriba y borde de color:} es material nuevo. La franja dice qué es, dónde va y qué archivo pegar.
\end{itemize}
\et{cE}{Verde}: nuevo, recomendado.\quad \et{cO}{Naranja}: nuevo, opcional.\quad \et{cC}{Morado}: cambiar una frase tuya.\quad \et{cP}{Rojo}: falta escribirlo o actualizarlo.

\section{Cómo trabajar}
Todo está en la carpeta \texttt{TesinaParte2/integracion/}.
\begin{enumerate}[leftmargin=18pt,itemsep=3pt]
\item Copia tu proyecto de LaTeX, para tener un respaldo.
\item Pega el contenido de \texttt{AGREGAR\_a\_07-references.bib} al final de tu \texttt{07-references.bib}.
\item Sube las figuras de \texttt{graficos/} y agrega \verb|\graphicspath{{graficos/}}| al preámbulo. Revisa que tengas \texttt{booktabs}, \texttt{amssymb}, \texttt{natbib} y \texttt{hyperref}.
\item Busca una marca N en este PDF, abre el archivo de \texttt{para\_pegar/} con ese número y pégalo en ese punto de tu \texttt{.tex}.
\item Compila. Donde salga ``??'', busca \texttt{\%% AJUSTAR} en lo que pegaste y pon tu \verb|\label| (tabla de la página %d).
\end{enumerate}
\textbf{Por dónde empezar:} N16 y N17, al final del Cap.~8. Son las más fáciles: no mueven nada de lo anterior. Después N01 a N15 en orden, y luego N21.

\textbf{Numeración:} las ecuaciones y figuras nuevas en medio de un capítulo aparecen aquí como (7.N1) o Figura 7.N1. LaTeX les pondrá el número definitivo al compilar y correrá las siguientes.
\newpage
\section{Qué va en cada lugar}
``Tu pág.'' es el número impreso en tu tesina; ``Hoja'' es la de este PDF (aparece abajo, en gris). Haz clic en una fila para ir a ella.
{\small\renewcommand{\arraystretch}{1.22}
\begin{longtable}{@{}l >{\raggedright}p{158pt} >{\raggedright}p{70pt} >{\raggedright}p{140pt} r r@{}}
\toprule & \textbf{Pieza} & \textbf{Dónde} & \textbf{Después de} & \textbf{Tu pág.} & \textbf{Hoja}\tabularnewline\midrule\endhead''' % (NO, pos.get('lab', 4))]
    for n in sorted(meta):
        m = meta[n]; d = TRAS[n] or ('(reemplaza frases)' if n == 14 else '(se genera sola)')
        T.append(r'\et{%s}{N%02d} & %s & %s & %s & %s & %d\tabularnewline' % (cn[m['t']], n, esc(m['q']), esc(m['d']), esc(d), imp(ofpag[n]) if n != 27 else '121', pos[n]+1))
    T.append(r'''\bottomrule\end{longtable}}
Están las 32 figuras que preparé para la tesina. N05 complementa tu Fig.~2.4, que es el mismo tipo de diagrama con otros parámetros.
\newpage
\section{Etiquetas que debes cambiar}
En los archivos, estas etiquetas están marcadas con \texttt{\% AJUSTAR}. Cámbialas por el nombre que tenga cada una en tu \texttt{.tex}.
{\small\renewcommand{\arraystretch}{1.15}
\begin{longtable}{@{}l l l@{}}\toprule \textbf{En el archivo dice} & \textbf{En tu tesina es} & \textbf{Aparece en}\tabularnewline\midrule\endhead''')
    LAB = [('sec:horizontes', 'sección 2.3.1'), ('eq:lapso_wq23', 'ec. (2.36)'), ('eq:derivadas_B', 'ec. (2.40)'), ('eq:extremo_rd', 'ec. (2.50)'), ('eq:extremo_Q', 'ec. (2.51)'),
           ('cap:Poincare', 'capítulo 4'), ('fig:orbita_cono', 'figura 4.2'), ('eq:cono_regimen2', 'ec. (4.33)'), ('sec:interpretacion_geometrica', 'sección 5.3'), ('eq:rhat_gira', 'ec. (5.20)'),
           ('eq:Vmas_K0', 'ec. (7.35)'), ('eq:Vmas_general', 'ec. (7.37)'), ('cap:observables', 'capítulo 8'), ('eq:precesion_dionica', 'ec. (8.8)'), ('eq:deflexion_exacta', 'ec. (8.61)'),
           ('eq:rU_foton', 'ec. (A.53)'), ('apx:dirac', 'apéndice C')]
    LAB = [('eq:metrica', 'ec. (2.4)')] + LAB
    src = {n: (A/'para_pegar'/m['f']).read_text(encoding='utf-8') for n, m in meta.items() if n != 27}
    for a, b in LAB:
        u = ', '.join('N%02d' % n for n in sorted(src) if re.search(r'ref\{%s\}' % re.escape(a), src[n])); assert u, a
        T.append(r'\texttt{%s} & %s & %s\tabularnewline' % (a.replace('_', r'\_'), b, u))
    T.append(r'''\bottomrule\end{longtable}}
Los archivos también usan estas etiquetas tuyas, que ya estaban confirmadas: \texttt{cap:Dinamica}, \texttt{cap:Movimiento\_angular}, \texttt{cap:6}, \texttt{eq:epi}, \texttt{eq:up4}, \texttt{eq:movimiento\_temporal}, \texttt{eq:lauricella}, \texttt{sec:solucion\_t\_r}, \texttt{sec:deflexion\_ultrarelativista} y \texttt{fig:deflexionb}.

\section{Lo que falta de tu parte}
\begin{itemize}[leftmargin=14pt,itemsep=3pt]
\item \et{cP}{Conclusiones}: la versión oficial no tiene ese capítulo. N23 solo marca el lugar.
\item \et{cP}{Resumen, objetivos y organización} (págs. V, 6 y 7): hoy llegan hasta el Cap.~8.
\item \et{cP}{Dedicatoria y agradecimientos} (págs. I y III): todavía tienen el texto de la plantilla.
\item \et{cP}{Idioma}: salen ``Chapter'', ``Figure'' y ``Contents''. Se arregla con \verb|\usepackage[spanish,es-nodecimaldot]{babel}|.
\end{itemize}
\newpage
\section{Cómo quedaría el índice}
Lo nuevo va en color.
{\small\begin{list}{}{\leftmargin=0pt\itemsep=1.2pt\parsep=0pt}''')
    new = {'1.2': [], }
    toc = [(l, t, p) for l, t, p in ofi.get_toc() if l <= 2]
    SEC = {7: [(2, 13, '7.4 ¿Se puede destruir el horizonte con una partícula cargada?')], 8: [(2, 16, '8.4 Órbita circular crítica y radio de captura'), (2, 17, '8.5 Retardo de Shapiro'), (2, 18, '8.6 Órbitas circulares fuera del plano ecuatorial'), (2, 19, '8.7 Rayos directos, de lente y de anillo'), (2, 20, '8.8 Sombra con acreción esférica en caída libre'),
           (1, 21, '9 Confrontación con observaciones: QPOs de microcuásares'), (1, 22, '10 Rotación: agujero negro de Kerr--Newman diónico rodeado por quintaesencia'), (1, 23, '11 Conclusiones')]}
    TIT = {1: ['Introducción', 'Motivación y contexto astrofísico', 'Partículas cargadas en agujeros negros de Reissner-Nordström', 'Agujeros negros magnetizados, diónicos y monopolos magnéticos', 'Quintaesencia y su acoplamiento a la geometría', 'Objetivos'],
      2: ['Geometría de Fondo', 'Acción de partida', 'Ecuaciones de campo', r'Función lapso $B(r)$ para $w_q=-2/3$'], 3: ['Dinámica de partículas cargadas', 'Hamilton-Jacobi', 'Euler-Lagrange'],
      4: ['Vector conservado de Poincaré', r'Momento angular $\vec L$', 'Vector de Poincaré', r'El cono invariante $\theta_c$'], 5: [r'Movimiento angular $\theta$', r'Ángulos del cono $\theta_{1,2}$', r'Solución exacta $\theta(\lambda)$', 'Interpretación geométrica', 'Período'],
      6: [r'Movimiento azimutal $\varphi$ y temporal $t$', 'Movimiento azimutal', 'Movimiento temporal $t$'], 7: ['Movimiento radial $r$', 'Ecuación radial general', 'Caída radial $K=0$', r'Caso $m\neq0$, $K\neq0$'],
      8: ['Observables y pruebas astrofísicas', 'Órbitas ecuatoriales casi circulares', 'Precesión del periastro', 'Deflexión de una partícula ultrarrelativista']}
    TOQ = {(1, 2): [1], (1, 3): [2], (1, 5): [3], (2, 2): [4], (2, 3): [5], (4, 2): [6], (4, 3): [7], (5, 3): [8], (7, 2): [9, 10, 11], (7, 3): [12], (8, 0): [14], (8, 2): [15]}
    tag = lambda ns: r'\quad ' + ', '.join(r'\et{%s}{N%02d}' % (cn[meta[n]['t']], n) for n in ns)
    for c, ts in TIT.items():
        T.append(r'\item\textbf{%d\quad %s}%s' % (c, ts[0], tag(TOQ[(c, 0)]) if (c, 0) in TOQ else ''))
        for k, t in enumerate(ts[1:], 1): T.append(r'\item\hspace*{18pt}%d.%d\quad %s%s' % (c, k, t, tag(TOQ[(c, k)]) if (c, k) in TOQ else ''))
        for l, n, t in SEC.get(c, []):
            nn, tt = t.split(' ', 1); T.append(r'\item%s\textcolor{%s}{%s%s\quad %s}%s' % ('' if l == 1 else r'\hspace*{18pt}', cn[meta[n]['t']], r'\bfseries ' if l == 1 else '', nn, tt, tag([n])))
    for a, t, ns in [('A', 'Límites de consistencia', [24]), ('B', 'Funciones de Lauricella y evaluación de integrales radiales', [25]), ('C', 'Potencial diónico y monopolo de Dirac', [26])]:
        T.append(r'\item\textbf{%s\quad %s}%s' % (a, t, tag(ns)))
    T.append(r'\item\textbf{Bibliografía}%s\end{list}}\end{document}' % tag([27]))
    (B/'guia.tex').write_text('\n'.join(T), encoding='utf-8')
    for _ in range(2): subprocess.run([BIN+'pdflatex.exe', '-interaction=nonstopmode', 'guia.tex'], cwd=B, capture_output=True)
    e = re.findall(r'(?m)^!.*|Overfull \\hbox \(\d\d+\.', (B/'guia.log').read_text(encoding='utf-8', errors='replace')); print('guia', e)
    return pymupdf.open(B/'guia.pdf')
g = 5; lab = 4
for _ in range(3):
    o, pos, po = orden(g); pos['lab'] = lab; gd = guia(pos, g, g+len(o)); lab2 = next(i+1 for i, p in enumerate(gd) if 'Etiquetas que debes' in p.get_text()); same = (len(gd) == g and lab2 == lab); g, lab = len(gd), lab2
    if same: break
tot = g + len(o); print('guia', g, 'total', tot)
# ------------------------------------------------------------------ marcas sobre las paginas originales
F = dict(ar='C:/Windows/Fonts/arial.ttf', ab='C:/Windows/Fonts/arialbd.ttf')
FO = {k: pymupdf.Font(fontfile=v) for k, v in F.items()}
def txt(p, x, y, s, f='ar', sz=8, c=(0, 0, 0), al=0):
    w = FO[f].text_length(s, sz); x = x - (w if al == 2 else w/2 if al == 1 else 0)
    p.insert_text((x, y), s, fontname=f, fontfile=F[f], fontsize=sz, color=c); return w
enl = []   # (pagina final, rect, pagina final destino)
def etiqueta(p, hoja, par, y, ls, c, dest=None):
    x0 = (489 if par else 517); w = min(612-8-x0, 112); h = 6 + 10.5*len(ls); y0 = min(max(y - h/2, 40), 786-h)
    R = pymupdf.Rect(x0, y0, x0+w, y0+h); p.draw_rect(R, color=c, fill=c, radius=0.12)
    for k, s in enumerate(ls):
        sz = 9
        while FO['ab'].text_length(s, sz) > w-6: sz -= 0.2
        txt(p, x0 + w/2, y0 + 10.5 + 10.5*k, s, 'ab', sz, (1, 1, 1), 1)
    if dest is not None: enl.append((hoja, R, dest))
for pn, Ls in INS.items():
    p = ofi[pn-1]; par = (pn - 9) % 2 == 0; xa, xb = (72, 483) if par else (100, 511)
    for ns, y in Ls:
        c = COL[meta[ns[0]]['t']]
        if pn == 84:
            W2 = [w for w in p.get_text('words') if 655 < w[1] < 665]; i0 = next(i for i, w in enumerate(W2) if w[4] == 'Se'); i1 = next(i for i, w in enumerate(W2) if w[4].startswith('8.1')); W2 = W2[i0:i1+1]
            for R in ((100, 440, 511, 452), *[(min(w[0] for w in W2), 659, max(w[2] for w in W2), 671)]):
                a = p.add_highlight_annot(pymupdf.Rect(R)); a.set_colors(stroke=(0.80, 0.66, 0.95)); a.update()
            etiqueta(p, po[pn], par, 452, ['CAMBIAR FRASE', 'N14, cambio 1'], c, pos[14]); etiqueta(p, po[pn], par, 665, ['CAMBIAR FRASE', 'N14, cambio 2'], c, pos[14]); continue
        if pn == 132:
            etiqueta(p, po[pn], par, 90, ['VERSIÓN NUEVA', 'en N27'], c, pos[27]); continue
        x = xa
        if pn == 25: x = 361; p.draw_line((x, 246), (x, y), color=c, width=1.4)
        p.draw_line((x, y), (xb-18 if pn == 82 else xb+6, y), color=c, width=1.4); p.draw_polyline([(x-6, y-4), (x, y), (x-6, y+4)], color=c, fill=c, closePath=True)
        nom = ['N%02d' % n for n in ns]
        ls = ['AQUÍ VA ' + nom[0]] if len(ns) == 1 else ['AQUÍ VAN', ', '.join(nom)] if len(ns) < 4 else ['AQUÍ VAN', 'N16 a N23', '(8.4 a 8.8,', 'Caps. 9 a 11)']
        etiqueta(p, po[pn], par, y, ls, c, pos[ns[0]])
R = COL['P']
for pn, y, ls in [(2, 330, ['TEXTO DE', 'PLANTILLA']), (4, 262, ['TEXTO DE', 'PLANTILLA']), (6, 300, ['ACTUALIZAR', 'con Caps. 9 y 10']), (7, 110, ['LATEX LO', 'ACTUALIZA SOLO']), (16, 400, ['AGREGAR', 'objetivos de los', 'Caps. 9 y 10']), (16, 560, ['ACTUALIZAR', 'organización'])]:
    etiqueta(ofi[pn-1], po[pn], pn in (2, 4) and False or (pn > 9 and (pn-9) % 2 == 0), y, ls, R)
# ------------------------------------------------------------------ franjas en las paginas nuevas
orden_n = [n for p in sorted(INS) for ns, _ in INS[p] for n in ns]
for n in ini:
    m = meta[n]; c = COL[m['t']]; pag = range(ini[n], fin[n]+1)
    for k in pag:
        p = nue[k-1]; p.draw_rect((0, 0, 9, 792), color=c, fill=c); p.draw_rect((0, 0, 612, 40), color=c, fill=c)
        txt(p, 18, 16, 'N%02d  ·  %s  ·  %s' % (n, NOM[m['t']], m['q']), 'ab', 10.5, (1, 1, 1))
        cnt = ' (%d de %d)' % (k-ini[n]+1, len(pag)) if len(pag) > 1 else ''
        txt(p, 602, 16, 'hoja' + cnt if cnt else '', 'ar', 8, (1, 1, 1), 2)
        l2 = {14: 'Son dos frases de la introducción del Cap. 8 (tu pág. 75, marcadas en morado).', 27: 'LaTeX la genera sola después de pegar las entradas de AGREGAR_a_07-references.bib. Verde = nueva; gris = ya la tenías.',
              23: 'Va después del último capítulo. Todavía no está escrito.'}.get(n) or ('Va en %s, después de %s. Archivo: para_pegar/%s' % (m['d'] + (' (tu pág. %d)' % imp(ofpag[n]) if n not in (17, 18, 19, 20, 21, 22) else ''), TRT[n].rstrip('.'), m['f'])).replace('de el ', 'del ').replace('.».', '».')
        sz = 8.2
        while FO['ar'].text_length(l2, sz) > 584: sz -= 0.1
        txt(p, 18, 31, l2, 'ar', sz, (1, 1, 1))
        if k == pag[-1]:
            i = orden_n.index(n); sg = orden_n[i+1] if i+1 < len(orden_n) and ofpag[orden_n[i+1]] == ofpag[n] else None
            s = 'Fin de N%02d. ' % n + ('Sigue otra pieza nueva: N%02d.' % sg if sg else 'Aquí continúa tu tesina.' if n != 27 else 'Fin del documento.')
            p.draw_rect((9, 752, 612, 768), color=c, fill=tuple(1-(1-v)*0.14 for v in c), width=0.4); txt(p, 310, 763, s, 'ab', 8.5, c, 1)
# ------------------------------------------------------------------ union
toc0 = ofi.get_toc(); ofi.insert_pdf(nue); ofi.select(o)
sal = ofi; sal.insert_pdf(gd, start_at=0)
for i, p in enumerate(sal): txt(p, 306, 786, 'hoja %d de %d' % (i+1, tot), 'ar', 7, (0.5, 0.5, 0.5), 1)
for h, r, d in enl: sal[h].insert_link(dict(kind=pymupdf.LINK_GOTO, **{'from': r}, page=d, to=pymupdf.Point(0, 0)))
for i in range(g):
    p = sal[i]
    for n in meta:
        for r in p.search_for('N%02d' % n):
            tabla = 'Tu pág.' in p.get_text() and r.x0 < 70
            p.insert_link(dict(kind=pymupdf.LINK_GOTO, **{'from': pymupdf.Rect(r.x0, r.y0, 550, r.y1) if tabla else r}, page=pos[n], to=pymupdf.Point(0, 0)))
E = [(0, 0, 1, 'GUÍA: dónde va cada cosa')] + [(po[p], 0, l, t.replace('Nordstrm', 'Nordström')) for l, t, p in toc0] + [(pos[n], 1, 1 if n in (21, 22, 23, 27) else 2, '► N%02d %s' % (n, meta[n]['q'])) for n in meta]
E.sort(key=lambda e: (e[0], e[1])); T = []; ant = 0
for h, _, l, t in E: l = min(l, ant+1); T.append([l, t, h+1]); ant = l
sal.set_toc(T); sal.set_metadata({'title': 'Tesina integrada - guía de inserción'}); sal.subset_fonts()
sal.save(SAL, garbage=3, deflate=True); print(SAL, len(sal), round(SAL.stat().st_size/1e6, 1), 'MB')
json.dump(dict(pos={str(k): v+1 for k, v in pos.items() if k != 'lab'}, po={str(k): v+1 for k, v in po.items()}), open(B/'final.json', 'w'))
