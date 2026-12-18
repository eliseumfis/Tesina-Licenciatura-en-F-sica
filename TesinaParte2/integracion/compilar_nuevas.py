"""Compila las piezas nuevas con el formato de la tesina -> build/nuevas.pdf + build/paginas.json"""
import json, pathlib, re, shutil, subprocess, sys, os
A = pathlib.Path(__file__).resolve().parent
B = pathlib.Path(sys.argv[1]); B.mkdir(parents=True, exist_ok=True)
BIN = 'C:/Users/USER/AppData/Local/Programs/MiKTeX/miktex/bin/x64/'
PDF = sys.argv[2]
for g in (A/'graficos').glob('*.pdf'): shutil.copy(g, B/g.name)
for g in (A/'para_pegar').glob('*.tex'): shutil.copy(g, B/g.name)
meta = json.loads((A/'piezas.json').read_text(encoding='utf-8'))
# numero real (version oficial) de cada etiqueta de la tesina
EXT = {'apx:dirac':'C','cap:6':'6','cap:Dinamica':'3','cap:Movimiento_angular':'5','cap:Poincare':'4','cap:observables':'8',
 'eq:Vmas_K0':'7.35','eq:Vmas_general':'7.37','eq:cono_regimen2':'4.33','eq:deflexion_exacta':'8.61','eq:derivadas_B':'2.40',
 'eq:epi':'8.4','eq:lapso_wq23':'2.36','eq:lauricella':'B.3','eq:movimiento_temporal':'6.49','eq:precesion_dionica':'8.8',
 'eq:rU_foton':'A.53','eq:rhat_gira':'5.20','eq:up4':'8.9','fig:deflexionb':'8.4','fig:orbita_cono':'4.2',
 'sec:deflexion_ultrarelativista':'8.3','sec:interpretacion_geometrica':'5.3','sec:solucion_t_r':'6.2.1',
 'sec:horizontes':'2.3.1','eq:metrica':'2.4','eq:extremo_rd':'2.50','eq:extremo_Q':'2.51'}
CAP = {1:'Introducción',2:'Geometría de Fondo',4:'Vector conservado de Poincaré',5:'Movimiento angular $\\theta$',7:'Movimiento radial $r$',
       8:'Observables y pruebas astrofísicas','A':'Límites de consistencia','B':'Funciones de Lauricella','C':'Potencial diónico y monopolo de Dirac'}
# pieza -> (capitulo, contadores section/subsection, modo de numeracion)
CFG = {1:(1,1,2),2:(1,1,3),3:(1,1,5),4:(2,2,5),5:(2,3,1),6:(4,2,0),7:(4,3,2),8:(5,3,0),9:(7,2,3),10:(7,2,3),11:(7,2,4),12:(7,3,3),13:(7,3,3),
       14:(8,0,0),15:(8,2,1),16:(8,3,0),17:(8,4,0),18:(8,5,0),19:(8,6,0),20:(8,7,0),21:('A',5,1),22:('B',1,0),23:('C',2,1)}
L = [r'''\documentclass[11pt,letterpaper]{report}
\usepackage[utf8]{inputenc}\usepackage[T1]{fontenc}
\usepackage[spanish,es-nodecimaldot,es-noshorthands,es-tabla]{babel}
\usepackage{mathpazo}\renewcommand{\sfdefault}{lmss}
\usepackage{amsmath,amssymb,graphicx,booktabs,natbib,xcolor,caption,fancyhdr,titlesec,microtype}
\usepackage[letterpaper,left=100pt,textwidth=411pt,top=98pt,textheight=645pt,headsep=24pt,headheight=14pt,footskip=24pt]{geometry}
\usepackage[hidelinks]{hyperref}
\linespread{1.345}\setlength{\parskip}{0pt}
\captionsetup{font={small,stretch=1.15},labelfont=bf}
\titleformat{\chapter}[display]{\raggedleft}{\fontsize{24.8}{30}\selectfont\scshape\chaptertitlename\ \thechapter}{40pt}{\sffamily\bfseries\fontsize{24.8}{32}\selectfont}
\titleformat{\section}{\sffamily\bfseries\Large}{\thesection}{1em}{}
\titleformat{\subsection}{\sffamily\bfseries\large}{\thesubsection}{1em}{}
\pagestyle{fancy}\fancyhf{}\renewcommand{\headrulewidth}{0.3pt}
\newcommand{\cabecera}{}\fancyhead[L]{\normalsize\sffamily\itshape\MakeUppercase{\cabecera}}
\fancypagestyle{plain}{\fancyhf{}\renewcommand{\headrulewidth}{0pt}}
\providecommand{\prd}{Phys. Rev. D}\providecommand{\mnras}{MNRAS}\providecommand{\apj}{ApJ}\providecommand{\apjl}{ApJ}\providecommand{\aap}{A\&A}\providecommand{\pasp}{PASP}
\makeatletter''']
for k, v in EXT.items(): L.append(r'\global\@namedef{r@%s}{{%s}{1}{}{%s}{}}' % (k, v, 'ext'))
L.append(r'''\makeatother
\definecolor{nuevo}{HTML}{1B7A3D}
\begin{document}
\newcommand{\modoN}{\renewcommand{\theequation}{\thechapter.N\arabic{equation}}\renewcommand{\thefigure}{\thechapter.N\arabic{figure}}}
\newcommand{\modoR}{\renewcommand{\theequation}{\thechapter.\arabic{equation}}\renewcommand{\thefigure}{\thechapter.\arabic{figure}}}
\hypertarget{ext}{}''')
ant = None
for m in meta:
    n = m['n']; f = m['f'][:-4]
    L.append(r'\clearpage')
    if n in CFG:
        c, s, ss = CFG[n]
        if c != ant:
            if isinstance(c, str): L.append(r'\setcounter{chapter}{%d}\renewcommand{\thechapter}{\Alph{chapter}}' % ('ABC'.index(c)+1))
            else: L.append(r'\setcounter{chapter}{%d}' % c)
            L.append(r'\setcounter{equation}{%d}\setcounter{figure}{%d}\setcounter{table}{0}' % ((62, 5) if c == 8 else (0, 0)))
            L.append(r'\modoR' if c == 8 else r'\modoN'); ant = c
        L.append(r'\setcounter{section}{%d}\setcounter{subsection}{%d}' % (s, ss))
        L.append(r'\renewcommand{\cabecera}{%s %s. %s}' % ('Apéndice' if isinstance(c, str) else 'Capítulo', c, CAP[c]))
    else:
        L.append(r'\modoR\renewcommand{\cabecera}{Capítulo \thechapter. %s}' % m['q'].split(' (')[0]); ant = None
    L.append(r'\phantomsection\label{pz:%d}' % n)
    L.append(r'\input{%s}' % f)
L.append(r'\clearpage\renewcommand{\cabecera}{Bibliografía}\phantomsection\label{pz:24}\bibliographystyle{mnras}')
of = ''.join(p.get_text() for p in __import__('pymupdf').open(PDF).pages(129, 132))
base = (A/'../../Claude outputs/referencias_corregido.bib').resolve().read_text(encoding='utf-8')
(B/'base.bib').write_text('\n'.join(l for l in base.split('\n') if not l.lstrip().startswith('%')), encoding='utf-8'); shutil.copy(A/'AGREGAR_a_07-references.bib', B/'nuevo.bib')
keys = [k for t, k in re.findall(r'(?m)^\s*@(\w+)\s*\{\s*([^,\s]+)', base) if t.lower() not in ('string', 'comment')]
NO_OFICIAL = ('Tang23', 'Jackson1998', 'Preskill1984', 'SakuraiNapolitano2021', 'Zettili2009')  # estan en el .bib pero no en la bibliografia del PDF oficial
(B/'base_keys.json').write_text(json.dumps(keys))
L.append(r'\nocite{%s}' % ','.join(k for k in keys if k not in NO_OFICIAL))
L.append(r'\bibliography{base,nuevo}\end{document}')
(B/'nuevas.tex').write_text('\n'.join(L), encoding='utf-8')
env = dict(os.environ)
def run(*a): return subprocess.run([BIN+a[0]]+list(a[1:]), cwd=B, capture_output=True, text=True, encoding='utf-8', errors='replace')
run('pdflatex.exe', '-interaction=nonstopmode', 'nuevas.tex'); b = run('bibtex.exe', 'nuevas'); print(b.stdout[-900:])
bbl = (B/'nuevas.bbl').read_text(encoding='utf-8')
ya = set(keys) - set(NO_OFICIAL)
trozos = bbl.split('\\bibitem')
trozos = [("[{Villanueva} et~al.(2026)]{Villanueva} Villanueva J.~R., Olivares M., J{\\'e}lvez M., Pincheira C., 2026, En preparaci{\\'o}n\n\n" if re.search(r'\]\{Villanueva\}', t) else t) for t in trozos]
v = next(k for k, t in enumerate(trozos) if t.startswith('[{Villanueva} et~al.(2026)]')); tv = trozos.pop(v)
trozos.insert(next(k for k, t in enumerate(trozos) if '{VillanuevaOlivares2013}' in t), tv)
bbl = '\\bibitem'.join(trozos)
bbl = re.sub(r'(\\bibitem\[(?:[^\[\]]|\[[^\]]*\])*\]\{([^}]*)\})', lambda m: m.group(1) + (r'\color{black!55}' if m.group(2) in ya else r'\color{nuevo}'), bbl.replace('%\n', ''))
(B/'nuevas.bbl').write_text(bbl, encoding='utf-8')
for _ in range(3): r = run('pdflatex.exe', '-interaction=nonstopmode', 'nuevas.tex')
log = (B/'nuevas.log').read_text(encoding='utf-8', errors='replace')
print('ERR', re.findall(r'(?m)^!.*', log)); print('UNDEF', set(re.findall(r"(?:Reference|Citation) `([^']*)'", log)))
print('OVER', [(float(a), c) for a, c in re.findall(r'Overfull \\hbox \(([\d.]+)pt too wide\) (.*)', log) if float(a) > 3])
print(re.findall(r'Output written.*', log))
aux = (B/'nuevas.aux').read_text(encoding='utf-8', errors='replace')
pg = {int(a): int(b) for a, b in re.findall(r'\\newlabel\{pz:(\d+)\}\{\{[^{}]*(?:\{[^{}]*\}[^{}]*)*\}\{(\d+)\}', aux)}
(B/'paginas.json').write_text(json.dumps(pg)); print(pg)
