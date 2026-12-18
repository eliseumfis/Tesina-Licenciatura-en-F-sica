"""Separa los bloques LaTeX de TesinaParte2 en piezas numeradas (una por lugar de la tesina)."""
import re, json, shutil, glob, pathlib
A = pathlib.Path(__file__).resolve().parent; T = A.parent
rd = lambda f: (T/f).read_text(encoding='utf-8')
REFS, C7 = rd('caps_1_2_4_5_7_apendices/latex/refs_caps_1_2_4_5_7_apendices.tex'), rd('caps_1_2_4_5_7_apendices/latex/cap7_figuras_referencias.tex')
C8, FO = rd('cap08_observables/latex/cap8_orbita_critica_shapiro.tex'), rd('cap08_fotones/latex/cap8_fotones.tex')

def bloque(src, tag):
    """Texto entre el encabezado '% (tag)' y el encabezado siguiente."""
    L = src.split('\n'); sep = lambda l: re.match(r'^% ?[-=#]{20,}', l)
    i = next(k for k, l in enumerate(L) if re.match(r'^%\s*\(' + re.escape(tag) + r'\)', l) and (sep(L[k-1])))
    j = i
    while not sep(L[j]): j += 1
    ini = j + 1; k = ini
    while k < len(L) and not sep(L[k]): k += 1
    return '\n'.join(L[ini:k]).strip() + '\n'

def desde(src, a, b=None):
    i = src.index(a); return src[i:(src.index(b, i) if b else None)].rstrip() + '\n'

# el bloque del diagrama, adaptado a que la tesina ya tiene la Fig. 2.4 (y usa la palabra "encaje")
INM = desde(FO, r'\subsection{Diagrama de inmersión}', r'% ####')
for a, b in [('La geometría de la región estática $r_+<r<r_{++}$ se puede visualizar con un diagrama de inmersión~\\citep{Misner:1973}, como hacen \\citet{Kumaran22} para el agujero negro de Reissner-Nordström con corrección magnética.',
              'La figura~2.4 muestra el diagrama de encaje para los parámetros por defecto. Aquí se deduce su ecuación, se demuestra que existe en toda la región estática y se aplica a los parámetros del capítulo~\\ref{cap:observables}. % AJUSTAR: 2.4 -> \\ref de tu figura, y label del cap. 8\nLa construcción es la habitual~\\citep{Misner:1973}; \\citet{Kumaran22} la usan para Reissner-Nordström con corrección magnética.')]:
    assert INM.count(a) == 1; INM = INM.replace(a, b)
INM = INM.replace('La inmersión existe', 'El encaje existe').replace('iagrama de inmersión', 'iagrama de encaje').replace('en la sección~\\ref{sec:inmersion}', 'en la sección')
# la tabla ISCO/OSCO queda solo en la sección de órbitas fuera del plano ecuatorial
i, j = INM.index(r'\begin{table}'), INM.index(r'\end{table}') + len(r'\end{table}'); INM = INM[:i].rstrip() + '\n' + INM[j:]
INM = INM.replace('tab:isco_osco_inmersion', 'tab:fuera_ecuador').replace(' % AJUSTAR (sección de órbitas fuera del plano ecuatorial)', '')
assert 'inmersión' not in INM, [l for l in INM.split('\n') if 'inmersión' in l]
FE = rd('cap08_observables/latex/cap8_fuera_ecuador.tex')
CONC = r'''\chapter{Conclusiones}\label{cap:conclusiones}

\textbf{[Falta escribir este capítulo.]}
'''
CAMBIO = r'''\textbf{Cambio 1.} Donde dice:
\begin{quote}\itshape al lenguaje de dos pruebas astrofísicas clásicas, la precesión del periastro y la deflexión,\end{quote}
debe decir:
\begin{quote}\itshape al lenguaje de tres pruebas astrofísicas clásicas, la precesión del periastro, la deflexión y el retardo temporal de Shapiro, junto con el radio crítico de captura,\end{quote}

\textbf{Cambio 2.} Donde dice:
\begin{quote}\itshape Se adopta esta restricción en las secciones 8.1-8.3\end{quote}
debe decir:
\begin{quote}\itshape Se adopta esta restricción en las secciones 8.1-8.5\end{quote}
'''
def a2(): return bloque(REFS, "5a'")
# n, archivo, tipo (E esencial / O opcional / C cambio de texto / P pendiente), donde, que, contenido
P = [
 (1,'cap1_deflexion_previa','E','§1.2','Trabajos previos de deflexión',bloque(REFS,'1a')),
 (2,'cap1_carga_magnetica','E','§1.3','Agujeros negros con carga magnética',bloque(REFS,'1b')),
 (3,'cap1_metodo_lauricella','E','§1.5','Lauricella y método hiperelíptico',bloque(REFS,'1c')),
 (4,'cap2_rindler','E','§2.2.5','Término de Rindler',bloque(REFS,'2a')),
 (5,'cap2_diagrama_encaje','O','§2.3.2 nueva','Diagrama de encaje',INM),
 (6,'cap4_momento_del_campo','E','§4.2','Interpretación física de -qQm r',bloque(REFS,'4a')),
 (7,'cap4_regimen_astrofisico','E','§4.3.2','Régimen astrofísico del cono',bloque(REFS,'4b')),
 (8,'cap5_cono_desarrollado','E','§5.3','Cono desarrollado y vistas (3 figuras)',bloque(REFS,'5a')+'\n'+a2()),
 (9,'cap7_ergoesfera','E','§7.2.3','Ergoesfera generalizada',bloque(REFS,'7a')),
 (10,'cap7_mareas','E','§7.2.4 nueva','Fuerzas de marea',bloque(REFS,'7b')),
 (11,'cap7_carga_en_reposo','E','§7.2.5 nueva','Carga en reposo y líneas de fuerza',desde(C7,r'\subsection{Carga en reposo',r'% -----')),
 (12,'cap7_galeria_3D','E','§7.3.3','Galería de órbitas en 3D',desde(C7,r'\paragraph{Galería tridimensional.}',r'% -----')),
 (13,'cap7_destruir_horizonte','E','§7.4 nueva','¿Se puede destruir el horizonte?',desde(C7,r'\section{¿Se puede',r'% =====')),
 (14,'cap8_cambios_en_la_intro','C','Cap. 8, intro','Dos cambios de frase',CAMBIO),
 (15,'cap8_precesion_y_cono','E','§8.2.1','Precesión vista con el cono',bloque(REFS,'5b')),
 (16,'cap8_orbita_critica','E','§8.4 nueva','Órbita circular crítica',desde(C8,r'\section{Órbita circular crítica',r'% -----')),
 (17,'cap8_shapiro','E','§8.5 nueva','Retardo de Shapiro',desde(C8,r'\section{Retardo de Shapiro}',r'% -----')),
 (18,'cap8_fuera_ecuador','E','§8.6 nueva','Órbitas circulares fuera del ecuador',desde(FE,r'\section{Órbitas circulares')),
 (19,'cap8_anillos','O','§8.7 nueva','Rayos directos, de lente y de anillo',desde(FO,r'\section{Rayos directos',r'% ####')),
 (20,'cap8_sombra','O','§8.8 nueva','Sombra con acreción',desde(FO,r'\section{Sombra con acreción')),
 (21,'apA_orbita_critica','E','§A.5.1','Vínculo con la cuártica crítica',bloque(REFS,'A')),
 (22,'apB_usos_lauricella','E','§B.1','Usos previos de Lauricella',bloque(REFS,'B')),
 (23,'apC_schwinger','E','§C.2.1','Cuerda simétrica de Schwinger',bloque(REFS,'C')),
]
for f in (A/'para_pegar').glob('*.tex'): f.unlink()
meta = []
for n, f, t, d, q, c in P:
    c = re.sub(r'\}\s*% AJUSTAR: ruta', '}', c.replace('{graficos/', '{'))
    fn = f'{n:02d}_{f}.tex'
    (A/'para_pegar'/fn).write_text(f'% N{n:02d} | {d} | {q}\n% Ver la marca N{n:02d} en Tesina_integrada_guia.pdf\n\n' + c, encoding='utf-8', newline='\n')
    meta.append(dict(n=n, f=fn, t=t, d=d, q=q))
(A/'piezas.json').write_text(json.dumps(meta, ensure_ascii=False, indent=1), encoding='utf-8')
txt = ''.join((A/'para_pegar'/m['f']).read_text(encoding='utf-8') for m in meta)
figs = re.findall(r'\\includegraphics(?:\[[^\]]*\])?\{([^}]*)\}', txt)
for g in glob.glob(str(A/'graficos'/'*.pdf')): pathlib.Path(g).unlink()
for g in figs:
    src = [x for x in T.glob('*/graficos/'+g) if 'integracion' not in str(x)]; assert len(src) == 1, (g, src)
    shutil.copy(src[0], A/'graficos'/g)
# solo las entradas citadas en las piezas (los caps. 9 y 10 quedaron fuera de la tesina)
citas = set(k.strip() for g in re.findall(r'\\cite[a-z]*\{([^}]*)\}', txt) for k in g.split(','))
ent = re.split(r'\n(?=% usada en)', (T/'bib/AGREGAR_a_07-references.bib').read_text(encoding='utf-8'))
cab, ent = ent[0], ent[1:]
key = lambda e: re.search(r'@\w+\{([^,]+),', e)[1].strip()
usa = [e for e in ent if key(e) in citas]
(A/'AGREGAR_a_07-references.bib').write_text(cab.rstrip() + '\n\n' + '\n'.join(e.rstrip() + '\n' for e in usa), encoding='utf-8', newline='\n')
print(len(usa), 'entradas .bib de', len(ent))
print(len(meta), 'piezas;', len(figs), 'figuras')
