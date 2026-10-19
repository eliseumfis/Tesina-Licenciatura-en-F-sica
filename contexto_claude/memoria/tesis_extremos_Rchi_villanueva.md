---
name: tesis_extremos_Rchi_villanueva
description: Sección extremal (R,chi) adaptada para el paper de Villanueva (co-autoría de Mauro), derivada a partir de agujeros_extremos.tex
type: project
sources: [cowork-import]
imported_at: 2026-09-15T08:21:08Z
---
Mauro es coautor del paper de Villanueva et al. (aún no publicado). Se le pidió adaptar `agujeros_extremos.tex`/`.pdf` (horizontes extremos de B(r)=1-2M/r+Q^2/r^2-gamma r) a la notación adimensional R=r/r_gamma, chi que usa ese paper (capturada de dos capturas de pantalla del borrador).

Resultado (11-09-2026), en `villanueva_extremos_Rchi.tex/.pdf` + verificación en `python/verificacion_extremos_Rchi.py` y `wolfram/wls/verificacion_extremos_Rchi.wls`, todo verificado a precisión de máquina y contra los números ya establecidos en agujeros_extremos.tex:

- Fijo Q (rama exterior): s=sqrt(4-3q^2), q=Q/M; gamma_ext=2(1+s)/(3M(2+s)^2); chi=s/(2+s); R_+=R_++=1+chi, R_-=1-2chi.
- Fijo gamma (rama interior): chi=sqrt(1-6*gamma*M); Q_ext^2=(r_gamma^2/3)(1-chi)^2(1+2chi); R_-=R_+=1-chi, R_++=1+2chi.
- Caso crítico (llena el hueco "Q=___" de la imagen 2 del paper): gamma_c=1/(6M), Q_c=2M/sqrt(3), R_-=R_+=R_++=1 (triple degeneración, confirmado con P=P'=P''=0).

Importante: mi chi(q) y r_gamma(q) (forma cerrada, más simple) NO coinciden numéricamente con la fórmula transcrita por OCR de la captura de pantalla del paper (que daba chi≈0.89 vs mi chi=0.419 verificado). Flagueado explícitamente en el .tex entregado — puede ser error de OCR de la imagen (radicales anidados) o una diferencia real de normalización de gamma entre el paper y la tesis; Mauro debe cotejar contra el PDF/tex real del paper antes de reemplazar el texto.
