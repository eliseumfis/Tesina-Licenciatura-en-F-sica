# Animaciones de las 41 figuras de la tesina

Hay un GIF por cada figura de la versión final de la tesina, para decidir en cada diapositiva si va la figura estática o la animada.

**Formato común**
- Todos son 1000×562 px (16:9) y se repiten en bucle.
- Fondo blanco, texto en EB Garamond, matemática en mathtext y sin grillas.
- Los parámetros de cada figura aparecen en gris en la esquina inferior derecha.

**Archivos**
- Los GIF están en `gifs/` (33 MB en total).
- Los scripts están en `scripts/`.

**Cómo regenerarlos**

Desde `scripts/` se corre un capítulo completo:

```powershell
python anim_cap7.py
```

También se puede pasar el prefijo de las figuras que se quieren rehacer:

```powershell
python anim_cap7.py fig7_9 fig7_11
```

Cada corrida deja además un cuadro intermedio y el cuadro final de cada GIF en `_preview/`, para revisarlos rápido. Esa carpeta se puede borrar.

**Sobre MP4:** en este equipo no hay ffmpeg, así que solo se generaron GIF. Si se quiere MP4 para el PowerPoint, que es más liviano y nítido, hay que instalar `imageio-ffmpeg`. Con eso se agrega un guardado en MP4 a `base.py`.

## Parámetros y convenciones

- **Por defecto:** $M=1$, $Q=0.8$ ($Q_e=0.48$, $Q_m=0.64$), $\gamma=0.05$, $m=1$, $q=0.5$.
- **Capítulo 8:** $Q=0.3$, $\gamma=0.001$. En la Fig. 8.8 y en la 7.10(a) se usa $Q_e=0.18$, $Q_m=0.24$.
- **Figuras 4.2 y 5.2–5.4:** $\gamma=0.001$ con $Q_e=0.48$ y $Q_m=0.64$, como en la tesina.
- **Convención de signo:** $A_t=-Q_e/r$ y $A_\varphi=-Q_m\cos\theta$.
- **Coordenadas:** tiempo de Mino $d\lambda=d\tau/r^2$, con $(dr/d\lambda)^2=\mathcal P_5(r)$.
- **Órbitas radiales (caps. 7 y A):** se construyen invirtiendo $\lambda(r)=\int dr/\sqrt{\mathcal P_5}$ tramo a tramo. En cada punto de retorno se usa el cambio $r=r_t\pm s^2$ y el polinomio factorizado por sus raíces. Es la misma lógica que la solución cerrada. Así, las órbitas casi críticas ($\varepsilon=10^{-10}$) no dependen de integrar a través de un equilibrio inestable.
- **Reutilización de código:** las figuras nuevas reutilizan funciones de los scripts originales de `TesinaParte2/`:
  - `cap2_inmersion.perfil` para el encaje;
  - `cap8_fuera_ecuador.familia` e `isco_osco` para las ISCO, OSCO y $\delta$;
  - `cap8_critica_shapiro.orbita_critica` y `retardo_cuadratura` para $b_C$ y Shapiro;
  - `cap7_bini.psi_malla` para las líneas de fuerza.

## Lista por figura

| Fig. | Archivo | Qué se anima |
|---|---|---|
| 2.1 | `fig2_1_funcion_masa` | $m(r)=M+m_{\rm EM}+m_q$ se dibuja de izquierda a derecha; $m-m_q\to M$ |
| 2.2 | `fig2_2_densidad_presiones` | $\rho_q,\ p_r,\ p_\theta$ al variar $\gamma$ entre 0.01 y 0.1, con el chequeo $p_r+2p_\theta=3w_q\rho_q$ en pantalla |
| 2.3 | `fig2_3_funcion_lapso` | $B(r)$ mientras $\gamma$ crece de 0 a 0.1: aparece $r_{++}$ y los tres horizontes se mueven |
| 2.4 | `fig2_4_encaje_vasija` | La "vasija" entre $r_+$ y $r_{++}$ se construye girando y luego rota, con el perfil $z(r)$ al lado |
| 2.5 | `fig2_5_horizontes_gamma_Q` | Barrido en $\gamma$ (arriba) y luego en $Q$ (abajo), con $B(r)$ y sus raíces; fusiones en $\gamma\simeq0.1374$ y $Q\simeq1.028$ |
| 2.6 | `fig2_6_estructura_horizontes_3D` | Superficies $r_-,r_+,r_{++}$ sobre $(\gamma,Q)$ con cámara giratoria; curvas de degeneración y punto ultraextremal ⋆ |
| 2.7 | `fig2_7_encaje_ISCO_OSCO` | Encaje del cap. 8 con las ISCO (—) y OSCO (- -) de $q=-5,-2,0,+2$; la cámara baja y gira |
| 3.1 | `fig3_1_potencial_efectivo` | $V_\pm(r)$ con $K=4$; la energía sube y baja y se marcan los puntos de retorno y la región permitida |
| 3.2 | `fig3_2_potencial_polar` | $\Theta(\theta)$ al variar $q$ entre $-1.5$ y $1.5$: la banda se desplaza (centro en $-qQ_mJ/\mathcal J^2$) |
| 4.1 | `fig4_1_angulo_cono` | Un punto recorre el plano $(q,K)$ del mapa de $\theta_c$ y el cono 3D cambia en vivo |
| 4.2 | `fig4_2_orbita_cono_roseta` | Órbita ligada $q=-6$, $K=10$ sobre el cono (3D) y su roseta vista a lo largo de $\vec{\mathcal J}$, con los periastros numerados |
| 5.1 | `fig5_1_movimiento_angular` | $\hat r(\lambda)$ recorre un círculo en la esfera alrededor de $\vec{\mathcal J}$, junto con $\theta(\lambda)$ en la banda |
| 5.2 | `fig5_2_cono_desarrollado` | **El cono se desenrolla** (isometría) hasta el plano $(r,\tilde\psi)$, dejando la brecha de $23.9^\circ$ |
| 5.3 | `fig5_3_orbita_cuatro_periodos` | Cuatro períodos radiales en 3D y su proyección $(\rho,z)$, que cae sobre la recta del cono |
| 5.4 | `fig5_4_tres_orbitas_marco_original` | Las tres órbitas ($q=-6,0,+1$) en el marco original, con $J=0.55\mathcal J$ y $\vec{\mathcal J}$ inclinado |
| 6.1 | `fig6_1_movimiento_azimutal` | $\varphi(\lambda)$ y $d\varphi/d\lambda$: forma cerrada contra cuadratura numérica |
| 6.2 | `fig6_2_coordenada_t` | $t(\lambda)$ y $r(\lambda)$ en el rebote $E=0.8$; $t$ diverge en cada cruce de horizonte |
| 7.1 | `fig7_1_polinomio_cubico` | $P_3(r)$ al barrer $E$: raíces, región $P_3\ge0$ y raíz doble en $E_U$ |
| 7.2 | `fig7_2_potencial_radial_puro` | Partícula en reposo en $r_U$ que, perturbada, se aleja (equilibrio inestable); luego barrido de $E$ |
| 7.3 | `fig7_3_ergoesfera` | $V_+$ con $K=0$ para $q$ entre 0 y $-13.5$: aparece y crece la región $V_+<0$; a la derecha, el mapa $(r,q)$ |
| 7.4 | `fig7_4_fuerzas_marea` | (a) $r^3A_r$ al variar $Q$; (b) $r^3A_\perp$ al variar $\gamma$ con $Q=0.8$; raíces marcadas |
| 7.5 | `fig7_5_lineas_campo_meissner` | La carga en reposo se acerca y se aleja ($b$ entre 6 y 2.1) en los cuatro paneles, con el efecto Meissner en (d) |
| 7.6 | `fig7_6_potencial_generalizado` | Dos partículas reales sobre $E=0.85$: rebote interior (cruza $r_+$ y $r_-$) y dispersión exterior |
| 7.7 | `fig7_7_r_lambda_cuatro_regimenes` | $r(\lambda)$ de los cuatro regímenes dibujándose a la vez |
| 7.8 | `fig7_8_proyecciones_xy` | Proyecciones $(x,y)$ de las cuatro trayectorias (el rebote cubre densamente su anillo) |
| 7.9 | `fig7_9_OFK_OSK_COFK_COSK` | Las cuatro familias dibujándose a la vez |
| 7.10 | `fig7_10_orbitas_ligadas_marco_J` | (a) órbita planetaria del cap. 8 y (b) órbita de segunda especie, en 3D y en $(x,z)$ |
| 7.11 | `fig7_11_orbitas_criticas` | COFK y COSK con $E=E_U(1-10^{-9})$, enrollándose en torno a $r_U$ |
| 8.1 | `fig8_1_frecuencias_epiciclicas` | $\Omega_\varphi(r_0)$ y $\Omega_r(r_0)$ al crecer $J$ de 2.4 a 6.0, para cinco cargas |
| 8.2 | `fig8_2_ventana_ISCO_OSCO` | $V_+$ neutro al variar $J$: el mínimo aparece en la ISCO y desaparece en la OSCO |
| 8.3 | `fig8_3_precesion_periastro` | Órbita levemente excéntrica que precesa mientras $r_0$ recorre la ventana, con $\Delta\varphi(r_0)$ al lado |
| 8.4 | `fig8_4_deflexion_vs_b` | $b$ baja de 25 a $b_C$: las trayectorias ($q=-0.2,0,+0.2$) se doblan cada vez más |
| 8.5 | `fig8_5_trayectorias_deflectadas` | Las nueve trayectorias y la capturada ($b=4.6$) avanzan a la vez |
| 8.6 | `fig8_6_orbita_critica_bC` | $b(r)$ y su mínimo al variar $\sigma$, con $b_C(\sigma)$ exacto y lineal |
| 8.7 | `fig8_7_retardo_shapiro` | $\Delta t_S(r_0)$ exacto, de campo débil y con $\gamma=0$, junto al efecto de la carga |
| 8.8 | `fig8_8_orbitas_fuera_ecuador` | Anillos circulares de cada $q$ que recorren la ventana ISCO→OSCO a su altura $z$, con $\delta(r)$ al lado |
| A.1 | `figA_1_potencial_fotones` | $V(r)=K^2B/r^2$ al barrer $E^2$: $r_F$ (OSK) y $r_D$ (OFK) se funden en $E_U^2$ |
| A.2 | `figA_2_fotones_OFK` | Fotones OFK: (a) lejos de $b_U$; (b) $b=b_U(1+10^{-2,-4,-6})$, con vueltas alrededor de $r_U$ |
| A.3 | `figA_3_fotones_OSK` | Rosetas OSK entre $r_F$ y $r_f\lesssim r_-$ para $E^2=2.4$, 2.8 y 2.9 |
| A.4 | `figA_4_fotones_criticos` | COFK (azul) y COSK (rojo) que tienden a $r_U$ desde ambos lados |
| A.5 | `figA_5_zona_captura` | $b<b_U$: los entrantes son capturados y los salientes escapan hacia $r_{++}$ |

## Verificación numérica contra los pies de figura

Cada script imprime sus valores de control. Todos coinciden con la tesina:

| Fig. | Valor de la tesina | Valor recalculado |
|---|---|---|
| 2.x | $r_-=0.3974$, $r_+=1.8103$, $r_{++}=17.7923$ | 0.397391, 1.810343, 17.792266 |
| 3.1 / 7.6 | $r_U\approx3.0012$, $E_U\approx0.9207$; $r_1\approx2.3152$, $r_2\approx4.6637$ ($E=0.85$) | 3.001249, 0.920708; 2.31516, 4.66369 |
| 3.2 | banda cargada $[53.0^\circ,136.2^\circ]$ | $[52.96^\circ,136.19^\circ]$ |
| 4.2 / 5.x | $r_p\simeq20.21$, $r_a\simeq28.60$, $\theta_c=69.0^\circ$, brecha $23.9^\circ$ | 20.208, 28.600, $68.99^\circ$, $23.93^\circ$ |
| 6.1 | forma cerrada = cuadratura | $\max\lvert\Delta\varphi\rvert=1.0\times10^{-5}$; $\theta$ rotado vs. cerrado: $10^{-15}$ |
| 6.2 | $r_1\simeq0.39734$, $r_2\simeq2.185$; cruces en $\lambda\simeq0.68,\ 1.33,\ 2.01$ | 0.39734, 2.1850; 0.684, 1.330, 2.011 |
| 7.1 | $E_U\approx0.662$, $E_2\approx1.244$ | ceros del discriminante: 0.662166, 1.24458 |
| 7.3 | $q\simeq-12.2$ | $-12.20$ |
| 7.7 | rebote entre 0.397 y 2.185; mínimo de la dispersión en 5.678 | 0.39734, 2.18496, 5.67784 |
| 7.10(a) | $r\in[12.731,\,24.829]$, $\delta\simeq-11.3^\circ$ | 12.731, 24.829, $11.31^\circ$ |
| 7.11 | COFK ≃4.4 vueltas, COSK ≃2.2 | 4.4 y 2.1 (hasta $r_+$) |
| 8.2 | ISCO 5.973, OSCO 24.67 | 5.9732, 24.674 |
| 8.3 | acuerdo epicíclico–integración ∼0.03 % | $\le0.002\,\%$ en $r_0=9.2,\ 12.5,\ 16.7$ (con excentricidad menor) |
| 8.4 | $b_C=5.035,\ 5.140,\ 5.244$; $+8.0\,\%$ / $-7.1\,\%$ en $b=6$, $\pm2.8\,\%$ en $b=25$ | 5.0346, 5.1397, 5.2441; +8.0 / −7.1; ±2.8 |
| 8.5 | $\delta\varphi(b=6)=1.792,\ 1.692,\ 1.601$ | 1.792, 1.692, 1.601 |
| 8.7 | aporte de la quintaesencia ≈ $6M$ | 5.86 $M$ en $r_0=10$ |
| A.1 | $r_U\approx2.712$, $E_U^2\approx2.909$; $r_F=2.222$, $r_D=3.629$ ($E^2=2.4$) | 2.7119, 2.9090; 2.222 y 3.629 |

**Nota sobre la Fig. 8.5:** la errata que señalaba la guía antigua de G01–G12 ($\delta\varphi=1.477$ en vez de $1.407$ con $b=6.5$) ya no aplica. La figura final usa $b=6,\ 8,\ 12$, y sus valores en $b=6$ están verificados en la tabla.

## Relación con las animaciones antiguas (G01–G12)

Las 12 animaciones de `Presentación/gifsmp4/` siguen sirviendo, sobre todo **G12 (torque y $\vec{\mathcal J}$)**, que no tiene figura equivalente en la tesina. Equivalencias aproximadas:

| Antigua | Nueva |
|---|---|
| G01/G02 | `fig2_3`, `fig2_5` |
| G03 | `fig3_1` |
| G04 | `fig4_2` |
| G05 | `fig5_1` |
| G06 | `fig4_1` |
| G07 | `fig7_9` |
| G08 | `fig8_3` |
| G09 | `fig8_2` |
| G10 | `fig8_4` |
| G11 | `fig7_11` |
