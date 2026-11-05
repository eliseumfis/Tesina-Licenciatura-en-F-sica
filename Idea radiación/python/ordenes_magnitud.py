# -*- coding: utf-8 -*-
"""Ordenes de magnitud: proton y electron alrededor de los agujeros negros de los QPOs, y
comparacion de los terminos de la autofuerza con los parametros de la tesina.
Escribe ../resultados/ordenes_magnitud.json y lo imprime en forma de tabla."""
import json
import os
import numpy as np
import radiacion_modelo as R

AQUI = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(AQUI, "..", "resultados")
os.makedirs(RES, exist_ok=True)
out = {}

# ---------------------------------------------------------------- 1. constantes
qm_p = R.carga_especifica(R.E_CH, R.M_P); qm_e = R.carga_especifica(R.E_CH, R.M_E)
print(f"q/m proton = {qm_p:.4e},  q/m electron = {qm_e:.4e}")
out["q_sobre_m"] = {"proton": qm_p, "electron": qm_e}

# ---------------------------------------------------------------- 2. QPOs (modelo qQ de la Parte observacional)
# medianas del ajuste 'qQ' (resumen_qpos.json): k ~ -1.46, r ~ 7.24 M (GRO J1655-40)
fuentes = {"GRO J1655-40": 5.4, "XTE J1550-564": 9.1, "GRS 1915+105": 12.4}
k, r_qpo = -1.46, 7.24
ri = R.isco(k)
E0, J0, ut0, uph0, Om0 = R.circular(r_qpo, k)
print(f"\nModelo qQ: k = {k}, r_QPO = {r_qpo} M, r_ISCO(k) = {ri:.4f} M, Omega M = {Om0:.5f}")
out["qpo"] = {"k": k, "r": r_qpo, "r_isco": ri, "Omega": Om0, "fuentes": {}}
for nom, Msol in fuentes.items():
    d = {}
    for part, (qc, m) in {"proton": (R.E_CH, R.M_P), "electron": (-R.E_CH, R.M_E)}.items():
        eps = R.epsilon(qc, m, Msol)
        Q_M = k/R.carga_especifica(qc, m)          # Q/M necesario para k = -1.46 (signo incluido)
        tM = Msol*R.TSUN                            # GM/c^3 en s
        res = {"eps": eps, "Q_sobre_M": Q_M, "Q_coulomb": Q_M*Msol*R.M_SUN*np.sqrt(R.G_N/R.K_C)}
        for modelo in ("LL", "dip"):
            P = -R.dEdt(r_qpo, k, eps=eps, modelo=modelo)            # perdida por unidad de masa (c^2 / (GM/c^3))
            Porb = 2*np.pi/Om0
            dE_orb = P*Porb                                           # en unidades de m c^2
            dr_orb = dE_orb/R.dEc_dr(r_qpo, k)                         # en M
            # deriva relativa de la frecuencia: (dOmega/dr)(dr/dt)/Omega
            h = 1e-5
            dlnO = (np.log(R.circular(r_qpo + h, k)[4]) - np.log(R.circular(r_qpo - h, k)[4]))/(2*h)
            nudot = dlnO*R.drdt(r_qpo, k, eps=eps, modelo=modelo)/tM      # 1/s
            T, _ = R.t_inspiral(r_qpo, k, eps=eps, modelo=modelo)
            T10, _ = R.t_inspiral(10., k, eps=eps, modelo=modelo)
            res[modelo] = {"dE_por_orbita_mc2": dE_orb, "dJ_por_orbita": dE_orb/Om0, "dr_por_orbita_M": dr_orb,
                           "nupunto_sobre_nu_por_s": nudot, "T_isco_s": T*tM, "T_isco_anios": T*tM/R.ANIO,
                           "T_isco_desde_10M_anios": T10*tM/R.ANIO, "potencia_W": P*m*R.C**2/tM}
        # Smith-Will: fuerza conservativa ~ eps/r^3 frente a la gravedad efectiva (1-k)/r^2
        res["smith_will_relativo"] = eps/((1 - k)*r_qpo)
        d[part] = res
    out["qpo"]["fuentes"][nom] = d

print(f"\n{'fuente':16s}{'part.':10s}{'eps':>11s}{'Q/M':>11s}{'dE/orb [mc2]':>14s}{'dr/orb [M]':>12s}"
      f"{'nudot/nu [1/s]':>15s}{'T_ISCO LL [a]':>15s}{'T_ISCO dip [a]':>15s}")
for nom, d in out["qpo"]["fuentes"].items():
    for part, v in d.items():
        print(f"{nom:16s}{part:10s}{v['eps']:11.3e}{v['Q_sobre_M']:11.3e}{v['dip']['dE_por_orbita_mc2']:14.3e}"
              f"{v['dip']['dr_por_orbita_M']:12.3e}{v['dip']['nupunto_sobre_nu_por_s']:15.3e}"
              f"{v['LL']['T_isco_anios']:15.3e}{v['dip']['T_isco_anios']:15.3e}")
v = out["qpo"]["fuentes"]["GRO J1655-40"]
print(f"\nGRO J1655-40: Q para k=-1.46 con protones = {v['proton']['Q_coulomb']:.3e} C, "
      f"con electrones = {v['electron']['Q_coulomb']:.3e} C")
print(f"potencia radiada por un proton: {v['proton']['dip']['potencia_W']:.3e} W, "
      f"electron: {v['electron']['dip']['potencia_W']:.3e} W")

# ---------------------------------------------------------------- 3. jerarquia de terminos con parametros de la tesina
# Cap. 8: Q = 0.3, gamma = 0.001 (con gamma = 0.05 no hay orbitas circulares estables)
print("\nJerarquia de terminos (por eps = 1), dE/dt en la orbita circular:")
print(f"{'caso':34s}{'r':>6s}{'r_ISCO':>8s}{'LL':>12s}{'Ricci(Q)':>12s}{'Ricci(gam)':>12s}{'dipolar':>12s}")
out["jerarquia"] = []
casos = [("Cap. 8, q = +0.5 (k = +0.15)", 0.15, 0.3, 1e-3, 9.16),
         ("Cap. 8, q = -0.5 (k = -0.15)", -0.15, 0.3, 1e-3, 9.16),
         ("Cap. 8, k = -1.46 (QPOs)", -1.46, 0.3, 1e-3, 9.16),
         ("astrofisico, k = -1.46, Q = gam = 0", -1.46, 0., 0., 7.24)]
for nom, kk, Qh, G, rr in casos:
    ut = R.circular(rr, kk, Qh, G)[2]
    LL = R.dEdt(rr, kk, Qh, G, 1., "LL")
    RQ = R.dEdtau_Ric(rr, kk, Qh, 0., 1.)/ut
    RG = (R.dEdtau_Ric(rr, kk, 0., G, 1.) if G else 0.)/ut
    dip = R.dEdt(rr, kk, Qh, G, 1., "dip")
    ri_ = R.isco(kk, Qh, G)
    print(f"{nom:34s}{rr:6.2f}{ri_:8.3f}{LL:12.3e}{RQ:12.3e}{RG:12.3e}{dip:12.3e}")
    out["jerarquia"].append(dict(caso=nom, k=kk, Q=Qh, gamma=G, r=rr, r_isco=ri_, LL=LL, Ricci_Q=RQ,
                                 Ricci_gamma=RG, dipolar=dip))

with open(os.path.join(RES, "ordenes_magnitud.json"), "w", encoding="utf-8") as fh:
    json.dump(out, fh, indent=1, ensure_ascii=False)
print("\n-> resultados/ordenes_magnitud.json")
