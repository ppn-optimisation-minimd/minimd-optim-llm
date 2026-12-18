#!/usr/bin/env python3
"""Gains de l'étude d'ablation à -s 100 -n 60 (CPU 6 réservé, 5 passages alternés).

Lit ablation_n60.csv et chaine_n60_resume.csv ; écrit ablation_n60_resume.csv :
pour chaque optimisation, gain sur t_total appliquée seule à miniMD d'origine,
ajoutée à son rang dans la chaîne, et retirée de la v16 (médianes).
"""
import os

import pandas as pd

ICI = os.path.dirname(os.path.abspath(__file__))
d = pd.read_csv(os.path.join(ICI, "ablation_n60.csv"))
med = d.groupby("version").t_total.median()
cv = d.groupby("version").t_total.agg(lambda s: 100 * s.std() / s.mean())
chaine = pd.read_csv(os.path.join(ICI, "chaine_n60_resume.csv")).set_index("version")
o, v16 = med["origine"], med["v16"]
lignes = []
for k in ["v01", "v02", "v02v03", "v05", "v07", "v08", "v09", "v10", "v11", "v14", "v15"]:
    seul = 100 * (med[f"seul_{k}"] - o) / o if f"seul_{k}" in med else None
    retire = 100 * (v16 - med[f"sans_{k}"]) / med[f"sans_{k}"] if f"sans_{k}" in med else None
    if k == "v02v03":
        rang = 100 * (chaine.t_total["v03"] - chaine.t_total["v01"]) / chaine.t_total["v01"]
    else:
        rang = chaine.gain_vs_precedente_pct[k]
    lignes.append({"optimisation": k, "seule_sur_origine_pct": seul, "a_son_rang_pct": rang, "retiree_de_v16_pct": retire})
r = pd.DataFrame(lignes).round(2)
r.to_csv(os.path.join(ICI, "ablation_n60_resume.csv"), index=False)
print(r.to_string(index=False))
print(f"CV maximal de la série : {cv.max():.2f} %")
