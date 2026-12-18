#!/usr/bin/env python3
"""Figures de la chaîne complète de miniMD sur une seule commande (-s 100 -n 60).

Lit chaine_n60.csv (série de temps alternée, CPU 6 réservé) et les extraits
ONE-View maqao/<version>/ ; écrit les PNG et
les CSV des valeurs tracées dans ce dossier.
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import pandas as pd

ICI = os.path.dirname(os.path.abspath(__file__))

MQ = os.path.join(ICI, "maqao")

BLEU, ORANGE, AQUA, JAUNE = "#257de0", "#f47230", "#00b894", "#f2a600"
ENCRE, ENCRE2, GRILLE, AXE = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "text.color": ENCRE,
    "axes.edgecolor": AXE, "axes.labelcolor": ENCRE2, "axes.linewidth": 0.8,
    "xtick.color": ENCRE2, "ytick.color": ENCRE2, "axes.spines.top": False,
    "axes.spines.right": False, "figure.facecolor": "white", "savefig.dpi": 200, "legend.frameon": False,
})
NOMS = {
    "v01": "v01 croissance des tableaux", "v02": "v02 force vectorisée (omp simd)",
    "v03": "v03 noyau AVX2", "v04": "v04 atomes sur 4 réels", "v05": "v05 listes rangées par case",
    "v06": "v06 listes bout à bout", "v07": "v07 intégration à plat", "v08": "v08 intégration fusionnée",
    "v09": "v09 tri spatial initial", "v10": "v10 préchargement", "v11": "v11 grandes pages",
    "v12": "v12 test sur 8 candidats", "v13": "v13 listes en parallèle (S2)", "v14": "v14 cases plus petites",
    "v15": "v15 σ² au numérateur", "v16": "v16 correctif threads", "v17t": "v17t précision mixte (tolérante)",
}
PHASES = [("t_force", "calcul des forces", BLEU), ("t_neigh", "listes de voisins", ORANGE),
          ("t_comm", "communication", AQUA), ("t_other", "intégration et reste", JAUNE)]
CHAINE = ["origine"] + [f"v{i:02d}" for i in range(1, 17)] + ["v17t"]
ETIQ = ["miniMD d'origine"] + [NOMS[v] for v in CHAINE[1:]]


def fr(x, nd=1):
    return f"{x:.{nd}f}".replace(".", ",").replace("-", "−")


def axe_fr(ax, nd=0):
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: fr(v, nd)))


def grille(ax):
    ax.grid(axis="x", color=GRILLE, linewidth=0.8)
    ax.set_axisbelow(True)


def separations(ax, xmax):
    for yl, haut, bas in [(11.5, "Claude Fable 5.2 (v01 à v11)", "Claude Opus 5.5 (v12 à v17t)"),
                          (16.5, "versions strictes (T, U, P identiques à miniMD)", "variante tolérante (écart < 1 %)")]:
        ax.axhline(yl, color=AXE, linewidth=0.8)
        ax.text(xmax, yl - 0.15, haut, ha="right", va="bottom", fontsize=9, color=ENCRE2)
        ax.text(xmax, yl + 0.15, bas, ha="right", va="top", fontsize=9, color=ENCRE2)


# ------------------------------------------------------------ temps (série)
df = pd.read_csv(os.path.join(ICI, "chaine_n60.csv"))
df = df[df.serie == "chaine_n60"]
med = lambda v, q="t_total": df[df.version == v][q].median()
n_pass = df[df.version == "v16"].run.nunique()
assert set(df.cpu.unique()) == {6}, f"exécutions hors du CPU 6 : {df.cpu.unique()}"
piv = df.pivot_table(index="run", columns="version", values="t_total")
tot = [med(v) for v in CHAINE]
t0 = tot[0]
gain_prec = [None] + [100 * ((piv[v] / piv[p]).median() - 1) for p, v in zip(CHAINE, CHAINE[1:])]
cv = [100 * df[df.version == v].t_total.std() / df[df.version == v].t_total.mean() for v in CHAINE]
pd.DataFrame({"version": CHAINE, **{q: [med(v, q) for v in CHAINE] for q, _, _ in PHASES},
              "t_total": tot, "cv_pct": cv, "acceleration": [t0 / t for t in tot],
              "gain_vs_precedente_pct": gain_prec,
              "init_s": [med(v, "init_s") for v in CHAINE], "memoire_Mo": [med(v, "maxrss_ko") / 1024 for v in CHAINE],
              "T": [df[df.version == v]["T"].iloc[0] for v in CHAINE], "U": [df[df.version == v]["U"].iloc[0] for v in CHAINE],
              "P": [df[df.version == v]["P"].iloc[0] for v in CHAINE]}
             ).to_csv(os.path.join(ICI, "chaine_n60_resume.csv"), index=False)

fig, ax = plt.subplots(figsize=(10, 7.6))
for y, v in enumerate(CHAINE):
    g = 0.0
    for q, _, c in PHASES:
        w = med(v, q)
        ax.barh(y, w, left=g, height=0.62, color=c, edgecolor="white", linewidth=1.5)
        g += w
    ax.text(tot[y] + t0 * 0.01, y, f"{fr(tot[y], 2)} s   ×{fr(t0 / tot[y], 2)}", va="center", fontsize=9)
ax.set_yticks(range(len(CHAINE)), ETIQ)
ax.invert_yaxis()
ax.set_xlim(0, t0 * 1.22)
ax.set_xlabel(f"temps de la boucle de simulation, t_total (s) — médiane de {n_pass} exécutions")
axe_fr(ax); grille(ax); separations(ax, t0 * 1.21)
ax.legend(handles=[Patch(color=c, label=l) for _, l, c in PHASES], loc="center right", fontsize=9)
ax.set_title("miniMD, 4 M d'atomes, 60 pas : optimisations ajoutées une à une", loc="left", fontsize=12)
fig.text(0.01, -0.01, f"Une seule série alternée (-i in.param_analyse.miniMD -s 100 -n 60, CPU 6 réservé, {n_pass} passages, "
         "1 processus, 1 thread).\nAccélération par rapport à miniMD d'origine. v17t : écart < 1e-5 sur T, U, P (précision mixte) ; "
         "autres versions : identiques à miniMD.", fontsize=8, color=ENCRE2)
fig.savefig(os.path.join(ICI, "fig_chaine_n60.png"), bbox_inches="tight"); plt.close(fig)

# ------------------------------------------------------------ MAQAO (profils)
lignes = []
for v in CHAINE:
    d = os.path.join(MQ, v)
    if not os.path.isfile(os.path.join(d, "expert_loops.csv")):
        continue
    rows = list(csv.DictReader(open(os.path.join(d, "expert_loops.csv")), delimiter=";"))
    gm = {r[0]: r[2] for r in csv.reader(open(os.path.join(d, "global_metrics.csv")), delimiter=";") if len(r) > 2}
    def chaude(cle):
        r = [x for x in rows if cle(x["Source Function"]) and x["Level"] in ("Innermost", "Single")]
        return max(r, key=lambda x: float(x["Time w.r.t. Wall Time (s)"] or 0))
    f = chaude(lambda s: "ForceLJ" in s)
    n = chaude(lambda s: "Neighbor::build" in s)
    lignes.append({"version": v, "boucle_force": f["ID"], "force_s": float(f["Time w.r.t. Wall Time (s)"]),
                   "force_vect_pct": float(f["Vectorization Ratio (%)"]), "force_chemins": f["Number of paths"],
                   "boucle_voisins": n["ID"], "voisins_s": float(n["Time w.r.t. Wall Time (s)"]),
                   "voisins_vect_pct": float(n["Vectorization Ratio (%)"]), "voisins_chemins": n["Number of paths"],
                   "array_access_eff_pct": float(gm["array_access_efficiency"]), "temps_profil_s": float(gm["profiled_time"])})
mq = pd.DataFrame(lignes)
mq.to_csv(os.path.join(ICI, "maqao_n60_resume.csv"), index=False)
if len(mq):
    et = [dict(zip(CHAINE, ETIQ))[v] for v in mq.version]
    fig, axs = plt.subplots(1, 4, figsize=(15, 7), sharey=True)
    pan = [("force_s", "boucle de force : temps (s)", 1, "{} s", BLEU),
           ("force_vect_pct", "boucle de force : vectorisation (%)", 0, "{} %", BLEU),
           ("voisins_s", "construction des listes : temps (s)", 1, "{} s", ORANGE),
           ("array_access_eff_pct", "Array Access Efficiency (%)", 0, "{} %", ENCRE2)]
    for ax, (col, titre, nd, f_, c) in zip(axs, pan):
        for y, val in enumerate(mq[col]):
            ax.barh(y, val, height=0.62, color=c)
            ax.text(val + mq[col].max() * 0.02, y, f_.format(fr(val, nd)), va="center", fontsize=8)
        ax.set_xlim(0, mq[col].max() * 1.35)
        ax.set_title(titre, loc="left", fontsize=10)
        grille(ax); axe_fr(ax)
    axs[0].set_yticks(range(len(mq)), et)
    axs[0].invert_yaxis()
    fig.suptitle("MAQAO ONE-View sur chaque version (-s 100 -n 60, CPU 6 réservé)", x=0.01, ha="left", fontsize=12)
    fig.text(0.01, -0.03, "Boucle la plus coûteuse de ForceLJ et de Neighbor::build dans chaque profil (expert_loops.csv) ; "
             "Array Access Efficiency : métrique globale.\nCQA est calculé pour Raptor Lake (pas de modèle Arrow Lake dans MAQAO 2026.1).",
             fontsize=8, color=ENCRE2)
    fig.tight_layout()
    fig.savefig(os.path.join(ICI, "fig_maqao_n60.png"), bbox_inches="tight"); plt.close(fig)
print(pd.read_csv(os.path.join(ICI, "chaine_n60_resume.csv"))[["version", "t_total", "cv_pct", "acceleration", "gain_vs_precedente_pct"]].round(3).to_string())
print(mq.round(2).to_string())
