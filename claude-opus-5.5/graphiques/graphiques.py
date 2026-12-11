#!/usr/bin/env python3
"""Graphiques de l'étape 5 (reprise par Claude Opus 5.5).

Lit les mesures brutes de ../mesures/ et les extraits ONE-View (dossiers
d'expérience complets sous results/, hors git ; les valeurs extraites sont
recopiées dans maqao_boucle_force.csv, ce qui permet de refaire la figure 5
sans eux). Écrit les PNG et les CSV des valeurs tracées dans ce dossier.

usage : python3 graphiques.py
"""
import csv
import glob
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import pandas as pd

ICI = os.path.dirname(os.path.abspath(__file__))
MES = os.path.join(ICI, "..", "mesures")
REPO = os.path.abspath(os.path.join(ICI, "..", "..", "..", ".."))
RES = os.path.join(REPO, "results", "optim-llm")

# palette de référence (dataviz, mode clair) : 4 premiers emplacements, ordre validé
BLEU, ORANGE, AQUA, JAUNE = "#257de0", "#f47230", "#00b894", "#f2a600"
ENCRE, ENCRE2, GRILLE, AXE, NEUTRE = "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#efefef"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10, "text.color": ENCRE,
    "axes.edgecolor": AXE, "axes.labelcolor": ENCRE2, "axes.linewidth": 0.8,
    "xtick.color": ENCRE2, "ytick.color": ENCRE2, "axes.spines.top": False,
    "axes.spines.right": False, "figure.facecolor": "white", "axes.facecolor": "white",
    "savefig.dpi": 200, "legend.frameon": False,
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


def fr(x, nd=1):
    return f"{x:.{nd}f}".replace(".", ",").replace("-", "−")


def sg(x, nd=1):
    return ("+" if x > 0 else "") + fr(x, nd)


def axe_fr(ax, axis="x", nd=0):
    f = matplotlib.ticker.FuncFormatter(lambda v, _: fr(v, nd))
    (ax.xaxis if axis == "x" else ax.yaxis).set_major_formatter(f)


def grille(ax, axis="x"):
    ax.grid(axis=axis, color=GRILLE, linewidth=0.8)
    ax.set_axisbelow(True)


def mediane(df, version, q="t_total"):
    return df[df.version == version][q].median()


def enregistre(fig, nom):
    fig.savefig(os.path.join(ICI, nom), bbox_inches="tight")
    plt.close(fig)
    print("écrit", nom)


def barres_empilees(ax, lignes, df):
    """Barres horizontales empilées par phase ; renvoie le total par ligne."""
    totaux = []
    for y, v in enumerate(lignes):
        gauche = 0.0
        for q, _, c in PHASES:
            w = mediane(df, v, q)
            ax.barh(y, w, left=gauche, height=0.62, color=c, edgecolor="white", linewidth=1.5)
            gauche += w
        totaux.append(mediane(df, v))
    return totaux


# ---------------------------------------------------------------- figure 1
abl = pd.read_csv(os.path.join(MES, "ablation.csv"))
cc = pd.read_csv(os.path.join(MES, "chaine_origine_v17t.csv"))   # origine, v01 ... v16, v17t, CPU 6 réservé
chaine = ["origine"] + [f"v{i:02d}" for i in range(1, 17)] + ["v17t"]
n_pass = cc[cc.version == "v16"].run.nunique()
fig, ax = plt.subplots(figsize=(10, 7.6))
tot = barres_empilees(ax, chaine, cc)
t0 = tot[0]
etiq = ["miniMD d'origine"] + [NOMS[v] for v in chaine[1:]]
for y, t in enumerate(tot):
    ax.text(t + 0.15, y, f"{fr(t, 2)} s   ×{fr(t0 / t, 2)}", va="center", fontsize=9, color=ENCRE)
ax.set_yticks(range(len(chaine)), etiq)
ax.invert_yaxis()
ax.set_xlim(0, t0 * 1.22)
ax.set_xlabel(f"temps de la boucle de simulation, t_total (s) — médiane de {n_pass} exécutions")
axe_fr(ax)
grille(ax)
# séparations : Fable / Opus, puis variante tolérante
for yl, haut, bas in [(11.5, "Claude Fable 5.2 (v01 à v11)", "Claude Opus 5.5 (v12 à v17t)"),
                      (16.5, "versions strictes (T, U, P identiques à miniMD)", "variante tolérante (écart < 1 %)")]:
    ax.axhline(yl, color=AXE, linewidth=0.8)
    ax.text(t0 * 1.21, yl - 0.15, haut, ha="right", va="bottom", fontsize=9, color=ENCRE2)
    ax.text(t0 * 1.21, yl + 0.15, bas, ha="right", va="top", fontsize=9, color=ENCRE2)
ax.legend(handles=[Patch(color=c, label=l) for _, l, c in PHASES], loc="center right", ncol=1, fontsize=9)
ax.set_title("miniMD, cas du groupe (4 M d'atomes, 20 pas) : optimisations ajoutées une à une",
             loc="left", fontsize=12, color=ENCRE)
fig.text(0.01, -0.01, f"Une seule série alternée (« chaine_origine_v17t », 11 déc. 2026, CPU 6 réservé, {n_pass} passages, 1 processus, "
         "1 thread). Accélération par rapport à miniMD d'origine.\nv17t : T, U, P à moins de 1e-5 près (précision mixte) ; "
         "toutes les autres versions : identiques à miniMD.", fontsize=8, color=ENCRE2)
enregistre(fig, "fig1_chaine_origine_v17t.png")
ptc = cc.pivot_table(index="run", columns="version", values="t_total")
pd.DataFrame({"version": etiq, **{q: [mediane(cc, v, q) for v in chaine] for q, _, _ in PHASES},
              "t_total": tot, "acceleration": [t0 / t for t in tot],
              "gain_vs_precedente_pct": [None] + [100 * ((ptc[v] / ptc[p]).median() - 1)
                                                  for p, v in zip(chaine, chaine[1:])]}).to_csv(
    os.path.join(ICI, "fig1_donnees.csv"), index=False)

# ---------------------------------------------------------------- figure 2
ch = pd.read_csv(os.path.join(MES, "chaine_v11_v17t.csv"))
ordre = ["v11", "v12", "v13", "v14", "v15", "v16", "v17t", "v16t"]
fig, ax = plt.subplots(figsize=(10, 4.6))
tot = barres_empilees(ax, ordre, ch)
pt = ch.pivot_table(index="run", columns="version", values="t_total")
prec = {"v12": "v11", "v13": "v12", "v14": "v13", "v15": "v14", "v16": "v15", "v17t": "v16", "v16t": "v16"}
lignes2 = []
for y, v in enumerate(ordre):
    if v in prec:
        g = 100 * ((pt[v] / pt[prec[v]]).median() - 1)
        txt = f"{sg(g)} % vs {prec[v]}"
    else:
        g, txt = None, f"{fr(tot[y], 2)} s (référence)"
    ax.text(tot[y] + 0.03, y, txt, va="center", fontsize=9, color=ENCRE)
    lignes2.append({"version": v, "t_total": tot[y], "gain_vs_precedente_pct": g})
noms2 = [NOMS.get(v, v) for v in ordre[:-1]] + ["v16 + élagage (tolérante, variante)"]
ax.set_yticks(range(len(ordre)), noms2)
ax.invert_yaxis()
ax.axhline(6.5, color=AXE, linewidth=0.8)
ax.set_xlim(0, max(tot) * 1.25)
ax.set_xlabel("t_total (s) — médiane de 10 exécutions")
axe_fr(ax, nd=1)
grille(ax)
ax.legend(handles=[Patch(color=c, label=l) for _, l, c in PHASES], loc="upper center", bbox_to_anchor=(0.45, -0.16),
          fontsize=9, ncol=4)
ax.set_title("De la v11 à la v17t : apport de chaque version par rapport à la précédente",
             loc="left", fontsize=12, color=ENCRE)
fig.text(0.01, -0.13, "Série « chaine_v11_v17t » (11 déc. 2026), CPU 6 réservé, 10 passages ; écart = médiane, passage par passage, "
         "du rapport à la version précédente (CV 0,3 à 0,6 %).\nTotal v11 → v16 : −9,7 % (stricte) ; v11 → v17t : −15,9 %.",
         fontsize=8, color=ENCRE2)
enregistre(fig, "fig2_chaine_v11_v17t.png")
pd.DataFrame(lignes2).to_csv(os.path.join(ICI, "fig2_donnees.csv"), index=False)

# ---------------------------------------------------------------- figure 3
t_or = mediane(abl, "origine")
i_or = abl[abl.version == "origine"].init_s.median()
seuls = [("seul_v02v03", "v02 + v03 noyau de force AVX2"), ("seul_v02", NOMS["v02"]), ("seul_v14", NOMS["v14"]),
         ("seul_v05", NOMS["v05"]), ("seul_v09", NOMS["v09"]), ("seul_v08", NOMS["v08"]),
         ("seul_v07", NOMS["v07"]), ("seul_v11", NOMS["v11"]), ("seul_v01", NOMS["v01"])]
g3 = [100 * (1 - mediane(abl, v) / t_or) for v, _ in seuls]
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(11, 4.4), gridspec_kw={"width_ratios": [2.2, 1]})
ax.axvspan(0, 2, color=NEUTRE, zorder=0)
ax.text(1, -0.55, "bruit ≈ 2 %", ha="left", va="bottom", fontsize=8, color=ENCRE2)
for y, g in enumerate(g3):
    ax.barh(y, g, height=0.62, color=BLEU)
    ax.text(g + 0.6, y, f"−{fr(g)} %", va="center", fontsize=9)
ax.set_yticks(range(len(seuls)), [n for _, n in seuls])
ax.invert_yaxis()
ax.set_xlim(0, 46)
ax.set_xlabel("réduction de t_total par rapport à miniMD d'origine (%)")
grille(ax)
ax.set_title("Chaque optimisation appliquée seule à miniMD d'origine", loc="left", fontsize=12)
# initialisation
inits = [("origine", "miniMD d'origine"), ("seul_v01", "+ v01 seule"), ("seul_v11", "+ v11 seule")]
iv = [abl[abl.version == v].init_s.median() for v, _ in inits]
for y, t in enumerate(iv):
    ax2.barh(y, t, height=0.55, color=ENCRE2 if y == 0 else BLEU)
    ax2.text(t + 0.4, y, f"{fr(t)} s", va="center", fontsize=9)
ax2.set_yticks(range(3), [n for _, n in inits])
ax2.invert_yaxis()
ax2.set_xlim(0, 25)
ax2.set_xlabel("temps d'initialisation (s), hors t_total")
grille(ax2)
ax2.set_title("Effet sur l'initialisation", loc="left", fontsize=12)
fig.text(0.01, -0.06, "Série « ablation » (CPU 0, 5 passages) ; miniMD d'origine : t_total 14,22 s. "
         "Les gains sous 2 % (zone grise) ne se distinguent pas du bruit : trois versions au noyau de force identique à l'origine "
         "sortent à −1,8 %.\nv03, v04, v06, v10, v12, v15 ne s'appliquent pas seules (elles supposent le noyau AVX2 ou les nouvelles listes) ; "
         "v02 + v03 sont mesurées ensemble.", fontsize=8, color=ENCRE2)
fig.tight_layout()
enregistre(fig, "fig3_gain_seul.png")
pd.DataFrame({"optimisation": [n for _, n in seuls], "reduction_t_total_pct": g3}).to_csv(
    os.path.join(ICI, "fig3_donnees.csv"), index=False)

# ---------------------------------------------------------------- figure 4
def gain(a, b, df=abl):
    return 100 * (1 - mediane(df, a) / mediane(df, b))

rangs = {v: -100 * ((ptc[v] / ptc[p]).median() - 1) for p, v in zip(chaine, chaine[1:])}
seule = {k: 100 * (1 - mediane(abl, f"seul_{k}") / t_or) for k in ["v01", "v02", "v05", "v07", "v08", "v09", "v11", "v14"]}
retiree = {k: -gain(f"sans_{k}", "chaine_v16") for k in ["v01", "v07", "v08", "v09", "v10", "v11", "v14", "v15"]}
cles = [f"v{i:02d}" for i in range(1, 17)] + ["v17t"]
fig, ax = plt.subplots(figsize=(10, 7))
ax.axvspan(-2, 2, color=NEUTRE, zorder=0)
ax.axvline(0, color=AXE, linewidth=0.8)
series = [(seule, "seule sur miniMD d'origine", BLEU, "o"), (rangs, "à son rang (ajoutée à la précédente)", ORANGE, "s"),
          (retiree, "perte si on la retire de la v16", AQUA, "D")]
dec = {0: -0.2, 1: 0.0, 2: 0.2}
for k, (d, lab, c, m) in enumerate(series):
    ys = [cles.index(c_) + dec[k] for c_ in d]
    ax.scatter(list(d.values()), ys, s=46, color=c, marker=m, edgecolor="white", linewidth=1.2, zorder=3, label=lab)
ax.set_yticks(range(len(cles)), [NOMS[c] for c in cles])
ax.invert_yaxis()
ax.set_xlabel("réduction de t_total due à l'optimisation (%)")
axe_fr(ax)
grille(ax)
ax.legend(loc="lower right", fontsize=9)
ax.text(0, -0.9, "bruit ±2 %", ha="center", fontsize=8, color=ENCRE2)
ax.set_title("Trois mesures de chaque optimisation : seule, à son rang, retirée de la version finale",
             loc="left", fontsize=12)
fig.text(0.01, -0.02, "Seule et retirée : série « ablation » (CPU 0, 5 passages). À son rang : série « chaine_origine_v17t » (CPU 6 réservé), "
         "rapport apparié passage par passage.\n"
         "Les gains ne s'additionnent pas : v14 vaut 17 % seule mais 4 % à son rang ; v08 ne vaut presque rien seule mais coûte 3,6 % "
         "si on la retire.\nPoints absents : mesure impossible (l'optimisation dépend des précédentes ou a été réécrite ensuite).",
         fontsize=8, color=ENCRE2)
enregistre(fig, "fig4_trois_mesures.png")
pd.DataFrame({"version": cles, "seule_pct": [seule.get(c) for c in cles], "a_son_rang_pct": [rangs.get(c) for c in cles],
              "retiree_de_v16_pct": [retiree.get(c) for c in cles]}).to_csv(os.path.join(ICI, "fig4_donnees.csv"), index=False)

# ---------------------------------------------------------------- figure 5 (MAQAO)
SOURCES = [("miniMD d'origine", "claude-fable-5/maqao/ov_ref", 1, 21), ("v07", "claude-fable-5/maqao/ov_v07", 4, 21),
           ("v08", "claude-fable-5/maqao/ov_v08", 4, 21), ("v09", "claude-fable-5/maqao/ov_v09", 4, 21),
           ("v10", "claude-fable-5/maqao/ov_v10", 4, 21), ("v11", "claude-fable-5/maqao/ov_v11", 4, 21),
           ("v15", "opus/maqao/ov_v15", 4, 21), ("v16", "opus/maqao/ov_v16_n40", 4, 41),
           ("v17t", "opus/maqao/ov_v17t_n40", 8, 41)]
fcsv = os.path.join(ICI, "maqao_boucle_force.csv")
lignes = []
if os.path.isdir(os.path.join(RES, SOURCES[0][1])):
    for nom, xp, paires, appels in SOURCES:
        f = os.path.join(RES, xp, "shared", "run_0", "expert_loops.csv")
        rows = list(csv.DictReader(open(f), delimiter=";"))
        rows = [r for r in rows if ("ForceLJ" in r["Source Function"] or "compute_halfneigh" in r["Source Function"])
                and r["Level"] in ("Innermost", "Single")]
        r = max(rows, key=lambda r: float(r["Max Time Over Threads (s)"]))
        lignes.append({"version": nom, "boucle": r["ID"], "temps_s": float(r["Max Time Over Threads (s)"]),
                       "appels_force": appels, "paires_par_iteration": paires, "cqa_cycles": float(r["CQA cycles"]),
                       "vectorisation_pct": float(r["Vectorization Ratio (%)"])})
    pd.DataFrame(lignes).to_csv(fcsv, index=False)
mq = pd.read_csv(fcsv)
mq["ms_par_appel"] = 1000 * mq.temps_s / mq.appels_force
mq["cycles_par_paire"] = mq.cqa_cycles / mq.paires_par_iteration
fig, axs = plt.subplots(1, 3, figsize=(12, 4.4), sharey=True)
ys = range(len(mq))
pan = [("ms_par_appel", "temps de la boucle par calcul de force (ms)", 0, "{} ms"),
       ("cycles_par_paire", "coût estimé par CQA (cycles par paire)", 2, "{}"),
       ("vectorisation_pct", "vectorisation de la boucle (%)", 0, "{} %")]
for ax, (col, titre, nd, f_) in zip(axs, pan):
    for y, v in zip(ys, mq[col]):
        ax.barh(y, v, height=0.62, color=BLEU)
        ax.text(v + mq[col].max() * 0.02, y, f_.format(fr(v, nd)), va="center", fontsize=8.5)
    ax.set_xlim(0, mq[col].max() * 1.3)
    ax.set_title(titre, loc="left", fontsize=10.5)
    grille(ax)
    axe_fr(ax, nd=0)
axs[0].set_yticks(list(ys), mq.version)
axs[0].invert_yaxis()
fig.suptitle("La boucle la plus chaude dans MAQAO ONE-View : le calcul des forces Lennard-Jones",
             x=0.01, ha="left", fontsize=12)
fig.text(0.01, -0.07, "Boucle la plus coûteuse de ForceLJ dans chaque profil (expert_loops.csv). Profils de Claude Fable 5.2 (origine, v07 à v11, "
         "26 nov.) et de Claude Opus 5.5 (v15, v16, v17t, déc.),\nsessions différentes : comparer les ordres de grandeur. CQA est calculé "
         "pour Raptor Lake (pas de modèle Arrow Lake dans MAQAO 2026.1) et suppose les données dans le cache L1.\nPaires par itération : "
         "1 (origine, scalaire), 4 (noyau AVX2 en double), 8 (v17t, simple précision).", fontsize=8, color=ENCRE2)
fig.tight_layout()
enregistre(fig, "fig5_maqao_boucle_force.png")

# ---------------------------------------------------------------- figure 6 (v14 expliquée)
v14 = [("temps de la boucle de force (MAQAO)", 11.26, 8.75), ("coût statique CQA (cycles par itération)", 6.5, 6.5),
       ("cycles de ForceLJ::compute (perf)", 65.0, 54.2), ("erreurs de prédiction de branchement (perf)", 686, 442),
       ("défauts de cache L1 en lecture (perf)", 93, 136)]
fig, ax = plt.subplots(figsize=(9.5, 3.6))
for y, (n, a, b) in enumerate(v14):
    idx = 100 * b / a
    ax.barh(y, idx, height=0.6, color=BLEU)
    ax.text(idx + 2, y, f"{fr(idx, 0)}", va="center", fontsize=9)
ax.axvline(100, color=ENCRE2, linewidth=1)
ax.set_yticks(range(len(v14)), [n for n, _, _ in v14])
ax.invert_yaxis()
ax.set_xlim(0, 165)
ax.set_xlabel("miniMD d'origine + v14 seule, indice (origine = 100)")
grille(ax)
ax.set_title("Pourquoi la v14 accélère le calcul des forces de miniMD d'origine", loc="left", fontsize=12)
fig.text(0.01, -0.1, "Même code machine (CQA identique), mais un tiers d'erreurs de prédiction en moins sur le test "
         "« rsq < rayon de coupure » : avec des cases plus fines,\nles listes, rangées case par case, alternent moins entre voisins "
         "proches et voisins de la peau. Les défauts de cache augmentent : ce n'est pas la localité.", fontsize=8, color=ENCRE2)
enregistre(fig, "fig6_v14_maqao_perf.png")
pd.DataFrame([{"mesure": n, "origine": a, "origine_plus_v14": b, "indice": 100 * b / a} for n, a, b in v14]).to_csv(
    os.path.join(ICI, "fig6_donnees.csv"), index=False)
