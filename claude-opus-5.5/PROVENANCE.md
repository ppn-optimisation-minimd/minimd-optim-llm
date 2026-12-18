# Provenance

Cette branche reprend miniMD `ref` optimisé par Claude Fable 5.2 (v01 à v11, étape 5) : un second LLM y porte un regard critique et poursuit l'optimisation avec MAQAO et `perf`, guidé par le responsable du volet LLM.
Cette fiche a été ajoutée après coup ; elle ne fait pas partie de ce que le LLM a produit.

| | |
|---|---|
| Modèle | Claude Opus 5.5 (`claude-opus-5-5`, effort `xhigh`) |
| Outil | Claude Code 2.1.337, extension VS Code, session principale du volet LLM, avec deux sous-agents (une recherche bibliographique avec accès web, une vérification indépendante) |
| Date | 9 au 11 décembre 2026 |
| Demandes | six prompts conversationnels, reproduits mot pour mot dans [PROMPTS.md](PROMPTS.md) : reprise critique (algorithme, temps par boucle d'après MAQAO, notes de l'enseignant) ; gain individuel de chaque optimisation ; vérification de la v14 avec MAQAO ; optimisation des fonctions les plus coûteuses ; la boucle la plus chaude d'abord, réécriture de l'algorithme permise, classement strict ou tolérant, cœur réservé aux mesures ; retenir la précision mixte et justifier les choix |
| Choix d'un membre du groupe | deux niveaux de précision (stricte : T, U, P à 1e-6 près ; tolérante : < 1 %) ; une version committée par optimisation ; séquentiel (S1) sans rien rendre impossible pour le parallèle (S2) ; cœur réservé par cgroups, à chaud ; précision mixte retenue comme dernière optimisation |
| Code de départ | `master` (`5fa836c`, v11 de Fable) |
| Périmètre | un processus, un thread (mesures) ; exactitude vérifiée aussi à plusieurs threads et processus |
| Machine | Intel Core Ultra 9 275HX, GCC 16.2.1, Open MPI 5.0.9 ; série finale sur le CPU 6 (cœur performant) réservé aux mesures |

## Contenu

| Élément | Auteur |
|---|---|
| `ref/` : 8 commits après la v11, avec le gain mesuré dans chaque message (étiquettes `v12` à `v16`, `v14t`, `v17t`) | LLM, sans modification humaine |
| [RAPPORT.md](RAPPORT.md) : résultat, classement strict ou tolérant, méthodes passées en revue pour la boucle la plus chaude, justification de la précision mixte, apport de MAQAO, vérification, mesures, limites | LLM |
| [PROMPTS.md](PROMPTS.md) : les demandes mot pour mot, les questions de cadrage et les réponses, ce que chaque demande a déclenché | LLM (texte), demandes humaines citées |
| [ABLATION.md](ABLATION.md) : gain de chaque optimisation seule, à son rang, et retirée de la version finale ; vérification de la v14 avec MAQAO et `perf` | LLM |
| [CRITIQUE.md](CRITIQUE.md) : regard critique sur la v11 et sur les notes de l'enseignant, point par point | LLM |
| [RECHERCHE.md](RECHERCHE.md) : recherche bibliographique (GROMACS, LAMMPS, MD-Bench, uops.info…) condensée | LLM (sous-agent de recherche) |
| `mesures/` : mesures brutes de toutes les séries, contrôle physique sur 2 000 pas | LLM |
| `ablation/` : diffs appliqués pour l'étude d'ablation, calcul des gains | LLM |
| `maqao/` : extraits CSV des rapports ONE-View (v15, v16 et v17t sur 40 pas, origine avec et sans la v14) | MAQAO 2026.1.0 |
| `graphiques/` : six figures (chaîne des optimisations, gains individuels, boucle de force dans MAQAO), valeurs tracées en CSV, script de génération | LLM |
| `n60/` : toutes les versions remesurées et reprofilées avec MAQAO sur une seule commande (`-s 100 -n 60`), étude d'ablation comprise, pour le rapport (16 décembre, Open MPI 5.0.10) | LLM (mesures et scripts), MAQAO 2026.1.0 (extraits) |

Les documents citent des fichiers de travail qui ne sont pas publiés : journal, scripts, sessions complètes, autres extraits MAQAO, rapport complet de la vérification.

## Versions

| Version | Commit | Effet | Catégorie |
|---|---|---|---|
| v12 | `bf0867d` | construction des listes : test sur 8 candidats, paquets préparés par case | stricte |
| v13 | `b9d4488` | construction des listes répartie entre threads (S2) | stricte |
| v14t | `ae43c26` | élagage de la liste en option (`-DLJ_PRUNE`) | tolérante |
| v14 | `72c7d71` | cases d'une demi-portée de voisinage par défaut | stricte |
| v15 | `c29753e` | noyau de force : σ² au numérateur de la division | stricte |
| — | `9af9036` | marge d'élagage par défaut corrigée (0,1) | — |
| v16 | `57785e5` | correctif : chevauchement des listes entre threads (bogue de v13) | stricte |
| v17t | `e9e6230` | noyau de force en précision mixte en option (`-DLJ_MIXED`) | tolérante |

## Compiler et lancer

```bash
cd ref && make openmpi                                  # version stricte (v16)
OMP_NUM_THREADS=1 mpirun -np 1 ./miniMD_openmpi -i <dépôt principal>/launcher/in.param_analyse.miniMD -s 100
```

Variantes tolérantes, à ajouter à `CCFLAGS` dans `Makefile.openmpi` (l'une ou l'autre, pas les deux) :
- `-DLJ_MIXED` : calcul des paires en simple précision (positions, vitesses, forces et intégration restent en double) ;
- `-DLJ_PRUNE` : élagage de la liste, réglé par `MINIMD_PRUNE_EVERY` (défaut 5) et `MINIMD_PRUNE_DELTA` (défaut 0,1).

Les deux ne s'activent qu'à un thread, avec des demi-listes. Elles ne sont validées que pour des conditions proches du cas du groupe (voir le rapport).

## Résultat (cas du groupe, série `final2`, 12 exécutions alternées, cœur réservé)

| Version | `t_total` | Accélération / origine | Écart sur T, U, P |
|---|---|---|---|
| miniMD d'origine | 14,19 s | ×1 | — |
| v11 (Fable) | 3,86 s | ×3,68 | identique |
| v16 (stricte) | 3,49 s | ×4,07 | identique |
| v16 + élagage (tolérante) | 3,25 s | ×4,36 | < 6,9e-6 |
| v17t, précision mixte (tolérante) | 3,26 s | ×4,36 | < 9,5e-6 (34 cas) |

Sur le cas long (60 pas), la v17t gagne 7,9 % sur la v16.

## Vérification

Versions v12 à v15, refaites par un sous-agent neuf, sans les scripts ni les binaires de l'auteur :
- 29 cas à un thread (T, U, P identiques à l'affichage) ;
- 210 comparaisons à plusieurs threads et processus (les seuls écarts sont en EAM multithread, faux aussi dans miniMD d'origine) ;
- passage sous Valgrind ;
- gains reproduits (×4,15).

Elle a trouvé un bogue dans la v13 (chevauchement de listes entre threads, sans effet sur le cas du groupe), corrigé par la v16 puis revérifié. Cette vérification a été faite par le même modèle que l'auteur, dans un contexte séparé.

La v17t a été vérifiée par la session principale : non-régression à 1e-2 sur 34 cas, contrôle physique sur 2 000 pas (moyennes à 0,4 erreur statistique au plus, dérive d'énergie inchangée), Valgrind. Sans `-DLJ_MIXED`, le code compilé donne des résultats identiques au bit près à la v16.
