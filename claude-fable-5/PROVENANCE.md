# Provenance

Cette branche contient miniMD `ref` analysé puis optimisé par un LLM avec MAQAO, pour l'étape 5 du projet.
Cette fiche a été ajoutée après coup ; elle ne fait pas partie de ce que le LLM a produit.

| | |
|---|---|
| Modèle | Claude Fable 5 (`claude-fable-5-2`) |
| Niveau de réflexion | « high » |
| Outil | Claude Code 2.1.330, extension VSCode, sous-agent sans contexte préalable |
| Date | 25 et 26 novembre 2026 |
| Durée | 3 h 44, 243 appels d'outils |
| Messages | le [prompt](PROMPT.txt), transmis une seule fois, sans relance |
| Rédaction du prompt | Claude Fable 5, d'après les consignes de l'étape 5 et les choix d'un membre du groupe |
| Code de départ | `master` (`91d97a4`), avec les options de compilation de `optim-group` (`c054168`) |
| Périmètre | un processus, un thread |
| Machine | Intel Core Ultra 9 275HX, CPU 0 (cœur performant), sur secteur, gouverneur `powersave` |

## Contenu

| Élément | Auteur |
|---|---|
| `ref/` : 11 commits, un par optimisation retenue (v01 à v11), avec le gain mesuré dans chaque message | LLM, sans modification humaine |
| [RAPPORT.md](RAPPORT.md) : compte rendu, conditions de mesure, itérations, apport de MAQAO, limites | LLM |
| [analyse_A.md](analyse_A.md) : analyse d'après le code et un simple profil | LLM |
| [analyse_B.md](analyse_B.md) : analyse avec le rapport MAQAO complet | LLM |
| `mesures/` et `graphique_versions.png` : mesures brutes et graphique | LLM |
| `maqao/` : extraits texte des rapports ONE-View, code d'origine (`phaseB/`) et version finale (`v11/`) | MAQAO 2026.1.0 |

Dans `PROMPT.txt`, un chemin personnel a été remplacé par `<dossier personnel>` ; le reste est inchangé.

Les documents du LLM sont publiés tels quels. Ils citent des fichiers de travail qui ne sont pas publiés (`JOURNAL.md`, `PLAN.md`, `scripts/`, `essais/`, autres extraits MAQAO), et `RAPPORT.md` a été écrit avant la publication.

## Compiler et lancer

```bash
cd ref && make openmpi
OMP_NUM_THREADS=1 mpirun -np 1 ./miniMD_openmpi -i <dépôt principal>/launcher/in.param_analyse.miniMD -s 100
```

## Vérification

Refaite séparément après le travail du LLM, sur trois compilations neuves et avec d'autres scripts :

| Contrôle | Résultat |
|---|---|
| T, U, P comparés au code d'origine, 15 cas à un processus et un thread : cas du groupe, Lennard-Jones, EAM, options diverses | identiques à l'affichage |
| Cas courts compilés avec `-march=x86-64` (chemin portable, sans AVX2) | identiques |
| Cas du groupe, `t_total`, médiane de 5 exécutions alternées | 14,19 s → 3,80 s (×3,73) |
| Cas long (`-n 60`), `t_total`, médiane de 3 exécutions alternées | 48,12 s → 11,64 s (×4,13) |
| Cas du groupe, initialisation et mémoire | 20,5 s → 3,1 s ; 2 435 Mo → 1 800 Mo |
| Origine du gain | un seul thread de calcul : le gain ne vient pas d'une parallélisation |
| Hors périmètre, quelques cas courts à plusieurs threads et plusieurs processus | T, U, P identiques au code d'origine |

Cette vérification a été faite avec Claude Fable 5, le même modèle que l'auteur : elle est à rejouer pour être indépendante.
Non revérifié, et repris du compte rendu du LLM : le gain de chaque itération prise séparément, les essais d'options de compilation (phase D), les compteurs `perf`, la lecture des rapports MAQAO, sa non-régression de 34 cas et le passage sous Valgrind.

## Limites

Pas de compilation sur une autre machine (Mac ARM) ; EAM non optimisé ; construction des listes de voisins faite par un seul thread, à reprendre pour le multi-thread. Voir la section 9 de `RAPPORT.md`.

## Identifiants de commits

Les commits ont été refaits avant publication pour changer l'adresse e-mail de l'auteur, sans toucher au code, aux messages ni aux dates. `RAPPORT.md` cite les anciens identifiants.

| Version | Ancien | Publié |
|---|---|---|
| options de compilation | `238c4d8` | `62c4734` |
| v01 | `dcfe234` | `39472ba` |
| v02 | `bf8feac` | `512bc92` |
| v03 | `6a4b974` | `a5365df` |
| v04 | `ddf23a8` | `24aa7c7` |
| v05 | `36bfc55` | `cb9ebf7` |
| v06 | `f39d8b7` | `f2f2e3a` |
| v07 | `708275e` | `86f8a8c` |
| v08 | `a082a62` | `f9c8dfb` |
| v09 | `1297065` | `9726215` |
| v10 | `a375d82` | `4c1c15c` |
| v11 | `d5103ae` | `a6dd305` |
