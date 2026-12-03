# Rapport — optimisation séquentielle de miniMD `ref` avec MAQAO (Claude Fable 5)

Étape 5 du volet LLM, 25 et 26 novembre 2026. Travail mené par un seul modèle (Claude Fable 5), sans sous-agent.
Code : `optim-llm/ref/`, branche `claude-fable-5`, 11 commits locaux de `dcfe234` à `d5103ae` (rien n'est poussé). Documents : ce dossier (`PLAN.md`, `analyse_A.md`, `analyse_B.md`, `JOURNAL.md`, `scripts/`, `mesures/`, `maqao/`, `essais/`).

Convention : « mesuré » renvoie à une série de `mesures/series.csv` ; tout ce qui est une explication non vérifiée par une mesure est signalé comme supposition.

## 1. Le résultat en trois phrases

Avec les options de compilation du groupe, le temps de la boucle de simulation (`t_total`) passe de 14,29 s à 3,80 s sur le cas du groupe (−73,4 %, ×3,77) et de 48,09 s à 11,63 s sur le cas long de 60 pas (−75,8 %, ×4,13), avec des T, U, P identiques à l'affichage sur les 34 cas de la non-régression.
Avec les options libres (clang `-O3 -ffast-math -march=native`, les meilleures de 12 variantes), le code d'origine passe de 14,29 s à 13,89 s et le code optimisé de 3,80 s à 3,67 s : le compilateur apporte 3 %, le code un facteur 3,8.
Le gain vient d'abord de la suppression des branchements imprévisibles dans les deux boucles chaudes (calcul des forces et construction des listes de voisins), remplacés par du calcul vectorisé sur 4 doubles (AVX2), puis de la disposition des données en mémoire (atomes sur 4 réels alignés, listes de voisins rangées bout à bout, atomes triés dès le départ, préchargement).

![Temps de la boucle de simulation par version retenue](graphique_versions.png)

Graphique produit par `scripts/graphique_versions.py` à partir de `mesures/series.csv` (série `final`) ; les valeurs tracées sont dans `mesures/graphique_versions.csv`.

## 2. Conditions de mesure

| | |
|---|---|
| Machine | portable, Intel Core Ultra 9 275HX (Arrow Lake : 8 cœurs performants, 16 cœurs efficients), 30 Go, Linux 7.3.3 (Fedora 44) ; AVX2 et FMA, pas d'AVX-512 |
| Cœur utilisé | CPU 0, un cœur performant : `mpirun -np 1` y lie le processus ; l'affinité est relevée à chaque exécution et le script refuse une exécution hors des CPU 0 à 7. Fréquence moyenne mesurée par `perf` : 5,2 GHz. Gouverneur `powersave` (pas de `sudo` pour le changer). |
| Lancement | `mpirun -np 1 <binaire> -i launcher/in.param_analyse.miniMD -s 100` [`-n 60`], `OMP_NUM_THREADS=1` |
| Cas du groupe | 4 000 000 d'atomes, 20 pas, demi-listes de voisins, une reconstruction des listes dans la boucle |
| Cas long | mêmes options avec `-n 60` : 60 pas, trois reconstructions (ajouté quand le cas du groupe est passé sous 10 s) |
| Compilateurs | GCC 16.2.1 et Open MPI 5.0.9 (`mpicxx`) ; clang 22.1.8 pour les options libres |
| Options du groupe | `-Ofast -g -march=native -mprefer-vector-width=512 -funroll-loops -fno-inline-functions -fno-omit-frame-pointer -DMPICH_IGNORE_CXX_SEEK -fopenmp -DNOCHUNK -mavx -DUSE_SIMD -DPRECISION=2` (le `Makefile.openmpi` du dépôt, inchangé) |
| Options libres | `clang++ -O3 -ffast-math -march=native -fopenmp` (les meilleures de 12 variantes essayées, voir §3 et le journal) |
| Référence | code de `baseline/ref`, compilé dans une copie avec les options du groupe ; remesurée dans chaque série |
| Séries | une exécution de chauffe, puis 5 exécutions de chaque binaire en alternance (A, B, C, A, B, C…) ; médiane, moyenne, écart-type, coefficient de variation (CV) ; un gain inférieur à 2 × CV est déclaré non concluant |
| Grandeurs | `t_total`, `t_force`, `t_neigh`, `t_comm`, `t_other` de la ligne `PERF_SUMMARY` ; initialisation = temps d'horloge du processus miniMD (`/usr/bin/time` sous `mpirun`) − `t_total` ; mémoire résidente maximale du processus |
| Bruit observé | CV de `t_total` : 0,1 à 0,7 % sur le cas du groupe, 0,2 à 0,6 % sur le cas long en série calme ; quelques exécutions isolées plus lentes (jusqu'à +20 %) dans trois séries, visibles dans les écarts-types |
| MAQAO | 2026.1.0, `maqao oneview -R1 --uarch=RAPTOR_LAKE --mpi-command="mpirun -np 1"` ; variables d'environnement contenant `API_KEY`, `TOKEN` ou `SECRET` retirées avant chaque lancement |

Tout se rejoue avec les scripts de `llm/claude-fable-5/etape5/scripts/` : `build.sh` (compilation dans une copie), `non_regression.sh` (34 cas, code de retour non nul en cas d'échec), `mesure_serie.sh` (série alternée → `mesures/series.csv`), `stats_serie.py`, `oneview.sh`, `build_libre.sh` et `phaseD_criblage.sh` (phase D), `tableaux_rapport.py` et `graphique_versions.py`.

## 3. Les quatre combinaisons : code d'origine ou optimisé, options du groupe ou libres

Série `final` : les 14 binaires (référence, 11 versions, 2 binaires « options libres ») alternés, 5 exécutions chacun après une chauffe ; tableaux calculés par `scripts/tableaux_rapport.py`. Médiane ± écart-type.

**Cas du groupe (4 M d'atomes, 20 pas)**

| Code | Options | `t_total` (s) | `t_force` (s) | `t_neigh` (s) | `t_comm` (s) | `t_other` (s) | initialisation (s) | mémoire (Mo) | accélération `t_total` |
|---|---|---|---|---|---|---|---|---|---|
| origine | groupe | 14,291 ± 0,017 | 10,931 ± 0,017 | 2,891 ± 0,013 | 0,186 ± 0,002 | 0,284 ± 0,006 | 20,44 ± 0,04 | 2435 | ×1,00 |
| origine | libres (clang) | 13,891 ± 0,035 | 10,619 ± 0,023 | 2,689 ± 0,029 | 0,189 ± 0,001 | 0,376 ± 0,000 | 20,33 ± 0,04 | 2436 | ×1,03 |
| optimisé (v11) | groupe | 3,795 ± 0,013 | 2,711 ± 0,017 | 0,651 ± 0,007 | 0,165 ± 0,010 | 0,256 ± 0,006 | 3,03 ± 0,02 | 1801 | ×3,77 |
| optimisé (v11) | libres (clang) | 3,671 ± 0,017 | 2,701 ± 0,022 | 0,560 ± 0,007 | 0,169 ± 0,005 | 0,241 ± 0,002 | 2,98 ± 0,13 | 1805 | ×3,89 |

**Cas long (mêmes options, `-n 60`)**

| Code | Options | `t_total` (s) | `t_force` (s) | `t_neigh` (s) | `t_comm` (s) | `t_other` (s) | initialisation (s) | mémoire (Mo) | accélération `t_total` |
|---|---|---|---|---|---|---|---|---|---|
| origine | groupe | 48,092 ± 0,067 | 38,029 ± 0,065 | 8,733 ± 0,054 | 0,487 ± 0,002 | 0,851 ± 0,024 | 20,41 ± 0,04 | 2435 | ×1,00 |
| origine | libres (clang) | 46,191 ± 0,021 | 36,481 ± 0,026 | 8,080 ± 0,033 | 0,501 ± 0,001 | 1,127 ± 0,011 | 20,32 ± 0,06 | 2436 | ×1,04 |
| optimisé (v11) | groupe | 11,633 ± 0,027 | 8,380 ± 0,026 | 1,988 ± 0,013 | 0,507 ± 0,016 | 0,757 ± 0,005 | 3,02 ± 0,03 | 1802 | ×4,13 |
| optimisé (v11) | libres (clang) | 11,269 ± 0,055 | 8,328 ± 0,066 | 1,715 ± 0,024 | 0,514 ± 0,006 | 0,719 ± 0,014 | 2,96 ± 0,19 | 1806 | ×4,27 |

Lecture :

- **Ce qui vient du code** : ×3,77 (cas du groupe) et ×4,13 (cas long) à options égales.
- **Ce qui vient du compilateur** : ×1,03 à ×1,04, pour l'un comme pour l'autre code. Aucune des 12 variantes essayées (sans `-fno-inline-functions`, `-O3` sans `-ffast-math`, déroulage, LTO, PGO, clang avec ou sans LTO) ne sort de cette marge ; aucune ne supprime le branchement de la boucle de force du code d'origine. Détail dans le journal (phase D) et dans `mesures/phaseD_criblage.csv`.
- L'initialisation (hors `t_total`) passe de 20,4 s à 3,0 s et la mémoire maximale de 2 435 Mo à 1 801 Mo.
- Le code d'origine est plus lent par pas dans le cas long (0,80 s par pas contre 0,71 s) : après le premier tri et la fonte du cristal, ses branchements sont encore moins prévisibles (supposition, non vérifiée par compteur) ; c'est pourquoi l'accélération y est plus forte.

**Toutes les versions retenues, options du groupe, cas du groupe** (même série ; « gain / version précédente » et verdict recalculés dans cette série)

| Version | `t_total` médiane (s) | moyenne (s) | écart-type (s) | CV (%) | gain / origine | gain / version précédente | verdict (seuil = 2 × CV) | `t_force` | `t_neigh` | `t_comm` | `t_other` | init. (s) | mém. (Mo) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ref | 14,291 | 14,287 | 0,017 | 0,12 |  |  |  | 10,931 | 2,891 | 0,186 | 0,284 | 20,44 | 2435 |
| v01 | 14,132 | 14,122 | 0,021 | 0,15 | 1,1 % (×1,01) | 1,1 % | concluant (0,3 %) | 10,889 | 2,762 | 0,188 | 0,283 | 6,15 | 2395 |
| v02 | 10,158 | 10,164 | 0,022 | 0,21 | 28,9 % (×1,41) | 28,1 % | concluant (0,4 %) | 6,898 | 2,797 | 0,186 | 0,283 | 5,65 | 2395 |
| v03 | 8,746 | 8,758 | 0,036 | 0,42 | 38,8 % (×1,63) | 13,9 % | concluant (0,8 %) | 5,414 | 2,865 | 0,186 | 0,284 | 5,49 | 2395 |
| v04 | 8,035 | 8,018 | 0,051 | 0,63 | 43,8 % (×1,78) | 8,1 % | concluant (1,3 %) | 4,507 | 2,808 | 0,226 | 0,459 | 5,56 | 2584 |
| v05 | 5,888 | 5,889 | 0,033 | 0,56 | 58,8 % (×2,43) | 26,7 % | concluant (1,3 %) | 4,540 | 0,652 | 0,227 | 0,459 | 3,90 | 2705 |
| v06 | 4,491 | 4,496 | 0,015 | 0,34 | 68,6 % (×3,18) | 23,7 % | concluant (1,1 %) | 3,145 | 0,653 | 0,226 | 0,458 | 3,58 | 1811 |
| v07 | 4,424 | 4,433 | 0,019 | 0,43 | 69,0 % (×3,23) | 1,5 % | concluant (0,9 %) | 3,149 | 0,652 | 0,226 | 0,392 | 3,57 | 1811 |
| v08 | 4,314 | 4,304 | 0,023 | 0,53 | 69,8 % (×3,31) | 2,5 % | concluant (1,1 %) | 3,157 | 0,654 | 0,226 | 0,261 | 3,60 | 1811 |
| v09 | 4,034 | 4,030 | 0,012 | 0,29 | 71,8 % (×3,54) | 6,5 % | concluant (1,1 %) | 2,942 | 0,660 | 0,174 | 0,260 | 3,63 | 1794 |
| v10 | 3,826 | 3,818 | 0,029 | 0,75 | 73,2 % (×3,74) | 5,2 % | concluant (1,5 %) | 2,719 | 0,659 | 0,173 | 0,261 | 3,62 | 1794 |
| v11 | 3,795 | 3,791 | 0,013 | 0,35 | 73,4 % (×3,77) | 0,8 % | non concluant (1,5 %) | 2,711 | 0,651 | 0,165 | 0,256 | 3,03 | 1801 |

**Cas long** (référence, v06, v09 et v11 seulement, pour limiter la durée de la série ; les autres versions ont été mesurées sur ce cas dans les séries de leurs itérations, voir le journal)

| Version | `t_total` médiane (s) | moyenne (s) | écart-type (s) | CV (%) | gain / origine | gain / version précédente | verdict (seuil = 2 × CV) | `t_force` | `t_neigh` | `t_comm` | `t_other` | init. (s) | mém. (Mo) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ref | 48,092 | 48,098 | 0,067 | 0,14 |  |  |  | 38,029 | 8,733 | 0,487 | 0,851 | 20,41 | 2435 |
| v06 | 13,343 | 13,338 | 0,020 | 0,15 | 72,3 % (×3,60) | 72,3 % | concluant (0,3 %) | 9,347 | 1,985 | 0,576 | 1,396 | 3,58 | 1811 |
| v09 | 12,496 | 12,497 | 0,033 | 0,26 | 74,0 % (×3,85) | 6,3 % | concluant (0,5 %) | 9,196 | 1,985 | 0,525 | 0,779 | 3,61 | 1794 |
| v11 | 11,633 | 11,633 | 0,027 | 0,23 | 75,8 % (×4,13) | 6,9 % | concluant (0,5 %) | 8,380 | 1,988 | 0,507 | 0,757 | 3,02 | 1802 |

Dans cette série, toutes les exécutions ont tourné sur le CPU 0 ; T, U, P au dernier pas sont les mêmes pour les 14 binaires (cas du groupe : 6,431060e-01, −5,584275e+00, 8,210238e-01 ; cas long : 8,024405e-01, −5,825829e+00, −1,845280e-01).

## 4. Les itérations, dans l'ordre

Gains sur `t_total` du cas du groupe, mesurés dans la série de l'itération (version précédente et candidat alternés, 5 exécutions). Le détail (indice, hypothèse, modification, vérification, mesure, contrôle MAQAO, décision) est dans `JOURNAL.md`.

| N° | Piste | Indice | Gain attendu | Gain mesuré | Décision |
|---|---|---|---|---|---|
| 0 | Diagnostic par compteurs matériels (aucune modification) | question laissée ouverte par MAQAO : coût réel = 2,5 × coût statique CQA | — | 0,20 erreur de prédiction par paire ; très peu de défauts de cache | — |
| 1 | Croissance géométrique des tableaux d'atomes | MAQAO : System 36 % + IO 9,4 %, chaînes d'appel vers `growarray` ; `perf` pour le vrai nom du symbole | 0 % (initialisation 20 → 5 s) | +1,5 % ; initialisation 20,2 → 6,0 s | retenue (v01) |
| 2a | Force : écrire `test ? force : 0` | CQA : 2 chemins | 27 à 38 % | 0 % (une exécution) | abandonnée : GCC reconstruit le saut |
| 2b | Force : multiplier par un masque 0/1 | idem | idem | 0 % (une exécution) | abandonnée : idem |
| 2 | Force : sélection + `#pragma omp simd`, paramètres uniformes hors de la boucle | CQA : 2 chemins, « poorly vectorized » ; `perf` ; lecture de `ljs.cpp` | 27 à 38 % | **+27,5 %** | retenue (v02) |
| 3a | Instructions de *gather* AVX2 | raisonnement | — | `t_force` +73 % (une exécution) | abandonnée |
| 3 | Noyau de force AVX2 explicite, listes multiples de 4 | ONE-View sur v02 : boucles de reliquat (2 × 0,97 s), efficacité 56 % | 24 à 33 % | **+14,4 %** | retenue (v03) |
| 4a | Tableaux alignés par `posix_memalign` + `memset` | — | — | +260 Mo, `t_comm` +0,07 s | abandonnée, remplacée par `calloc` |
| 4 | Atomes sur 4 réels alignés, force appliquée par atome entier | `perf` (accès à cheval sur deux lignes), microbanc des ports ; MAQAO conseillait l'inverse (SoA) | 10 à 20 % | **+8,5 %** | retenue (v04) |
| 5 | Construction des listes : atomes rangés par case, rangées contiguës, test vectorisé sans saut | CQA : 7 chemins, « fully vectorized » ×5,33, « no scalar integer » ×1,52 ; `perf` : 0,18 erreur par candidat | 23 à 30 % | **+27,0 %** | retenue (v05) |
| 6 | Listes de voisins rangées bout à bout | lecture du code, mesure par taille de problème, essai à 48 emplacements (MAQAO muet) | 5 à 11 % | **+23,1 %** | retenue (v06) |
| 7 | Boucles d'intégration à plat | ONE-View sur v04 : efficacité de vectorisation 100 → 73,6 % | ≈ 3 % | +1,6 % | retenue (v07) |
| 8 | Demi-pas d'intégration fusionnés | CQA : boucles limitées par les lectures/écritures mémoire | ≈ 3 % | +3,1 % | retenue (v08) |
| 9 | Tri des atomes dès l'initialisation | lecture du code, essai `--sort 20` (MAQAO muet) | 4 à 6 % | +5,9 % (cas long : +2,1 %, non concluant) | retenue (v09) |
| 10 | Préchargement logiciel dans le noyau de force | mesure par taille de problème (MAQAO muet) ; réglage par 10 essais | 0 à 7 % | +5,3 % | retenue (v10) |
| 11 | Grandes pages (`madvise`) | raisonnement sur le TLB (MAQAO muet) | 0 à 3 % | +0,8 %, non concluant (cas long : +0,7 %, concluant ; initialisation −17 %) | retenue avec réserve (v11) |
| D | Options de compilation libres (12 variantes : inlining, déroulage, `-O3`, LTO, PGO, clang) | CQA : « try another compiler » ; score des options 100 % | inconnu | code d'origine : −1 % (GCC) à −2,8 % (clang) ; version finale : −0,3 % (GCC) à −3 % (clang) | présenté à part (§3) |

Les gains de ce tableau sont ceux de la série de chaque itération ; ceux du §3 viennent de la série finale et peuvent en différer de quelques dixièmes de point.

## 5. Les optimisations retenues, une par une

Les numéros sont ceux des itérations du journal. « Paire » = un atome `i` et un de ses voisins `j`.

### v01 — Croissance géométrique des tableaux d'atomes (initialisation)

- **Problème.** `Atom::growarray` agrandissait les cinq tableaux d'atomes de 20 000 places à chaque appel, en réallouant et en recopiant tout : 200 recopies pour 4 millions d'atomes. Le coût total croît comme le carré du nombre d'atomes, et chaque recopie touche des pages neuves (défauts de page).
- **Changement.** Une ligne : la capacité est multipliée par 1,5 à chaque agrandissement.
- **Pourquoi c'est plus rapide.** Le nombre de recopies passe de 200 à 14 et le volume recopié devient proportionnel à la taille finale (coût « amorti » constant par atome).
- **Portée.** L'initialisation passe de 20,2 s à 6,0 s. Elle n'est pas dans `t_total`.

### v02 — Boucle de force sans branchement, vectorisée par directive

- **Problème.** Dans la boucle sur les voisins, `if(rsq < cutforcesq)` saute le calcul pour les paires au-delà du rayon de coupure. La liste contient les voisins jusqu'à 2,8 alors que la force s'arrête à 2,5 : 29 % des paires échouent au test, sans régularité. Le processeur prédit les branchements pour exécuter en avance ; ici il se trompait pour une paire sur cinq, et chaque erreur lui fait jeter plusieurs dizaines de cycles de travail.
- **Changement.** La force est calculée pour toutes les paires puis annulée par un masque quand la paire est trop loin ; la directive `#pragma omp simd` oblige le compilateur à produire ce code sans saut et à traiter plusieurs paires à la fois. Les paramètres du potentiel, identiques pour tous les types d'atomes, sont lus une fois avant les boucles.
- **Pourquoi c'est plus rapide.** Plus d'erreurs de prédiction (−84 % mesuré), et une partie du calcul passe en instructions vectorielles.
- **À savoir.** Écrire seulement `test ? force : 0` ne suffit pas : en `-Ofast`, GCC reconstruit le saut. `#pragma omp simd` est une promesse faite au compilateur : « les itérations de cette boucle sont indépendantes ». Elle est vraie ici parce qu'un atome `j` n'apparaît qu'une fois dans la liste de `i`.

### v03 — Noyau de force écrit avec les intrinsèques AVX2, listes multiples de 4

- **Problème.** La vectorisation automatique de v02 laissait deux boucles de reliquat scalaires (28 % du temps de la force) et rassemblait les positions des voisins instruction par instruction.
- **Changement.** Un noyau écrit à la main avec les *intrinsèques* AVX2 traite 4 paires à la fois. Chaque liste de voisins est complétée jusqu'au multiple de 4 suivant par l'indice d'un atome factice placé très loin, dont la force est nulle : il n'y a plus de reliquat.
- **Technique.** Les intrinsèques (`_mm256_…`) sont des fonctions C qui correspondent chacune à une instruction machine vectorielle ; on choisit soi-même les instructions au lieu de laisser faire le compilateur. Le code est derrière `#if defined(__AVX2__) && defined(__FMA__)` : sur un Mac ARM ou avec `-march=x86-64`, c'est le noyau portable de v02 qui est compilé (testé par la non-régression).

### v04 — Atomes sur 4 réels alignés

- **Problème.** Un atome occupait 3 réels (24 octets). Pour traiter 4 voisins dans un registre, il fallait beaucoup d'instructions de permutation, et un atome sur quatre était à cheval sur deux lignes de cache.
- **Changement.** `PAD = 4` : chaque atome occupe 4 réels (x, y, z, 0), soit exactement un registre de 256 bits ; les tableaux sont alignés sur 64 octets et alloués à zéro. Le noyau obtient le vecteur `i → j` par une soustraction de registres et retranche la réaction de `f[j]` par une seule instruction FMA et une seule écriture.
- **Pourquoi c'est plus rapide.** Moins d'instructions par paire, et plus aucun accès à cheval sur deux lignes de cache.
- **Prix.** Les tableaux d'atomes grossissent d'un tiers (+190 Mo) et les boucles d'intégration ralentissent (corrigé par v07 et v08).
- **Remarque.** MAQAO conseillait pour cette boucle de passer d'un tableau de structures à une structure de tableaux (SoA). C'est le contraire qui a été fait : avec des accès indirects, il vaut mieux qu'un atome tienne dans une seule ligne de cache.

### v05 — Construction des listes de voisins vectorisée et sans branchement

- **Problème.** Pour chaque atome, le code d'origine examinait ≈ 287 candidats (les atomes d'une quarantaine de cases voisines) pour en retenir 39, à travers deux indirections et un `if` imprévisible par candidat.
- **Changement.** Avant la construction, les atomes sont recopiés case par case, avec un tableau par coordonnée. Les cases voisines sont regroupées en rangées contiguës : les candidats d'une rangée forment un intervalle de mémoire parcouru 4 à la fois. Le test de distance donne 4 bits ; une table de 16 permutations tasse les indices retenus en tête, on écrit toujours 4 indices et on avance du nombre de bits à 1.
- **Pourquoi c'est plus rapide.** Lecture contiguë (vectorisable sans *gather*), aucun saut dépendant des données. `t_neigh` est divisé par 4,4.
- **Ce qui ne change pas.** Les règles qui décident quelles paires sont gardées sont reprises telles quelles ; seul l'ordre des voisins dans une liste change.

### v06 — Listes de voisins rangées bout à bout

- **Problème.** Le tableau `neighbors` réservait 100 emplacements par atome pour 39 voisins en moyenne : 1,76 Go, dont 60 % de trous. Le noyau de force lisait 156 octets tous les 400 octets.
- **Changement.** Les listes sont écrites les unes à la suite des autres ; `neighstart[i]` donne le début de celle de `i`.
- **Pourquoi c'est plus rapide.** Le flux d'indices devient strictement séquentiel : le préchargeur matériel du processeur le suit parfaitement, et il n'encombre plus les caches avec des trous. `t_force` baisse de 30 % et la mémoire de 900 Mo.
- **Prix.** La construction doit se faire dans l'ordre des atomes (elle n'est plus parallélisable telle quelle).

### v07 et v08 — Intégration à plat, demi-pas fusionnés

- **Problème.** Avec 4 réels par atome, les boucles d'intégration écrites composante par composante n'utilisaient que 3 éléments sur 4 de chaque registre (MAQAO : efficacité de vectorisation tombée de 100 % à 73,6 %). Et ces boucles sont limitées par le débit de la mémoire, pas par le calcul.
- **Changement.** v07 : les boucles parcourent les tableaux à plat (le 4e réel vaut 0, le calcul le laisse à 0). v08 : la mise à jour des vitesses de fin de pas et celle de début du pas suivant, qui utilisent les mêmes forces, sont faites dans le même passage, sauf aux pas où T, U, P sont calculés.
- **Pourquoi c'est plus rapide.** v08 lit et écrit le tableau des vitesses une fois de moins par pas et lit les forces une fois de moins : 37 % de trafic mémoire en moins dans ces boucles.

### v09 — Tri spatial des atomes dès l'initialisation

- **Problème.** miniMD trie les atomes par case à chaque reconstruction des listes, mais pas avant la première : dans le cas du groupe, 19 pas sur 20 tournaient avec les atomes dans l'ordre de création.
- **Changement.** Le tri est fait aussi à l'initialisation (quand le tri est activé).
- **Pourquoi c'est plus rapide.** Les voisins d'un atome sont proches en mémoire : meilleure localité spatiale dans le calcul de force.

### v10 — Préchargement logiciel

- **Problème.** Les adresses de `x[j]` et `f[j]` dépendent du contenu de la liste : le préchargeur matériel ne peut pas les deviner.
- **Changement.** Le noyau AVX2 émet des instructions `prefetch` pour deux voisins sur quatre, 256 indices en avance dans le flux des listes.
- **Technique.** Une instruction de préchargement demande au processeur de ramener une ligne de cache sans attendre qu'on la lise ; elle ne change aucun résultat. Distance et nombre de préchargements ont été réglés par essais.

### v11 — Grandes pages (retenue avec réserve)

- **Problème.** Les accès à `x[j]` et `f[j]` sont dispersés dans des tableaux de 141 Mo, et le premier parcours de chaque grand tableau coûte un défaut de page par 4 Ko.
- **Changement.** Une fonction `advise_huge_pages` (dans `types.h`) appelée à l'allocation des tableaux d'atomes, de la liste de voisins et de la copie rangée par case.
- **Portée.** Initialisation −17 % ; `t_total` −0,7 à −0,8 %, concluant sur le cas long seulement.
- **Technique.** Le processeur traduit les adresses par pages de 4 Ko et garde les traductions récentes dans un petit cache, le TLB. `madvise(…, MADV_HUGEPAGE)` demande à Linux des pages de 2 Mo pour les grands tableaux : 512 fois moins de traductions à retenir, 512 fois moins de défauts de page au premier parcours. Sans effet hors de Linux.

## 6. Ce que MAQAO a apporté, pièce par pièce

### Ce qui a mené à un gain

| Élément MAQAO | Valeur | Ce qu'il a déclenché |
|---|---|---|
| Profil lprof par boucle | boucle 51 (`force_lj.cpp:221-242`) 32,2 % du temps total ; boucle 152 (`neighbor.cpp:168-179`) 13,9 % | le choix des deux cibles (v02 à v06) |
| CQA, boucle 51 : nombre de chemins et avertissement « multiple execution paths is typically the main/first bottleneck » | 2 chemins | v02 (suppression du branchement) ; contrôle après coup : 1 chemin |
| CQA, taux et efficacité de vectorisation | boucle de force : 40,4 % / 35,1 % → 50,6 % / 56,3 % (v02) → 72,3 % / 60,0 % (v03) → 97,4 % / 89,1 % (v04) | le suivi de chaque étape de vectorisation |
| ONE-View sur v02 : apparition des boucles de reliquat | boucles 66 et 67, 0,97 s chacune, 6 et 2 chemins | v03 (listes multiples de 4, plus de reliquat) |
| CQA, boucle 152 : chemins, « speedup if no scalar integer », « if fully vectorized » | 7 chemins ; 1,52 ; 5,33 | v05 (construction des listes) |
| ONE-View sur v04 : régression des boucles d'intégration | boucles 6 et 8 : efficacité 100 % → 73,6 %, cycles CQA 6 → 24 et 8 → 12 | v07 |
| CQA, boucles d'intégration : « load/store units are a bottleneck » | — | v08 (un passage mémoire en moins) |
| Catégories lprof et fonctions noyau | System 36,0 %, IO 9,4 %, `do_user_addr_fault` 5,07 s | v01 (initialisation) |
| Métriques globales, en contrôle | Array Access Efficiency 27,8 % → 92,0 % ; Flow Complexity 1,14 → 1,05 | confirmation des itérations 2 à 6 |

### Ce qui était trompeur ou inutilisable

- **Les accélérations potentielles de CQA** (« speedup if fully vectorized » 3,20 sur la boucle de force, 5,33 sur la boucle des voisins) supposent toutes les données en L1. Sur le code d'origine, le temps mesuré était 2,5 fois le coût statique (18,4 cycles par paire contre 6,5 à 9 annoncés).
- **Le conseil « AoS → SoA »** pour la boucle de force : inadapté à des accès indirects. La disposition retenue est un tableau de structures complété à 4 réels.
- **Le conseil « Try another compiler »** : sans objet tant que le compilateur est imposé (voir phase D).
- **`__vfwprintf_internal` et la catégorie « IO » (9,4 %)** : erreur de symbole. `perf` attribue les mêmes échantillons à `__memmove_avx_unaligned_erms` (la recopie des tableaux dans `growarray`).
- **« Unrolled by 7 »** pour la boucle 51 : contredit par l'assembleur que CQA affiche lui-même.
- **« Compilation Options Score : 100 % »** : ne signale ni `-mprefer-vector-width=512` (sans objet sur un processeur sans AVX-512) ni `-fno-inline-functions`.
- **L'attribution de source des boucles écrites avec des intrinsèques** : la boucle de force devient `fmaintrin.h:49`, celle des voisins `avxintrin.h:298`. Il faut passer par le nom de la fonction pour les retrouver.
- **Le modèle de processeur** : `--uarch=RAPTOR_LAKE` faute de mieux. Les ports d'exécution d'Arrow Lake diffèrent (mesuré : multiplications sur 2 ports, additions et permutations sur 2 autres ports partagés). Les goulets par port annoncés par CQA ne sont donc qu'indicatifs.

### Ce qui manquait, cherché avec un autre outil

| Information manquante | Outil utilisé | Résultat | Itération |
|---|---|---|---|
| Taux d'erreurs de prédiction de branchement, par fonction | `perf record -e branch-misses` | 0,20 par paire (force), 0,18 par candidat (voisins) ; 98,8 % des erreurs du programme dans ces deux boucles | 0, 2, 5 |
| Défauts de cache par niveau, par fonction | `perf record -e mem_load_retired.*` | très peu de défauts sur le code d'origine : la mémoire n'était pas le premier problème | 0 |
| Pourquoi GCC garde un saut malgré l'écriture en sélection | `perf annotate` (assembleur) | `vcomisd` / `ja` reconstruit en `-Ofast` | 2 |
| Part de la mémoire dans le noyau vectorisé | mesure par taille de problème (`-s 8` à `-s 100`) | 35 ns par atome en cache, 57 ns à 4 M d'atomes | 3, 6 |
| Accès à cheval sur deux lignes de cache | `perf` (`mem_inst_retired.split_loads`, `split_stores`) | 892 M et 468 M | 4 |
| Débit réel des instructions vectorielles sur ce processeur | microbancs (`essais/`) | 2 multiplications par cycle ; 2 additions ou permutations par cycle | 3, 4 |
| Effet de la disposition de la liste de voisins (100 emplacements par atome) | lecture du code, essai à 48 emplacements | −30 % sur `t_force` une fois les listes bout à bout ; métriques CQA inchangées | 6 |
| Effet de l'ordre des atomes | essai `--sort 20` sur la référence | −15 % sur `t_force` | 9 |
| Valeurs constantes des paramètres par type | lecture de `ljs.cpp` | constantes sorties de la boucle | 2 |
| Bruit de mesure, alternance, statistiques | scripts maison | CV de 0,2 à 0,7 % sur le cas du groupe | toutes |

## 7. Comparaison des analyses A et B

L'analyse A (code + profil par fonction et par boucle) avait déjà trouvé les deux boucles chaudes, soupçonné le branchement de coupure, les accès indirects, les indirections par type, la liste de voisins surdimensionnée, le tri tardif et le coût quadratique de l'initialisation. Son classement (force, localité, voisins, disposition des atomes, liste compacte, petites boucles) contenait toutes les optimisations finalement retenues sauf le préchargement réglé par essais et les grandes pages.

Ce que le rapport complet (analyse B) a changé :

- **Il a chiffré** ce que A devinait : coût statique par itération (6,5 et 5,33 cycles), plafonds de gain (×3,20 et ×5,33), nombre de chemins (2 et 7).
- **Il a remonté la construction des listes** du 3e au 2e rang (« no scalar integer » 1,52, « fully vectorized » 5,33) et **descendu la fusion des petites boucles** (déjà « fully vectorized », limitées par la mémoire).
- **Il a corrigé A sur un point** : la boucle de force était déjà partiellement vectorisée sur 128 bits.
- **Il a confirmé l'hypothèse sur l'initialisation**, une fois le symbole `__vfwprintf_internal` rétabli en `memmove` avec `perf`.
- **Il n'a rien dit** sur trois des pistes de A qui ont ensuite donné les plus gros gains après le branchement : la liste de voisins compacte (−23 % sur `t_total`), le tri initial (−6 %) et, plus généralement, tout ce qui relève de la mémoire. Ces pistes venaient de la lecture du code.
- **Il a ouvert une fausse piste** (SoA) et laissé entière la question décisive — branchements ou caches ? — que seul `perf` a tranchée.

En résumé : le diagnostic de A était juste dans ses grandes lignes ; B l'a rendu quantitatif et a servi de contrôle après chaque itération, mais l'ordre réel des gains (branchement, puis disposition mémoire, puis vectorisation) n'était lisible ni dans A ni dans B sans compteurs matériels.

## 8. Ce qui reste à gagner, et ce qui n'a pas été essayé

État de la version livrée, cas du groupe : calcul des forces ≈ 71 % de `t_total`, listes de voisins ≈ 17 %, intégration ≈ 7 %, communications ≈ 4 %.

**Dans la boucle de force (le gros du temps restant).**

- Elle tourne maintenant au coût mesuré quand tout tient en cache (≈ 34 ns par atome et par pas, ≈ 4,5 cycles par paire ; 3,0 instructions par cycle sur l'ensemble du programme, contre 1,5 au départ) : la mémoire n'est plus le frein, c'est le nombre d'instructions vectorielles par paquet de 4 paires. Sur ce processeur, d'après mon microbanc, les additions et les permutations se partagent 2 ports et les multiplications 2 autres.
- **Non essayé** : fusionner les boucles sur `i` et sur les voisins en une seule boucle sur des paquets de 4 paires (plus de sortie de boucle par atome, plus de sommes horizontales) ; traiter deux atomes `i` voisins dans le même registre ; un noyau pour AVX-512 ou pour NEON (Mac ARM), que cette machine ne permet pas de mesurer.
- **Non essayé, et limite du cadre** : 29 % des paires de la liste sont au-delà du rayon de coupure (c'est la peau de 0,3). On pourrait les écarter par une liste intermédiaire recalculée tous les quelques pas ; je ne l'ai pas fait parce qu'il faut démontrer qu'aucune paire n'est perdue, sous peine de changer la physique.
- Les listes complètes (`--half_neigh 0`) évitent l'écriture dispersée dans `f[j]` mais doublent le nombre de paires : avec le noyau portable vectorisé, `t_force` y vaut 9,6 s contre 6,9 s en demi-listes (itération 2). Un noyau AVX2 écrit pour les listes complètes n'a pas été essayé ; il servirait surtout au futur travail à plusieurs threads, où l'écriture dans `f[j]` pose un problème de concurrence.

**Dans la construction des listes (0,66 s par construction).**

- `binatoms` : `coord2bin` contient neuf tests par atome, et l'incrément atomique (`__sync_fetch_and_add`) est inutile à un thread ; estimé à 0,05 s par construction.
- Il reste ≈ 2 erreurs de prédiction par atome (fins de rangée) ; traiter tous les atomes d'une même case ensemble les supprimerait.
- La copie rangée par case pourrait remplacer le tri des atomes (`Atom::sort`), qui refait le même classement.

**Ailleurs.**

- À chaque reconstruction : `Atom::pbc` (six tests par atome), `Comm::borders` (parcours de tous les atomes pour chaque face), le tri : ≈ 0,08 s en tout.
- À chaque pas : les positions des fantômes passent par un tampon alors qu'à un seul processus on pourrait copier directement (≈ 4 ms par pas).
- La remise à zéro de `f` (141 Mo écrits par pas) pourrait être fusionnée avec la boucle d'intégration.
- L'initialisation (3,0 s) : la première construction des listes, le premier calcul de force et `create_atoms` ; elle n'était pas l'objectif.
- **EAM** n'a pas été optimisé : il continue de fonctionner (non-régression) et profite des listes compactes et de leur construction rapide, mais ses boucles de force sont celles d'origine. Le même traitement que pour Lennard-Jones (masque à la place du `if`, noyau vectorisé) s'y appliquerait.

**Options de compilation.** Rien à attendre de plus : toutes les variantes essayées tiennent dans 3 % (phase D).

## 9. Limites

**Ce qui n'a pas été vérifié.**

- **Aucune exécution à plusieurs threads ni à plusieurs processus** n'a été lancée, ni avant ni après modification (hors périmètre).
- **Aucune autre machine.** Le chemin portable n'a été compilé et testé que sur ce PC, avec `-march=x86-64` (SSE2 seulement) ; il y donne `t_total` ≈ 10,8 s sur le cas du groupe (une exécution), contre 14,3 s pour le code d'origine avec les options du groupe. Le code n'a pas été compilé sur un Mac ARM : `madvise` est derrière `#if defined(__linux__)` et les intrinsèques derrière `#if defined(__AVX2__)`, mais seule une compilation là-bas le confirmera. La distance de préchargement (256) et le choix « 2 voisins sur 4 » sont réglés pour ce processeur.
- **Simple précision** (`make SP=yes`) : non compilée, non testée. Les noyaux AVX2 sont désactivés hors double précision (`PRECISION == 2`), mais les autres modifications (PAD = 4, boucles à plat) n'ont pas été essayées en simple précision.
- **Compilateur Intel** (`ALIGNMALLOC`, `_mm_malloc`) : les branches correspondantes ont été adaptées à la main mais jamais compilées.
- **Les binaires « options libres » (clang)** n'ont pas passé les 34 cas de la non-régression : ils ont été comparés à la référence sur le cas du groupe, le cas long et sept cas courts (LJ en demi-listes, listes complètes et sans Newton sur les fantômes, EAM en demi-listes et listes complètes, affichage tous les 10 pas, grand rayon de coupure) : T, U, P identiques à l'affichage.
- **Valgrind** (memcheck) a été passé sur la version livrée pour quatre très petits cas seulement (`-s 4`, 256 atomes : LJ en demi-listes, listes complètes, sans Newton sur les fantômes, EAM) : aucune erreur dans le code de miniMD (la seule erreur signalée est dans la bibliothèque PMIx d'Open MPI). Le noyau AVX2 lit volontairement des indices au-delà de la fin utile de la liste (dans une marge allouée) pour le préchargement.
- **Fréquence du processeur non fixée** (gouverneur `powersave`, pas de `sudo`) : les mesures reposent sur l'alternance et sur la médiane.
- **Outils manquants ou inutilisés.** Pas de `sudo` : fréquence non fixée et `turbostat` inutilisable. `node` est absent : le validateur de contraste de la palette du graphique n'a pas pu être exécuté (les valeurs figurent en clair sur le graphique et dans le CSV). `llvm-mca` n'a servi qu'une fois, avec le modèle Alder Lake (pas de modèle sûr pour Arrow Lake). `cachegrind`, `gprof` et `hyperfine` n'ont pas été utilisés ; `perf` a suffi.

**Cas écartés.**

- Les entrées `in.lj-data.miniMD` et `in.eam-data.miniMD` : elles lisent un fichier de données LAMMPS (`1m.data`) absent du dépôt.
- Aucun cas n'a dû être écarté parce que la référence échouait.

**Mesures non concluantes ou perturbées.**

- Itération 11 (grandes pages) : gain sur `t_total` non concluant sur le cas du groupe (0,8 % pour un seuil de 1,9 %), concluant sur le cas long (0,7 % pour 0,6 %) et sur l'initialisation.
- Itérations 7 et 9 : gains non concluants sur le cas long (une exécution lente dans chacune des deux versions a gonflé l'écart-type), concluants sur le cas du groupe.
- Série `it04_pad4` : perturbée (CV de 7 %), refaite (`it04b_pad4`). Les deux sont dans le CSV.
- Le cas long chauffe davantage la machine (50 à 59 °C relevés avant les exécutions, contre 37 à 43 °C sur le cas du groupe au début du travail) : le bruit y est en général plus élevé.

**Modifications qui cassent ou risquent de casser l'exécution à plusieurs threads ou à plusieurs processus.**

| Modification | Fichier | Effet à plusieurs threads (OpenMP) | Effet à plusieurs processus (MPI) |
|---|---|---|---|
| Listes de voisins rangées bout à bout (v06) | `neighbor.cpp` | **La construction des listes n'est plus parallèle** : elle s'exécute sur le thread maître (`#pragma omp master`), parce que le début d'une liste dépend de la longueur des précédentes. À reprendre avec une construction en deux passes (compter, puis remplir) ou un tableau par thread. | Aucun (chaque processus a ses listes). |
| Copie rangée par case (v05) | `neighbor.cpp` | Faite par le thread maître seul ; les écritures par paquets de 4 de `append_range` débordent de 3 entiers sur la liste suivante, ce qui n'est sûr que dans l'ordre séquentiel. | Aucun. |
| Atome factice d'indice `nlocal + nghost` (v03) | `neighbor.cpp`, `force_lj.cpp` | Le noyau AVX2 écrit `f[atome factice]` sans protection ; il n'est appelé qu'à un thread (`compute` choisit `compute_halfneigh_threaded` au-delà). | Aucun en principe ; non testé. |
| Noyau AVX2 et noyau `omp simd` des demi-listes (v02 à v04, v10) | `force_lj.cpp` | Utilisés seulement à un thread. À plusieurs threads, c'est toujours `compute_halfneigh_threaded` d'origine (lent, avec opérations atomiques) : **aucune des accélérations du calcul de force en demi-listes ne profite au multi-thread**. Les listes complètes (`compute_fullneigh`) ont reçu `omp simd` à l'intérieur de la boucle `omp for`, ce qui est licite mais non testé. | Aucun. |
| Demi-pas d'intégration fusionnés (v08) | `integrate.cpp` | Le drapeau `initial_done` est déclaré dans la région parallèle (un par thread, même valeur partout) ; non testé. | Aucun. |
| `PAD = 4`, tableaux alloués à zéro (v04) | `types.h`, `atom.cpp` | Aucun en principe. | Les tampons de communication restent à 3 réels par atome (inchangé) ; non testé. |
| Tri des atomes dès l'initialisation (v09) | `ljs.cpp` | `Atom::sort` est appelé hors région parallèle à cet endroit, alors qu'il contient des directives `omp master`/`omp for` orphelines : licite, non testé. | Non testé. |
| Paramètres LJ uniformes lus une fois (v02) | `force_lj.cpp` | Aucun. | Aucun. |
