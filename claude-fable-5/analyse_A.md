# Analyse A — à partir du code source et d'un simple profil

Date : 2026-11-25. Auteur : Claude Fable 5.
Ce fichier est **figé** dès que la phase B commence.

**Moyens utilisés, et seulement ceux-là** : lecture du code source de `baseline/ref`, les temps de la ligne `PERF_SUMMARY`, et un profil `maqao lprof` par fonction et par boucle (échantillonnage, sans compteur matériel).
Pas de CQA, pas de rapport ONE-View, pas de `perf stat`, pas d'assembleur.

Extraits texte du profil : `maqao/phaseA/lprof_ref_complet_{fonctions,boucles}.txt` (toute l'exécution) et `maqao/phaseA/lprof_ref_boucle_{fonctions,boucles}.txt` (échantillonnage démarré 21 s après le lancement, donc dans la boucle de simulation seulement).

## 1. Où passe le temps

### 1.1 Mesure (série `s00_bruit`, 10 exécutions de la référence, cas du groupe)

| Grandeur | Médiane (s) | Part de `t_total` | CV |
|---|---|---|---|
| `t_total` | 14,29 | 100 % | 0,2 % |
| `t_force` | 10,95 | 76,6 % | 0,3 % |
| `t_neigh` | 2,88 | 20,1 % | 0,8 % |
| `t_comm` | 0,185 | 1,3 % | 1,4 à 3 % |
| `t_other` | 0,283 | 2,0 % | 0,5 à 5 % |
| initialisation (hors `t_total`) | 20,28 | — | 0,3 % |
| mémoire maximale | 2,43 Go | — | — |

Le bruit est faible (CV de 0,2 % sur `t_total`) : avec la règle « gain > 2 × CV », un gain de 0,5 % est déjà mesurable.

### 1.2 Profil `maqao lprof`, boucle de simulation seule (12,3 s échantillonnées)

| Fonction | Couverture | Temps (s) |
|---|---|---|
| `ForceLJ::compute` (contient `compute_halfneigh`, que GCC a intégrée) | 73,96 % | 9,11 |
| `Neighbor::build` | 22,71 % | 2,79 |
| `Integrate::initialIntegrate` | 1,02 % | 0,13 |
| `Integrate::finalIntegrate` | 0,61 % | 0,08 |
| `Neighbor::binatoms` | 0,41 % | 0,05 |
| `Comm::borders` | 0,24 % | 0,03 |

| Boucle (identifiant lprof) | Source | Niveau | Couverture | Temps (s) |
|---|---|---|---|---|
| 51 | `force_lj.cpp:221-242` (voisins `k` de l'atome `i`, sans énergie/viriel) | la plus interne | 67,14 % | 8,27 |
| 152 | `neighbor.cpp:168-179` (atomes d'une case du stencil autre que celle de `i`) | la plus interne | 19,58 % | 2,41 |
| 87 | `force_lj.cpp:221-248` (même boucle, variante avec énergie/viriel : appel final, hors `t_total`) | la plus interne | 5,81 % | 0,72 |
| 150 | `neighbor.cpp:144-150,168` (boucle sur les cases du stencil) | intermédiaire | 2,36 % | 0,29 |
| 6 | `integrate.cpp:50-53` | simple | 1,02 % | 0,13 |
| 52 | `force_lj.cpp:195-196` (remise à zéro de `f`) | simple | 0,61 % | 0,08 |
| 8 | `integrate.cpp:63` | simple | 0,61 % | 0,08 |
| 151 | `neighbor.cpp:150-165` (case de `i` elle-même) | la plus interne | 0,57 % | 0,07 |

**Deux boucles internes font 87 % du temps de la boucle de simulation** : la boucle sur les voisins du calcul de force Lennard-Jones (67 %) et la boucle de test des distances de la construction des listes de voisins (20 %).

### 1.3 Profil sur toute l'exécution (33 s)

Catégories lprof : application 54 %, système 36 %, « IO » 9,5 %.
L'initialisation (20 s, hors `t_total`) est dominée par le noyau : `do_user_addr_fault` 5,1 s, `_raw_spin_lock` 1,7 s, `_raw_spin_unlock_irqrestore` 0,8 s, `do_anonymous_page` 0,6 s… ce sont des défauts de page. Les chaînes d'appel remontent à `Atom::growarray` ← `Atom::addatom` ← `create_atoms`.
S'y ajoutent 3,1 s attribuées à `__vfwprintf_internal` (libc) — nom suspect, le programme n'imprime presque rien pendant l'initialisation ; **hypothèse** : c'est le `memcpy` de `growarray` mal nommé par le profileur (non vérifié à ce stade).
`Neighbor::build` est appelée deux fois (44 % de son temps dans l'initialisation, 55 % dans la boucle) et `ForceLJ::compute` 22 fois (1 fois avant la boucle, 20 dedans, 1 après).

## 2. Pourquoi, d'après le code

Tout ce qui suit est un **raisonnement sur le code**, pas une mesure.

### 2.1 Ce que fait le cas du groupe

- 4 000 000 d'atomes (`-s 100` → 4 × 100³), densité 0,8442, boîte de 167,96 de côté ; 20 pas.
- Demi-listes de voisins avec troisième loi de Newton sur les fantômes (`half_neigh 1`, `ghost_newton 1`) → fonction `ForceLJ::compute_halfneigh<0,1>`.
- Rayon de coupure de la force 2,5 ; rayon des listes 2,8 (peau 0,3).
- Listes reconstruites tous les 20 pas : **une seule reconstruction** dans `t_total` (au pas 20), plus une dans l'initialisation.
- Tri spatial des atomes tous les 20 pas, donc **seulement au pas 20** : les 19 premiers calculs de force (sur 20) tournent avec les atomes dans l'ordre de création (`create_atoms` : par sous-boîtes de 8×8×8 demi-mailles, soit 256 atomes par sous-boîte).

### 2.2 Boucle de force (`force_lj.cpp:221-242`) : 67 %

Nombre de paires : chaque atome a en moyenne (4/3)·π·2,8³·0,8442 / 2 ≈ **38,8 voisins** dans sa demi-liste, soit ≈ 155 millions de paires par appel.
`t_force`/20 = 0,548 s par appel → **≈ 3,5 ns par paire**, soit de l'ordre de 17 cycles par paire si le cœur tourne vers 5 GHz (fréquence supposée, non mesurée).

Le corps de boucle ne contient qu'une trentaine d'opérations flottantes dont une division : la densité de calcul n'explique pas 17 cycles. Les causes probables, par ordre de soupçon :

1. **Branchement imprévisible** `if(rsq < cutforcesq[type_ij])` (ligne 229). La liste contient les voisins jusqu'à 2,8 mais la force s'arrête à 2,5 : (2,5/2,8)³ = 71 % des paires passent le test, 29 % non, sans régularité. Un branchement pris 71 % du temps de façon aléatoire est mal prédit dans une grande partie des cas, et chaque erreur coûte une quinzaine de cycles.
2. **Accès mémoire indirects** : `x[j*3..]`, `type[j]` en lecture et `f[j*3..]` en lecture-écriture, où `j` vient de la liste. Avec 4,4 millions d'atomes (fantômes compris), `x` et `f` pèsent 106 Mo chacun : ils ne tiennent dans aucun cache, et la localité dépend entièrement de l'ordre des atomes. L'ordre initial (sous-boîtes de 256 atomes, 6,7 unités de côté) est moins fin que les cases de voisinage (2,02 de côté, 7 atomes) : les voisins d'un atome sont répartis sur plusieurs sous-boîtes éloignées en mémoire (la sous-boîte voisine en `z` est à 625 sous-boîtes de là, soit ≈ 3,8 Mo plus loin dans `x`).
3. **Pas de vectorisation** : accès indirects (il faudrait des *gather*), écriture conditionnelle dans `f[j]` (dépendance possible entre itérations que le compilateur ne peut pas écarter), et trois tableaux indexés par le type (`cutforcesq`, `sigma6`, `epsilon`). Le `#pragma simd` du code est une directive Intel, ignorée par GCC.
4. **Indirections inutiles par le type** : `cutforcesq[type_ij]`, `sigma6[type_ij]`, `epsilon[type_ij]` sont lus à chaque paire alors que `ljs.cpp` donne la même valeur à toutes les cases (aucune option ne permet de les différencier). Cela coûte une lecture de `type[j]` par paire (un accès indirect de plus) et empêche de sortir ces constantes de la boucle.
5. **Parcours de la liste de voisins** : `neighbors` est un tableau à 100 emplacements par atome (`maxneighs = 100`) dont 39 servent : 4,41 M × 100 × 4 octets = **1,76 Go** alloués, 624 Mo lus par appel, par segments de 156 octets tous les 400 octets.

### 2.3 Construction des listes (`neighbor.cpp:168-179`) : 20 %

Cases de 2,02 de côté (83 par dimension), ≈ 7,0 atomes par case. Pour chaque atome, le demi-stencil couvre une quarantaine de cases (estimation à partir de `Neighbor::setup` : 1 + 10 + 21 + 9 = 41 cases), soit **≈ 287 candidats testés pour 38,8 retenus** (13,5 %).
1,15 milliard de tests de distance en ≈ 2,4 à 2,9 s : **≈ 2,3 ns par candidat**, une douzaine de cycles, pour 3 soustractions, 3 multiplications, 2 additions et une comparaison.

Causes probables :

1. **Branchement imprévisible** `if(rsq <= cutneighsq[...]) neighptr[n++] = j;` : 13,5 % de succès, sans régularité.
2. **Double indirection** : `j = loc_bin[m]` puis `x[j*3..]`, `type[j]`. Tant que les atomes ne sont pas triés par case, les atomes d'une même case sont dispersés en mémoire.
3. Bornes de boucle relues en mémoire (`bincount[jbin]`), tests `halfneigh && !ghost_newton && (j < i)` réévalués à chaque candidat, lecture de `cutneighsq[type_i*ntypes+type_j]` : rien de vectorisable en l'état.

### 2.4 Le reste : 3,3 %

- `initialIntegrate`, `finalIntegrate`, remise à zéro de `f` : boucles simples sur des tableaux contigus, limitées par le débit mémoire (72 à 144 octets par atome et par passe). Ensemble ≈ 0,3 s.
- Communications (`t_comm` 0,185 s) : avec un seul processus, ce sont des copies vers soi-même des atomes fantômes (`pack_comm`/`unpack_comm`, `pack_reverse`/`unpack_reverse`).

### 2.5 Initialisation : 20 s, hors objectif

`Atom::growarray` agrandit les tableaux par pas de 20 000 atomes (`DELTA`) en réallouant et recopiant tout : 200 réallocations de 5 tableaux pour 4 M d'atomes, coût quadratique, et autant de pages neuves à chaque fois (d'où les défauts de page). C'est très probablement l'essentiel des 20 s.

## 3. Optimisations possibles, classées

Loi d'Amdahl : accélération globale = 1 / (1 − f + f/S), avec f la part du temps concernée et S l'accélération locale. Parts : force 0,766 ; voisins 0,201 ; autres 0,020 ; communications 0,013.

| Rang | Optimisation | Part f | S local attendu | Gain attendu sur `t_total` | Confiance |
|---|---|---|---|---|---|
| A1 | **Noyau de force sans branchement et vectorisé** (4 paires à la fois en AVX2, masque à la place du `if`, constantes LJ sorties de la boucle quand tous les types ont les mêmes paramètres ; chemin portable conservé) | 0,766 | 1,5 à 2,5 | 26 à 46 % (×1,34 à ×1,85) | moyenne : si les défauts de cache dominent, le gain sera en bas de la fourchette |
| A2 | **Localité : trier les atomes par case dès le départ** (aujourd'hui le premier tri n'arrive qu'au pas 20) | 0,766 (+ voisins) | 1,1 à 1,4 sur la force | 7 à 22 % | moyenne-faible : je ne sais pas mesurer d'ici à quel point l'ordre initial est mauvais |
| A3 | **Construction des listes sans branchement** (`neighptr[n] = j; n += test`), tests invariants sortis de la boucle, parcours contigu des atomes triés | 0,201 | 2 à 3 | 10 à 13 % | moyenne-haute |
| A4 | **Positions et forces sur 4 doubles par atome** (`PAD` = 4, option `PAD4` déjà prévue par le code) pour charger un atome en une lecture alignée de 256 bits ; surtout utile comme support de A1 | 0,766 | 1,0 à 1,1 seul | 0 à 7 % | faible seul |
| A5 | **Liste de voisins compacte** (un seul tableau + décalages, au lieu de 100 emplacements par atome) : 1,76 Go → ≈ 0,65 Go, moins de pages touchées | 0,766 + 0,201 | 1,0 à 1,05 | 0 à 5 % ; mémoire −1,1 Go ; initialisation plus courte | moyenne |
| A6 | **Fusion de boucles simples** (`finalIntegrate` du pas n avec `initialIntegrate` du pas n+1 ; remise à zéro de `f`) | 0,020 | 1,3 | ≈ 0,5 % | moyenne ; à la limite du mesurable |
| A7 | **Préchargement logiciel** (`prefetch`) de `x[j]`/`f[j]` pour l'atome suivant | 0,766 | 1,0 à 1,15 | 0 à 10 % | faible |
| A8 | Communications : copies vectorisables, éviter le tampon intermédiaire | 0,013 | 1,5 | ≈ 0,4 % | faible intérêt |
| A9 | **Initialisation** : dimensionner les tableaux d'atomes une fois (`natoms` est connu) au lieu de 200 réallocations | hors `t_total` | — | 0 % sur `t_total` ; initialisation 20 s → quelques secondes (estimation) | haute |

Pistes écartées d'emblée :

- simple précision, inverse approché, potentiel tabulé : interdits (changent la physique) ;
- remplacer d'office la demi-liste par une liste complète : la valeur par défaut `--half_neigh 1` fait partie de l'interface ;
- parallélisme (threads, processus) : hors périmètre.

### Ordre d'attaque prévu

A1 (le plus gros levier) avec A4 comme support, puis A2 et A3, puis A5, et enfin les petites pistes (A6, A7, A8). A9 est traitée à part : elle ne change pas `t_total`, mais chaque exécution de mesure coûte 20 s d'initialisation pour 14 s de boucle.

Ce que cette analyse **ne sait pas** dire, faute d'outil : la part réelle des erreurs de prédiction de branchement et des défauts de cache dans les 17 cycles par paire ; si le compilateur a vectorisé quoi que ce soit ; l'effet des options de compilation du groupe sur ces boucles. C'est ce que la phase B doit éclairer.
