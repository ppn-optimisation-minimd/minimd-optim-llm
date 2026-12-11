# Gain individuel de chaque optimisation (étude d'ablation)

*Document produit par Claude Opus 5.5, 2026-12-10. Privé ; à relire avant tout usage dans le rapport.*

## Pourquoi

Les versions v01 à v16 sont **cumulatives** : chaque version part de la précédente. Le gain
mesuré au moment du commit est donc l'apport d'une modification *une fois les précédentes en
place*, pas son effet propre. Ici, chaque modification est mesurée de trois façons, dans **une
seule série** (mêmes conditions machine pour tous les chiffres) :

1. **Seule sur l'origine** : miniMD d'origine (`62c4734`, options du groupe) + cette modification seulement.
2. **Dans l'ordre** : v(N) comparée à v(N−1) (toutes les versions remesurées ensemble).
3. **Retirée de la version finale** : v16 moins cette modification seulement (combien on perd sans elle).

## Protocole

- Cas du groupe (`-i launcher/in.param_analyse.miniMD -s 100`, 4 M d'atomes, 20 pas), 1 processus,
  1 thread, CPU 0 (cœur performant), 34 binaires alternés, 5 passages après une exécution de chauffe,
  température du boîtier 53 à 57 °C. Médiane de `t_total` (temps de la boucle de simulation).
- Chaque variante « seule » ou « retirée » est obtenue en appliquant (ou en retirant) le diff
  `git diff vN~1 vN -- ref` sur une copie des sources, hors git. Ajustements faits à la main quand
  le diff ne s'applique pas tel quel :
  - v05 seule : ajout de l'appel `sort_into_bins` après `binatoms` (le bloc du diff ne s'appliquait pas) ;
  - v11 seule : grandes pages sur les tableaux qui existent dans le code d'origine (atomes, liste de voisins) ;
  - v16 sans v10 : suppression des 4 `_mm_prefetch` ; v16 sans v11 : `madvise` neutralisé ;
    v16 sans v01 : `nmax += DELTA` d'origine.
- **Précision** : les 17 variantes « seule » et « retirée » passent la non-régression rapide (32 cas,
  1e-6) ; sur le cas du groupe, T, U, P des 34 binaires sont identiques à ceux de l'origine.
- **Bruit** : trois variantes dont le noyau de force est strictement celui d'origine (v01, v07, v11
  seules) sortent toutes à −1,8 / −1,9 % : c'est un effet de binaire (disposition du code), pas un
  gain. **Sur l'origine, un écart de moins de ~2 % est considéré comme nul.** Sur v16, le seuil
  (2 × CV) est de 0,7 %.
- Une exécution aberrante (v05 dans l'ordre, 1er passage : 8,6 s contre 5,8 s pour les 4 autres)
  ne change pas la médiane.

## Résultat

Temps de référence : origine **14,22 s**, v16 **3,44 s** (×4,13).

| Version | Modification | Seule sur l'origine | Dans l'ordre | Retirée de v16 |
|---|---|---|---|---|
| v01 | Croissance géométrique des tableaux d'atomes | ≈ 0 (*init* 20,6 → 6,1 s) | −1,6 % (bruit) | ≈ 0 (*init* +5,5 s) |
| v02 | Force LJ sans branchement, vectorisée (`omp simd`) | **−29,2 %** | **−28,0 %** | indissociable |
| v03 | Noyau AVX2 explicite, listes complétées à 4 | −14,9 % de plus que v02 seule (v02+v03 : **−39,7 %**) | **−15,0 %** | indissociable |
| v04 | Atomes sur 4 réels alignés (PAD 4) | — (suppose v03) | −7,6 % | indissociable |
| v05 | Listes : copie rangée par case, test vectorisé | **−16,0 %** (`t_neigh` 2,85 → 0,59 s) | **−26,9 %** | indissociable |
| v06 | Listes rangées bout à bout | — (suppose v05) | **−22,2 %** | indissociable |
| v07 | Intégration : boucles à plat | ≈ 0 | −1,3 % (non concluant) | +0,1 % (nul) |
| v08 | Intégration : demi-pas fusionnés | ≈ −1 % (`t_other` −34 %) | −3,1 % | **+3,6 %** |
| v09 | Tri spatial des atomes à l'initialisation | **−12,0 %** | −6,0 % | **+4,3 %** |
| v10 | Préchargement logiciel dans le noyau AVX2 | — (suppose v03) | −5,2 % | +2,4 % |
| v11 | Grandes pages (`madvise`) | ≈ 0 (*init* 20,6 → 9,6 s) | −0,7 % | ≈ 0 (*init* +0,6 s) |
| v12 | Listes : test sur 8 candidats | — (suppose v05) | −4,6 % | non mesuré |
| v13 | Listes construites par tous les threads | — (S2) | +0,1 % (nul en séquentiel) | non mesuré |
| v14 | Cases d'une demi-portée de voisinage | **−17,4 %** | −3,7 % | **+4,1 %** |
| v15 | σ² au numérateur de la division (noyau AVX2) | — (suppose v03) | −1,6 % | +2,0 % |
| v16 | Correction du chevauchement entre threads | — (pas une optimisation) | −0,2 % (nul) | — |

« Indissociable » : v02 à v06 sont les fondations du code final (noyau AVX2, disposition PAD 4,
nouvelle construction des listes) ; les retirer revient à réécrire le code.
« Non mesuré » : v12 et v13 ont été réécrites par la suite (v13 puis v16 modifient le même code) ;
leur retrait isolé n'a pas de sens.

**Temps d'horloge complet** (processus entier, initialisation comprise) : origine 34,8 s, dont
20,6 s d'initialisation ; v16 6,1 s, dont 2,7 s d'initialisation (×5,7). L'essentiel du gain
d'initialisation vient de v01 (croissance des tableaux) et de v11 (grandes pages).

## Ce qu'il faut retenir pour la présentation

1. **Les gains ne s'additionnent pas.** Exemple : v14 (cases plus petites) gagne −17,4 % seule sur
   l'origine, mais seulement −3,7 % dans l'ordre, parce que v05 et v09 ont déjà amélioré la
   localité des voisins. À l'inverse, v08 ne gagne presque rien seule, mais coûte +3,6 % si on la
   retire de v16 : quand le reste est 4 fois plus rapide, l'intégration pèse 4 fois plus lourd.
2. **Trois leviers dominent** :
   - la vectorisation du calcul des forces (v02 + v03 : −39,7 % à elle seule) ;
   - la construction des listes de voisins (v05 seule : −16 % du total, `t_neigh` ÷ 4,8) ;
   - la localité des données (v09 tri spatial −12 %, v14 cases plus fines −17,4 %, seules).
3. **Optimisations sans effet mesurable sur `t_total`** : v07, v11, v13 (et v01, qui ne vise que
   l'initialisation). v13 est utile pour le S2 (construction parallèle), pas pour le S1.
4. **Pourquoi v14 seule accélère le calcul des forces de l'origine (vérifié, voir plus bas).**
   Ce n'est pas la localité mémoire (mon hypothèse de départ était fausse), c'est la **prédiction
   de branchement** du test `if (rsq < cutforcesq)` du noyau d'origine.

## Vérification de v14 avec MAQAO et `perf` (2026-12-10)

ONE-View (`-R1 --uarch=RAPTOR_LAKE`, cas du groupe), extraits dans `maqao/ablation_origine/` et
`maqao/ablation_seul_v14/` :

| Boucle (MAQAO) | Origine | Origine + v14 | CQA (cycles/itération, vectorisation) |
|---|---|---|---|
| Loop 51, `force_lj.cpp:221-242` (force) | 11,26 s | 8,75 s (−22 %) | 6,5 et 40 % dans les deux cas : **même code machine** |
| Loop 152, `neighbor.cpp:168-179` (candidats) | 5,25 s | 3,16 s (−40 %) | 5,33 dans les deux cas |

L'analyse statique est identique : le gain vient de l'exécution. `perf record` sur le CPU 0,
compteurs attribués à `ForceLJ::compute` :

| `ForceLJ::compute` | Origine | Origine + v14 | Écart |
|---|---|---|---|
| Cycles | 65,0 G | 54,2 G | −16,6 % |
| Erreurs de prédiction de branchement | 686 M | 442 M | **−36 %** |
| Défauts de cache L1 (chargements) | 93 M | 136 M | +47 % |
| Défauts de cache L3 (chargements) | 7,4 M | 9,8 M | +32 % (peu d'échantillons) |

- Les défauts de cache **augmentent** : la localité n'explique pas le gain.
- Les erreurs de prédiction baissent d'un tiers. Le noyau d'origine teste chaque voisin
  (`rsq < cutforcesq`) ; environ 29 % des voisins de la liste sont dans la peau, hors du rayon de
  coupure. Avec des cases de 2,02 σ, chaque case du stencil mélange voisins proches et voisins de
  la peau : l'issue du test est presque aléatoire. Avec des cases de 1,40 σ, les cases centrales
  ne contiennent que des voisins à l'intérieur du rayon et les cases du bord surtout des voisins
  de la peau : la liste, rangée case par case, produit de longues suites de même issue, que le
  prédicteur devine. Chaque erreur évitée coûte ici environ 40 cycles (10,8 G cycles / 244 M), plus
  que la pénalité nominale (~17 cycles) : une erreur annule aussi les chargements de `x[j]` déjà
  lancés par anticipation.
- Pour la construction des listes, le gain vient surtout du nombre de candidats testés
  (≈ 285 → 145 par atome, d'après le message du commit v14) : erreurs de prédiction 420 → 297 M,
  cycles 27,3 → 19,5 G.
- Cela explique pourquoi v14 rapporte beaucoup moins dans l'ordre (−3,7 %) : depuis v02, le noyau
  de force n'a plus de branchement (le test est un masque), il ne reste que le gain sur la
  construction des listes.

## Fichiers

- Mesures brutes : `mesures/ablation.csv` (série `ablation`, 170 exécutions).
- Diffs appliqués : `ablation/v01.patch` … `ablation/v16.patch` ; calcul des gains : `ablation/gains.txt`.
- MAQAO : `maqao/ablation_origine/`, `maqao/ablation_seul_v14/` (extraits CSV ; `lprof_categorization.csv` contient le nom de la machine, à ne pas publier).
- Sources et binaires des 34 variantes : non publiés (régénérables à partir des diffs).
