# Analyse B — avec le rapport MAQAO complet (ONE-View)

Date : 2026-11-25. Auteur : Claude Fable 5. `analyse_A.md` est figé depuis le début de cette phase (sha256 `6b6d7207…f26d2a`).

Commande :
`maqao oneview -R1 --uarch=RAPTOR_LAKE --mpi-command="mpirun -np 1" --xp=results/optim-llm/claude-fable-5/maqao/ov_ref --show-program-output -- bin/miniMD_ref -i launcher/in.param_analyse.miniMD -s 100`

Sources exploitées : `shared/run_0/global_metrics.csv`, `shared/run_0/expert_loops.csv`, `shared/lprof_run_0/*.csv`, la page d'accueil du rapport HTML, et les rapports CQA par boucle (`maqao cqa --uarch=RAPTOR_LAKE [conf=all] loop=N`).
Extraits conservés dans `maqao/phaseB/` (jamais la page d'environnement).

Toutes les valeurs citées sont **celles de MAQAO**. Quand j'ajoute un raisonnement ou une mesure d'un autre outil, c'est dit.

## 1. Ce que dit le rapport

### 1.1 Métriques globales (toute l'exécution, 34,3 s, initialisation comprise)

| Métrique MAQAO | Valeur | Remarque |
|---|---|---|
| Total Time | 34,32 s | dont ≈ 20 s d'initialisation, hors `t_total` |
| Time in user code | 54,1 % | |
| Time in analyzed loops / innermost loops | 54,0 % / 52,4 % (17,72 s / 17,19 s) | |
| Catégories lprof | Exe 54,1 %, System 36,0 %, IO 9,4 %, MPI 0,4 % | |
| Compilation Options Score | 100 % (« good ») | aucune remarque sur les options du groupe |
| Array Access Efficiency | 27,8 % (« medium ») | |
| Speedup if Fully Vectorised | 1,63 (2 boucles pour 80 % du gain) | |
| Speedup if FP Vectorised | 1,41 (2 boucles) | |
| Perfect Flow Complexity | 1,14 | |
| Speedup if No Scalar Integer (« clean ») | 1,06 (1 boucle) | |
| Speedup if FP Arithmetic Only | 1,10 (3 boucles) | |
| Speedup if L1, iterations count | « Not Available » | pas de mesure dynamique des accès mémoire avec `-R1` |

Ces accélérations potentielles sont rapportées au temps total de l'application (34,3 s), donc diluées par l'initialisation.

### 1.2 Boucles (`expert_loops.csv`)

| Boucle | Source | Couverture | Temps | Chemins | Taux de vect. | Efficacité vect. | Cycles CQA | … si FP vect. | … si tout vect. | Sans entiers scalaires | FP seul |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 51 | `force_lj.cpp:221-242` | 32,2 % | 10,56 s | 2 | 40,4 % | 35,1 % | 6,50 | 2,75 (×2,36) | 2,03 (×3,20) | ×1,00 | ×1,04 |
| 152 | `neighbor.cpp:168-179` | 13,9 % | 4,56 s | 7 | 25,0 % | 26,0 % | 5,33 | 2,47 (×2,16) | 1,00 (×5,33) | ×1,52 | ×1,78 |
| 87 | `force_lj.cpp:221-248` | 3,5 % | 1,14 s | 2 | 33,9 % | 33,5 % | 7,50 | 3,00 (×2,50) | 2,35 (×3,20) | ×1,00 | ×1,00 |
| 150 | `neighbor.cpp:144-150,168` | 1,2 % | 0,39 s | 27 | 0 % | 16,7 % | 4,67 | 4,67 (×1,00) | 0,64 (×7,27) | ×1,00 | ×2,33 |
| 6 | `integrate.cpp:50-53` | 0,56 % | 0,185 s | 1 | 100 % | 100 % | 6,00 | 6,00 (×1,00) | 6,00 (×1,00) | ×1,00 | ×1,00 |
| 151 | `neighbor.cpp:150-165` | 0,55 % | 0,18 s | 18 | 11,1 % | 24,1 % | 9,50 | 5,11 (×1,86) | 1,68 (×5,65) | ×1,12 | ×1,27 |
| 52 | `force_lj.cpp:195-196` | 0,32 % | 0,105 s | 1 | 100 % | 100 % | 12,00 | 12,00 (×1,00) | 12,00 (×1,00) | ×1,00 | ×12,0 |
| 8 | `integrate.cpp:63` | 0,31 % | 0,10 s | 1 | 100 % | 100 % | 8,00 | 8,00 (×1,00) | 8,00 (×1,00) | ×1,00 | ×1,33 |

### 1.3 CQA, boucle 51 (force) — `maqao/phaseB/cqa_ref_boucle51_force_expert.txt`

- « The structure of this loop is probably <if then [else] end> », 2 chemins ; « The presence of multiple execution paths is typically the main/first bottleneck » ; conseil : supprimer les conditions (les sortir de la boucle, ou les transformer en déplacements conditionnels, MIN/MAX).
- Chemin 1 (paire sous le rayon de coupure) : **9,00 cycles** par itération (données supposées en L1) ; 40 instructions, 37 micro-opérations ; 31 opérations flottantes (14 additions/soustractions, 16 multiplications, 1 division) ; 104 octets lus, 24 écrits.
- Chemin 2 (paire rejetée) : **4,00 cycles**.
- « Your loop is poorly vectorized. Only 32 % of vector register length is used » ; 13 instructions flottantes scalaires, 6 sur deux éléments (registres XMM, 128 bits) ; la division est scalaire (`VDIVSD`, latence 13-15 cycles, 4 cycles de débit).
- Goulet d'étranglement des unités d'exécution : « the FP multiply/FMA unit is a bottleneck » (9 micro-opérations sur chacun des ports P0 et P1) ; sans lui : 9,00 → 7,17 cycles (×1,26). Front-end : 7,17 cycles.
- « Slow data structures access : irregular (variable stride) or indirect : 6 occurrence(s) ».
- « 14 % of peak computational performance is used (3,44 out of 24 FLOP per cycle) ».
- Conseils : « Try another compiler », « Remove inter-iterations dependences », « If your loop streams arrays of structures (AoS), try to use structures of arrays instead (SoA) », appariement FMA (×1,04 à ×1,06).
- CQA écrit aussi « unrolled by 7 (including vectorization) » ; l'assembleur affiché ne montre qu'une paire par itération. Je tiens cette phrase pour une erreur d'interprétation de l'outil.

### 1.4 CQA, boucle 152 (voisins) — `maqao/phaseB/cqa_ref_boucle152_voisins_expert.txt`

- 7 chemins d'exécution, même avertissement « multiple execution paths ».
- Chemin moyen : 4,17 cycles par candidat en L1 (de 2,00 à 5,00 selon le chemin) ; ≈ 24 instructions dont seulement 7,7 opérations flottantes ; « Your loop is poorly vectorized », passage possible à 0,89 cycle (×4,67).
- Sur plusieurs chemins : « front-end is a bottleneck » (×1,18 à ×1,30) — beaucoup d'instructions entières de contrôle et de calcul d'adresse pour peu de calcul, cohérent avec « Speedup if no scalar integer » = 1,52.
- « Irregular or indirect : 3 à 4 occurrence(s) ».

### 1.5 Boucles simples

Boucles 6, 8 (intégration) et 52 (remise à zéro de `f`) : « fully vectorized, using full register length », limitées par les unités de lecture/écriture mémoire. Rien à gagner par la vectorisation.

## 2. Comparaison avec l'analyse A

### 2.1 Ce que le rapport confirme

| Point de l'analyse A | Élément MAQAO qui le confirme |
|---|---|
| Deux boucles internes concentrent le temps | boucles 51 et 152 : 32,2 % + 13,9 % du temps total, soit 85 % des 17,72 s passées dans les boucles (même profileur, donc confirmation attendue) |
| Le `if(rsq < cutforcesq)` est le premier problème de la boucle de force | CQA boucle 51 : 2 chemins, « multiple execution paths is typically the main/first bottleneck » ; métrique globale Perfect Flow Complexity = 1,14 |
| La boucle de force n'est pas vraiment vectorisée | CQA : « poorly vectorized », efficacité 35,1 %, division scalaire `VDIVSD` |
| Accès indirects par `j` | CQA : « irregular or indirect : 6 occurrence(s) » ; Array Access Efficiency = 27,8 % |
| La construction des listes souffre de son flot de contrôle | boucle 152 : 7 chemins ; boucle 150 : 27 chemins ; boucle 151 : 18 chemins |
| Les boucles d'intégration sont déjà bien compilées | boucles 6, 8, 52 : « fully vectorized », limitées par la mémoire |

### 2.2 Ce que le rapport ajoute

1. **Un coût statique par itération et un plafond de gain.** Boucle 51 : 6,50 cycles en moyenne, 2,03 si entièrement vectorisée (×3,20), 2,75 si seul le flottant l'est (×2,36). Boucle 152 : 5,33 cycles, 1,00 si entièrement vectorisée (×5,33). L'analyse A n'avait que des fourchettes devinées (×1,5 à ×2,5 et ×2 à ×3).
2. **Le goulet d'étranglement par port d'exécution** de la boucle de force : les multiplications/FMA (16 multiplications par paire, ports P0/P1 saturés à 9 micro-opérations chacun). L'analyse A n'en savait rien. Conséquence pratique : chaque multiplication retirée du corps de boucle compte (constantes `48·ε·σ⁶` précalculées quand les paramètres sont uniformes).
3. **Le poids des instructions entières dans la boucle 152** : « Speedup if no scalar integer » = 1,52 et front-end limitant. Les tests `halfneigh`/`ghost_newton`, les extensions de signe et les calculs d'indices pèsent presque autant que le calcul de distance. L'analyse A le soupçonnait (§2.3, point 3) sans pouvoir le chiffrer.
4. **La vectorisation partielle existante** : le compilateur a déjà regroupé `x` et `y` par paires dans des registres de 128 bits (`VSUBPD`, `VFMADD231PD`, `VFNMADD213PD` sur XMM). L'analyse A disait « pas de vectorisation » : c'était trop tranché.
5. **Le score des options de compilation : 100 %.** MAQAO ne trouve rien à redire aux options du groupe.
6. **Le poids de l'initialisation dans l'exécution complète** : System 36,0 % + IO 9,4 %, soit presque la moitié des 34,3 s.

### 2.3 Ce que le rapport contredit, ou ce sur quoi je le contredis

1. **Coût statique contre temps mesuré.** CQA annonce 9 cycles (chemin 1) et 4 cycles (chemin 2) par paire, soit ≈ 7,5 cycles en pondérant 71 % / 29 % (ma pondération, d'après les rayons 2,5 et 2,8), ou 6,5 d'après MAQAO. Or la boucle 51 consomme 10,56 s pour 22 appels × 155 millions de paires, soit ≈ 3,1 ns par paire : ≈ 16 cycles à 5 GHz (fréquence supposée, à mesurer). **Le temps réel est environ deux fois le coût statique.** L'écart ne peut venir que de ce que CQA ne modélise pas : défauts de cache et erreurs de prédiction de branchement. MAQAO le dit lui-même (« assuming all data fit into the L1 cache ») mais ne donne aucun moyen, avec `-R1`, de savoir lequel des deux domine (« Speedup if L1 : Not Available »). Les ×3,20 et ×5,33 sont donc des **plafonds optimistes**, pas des prévisions.
2. **Conseil « AoS → SoA ».** CQA le propose pour la boucle 51. Je ne le suis pas : ce conseil vaut pour un parcours contigu (« if your loop *streams* arrays of structures »), or ici l'atome `j` est atteint par indirection. Avec `x[3j], x[3j+1], x[3j+2]` contigus, un atome voisin coûte une ligne de cache (parfois deux) ; avec trois tableaux séparés, il en coûterait trois. C'est un raisonnement, pas une mesure ; il contredit le conseil générique de l'outil.
3. **Conseil « Try another compiler ».** Non applicable en phase C (options et compilateur du groupe imposés) ; il est repris en phase D.
4. **« IO 9,4 % » et `__vfwprintf_internal` (3,08 s).** miniMD n'imprime presque rien. Vérification avec `perf record` (autre outil) : les mêmes échantillons sont attribués à `__memmove_avx_unaligned_erms` (21,8 % des cycles du cœur performant, appelée depuis `Atom::growarray`). **MAQAO se trompe de nom de symbole dans la libc, et donc de catégorie** : ce n'est pas de l'entrée-sortie mais la recopie des tableaux d'atomes à chaque agrandissement. Cela confirme l'hypothèse de l'analyse A (§1.3).
5. **« Compilation Options Score 100 % ».** Le score ne signale pas que `-mprefer-vector-width=512` est sans objet sur un processeur sans AVX-512 (la liste d'options affichée par MAQAO contient d'ailleurs `-mno-avx512f`), ni que `-fno-inline-functions` peut coûter cher. À vérifier en phase D.
6. **« Unrolled by 7 »** (boucle 51) : contredit par l'assembleur du même rapport.

### 2.4 Ce que le rapport ne dit pas

- Rien sur la **localité** : l'ordre des atomes, le tri tardif (pas 20), la taille des tableaux par rapport aux caches. La piste A2 n'est ni confirmée ni infirmée.
- Rien sur le **taux d'erreurs de prédiction** du branchement de coupure : CQA voit deux chemins, pas leur caractère aléatoire.
- Rien sur la **liste de voisins surdimensionnée** (100 emplacements par atome, 1,76 Go) ni sur la mémoire en général (pas de compteur DRAM disponible : « total_dram_read : 0 B »).
- Rien sur les **indirections par type** inutiles (`cutforcesq[type_ij]`, etc.) : CQA les compte parmi les accès « indirects », sans pouvoir savoir que toutes les cases contiennent la même valeur. Seule la lecture de `ljs.cpp` le montre.
- Rien sur l'**algorithme** : 287 candidats testés pour 39 retenus, une seule reconstruction des listes dans `t_total`.

## 3. Ce que cela change au classement

| Rang B | Piste | Rang A | Évolution et raison |
|---|---|---|---|
| B1 | Noyau de force : supprimer le branchement (masque), vectoriser par 4 (AVX2) avec chemin portable, constantes LJ sorties de la boucle | A1 | **Confirmée et précisée.** CQA désigne le chemin multiple comme premier goulet et chiffre le plafond : ×2,36 (FP vectorisé) à ×3,20 (tout vectorisé) sur la boucle 51. Goulet multiplications/FMA : réduire le nombre de multiplications. Gain attendu sur `t_total` : 30 à 45 % si la mémoire ne domine pas. |
| B2 | Construction des listes : sans branchement, tests invariants hors de la boucle, moins d'arithmétique entière, parcours contigu | A3 | **Remontée.** Plafond CQA ×5,33 et « no scalar integer » ×1,52 : la marge est plus grande que je ne le pensais. Gain attendu : 10 à 15 %. |
| B3 | Localité : tri des atomes dès le départ | A2 | **Inchangée, toujours non chiffrée.** MAQAO n'apporte aucun élément ; mais l'écart entre coût statique et temps mesuré (§2.3, point 1) montre qu'il y a ≈ 50 % du temps de la boucle de force à expliquer par les caches et les branchements. À départager avec `perf stat`. |
| B4 | Atomes sur 4 doubles (`PAD` 4) comme support du noyau vectorisé | A4 | **Maintenue contre le conseil SoA de CQA** (§2.3, point 2). |
| B5 | Liste de voisins compacte | A5 | Inchangée ; MAQAO muet. |
| B6 | Préchargement logiciel | A7 | Inchangée ; dépend du diagnostic de B3. |
| B7 | Fusion des boucles simples | A6 | **Descendue.** Déjà « fully vectorized », limitées par les unités mémoire ; le gain ne peut venir que d'une passe mémoire en moins (≈ 0,5 %). |
| B8 | Communications | A8 | Inchangée (0,4 % du temps total d'après lprof). |
| B9 | Initialisation (`growarray`) | A9 | **Confirmée** par les catégories System + IO (45 % de l'exécution) et par l'identification de `memmove`. Toujours hors `t_total`. |
| B10 | Options de compilation (inlining, largeur de vecteur, autre compilateur) | — | **Nouvelle**, pour la phase D : le score de 100 % ne dit rien, le conseil « try another compiler » de CQA non plus, mais c'est la seule piste que le rapport laisse entièrement ouverte. |

Première action de la phase C, avant toute modification : mesurer avec `perf stat` (erreurs de prédiction, défauts de cache) ce que MAQAO ne donne pas, pour savoir si B1 doit commencer par le branchement ou par la mémoire.
