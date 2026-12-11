# Regard critique sur l'optimisation de miniMD par Claude Fable 5.2 (étape 5)

Sortie de LLM : écrit par Claude Opus 5.5 (`claude-opus-5-5`, session principale de Claude Code) le 2026-12-09 et 2026-12-10, à la demande du responsable du volet LLM du groupe.

Le point de départ est la v11 de Fable (`master` de `minimd-optim-llm`, `5fa836c`) :
- son rapport ([../claude-fable-5/RAPPORT.md](../claude-fable-5/RAPPORT.md)) et son journal ;
- ses extraits MAQAO ;
- mes propres mesures (journal de travail non publié ; mesures brutes dans `mesures/series.csv`).

Chaque critique est étayée par une mesure, faite par moi ou par Fable. Les essais qui la vérifient sont dans le journal de travail (non publié), les versions qui la corrigent dans [RAPPORT.md](RAPPORT.md).

## 1. Ce qui est solide

- **Méthode de mesure.** Séries alternées après une exécution de chauffe, sur un cœur performant contrôlé. Le gain n'est déclaré « concluant » qu'au-delà de 2 × CV. J'ai repris tel quel ce protocole, qui est meilleur que les mesures uniques habituelles.
  - J'ai reproduit les chiffres de Fable à 0,2 % près : référence 14,13 s, v11 3,761 s, soit ×3,76.
- **Non-régression.** 34 cas, couvrant :
  - les listes demi et complètes, avec ou sans Newton sur les fantômes ;
  - EAM ;
  - le chemin portable et le chemin général par type ;
  - PAD 3 ;
  - un grand rayon de coupure, une boîte non cubique et l'affichage tous les 10 pas.

  Elle a attrapé tout ce que j'ai cassé, et rien de ce que j'ai livré ne la contourne.
- **Analyse honnête de MAQAO.** Le rapport sépare ce que MAQAO a apporté de ce qui était trompeur : le conseil SoA, les accélérations potentielles qui supposent les données en L1, le symbole `__vfwprintf_internal`. Il dit aussi ce qui venait d'autres outils (`perf`, microbancs).
- **Les gros gains sont réels et bien expliqués** : suppression des branchements dans la force et dans la construction des listes, noyau AVX2 explicite, listes compactes.

## 2. Critiques de méthode

1. **Une version retenue sur un gain non concluant.** La v11 (grandes pages) est retenue avec un gain de 0,8 % pour un seuil de 1,9 %. C'est contraire à la règle que Fable s'était fixée. Le rapport le signale, mais la version est quand même dans la série livrée.
2. **Un réglage propre à la machine, jamais remis en cause.** La distance de préchargement (256) et le choix « 2 voisins sur 4 » sont réglés pour ce processeur. Ils sont mesurés, mais ni le rapport ni le code ne les rendent configurables.
3. **Les options du groupe prises telles quelles.**
   - `-Ofast` contient `-ffast-math`, que l'enseignant signale comme dégradant la précision ; la référence elle-même est compilée ainsi.
   - `-mprefer-vector-width=512` est sans objet sur un processeur sans AVX-512.

   Fable a montré que les options pèsent moins de 3 % (phase D). Il n'a pas mesuré ce que coûte l'abandon de `-ffast-math`. Je l'ai mesuré : **0,6 %** (GCC `-O3` IEEE strict), avec des résultats identiques à l'affichage. Le groupe peut donc retirer `-ffast-math` pour un coût négligeable.
4. **Le critère de précision** (T, U, P à 1e-6) est plus strict que celui de l'enseignant (< 1 %). Il est pertinent pour une version de référence, mais il a fermé la porte à toute variante approchée. Celles que j'ai essayées montrent qu'**un écart < 1 % au pas 20 ne suffit pas à juger une variante**. Avec un élagage trop agressif, T, U, P restaient à 4e-4 près au pas 20, alors que la physique était fausse sur 2 000 pas : moyennes décalées de 7 à 15 erreurs statistiques, dérive de l'énergie 5 à 10 fois plus forte. Il faut un contrôle long (`scripts/physique.py`).
5. **Pas de vérification de l'ensemble de la boucle par `perf stat` topdown.**
   - Le diagnostic « branchements ou caches » de Fable est juste pour le code d'origine, mais n'a pas été refait sur la v11.
   - Sur la v11, on trouve : *backend bound* 53,5 %, dont *core bound* 36,3 % et *memory bound* 17,3 % ; *retiring* 41,6 % ; mauvaises prédictions 2,5 %.
   - C'est désormais la latence et le débit des ports qui limitent, plus les branchements.

## 3. Critiques sur l'algorithme

### 3.1 Construction des listes de voisins (17 % du temps de la v11)

Trois défauts, corrigés dans les v12 à v14 :

| Défaut | Conséquence | Correction | Gain mesuré |
|---|---|---|---|
| Nombre de cases hérité de miniMD sans examen : 5/6 de la taille du réseau, 83 cases de 2,02 σ | ≈ 285 candidats testés par atome pour 39 retenus (14 %) | cases d'une demi-portée de voisinage (règle de LAMMPS), soit 119 cases et ≈ 145 candidats | v14 : `t_neigh` −15,6 %, `t_force` −3,8 % (meilleure localité), `t_total` −4,9 % |
| Test sur 4 candidats et écriture `_mm_storeu_si128`, de type *may_alias* : le compilateur relit `bin_x`, `bin_y`, `bin_z` et `bin_atom` après chaque écriture ; une fin de rangée mal prédite par rangée | chaîne `n += popcount` de 4 cycles par paquet de 4 | 8 candidats à la fois (`vpermd`), pointeurs copiés en variables locales, paquets préparés une fois par case | v12 : `t_neigh` −23,9 %, `t_total` −4,4 % |
| Construction et copie rangée par case passées sur le seul thread maître (v05, v06) | **le S2 est bloqué** : à 8 threads, la construction ne s'accélère pas | une tranche d'atomes et une zone de la liste par thread | v13 : à 8 threads, `t_neigh` 0,519 → 0,076 s ; aucun coût à 1 thread |

Le rapport de Fable notait lui-même la construction sur un seul thread comme une limite pour le S2. Elle était pourtant évitable sans rien perdre en séquentiel.

### 3.2 Noyau de force (≈ 71 à 75 % du temps)

- **Il est proche de la limite de cette structure de listes**, et l'analyse de Fable (ports, microbancs) est juste.
  - Par paquet de 4 voisins, il y a ≈ 16 opérations sur les ports multiplication/FMA et ≈ 17 sur les ports addition/permutation, dont 11 réorganisations de registres.
  - Le débit des ports permet ≈ 8,5 cycles par paquet ; on en mesure ≈ 16,4. CQA en annonce 12,5 : le modèle de coût statique sous-estime d'un facteur 1,3.
  - `perf annotate` place les cycles sur les FMA qui attendent la force, c'est-à-dire sur la **chaîne de latence** division → sr6 → force.
- **Raccourcir cette chaîne paie.** Avec σ² au numérateur de la division, il y a une multiplication de moins sur la chaîne : v15, `t_force` −2,3 %. Fable ne l'avait pas vu.
- **Ce qui ne paie pas**, mesuré dans cette reprise (voir [RECHERCHE.md](RECHERCHE.md) pour les pistes écartées sur la foi de la littérature) :

  | Essai | Effet sur `t_force` (temps) |
  |---|---|
  | déroulage par 2 | +3,5 % |
  | déroulage par 4 | +14,7 % (registres renvoyés en mémoire) |
  | diffusion de la force par la mémoire au lieu des `vpermpd` | +70 % (2,75 → 4,67 s) |
  | factices différents par liste | aucun effet |
  | ordre de Morton | +3 % |

- **29 % des paires de la liste sont hors du rayon de coupure.**
  - Fable ne l'a pas traité, et il avait raison pour la version stricte. Pour n'en perdre aucune avec 4 M atomes (vitesse maximale de 5 à 7), il faudrait élaguer tous les 2 pas, ce qui coûte autant que ce qu'on gagne.
  - En variante tolérante, un élagage tous les 5 calculs avec une marge de 0,1 donne −8,6 % sur `t_force` en gardant la physique (`-DLJ_PRUNE`).
- **Le noyau en simple précision n'est pas fait** : estimé à ×1,2 à ×1,6 sur la force par la recherche, mais coûteux à écrire en AVX2 avec des positions AoS et la mise à jour dispersée de `f[j]`. C'est la plus grosse piste restante pour une variante tolérante.

### 3.3 Parallélisme (S2)

- À plusieurs threads, le calcul de force repasse par `compute_halfneigh_threaded` d'origine : opérations atomiques sur `f[j]`, pas de vectorisation. **À 8 threads, il est plus lent que le noyau AVX2 sur un seul thread** : 4,19 s pour 864 000 atomes et 100 pas, contre ≈ 2,9 s estimé.
- Les optimisations de la force de Fable ne profitent donc pas au S2. Il faudra au choix :
  - un noyau AVX2 parallèle avec deux couleurs de tranches ;
  - des tampons privés limités au halo ;
  - ou la liste complète sans Newton.

  Détail dans [RECHERCHE.md](RECHERCHE.md).

## 4. Les notes de l'enseignant, point par point

| Point | Ce qu'en dit la v11 de Fable | Ce que j'ai mesuré ou ajouté |
|---|---|---|
| Erreur acceptable < 1 % | critère plus strict (1e-6) | deux niveaux : versions strictes à 1e-6, variantes tolérantes < 1 % avec contrôle sur 2 000 pas |
| Déroulage, `omp unroll partial(4)` | `-funroll-loops` dans les options, sans effet sur la boucle chaude | `#pragma GCC unroll 2` puis `4` : la force prend 3,5 % puis 14,7 % de temps en plus (16 registres `ymm`) |
| Goulet d'étranglement | branchements (code d'origine) | v11 : *core bound* (latence et ports), *memory bound* 17 % |
| Accélérations potentielles | analysées, jugées trompeuses | v15 : `speedup_if_fully_vectorised` 1,18, `if_FP_only` 1,32 ; même biais : données supposées en L1 |
| Pas 1 (i++) | liste de voisins indirecte, copie rangée par case en SoA (accès à pas 1 dans la construction) | inchangé |
| Rapport CQA, modèle de coût | 13,0 cycles par paquet sur la v11 | 12,5 cycles sur la v15, contre ≈ 16,4 mesurés : le modèle statique sous-estime de 30 % |
| *Gather* `a[i] = b[ind[i]]` | essai de `vgatherdpd` : +73 % sur `t_force` | confirmé par la recherche : sur ce processeur, `vgatherdpd` (7 uops) coûte plus cher que 4 chargements et une transposition |
| Compilateurs et options | 12 variantes, toutes dans 3 % | 8 variantes sur la v15, toutes dans 1,3 %. Meilleure : clang `-O3 -ffast-math` (+1,1 %) |
| `-fno-math-errno` contre `-ffast-math` | non mesuré | `-O3 -fno-math-errno` : −0,5 % seulement par rapport à `-Ofast`, résultats identiques |
| `-lalm -lm` | — | sans objet : aucune fonction de libm dans la boucle chaude (LJ). EAM n'utilise que `vsqrtpd` |
| Rangs MPI, *skew* | hors périmètre | non mesuré. cpu0 plafonne à 5,3 GHz contre 5,4 GHz pour les autres P-cœurs : un décalage de fréquence possible entre rangs |
| *False sharing*, scaling ×8 sur 8 threads | construction sur un thread, noyau AVX2 sur un thread | construction parallèle rétablie (v13, corrigée en v16) ; noyau multithread à refaire (voir § 3.3) |

## 5. Limites de ma propre reprise

- Même machine, même compilateur, aucune autre architecture testée.
- **Valeurs absolues incomparables d'une série à l'autre.** La machine a changé d'état pendant la session : la v13 a mesuré 3,61 s puis 3,85 s selon le moment. Seules les comparaisons à l'intérieur d'une même série alternée font foi. La série finale de [RAPPORT.md](RAPPORT.md) remesure toutes les versions ensemble.
- **La variante tolérante n'est validée que pour ses réglages par défaut** (5 / 0,1), sur le système de 32 000 atomes. Pour le cas de 4 M atomes, la vitesse maximale est plus grande : le contrôle sur 2 000 pas y serait trop long, d'où seulement les comparaisons à 20 et 60 pas.
- **Mes propres erreurs**, que la vérification indépendante ou mes contrôles ont trouvées :
  - **un bogue réel dans ma v13** : chevauchement des listes de deux threads quand les atomes d'une tranche ont presque `maxneighs` voisins. Le cas du groupe ne le déclenche pas. Corrigé par la v16.
  - la marge d'élagage par défaut codée à 0,05 au lieu de 0,1 ;
  - un message de commit qui attribuait à un réglage les chiffres d'un autre.

  La critique vaut donc aussi pour moi : sans relecture indépendante, un bogue silencieux serait parti dans la branche.
- **La recherche bibliographique** a été faite par un sous-agent (voir [RECHERCHE.md](RECHERCHE.md)). Deux de ses recommandations se sont révélées fausses à la mesure : la diffusion de la force par la mémoire, et l'hypothèse d'une mauvaise prédiction à chaque fin de liste.
