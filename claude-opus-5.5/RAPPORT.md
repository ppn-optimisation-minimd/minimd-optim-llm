# Rapport : reprise de l'optimisation de miniMD par Claude Opus 5.5 (étape 5)

Sortie de LLM : écrit par Claude Opus 5.5 (`claude-opus-5-5`, effort `xhigh`), session principale de Claude Code (extension VS Code), du 9 au 11 décembre 2026, à la demande du responsable du volet LLM.

Le travail repart de la v11 de Claude Fable 5.2 (`5fa836c`). Le code est sur la branche locale `optim-claude-opus-5.5` du sous-module `optim-llm` ; rien n'est poussé.

Documents liés :
- [CRITIQUE.md](CRITIQUE.md) : regard critique sur le travail de Fable et sur les notes de l'enseignant ;
- [ABLATION.md](ABLATION.md) : gain de chaque optimisation prise seule, à son rang, et retirée de la version finale ;
- [RECHERCHE.md](RECHERCHE.md) : recherche bibliographique (sous-agent) ;
- JOURNAL.md (non publié) : chaque essai, avec ses mesures ;
- [PROMPTS.md](PROMPTS.md) : les demandes du responsable du volet LLM mot pour mot, les questions de cadrage et la justification des choix.

## 1. Résultat

Série `final2` : binaires alternés après une exécution de chauffe, sur le **CPU 6 réservé** (aucun autre logiciel n'a le droit d'y tourner, § 9), un processus et un thread. Médiane ± écart-type ; gain jugé concluant s'il dépasse deux fois le coefficient de variation.

**Cas du groupe** (`-s 100`, 4 M d'atomes, 20 pas, 12 exécutions) :

| Version | `t_total` (s) | Accélération / origine | Écart à la v16 (apparié) | `t_force` | `t_neigh` | `t_comm` | `t_other` | Initialisation | Mémoire |
|---|---|---|---|---|---|---|---|---|---|
| miniMD d'origine (options du groupe) | 14,186 ± 0,168 | ×1 | | 10,856 | 2,840 | 0,194 | 0,297 | 20,5 s | 2 434 Mo |
| v11 (Fable) | 3,858 ± 0,086 | ×3,68 | +10,6 % | 2,761 | 0,657 | 0,173 | 0,262 | 3,0 s | 1 801 Mo |
| **v16 (stricte)** | **3,489 ± 0,057** | **×4,07** | | 2,630 | 0,423 | 0,169 | 0,268 | 2,7 s | 1 825 Mo |
| v16 + élagage (tolérante, `-DLJ_PRUNE`) | 3,253 ± 0,042 | ×4,36 | −7,1 % (12 passages sur 12) | 2,385 | 0,423 | 0,170 | 0,270 | 2,9 s | 2 530 Mo |
| **v17t, précision mixte (tolérante, `-DLJ_MIXED`)** | **3,255 ± 0,059** | **×4,36** | **−7,0 % (12 passages sur 12)** | 2,387 | 0,435 | 0,168 | 0,273 | 2,7 s | 1 997 Mo |

Écart apparié : rapport au temps de la v16 du même passage, médiane sur les passages ; dispersion de ce rapport 2,0 % pour la v17t, donc gain concluant (7,0 % > 2 × 2,0 %). Coefficients de variation de 1,2 à 2,2 %. Sur `t_force`, la v17t gagne 9,9 % ; `t_neigh` augmente de 3 % parce que les listes sont complétées à 8 au lieu de 4.

**Cas long** (`-n 60`, 3 reconstructions des listes, 5 exécutions) :

| Version | `t_total` (s) | Écart à la v16 (apparié) | `t_force` | `t_neigh` |
|---|---|---|---|---|
| v16 (stricte) | 10,490 ± 0,016 | | 7,959 | 1,264 |
| **v17t (tolérante)** | **9,645 ± 0,012** | **−7,9 % (5 passages sur 5)** | 7,075 | 1,301 |

Coefficient de variation 0,15 % : sur le cas long, la mesure est très stable.

Les séries précédentes (série `final` du 10 décembre, sur le CPU 0 non réservé) donnaient 14,184 s pour l'origine et 3,423 s pour la v15 (×4,14) ; les valeurs absolues d'une série à l'autre ne se comparent pas (autre cœur, autre état de la machine).

**Précision** (détail au § 5) :
- versions strictes (jusqu'à la v16, et la compilation par défaut de la v17t) : T, U, P identiques à l'affichage à miniMD d'origine sur les 34 cas de la non-régression ; la compilation par défaut de la v17t est identique au bit près à la v16 ;
- v17t, précision mixte (`-DLJ_MIXED`) : écart relatif maximal 9,5e-6 sur les 34 cas (4,9e-7 sur le cas du groupe), moyennes sur 2 000 pas à 0,4 erreur statistique au plus de miniMD, dérive de l'énergie inchangée ;
- élagage (`-DLJ_PRUNE`) : voir § 3 et § 9, valide près des conditions du cas du groupe seulement.

## 2. Classement des optimisations : stricte ou tolérante

Deux niveaux de précision, choisis par le responsable du volet LLM au départ (prompts, P1) :
- **stricte** : T, U, P à 1e-6 près de miniMD d'origine, sur les 34 cas de la non-régression ;
- **tolérante** : écart < 1 % (seuil donné par l'enseignant), **et** contrôle physique sur 2 000 pas (moyennes dans les barres d'erreur, dérive d'énergie comparable). Le second critère est obligatoire : un réglage d'élagage passait le seuil de 1 % au pas 20 et donnait une physique fausse sur 2 000 pas.

Une optimisation tolérante n'est **jamais** activée par défaut : elle demande une option de compilation, et la compilation par défaut reste stricte.

| Version | Boucle visée (MAQAO) | Méthode | Catégorie | Écart max sur T, U, P | Gain mesuré |
|---|---|---|---|---|---|
| v12 | 191, test des candidats | test de distance sur 8 candidats (`vpermd`, table de 256 permutations), pointeurs locaux | stricte | identique à l'affichage | `t_neigh` −23,9 % |
| v13 | construction des listes | construction répartie entre threads (S2) | stricte | identique | neutre à 1 thread |
| v14 | 191 et 78 | cases d'une demi-portée (145 candidats au lieu de 285) | stricte | identique | `t_total` −4,9 % |
| v15 | 78, noyau de force | σ² au numérateur de la division | stricte | identique | `t_force` −2,3 % |
| v16 | — | correctif du chevauchement entre threads (v13) | stricte | identique | neutre |
| v14t | 78 | élagage de la liste (`-DLJ_PRUNE`), refaite tous les 5 calculs | **tolérante** | 6,9e-6 (cas courts) | `t_total` −6,3 % (sur v13) |
| **v17t** | **78, noyau de force** | **précision mixte, 8 voisins par paquet (`-DLJ_MIXED`)** | **tolérante** | **9,5e-6 (34 cas)** | `t_total` −7,0 % (cas du groupe, 12 passages sur 12), −7,9 % (cas long) ; `t_force` −9,9 % |
| E10, E11, E12 | 77, comm, 183 | réduction horizontale fusionnée, copie directe des fantômes, classement sans atomique | stricte (bit à bit) | identique | non mesurable (< 3 %), abandonnées |

## 3. Les versions retenues

| Version | Commit | Modification | Gain mesuré |
|---|---|---|---|
| v12 | `bf0867d` | Construction des listes : test de distance sur 8 candidats (`vpermd`, table de 256 permutations), pointeurs copiés en variables locales, rangées du stencil découpées en paquets une fois par case | `t_neigh` −23,9 %, `t_total` −4,4 % |
| v13 | `b9d4488` | Construction des listes et copie rangée par case de nouveau réparties entre threads (une tranche d'atomes et une zone de la liste par thread) | neutre à 1 thread ; à 8 threads, `t_neigh` 0,519 → 0,076 s |
| v14 | `72c7d71` | Nombre de cases par défaut : cases d'une demi-portée de voisinage (119 au lieu de 83), soit 145 candidats par atome au lieu de 285 | `t_total` −4,9 % (`t_neigh` −15,6 %, `t_force` −3,8 %) |
| v15 | `c29753e` | Noyau de force : σ² au numérateur de la division, une multiplication de moins sur la chaîne de latence | `t_total` −1,9 %, `t_force` −2,3 % |
| v16 | `57785e5` | Correctif de v13 (trouvé par la vérification indépendante) : construction refaite dès que n + 8 > maxneighs | neutre (+0,1 %, non concluant) |
| v14t | `ae43c26`, `9af9036` | Élagage de la liste en option (`-DLJ_PRUNE`) : liste réduite à r_c + 0,1, refaite tous les 5 calculs de force | `t_total` −6,3 % sur v13 |
| v17t | `e9e6230` | Noyau de force en précision mixte en option (`-DLJ_MIXED`), voir § 4 et § 5 | `t_total` −7,0 % (cas du groupe, 12 passages sur 12), −7,9 % (cas long) ; `t_force` −9,9 % |

**Chaîne v11 → v17t remesurée dans une seule série** (`chaine_v11_v17t`, CPU 6 réservé, cas du groupe, 10 passages ; coefficient de variation de 0,3 à 0,6 %). Chaque version est comparée à la précédente, passage par passage :

| Passage | `t_total` (médiane) | Apport | Passages plus rapides | `t_force` | `t_neigh` | Verdict |
|---|---|---|---|---|---|---|
| v11 (Fable) | 3,834 s | | | 2,751 | 0,652 | |
| → v12 | 3,674 s | −4,4 % | 10/10 | −0,4 % | −23,6 % | concluant |
| → v13 | 3,686 s | +0,5 % | 2/10 | +0,5 % | +0,1 % | non concluant (neutre à 1 thread, attendu : v13 sert au S2) |
| → v14 | 3,520 s | −4,3 % | 10/10 | −2,8 % | −15,7 % | concluant |
| → v15 | 3,460 s | −1,9 % | 10/10 | −2,5 % | +0,4 % | concluant |
| → v16 | 3,460 s | +0,1 % | 3/10 | 0,0 % | +0,4 % | non concluant (correctif, neutre attendu) |
| → **v17t** (tolérante) | **3,223 s** | **−6,7 %** | **10/10** | **−9,7 %** | +2,9 % | concluant |
| v16 → v16 + élagage (tolérante) | 3,212 s | −7,2 % | 10/10 | −9,4 % | −0,4 % | concluant |
| **Total v11 → v16 (stricte)** | | **−9,7 %** | 10/10 | −5,1 % | −35,1 % | |
| **Total v11 → v17t** | | **−15,9 %** | 10/10 | −14,2 % | −33,1 % | |

Les gains de chaque version mesurés au moment du commit (tableau ci-dessus) sont confirmés ici, dans une seule série où tous les chiffres sont comparables entre eux. T, U, P au pas 20 : identiques pour toutes les versions, sauf P pour la v17t (0,821023 contre 0,821024).

**Chaîne complète, de miniMD d'origine à la v17t** (`chaine_origine_v17t`, CPU 6 réservé, 7 passages, CV médian 0,36 %) : 14,04 s → 3,85 s (v11, ×3,65) → 3,46 s (v16, ×4,06) → 3,22 s (v17t, ×4,36). Détail par version dans `graphiques/fig1_donnees.csv` et la figure 1.

Étiquettes locales : `v12` à `v16`, `v14t`, `v17t`. Toutes les versions strictes passent la non-régression de 34 cas ; v13 et v16 sont aussi vérifiées à 2, 4 et 8 threads, à 2 et 4 processus MPI, et en 2 processus × 2 threads.

## 4. La boucle la plus chaude : toutes les méthodes passées en revue

Demande du responsable du volet LLM (prompts, P5) : traiter d'abord la boucle qui prend le plus de temps, la vectoriser au maximum, appliquer toutes les méthodes connues, réécrire l'algorithme si besoin, bibliothèques et outils compris.

**La boucle.** ONE-View sur la v16 : la boucle 78 (noyau de force AVX2, `force_lj.cpp`) prend 2,83 s, soit 50 % du temps de l'application et 77 % du temps passé dans les boucles. CQA :
- vectorisation 97 %, efficacité 89 % ; « si entièrement vectorisée » : 12,5 → 12 cycles par paquet de 4 voisins ;
- ports vectoriels saturés (P0 12,5, P1 12, P5 12 cycles), division 8 cycles, donc pas le goulet ;
- on mesure environ 16 cycles par paquet : la différence vient de la mémoire (le modèle de CQA suppose les données dans le cache L1).

| Méthode | Ce que disent MAQAO ou la mesure | Décision | Catégorie |
|---|---|---|---|
| Vectoriser davantage | CQA : ×1,04 au mieux | rien à gagner | — |
| Déroulage (`GCC unroll`, `omp unroll partial(4)`) | E5 : +3,5 % puis +14,7 % de temps, des registres sont renvoyés en mémoire (16 registres ymm presque tous utilisés) | écarté ; `omp unroll partial` produit le même déroulage, non remesuré | — |
| Préchargement logiciel | réglé par balayage pour le noyau mixte : 512 indices d'avance, un voisin sur 8 ; 256 et 2 voisins sur 4 gardés pour le noyau en double (v10) | retenu dans v17t | stricte |
| Réduction horizontale fusionnée (E10) | exacte au bit près ; −3 % non concluant | abandonnée | — |
| Division (`rcp` + Newton) | CQA : la division n'est pas le goulet ; en simple précision, GCC (`-Ofast`) remplace déjà la division par `rcp` + une itération de Newton | sans objet | — |
| *Gather* `a[i] = b[ind[i]]` (note de l'enseignant) | les positions des voisins sont un *gather* ; `vgatherdpd` coûte plus que 4 chargements et une transposition (RECHERCHE) | gardé en chargements ; le mode mixte divise par deux les octets lus | — |
| Paires de grappes 4×4 (GROMACS), accès à pas 1 | calcul : à r = 2,8 σ et ρ = 0,8442, un amas de 4 atomes (1,68 σ de côté) voit 113 paires par atome au lieu de 40, dont 24 % utiles, contre 69 % aujourd'hui ; environ 1,75 fois plus d'instructions par paire utile | écarté par le calcul | — |
| BLAS, calcul matriciel | matrice dense des distances : 8·10¹² paires au lieu de 1,6·10⁸ ; par blocs, on retombe sur les paires de grappes ; la dimension intérieure vaut 3 (x, y, z), et le reste du calcul (division, puissances, masque, forces sur i et j) n'est pas matriciel ; version creuse (f = F·X) : mêmes accès indirects, plus 1,3 Go de coefficients écrits à chaque pas | écarté par le calcul | — |
| FFTW, MUMPS | pas de transformée de Fourier (pas de longue portée) ni de système linéaire dans Lennard-Jones à courte portée | sans objet | — |
| Fonctions mathématiques vectorisées (`-lalm`, libmvec) | `nm` : seule `cbrt` est importée de libm, appelée une fois par calcul de force, hors de la boucle | sans objet | — |
| **Précision mixte** | seule piste qui retire des instructions au noyau | **retenue (v17t)** | **tolérante** |

**La réécriture en précision mixte (v17t).**
- Positions recopiées en simple précision (`xs`, 4 float par atome, 16 octets) au début du calcul des forces ; forces cumulées en simple précision (`fs`), puis recopiées en double dans `f`. Les tableaux `x`, `v`, `f`, l'intégration, les communications, l'énergie et le viriel restent en double.
- 8 voisins par paquet au lieu de 4 : positions lues par moitiés de 128 bits, transposition à l'intérieur de chaque moitié (`unpcklps`, `shufps`, sans permutation qui traverse les moitiés), force recopiée par `vpermilps`, mise à jour de `fs[j]` deux voisins à la fois. Listes complétées à un multiple de 8.
- Recopie des forces en double fusionnée dans la boucle : avec les demi-listes, un atome local j n'est voisin que d'atomes i < j, donc la force de i est complète dès son passage. Cette hypothèse est vérifiée à chaque paquet (une comparaison vectorielle) ; si elle était fausse, toutes les forces seraient recopiées à la fin.
- Écritures non temporelles pour `xs`, `fs` et `f` (tableaux de 70 à 140 Mo, qui ne tiennent pas dans le cache).

**Trois enseignements de cette réécriture**, utiles pour la discussion sur MAQAO :
1. **Un piège du compilateur** : le premier essai exécutait autant d'instructions que le noyau en double. Les écritures `_mm256_storeu2_m128` passent par un type déclaré `may_alias` ; GCC supposait qu'elles pouvaient modifier `this->fs` et les indices des voisins, et les relisait après chaque écriture (vu dans l'annotation de `perf` : 11 % des échantillons sur la relecture de `this->fs`). Pointeurs copiés en variables locales et indices lus avant les écritures : −12 % d'instructions sur tout le programme. MAQAO ne signale pas ce type de relecture.
2. **Le vrai limiteur est la mémoire.** Le noyau mixte gagne 15 % sur `t_force` quand tout tient en cache (32 000 atomes), 12 % à 256 000 atomes, mais beaucoup moins à 4 millions : il y passe 21 % de ses cycles bloqué sur des lectures (8 % pour le noyau en double). CQA annonçait des ports saturés ; à l'exécution, c'est la latence des lectures de `xs[j]` et `fs[j]` qui limite.
3. **Le modèle de MAQAO ne correspond pas à notre processeur** : MAQAO 2026.1 n'a pas de modèle pour Arrow Lake (cœur Lion Cove) ; l'analyse est faite avec celui de Raptor Lake (`--uarch=RAPTOR_LAKE`), qui a moins d'unités vectorielles. Les cycles et les ports de CQA sont donc indicatifs ici (avertissement « specialized for arrowlake-s » de la page de qualité de l'expérience).

## 5. Choix de la précision mixte : pour, contre, erreur mesurée

**Ce qui passe en simple précision : le calcul d'une paire.** Pour chaque paire d'atomes à moins du rayon de coupure (environ 160 millions par pas sur le cas du groupe) : l'écart dx = xi − xj, la distance au carré, la force de Lennard-Jones 48 ε s³ (s³ − ½) s / σ² avec s = σ²/r², puis f[i] += dx·force et f[j] −= dx·force. C'est 75 % du temps du programme.

**Pour** :
- 8 voisins par instruction vectorielle au lieu de 4 ; environ 40 % d'instructions vectorielles de moins par paire (estimation), −12 % d'instructions mesurées sur tout le programme ;
- moitié moins d'octets à lire pour les positions et les forces des voisins, dans une boucle limitée par la mémoire ;
- aucune modification du reste du programme : intégration, communications, énergie en double.

**Contre** :
- erreur d'arrondi d'environ 1e-7 en relatif sur chaque force ; l'écart dx est calculé à partir de positions d'environ 100 σ, d'où une erreur absolue d'environ 1e-5 σ ;
- les trajectoires divergent plus tôt (ci-dessous) ;
- 140 Mo de mémoire en plus (`xs` et `fs`), un second noyau à maintenir, listes complétées à 8 (environ 9 % de voies perdues contre 3,7 %) ;
- gain réel limité par la mémoire sur 4 M d'atomes.

**L'erreur ne croît-elle pas exponentiellement d'un pas à l'autre ?** (question du responsable du volet LLM). Si : une dynamique moléculaire est chaotique, toute petite différence entre deux simulations grandit exponentiellement. Mais c'est vrai de toute différence, y compris d'un autre arrondi en double précision. Ce qui compte, ce sont les grandeurs moyennes (T, U, P sur 32 000 à 4 M d'atomes), qui ne divergent pas, et l'absence d'erreur systématique (dérive de l'énergie). Contrôle physique (`physique.py` : 32 000 atomes, 2 000 pas, référence = miniMD d'origine) :

| Version | 1er pas à plus de 1e-6 d'écart | 1er pas à plus de 1 % | ⟨T⟩ | ⟨U⟩ | ⟨P⟩ | Écart aux moyennes de la référence (en erreurs statistiques) | Dérive de l'énergie, pas 0 → 2 000 |
|---|---|---|---|---|---|---|---|
| miniMD d'origine | — | — | 0,69884 | −5,66858 | 0,73811 | — | −7,08e-3 |
| v16 (double) | 1 100 | 1 730 | 0,69891 | −5,66864 | 0,73873 | +0,1 / −0,1 / +0,1 | −7,00e-3 |
| v16 sans `-ffast-math` (double, autres arrondis) | 980 | 1 680 | 0,69889 | −5,66861 | 0,73880 | +0,1 / −0,0 / +0,1 | −6,93e-3 |
| **v17t (précision mixte)** | **30** | **690** | 0,69914 | −5,66896 | 0,74028 | **+0,4 / −0,3 / +0,4** | **−6,96e-3** |

Erreurs statistiques des moyennes de la référence (blocs de 200 pas) : 5,9e-4 sur T, 9,3e-4 sur U, 4,3e-3 sur P.

Lecture :
- la v16, en double précision, diverge elle aussi de miniMD d'origine (au pas 1 730), comme une v16 qui arrondit autrement : la divergence est une propriété du système, pas un défaut de l'optimisation ;
- la précision mixte part d'une erreur plus grande (1e-7 contre 1e-16), donc diverge plus tôt (pas 690), ce que prévoit le calcul (environ deux fois plus tôt) ;
- les moyennes restent à 0,4 erreur statistique au plus, et la dérive d'énergie est celle de la référence : pas d'erreur systématique.

**« Significativement bas à notre échelle ».** Sur les 34 cas de la non-régression, l'écart relatif maximal est de 9,5e-6 (4,9e-7 sur le cas du groupe). C'est :
- 1 000 fois sous le seuil de 1 % de l'enseignant ;
- 17 à 600 fois plus petit que l'incertitude statistique des grandeurs elles-mêmes sur 2 000 pas (relative : 8,4e-4 sur T, 1,6e-4 sur U, 5,8e-3 sur P) ;
- mais au-dessus du seuil strict de 1e-6 sur au moins un cas : c'est pourquoi la v17t est classée tolérante.

**Décision.** La précision mixte est retenue comme dernière optimisation, en variante tolérante activée par `-DLJ_MIXED`. Elle a été choisie pour tester la seule piste qui allège réellement la boucle la plus chaude, après avoir pesé ce qu'elle coûte en précision, et parce que l'erreur mesurée est négligeable devant la précision statistique des résultats. La compilation par défaut reste la v16 stricte, identique au bit près.

**Pourquoi Lennard-Jones.** Le cas de référence du groupe (`launcher/in.param_analyse.miniMD`) utilise `force style lj`. miniMD propose aussi EAM (métaux, cuivre), qui n'est jamais exécuté par ce cas : il n'a été ni profilé ni optimisé, seulement contrôlé par la non-régression.

## 6. Essais écartés

| Essai | Idée | Résultat |
|---|---|---|
| E1 | atomes factices différents d'une liste à l'autre, pour casser une chaîne de dépendance mémoire | aucun effet |
| E5 | déroulage de la boucle de force (`#pragma GCC unroll 2` puis `4`) | `t_force` +3,5 % puis +14,7 % de temps : des registres sont renvoyés en mémoire |
| E8b | diffusion de la force par la mémoire (`vbroadcastsd`) au lieu des `vpermpd` | `t_force` 2,75 → 4,67 s (+70 % de temps) |
| E9 | atomes rangés selon une courbe de Morton | `t_force` +3 % et `t_neigh` +7 % de temps |
| E10 | somme des 4 voies de fx, fy, fz en un seul vecteur, une seule mise à jour de f[i] (même ordre d'addition, bit à bit) | −3 % (médiane appariée), dispersion 7,5 % : non concluant |
| E11 | copie directe des positions et des forces des fantômes, sans tampon, à un processus | +1 %, non concluant |
| E12 | classement par case (`binatoms`) sans opération atomique à un thread | +1 %, non concluant |
| élagage exact | critère « 2 × déplacement maximal < marge » | non fait : avec 4 M atomes, il faudrait élaguer tous les 2 pas, sans gain |
| élagage agressif | tous les 10 ou 20 calculs, ou marge de 0,05 | < 1 % d'écart au pas 20, mais physique fausse sur 2 000 pas |
| options de compilation | 8 variantes (GCC, clang ; avec et sans `-ffast-math`) | toutes à moins de 1,3 % ; clang `-O3 -ffast-math` +1,1 % ; IEEE strict −0,6 % |
| paires de grappes, BLAS | voir § 4 | écartés par le calcul |
| précision mixte + élagage | combiner v14t et v17t | non fait (les deux options s'excluent dans le code) |

E10, E11 et E12 sont exactes au bit près, et vérifiées identiques à la v16 à 1, 2, 4 et 8 threads et en MPI ; elles ne sont pas gardées parce qu'aucun gain n'est mesurable.

## 7. Ce que MAQAO a montré

- **v15** (`maqao/v15/`) : noyau de force (boucle 78) 2,41 s, 50 % du temps ; CQA 12,5 cycles par paquet de 4 voisins pour ≈ 16,4 mesurés ; construction des listes (boucle 191) 0,43 s contre 0,81 s sur la v11 ; `speedup_if_fully_vectorised` 1,18, `array_access_efficiency` 91 %.
- **v16** (`maqao/v16/`) : mêmes constats ; CQA détaillé de la boucle 78 au § 4.
- **v16 contre v17t, profils de 40 pas** (`maqao/v16_n40/`, `maqao/v17t_n40/`, CPU 6 réservé ; profils de 9 à 10 s, assez longs) :

  | | v16, boucle 78 | v17t, boucle 131 |
  |---|---|---|
  | Temps de la boucle | 5,01 s | **4,07 s (−19 %)** |
  | Voisins par itération | 4 | 8 |
  | Instructions / micro-opérations par itération | 58 / 59 | 88 / 97 |
  | CQA, cycles pour 8 voisins | 25,0 | **16,2 (−35 %)** |
  | Goulet selon CQA | port P0 (P0, P1, P5 saturés) | file des micro-opérations (P0, P1, P5 à 15,7) |
  | Vectorisation / efficacité | 97 % / 89 % | 100 % / 78 % |
  | Division | 1 `vdivpd`, 8 cycles | aucune (`rcp` + Newton, par GCC) |

  CQA prévoit −35 % ; la boucle gagne −19 %, et le programme −7 %. L'écart vient de la mémoire, que le modèle statique de CQA ne voit pas (il suppose les données dans le cache L1). La partie externe de la boucle (boucle 130 : sommes par atome, recopie de la force en double) prend 0,43 s.
- **v14 vérifiée** (`maqao/ablation_origine/`, `maqao/ablation_seul_v14/`, voir ABLATION.md) : même CQA, temps différent ; `perf` a montré que le gain venait de la prédiction de branchement, et non de la localité comme je l'avais supposé.
- **Avertissements de qualité de l'expérience** :
  - « profil trop court (4,8 s) » : peu d'échantillons par boucle ; les profils suivants se font sur 40 pas (`-n 40`) ;
  - « Raptor Lake contre arrowlake-s » : pas de modèle Arrow Lake dans MAQAO 2026.1 (§ 4) ;
  - « threads inactifs 20 % », « activité CPU 79 % » : ce n'est pas un partage du cœur (99,8 % du temps sur le même cœur). Une exécution minuscule (32 atomes, 0 pas) dure 1,5 s dont 1,3 s à dormir : c'est l'initialisation et l'arrêt d'Open MPI (`LD_DEBUG=libs` : une trentaine de bibliothèques, dont libfabric, UCX, PMIx, hwloc). Hors de `t_total`.

`perf` a complété MAQAO : topdown (le programme est limité à 78 % par l'arrière du processeur, dont 43 % par la mémoire), cycles bloqués sur les lectures par fonction, annotation du code machine (piège `may_alias`), erreurs de prédiction (v14).

## 8. Ce qui limite la version finale

**Où va le temps** (série `chaine_origine_v17t`, cas du groupe, médianes) :

| Phase | v16 (stricte) | v17t (tolérante) | Ce qui la limite |
|---|---|---|---|
| Calcul des forces | 2,61 s (75 %) | 2,36 s (73 %) | la latence des accès aux voisins (`x[j]`, `f[j]`), puis le calcul (ports vectoriels) |
| Construction des listes (1 fois sur 20 pas) | 0,42 s (12 %) | 0,44 s (14 %) | le test des candidats (CQA 7 cycles pour 8 candidats, vectorisé à 79 %) et le classement par case |
| Intégration et reste | 0,26 s (8 %) | 0,26 s (8 %) | le débit de la mémoire : x, v et f sont lus en entier, x et v réécrits, environ 640 Mo par pas |
| Communication (atomes fantômes) | 0,17 s (5 %) | 0,17 s (5 %) | copies, à un seul processus |

**Le calcul des forces attend surtout la mémoire, pas le calcul.** Ce n'est pas le débit qui manque, mais le temps d'attente de chaque lecture à une adresse imprévisible : pour chaque atome i, le noyau lit la position et met à jour la force de ses quelque 40 voisins j, dont le processeur ne peut pas deviner les adresses (le *gather* `a[i] = b[ind[i]]` des notes de l'enseignant). Cinq mesures concordent :
1. **CQA contre la mesure** : 12,5 cycles par paquet de 4 voisins selon CQA (données supposées dans le cache L1), environ 16 mesurés. L'écart, environ un quart du temps de la boucle (≈ 0,6 s), est de l'attente mémoire.
2. **Le noyau mixte** retire 12 % des instructions du programme et 35 % des cycles estimés par CQA pour la boucle, mais la boucle ne gagne que 19 % et le calcul des forces 10 % : la part d'attente n'a presque pas bougé.
3. **La taille du système** : quand tout tient en cache (32 000 atomes), le noyau mixte gagne 15 % sur les forces ; sur 4 M d'atomes, les positions et forces des voisins (140 Mo chacune en double) viennent du cache L2, du L3 ou de la DRAM, et le gain fond.
4. **Les compteurs** (`perf`) : le noyau mixte passe 21 % de ses cycles bloqué sur des lectures (8 % pour le noyau en double) ; sur tout le programme, la mémoire explique 43 % des cycles perdus, dont environ 29 % d'attente de la DRAM, et le calcul 35 %.
5. **Le bruit des mesures** suit les cycles d'attente de la DRAM, qui varient avec l'activité des autres cœurs (§ 10).

**Ce qui ne limite plus.**
- La division (CQA : 8 cycles, sous les 12,5 de la boucle ; remplacée par `rcp` + Newton dans la v17t).
- Les fonctions mathématiques : seule `cbrt` est appelée, une fois par calcul de force, hors de la boucle.
- Les erreurs de prédiction de branchement : environ 2 % des cycles depuis que le test du rayon de coupure est un masque (v02). Sur miniMD d'origine, c'était un frein important (voir la v14, ABLATION.md).
- Le manque de vectorisation : 97 % (v16) et 100 % (v17t) sur la boucle de force.

**Ce n'était pas le cas au départ.** Sur miniMD d'origine, la boucle de force était surtout scalaire (vectorisée à 40 %), perdait du temps en erreurs de prédiction, et coûtait déjà 18,4 cycles par paire pour 6,5 annoncés par CQA (mesure de Fable). C'est en retirant ces freins (vectorisation, noyau AVX2, nouvelles listes, tri spatial) que la mémoire est devenue le limiteur principal.

**Ce qui pourrait encore aider, en séquentiel.**
- Moins d'octets par voisin : la v17t lit des positions en simple précision, mais les recopie à chaque pas ; les garder en simple précision d'un pas à l'autre (recopie fusionnée dans l'intégration et la communication) retirerait environ 0,1 à 0,2 s (estimation, non mesurée).
- Une meilleure localité des voisins : l'ordre de Morton a été essayé et perd (E9) ; le tri par case actuel est un bon compromis.

**Conséquence pour le S2.** À 8 threads, les 8 cœurs se partagent le même cache L3 et la même mémoire. Un seul cœur attend déjà la mémoire : en ajouter ne divisera pas le temps par 8. L'objectif de l'enseignant (×8 sur 8 threads) dépendra surtout de la localité des données de chaque thread (une tranche d'atomes et ses voisins par thread, comme pour la construction des listes depuis la v13) et de l'absence de *false sharing* sur `f` (lignes de cache partagées entre threads qui écrivent des forces voisines), plus que du calcul.

## 9. Vérification indépendante

Faite par un sous-agent neuf, avec ses propres scripts et compilations, sur les versions v12 à v15. Le rapport complet n'est pas publié.

- **Exactitude** : 29 cas sur les versions strictes, plus la compilation portable. 196 comparaisons et 7 875 valeurs T, U, P, toutes identiques à l'affichage.
- **Parallélisme** : 201 comparaisons OK sur 210. Les 9 échecs sont en EAM multithread, où la référence elle-même est fausse.
- **Valgrind** : aucune erreur dans miniMD.
- **Gains** : reproduits, avec ×4,15 entre la référence et la v15.
- **Bogue trouvé dans la v13**, corrigé par la v16 : chevauchement de listes entre threads.
- **Élagage** : conforme près des conditions du cas du groupe, hors de son domaine sur un système chaud (T = 5, ρ = 0,6 : 2,75 % d'écart sur P au pas 390).

La v17t n'a pas eu de sous-agent : elle a été vérifiée par la session principale (non-régression à 1e-2 sur 34 cas, contrôle physique avec une seconde version en double, `valgrind` : 4 erreurs, toutes dans libfabric et identiques avec la v16).

## 10. Mesures : cœur réservé et bruit

Demande du responsable du volet LLM (prompts, P5) : réserver un cœur pendant les mesures.
- **Mise en place** (choix du responsable du volet LLM : isolation à chaud par cgroups, sans paramètre de noyau permanent) : le CPU 6 (cœur performant) est retiré de tous les groupes de processus du système et de la session ; les mesures passent par `systemd-run --user --scope -p AllowedCPUs=6`. Scripts `reserve_cpu_admin.sh` (sudo, tapé par le responsable du volet LLM), `reserve_cpu_user.sh`, raccourcis de bureau. Contrôle : plus aucun processus autorisé sur le CPU 6.
- **Effet** : les pics dus au partage du cœur disparaissent, mais le coefficient de variation reste de 3 à 5 % par version. Mesure exécution par exécution : les écarts de temps suivent les cycles d'attente de la DRAM (2,4 à 3,1 milliards selon l'exécution). La mémoire et le cache L3 sont partagés avec les autres cœurs (VS Code, compositeur graphique) ; aucune isolation de cœur ne l'empêche.
- **Conséquence** : sous 5 %, un gain n'est mesurable qu'avec des séries longues et la machine au repos. Le cœur tourne à 4,8 GHz réels (limite de puissance), et non 5,3.

## 11. Limites

- Une seule machine (Intel Core Ultra 9 275HX), GCC 16.2.1, Open MPI 5.0.9.
- Seules les comparaisons d'une même série alternée font foi ; les valeurs absolues dépendent du cœur et de l'état de la machine.
- Les variantes tolérantes ne sont validées que dans des conditions proches du cas du groupe. L'élagage sort du seuil de 1 % sur un système chaud ; la précision mixte n'a pas été testée sur ce système chaud.
- Parallélisme : construction des listes rétablie, mais le calcul de force à plusieurs threads reste celui d'origine (opérations atomiques), plus lent à 8 threads que le noyau AVX2 sur un thread. Les deux variantes tolérantes ne s'activent qu'à un thread.
- Pas d'autre architecture ; EAM n'a pas été optimisé.
- Mes erreurs, toutes corrigées :
  - la marge d'élagage par défaut était 0,05 dans le code, et non 0,1 comme annoncé ;
  - un message de commit attribuait à la marge 0,05 des chiffres obtenus avec un autre réglage ;
  - le bogue de chevauchement de la v13 (corrigé par la v16) ;
  - l'explication du gain de la v14 (localité), contredite par `perf` ;
  - le premier noyau mixte, ralenti par les relectures `may_alias`.

## 12. Prompts et choix

Les demandes du responsable du volet LLM (six prompts), les questions de cadrage posées par Claude avec les réponses, et les prompts des deux sous-agents sont dans [PROMPTS.md](PROMPTS.md). Chaque choix de ce rapport y est rattaché à la demande qui l'a déclenché.

## 13. Graphiques

Dans `graphiques/`, avec les valeurs tracées en CSV et le script qui les régénère (`graphiques.py`, à partir de `mesures/` et des extraits ONE-View ; les dossiers d'expérience complets ne sont pas publiés, leurs valeurs sont dans `maqao_boucle_force.csv`) :

| Figure | Contenu | Données |
|---|---|---|
| `fig1_chaine_origine_v17t.png` | de miniMD d'origine à la v17t, optimisations ajoutées une à une : temps par phase et accélération cumulée (14,04 s → 3,46 s pour la v16, ×4,06 ; 3,22 s pour la v17t, ×4,36) | série `chaine_origine_v17t` |
| `fig2_chaine_v11_v17t.png` | de la v11 à la v17t, apport de chaque version contre la précédente, sur le cœur réservé | série `chaine_v11_v17t` |
| `fig3_gain_seul.png` | chaque optimisation appliquée seule à miniMD d'origine, et effet sur l'initialisation | série `ablation` |
| `fig4_trois_mesures.png` | chaque optimisation seule, à son rang, et retirée de la v16 : les gains ne s'additionnent pas | séries `ablation` et `chaine_origine_v17t` |
| `fig5_maqao_boucle_force.png` | la boucle de force dans MAQAO, de l'origine à la v17t : temps par appel, cycles par paire estimés par CQA, vectorisation | ONE-View (Fable : origine, v07 à v11 ; Opus : v15, v16, v17t) |
| `fig6_v14_maqao_perf.png` | la v14 expliquée : même CQA, moins d'erreurs de prédiction, plus de défauts de cache | ONE-View et `perf` |

## 14. Scripts et données

- Scripts dans `scripts/`, repris de ceux de Fable et adaptés :
  - `env_propre.sh` (cœur réservé : `BENCH_CPU`, `BENCH_WRAP`) ;
  - `build.sh`, `build_libre.sh` ;
  - `non_regression.sh` (tolérance `NR_TOL`), `compare_thermo.py` (option `--tol`) ;
  - `mesure_serie.sh` (lancement sur le cœur réservé), `stats_serie.py` ;
  - `oneview.sh` ;
  - nouveaux : `physique.py` (contrôle sur 2 000 pas), `reserve_cpu_admin.sh`, `reserve_cpu_user.sh`, `reserver_cpu6.sh`.
- Mesures brutes : `mesures/series.csv` (séries `depart`, `it01` à `it07`, `final`), `mesures/ablation.csv`, `mesures/it09.csv`, `mesures/base_cpu6.csv`, `mesures/final2.csv`, `mesures/chaine_v11_v17t.csv`, `mesures/chaine_origine_v17t.csv`.
