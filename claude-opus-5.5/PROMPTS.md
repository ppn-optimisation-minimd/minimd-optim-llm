| | |
|---|---|
| Étape | 5, reprise critique de l'optimisation faite par Claude Fable 5.2 (v11), puis suite (v12 à v17t) |
| Statut | Prompts conversationnels, non figés : chaque demande du responsable du volet LLM est un prompt, reproduit ci-dessous mot pour mot (fautes de frappe comprises) |
| Rédaction | le responsable du volet LLM (demandes) ; Claude Opus 5.5 (questions de cadrage, plans, prompts des deux sous-agents) |
| Modèle | Claude Opus 5.5 (`claude-opus-5-5`), effort `xhigh`, Claude Code 2.1.337 (extension VS Code), session principale `87e2bfb3` |
| Code modifié | `optim-llm/ref/`, branche locale `optim-claude-opus-5.5` |
| Documents produits | ce dossier (versions publiées) (RAPPORT, CRITIQUE, RECHERCHE, ABLATION, JOURNAL, scripts, mesures, extraits MAQAO) |
| Export de session | conservé en privé (non publié), de même que ceux des deux sous-agents |

*Fichier écrit par Claude Opus 5.5 le 2026-12-11, à la demande du responsable du volet LLM (« justifier les choix et les prompts »).*

## 1. Pourquoi des prompts conversationnels, et pas un prompt figé

Pour la v01 à la v11, Fable avait reçu **un seul prompt figé** (`etape5_optimisation_minimd_claude-fable-5.md`) et travaillait seul, sans pouvoir poser de questions. C'était voulu : on mesurait ce qu'un LLM fait en autonomie, à partir de MAQAO.

La reprise a un autre but : **pousser l'optimisation plus loin et la critiquer**, avec un humain qui oriente. Chaque nouvelle demande du responsable du volet LLM est donc un prompt à part entière. Cela a des conséquences pour la comparaison :
- les résultats de la reprise (v12 à v17t) ne sont **pas comparables** à ceux de Fable en termes d'autonomie : ils mesurent un travail guidé ;
- en contrepartie, chaque orientation humaine est datée et citée ici, avec ce qu'elle a déclenché ;
- quand une demande laissait un choix ouvert (précision, versionnement, isolation du cœur…), Claude a posé une question fermée avec une option recommandée, et la réponse du responsable du volet LLM est notée (§ 2). Aucun choix de ce type n'a été fait en silence.

## 2. Les prompts, dans l'ordre

### P1, 2026-12-09 22 h 34 : reprise critique

> En ce qui concerne l'opti de minimd par fable je veux que ça soit toi qui reprenne ce qui a été fait je veux que tu prennes un poitn de vue critiique sur ce qui a été fait .
> Tu as le droit de creer des agents spécialisé si nécessaire pour t'aider a structure la recherhce ou la mise en place d'optimisations
> Qu'est ce que tu aurais pu améliorer que ça soit dans la manière dont est écrit l'algoritme, ou le temps passer a l'intérieur de tel ou tel boucle dans macao . tu peux toi meme l'excecuter et accéder aux rapports afin d'améliorer le programme
>
> Voici ce dont il a été sujet pendant la discution avec l'enseignant cela prote sur la partie llm ou non.
> et il y est aussi sujet du s1 et s2 les notes sont dans le désordre.
> Tu as le droit de jouer avec le compilateur pour obetenir de meilleur perf mais comme nous avons dit fait attention a la précision par rapport au rendu d'origine.
> Tu as le droit de faire des recherches web sur tout les principes d'optimisation qui existe, par tout les moyens
>
> -> Ajouter section méthodologie "Comment a t on utilisé les LLM ?"
> -> Erreur acceptable: <1%
>
> déroulage / bottleneck / potential heat / stride 1 (i++) / rapport cqa / modèle de cout / gather: a[i] = b[ind[i]]; / s2 / rang mpi / skew (écart entre rang ) / pragma omp (partial 4) / différents compilateurs et options de compilations / -> S2: On voudra obtenir le meilleur scaling possible / -fno-math-errno (ne dégrade pas la précision) / -fastmath (dégrade) / scale 8x pour 8 threads / false sharing (Open MP) / fonctions maths vectorisées ajouter le flag: -libalm -lm

*(Notes de l'enseignant collées par le responsable du volet LLM ; les retours à la ligne sont remplacés par des « / » ; le pseudonyme de messagerie qui figurait au milieu est retiré.)*

**Questions de cadrage posées par Claude, réponses du responsable du volet LLM (2026-12-09 22 h 42)** :

| Question | Options proposées | Choix | Pourquoi cette question |
|---|---|---|---|
| Quel critère de précision ? (Fable : 1e-6 ; enseignant : < 1 %) | deux niveaux / 1e-6 seulement / 1 % seulement | **Deux niveaux** | Les deux critères sont légitimes mais ne mesurent pas la même chose ; mélanger les gains « exacts » et « approchés » rendrait le tableau trompeur |
| Comment versionner ? | branche locale, commits par Claude / pas de commit | **Branche locale, commits par Claude** | Garder une version par optimisation, comme v01 à v11, sans rien publier sans lui |
| Quel périmètre ? | S1 / S1 sans casser S2 / S1 et S2 | **S1, sans casser S2** | Fable avait remis la construction des listes sur un seul thread ; il fallait le signaler et le réparer sans ouvrir le chantier S2 |
| Brouillon de la section méthodologique ? | oui, privé / non | **Oui, brouillon privé** | Demandé par l'enseignant ; écrit par un LLM, donc à réécrire par le groupe |

**Ce qui a été fait** : critique écrite du travail de Fable (`CRITIQUE.md`), recherche bibliographique par un sous-agent, v12 à v16 (strictes) et variante tolérante d'élagage, vérification indépendante par un second sous-agent, qui a trouvé un bogue (corrigé en v16).

**Interprétation des notes de l'enseignant** : chaque note est reprise une à une dans `CRITIQUE.md` § 4 (faite, manquante ou sans objet, avec la mesure). Exemples : `-lalm` est sans objet ici, la boucle chaude n'appelle aucune fonction de libm ; `omp unroll partial(4)` équivaut au déroulage déjà mesuré (E5, perdant).

### P2, 2026-12-10 09 h 31 : gain individuel de chaque optimisation

> tu peux faire en sorte d'appliquer chaque amélioration à la version de base de minimd pour voir le gain individuel de chaque amélioration pour quel soit + facilement présentable
>
> car actuellement chaque amélioration est ajouter aux précédentes nan ?

**Interprétation** : une étude d'ablation. Comme une partie des optimisations n'existent pas seules (le noyau AVX2 suppose la v03, etc.), Claude a mesuré trois choses, dans une seule série pour que les chiffres soient comparables : la modification seule sur miniMD d'origine, son apport à son rang, et la perte quand on la retire de la v16. Résultat : `ABLATION.md`.

### P3, 2026-12-10 11 h 07 : vérifier la v14 avec MAQAO

> tu peux vérifier la v14 avec maqao

**Ce qui a été fait** : ONE-View sur l'origine avec et sans la v14, puis compteurs `perf`. Le CQA de la boucle de force est identique (même code machine) ; les erreurs de prédiction de branchement baissent de 36 % et les défauts de cache *augmentent*. L'hypothèse de Claude (« meilleure localité ») était fausse ; elle est corrigée dans `ABLATION.md`. C'est un exemple de vérification qui contredit le LLM.

### P4, 2026-12-10 11 h 58 : optimiser les fonctions les plus coûteuses

> En annalysant les fonctions qui prennent le plus de temps tu peux essayer de les optimisé que ça soit en vectorisant plus ou en appliquant toute autre techiniques ?

**Ce qui a été fait** : ONE-View sur la v16, trois petites optimisations exactes (E10 réduction horizontale fusionnée, E11 copie directe des fantômes, E12 classement par case sans opération atomique). Toutes exactes, aucune n'a de gain mesurable (§ 6 du rapport).

### P5, 2026-12-10 12 h 11 : la boucle la plus chaude d'abord, réécrire si besoin, classer, réserver un cœur

> car dans les onglets du rapport maqao il y a la vectoriasation possible en fonction des boucles, ton objectif c'est de traiter en priorité la boucle qui prend le plus de temps en essayant de la vectoriser au max et d'applique toute les méthodes connu pour l'améliorer , meme si il faut que tu réécrive l'algo pour qu'l gagné en perf par exemple en utilisant des BLASS si possible ou meme utiliser des outils comme
>
> *(extrait du cours collé : bibliothèques — libc, BLAS, FFTW3, MUMPS, SSL, pthreads, OpenMPI ; outils de mise au point — printf, GDB, valgrind, CADNA, strace, `LD_DEBUG=libs`)*
>
> il faut que tu respecte que les résultat soit les mêmes et que le taux de différence soit celle strict qu'on utilisait avant ou <1% mais il faut que tu la catégorise pour savoir de quel côté l'optimisation se situe
> d'ailleur pour l'execution de minimd avec ou sans les opti tu peux faire en sorte de réserver un thread uniquement pour le programme afin qu'aucun autre logiciel ne puisse l'utiliser pendant qu'il tourne

**Plan proposé par Claude et approuvé** (mode plan ; fichier de plan conservé dans l'export de session) : passer en revue toutes les méthodes connues pour la boucle 78, avec une décision justifiée pour chacune (rapport § 4), puis les boucles suivantes dans l'ordre de MAQAO.

**Question de cadrage (2026-12-10 12 h 21)** : comment réserver le cœur ? Claude a d'abord recommandé l'isolation au démarrage (`isolcpus`). Le responsable du volet LLM a demandé quel gain de bruit attendre de l'isolation à chaud, et ce que voulait dire « se reconnecter ». Après la réponse chiffrée, il a choisi **l'isolation à chaud par cgroups** (pas de paramètre de noyau permanent). Claude a écrit les scripts et trois raccourcis de bureau ; Le responsable du volet LLM a tapé lui-même les commandes `sudo`.

**Choix de Claude, justifiés dans le rapport** :
- BLAS, FFTW et la reformulation matricielle sont écartés par le calcul, pas par principe : la dimension intérieure vaut 3 (x, y, z), le calcul dense ferait 50 000 fois plus de paires, et la version creuse fait les mêmes accès indirects que le noyau actuel ;
- les paires de grappes (méthode de GROMACS, accès à pas 1 sans *gather*) sont écartées par le même type de calcul ;
- la **précision mixte** est retenue comme réécriture de la boucle : c'est la seule piste qui retire des instructions au noyau.

### P6, 2026-12-11 12 h 52 : retenir la précision mixte et justifier

> Bah écoute pour une derniière optimisation on pourra dire qu'on a choisi le mixage pour tester et qu'on a pesé le pour et le contre et que le taux d'erreur est significativement bas dans notre echelle fin je te laisse gérer le rapport ça c'est une note hyper importante du projet c'est justifier c'est aussi justifier les choix et les prompts qui sont tout autant importan que la performance en elle même

Ce prompt a été précédé de quatre questions du responsable du volet LLM (ce qu'est le « noyau mixte », ce qu'est le calcul d'une paire, si l'erreur ne croît pas exponentiellement d'un pas à l'autre, pourquoi Lennard-Jones). Les réponses de Claude sont reprises dans le rapport (§ 5), parce que ce sont exactement les questions qu'un lecteur se posera.

**Ce qui a été fait** : validation complète de la v17t (non-régression à 1e-2 sur 34 cas, contrôle physique sur 2 000 pas avec comparaison à une double précision arrondie autrement, `valgrind`), série finale sur le cœur réservé, commit local, et ce document.

## 3. Prompts écrits par Claude pour ses sous-agents

Le responsable du volet LLM avait autorisé les « agents spécialisés » (P1). Deux sous-agents neufs, même modèle, ont été lancés ; leur prompt complet est dans leur export de session :

| Sous-agent | Export | Rôle | Pourquoi un agent séparé |
|---|---|---|---|
| Recherche (2026-12-09, 35 min, 78 appels d'outils) | export privé (non publié) | état de l'art de la force LJ sur CPU AVX2, sans toucher aux fichiers ni lancer de mesure | tourner en parallèle sans perturber les mesures, et apporter des sources extérieures |
| Vérification indépendante (2026-12-10, 29 min, 95 appels d'outils) | export privé (non publié) | refaire compilations, non-régression et mesures sans réutiliser les scripts ni les binaires de la session principale | ne pas accepter le travail d'un LLM sur sa propre parole : c'est ce contrôle qui a trouvé le bogue de la v13 |

## 4. Ce que ces prompts montrent (pour la section méthodologique)

- **Un humain qui oriente change le résultat** : sans P2, il n'y aurait pas d'étude d'ablation ; sans P5, pas de réécriture en précision mixte ni de cœur réservé. Le LLM proposait, l'humain choisissait.
- **Les questions de cadrage valent des prompts** : les quatre réponses de P1 fixent des règles (deux niveaux de précision, pas de publication sans lui) qui s'appliquent à tout le reste.
- **Le LLM se trompe et le dit quand on le vérifie** : hypothèse fausse sur la v14 (P3), bogue de la v13 trouvé par le sous-agent, marge d'élagage par défaut erronée. Toutes ces erreurs sont dans le rapport.
- **Les prompts courts sont interprétés** : P3 (« vérifier la v14 ») ne disait pas quoi vérifier ; Claude a choisi d'expliquer le gain, et l'a écrit. Ce type d'interprétation doit être relu par l'humain.
