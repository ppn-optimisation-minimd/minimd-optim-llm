# Toutes les versions de miniMD optimisé par LLM, avec 60 pas de calcul

Les mesures des autres dossiers ont été faites sur des commandes différentes (20, 40 ou 200 pas) au fil de l'optimisation. Pour le rapport, toutes les versions ont été remesurées et reprofilées avec MAQAO sur une seule et même commande :

```
-i in.param_analyse.miniMD -s 100 -n 60
```

soit 4 millions d'atomes et 60 pas. Avec les 20 pas du fichier d'entrée, les dernières versions ne tournent que 3,5 s et MAQAO juge leur profil trop court (moins de 10 s, qualité 0/4). Avec 60 pas, tous les profils dépassent 11 s.

Ces mesures ont été faites par Claude Opus 5.5 le 16 décembre 2026, à la demande d'un membre du groupe. Elles ne changent rien au code.

## Conditions

| | |
|---|---|
| Machine | Intel Core Ultra 9 275HX, sur secteur |
| Cœur | CPU 6 (cœur performant) réservé aux mesures par cgroups : aucun autre programme ne peut s'y exécuter |
| Système | Linux 7.3.8 (Fedora 45) |
| Compilateur | `mpicxx` d'Open MPI 5.0.10, qui appelle GCC 16.2.1, avec les options du groupe (`Makefile.openmpi`) |
| MAQAO | 2026.1.0, `maqao oneview -R1 --uarch=RAPTOR_LAKE --mpi-command="mpirun -np 1"` (pas de modèle Arrow Lake dans cette version) |
| Binaires | construits depuis les étiquettes `v01` à `v16` et `v17t` (avec `-DLJ_MIXED`), et depuis `62c4734` pour l'origine ; ceux de l'ablation, depuis les diffs de [../ablation/](../ablation/), le 10 décembre, avec le même GCC 16.2.1 et Open MPI 5.0.9 (mis à jour le 13 décembre) ; les binaires de l'origine et de la v16 de l'ablation sont ceux de la chaîne |
| Protocole | série alternée : les versions sont lancées à tour de rôle, 5 passages ; médiane de `t_total` (boucle de simulation, hors initialisation) ; un gain n'est retenu que s'il dépasse deux fois le coefficient de variation |

Toutes les exécutions ont tourné sur le CPU 6. T, U et P au pas 60 sont identiques à ceux de miniMD d'origine pour toutes les versions strictes, et pour toutes les variantes de l'ablation ; la v17t (tolérante) s'en écarte de 1 sur le dernier chiffre affiché de P.

## Résultat

| Version | `t_total` (s) | Accélération | Initialisation (s) |
|---|---|---|---|
| origine | 46,78 | ×1 | 20,3 |
| v11 (fin de Claude Fable 5.2) | 11,69 | ×4,00 | 3,0 |
| v16 (stricte) | 10,47 | ×4,47 | 2,7 |
| v17t (tolérante) | 9,68 | ×4,83 | 2,7 |

Le détail par version est dans `chaine_n60_resume.csv`, l'étude d'ablation (chaque optimisation seule, à son rang, retirée de la v16) dans `ablation_n60_resume.csv`.

## Contenu

| Fichier | Contenu |
|---|---|
| `chaine_n60.csv` | mesures brutes de la chaîne : 18 versions × 5 passages |
| `chaine_n60_resume.csv` | médianes, coefficient de variation, accélération, gain par rapport à la version précédente, initialisation, mémoire, T, U, P |
| `ablation_n60.csv` | mesures brutes de l'ablation : 19 binaires × 5 passages |
| `ablation_n60_resume.csv` | gain de chaque optimisation seule sur l'origine, à son rang, et retirée de la v16 |
| `maqao/<version>/` | extraits CSV des 18 profils ONE-View : métriques globales, fonctions, boucles, analyse CQA des boucles (`expert_loops.csv`) |
| `maqao_n60_resume.csv` | boucle de force et construction des listes dans chaque profil : temps, vectorisation, chemins ; Array Access Efficiency |
| `fig_chaine_n60.png` | temps de chaque version, optimisations ajoutées une à une |
| `fig_maqao_n60.png` | indicateurs MAQAO sur chaque version |
| `figures_n60.py`, `ablation_n60.py` | scripts qui produisent les résumés et les figures à partir des fichiers ci-dessus |

Les dossiers d'expérience ONE-View complets ne sont pas publiés : ils contiennent l'environnement de la machine.
