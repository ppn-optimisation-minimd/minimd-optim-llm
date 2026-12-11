# Recherche bibliographique et technique : optimisation de la force LJ sur CPU AVX2

Sortie de LLM : rapport d'un sous-agent de recherche (Claude Opus 5.5, outil Agent de Claude Code, type « general-purpose », avec accès web), lancé le 2026-12-09 par la session principale. Il n'a lancé aucun calcul ni modifié aucun fichier. Le texte ci-dessous est une version condensée par la session principale. **réf.** = chiffre publié, **estim.** = ordre de grandeur non mesuré.

## Faits machine vérifiés

Sources : uops.info, Chips and Cheese, sysfs.

- **Coût des instructions (Arrow Lake-P / Lion Cove) :**
  - `vdivpd ymm` : 1 uop, latence ≤ 10, débit 3,5 cycles (deux diviseurs). La mesure de Fable (0,66 ns) concorde. Sur Golden Cove, le débit était de 8 cycles.
  - `vdivps ymm` : débit 2 cycles pour 8 valeurs.
  - `vgatherdpd ymm` : 7 uops, débit 2 cycles, latence de 18 à 30 cycles.
  - `vpermpd`, `vunpcklpd`, `vperm2f128`, `vinsertf128` : débit 0,5, donc 2 ports. `vblendpd` : débit 0,25. `vbroadcastsd` depuis la mémoire : un simple chargement.
- **Caches** : L1D de 48 Ko (4 cycles), L1.5 de 192 Ko (9 cycles), L2 de 3 Mo (17 cycles), L3 de 36 Mo (≈ 84 cycles).
- **Cœur** : ROB de 576 entrées ; 3 chargements et 2 écritures par cycle ; ordonnanceur vectoriel de 114 entrées.
- **Cette machine :**
  - `gather_data_sampling` : « Not affected » ;
  - pages énormes transparentes en mode `madvise` ;
  - P-cœurs = CPU 0 à 7 (cpu0 jusqu'à 5,3 GHz, les autres jusqu'à 5,4 GHz) ;
  - E-cœurs = CPU 8 à 23, où `vdivpd ymm` a un débit de 16 cycles.

## Constat de départ

- **Bilan des ports d'un paquet de 4 voisins :**

  | Ressource | Opérations par paquet | Cycles minimum |
  |---|---|---|
  | ports V0/V1 (multiplication, FMA, division) | ≈ 18 | ≈ 9 |
  | ports V2/V3 (addition, permutation) | ≈ 16 | ≈ 8 |
  | chargements | ≈ 18 | ≈ 6 |

  On mesure ≈ 18 cycles par paquet, donc la moitié du temps n'est pas expliquée par le débit des ports.
- **Causes candidates :**
  - mauvaise prédiction en fin de liste pour chaque atome i ;
  - surcoût fixe par atome (sommes horizontales) ;
  - chaîne de latence d'environ 60 cycles par paquet ;
  - mémoire : les lignes de x et f remontent ≈ 3 fois par pas depuis le L3.
- **Critère strict** : les changements d'arrondi sont admis. Changer l'ensemble des paires calculées ne l'est pas.

## Pistes classées (tableau récapitulatif du rapport)

| Rang | Piste | Gain attendu | Coût | Précision | S2 |
|---|---|---|---|---|---|
| 0 | Diagnostic des 18 cycles (perf, CQA, DECAN) | oriente le reste | très faible | — | — |
| 1 | Listes : nombre de cases (`-b`), classement unique, tri par comptage | −5 à −8 % du total (estim.) | faible | aucun risque | prépare le S2 |
| 2 | Micro-optimisations du noyau (voir détail) | 5 à 15 % de la force, plus 2 à 3 % du total (estim.) | faible à moyen | aucun risque | oui |
| 3 | Boucle aplatie, sans branchement de fin de liste | 0 à 10 % de la force | moyen | aucun risque | oui |
| 4 | Précision mixte (float sur 8 voies, f en float dans le noyau) | ×1,2 à ×1,6 sur la force (estim.) | moyen à élevé | hors strict, écarts ~1e-6 à 1e-5 | favorable |
| 5 | Ordre de Hilbert « tranches z d'abord » | 0 à 15 % de la force | moyen | aucun risque | oui |
| 6 | Élagage dynamique, exact ou statistique | 2 à 4 % (exact), ≈ 14 % (statistique) de la force | moyen à élevé | aucun / ≪ 1 % | oui |
| 7 | Options de compilation | 0 à 3 % | faible | aucun risque (options sûres) | oui |
| 8 | Grappes GROMACS 4×4 en double | négatif | élevé | hors strict | — |
| 9 | Inverse approché + Newton-Raphson | négatif | faible | — | — |
| 10 | `vgatherdpd` | négatif | faible | — | — |
| 11 | Reconstruction adaptative des listes | négatif | faible | hors strict | — |
| S2 | Deux couleurs par tranches, listes par thread, P-cœurs seulement | ×5 à ×6,5 sur 8 P-cœurs (estim.) | moyen | déterministe | — |

Détail de la piste 2 :
- replier les constantes (σ² au numérateur de la division, 48ε appliqué dans l'intégrateur) ;
- remplacer les 4 `vpermpd` par des `vbroadcastsd` depuis la mémoire ;
- transposition sans `vperm2f128` ;
- réduire en une fois les sommes de 4 atomes i ;
- pipeline logiciel ;
- remise à zéro de f fusionnée avec l'intégration.

## Points saillants

- **Grappes (GROMACS nbnxm).** Pour ce système, avec 27,6 paires dans la demi-sphère de coupure, les grappes calculent 1,9 à 2,2 fois plus d'entrées que v11, sans gain en double. MD-Bench, sur ce même cas miniMD, mesure 5,23 s pour les grappes en double contre 4,37 s pour le noyau de type LAMMPS, et 3,00 s pour les grappes en float.
- **Précision mixte.** LAMMPS INTEL calcule en float et accumule en double. GROMACS calcule et accumule en float. MD-Bench trouve T et P à ≈ 2e-6 de la double précision après 200 pas.
- **Élagage.** Le tampon de GROMACS est fixé statistiquement, par une tolérance de dérive d'énergie. Avec 4 M atomes, la vitesse maximale vaut 5 à 7 σ/τ, donc un élagage exact devrait être refait tous les 2 à 3 pas.
- **Options de compilation.**
  - `-ffast-math` active entre autres `-fassociative-math`, `-freciprocal-math` et `-ffinite-math-only` ; cette dernière est la seule vraiment dangereuse.
  - `-mprefer-vector-width=512` n'a aucun effet sans AVX-512.
  - `#pragma omp unroll partial(4)` est supporté par GCC ≥ 15 et clang ≥ 13.
- **Bibliothèques mathématiques.** libmvec et AOCL-LibM (`-lalm`) ne servent qu'à exp, log, pow, sin, cos… Le noyau LJ n'en appelle aucune ; EAM utilise `vsqrtpd` et des splines.
- **S2.**
  - Les atomiques par composante sont à éviter : x86 n'a pas d'addition flottante atomique, on obtient des boucles `lock cmpxchg` et le noyau ne se vectorise plus.
  - Les copies complètes de f par thread sont coûteuses à 4 M atomes.
  - Préférer deux couleurs par tranches z, ou la liste pleine sans Newton comme repli.
  - Épingler les threads sur les P-cœurs avec `OMP_PLACES="{0}:8"` et `OMP_PROC_BIND=close`.

## Références

1. Páll & Hess, Comput. Phys. Commun. 184 (2013) 2641 — https://arxiv.org/abs/1306.1737
2. Páll et al., J. Chem. Phys. 153 (2020) 134110 — https://arxiv.org/abs/2006.09167
3. Code source GROMACS `src/gromacs/nbnxm` — https://gitlab.com/gromacs/gromacs/-/tree/main/src/gromacs/nbnxm
4. Manuel GROMACS — https://manual.gromacs.org/current/reference-manual/algorithms/molecular-dynamics.html
5. Pennycook et al., IPDPS 2013, doi:10.1109/IPDPS.2013.44
6. Watanabe & Nakagawa, Comput. Phys. Commun. 237 (2019) 1 — https://arxiv.org/abs/1806.05713
7. Machado et al., MD-Bench, arXiv:2302.14660 — https://github.com/RRZE-HPC/MD-Bench
8. Documentation LAMMPS (Speed_packages, Speed_intel, Speed_kokkos, Speed_omp, neigh_modify) — https://docs.lammps.org/
9. Code source LAMMPS (`INTEL/`, `OPT/`, `OPENMP/`, `KOKKOS/pair_lj_cut_*`) — https://github.com/lammps/lammps
10. uops.info (Abel & Reineke) — https://uops.info
11. Chips and Cheese, « Lion Cove » — https://old.chipsandcheese.com/2024/09/27/lion-cove-intels-p-core-roars/
12. Options d'optimisation de GCC — https://gcc.gnu.org/onlinedocs/gcc/Optimize-Options.html ; prise en charge d'OpenMP par clang — https://clang.llvm.org/docs/OpenMPSupport.html
13. glibc libmvec — https://sourceware.org/glibc/wiki/libmvec
14. GDS — https://docs.kernel.org/admin-guide/hw-vuln/gather_data_sampling.html
15. Kunaseth et al., J. Supercomput. 66 (2013) 406
16. Al-Kharusi & Walker, IJHPCA 2019 (ordres ligne, Morton, Hilbert)
17. HOOMD-blue ParticleSorter — https://hoomd-blue.readthedocs.io/
