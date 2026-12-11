/* ----------------------------------------------------------------------
   miniMD is a simple, parallel molecular dynamics (MD) code.   miniMD is
   an MD microapplication in the Mantevo project at Sandia National
   Laboratories ( http://www.mantevo.org ). The primary
   authors of miniMD are Steve Plimpton (sjplimp@sandia.gov) , Paul Crozier
   (pscrozi@sandia.gov) and Christian Trott (crtrott@sandia.gov).

   Copyright (2008) Sandia Corporation.  Under the terms of Contract
   DE-AC04-94AL85000 with Sandia Corporation, the U.S. Government retains
   certain rights in this software.  This library is free software; you
   can redistribute it and/or modify it under the terms of the GNU Lesser
   General Public License as published by the Free Software Foundation;
   either version 3 of the License, or (at your option) any later
   version.

   This library is distributed in the hope that it will be useful, but
   WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
   Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public
   License along with this software; if not, write to the Free Software
   Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA 02111-1307
   USA.  See also: http://www.gnu.org/licenses/lgpl.txt .

   For questions, contact Paul S. Crozier (pscrozi@sandia.gov) or
   Christian Trott (crtrott@sandia.gov).

   Please read the accompanying README and LICENSE files.
---------------------------------------------------------------------- */

#include "stdio.h"
#include "math.h"
#include "force_lj.h"
#include <stdlib.h>
#include "openmp.h"

#ifndef VECTORLENGTH
#define VECTORLENGTH 4
#endif

// Noyau écrit avec les intrinsèques AVX2 (compute_halfneigh_avx2) : seulement
// si le compilateur vise un processeur qui a AVX2 et FMA, en double précision
// et avec 4 doubles par atome. Sinon (autre processeur, Mac ARM, -march=x86-64,
// -DPAD3) c'est le noyau portable compute_halfneigh qui sert.
#if defined(__AVX2__) && defined(__FMA__) && PRECISION == 2 && PAD == 4
#include <immintrin.h>
#define LJ_HALFNEIGH_AVX2
#endif

#if defined(LJ_MIXED) && defined(LJ_PRUNE)
#error "LJ_MIXED et LJ_PRUNE ne sont pas encore combinables"
#endif

#ifdef LJ_MIXED
#include <immintrin.h>
// libère les tableaux en simple précision de la variante -DLJ_MIXED
static void free_mixed_arrays(float* xs, float* fs)
{
  _mm_free(xs);
  _mm_free(fs);
}
#endif

ForceLJ::ForceLJ(int ntypes_)
{
  cutforce = 0.0;
  use_oldcompute = 0;
  reneigh = 1;
  style = FORCELJ;
  ntypes = ntypes_;

  cutforcesq = new MMD_float[ntypes*ntypes];
  epsilon = new MMD_float[ntypes*ntypes];
  sigma6 = new MMD_float[ntypes*ntypes];
  sigma = new MMD_float[ntypes*ntypes];

  for(int i = 0; i<ntypes*ntypes; i++) {
    cutforcesq[i] = 0.0;
    epsilon[i] = 1.0;
    sigma6[i] = 1.0;
    sigma[i] = 1.0;
  }


}
ForceLJ::~ForceLJ()
{
#ifdef LJ_MIXED
  free_mixed_arrays(xs, fs);
#endif
}

void ForceLJ::setup()
{
  for(int i = 0; i<ntypes*ntypes; i++)
    cutforcesq[i] = cutforce * cutforce;
}


// Vrai si toutes les paires de types ont les mêmes paramètres (rayon de
// coupure, sigma^6, epsilon). C'est toujours le cas quand les paramètres
// viennent du fichier d'entrée : ljs.cpp donne la même valeur à chaque case.
// Les noyaux peuvent alors sortir ces constantes de la boucle interne et se
// passer du tableau des types.
bool ForceLJ::uniform_parameters() const
{
#ifdef LJ_FORCE_PER_TYPE_PATH
  return false;   // option de test : force le chemin général (paramètres lus par paire de types)
#else
  for(int i = 1; i < ntypes * ntypes; i++)
    if(cutforcesq[i] != cutforcesq[0] || sigma6[i] != sigma6[0] || epsilon[i] != epsilon[0])
      return false;

  return true;
#endif
}

void ForceLJ::compute(Atom &atom, Neighbor &neighbor, Comm &comm, int me)
{
  eng_vdwl = 0;
  virial = 0;

  if(use_oldcompute) {
    if(evflag) return compute_original<1>(atom, neighbor, me);
    else       return compute_original<0>(atom, neighbor, me);
  }

  const bool uniform = uniform_parameters();

#ifdef LJ_PRUNE
  {
    // l'élagage n'existe que dans le noyau AVX2 des demi-listes, à un thread
    static bool prevenu = false;
#ifdef LJ_HALFNEIGH_AVX2
    const bool elagage_possible = neighbor.halfneigh == 1 && threads->omp_num_threads == 1 && uniform;
#else
    const bool elagage_possible = false;
#endif

    if(!elagage_possible && !prevenu) {
      prevenu = true;
      if(me == 0) printf("# LJ_PRUNE : elagage inactif dans cette configuration (calcul habituel, sans elagage)\n");
    }
  }
#endif

  if(neighbor.halfneigh) {
    if(threads->omp_num_threads > 1) {
      if(evflag) {
        if(neighbor.ghost_newton) return compute_halfneigh_threaded<1, 1>(atom, neighbor, me);
        else                      return compute_halfneigh_threaded<1, 0>(atom, neighbor, me);
      } else {
        if(neighbor.ghost_newton) return compute_halfneigh_threaded<0, 1>(atom, neighbor, me);
        else                      return compute_halfneigh_threaded<0, 0>(atom, neighbor, me);
      }
    }

#ifdef LJ_HALFNEIGH_AVX2
    if(uniform) {
#ifdef LJ_MIXED
      // Variante tolérante : précision mixte (voir compute_halfneigh_mixed)
      switch((evflag ? 2 : 0) + (neighbor.ghost_newton ? 1 : 0)) {
        case 0: return compute_halfneigh_mixed<0, 0>(atom, neighbor.neighbors, neighbor.neighstart, neighbor.numneigh);
        case 1: return compute_halfneigh_mixed<0, 1>(atom, neighbor.neighbors, neighbor.neighstart, neighbor.numneigh);
        case 2: return compute_halfneigh_mixed<1, 0>(atom, neighbor.neighbors, neighbor.neighstart, neighbor.numneigh);
        default: return compute_halfneigh_mixed<1, 1>(atom, neighbor.neighbors, neighbor.neighstart, neighbor.numneigh);
      }
#endif
#ifdef LJ_PRUNE
      // Variante tolérante : élagage de la liste. Au premier calcul après une
      // construction, puis tous les prune_every calculs, le noyau parcourt
      // la liste complète et recopie au passage dans in_neighbors les
      // voisins à moins de r_c + prune_delta ; les autres calculs parcourent
      // cette liste réduite. Une paire qui passe de plus de r_c + prune_delta
      // à moins de r_c entre deux élagages est ignorée jusqu'au suivant : les
      // résultats ne sont plus identiques à miniMD (seuil toléré : 1 %).
      if(!prune_read) {
        prune_read = true;
        if(const char* s = getenv("MINIMD_PRUNE_EVERY")) prune_every = atoi(s);
        if(const char* s = getenv("MINIMD_PRUNE_DELTA")) prune_delta = atof(s);
        if(prune_every < 1) prune_every = 1;       // 1 : liste réduite refaite à chaque calcul
        if(!(prune_delta >= 0.0)) prune_delta = 0.0;
        if(me == 0) printf("# LJ_PRUNE : elagage tous les %d calculs, marge %g\n", prune_every, prune_delta);
      }

      if(neighbor.ncalls != last_build) {
        last_build = neighbor.ncalls;
        prune_counter = 0;
      }

      const int nlocal = atom.nlocal;
      const int nall = atom.nlocal + atom.nghost;
      const int prune = (prune_counter % prune_every) == 0;
      prune_counter++;

      if(prune) {
        // capacité : la liste complète utilise neighstart[nlocal-1] + longueur
        // complétée de la dernière liste (un seul thread : listes bout à bout)
        const size_t used = nlocal ? (size_t) neighbor.neighstart[nlocal - 1] + ((neighbor.numneigh[nlocal - 1] + 3) & ~3) : 0;

        if(used + NEIGH_MARGIN > in_cap) {
          free(in_neighbors);
          in_cap = (size_t)((used + NEIGH_MARGIN) * 1.1);
          in_neighbors = (int*) malloc(in_cap * sizeof(int));
          for(size_t m = 0; m < in_cap; m++) in_neighbors[m] = 0;
        }

        if(nlocal > in_nmax) {
          free(in_start);
          free(in_num);
          in_nmax = nlocal;
          in_start = (int*) malloc(in_nmax * sizeof(int));
          in_num = (int*) malloc(in_nmax * sizeof(int));
        }

        switch((evflag ? 2 : 0) + (neighbor.ghost_newton ? 1 : 0)) {
          case 0: return compute_halfneigh_avx2<0, 0, 1>(atom, neighbor.neighbors, neighbor.neighstart, neighbor.numneigh, nall);
          case 1: return compute_halfneigh_avx2<0, 1, 1>(atom, neighbor.neighbors, neighbor.neighstart, neighbor.numneigh, nall);
          case 2: return compute_halfneigh_avx2<1, 0, 1>(atom, neighbor.neighbors, neighbor.neighstart, neighbor.numneigh, nall);
          default: return compute_halfneigh_avx2<1, 1, 1>(atom, neighbor.neighbors, neighbor.neighstart, neighbor.numneigh, nall);
        }
      }

      switch((evflag ? 2 : 0) + (neighbor.ghost_newton ? 1 : 0)) {
        case 0: return compute_halfneigh_avx2<0, 0, 0>(atom, in_neighbors, in_start, in_num, nall);
        case 1: return compute_halfneigh_avx2<0, 1, 0>(atom, in_neighbors, in_start, in_num, nall);
        case 2: return compute_halfneigh_avx2<1, 0, 0>(atom, in_neighbors, in_start, in_num, nall);
        default: return compute_halfneigh_avx2<1, 1, 0>(atom, in_neighbors, in_start, in_num, nall);
      }
#else
      const int nall = atom.nlocal + atom.nghost;
      switch((evflag ? 2 : 0) + (neighbor.ghost_newton ? 1 : 0)) {
        case 0: return compute_halfneigh_avx2<0, 0, 0>(atom, neighbor.neighbors, neighbor.neighstart, neighbor.numneigh, nall);
        case 1: return compute_halfneigh_avx2<0, 1, 0>(atom, neighbor.neighbors, neighbor.neighstart, neighbor.numneigh, nall);
        case 2: return compute_halfneigh_avx2<1, 0, 0>(atom, neighbor.neighbors, neighbor.neighstart, neighbor.numneigh, nall);
        default: return compute_halfneigh_avx2<1, 1, 0>(atom, neighbor.neighbors, neighbor.neighstart, neighbor.numneigh, nall);
      }
#endif
    }
#endif

    // un seul thread, noyau portable : il est instancié pour chaque combinaison
    // (énergie/viriel, Newton sur les fantômes, paramètres uniformes)
    switch((evflag ? 4 : 0) + (neighbor.ghost_newton ? 2 : 0) + (uniform ? 1 : 0)) {
      case 0: return compute_halfneigh<0, 0, 0>(atom, neighbor, me);
      case 1: return compute_halfneigh<0, 0, 1>(atom, neighbor, me);
      case 2: return compute_halfneigh<0, 1, 0>(atom, neighbor, me);
      case 3: return compute_halfneigh<0, 1, 1>(atom, neighbor, me);
      case 4: return compute_halfneigh<1, 0, 0>(atom, neighbor, me);
      case 5: return compute_halfneigh<1, 0, 1>(atom, neighbor, me);
      case 6: return compute_halfneigh<1, 1, 0>(atom, neighbor, me);
      default: return compute_halfneigh<1, 1, 1>(atom, neighbor, me);
    }
  } else {
    switch((evflag ? 2 : 0) + (uniform ? 1 : 0)) {
      case 0: return compute_fullneigh<0, 0>(atom, neighbor, me);
      case 1: return compute_fullneigh<0, 1>(atom, neighbor, me);
      case 2: return compute_fullneigh<1, 0>(atom, neighbor, me);
      default: return compute_fullneigh<1, 1>(atom, neighbor, me);
    }
  }
}

//original version of force compute in miniMD
//  -MPI only
//  -not vectorizable
template<int EVFLAG>
void ForceLJ::compute_original(Atom &atom, Neighbor &neighbor, int me)
{
  int nlocal = atom.nlocal;
  int nall = atom.nlocal + atom.nghost;
  MMD_float* x = atom.x;
  MMD_float* f = atom.f;
  int* type = atom.type;

  eng_vdwl = 0;
  virial = 0;
  // clear force on own and ghost atoms

  for(int i = 0; i < nall; i++) {
    f[i * PAD + 0] = 0.0;
    f[i * PAD + 1] = 0.0;
    f[i * PAD + 2] = 0.0;
  }

  // loop over all neighbors of my atoms
  // store force on both atoms i and j

  for(int i = 0; i < nlocal; i++) {
    const int* const neighs = &neighbor.neighbors[neighbor.neighstart[i]];
    const int numneigh = neighbor.numneigh[i];
    const MMD_float xtmp = x[i * PAD + 0];
    const MMD_float ytmp = x[i * PAD + 1];
    const MMD_float ztmp = x[i * PAD + 2];
    const int type_i = type[i];

    for(int k = 0; k < numneigh; k++) {
      const int j = neighs[k];
      const MMD_float delx = xtmp - x[j * PAD + 0];
      const MMD_float dely = ytmp - x[j * PAD + 1];
      const MMD_float delz = ztmp - x[j * PAD + 2];
      int type_j = type[j];
      const MMD_float rsq = delx * delx + dely * dely + delz * delz;

      const int type_ij = type_i*ntypes+type_j;

      if(rsq < cutforcesq[type_ij]) {
        const MMD_float sr2 = 1.0 / rsq;
        const MMD_float sr6 = sr2 * sr2 * sr2 * sigma6[type_ij];
        const MMD_float force = 48.0 * sr6 * (sr6 - 0.5) * sr2 * epsilon[type_ij];
        f[i * PAD + 0] += delx * force;
        f[i * PAD + 1] += dely * force;
        f[i * PAD + 2] += delz * force;
        f[j * PAD + 0] -= delx * force;
        f[j * PAD + 1] -= dely * force;
        f[j * PAD + 2] -= delz * force;

        if(EVFLAG) {
          eng_vdwl += (4.0 * sr6 * (sr6 - 1.0)) * epsilon[type_ij];
          virial += (delx * delx + dely * dely + delz * delz) * force;
        }
      }
    }
  }
}


//optimised version of compute
//  -MPI only
//  -use temporary variable for summing up fi
//  -boucle interne vectorisée et sans branchement ("#pragma omp simd") :
//     le test "rsq < rayon de coupure" échoue pour environ 29 % des voisins,
//     sans régularité. Compilé en saut, il était mal prédit une fois sur cinq
//     (mesure perf) et coûtait plus cher que le calcul lui-même. Sous
//     "omp simd", le compilateur calcule la force pour tous les voisins et
//     l'annule par un masque au-delà du rayon de coupure.
//     La directive affirme que les itérations sont indépendantes : c'est vrai
//     parce qu'un atome j n'apparaît qu'une fois dans la liste de i, donc
//     deux itérations n'écrivent jamais dans le même f[j].
//  -UNIFORM = 1 : tous les types ont les mêmes paramètres, ils sont lus une
//     fois avant les boucles et le tableau type[] n'est plus consulté
template<int EVFLAG, int GHOST_NEWTON, int UNIFORM>
void ForceLJ::compute_halfneigh(Atom &atom, Neighbor &neighbor, int me)
{
  const int nlocal = atom.nlocal;
  const int nall = atom.nlocal + atom.nghost;
  const MMD_float* const x = atom.x;
  MMD_float* const f = atom.f;
  const int* const type = atom.type;

  // paramètres de la paire de types (0,0), valables pour toutes si UNIFORM
  const MMD_float cutforcesq0 = cutforcesq[0];
  const MMD_float sigma6_0 = sigma6[0];
  const MMD_float epsilon0 = epsilon[0];

  // clear force on own and ghost atoms
  for(int i = 0; i < nall; i++) {
    f[i * PAD + 0] = 0.0;
    f[i * PAD + 1] = 0.0;
    f[i * PAD + 2] = 0.0;
  }

  // loop over all neighbors of my atoms
  // store force on both atoms i and j
  MMD_float t_energy = 0;
  MMD_float t_virial = 0;

  for(int i = 0; i < nlocal; i++) {
    const int* const neighs = &neighbor.neighbors[neighbor.neighstart[i]];
    const int numneighs = neighbor.numneigh[i];
    const MMD_float xtmp = x[i * PAD + 0];
    const MMD_float ytmp = x[i * PAD + 1];
    const MMD_float ztmp = x[i * PAD + 2];
    const int type_i = type[i];

    MMD_float fix = 0.0;
    MMD_float fiy = 0.0;
    MMD_float fiz = 0.0;

    #pragma omp simd reduction(+: fix,fiy,fiz,t_energy,t_virial)
    for(int k = 0; k < numneighs; k++) {
      const int j = neighs[k];
      const MMD_float delx = xtmp - x[j * PAD + 0];
      const MMD_float dely = ytmp - x[j * PAD + 1];
      const MMD_float delz = ztmp - x[j * PAD + 2];
      const MMD_float rsq = delx * delx + dely * dely + delz * delz;

      const int type_ij = UNIFORM ? 0 : type_i * ntypes + type[j];
      const MMD_float cutsq_ij = UNIFORM ? cutforcesq0 : cutforcesq[type_ij];
      const MMD_float sigma6_ij = UNIFORM ? sigma6_0 : sigma6[type_ij];
      const MMD_float epsilon_ij = UNIFORM ? epsilon0 : epsilon[type_ij];

      // force nulle au-delà du rayon de coupure
      const bool in_cutoff = rsq < cutsq_ij;
      const MMD_float sr2 = 1.0 / rsq;
      const MMD_float sr6 = sr2 * sr2 * sr2 * sigma6_ij;
      const MMD_float force = in_cutoff ? 48.0 * sr6 * (sr6 - 0.5) * sr2 * epsilon_ij : 0.0;

      fix += delx * force;
      fiy += dely * force;
      fiz += delz * force;

      // réaction sur j (3e loi de Newton) ; sans GHOST_NEWTON elle n'est
      // appliquée qu'aux atomes locaux : force_j vaut alors 0 pour un fantôme
      const bool newton_j = GHOST_NEWTON || j < nlocal;
      const MMD_float force_j = newton_j ? force : 0.0;
      f[j * PAD + 0] -= delx * force_j;
      f[j * PAD + 1] -= dely * force_j;
      f[j * PAD + 2] -= delz * force_j;

      if(EVFLAG) {
        const MMD_float scale = newton_j ? 1.0 : 0.5;
        t_energy += in_cutoff ? scale * (4.0 * sr6 * (sr6 - 1.0)) * epsilon_ij : 0.0;
        t_virial += scale * rsq * force;
      }
    }

    f[i * PAD + 0] += fix;
    f[i * PAD + 1] += fiy;
    f[i * PAD + 2] += fiz;

  }

  eng_vdwl += t_energy;
  virial += t_virial;

}

#ifdef LJ_HALFNEIGH_AVX2
// somme des 4 éléments d'un vecteur
// compress4[m] : octets à recopier pour tasser en tête ceux des 4 entiers
// dont le bit est à 1 dans m (élagage, variante -DLJ_PRUNE)
alignas(16) static const unsigned char compress4[16][16] = {
  {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15},
  {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15},
  {4, 5, 6, 7, 0, 1, 2, 3, 8, 9, 10, 11, 12, 13, 14, 15},
  {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15},
  {8, 9, 10, 11, 0, 1, 2, 3, 4, 5, 6, 7, 12, 13, 14, 15},
  {0, 1, 2, 3, 8, 9, 10, 11, 4, 5, 6, 7, 12, 13, 14, 15},
  {4, 5, 6, 7, 8, 9, 10, 11, 0, 1, 2, 3, 12, 13, 14, 15},
  {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15},
  {12, 13, 14, 15, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11},
  {0, 1, 2, 3, 12, 13, 14, 15, 4, 5, 6, 7, 8, 9, 10, 11},
  {4, 5, 6, 7, 12, 13, 14, 15, 0, 1, 2, 3, 8, 9, 10, 11},
  {0, 1, 2, 3, 4, 5, 6, 7, 12, 13, 14, 15, 8, 9, 10, 11},
  {8, 9, 10, 11, 12, 13, 14, 15, 0, 1, 2, 3, 4, 5, 6, 7},
  {0, 1, 2, 3, 8, 9, 10, 11, 12, 13, 14, 15, 4, 5, 6, 7},
  {4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 0, 1, 2, 3},
  {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15}
};

static inline double hsum256(__m256d v)
{
  const __m128d s = _mm_add_pd(_mm256_castpd256_pd128(v), _mm256_extractf128_pd(v, 1));
  return _mm_cvtsd_f64(_mm_add_sd(s, _mm_unpackhi_pd(s, s)));
}

//même calcul que compute_halfneigh avec UNIFORM = 1, écrit avec les
//intrinsèques AVX2 : 4 voisins de l'atome i sont traités à la fois.
//Un atome occupe 4 doubles (x, y, z, 0), donc un registre de 256 bits.
//  -pour chaque voisin j, une seule soustraction de registres donne le
//     vecteur i -> j (delx, dely, delz, 0)
//  -les 4 vecteurs sont transposés en delx, dely, delz (4 voisins par
//     registre) pour calculer rsq et la force en une seule suite
//     d'instructions sur 4 doubles, sans branchement : la force est annulée
//     par un masque au-delà du rayon de coupure
//  -la réaction est retranchée de f[j] voisin par voisin, un registre entier
//     à la fois : f[j] -= (vecteur i -> j) * force (AVX2 n'a pas d'écriture
//     dispersée)
//  -pas de boucle de reliquat : Neighbor::build complète chaque liste à un
//     multiple de 4 avec un atome factice très éloigné, dont la force est
//     nulle comme pour tout voisin au-delà du rayon de coupure
template<int EVFLAG, int GHOST_NEWTON, int PRUNE>
void ForceLJ::compute_halfneigh_avx2(Atom &atom, const int* list, const int* start, const int* num, int nall_list)
{
  const int nlocal = atom.nlocal;
  const int nall = atom.nlocal + atom.nghost;
  (void) nall_list;
  const double* const x = atom.x;
  double* const f = atom.f;

  // clear force on own and ghost atoms, and on the dummy atom (index nall)
  for(int i = 0; i < (nall + 1) * PAD; i++) f[i] = 0.0;

  const __m256d cutsq = _mm256_set1_pd(cutforcesq[0]);
  const double sigma2_0 = cbrt(sigma6[0]);
  const __m256d sig2 = _mm256_set1_pd(sigma2_0);
  const __m256d eps48s = _mm256_set1_pd(48.0 * epsilon[0] / sigma2_0);
  const __m256d eps4 = _mm256_set1_pd(4.0 * epsilon[0]);
  const __m256d one = _mm256_set1_pd(1.0);
  const __m256d half = _mm256_set1_pd(0.5);
  const __m128i vnlocal = _mm_set1_epi32(nlocal);

  __m256d v_energy = _mm256_setzero_pd();
  __m256d v_virial = _mm256_setzero_pd();

  // élagage (PRUNE = 1, variante -DLJ_PRUNE) : liste réduite écrite au passage
  const __m256d rinsq = _mm256_set1_pd((cutforce + prune_delta) * (cutforce + prune_delta));
  int out_offset = 0;

  for(int i = 0; i < nlocal; i++) {
    const int* const neighs = &list[start[i]];
    const int numneighs = num[i];
    const __m256d xi = _mm256_load_pd(x + i * PAD);
    int* const outp = PRUNE ? in_neighbors + out_offset : nullptr;
    int m = 0;

    __m256d fxi = _mm256_setzero_pd();
    __m256d fyi = _mm256_setzero_pd();
    __m256d fzi = _mm256_setzero_pd();

    for(int k = 0; k < numneighs; k += 4) {
      const long j0 = neighs[k], j1 = neighs[k + 1], j2 = neighs[k + 2], j3 = neighs[k + 3];

      // préchargement : on demande dès maintenant au processeur de ramener
      // en cache la position et la force de deux des quatre voisins qui
      // seront traités NEIGH_PREFETCH indices plus loin (les listes étant
      // rangées bout à bout, ce sont ceux des atomes i suivants). Leurs
      // adresses dépendent de la liste : le préchargeur matériel ne peut pas
      // les deviner. Distance et nombre réglés par la mesure.
      _mm_prefetch((const char*)(x + (long) neighs[k + NEIGH_PREFETCH] * PAD), _MM_HINT_T0);
      _mm_prefetch((const char*)(f + (long) neighs[k + NEIGH_PREFETCH] * PAD), _MM_HINT_T0);
      _mm_prefetch((const char*)(x + (long) neighs[k + NEIGH_PREFETCH + 2] * PAD), _MM_HINT_T0);
      _mm_prefetch((const char*)(f + (long) neighs[k + NEIGH_PREFETCH + 2] * PAD), _MM_HINT_T0);

      // vecteurs i -> j : un registre (delx, dely, delz, 0) par voisin
      const __m256d d0 = _mm256_sub_pd(xi, _mm256_load_pd(x + j0 * PAD));
      const __m256d d1 = _mm256_sub_pd(xi, _mm256_load_pd(x + j1 * PAD));
      const __m256d d2 = _mm256_sub_pd(xi, _mm256_load_pd(x + j2 * PAD));
      const __m256d d3 = _mm256_sub_pd(xi, _mm256_load_pd(x + j3 * PAD));

      // transposition : delx = (delx0 delx1 delx2 delx3), de même dely, delz
      const __m256d t0 = _mm256_unpacklo_pd(d0, d1);   // x0 x1 z0 z1
      const __m256d t1 = _mm256_unpackhi_pd(d0, d1);   // y0 y1  0  0
      const __m256d t2 = _mm256_unpacklo_pd(d2, d3);   // x2 x3 z2 z3
      const __m256d t3 = _mm256_unpackhi_pd(d2, d3);   // y2 y3  0  0
      const __m256d delx = _mm256_permute2f128_pd(t0, t2, 0x20);
      const __m256d dely = _mm256_permute2f128_pd(t1, t3, 0x20);
      const __m256d delz = _mm256_permute2f128_pd(t0, t2, 0x31);
      const __m256d rsq = _mm256_fmadd_pd(delx, delx, _mm256_fmadd_pd(dely, dely, _mm256_mul_pd(delz, delz)));

      if(PRUNE) {
        // voisins gardés dans la liste réduite, tassés en tête (pshufb)
        const int keep = _mm256_movemask_pd(_mm256_cmp_pd(rsq, rinsq, _CMP_LT_OQ));
        const __m128i vj = _mm_loadu_si128((const __m128i*)(neighs + k));
        _mm_storeu_si128((__m128i*)(outp + m), _mm_shuffle_epi8(vj, _mm_load_si128((const __m128i*) compress4[keep])));
        m += __builtin_popcount(keep);
      }

      // masque : tous les bits à 1 pour les voisins sous le rayon de coupure
      const __m256d in_cutoff = _mm256_cmp_pd(rsq, cutsq, _CMP_LT_OQ);
      // sigma^2 au numérateur : sr2s = sigma^2/r^2, sr6 = sr2s^3 (une
      // multiplication de moins) ; 1/r^2 = sr2s / sigma^2 est replié dans
      // la constante eps48s = 48 epsilon / sigma^2
      const __m256d sr2s = _mm256_div_pd(sig2, rsq);
      const __m256d sr6 = _mm256_mul_pd(_mm256_mul_pd(sr2s, sr2s), sr2s);
      // force = 48 epsilon sr6 (sr6 - 0,5) sr2, annulée hors du rayon de coupure
      const __m256d force = _mm256_and_pd(in_cutoff,
                              _mm256_mul_pd(_mm256_mul_pd(sr6, _mm256_sub_pd(sr6, half)), _mm256_mul_pd(eps48s, sr2s)));

      fxi = _mm256_fmadd_pd(delx, force, fxi);
      fyi = _mm256_fmadd_pd(dely, force, fyi);
      fzi = _mm256_fmadd_pd(delz, force, fzi);

      // réaction sur j ; sans GHOST_NEWTON elle n'est appliquée qu'aux atomes
      // locaux (masque local_j : indice j < nlocal)
      __m256d force_j = force;
      __m256d local_j = one;

      if(!GHOST_NEWTON) {
        const __m128i vj = _mm_loadu_si128((const __m128i*)(neighs + k));
        local_j = _mm256_castsi256_pd(_mm256_cvtepi32_epi64(_mm_cmpgt_epi32(vnlocal, vj)));
        force_j = _mm256_and_pd(force, local_j);
      }

      // f[j] -= (vecteur i -> j) * force de la paire, la force du voisin
      // numéro n étant d'abord recopiée dans les 4 éléments d'un registre.
      // Les 4 voisins sont traités l'un après l'autre : si l'atome factice
      // apparaît plusieurs fois, chaque écriture voit la précédente.
      double* const f0 = f + j0 * PAD;
      double* const f1 = f + j1 * PAD;
      double* const f2 = f + j2 * PAD;
      double* const f3 = f + j3 * PAD;
      _mm256_store_pd(f0, _mm256_fnmadd_pd(d0, _mm256_permute4x64_pd(force_j, 0x00), _mm256_load_pd(f0)));
      _mm256_store_pd(f1, _mm256_fnmadd_pd(d1, _mm256_permute4x64_pd(force_j, 0x55), _mm256_load_pd(f1)));
      _mm256_store_pd(f2, _mm256_fnmadd_pd(d2, _mm256_permute4x64_pd(force_j, 0xaa), _mm256_load_pd(f2)));
      _mm256_store_pd(f3, _mm256_fnmadd_pd(d3, _mm256_permute4x64_pd(force_j, 0xff), _mm256_load_pd(f3)));

      if(EVFLAG) {
        // énergie 4 epsilon sr6 (sr6 - 1) et viriel rsq * force ; une paire
        // avec un fantôme compte pour moitié sans GHOST_NEWTON
        __m256d energy = _mm256_and_pd(in_cutoff, _mm256_mul_pd(_mm256_mul_pd(eps4, sr6), _mm256_sub_pd(sr6, one)));
        __m256d vir = _mm256_mul_pd(rsq, force);

        if(!GHOST_NEWTON) {
          const __m256d scale = _mm256_blendv_pd(half, one, local_j);
          energy = _mm256_mul_pd(energy, scale);
          vir = _mm256_mul_pd(vir, scale);
        }

        v_energy = _mm256_add_pd(v_energy, energy);
        v_virial = _mm256_add_pd(v_virial, vir);
      }
    }

    f[i * PAD + 0] += hsum256(fxi);
    f[i * PAD + 1] += hsum256(fyi);
    f[i * PAD + 2] += hsum256(fzi);

    if(PRUNE) {
      // liste réduite complétée au multiple de 4 avec l'atome factice
      in_start[i] = out_offset;
      in_num[i] = m;
      const int mpad = (m + 3) & ~3;

      for(int p = m; p < mpad; p++) outp[p] = nall;

      out_offset += mpad;
    }
  }

  if(PRUNE)   // marge lue par le préchargement : indices valides
    for(int p = out_offset; p < out_offset + NEIGH_MARGIN; p++) in_neighbors[p] = 0;

  eng_vdwl += hsum256(v_energy);
  virial += hsum256(v_virial);
}

#ifdef LJ_MIXED
/* Variante tolérante -DLJ_MIXED : précision mixte.

   Le noyau AVX2 en double est limité par ses trois ports vectoriels (MAQAO,
   CQA de la boucle : P0 12,5 cycles, P1 et P5 12 pour 4 voisins). Ici, le
   calcul d'une paire se fait en simple précision, 8 voisins à la fois :
   - positions recopiées en float (xs, 4 float par atome), forces cumulées en
     float (fs) puis recopiées en double dans f ; x, v, f, l'intégration et
     les communications restent en double ;
   - 8 voisins par paquet : leurs positions sont lues par moitiés de 128 bits
     et transposées à l'intérieur de chaque moitié (unpck/shufps, sans
     permutation qui traverse les moitiés) ;
   - la force du voisin k est recopiée dans sa moitié par vpermilps ;
   - fs[j] est mis à jour deux voisins à la fois (deux moitiés de 128 bits) ;
   - énergie et viriel sont cumulés en double.
   Les résultats ne sont plus identiques à miniMD : erreur relative d'environ
   1e-7 sur les positions (1e-5 sur les écarts entre atomes voisins dans une
   boîte de 170 sigma), seuil toléré 1 %. */

#ifndef MIXED_PF_STEP
#define MIXED_PF_STEP 8   // un voisin préchargé par paquet de 8 (réglé par la mesure)
#endif

// somme des 8 voies de fx, fy, fz : (Fx, Fy, Fz, 0)
static inline __m128 hsum3_ps(__m256 fx, __m256 fy, __m256 fz)
{
  const __m128 x = _mm_add_ps(_mm256_castps256_ps128(fx), _mm256_extractf128_ps(fx, 1));
  const __m128 y = _mm_add_ps(_mm256_castps256_ps128(fy), _mm256_extractf128_ps(fy, 1));
  const __m128 z = _mm_add_ps(_mm256_castps256_ps128(fz), _mm256_extractf128_ps(fz, 1));
  return _mm_hadd_ps(_mm_hadd_ps(x, y), _mm_hadd_ps(z, _mm_setzero_ps()));
}

// 8 float convertis en double et ajoutés à un cumul de 4 doubles
static inline __m256d add_ps_to_pd(__m256d acc, __m256 v)
{
  return _mm256_add_pd(acc, _mm256_add_pd(_mm256_cvtps_pd(_mm256_castps256_ps128(v)),
                                          _mm256_cvtps_pd(_mm256_extractf128_ps(v, 1))));
}

template<int EVFLAG, int GHOST_NEWTON>
void ForceLJ::compute_halfneigh_mixed(Atom &atom, const int* list, const int* start, const int* num)
{
  const int nlocal = atom.nlocal;
  const int nall = atom.nlocal + atom.nghost;
  const double* const x = atom.x;
  double* const f = atom.f;

  if(nall + 1 > mixed_cap) {
    free_mixed_arrays(xs, fs);
    mixed_cap = (int)((nall + 1) * 1.2) + 64;
    const size_t bytes = (size_t) mixed_cap * 4 * sizeof(float);
    xs = (float*) _mm_malloc(bytes, 64);
    fs = (float*) _mm_malloc(bytes, 64);
    advise_huge_pages(xs, bytes);
    advise_huge_pages(fs, bytes);
  }

  // copies locales des pointeurs : les écritures _mm256_storeu2_m128 passent
  // par un type « may_alias », qui obligerait sinon le compilateur à relire
  // this->xs, this->fs et les indices des voisins après chaque écriture
  float* const xsl = xs;
  float* const fsl = fs;

  // positions en simple précision (4e composante à 0), forces à zéro
  const __m128 zero4 = _mm_setzero_ps();

  // écritures non temporelles : avec 4 M d'atomes ces tableaux ne tiennent
  // pas dans le cache, inutile d'y lire d'abord chaque ligne avant de l'écrire
  for(int i = 0; i < nall; i++) {
    _mm_stream_ps(xsl + 4 * i, _mm_blend_ps(_mm256_cvtpd_ps(_mm256_load_pd(x + i * PAD)), zero4, 0x8));
    _mm_stream_ps(fsl + 4 * i, zero4);
  }
  _mm_sfence();

  // atome factice d'indice nall (voir neighbor.cpp) : hors de portée de tous,
  // mais assez proche pour que 1/r^2 et ses puissances restent des float normaux
  _mm_store_ps(xsl + 4 * nall, _mm_setr_ps(1.0e4f, 1.0e4f, 1.0e4f, 0.0f));
  _mm_store_ps(fsl + 4 * nall, zero4);

  const double sigma2_0 = cbrt(sigma6[0]);
  const __m256 cutsq = _mm256_set1_ps((float) cutforcesq[0]);
  const __m256 sig2 = _mm256_set1_ps((float) sigma2_0);
  const __m256 eps48s = _mm256_set1_ps((float)(48.0 * epsilon[0] / sigma2_0));
  const __m256 eps4 = _mm256_set1_ps((float)(4.0 * epsilon[0]));
  const __m256 one = _mm256_set1_ps(1.0f);
  const __m256 half = _mm256_set1_ps(0.5f);
  const __m256i vnlocal = _mm256_set1_epi32(nlocal);
  // ordre des voisins dans les voies après transposition : j0 j2 j4 j6 | j1 j3 j5 j7
  const __m256i lane_order = _mm256_setr_epi32(0, 2, 4, 6, 1, 3, 5, 7);

  __m256d v_energy = _mm256_setzero_pd();
  __m256d v_virial = _mm256_setzero_pd();
  // contrôle de l'hypothèse « voisins locaux d'indice > i » (voir plus bas)
  __m256i order_bad = _mm256_setzero_si256();

  for(int i = 0; i < nlocal; i++) {
    const int* const neighs = &list[start[i]];
    const int numneighs = num[i];
    const __m256 xi = _mm256_broadcast_ps((const __m128*)(xsl + 4 * i));
    const __m256i vi = _mm256_set1_epi32(i);

    __m256 fxi = _mm256_setzero_ps();
    __m256 fyi = _mm256_setzero_ps();
    __m256 fzi = _mm256_setzero_ps();

    // listes complétées à un multiple de 8 (NEIGH_PAD) avec l'atome factice
    for(int k = 0; k < numneighs; k += 8) {
      const int* const jj = neighs + k;
      // les 8 indices, lus avant toute écriture dans fsl
      const long j0 = jj[0], j1 = jj[1], j2 = jj[2], j3 = jj[3];
      const long j4 = jj[4], j5 = jj[5], j6 = jj[6], j7 = jj[7];
      order_bad = _mm256_or_si256(order_bad, _mm256_cmpgt_epi32(vi, _mm256_loadu_si256((const __m256i*) jj)));

      // préchargement des voisins à venir (listes rangées bout à bout) : un
      // voisin sur MIXED_PF_STEP, NEIGH_PREFETCH indices plus loin
      for(int q = 0; q < 8; q += MIXED_PF_STEP) {
        const long jp = neighs[k + NEIGH_PREFETCH + q];
        _mm_prefetch((const char*)(xsl + 4 * jp), _MM_HINT_T0);
        _mm_prefetch((const char*)(fsl + 4 * jp), _MM_HINT_T0);
      }

      float* const p0 = xsl + 4 * j0;
      float* const p1 = xsl + 4 * j1;
      float* const p2 = xsl + 4 * j2;
      float* const p3 = xsl + 4 * j3;
      float* const p4 = xsl + 4 * j4;
      float* const p5 = xsl + 4 * j5;
      float* const p6 = xsl + 4 * j6;
      float* const p7 = xsl + 4 * j7;

      // vecteurs i -> j, deux voisins par registre : (dx dy dz 0 | dx dy dz 0)
      const __m256 d0 = _mm256_sub_ps(xi, _mm256_loadu2_m128(p1, p0));   // j0 | j1
      const __m256 d1 = _mm256_sub_ps(xi, _mm256_loadu2_m128(p3, p2));   // j2 | j3
      const __m256 d2 = _mm256_sub_ps(xi, _mm256_loadu2_m128(p5, p4));   // j4 | j5
      const __m256 d3 = _mm256_sub_ps(xi, _mm256_loadu2_m128(p7, p6));   // j6 | j7

      // transposition à l'intérieur de chaque moitié
      const __m256 t0 = _mm256_unpacklo_ps(d0, d1);   // x0 x2 y0 y2 | x1 x3 y1 y3
      const __m256 t1 = _mm256_unpackhi_ps(d0, d1);   // z0 z2  .  . | z1 z3  .  .
      const __m256 t2 = _mm256_unpacklo_ps(d2, d3);   // x4 x6 y4 y6 | x5 x7 y5 y7
      const __m256 t3 = _mm256_unpackhi_ps(d2, d3);   // z4 z6  .  . | z5 z7  .  .
      const __m256 delx = _mm256_shuffle_ps(t0, t2, _MM_SHUFFLE(1, 0, 1, 0));   // x0 x2 x4 x6 | x1 x3 x5 x7
      const __m256 dely = _mm256_shuffle_ps(t0, t2, _MM_SHUFFLE(3, 2, 3, 2));
      const __m256 delz = _mm256_shuffle_ps(t1, t3, _MM_SHUFFLE(1, 0, 1, 0));
      const __m256 rsq = _mm256_fmadd_ps(delx, delx, _mm256_fmadd_ps(dely, dely, _mm256_mul_ps(delz, delz)));

      const __m256 in_cutoff = _mm256_cmp_ps(rsq, cutsq, _CMP_LT_OQ);
      const __m256 sr2s = _mm256_div_ps(sig2, rsq);
      const __m256 sr6 = _mm256_mul_ps(_mm256_mul_ps(sr2s, sr2s), sr2s);
      const __m256 force = _mm256_and_ps(in_cutoff,
                             _mm256_mul_ps(_mm256_mul_ps(sr6, _mm256_sub_ps(sr6, half)), _mm256_mul_ps(eps48s, sr2s)));

      fxi = _mm256_fmadd_ps(delx, force, fxi);
      fyi = _mm256_fmadd_ps(dely, force, fyi);
      fzi = _mm256_fmadd_ps(delz, force, fzi);

      __m256 force_j = force;
      __m256 local_j = one;

      if(!GHOST_NEWTON) {
        const __m256i vj = _mm256_permutevar8x32_epi32(_mm256_loadu_si256((const __m256i*) jj), lane_order);
        local_j = _mm256_castsi256_ps(_mm256_cmpgt_epi32(vnlocal, vj));
        force_j = _mm256_and_ps(force, local_j);
      }

      // f[j] -= (vecteur i -> j) * force, deux voisins à la fois ; la force
      // du voisin j(2k) est la voie k de la moitié basse, celle de j(2k+1)
      // la voie k de la moitié haute : vpermilps la recopie dans chaque moitié
      {
        float* const fa = fsl + 4 * j0;
        float* const fb = fsl + 4 * j1;
        _mm256_storeu2_m128(fb, fa, _mm256_fnmadd_ps(d0, _mm256_permute_ps(force_j, 0x00), _mm256_loadu2_m128(fb, fa)));
      }
      {
        float* const fa = fsl + 4 * j2;
        float* const fb = fsl + 4 * j3;
        _mm256_storeu2_m128(fb, fa, _mm256_fnmadd_ps(d1, _mm256_permute_ps(force_j, 0x55), _mm256_loadu2_m128(fb, fa)));
      }
      {
        float* const fa = fsl + 4 * j4;
        float* const fb = fsl + 4 * j5;
        _mm256_storeu2_m128(fb, fa, _mm256_fnmadd_ps(d2, _mm256_permute_ps(force_j, 0xaa), _mm256_loadu2_m128(fb, fa)));
      }
      {
        float* const fa = fsl + 4 * j6;
        float* const fb = fsl + 4 * j7;
        _mm256_storeu2_m128(fb, fa, _mm256_fnmadd_ps(d3, _mm256_permute_ps(force_j, 0xff), _mm256_loadu2_m128(fb, fa)));
      }

      if(EVFLAG) {
        __m256 energy = _mm256_and_ps(in_cutoff, _mm256_mul_ps(_mm256_mul_ps(eps4, sr6), _mm256_sub_ps(sr6, one)));
        __m256 vir = _mm256_mul_ps(rsq, force);

        if(!GHOST_NEWTON) {
          const __m256 scale = _mm256_blendv_ps(half, one, local_j);
          energy = _mm256_mul_ps(energy, scale);
          vir = _mm256_mul_ps(vir, scale);
        }

        v_energy = add_ps_to_pd(v_energy, energy);
        v_virial = add_ps_to_pd(v_virial, vir);
      }
    }

    // demi-listes : un atome local j n'est voisin que d'atomes i < j, donc
    // une fois i traité, sa force est complète ; elle est recopiée en double
    // tout de suite (écriture non temporelle), sans repasser sur fs
    // (les atomes sont rangés par case à chaque construction, et le demi-
    // stencil ne contient que des cases d'indice supérieur ; order_bad le
    // vérifie : sinon, toutes les forces sont recopiées de nouveau plus bas)
    const __m128 fi_total = _mm_add_ps(_mm_load_ps(fsl + 4 * i), hsum3_ps(fxi, fyi, fzi));
    _mm_store_ps(fsl + 4 * i, fi_total);
    _mm256_stream_pd(f + i * PAD, _mm256_cvtps_pd(fi_total));
  }

  _mm_sfence();

  // forces des fantômes (et de l'atome factice : f a nall + 1 atomes) ; tous
  // les atomes si une liste contenait un voisin local d'indice inférieur
  const int first_copy = _mm256_testz_si256(order_bad, order_bad) ? nlocal : 0;

  for(int i = first_copy; i <= nall; i++)
    _mm256_store_pd(f + i * PAD, _mm256_cvtps_pd(_mm_load_ps(fsl + 4 * i)));

  eng_vdwl += hsum256(v_energy);
  virial += hsum256(v_virial);
}
#endif
#endif

//optimised version of compute
//  -MPI + OpenMP (atomics for fj update)
//  -use temporary variable for summing up fi
//  -enables vectorization by:
//    -getting rid of 2d pointers
//    -use pragma simd to force vectorization of inner loop (not currently supported due to OpenMP atomics
template<int EVFLAG, int GHOST_NEWTON>
void ForceLJ::compute_halfneigh_threaded(Atom &atom, Neighbor &neighbor, int me)
{
  MMD_float t_eng_vdwl = 0;
  MMD_float t_virial = 0;

  const int nlocal = atom.nlocal;
  const int nall = atom.nlocal + atom.nghost;
  const MMD_float* const x = atom.x;
  MMD_float* const f = atom.f;
  const int* const type = atom.type;

  #pragma omp barrier
  // clear force on own and ghost atoms

  OMPFORSCHEDULE
  for(int i = 0; i < nall; i++) {
    f[i * PAD + 0] = 0.0;
    f[i * PAD + 1] = 0.0;
    f[i * PAD + 2] = 0.0;
  }

  // loop over all neighbors of my atoms
  // store force on both atoms i and j

  OMPFORSCHEDULE
  for(int i = 0; i < nlocal; i++) {
    const int* const neighs = &neighbor.neighbors[neighbor.neighstart[i]];
    const int numneighs = neighbor.numneigh[i];
    const MMD_float xtmp = x[i * PAD + 0];
    const MMD_float ytmp = x[i * PAD + 1];
    const MMD_float ztmp = x[i * PAD + 2];
    const int type_i = type[i];
    MMD_float fix = 0.0;
    MMD_float fiy = 0.0;
    MMD_float fiz = 0.0;

    for(int k = 0; k < numneighs; k++) {
      const int j = neighs[k];
      const MMD_float delx = xtmp - x[j * PAD + 0];
      const MMD_float dely = ytmp - x[j * PAD + 1];
      const MMD_float delz = ztmp - x[j * PAD + 2];
      const int type_j = type[j];
      const MMD_float rsq = delx * delx + dely * dely + delz * delz;
      const int type_ij = type_i*ntypes+type_j;

      if(rsq < cutforcesq[type_ij]) {
        const MMD_float sr2 = 1.0 / rsq;
        const MMD_float sr6 = sr2 * sr2 * sr2 * sigma6[type_ij];
        const MMD_float force = 48.0 * sr6 * (sr6 - 0.5) * sr2 * epsilon[type_ij];

        fix += delx * force;
        fiy += dely * force;
        fiz += delz * force;

        if(GHOST_NEWTON || j < nlocal) {
          #pragma omp atomic
          f[j * PAD + 0] -= delx * force;
          #pragma omp atomic
          f[j * PAD + 1] -= dely * force;
          #pragma omp atomic
          f[j * PAD + 2] -= delz * force;
        }

        if(EVFLAG) {
          const MMD_float scale = (GHOST_NEWTON || j < nlocal) ? 1.0 : 0.5;
          t_eng_vdwl += scale * (4.0 * sr6 * (sr6 - 1.0)) * epsilon[type_ij];
          t_virial += scale * (delx * delx + dely * dely + delz * delz) * force;
        }
      }
    }

    #pragma omp atomic
    f[i * PAD + 0] += fix;
    #pragma omp atomic
    f[i * PAD + 1] += fiy;
    #pragma omp atomic
    f[i * PAD + 2] += fiz;
  }

  #pragma omp atomic
  eng_vdwl += t_eng_vdwl;
  #pragma omp atomic
  virial += t_virial;

  #pragma omp barrier
}

//optimised version of compute
//  -MPI + OpenMP (using full neighborlists)
//  -gets rid of fj update (read/write to memory)
//  -use temporary variable for summing up fi
//  -boucle interne vectorisée et sans branchement ("#pragma omp simd") et
//     paramètres uniformes sortis de la boucle, comme dans compute_halfneigh
template<int EVFLAG, int UNIFORM>
void ForceLJ::compute_fullneigh(Atom &atom, Neighbor &neighbor, int me)
{
  MMD_float t_eng_vdwl = 0;
  MMD_float t_virial = 0;

  const int nlocal = atom.nlocal;
  const MMD_float* const x = atom.x;
  MMD_float* const f = atom.f;
  const int* const type = atom.type;

  // paramètres de la paire de types (0,0), valables pour toutes si UNIFORM
  const MMD_float cutforcesq0 = cutforcesq[0];
  const MMD_float sigma6_0 = sigma6[0];
  const MMD_float epsilon0 = epsilon[0];

  #pragma omp barrier
  // clear force on own and ghost atoms

  OMPFORSCHEDULE
  for(int i = 0; i < nlocal; i++) {
    f[i * PAD + 0] = 0.0;
    f[i * PAD + 1] = 0.0;
    f[i * PAD + 2] = 0.0;
  }

  // loop over all neighbors of my atoms
  // store force on atom i

  OMPFORSCHEDULE
  for(int i = 0; i < nlocal; i++) {
    const int* const neighs = &neighbor.neighbors[neighbor.neighstart[i]];
    const int numneighs = neighbor.numneigh[i];
    const MMD_float xtmp = x[i * PAD + 0];
    const MMD_float ytmp = x[i * PAD + 1];
    const MMD_float ztmp = x[i * PAD + 2];
    const int type_i = type[i];
    MMD_float fix = 0;
    MMD_float fiy = 0;
    MMD_float fiz = 0;

    #pragma omp simd reduction(+: fix,fiy,fiz,t_eng_vdwl,t_virial)
    for(int k = 0; k < numneighs; k++) {
      const int j = neighs[k];
      const MMD_float delx = xtmp - x[j * PAD + 0];
      const MMD_float dely = ytmp - x[j * PAD + 1];
      const MMD_float delz = ztmp - x[j * PAD + 2];
      const MMD_float rsq = delx * delx + dely * dely + delz * delz;

      const int type_ij = UNIFORM ? 0 : type_i * ntypes + type[j];
      const MMD_float cutsq_ij = UNIFORM ? cutforcesq0 : cutforcesq[type_ij];
      const MMD_float sigma6_ij = UNIFORM ? sigma6_0 : sigma6[type_ij];
      const MMD_float epsilon_ij = UNIFORM ? epsilon0 : epsilon[type_ij];

      const bool in_cutoff = rsq < cutsq_ij;
      const MMD_float sr2 = 1.0 / rsq;
      const MMD_float sr6 = sr2 * sr2 * sr2 * sigma6_ij;
      const MMD_float force = in_cutoff ? 48.0 * sr6 * (sr6 - 0.5) * sr2 * epsilon_ij : 0.0;

      fix += delx * force;
      fiy += dely * force;
      fiz += delz * force;

      if(EVFLAG) {
        t_eng_vdwl += in_cutoff ? sr6 * (sr6 - 1.0) * epsilon_ij : 0.0;
        t_virial += rsq * force;
      }
    }

    f[i * PAD + 0] += fix;
    f[i * PAD + 1] += fiy;
    f[i * PAD + 2] += fiz;

  }

  t_eng_vdwl *= 4.0;
  t_virial *= 0.5;

  #pragma omp atomic
  eng_vdwl += t_eng_vdwl;
  #pragma omp atomic
  virial += t_virial;
  #pragma omp barrier
}
