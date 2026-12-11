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
#include "stdlib.h"
#include <vector>
#include <climits>

#include "neighbor.h"
#include "openmp.h"

// Test de distance vectorisé (append_range) : seulement si le compilateur
// vise un processeur qui a AVX2, en double précision. Sinon, version portable.
#if defined(__AVX2__) && PRECISION == 2
#include <immintrin.h>
#define NEIGHBOR_AVX2
#endif

#define FACTOR 0.999
// marge des tableaux bin_atom, bin_x, bin_y, bin_z (lecture par paquets de 8)
#define BIN_MARGIN 8
#define SMALL 1.0e-6

// Coordonnée de l'atome factice qui complète les listes de voisins (voir
// neighbor.h). Assez grande pour que l'atome soit hors de portée de tout le
// monde, assez petite pour que 1/r^2 et ses puissances restent des nombres
// normaux (pas de dénormalisés, qui ralentiraient le calcul).
#define DUMMY_COORD 1.0e15

#ifdef NEIGHBOR_AVX2
namespace {
// compress8.idx[m] : positions (0 à 7) des bits à 1 de m, dans l'ordre, puis
// des zéros ; sert à tasser en tête, avec vpermd, les indices retenus parmi 8
// candidats (les positions restantes sont sans importance).
struct Compress8 {
  alignas(32) int idx[256][8];
  Compress8()
  {
    for(int m = 0; m < 256; m++) {
      int k = 0;

      for(int b = 0; b < 8; b++)
        if(m & (1 << b)) idx[m][k++] = b;

      while(k < 8) idx[m][k++] = 0;
    }
  }
};
const Compress8 compress8;
}
#endif

Neighbor::Neighbor(int ntypes_)
{
  ncalls = 0;
  ntypes = ntypes_;
  max_totalneigh = 0;
  numneigh = NULL;
  neighstart = NULL;
  neighbors = NULL;
  maxneighs = 100;
  nmax = 0;
  bincount = NULL;
  bins = NULL;
  atoms_per_bin = 8;
  stencil = NULL;
  nrows = 0;
  row_first = NULL;
  row_last = NULL;
  self_bin_rule = 0;
  bin_start = NULL;
  bin_atom = NULL;
  bin_x = NULL;
  bin_y = NULL;
  bin_z = NULL;
  bin_nmax = 0;
  threads = NULL;
  halfneigh = 0;
  ghost_newton = 1;
  cutneighsq = new MMD_float[ntypes*ntypes];
}

Neighbor::~Neighbor()
{
#ifdef ALIGNMALLOC
  if(numneigh) _mm_free(numneigh);
  if(neighbors) _mm_free(neighbors);
#else 
  if(numneigh) free(numneigh);
  if(neighbors) free(neighbors);
#endif
  free(neighstart);
  
  if(bincount) free(bincount);

  if(bins) free(bins);

  free(row_first);
  free(row_last);
  free(bin_start);
  free(bin_atom);
  free(bin_x);
  free(bin_y);
  free(bin_z);
}

/* Règles de sélection d'un candidat j pour l'atome i, en plus du test de
   distance (elles reproduisent celles du code d'origine) :
   RULE_ALL       : tout candidat (cases du demi-stencil, demi-listes avec
                    3e loi de Newton sur les fantômes)
   RULE_GREATER   : seulement j > i (demi-listes sans Newton sur les fantômes :
                    chaque paire locale une fois, les fantômes toujours)
   RULE_NOT_SELF  : tout candidat sauf i lui-même (listes complètes) */
enum {RULE_ALL, RULE_GREATER, RULE_NOT_SELF};

/* Ajoute à la liste neighptr (qui contient déjà n voisins) les atomes des
   emplacements first à last-1 de la copie rangée par case qui sont à moins
   du rayon de voisinage de l'atome i, et renvoie le nouveau nombre de voisins.

   Il n'y a aucun branchement dépendant du test de distance : ce test réussit
   pour un candidat sur sept environ, sans régularité, et compilé en saut il
   était mal prédit pour un candidat sur cinq (mesure perf).
   - version AVX2 : 4 candidats à la fois ; les 4 bits du résultat choisissent
     dans une table la permutation qui tasse les indices retenus en tête, on
     écrit toujours 4 indices et on avance du nombre de bits à 1 ;
   - version portable : on écrit toujours l'indice et on avance de 0 ou 1. */
template<int RULE>
inline int Neighbor::append_range(int i, int n, int* neighptr, int first, int last,
                                  MMD_float xtmp, MMD_float ytmp, MMD_float ztmp) const
{
  const MMD_float cutsq = cutneighsq[0];   // même valeur pour toutes les paires de types (voir setup)

#ifdef NEIGHBOR_AVX2
  // 8 candidats à la fois. Copies locales des pointeurs : les écritures par
  // _mm256_storeu_si256 peuvent, pour le compilateur, modifier n'importe quel
  // objet (type « may_alias »), ce qui l'obligeait à relire bin_x, bin_y,
  // bin_z, bin_atom après chaque écriture.
  const MMD_float* const bx = bin_x;
  const MMD_float* const by = bin_y;
  const MMD_float* const bz = bin_z;
  const int* const ba = bin_atom;
  // valid[r] : bits des candidats qui existent quand il en reste r (8 = 8 ou plus)
  static const int valid[9] = {0, 1, 3, 7, 15, 31, 63, 127, 255};

  const __m256d vx = _mm256_set1_pd(xtmp);
  const __m256d vy = _mm256_set1_pd(ytmp);
  const __m256d vz = _mm256_set1_pd(ztmp);
  const __m256d vcutsq = _mm256_set1_pd(cutsq);
  const __m256i vi = _mm256_set1_epi32(i);

  for(int s = first; s < last; s += 8) {
    const __m256d dx0 = _mm256_sub_pd(vx, _mm256_loadu_pd(bx + s));
    const __m256d dy0 = _mm256_sub_pd(vy, _mm256_loadu_pd(by + s));
    const __m256d dz0 = _mm256_sub_pd(vz, _mm256_loadu_pd(bz + s));
    const __m256d dx1 = _mm256_sub_pd(vx, _mm256_loadu_pd(bx + s + 4));
    const __m256d dy1 = _mm256_sub_pd(vy, _mm256_loadu_pd(by + s + 4));
    const __m256d dz1 = _mm256_sub_pd(vz, _mm256_loadu_pd(bz + s + 4));
    const __m256d rsq0 = _mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(dx0, dx0), _mm256_mul_pd(dy0, dy0)),
                                       _mm256_mul_pd(dz0, dz0));
    const __m256d rsq1 = _mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(dx1, dx1), _mm256_mul_pd(dy1, dy1)),
                                       _mm256_mul_pd(dz1, dz1));
    const __m256i vj = _mm256_loadu_si256((const __m256i*)(ba + s));

    // un bit par candidat : assez proche, existant, et admis par la règle
    int keep = _mm256_movemask_pd(_mm256_cmp_pd(rsq0, vcutsq, _CMP_LE_OQ))
             | (_mm256_movemask_pd(_mm256_cmp_pd(rsq1, vcutsq, _CMP_LE_OQ)) << 4);
    const int remaining = last - s;
    keep &= valid[remaining < 8 ? remaining : 8];

    if(RULE == RULE_GREATER) keep &= _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpgt_epi32(vj, vi)));

    if(RULE == RULE_NOT_SELF) keep &= ~_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(vj, vi)));

    // tasse en tête les indices retenus (permutation lue dans compress8) ;
    // on écrit toujours 8 entiers et on avance du nombre de bits à 1
    _mm256_storeu_si256((__m256i*)(neighptr + n),
                        _mm256_permutevar8x32_epi32(vj, _mm256_load_si256((const __m256i*) compress8.idx[keep])));
    n += __builtin_popcount(keep);
  }

#else

  for(int s = first; s < last; s++) {
    const MMD_float delx = xtmp - bin_x[s];
    const MMD_float dely = ytmp - bin_y[s];
    const MMD_float delz = ztmp - bin_z[s];
    const MMD_float rsq = delx * delx + dely * dely + delz * delz;
    const int j = bin_atom[s];
    int keep = rsq <= cutsq;

    if(RULE == RULE_GREATER) keep &= j > i;

    if(RULE == RULE_NOT_SELF) keep &= j != i;

    neighptr[n] = j;
    n += keep;
  }

#endif
  return n;
}

#ifdef NEIGHBOR_AVX2
/* Même test que append_range, mais sur une suite de paquets de 8 candidats
   préparée une fois pour toute la case de l'atome i : chunk_start[c] est le
   premier emplacement du paquet c, chunk_valid[c] les bits des candidats qui
   existent (le dernier paquet d'une rangée peut en avoir moins de 8). Toutes
   les rangées du stencil sont ainsi parcourues par une seule boucle, dont le
   nombre de tours est le même pour tous les atomes d'une case : la fin de
   chaque rangée n'est plus un saut mal prédit. */
template<int RULE>
inline int Neighbor::append_chunks(int i, int n, int* neighptr, const int* chunk_start, const int* chunk_valid,
                                   int nchunks, MMD_float xtmp, MMD_float ytmp, MMD_float ztmp) const
{
  const MMD_float* const bx = bin_x;
  const MMD_float* const by = bin_y;
  const MMD_float* const bz = bin_z;
  const int* const ba = bin_atom;

  const __m256d vx = _mm256_set1_pd(xtmp);
  const __m256d vy = _mm256_set1_pd(ytmp);
  const __m256d vz = _mm256_set1_pd(ztmp);
  const __m256d vcutsq = _mm256_set1_pd(cutneighsq[0]);
  const __m256i vi = _mm256_set1_epi32(i);

  for(int c = 0; c < nchunks; c++) {
    const int s = chunk_start[c];
    const __m256d dx0 = _mm256_sub_pd(vx, _mm256_loadu_pd(bx + s));
    const __m256d dy0 = _mm256_sub_pd(vy, _mm256_loadu_pd(by + s));
    const __m256d dz0 = _mm256_sub_pd(vz, _mm256_loadu_pd(bz + s));
    const __m256d dx1 = _mm256_sub_pd(vx, _mm256_loadu_pd(bx + s + 4));
    const __m256d dy1 = _mm256_sub_pd(vy, _mm256_loadu_pd(by + s + 4));
    const __m256d dz1 = _mm256_sub_pd(vz, _mm256_loadu_pd(bz + s + 4));
    const __m256d rsq0 = _mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(dx0, dx0), _mm256_mul_pd(dy0, dy0)),
                                       _mm256_mul_pd(dz0, dz0));
    const __m256d rsq1 = _mm256_add_pd(_mm256_add_pd(_mm256_mul_pd(dx1, dx1), _mm256_mul_pd(dy1, dy1)),
                                       _mm256_mul_pd(dz1, dz1));
    const __m256i vj = _mm256_loadu_si256((const __m256i*)(ba + s));

    int keep = (_mm256_movemask_pd(_mm256_cmp_pd(rsq0, vcutsq, _CMP_LE_OQ))
             | (_mm256_movemask_pd(_mm256_cmp_pd(rsq1, vcutsq, _CMP_LE_OQ)) << 4)) & chunk_valid[c];

    if(RULE == RULE_GREATER) keep &= _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpgt_epi32(vj, vi)));

    if(RULE == RULE_NOT_SELF) keep &= ~_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(vj, vi)));

    _mm256_storeu_si256((__m256i*)(neighptr + n),
                        _mm256_permutevar8x32_epi32(vj, _mm256_load_si256((const __m256i*) compress8.idx[keep])));
    n += __builtin_popcount(keep);
  }

  return n;
}
#endif

/* Range les atomes (locaux et fantômes) case par case, à partir du
   classement fait par binatoms : positions recopiées dans bin_x/y/z, indices
   d'origine dans bin_atom, début de chaque case dans bin_start. */
void Neighbor::sort_into_bins(Atom &atom)
{
  const int nall = atom.nlocal + atom.nghost;
  const MMD_float* const x = atom.x;

  // appelée par tous les threads : réallocation et somme cumulée par le
  // maître, copie partagée (voir plus bas)
  #pragma omp master
  {
  if(nall > bin_nmax) {
    bin_nmax = nall;
    free(bin_atom);
    free(bin_x);
    free(bin_y);
    free(bin_z);
    // BIN_MARGIN emplacements de marge : append_range lit par paquets de 8
    bin_atom = (int*) malloc((bin_nmax + BIN_MARGIN) * sizeof(int));
    bin_x = (MMD_float*) malloc((bin_nmax + BIN_MARGIN) * sizeof(MMD_float));
    bin_y = (MMD_float*) malloc((bin_nmax + BIN_MARGIN) * sizeof(MMD_float));
    bin_z = (MMD_float*) malloc((bin_nmax + BIN_MARGIN) * sizeof(MMD_float));
    advise_huge_pages(bin_atom, (bin_nmax + BIN_MARGIN) * sizeof(int));
    advise_huge_pages(bin_x, (bin_nmax + BIN_MARGIN) * sizeof(MMD_float));
    advise_huge_pages(bin_y, (bin_nmax + BIN_MARGIN) * sizeof(MMD_float));
    advise_huge_pages(bin_z, (bin_nmax + BIN_MARGIN) * sizeof(MMD_float));
  }

  // début de chaque case (somme cumulée des effectifs), puis copie case par
  // case, répartie entre les threads
  int s = 0;

  for(int b = 0; b < mbins; b++) {
    bin_start[b] = s;
    s += bincount[b];
  }

  bin_start[mbins] = s;

  // marge : valeurs définies, jamais retenues (bits "valid" à 0)
  for(int m = s; m < s + BIN_MARGIN; m++) {
    bin_atom[m] = 0;
    bin_x[m] = bin_y[m] = bin_z[m] = 0.0;
  }
  }

  #pragma omp barrier
  #pragma omp for schedule(static)
  for(int b = 0; b < mbins; b++) {
    const int* const loc_bin = &bins[b * atoms_per_bin];
    const int start = bin_start[b];

    for(int m = 0; m < bincount[b]; m++) {
      const int j = loc_bin[m];
      bin_atom[start + m] = j;
      bin_x[start + m] = x[j * PAD + 0];
      bin_y[start + m] = x[j * PAD + 1];
      bin_z[start + m] = x[j * PAD + 2];
    }
  }
}

/* binned neighbor list construction with full Newton's 3rd law
   every pair stored exactly once by some processor
   each owned atom i checks its own bin and other bins in Newton stencil */

void Neighbor::build(Atom &atom)
{
  ncalls++;
  const int nlocal = atom.nlocal;
  const int nall = atom.nlocal + atom.nghost;
  /* extend atom arrays if necessary */

  #pragma omp master

  if(nall > nmax) {
    nmax = nall;
    free(neighstart);
    neighstart = (int*) malloc(nmax * sizeof(int));
    // NEIGH_MARGIN entiers de marge après la fin utile (voir neighbor.h)
    const size_t neighbors_bytes = ((size_t) nmax * maxneighs + NEIGH_MARGIN) * sizeof(int);
#ifdef ALIGNMALLOC
    if(numneigh) _mm_free(numneigh);
    numneigh = (int*) _mm_malloc(nmax * sizeof(int) + ALIGNMALLOC, ALIGNMALLOC);
    if(neighbors) _mm_free(neighbors);	
    neighbors = (int*) _mm_malloc(neighbors_bytes + ALIGNMALLOC, ALIGNMALLOC);
#else

    if(numneigh) free(numneigh);

    if(neighbors) free(neighbors);

    numneigh = (int*) malloc(nmax * sizeof(int));
    neighbors = (int*) malloc(neighbors_bytes);
#endif
    advise_huge_pages(neighbors, neighbors_bytes);
  }

  #pragma omp barrier
  /* bin local & ghost atoms */

  binatoms(atom);
  count = 0;

  sort_into_bins(atom);

  #pragma omp barrier

  /* atome factice d'indice nall : il n'est dans aucune case, il sert
     seulement à compléter les listes (voir plus bas). Les tableaux d'atomes
     sont alloués avec une marge de 1024 éléments, l'indice nall existe donc
     toujours. */
  #pragma omp master
  {
    atom.x[nall * PAD + 0] = DUMMY_COORD;
    atom.x[nall * PAD + 1] = DUMMY_COORD;
    atom.x[nall * PAD + 2] = DUMMY_COORD;
  }

  /* loop over each atom, storing neighbors */

  const MMD_float* const x = atom.x;

  resize = 1;
  #pragma omp barrier

  while(resize) {
    #pragma omp barrier
    #pragma omp master
    {
      resize = 0;
      new_maxneighs = maxneighs;
    }
    #pragma omp barrier

    /* Les listes sont rangées bout à bout dans neighbors[] : le début de
       celle de i dépend de la longueur des précédentes. Chaque thread traite
       une tranche contiguë d'atomes [lo, hi) et range leurs listes bout à
       bout dans la zone neighbors[lo * maxneighs] à neighbors[hi * maxneighs].
       À un thread : lo = 0, rien ne change.
       Pour que les zones de deux threads ne se chevauchent pas, aucune
       écriture ne doit dépasser maxneighs emplacements par atome. Or
       append_chunks écrit toujours 8 entiers à partir de neighptr + n : un
       atome qui finit avec n voisins écrit jusqu'à neighptr[n + 7]. On exige
       donc n + NEIGH_WRITE_AHEAD <= maxneighs pour chaque atome, sinon tout
       est refait avec un tableau plus grand (correctif de v13 : avant, une
       tranche d'atomes à 97-99 voisins pour maxneighs = 100 écrasait en
       silence le début de la zone du thread suivant). */
    {
    const int nthreads = omp_get_num_threads();
    const int tid = omp_get_thread_num();
    const int lo = (int)((long) nlocal * tid / nthreads);
    const int hi = (int)((long) nlocal * (tid + 1) / nthreads);

    if((long) hi * maxneighs + NEIGH_MARGIN > (long) INT_MAX) {
      // neighstart[] est en int : au-delà, les débuts de liste débordent
      fprintf(stderr, "Neighbor::build : trop d'atomes par processus (%d) pour %d voisins par atome\n",
              nlocal, maxneighs);
      exit(1);
    }

    const int region = lo * maxneighs;
    int offset = region;
    int my_resize = 0, my_maxneighs = maxneighs;
#ifdef NEIGHBOR_AVX2
    std::vector<int> chunk_start(256), chunk_valid(256);
    int chunk_bin = -1, nchunks = 0;
#endif

    for(int i = lo; i < hi; i++) {
      int* neighptr = &neighbors[offset];
      neighstart[i] = offset;

      int n = 0;

      const MMD_float xtmp = x[i * PAD + 0];
      const MMD_float ytmp = x[i * PAD + 1];
      const MMD_float ztmp = x[i * PAD + 2];

      const int ibin = coord2bin(xtmp, ytmp, ztmp);

      /* case de l'atome i, demi-listes avec 3e loi de Newton sur les
         fantômes : même règle que le code d'origine pour ne garder chaque
         paire qu'une fois (on écarte i lui-même, les atomes d'indice
         inférieur, et les fantômes placés "avant" i dans l'ordre z, y, x) */
      if(self_bin_rule) {
        for(int s = bin_start[ibin]; s < bin_start[ibin + 1]; s++) {
          const int j = bin_atom[s];
          const MMD_float xj = bin_x[s], yj = bin_y[s], zj = bin_z[s];
          const int skip = (j <= i) | ((j >= nlocal) &
                           ((zj < ztmp) | ((zj == ztmp) & (yj < ytmp)) | ((zj == ztmp) & (yj == ytmp) & (xj < xtmp))));
          const MMD_float delx = xtmp - xj;
          const MMD_float dely = ytmp - yj;
          const MMD_float delz = ztmp - zj;
          const MMD_float rsq = delx * delx + dely * dely + delz * delz;
          neighptr[n] = j;
          n += (rsq <= cutneighsq[0]) & !skip;
        }
      }

      /* autres cases du stencil, rangée par rangée : les cases d'une rangée
         se suivent, leurs atomes forment un seul intervalle d'emplacements */
#ifdef NEIGHBOR_AVX2
      /* découpage des rangées en paquets de 8, refait seulement quand on
         change de case (les atomes locaux sont triés par case : en moyenne
         une fois pour 2 ou 3 atomes) */
      if(ibin != chunk_bin) {
        chunk_bin = ibin;
        nchunks = 0;

        for(int r = 0; r < nrows; r++) {
          const int first = bin_start[ibin + row_first[r]];
          const int last = bin_start[ibin + row_last[r] + 1];

          for(int s = first; s < last; s += 8) {
            if(nchunks == (int) chunk_start.size()) {
              chunk_start.resize(2 * nchunks + 64);
              chunk_valid.resize(2 * nchunks + 64);
            }

            chunk_start[nchunks] = s;
            chunk_valid[nchunks] = last - s >= 8 ? 255 : (1 << (last - s)) - 1;
            nchunks++;
          }
        }
      }

      if(self_bin_rule)   n = append_chunks<RULE_ALL>(i, n, neighptr, chunk_start.data(), chunk_valid.data(), nchunks, xtmp, ytmp, ztmp);
      else if(halfneigh)  n = append_chunks<RULE_GREATER>(i, n, neighptr, chunk_start.data(), chunk_valid.data(), nchunks, xtmp, ytmp, ztmp);
      else                n = append_chunks<RULE_NOT_SELF>(i, n, neighptr, chunk_start.data(), chunk_valid.data(), nchunks, xtmp, ytmp, ztmp);
#else
      for(int r = 0; r < nrows; r++) {
        const int first = bin_start[ibin + row_first[r]];
        const int last = bin_start[ibin + row_last[r] + 1];

        if(self_bin_rule)                 n = append_range<RULE_ALL>(i, n, neighptr, first, last, xtmp, ytmp, ztmp);
        else if(halfneigh)                n = append_range<RULE_GREATER>(i, n, neighptr, first, last, xtmp, ytmp, ztmp);
        else                              n = append_range<RULE_NOT_SELF>(i, n, neighptr, first, last, xtmp, ytmp, ztmp);
      }
#endif

      numneigh[i] = n;

      /* complète la liste jusqu'au multiple de 4 suivant avec l'atome
         factice : un noyau de force vectorisé peut la parcourir par paquets
         de 4 sans traiter de reliquat. numneigh[i] reste le vrai nombre de
         voisins. La liste suivante commence juste après. */
      const int npad = (n + NEIGH_PAD - 1) & ~(NEIGH_PAD - 1);

      for(int p = n; p < npad; p++) neighptr[p] = nall;

      offset += npad;

      /* neighbors[] est dimensionné pour maxneighs voisins par atome, en
         comptant les écritures en avance de append_chunks (voir plus haut) :
         sinon, tout sera refait avec un tableau plus grand. D'ici là on
         continue seulement pour connaître le plus grand nombre de voisins,
         en réécrivant au début de la zone du thread. */
      if(n + NEIGH_WRITE_AHEAD > maxneighs) {
        my_resize = 1;

        if(n + NEIGH_WRITE_AHEAD > my_maxneighs) my_maxneighs = n + NEIGH_WRITE_AHEAD;
      }

      if(my_resize) offset = region;
    }

    if(my_resize) {
      #pragma omp critical
      {
        resize = 1;

        if(my_maxneighs > new_maxneighs) new_maxneighs = my_maxneighs;
      }
    }
    }

    #pragma omp barrier

    if(resize) {
      #pragma omp master
      {
        maxneighs = (static_cast<int>(new_maxneighs * 1.2) + 3) & ~3;   // reste un multiple de 4
        const size_t neighbors_bytes = ((size_t) nmax * maxneighs + NEIGH_MARGIN) * sizeof(int);
#ifdef ALIGNMALLOC
  		_mm_free(neighbors);
  		neighbors = (int*) _mm_malloc(neighbors_bytes + ALIGNMALLOC, ALIGNMALLOC);
#else
  		free(neighbors);
        neighbors = (int*) malloc(neighbors_bytes);
#endif
        advise_huge_pages(neighbors, neighbors_bytes);
      }
      #pragma omp barrier
    }
  }

  #pragma omp barrier

}

void Neighbor::binatoms(Atom &atom, int count)
{
  const int nlocal = atom.nlocal;
  const int nall = count<0?atom.nlocal + atom.nghost:count;
  const MMD_float* const x = atom.x;

  xprd = atom.box.xprd;
  yprd = atom.box.yprd;
  zprd = atom.box.zprd;

  resize = 1;

  #pragma omp barrier

  while(resize > 0) {
    #pragma omp barrier
    resize = 0;
    #pragma omp barrier
    #pragma omp for schedule(static)
    for(int i = 0; i < mbins; i++) bincount[i] = 0;


    OMPFORSCHEDULE
    for(int i = 0; i < nall; i++) {
      const int ibin = coord2bin(x[i * PAD + 0], x[i * PAD + 1], x[i * PAD + 2]);

      if(bincount[ibin] < atoms_per_bin) {
        int ac;
#ifdef OpenMP31
        #pragma omp atomic capture
        ac = bincount[ibin]++;
#else
        ac = __sync_fetch_and_add(bincount + ibin, 1);
#endif
        bins[ibin * atoms_per_bin + ac] = i;
      } else resize = 1;
    }

    // #pragma omp barrier

    #pragma omp master

    if(resize) {
      free(bins);
      atoms_per_bin *= 2;
      bins = (int*) malloc(mbins * atoms_per_bin * sizeof(int));
    }

    // #pragma omp barrier
  }

  #pragma omp barrier

}

/* convert xyz atom coords into local bin #
   take special care to insure ghost atoms with
   coord >= prd or coord < 0.0 are put in correct bins */

inline int Neighbor::coord2bin(MMD_float x, MMD_float y, MMD_float z)
{
  int ix, iy, iz;

  if(x >= xprd)
    ix = (int)((x - xprd) * bininvx) + nbinx - mbinxlo;
  else if(x >= 0.0)
    ix = (int)(x * bininvx) - mbinxlo;
  else
    ix = (int)(x * bininvx) - mbinxlo - 1;

  if(y >= yprd)
    iy = (int)((y - yprd) * bininvy) + nbiny - mbinylo;
  else if(y >= 0.0)
    iy = (int)(y * bininvy) - mbinylo;
  else
    iy = (int)(y * bininvy) - mbinylo - 1;

  if(z >= zprd)
    iz = (int)((z - zprd) * bininvz) + nbinz - mbinzlo;
  else if(z >= 0.0)
    iz = (int)(z * bininvz) - mbinzlo;
  else
    iz = (int)(z * bininvz) - mbinzlo - 1;

  return (iz * mbiny * mbinx + iy * mbinx + ix + 1);
}


/*
setup neighbor binning parameters
bin numbering is global: 0 = 0.0 to binsize
                         1 = binsize to 2*binsize
                         nbin-1 = prd-binsize to binsize
                         nbin = prd to prd+binsize
                         -1 = -binsize to 0.0
coord = lowest and highest values of ghost atom coords I will have
        add in "small" for round-off safety
mbinlo = lowest global bin any of my ghost atoms could fall into
mbinhi = highest global bin any of my ghost atoms could fall into
mbin = number of bins I need in a dimension
stencil() = bin offsets in 1-d sense for stencil of surrounding bins
*/

int Neighbor::setup(Atom &atom)
{
  int i, j, k, nmax;
  MMD_float coord;
  int mbinxhi, mbinyhi, mbinzhi;
  int nextx, nexty, nextz;
  int num_omp_threads = threads->omp_num_threads;

  for(int i = 0; i<ntypes*ntypes; i++)
    cutneighsq[i] = cutneigh * cutneigh;

  xprd = atom.box.xprd;
  yprd = atom.box.yprd;
  zprd = atom.box.zprd;

  /*
  c bins must evenly divide into box size,
  c   becoming larger than cutneigh if necessary
  c binsize = 1/2 of cutoff is near optimal

  if (flag == 0) {
    nbinx = 2.0 * xprd / cutneigh;
    nbiny = 2.0 * yprd / cutneigh;
    nbinz = 2.0 * zprd / cutneigh;
    if (nbinx == 0) nbinx = 1;
    if (nbiny == 0) nbiny = 1;
    if (nbinz == 0) nbinz = 1;
  }
  */

  binsizex = xprd / nbinx;
  binsizey = yprd / nbiny;
  binsizez = zprd / nbinz;
  bininvx = 1.0 / binsizex;
  bininvy = 1.0 / binsizey;
  bininvz = 1.0 / binsizez;

  coord = atom.box.xlo - cutneigh - SMALL * xprd;
  mbinxlo = static_cast<int>(coord * bininvx);

  if(coord < 0.0) mbinxlo = mbinxlo - 1;

  coord = atom.box.xhi + cutneigh + SMALL * xprd;
  mbinxhi = static_cast<int>(coord * bininvx);

  coord = atom.box.ylo - cutneigh - SMALL * yprd;
  mbinylo = static_cast<int>(coord * bininvy);

  if(coord < 0.0) mbinylo = mbinylo - 1;

  coord = atom.box.yhi + cutneigh + SMALL * yprd;
  mbinyhi = static_cast<int>(coord * bininvy);

  coord = atom.box.zlo - cutneigh - SMALL * zprd;
  mbinzlo = static_cast<int>(coord * bininvz);

  if(coord < 0.0) mbinzlo = mbinzlo - 1;

  coord = atom.box.zhi + cutneigh + SMALL * zprd;
  mbinzhi = static_cast<int>(coord * bininvz);

  /* extend bins by 1 in each direction to insure stencil coverage */

  mbinxlo = mbinxlo - 1;
  mbinxhi = mbinxhi + 1;
  mbinx = mbinxhi - mbinxlo + 1;

  mbinylo = mbinylo - 1;
  mbinyhi = mbinyhi + 1;
  mbiny = mbinyhi - mbinylo + 1;

  mbinzlo = mbinzlo - 1;
  mbinzhi = mbinzhi + 1;
  mbinz = mbinzhi - mbinzlo + 1;

  /*
  compute bin stencil of all bins whose closest corner to central bin
  is within neighbor cutoff
  for partial Newton (newton = 0),
  stencil is all surrounding bins including self
  for full Newton (newton = 1),
  stencil is bins to the "upper right" of central bin, does NOT include self
  next(xyz) = how far the stencil could possibly extend
  factor < 1.0 for special case of LJ benchmark so code will create
  correct-size stencil when there are 3 bins for every 5 lattice spacings
  */

  nextx = static_cast<int>(cutneigh * bininvx);

  if(nextx * binsizex < FACTOR * cutneigh) nextx++;

  nexty = static_cast<int>(cutneigh * bininvy);

  if(nexty * binsizey < FACTOR * cutneigh) nexty++;

  nextz = static_cast<int>(cutneigh * bininvz);

  if(nextz * binsizez < FACTOR * cutneigh) nextz++;

  nmax = (2 * nextz + 1) * (2 * nexty + 1) * (2 * nextx + 1);

  if(stencil) free(stencil);

  stencil = (int*) malloc(nmax * sizeof(int));

  nstencil = 0;
  int kstart = -nextz;

  if(halfneigh && ghost_newton) {
    kstart = 0;
    stencil[nstencil++] = 0;
  }

  for(k = kstart; k <= nextz; k++) {
    for(j = -nexty; j <= nexty; j++) {
      for(i = -nextx; i <= nextx; i++) {
        if(!ghost_newton || !halfneigh || (k > 0 || j > 0 || (j == 0 && i > 0)))
          if(bindist(i, j, k) < cutneighsq[0]) {
            stencil[nstencil++] = k * mbiny * mbinx + j * mbinx + i;
          }
      }
    }
  }

  /* regroupe le stencil en rangées de cases contiguës (il est construit
     avec l'indice x en boucle la plus interne, donc dans le bon ordre).
     Avec les demi-listes et la 3e loi de Newton sur les fantômes, la case
     de l'atome (stencil[0] = 0) suit une règle à part et reste hors des
     rangées ; dans les autres modes, toutes les cases suivent la même règle. */
  self_bin_rule = (halfneigh && ghost_newton) ? 1 : 0;
  free(row_first);
  free(row_last);
  row_first = (int*) malloc(nstencil * sizeof(int));
  row_last = (int*) malloc(nstencil * sizeof(int));
  nrows = 0;

  for(k = self_bin_rule ? 1 : 0; k < nstencil; k++) {
    if(nrows > 0 && stencil[k] == row_last[nrows - 1] + 1) row_last[nrows - 1] = stencil[k];
    else {
      row_first[nrows] = row_last[nrows] = stencil[k];
      nrows++;
    }
  }

  mbins = mbinx * mbiny * mbinz;

  free(bin_start);
  bin_start = (int*) malloc((mbins + 1) * sizeof(int));

  if(bincount) free(bincount);

  bincount = (int*) malloc(mbins * num_omp_threads * sizeof(int));

  if(bins) free(bins);

  bins = (int*) malloc(mbins * num_omp_threads * atoms_per_bin * sizeof(int));
  return 0;
}

/* compute closest distance between central bin (0,0,0) and bin (i,j,k) */

MMD_float Neighbor::bindist(int i, int j, int k)
{
  MMD_float delx, dely, delz;

  if(i > 0)
    delx = (i - 1) * binsizex;
  else if(i == 0)
    delx = 0.0;
  else
    delx = (i + 1) * binsizex;

  if(j > 0)
    dely = (j - 1) * binsizey;
  else if(j == 0)
    dely = 0.0;
  else
    dely = (j + 1) * binsizey;

  if(k > 0)
    delz = (k - 1) * binsizez;
  else if(k == 0)
    delz = 0.0;
  else
    delz = (k + 1) * binsizez;

  return (delx * delx + dely * dely + delz * delz);
}
