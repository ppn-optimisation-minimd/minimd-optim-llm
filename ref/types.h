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

#ifndef TYPES_H
#define TYPES_H

enum ForceStyle {FORCELJ, FORCEEAM};


struct double2 {
  double x, y;
};
struct float2 {
  float x, y;
};
struct double4 {
  double x, y, z, w;
};
struct float4 {
  float x, y, z, w;
};

#ifndef CHUNKSIZE
#define CHUNKSIZE 64
#endif

#ifdef NOCHUNK
#define OMPFORSCHEDULE  #pragma omp for schedule(static)
#else
#define OMPFORSCHEDULE  #pragma omp for schedule(static,CHUNKSIZE)
#endif

#ifndef PRECISION
#define PRECISION 2
#endif
#if PRECISION==1
typedef float MMD_float;
typedef float2 MMD_float2;
typedef float4 MMD_float4;
#else
typedef double MMD_float;
typedef double2 MMD_float2;
typedef double4 MMD_float4;
#endif
typedef int MMD_int;
typedef int MMD_bigint;


// PAD = nombre de réels par atome dans les tableaux x, v, f, xold.
// 4 par défaut : un atome (x, y, z, 0) occupe 32 octets, soit exactement un
// registre AVX de 256 bits, et avec des tableaux alignés sur 64 octets il ne
// chevauche jamais deux lignes de cache. Le 4e réel vaut toujours 0 : les
// tableaux sont alloués à zéro et personne ne l'écrit.
// -DPAD3 redonne la disposition d'origine (3 réels par atome).
#ifdef PAD3
#define PAD 3
#else
#define PAD 4
#endif

#ifdef __INTEL_COMPILER
#ifndef ALIGNMALLOC
#define ALIGNMALLOC 64
#endif
#define RESTRICT __restrict
#endif


#ifndef RESTRICT
#define RESTRICT
#endif

// Demande au noyau Linux de placer un grand tableau sur des "grandes pages"
// de 2 Mo au lieu de pages de 4 Ko (sans effet ailleurs, ou si le système les
// a désactivées). Le processeur garde en cache un nombre limité de
// traductions d'adresses (TLB) : avec des pages 512 fois plus grandes, les
// accès dispersés aux atomes voisins en manquent beaucoup moins, et le
// premier parcours du tableau provoque 512 fois moins de défauts de page.
#include <stddef.h>
#if defined(__linux__)
#include <sys/mman.h>
#endif
static inline void advise_huge_pages(void* array, size_t bytes)
{
#if defined(__linux__) && defined(MADV_HUGEPAGE)
  const size_t page = 4096;
  const size_t first = ((size_t) array + page - 1) & ~(page - 1);   // première page entière
  const size_t last = ((size_t) array + bytes) & ~(page - 1);       // fin de la dernière page entière

  if(last > first) madvise((void*) first, last - first, MADV_HUGEPAGE);

#else
  (void) array;
  (void) bytes;
#endif
}
#endif
