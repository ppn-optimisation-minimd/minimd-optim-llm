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

#ifndef NEIGHBOR_H
#define NEIGHBOR_H

#include "atom.h"
#include "threadData.h"
#include "timer.h"

// Marge, en nombre d'entiers, allouée après la fin utile de neighbors[] :
// la construction écrit par paquets de 4 et le noyau de force AVX2 lit les
// indices NEIGH_PREFETCH positions en avance pour précharger les atomes.
#ifndef NEIGH_PREFETCH
#ifdef LJ_MIXED
#define NEIGH_PREFETCH 512   // noyau mixte : 8 voisins par paquet, réglé par la mesure (512 ou 1024 équivalents)
#else
#define NEIGH_PREFETCH 256
#endif
#endif
#define NEIGH_MARGIN (NEIGH_PREFETCH + 8)

// Nombre d'entiers que la construction peut écrire au-delà du nombre de
// voisins d'un atome (append_chunks écrit par paquets de 8) : une liste doit
// tenir, avec cette avance, dans les maxneighs emplacements de son atome.
#define NEIGH_WRITE_AHEAD 8

// Les listes de voisins sont complétées avec l'atome factice jusqu'à un
// multiple de NEIGH_PAD : 4 pour le noyau AVX2 en double, 8 pour le noyau en
// précision mixte (-DLJ_MIXED, 8 voisins en simple précision par paquet).
// NEIGH_PAD - 1 <= NEIGH_WRITE_AHEAD : le complément tient dans la zone réservée.
#ifdef LJ_MIXED
#define NEIGH_PAD 8
#else
#define NEIGH_PAD 4
#endif

class Neighbor
{
  public:
    int every;                       // re-neighbor every this often
    int nbinx, nbiny, nbinz;         // # of global bins
    MMD_float cutneigh;                 // neighbor cutoff
    MMD_float* cutneighsq;               // neighbor cutoff squared
    int ncalls;                      // # of times build has been called
    int max_totalneigh;              // largest # of neighbors ever stored

    int* numneigh;                   // # of neighbors for each atom
    int* neighstart;                 // position dans neighbors[] du premier voisin de chaque atome
    int* neighbors;                  // array of neighbors of each atom
                                     // Les listes sont rangées bout à bout : celle de l'atome i commence à
                                     // neighbors[neighstart[i]] ; après ses numneigh[i] voisins, elle est
                                     // complétée jusqu'au multiple de 4 suivant par l'indice nlocal+nghost
                                     // d'un atome factice placé très loin, puis vient la liste de i+1.
    int maxneighs;				   // max number of neighbors per atom (toujours un multiple de 4) ;
                                     // ne sert plus qu'à dimensionner neighbors[] (nmax * maxneighs)
    int halfneigh;

    MMD_int ghost_newton;
    int count;
    Neighbor(int ntypes_);
    ~Neighbor();
    int setup(Atom &);               // setup bins based on box and cutoff
    void build(Atom &);              // create neighbor list

    Timer* timer;

    ThreadData* threads;

    // Atom is going to call binatoms etc for sorting
    void binatoms(Atom & atom, int count = -1);           // bin all atoms

    int* bincount;                    // ptr to 1st atom in each bin
    int* bins;                       // ptr to next atom in each bin
    int mbins;                       // binning parameters
    int atoms_per_bin;
  private:
    MMD_float xprd, yprd, zprd;      // box size

    int nmax;                        // max size of atom arrays in neighbor
    int ntypes;                      // number of atom types

    int nstencil;                    // # of bins in stencil
    int* stencil;                    // stencil list of bin offsets

    // Le même stencil regroupé en rangées : les cases ibin+row_first[r] à
    // ibin+row_last[r] se suivent le long de x. La case de l'atome lui-même
    // n'y figure pas quand elle obéit à une règle à part (self_bin_rule).
    int nrows;
    int* row_first;
    int* row_last;
    int self_bin_rule;

    // Copie des atomes rangée case par case, refaite à chaque construction :
    // les atomes de la case b occupent les emplacements bin_start[b] à
    // bin_start[b+1]-1 ; bin_atom donne l'indice d'origine, bin_x/y/z la
    // position (un tableau par coordonnée, pour un test de distance vectorisé).
    int* bin_start;
    int* bin_atom;
    MMD_float* bin_x;
    MMD_float* bin_y;
    MMD_float* bin_z;
    int bin_nmax;                    // capacité de bin_atom, bin_x, bin_y, bin_z

    void sort_into_bins(Atom &);     // remplit la copie rangée par case
    template<int RULE>
    int append_range(int i, int n, int* neighptr, int first, int last,
                     MMD_float xtmp, MMD_float ytmp, MMD_float ztmp) const;
    template<int RULE>
    int append_chunks(int i, int n, int* neighptr, const int* chunk_start, const int* chunk_valid,
                      int nchunks, MMD_float xtmp, MMD_float ytmp, MMD_float ztmp) const;

    int mbinx, mbiny, mbinz;
    int mbinxlo, mbinylo, mbinzlo;
    MMD_float binsizex, binsizey, binsizez;
    MMD_float bininvx, bininvy, bininvz;

    int resize;
    int new_maxneighs;               // plus grand nombre de voisins vu pendant une construction à refaire

    MMD_float bindist(int, int, int);   // distance between binx
    int coord2bin(MMD_float, MMD_float, MMD_float);   // mapping atom coord to a bin
};

#endif
