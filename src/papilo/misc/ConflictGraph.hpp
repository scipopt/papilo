/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                           */
/*               This file is part of the program and library                */
/*    PaPILO --- Parallel Presolve for Integer and Linear Optimization       */
/*                                                                           */
/* Copyright (C) 2020-2026 Zuse Institute Berlin (ZIB)                       */
/*                                                                           */
/* Licensed under the Apache License, Version 2.0 (the "License");           */
/* you may not use this file except in compliance with the License.          */
/* You may obtain a copy of the License at                                   */
/*                                                                           */
/*     http://www.apache.org/licenses/LICENSE-2.0                            */
/*                                                                           */
/* Unless required by applicable law or agreed to in writing, software       */
/* distributed under the License is distributed on an "AS IS" BASIS,         */
/* WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.  */
/* See the License for the specific language governing permissions and       */
/* limitations under the License.                                            */
/*                                                                           */
/* You should have received a copy of the Apache-2.0 license                 */
/* along with PaPILO; see the file LICENSE. If not visit scipopt.org.        */
/*                                                                           */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef _PAPILO_MISC_CONFLICT_GRAPH_HPP_
#define _PAPILO_MISC_CONFLICT_GRAPH_HPP_

#include "papilo/external/pdqsort/pdqsort.h"
#include "papilo/misc/Vec.hpp"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>

namespace papilo
{

/**
 * A conflict graph on the binary columns of a problem. It has a node, called
 * a literal, for each binary column x_j and for its complement 1 - x_j: the
 * literal j for x_j and the literal ncols + j for 1 - x_j. Two literals
 * conflict if at most one of them can be one. The graph stores cliques, sets
 * of literals that conflict with each other, instead of edges: two literals
 * are adjacent if they share a clique.
 *
 * The cliques are added by addClique(). build() then makes the list of the
 * cliques of each literal and the degrees, after which extendClique() extends
 * a clique greedily by the literals that conflict with all of its literals.
 * The work of the methods is counted in elementary operations and added to a
 * counter that the caller passes, so that the caller can limit it.
 *
 * The graph does not depend on the number type of a problem.
 */
class ConflictGraph
{
 public:
   /// a graph without cliques on the literals of ncols binary columns
   explicit ConflictGraph( int numcols ) : ncols( numcols ) {}

   /// the complement of a literal: 1 - x_j for x_j and x_j for 1 - x_j
   int
   complement( int literal ) const
   {
      return literal < ncols ? literal + ncols : literal - ncols;
   }

   /// adds the clique of the literals lits[0], ..., lits[n - 1] and, if
   /// extra >= 0, of the literal extra; not after build()
   void
   addClique( const int* lits, int n, int extra = -1 );

   /// the number of cliques
   int
   getNCliques() const
   {
      return (int)cliquestart.size() - 1;
   }

   /// the number of literals in the cliques, counted with multiplicity
   std::int64_t
   getSize() const
   {
      return (std::int64_t)cliquelits.size();
   }

   /// makes the list of the cliques of each literal and the degrees; to be
   /// called once, after the last clique is added
   void
   build( std::int64_t& work );

   /// the number of cliques of a literal; after build()
   int
   getNCliquesOf( int literal ) const
   {
      return litstart[literal + 1] - litstart[literal];
   }

   /// the degree of a literal, the sum of the sizes of its cliques minus
   /// one each, which counts a neighbour once for each clique they share;
   /// after build()
   std::int64_t
   getDegree( int literal ) const
   {
      return degree[literal];
   }

   /// whether two literals share a clique; after build()
   bool
   shareClique( int a, int b ) const;

   /// extends the clique of the literals clique[0], ..., clique[size - 1]
   /// greedily and writes the literals added to newlits; after build(). The
   /// candidates are the literals that conflict with all literals of the
   /// clique, at most maxcandidates of them of largest degree, and each
   /// candidate is added, by decreasing degree, if it conflicts with the
   /// ones added before. A literal whose complement is in the clique is not
   /// a candidate. The conflicts are found by marking the neighbours of a
   /// literal, by merging the lists of cliques of two literals, by checking
   /// that the cliques of a candidate contain the literals of the clique, or
   /// by the adjacency among the candidates as bitsets, whichever is
   /// estimated to be cheapest.
   void
   extendClique( const int* clique, int size, int maxcandidates,
                 Vec<int>& newlits, std::int64_t& work );

 private:
   /// maximal number of candidates left for the greedy extension by bitsets
   static constexpr std::int64_t maxbitsetcandidates = 4096;

   int ncols;

   /// the literals of clique c are cliquelits[cliquestart[c]], ...,
   /// cliquelits[cliquestart[c + 1] - 1]
   Vec<int> cliquestart{ 0 };
   Vec<int> cliquelits;
   /// the cliques of literal l are litcliques[litstart[l]], ...,
   /// litcliques[litstart[l + 1] - 1], in increasing order
   Vec<int> litstart;
   Vec<int> litcliques;
   Vec<std::int64_t> degree;

   /// marks of literals and cliques, which are set to the current stamp
   /// instead of being cleared
   Vec<int> inclique;
   int cliquestamp = 0;
   Vec<int> neighbour;
   int neighbourstamp = 0;
   Vec<int> iscandidate;
   int candidatestamp = 0;
   Vec<int> touched;
   Vec<int> touchstart;
   int touchstamp = 0;

   /// working storage of extendClique()
   Vec<int> candidates;
   Vec<int> others;
   Vec<std::pair<int, int>> litincliques;
   Vec<std::pair<int, int>> candidateincliques;
   Vec<std::uint64_t> adjacency;
   Vec<std::uint64_t> bits;

   /// starts a new marking with marks
   static void
   nextStamp( Vec<int>& marks, int& stamp )
   {
      if( stamp == std::numeric_limits<int>::max() )
      {
         std::fill( marks.begin(), marks.end(), 0 );
         stamp = 0;
      }
      ++stamp;
   }

   /// the estimated cost of keepNeighbours() for n candidates with
   /// candidatecliques cliques together
   std::int64_t
   neighboursCost( int a, std::int64_t n, std::int64_t candidatecliques ) const
   {
      return std::min( degree[a] + getNCliquesOf( a ) + n,
                       n * ( getNCliquesOf( a ) + 1 ) + candidatecliques );
   }

   /// the number of cliques of the candidates from position first on
   std::int64_t
   countCliques( std::size_t first, std::int64_t& work ) const;

   /// keeps the candidates from position first on that conflict with
   /// literal a, either by marking the neighbours of a or by merging the
   /// lists of cliques, whichever is cheaper; candidatecliques is the number
   /// of cliques of these candidates, and the number of cliques of those
   /// kept is returned
   std::int64_t
   keepNeighbours( std::size_t first, int a, std::int64_t candidatecliques,
                   std::int64_t& work );

   /// keeps the candidates whose cliques together contain the literals
   /// lits[0], ..., lits[nlits - 1]
   void
   keepCovering( const int* lits, int nlits, std::int64_t& work );

   /// the greedy extension by the candidates from position first on, in this
   /// order, by the adjacency among them as bitsets: two candidates are
   /// adjacent if they share a clique
   void
   greedyBitsets( std::size_t first, Vec<int>& newlits, std::int64_t& work );
};

inline void
ConflictGraph::addClique( const int* lits, int n, int extra )
{
   if( extra >= 0 )
      cliquelits.push_back( extra );
   cliquelits.insert( cliquelits.end(), lits, lits + n );
   cliquestart.push_back( (int)cliquelits.size() );
}

inline void
ConflictGraph::build( std::int64_t& work )
{
   const int nliterals = 2 * ncols;
   const int ncliques = getNCliques();

   litstart.assign( nliterals + 1, 0 );
   for( int literal : cliquelits )
      ++litstart[literal + 1];
   for( int l = 0; l < nliterals; ++l )
      litstart[l + 1] += litstart[l];
   litcliques.resize( cliquelits.size() );
   degree.assign( nliterals, 0 );
   Vec<int> fill( litstart.begin(), litstart.end() - 1 );
   for( int c = 0; c < ncliques; ++c )
   {
      const int size = cliquestart[c + 1] - cliquestart[c];
      for( int p = cliquestart[c]; p < cliquestart[c + 1]; ++p )
      {
         const int literal = cliquelits[p];
         litcliques[fill[literal]++] = c;
         degree[literal] += size - 1;
      }
   }
   work += 2 * (std::int64_t)cliquelits.size();
}

inline bool
ConflictGraph::shareClique( int a, int b ) const
{
   int i = litstart[a];
   int j = litstart[b];
   const int iend = litstart[a + 1];
   const int jend = litstart[b + 1];
   while( i < iend && j < jend )
   {
      if( litcliques[i] == litcliques[j] )
         return true;
      if( litcliques[i] < litcliques[j] )
         ++i;
      else
         ++j;
   }
   return false;
}

inline std::int64_t
ConflictGraph::countCliques( std::size_t first, std::int64_t& work ) const
{
   std::int64_t count = 0;
   for( std::size_t k = first; k < candidates.size(); ++k )
      count += getNCliquesOf( candidates[k] );
   work += (std::int64_t)( candidates.size() - first );
   return count;
}

inline std::int64_t
ConflictGraph::keepNeighbours( std::size_t first, int a,
                               std::int64_t candidatecliques,
                               std::int64_t& work )
{
   const std::int64_t n = (std::int64_t)( candidates.size() - first );
   if( n == 0 )
      return 0;
   const std::int64_t marking = degree[a] + getNCliquesOf( a ) + n;
   const std::int64_t merging =
       n * ( getNCliquesOf( a ) + 1 ) + candidatecliques;
   const int abar = complement( a );
   std::size_t keep = first;
   std::int64_t keptcliques = 0;
   if( marking <= merging )
   {
      work += marking;
      nextStamp( neighbour, neighbourstamp );
      for( int k = litstart[a]; k < litstart[a + 1]; ++k )
      {
         const int c = litcliques[k];
         for( int p = cliquestart[c]; p < cliquestart[c + 1]; ++p )
            neighbour[cliquelits[p]] = neighbourstamp;
      }
      for( std::size_t k = first; k < candidates.size(); ++k )
      {
         const int v = candidates[k];
         if( v != abar && neighbour[v] == neighbourstamp )
         {
            candidates[keep++] = v;
            keptcliques += getNCliquesOf( v );
         }
      }
   }
   else
   {
      work += merging;
      for( std::size_t k = first; k < candidates.size(); ++k )
      {
         const int v = candidates[k];
         if( v != abar && shareClique( v, a ) )
         {
            candidates[keep++] = v;
            keptcliques += getNCliquesOf( v );
         }
      }
   }
   candidates.resize( keep );
   return keptcliques;
}

inline void
ConflictGraph::keepCovering( const int* lits, int nlits, std::int64_t& work )
{
   // the given literals in each of their cliques
   litincliques.clear();
   for( int k = 0; k < nlits; ++k )
      for( int p = litstart[lits[k]]; p < litstart[lits[k] + 1]; ++p )
         litincliques.emplace_back( litcliques[p], lits[k] );
   work += 2 * (std::int64_t)litincliques.size();
   pdqsort( litincliques.begin(), litincliques.end() );
   nextStamp( touched, touchstamp );
   for( int p = 0; p < (int)litincliques.size(); ++p )
   {
      const int c = litincliques[p].first;
      if( touched[c] != touchstamp )
      {
         touched[c] = touchstamp;
         touchstart[c] = p;
      }
   }

   std::size_t keep = 0;
   for( std::size_t k = 0; k < candidates.size(); ++k )
   {
      const int v = candidates[k];
      nextStamp( neighbour, neighbourstamp );
      int covered = 0;
      work += getNCliquesOf( v );
      for( int q = litstart[v]; q < litstart[v + 1] && covered < nlits; ++q )
      {
         const int c = litcliques[q];
         if( touched[c] != touchstamp )
            continue;
         for( int p = touchstart[c];
              p < (int)litincliques.size() && litincliques[p].first == c; ++p )
         {
            ++work;
            const int w = litincliques[p].second;
            if( neighbour[w] != neighbourstamp )
            {
               neighbour[w] = neighbourstamp;
               ++covered;
            }
         }
      }
      if( covered == nlits )
         candidates[keep++] = v;
   }
   candidates.resize( keep );
}

inline void
ConflictGraph::greedyBitsets( std::size_t first, Vec<int>& newlits,
                              std::int64_t& work )
{
   const int n = (int)( candidates.size() - first );
   const int words = ( n + 63 ) / 64;

   candidateincliques.clear();
   for( int i = 0; i < n; ++i )
   {
      const int v = candidates[first + i];
      for( int q = litstart[v]; q < litstart[v + 1]; ++q )
         candidateincliques.emplace_back( litcliques[q], i );
   }
   pdqsort( candidateincliques.begin(), candidateincliques.end() );

   adjacency.assign( (std::size_t)n * words, 0 );
   bits.assign( words, 0 );
   const int npairs = (int)candidateincliques.size();
   for( int p = 0; p < npairs; )
   {
      const int c = candidateincliques[p].first;
      int q = p;
      while( q < npairs && candidateincliques[q].first == c )
         ++q;
      if( q - p > 1 )
      {
         std::fill( bits.begin(), bits.end(), 0 );
         for( int t = p; t < q; ++t )
         {
            const int i = candidateincliques[t].second;
            bits[i / 64] |= std::uint64_t{ 1 } << ( i % 64 );
         }
         for( int t = p; t < q; ++t )
         {
            std::uint64_t* row =
                adjacency.data() +
                (std::size_t)candidateincliques[t].second * words;
            for( int w = 0; w < words; ++w )
               row[w] |= bits[w];
         }
         work += (std::int64_t)( q - p ) * ( words + 1 );
      }
      p = q;
   }
   work += 4 * (std::int64_t)npairs + (std::int64_t)n * words;

   // the candidates left, all at first
   std::fill( bits.begin(), bits.end(), ~std::uint64_t{ 0 } );
   if( n % 64 != 0 )
      bits[words - 1] = ( std::uint64_t{ 1 } << ( n % 64 ) ) - 1;
   for( int i = 0; i < n; ++i )
   {
      if( ( bits[i / 64] >> ( i % 64 ) & 1 ) == 0 )
         continue;
      newlits.push_back( candidates[first + i] );
      const std::uint64_t* row = adjacency.data() + (std::size_t)i * words;
      for( int w = 0; w < words; ++w )
         bits[w] &= row[w];
   }
}

inline void
ConflictGraph::extendClique( const int* clique, int size, int maxcandidates,
                             Vec<int>& newlits, std::int64_t& work )
{
   newlits.clear();
   if( size == 0 )
      return;

   if( inclique.empty() )
   {
      const int nliterals = 2 * ncols;
      inclique.assign( nliterals, 0 );
      neighbour.assign( nliterals, 0 );
      iscandidate.assign( nliterals, 0 );
      touched.assign( getNCliques(), 0 );
      touchstart.assign( getNCliques(), 0 );
   }

   nextStamp( inclique, cliquestamp );
   for( int k = 0; k < size; ++k )
      inclique[clique[k]] = cliquestamp;

   // the candidates are the neighbours of the literal of smallest degree
   int u = clique[0];
   for( int k = 1; k < size; ++k )
      if( degree[clique[k]] < degree[u] )
         u = clique[k];

   candidates.clear();
   nextStamp( iscandidate, candidatestamp );
   work += degree[u] + getNCliquesOf( u );
   for( int k = litstart[u]; k < litstart[u + 1]; ++k )
   {
      const int c = litcliques[k];
      for( int p = cliquestart[c]; p < cliquestart[c + 1]; ++p )
      {
         const int v = cliquelits[p];
         if( inclique[v] == cliquestamp ||
             inclique[complement( v )] == cliquestamp ||
             iscandidate[v] == candidatestamp )
            continue;
         iscandidate[v] = candidatestamp;
         candidates.push_back( v );
      }
   }

   // keep the candidates that conflict with all other literals of the
   // clique, from the literal of smallest degree on: either by keeping the
   // neighbours of each literal in turn, which is cheap for literals of small
   // degree, or by checking for the literals left that the cliques of each
   // candidate together contain them, which is cheap for few candidates or
   // for literals in few large cliques
   others.clear();
   std::int64_t othercliques = 0;
   for( int k = 0; k < size; ++k )
   {
      if( clique[k] == u )
         continue;
      others.push_back( clique[k] );
      othercliques += getNCliquesOf( clique[k] );
   }
   pdqsort( others.begin(), others.end(),
            [&]( int a, int b )
            {
               return degree[a] < degree[b] ||
                      ( degree[a] == degree[b] && a < b );
            } );

   std::int64_t candidatecliques = countCliques( 0, work );
   for( std::size_t next = 0; next < others.size() && !candidates.empty();
        ++next )
   {
      const int a = others[next];
      const std::int64_t n = (std::int64_t)candidates.size();
      const std::int64_t covercost =
          candidatecliques + n * (std::int64_t)( others.size() - next ) +
          2 * othercliques;
      if( neighboursCost( a, n, candidatecliques ) <= covercost )
      {
         candidatecliques = keepNeighbours( 0, a, candidatecliques, work );
         othercliques -= getNCliquesOf( a );
         continue;
      }
      keepCovering( others.data() + next, (int)( others.size() - next ),
                    work );
      break;
   }

   if( candidates.empty() )
      return;

   // greedy extension by decreasing degree: add the next candidate and keep
   // its neighbours, until doing this for the candidates left is more
   // expensive than the adjacency among them
   pdqsort( candidates.begin(), candidates.end(),
            [&]( int a, int b )
            {
               return degree[a] > degree[b] ||
                      ( degree[a] == degree[b] && a < b );
            } );
   if( (int)candidates.size() > maxcandidates )
      candidates.resize( maxcandidates );

   std::size_t next = 0;
   std::int64_t spent = 0;
   std::int64_t leftcliques = countCliques( 0, work );
   while( next < candidates.size() )
   {
      const int a = candidates[next];
      const std::int64_t n = (std::int64_t)( candidates.size() - next );
      const std::int64_t stepcost =
          neighboursCost( a, n - 1, leftcliques - getNCliquesOf( a ) );
      if( n > 2 && n <= maxbitsetcandidates )
      {
         const std::int64_t words = ( n + 63 ) / 64;
         const std::int64_t bitsetcost =
             leftcliques * ( words + 4 ) + n * words;
         if( spent + stepcost > bitsetcost )
         {
            greedyBitsets( next, newlits, work );
            break;
         }
      }
      spent += stepcost;
      ++next;
      newlits.push_back( a );
      leftcliques =
          keepNeighbours( next, a, leftcliques - getNCliquesOf( a ), work );
   }
}

} // namespace papilo

#endif
