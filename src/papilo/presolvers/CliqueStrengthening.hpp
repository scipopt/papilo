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

#ifndef _PAPILO_PRESOLVERS_CLIQUE_STRENGTHENING_HPP_
#define _PAPILO_PRESOLVERS_CLIQUE_STRENGTHENING_HPP_

#include "papilo/Config.hpp"
#include "papilo/core/PresolveMethod.hpp"
#include "papilo/core/Problem.hpp"
#include "papilo/core/ProblemUpdate.hpp"
#include "papilo/external/pdqsort/pdqsort.h"
#include "papilo/misc/Vec.hpp"
#include <algorithm>
#include <cstdint>
#include <limits>

namespace papilo
{

/**
 * Clique strengthening extends the clique rows of a problem, that is, the rows
 * on binary variables that allow at most one of their literals to be one, to
 * larger cliques of the conflict graph, and removes the clique rows that the
 * extended cliques contain.
 *
 * The conflict graph has a node for each binary variable x and for its
 * complement 1 - x. It is built from all rows, not only from the clique rows:
 * two literals conflict if their weights in a row side, after the other
 * variables are moved to their bounds that minimize the activity, exceed the
 * side. For example, 3 x1 + 4 x2 + 4 x3 + y <= 7 with y >= 0 gives the clique
 * {x2, x3}, and x1 - x2 <= 0 gives the clique {x1, 1 - x2}. The graph stores
 * the cliques of each row side, not the edges.
 *
 * A clique row such as x1 + x2 <= 1 is then extended greedily: the candidates
 * are the literals that conflict with all of its literals, taken by decreasing
 * degree, and each one is added if it conflicts with the ones added before.
 * The row is replaced by the extended clique, for example by
 * x1 + x2 + x4 - x5 <= 0 for the clique {x1, x2, x4, 1 - x5}, and the clique
 * rows that the extended clique contains are marked redundant. The rows are
 * handled from the largest to the smallest, so that a clique row that another
 * clique row contains is removed without being extended. The conflicts of the
 * candidates are found by marking the neighbours of a literal, by merging the
 * lists of cliques of two literals, by checking that the cliques of a candidate
 * contain the literals of the row, or by the adjacency among the candidates as
 * bitsets, whichever is estimated to be cheapest, and the work of a call is
 * limited.
 *
 * Each extended row and the rows it removes form a transaction of their own,
 * which is valid without the others. It locks the bounds of the columns of the
 * extended clique and the rows it changes or removes. The new entries of the
 * rows need space in the matrix storage, which ProblemUpdate makes for all
 * transactions before they are applied, by shifting other rows or else by
 * reallocating the storage.
 *
 * This is the conflict-based preprocessing of Brito and Santos that COIN-OR
 * Cbc and SYMPHONY use (CglCliqueStrengthening with the max-degree greedy
 * extension), with the conflict detection of the COIN-OR conflict graph.
 */
template <typename REAL>
class CliqueStrengthening : public PresolveMethod<REAL>
{
   /// maximal length of a clique row to be extended; longer clique rows are
   /// only used to remove the clique rows they contain
   int maxcliquerowsize = 256;
   /// maximal number of candidates for the greedy extension of a row
   int maxcandidates = 512;
   /// maximal number of literals that the cliques of the conflict graph store
   std::int64_t maxgraphsize = 10000000;
   /// maximal number of elementary operations of a call
   std::int64_t maxwork = 5000000000;
   /// maximal number of calls
   int maxcalls = 1;
   /// maximal number of candidates left for the greedy extension by bitsets
   static constexpr std::int64_t maxbitsetcandidates = 4096;
   int ncalls = 0;

   /// statistics of the last call
   int nextended = 0;
   int nremoved = 0;

 public:
   CliqueStrengthening() : PresolveMethod<REAL>()
   {
      this->setName( "cliquestrengthening" );
      this->setTiming( PresolverTiming::kMedium );
      this->setType( PresolverType::kIntegralCols );
      this->setEnabled( false );
   }

   void
   addPresolverParams( ParameterSet& paramSet ) override
   {
      paramSet.addParameter( "cliquestrengthening.maxcliquerowsize",
                             "maximal length of a clique row to be extended",
                             maxcliquerowsize, 2,
                             std::numeric_limits<int>::max() );

      paramSet.addParameter( "cliquestrengthening.maxcandidates",
                             "maximal number of candidates for the extension "
                             "of a clique row",
                             maxcandidates, 1,
                             std::numeric_limits<int>::max() );

      paramSet.addParameter( "cliquestrengthening.maxgraphsize",
                             "maximal number of literals in the cliques of the "
                             "conflict graph",
                             maxgraphsize, std::int64_t{ 0 },
                             std::numeric_limits<std::int64_t>::max() );

      paramSet.addParameter( "cliquestrengthening.maxwork",
                             "maximal number of operations of a call", maxwork,
                             std::int64_t{ 0 },
                             std::numeric_limits<std::int64_t>::max() );

      paramSet.addParameter( "cliquestrengthening.maxcalls",
                             "maximal number of calls", maxcalls, 1,
                             std::numeric_limits<int>::max() );
   }

   void
   setParameters( int maxCliqueRowSize, int maxCandidates,
                  std::int64_t maxGraphSize, std::int64_t maxWork,
                  int maxCalls = 1 )
   {
      maxcliquerowsize = maxCliqueRowSize;
      maxcandidates = maxCandidates;
      maxgraphsize = maxGraphSize;
      maxwork = maxWork;
      maxcalls = maxCalls;
   }

   /// number of clique rows the last call extended
   int
   getNExtended() const
   {
      return nextended;
   }

   /// number of clique rows the last call marked redundant
   int
   getNRemoved() const
   {
      return nremoved;
   }

   PresolveStatus
   execute( const Problem<REAL>& problem,
            const ProblemUpdate<REAL>& problemUpdate, const Num<REAL>& num,
            Reductions<REAL>& reductions, const Timer& timer,
            int& reason_of_infeasibility ) override;

 private:
   struct Term
   {
      int literal;
      REAL weight;
   };

   /// writes the side mult * row <= bound with the binary variables as
   /// literals with positive weights, the literal of column j being j for
   /// x_j and ncols + j for 1 - x_j, and the other variables at the bounds
   /// that minimize the activity; returns false if these bounds are infinite
   /// or a column is inactive, or if binaryonly is set and the row has a
   /// variable that is not binary
   bool
   getKnapsack( const Problem<REAL>& problem, int row, const REAL& mult,
                const REAL& bound, bool binaryonly, Vec<Term>& terms,
                REAL& capacity ) const;

   static bool
   isBinary( const Problem<REAL>& problem, int col )
   {
      const ColFlags& cflag = problem.getColFlags()[col];
      return cflag.test( ColFlag::kIntegral ) &&
             !cflag.test( ColFlag::kInactive, ColFlag::kLbInf,
                          ColFlag::kUbInf ) &&
             problem.getLowerBounds()[col] == 0 &&
             problem.getUpperBounds()[col] == 1;
   }
};

#ifdef PAPILO_USE_EXTERN_TEMPLATES
extern template class CliqueStrengthening<double>;
extern template class CliqueStrengthening<Quad>;
extern template class CliqueStrengthening<Rational>;
#endif

template <typename REAL>
bool
CliqueStrengthening<REAL>::getKnapsack( const Problem<REAL>& problem, int row,
                                        const REAL& mult, const REAL& bound,
                                        bool binaryonly, Vec<Term>& terms,
                                        REAL& capacity ) const
{
   const ConstraintMatrix<REAL>& matrix = problem.getConstraintMatrix();
   const Vec<REAL>& lbs = problem.getLowerBounds();
   const Vec<REAL>& ubs = problem.getUpperBounds();
   const Vec<ColFlags>& cflags = problem.getColFlags();
   const int ncols = problem.getNCols();
   const auto rowvec = matrix.getRowCoefficients( row );
   const int* indices = rowvec.getIndices();
   const REAL* values = rowvec.getValues();
   const int length = rowvec.getLength();

   terms.clear();
   capacity = bound;

   for( int k = 0; k < length; ++k )
   {
      const int col = indices[k];
      const REAL coef = mult * values[k];

      if( cflags[col].test( ColFlag::kInactive ) )
         return false;

      if( isBinary( problem, col ) )
      {
         if( coef > 0 )
            terms.push_back( Term{ col, coef } );
         else if( coef < 0 )
         {
            // coef x = coef - coef (1 - x)
            terms.push_back( Term{ col + ncols, -coef } );
            capacity -= coef;
         }
         continue;
      }

      if( binaryonly )
         return false;

      if( coef > 0 )
      {
         if( cflags[col].test( ColFlag::kLbInf ) )
            return false;
         capacity -= coef * lbs[col];
      }
      else if( coef < 0 )
      {
         if( cflags[col].test( ColFlag::kUbInf ) )
            return false;
         capacity -= coef * ubs[col];
      }
   }

   return true;
}

template <typename REAL>
PresolveStatus
CliqueStrengthening<REAL>::execute( const Problem<REAL>& problem,
                                    const ProblemUpdate<REAL>& problemUpdate,
                                    const Num<REAL>& num,
                                    Reductions<REAL>& reductions,
                                    const Timer& timer,
                                    int& reason_of_infeasibility )
{
   const PresolveOptions& options = problemUpdate.getPresolveOptions();

   nextended = 0;
   nremoved = 0;

   // the changed rows would need a proof of their derivation
   if( options.verification_with_VeriPB )
      return PresolveStatus::kUnchanged;

   if( ++ncalls >= maxcalls )
      this->setEnabled( false );

   const ConstraintMatrix<REAL>& matrix = problem.getConstraintMatrix();
   const Vec<RowFlags>& rflags = matrix.getRowFlags();
   const Vec<REAL>& lhs = matrix.getLeftHandSides();
   const Vec<REAL>& rhs = matrix.getRightHandSides();
   const int nrows = matrix.getNRows();
   const int ncols = problem.getNCols();
   const int nliterals = 2 * ncols;

   auto complement = [ncols]( int literal )
   { return literal < ncols ? literal + ncols : literal - ncols; };

   std::int64_t work = 0;

   // the cliques of the conflict graph
   Vec<int> cliquestart{ 0 };
   Vec<int> cliquelits;
   Vec<Term> terms;
   REAL capacity;

   auto by_weight = []( const Term& a, const Term& b )
   {
      return a.weight < b.weight ||
             ( a.weight == b.weight && a.literal < b.literal );
   };

   auto add_clique = [&]( int first, int last, int extra )
   {
      if( extra >= 0 )
         cliquelits.push_back( extra );
      for( int k = first; k < last; ++k )
         cliquelits.push_back( terms[k].literal );
      cliquestart.push_back( (int)cliquelits.size() );
   };

   bool graphfull = false;
   for( int row = 0; row < nrows && !graphfull; ++row )
   {
      if( rflags[row].test( RowFlag::kRedundant ) ||
          matrix.getRowSizes()[row] < 2 )
         continue;

      for( int side = 0; side < 2; ++side )
      {
         REAL mult;
         REAL bound;
         if( side == 0 )
         {
            if( rflags[row].test( RowFlag::kRhsInf ) )
               continue;
            mult = 1;
            bound = rhs[row];
         }
         else
         {
            if( rflags[row].test( RowFlag::kLhsInf ) )
               continue;
            mult = -1;
            bound = -lhs[row];
         }

         work += matrix.getRowSizes()[row];
         if( !getKnapsack( problem, row, mult, bound, false, terms, capacity ) )
            continue;

         const int n = (int)terms.size();
         if( n < 2 )
            continue;

         pdqsort( terms.begin(), terms.end(), by_weight );

         if( !num.isFeasGT( terms[n - 1].weight + terms[n - 2].weight,
                            capacity ) )
            continue;

         // the literals from first on conflict with each other
         int first = n - 2;
         while( first > 0 &&
                num.isFeasGT( terms[first - 1].weight + terms[first].weight,
                              capacity ) )
            --first;
         add_clique( first, n, -1 );

         // each smaller literal conflicts with a suffix of these
         for( int j = first - 1; j >= 0; --j )
         {
            if( !num.isFeasGT( terms[j].weight + terms[n - 1].weight,
                               capacity ) )
               break;
            int lo = first;
            int hi = n - 1;
            while( lo < hi )
            {
               const int mid = ( lo + hi ) / 2;
               if( num.isFeasGT( terms[j].weight + terms[mid].weight,
                                 capacity ) )
                  hi = mid;
               else
                  lo = mid + 1;
            }
            add_clique( lo, n, terms[j].literal );
         }
         work += n;

         if( (std::int64_t)cliquelits.size() > maxgraphsize )
         {
            graphfull = true;
            break;
         }
      }
   }

   const int ncliques = (int)cliquestart.size() - 1;
   if( ncliques == 0 )
      return PresolveStatus::kUnchanged;

   // the cliques of each literal, in increasing order, and the degree of
   // each literal counted with multiplicity
   Vec<int> litstart( nliterals + 1, 0 );
   for( int literal : cliquelits )
      ++litstart[literal + 1];
   for( int l = 0; l < nliterals; ++l )
      litstart[l + 1] += litstart[l];
   Vec<int> litcliques( cliquelits.size() );
   Vec<std::int64_t> degree( nliterals, 0 );
   {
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
   }
   work += 2 * (std::int64_t)cliquelits.size();

   // the clique rows: one-sided rows on binary variables that are
   // equivalent to the sum of their literals being at most one
   Vec<int> cliquerows;
   Vec<int> crstart{ 0 };
   Vec<int> crlits;
   Vec<uint8_t> crisrhs;
   for( int row = 0; row < nrows; ++row )
   {
      if( rflags[row].test( RowFlag::kRedundant ) ||
          matrix.getRowSizes()[row] < 2 ||
          rflags[row].test( RowFlag::kLhsInf ) ==
              rflags[row].test( RowFlag::kRhsInf ) )
         continue;

      const bool isrhs = !rflags[row].test( RowFlag::kRhsInf );
      work += matrix.getRowSizes()[row];
      if( !getKnapsack( problem, row, isrhs ? REAL{ 1 } : REAL{ -1 },
                        isrhs ? rhs[row] : -lhs[row], true, terms, capacity ) )
         continue;

      const int n = (int)terms.size();
      if( n < 2 || n != matrix.getRowSizes()[row] )
         continue;

      // the two smallest weights must conflict and no weight may exceed
      // the capacity, else the row also fixes variables
      REAL min1 = terms[0].weight;
      REAL min2 = terms[1].weight;
      if( min2 < min1 )
         std::swap( min1, min2 );
      REAL maxweight = min2;
      for( int k = 2; k < n; ++k )
      {
         const REAL& w = terms[k].weight;
         if( w < min1 )
         {
            min2 = min1;
            min1 = w;
         }
         else if( w < min2 )
            min2 = w;
         if( w > maxweight )
            maxweight = w;
      }
      if( !num.isFeasGT( min1 + min2, capacity ) ||
          !num.isFeasLE( maxweight, capacity ) )
         continue;

      cliquerows.push_back( row );
      crisrhs.push_back( isrhs ? 1 : 0 );
      for( const Term& t : terms )
         crlits.push_back( t.literal );
      std::sort( crlits.begin() + crstart.back(), crlits.end() );
      crstart.push_back( (int)crlits.size() );
   }

   const int ncliquerows = (int)cliquerows.size();
   if( ncliquerows == 0 )
      return PresolveStatus::kUnchanged;

   // the clique rows by one of their literals, the one in the fewest clique
   // rows: a clique row is contained in a clique only if this literal is;
   // the rows handled are removed from these lists when they are met
   Vec<int> keyliteral( ncliquerows );
   Vec<int> lrstart( nliterals + 1, 0 );
   {
      Vec<int> nrows( nliterals, 0 );
      for( int literal : crlits )
         ++nrows[literal];
      for( int r = 0; r < ncliquerows; ++r )
      {
         int key = crlits[crstart[r]];
         for( int q = crstart[r] + 1; q < crstart[r + 1]; ++q )
            if( nrows[crlits[q]] < nrows[key] )
               key = crlits[q];
         keyliteral[r] = key;
         ++lrstart[key + 1];
      }
   }
   for( int l = 0; l < nliterals; ++l )
      lrstart[l + 1] += lrstart[l];
   Vec<int> lrend( lrstart.begin() + 1, lrstart.end() );
   Vec<int> litrows( ncliquerows );
   {
      Vec<int> fill( lrstart.begin(), lrstart.end() - 1 );
      for( int r = 0; r < ncliquerows; ++r )
         litrows[fill[keyliteral[r]]++] = r;
   }
   work += 2 * (std::int64_t)crlits.size();

   // stamps to mark literals and columns without clearing them
   Vec<int> inclique( nliterals, 0 );
   int cliquestamp = 0;
   Vec<int> neighbour( nliterals, 0 );
   int neighbourstamp = 0;
   Vec<int> iscandidate( nliterals, 0 );
   int candidatestamp = 0;
   // the cliques with literals of the row being extended, and these literals
   Vec<std::pair<int, int>> rowincliques;
   Vec<int> touched( ncliques, 0 );
   Vec<int> touchstart( ncliques, 0 );
   int touchstamp = 0;

   // starts a new marking of neighbours
   auto next_neighbourstamp = [&]()
   {
      if( neighbourstamp == std::numeric_limits<int>::max() )
      {
         std::fill( neighbour.begin(), neighbour.end(), 0 );
         neighbourstamp = 0;
      }
      ++neighbourstamp;
   };

   auto num_cliques = [&]( int literal )
   { return litstart[literal + 1] - litstart[literal]; };

   auto share_clique = [&]( int a, int b )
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
   };

   // the cost of keep_neighbours() for n candidates in candidatecliques
   // cliques
   auto neighbours_cost =
       [&]( int a, std::int64_t n, std::int64_t candidatecliques )
   {
      return std::min( degree[a] + num_cliques( a ) + n,
                       n * ( num_cliques( a ) + 1 ) + candidatecliques );
   };

   // keeps the candidates from position first on that conflict with literal
   // a, either by marking the neighbours of a or by intersecting the clique
   // lists, whichever is cheaper; candidatecliques is the number of cliques
   // of these candidates, and the number of cliques of those kept is returned
   auto keep_neighbours = [&]( Vec<int>& candidates, std::size_t first, int a,
                               std::int64_t candidatecliques )
   {
      const std::int64_t n = (std::int64_t)( candidates.size() - first );
      if( n == 0 )
         return std::int64_t{ 0 };
      const std::int64_t marking = degree[a] + num_cliques( a ) + n;
      const std::int64_t merging =
          n * ( num_cliques( a ) + 1 ) + candidatecliques;
      const int abar = complement( a );
      std::size_t keep = first;
      std::int64_t keptcliques = 0;
      if( marking <= merging )
      {
         work += marking;
         next_neighbourstamp();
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
               keptcliques += num_cliques( v );
            }
         }
      }
      else
      {
         work += merging;
         for( std::size_t k = first; k < candidates.size(); ++k )
         {
            const int v = candidates[k];
            if( v != abar && share_clique( v, a ) )
            {
               candidates[keep++] = v;
               keptcliques += num_cliques( v );
            }
         }
      }
      candidates.resize( keep );
      return keptcliques;
   };

   // handle the clique rows from the longest to the shortest
   Vec<int> order( ncliquerows );
   for( int r = 0; r < ncliquerows; ++r )
      order[r] = r;
   pdqsort( order.begin(), order.end(),
            [&]( int a, int b )
            {
               const int la = crstart[a + 1] - crstart[a];
               const int lb = crstart[b + 1] - crstart[b];
               return la > lb || ( la == lb && a < b );
            } );

   // 0: not handled yet, 1: handled and kept, 2: contained in a kept row
   Vec<uint8_t> status( ncliquerows, 0 );
   Vec<int> candidates;
   Vec<int> newlits;
   Vec<int> contained;
   Vec<REAL> coefficient( ncols, 0 );
   Vec<int> others;
   PresolveStatus result = PresolveStatus::kUnchanged;

   // the number of cliques of the candidates from position first on
   auto count_cliques = [&]( const Vec<int>& candidates, std::size_t first )
   {
      std::int64_t count = 0;
      for( std::size_t k = first; k < candidates.size(); ++k )
         count += num_cliques( candidates[k] );
      work += (std::int64_t)( candidates.size() - first );
      return count;
   };

   // keeps the candidates whose cliques together contain the given literals
   auto keep_covering = [&]( Vec<int>& candidates, const int* lits, int nlits )
   {
      // the given literals in each of their cliques
      rowincliques.clear();
      for( int k = 0; k < nlits; ++k )
         for( int p = litstart[lits[k]]; p < litstart[lits[k] + 1]; ++p )
            rowincliques.emplace_back( litcliques[p], lits[k] );
      work += 2 * (std::int64_t)rowincliques.size();
      pdqsort( rowincliques.begin(), rowincliques.end() );
      ++touchstamp;
      for( int p = 0; p < (int)rowincliques.size(); ++p )
      {
         const int c = rowincliques[p].first;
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
         next_neighbourstamp();
         int covered = 0;
         work += num_cliques( v );
         for( int q = litstart[v]; q < litstart[v + 1] && covered < nlits; ++q )
         {
            const int c = litcliques[q];
            if( touched[c] != touchstamp )
               continue;
            for( int p = touchstart[c];
                 p < (int)rowincliques.size() && rowincliques[p].first == c;
                 ++p )
            {
               ++work;
               const int w = rowincliques[p].second;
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
   };

   // the greedy extension by the candidates from position first on, in this
   // order, by the adjacency among them as bitsets: two candidates are
   // adjacent if they share a clique
   Vec<std::pair<int, int>> candidateincliques;
   Vec<std::uint64_t> adjacency;
   Vec<std::uint64_t> bits;
   auto greedy_bitsets = [&]( const Vec<int>& candidates, std::size_t first )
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
         const int a = candidates[first + i];
         newlits.push_back( a );
         inclique[a] = cliquestamp;
         const std::uint64_t* row = adjacency.data() + (std::size_t)i * words;
         for( int w = 0; w < words; ++w )
            bits[w] &= row[w];
      }
   };

   for( int idx = 0; idx < ncliquerows; ++idx )
   {
      if( work > maxwork )
         break;
      if( ( idx & 255 ) == 0 &&
          this->is_interrupted( timer, options.tlim,
                                options.early_exit_callback ) )
         break;

      const int r = order[idx];
      if( status[r] != 0 )
         continue;
      status[r] = 1;

      const int* clique = crlits.data() + crstart[r];
      const int size = crstart[r + 1] - crstart[r];

      ++cliquestamp;
      for( int k = 0; k < size; ++k )
         inclique[clique[k]] = cliquestamp;

      newlits.clear();
      if( size <= maxcliquerowsize )
      {
         // the candidates are the neighbours of the literal of smallest
         // degree that conflict with all literals of the row
         int u = clique[0];
         for( int k = 1; k < size; ++k )
            if( degree[clique[k]] < degree[u] )
               u = clique[k];

         candidates.clear();
         ++candidatestamp;
         work += degree[u] + num_cliques( u );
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
         // row, from the literal of smallest degree on: either by keeping
         // the neighbours of each literal in turn, which is cheap for
         // literals of small degree, or by checking for the literals left
         // that the cliques of each candidate together contain them, which
         // is cheap for few candidates or for literals in few large cliques
         others.clear();
         std::int64_t othercliques = 0;
         for( int k = 0; k < size; ++k )
         {
            if( clique[k] == u )
               continue;
            others.push_back( clique[k] );
            othercliques += num_cliques( clique[k] );
         }
         pdqsort( others.begin(), others.end(),
                  [&]( int a, int b )
                  {
                     return degree[a] < degree[b] ||
                            ( degree[a] == degree[b] && a < b );
                  } );

         std::int64_t candidatecliques = count_cliques( candidates, 0 );
         for( std::size_t next = 0; next < others.size() && !candidates.empty();
              ++next )
         {
            const int a = others[next];
            const std::int64_t n = (std::int64_t)candidates.size();
            const std::int64_t covercost =
                candidatecliques + n * (std::int64_t)( others.size() - next ) +
                2 * othercliques;
            if( neighbours_cost( a, n, candidatecliques ) <= covercost )
            {
               candidatecliques =
                   keep_neighbours( candidates, 0, a, candidatecliques );
               othercliques -= num_cliques( a );
               continue;
            }
            keep_covering( candidates, others.data() + next,
                           (int)( others.size() - next ) );
            break;
         }

         if( !candidates.empty() )
         {
            // greedy extension by decreasing degree: add the next candidate
            // and keep its neighbours, until doing this for the candidates
            // left is more expensive than the adjacency among them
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
            std::int64_t leftcliques = count_cliques( candidates, 0 );
            while( next < candidates.size() )
            {
               const int a = candidates[next];
               const std::int64_t n =
                   (std::int64_t)( candidates.size() - next );
               const std::int64_t stepcost =
                   neighbours_cost( a, n - 1, leftcliques - num_cliques( a ) );
               if( n > 2 && n <= maxbitsetcandidates )
               {
                  const std::int64_t words = ( n + 63 ) / 64;
                  const std::int64_t bitsetcost =
                      leftcliques * ( words + 4 ) + n * words;
                  if( spent + stepcost > bitsetcost )
                  {
                     greedy_bitsets( candidates, next );
                     break;
                  }
               }
               spent += stepcost;
               ++next;
               newlits.push_back( a );
               inclique[a] = cliquestamp;
               leftcliques = keep_neighbours( candidates, next, a,
                                              leftcliques - num_cliques( a ) );
            }
         }
      }

      // the clique rows not handled yet that the possibly extended clique
      // contains
      contained.clear();
      const int extsize = size + (int)newlits.size();
      auto check_rows = [&]( int literal )
      {
         for( int p = lrstart[literal]; p < lrend[literal]; )
         {
            const int r2 = litrows[p];
            ++work;
            if( status[r2] != 0 )
            {
               litrows[p] = litrows[--lrend[literal]];
               continue;
            }
            ++p;
            if( crstart[r2 + 1] - crstart[r2] > extsize )
               continue;
            bool iscontained = true;
            for( int q = crstart[r2]; q < crstart[r2 + 1]; ++q )
            {
               ++work;
               if( inclique[crlits[q]] != cliquestamp )
               {
                  iscontained = false;
                  break;
               }
            }
            if( iscontained )
            {
               status[r2] = 2;
               contained.push_back( r2 );
            }
         }
      };
      for( int k = 0; k < size; ++k )
         check_rows( clique[k] );
      for( int a : newlits )
         check_rows( a );

      if( newlits.empty() && contained.empty() )
         continue;

      // a transaction for each row, as each extension and its removed rows
      // are valid without the others; the bounds of the columns of the
      // extended clique must stay as they are
      result = PresolveStatus::kReduced;
      nextended += newlits.empty() ? 0 : 1;
      nremoved += (int)contained.size();

      const int row = cliquerows[r];
      TransactionGuard<REAL> tg{ reductions };
      if( !newlits.empty() )
      {
         for( int k = 0; k < size; ++k )
            reductions.lockColBounds( clique[k] % ncols );
         for( int a : newlits )
            reductions.lockColBounds( a % ncols );
      }
      reductions.lockRow( row );
      for( int r2 : contained )
         reductions.lockRow( cliquerows[r2] );

      if( !newlits.empty() )
      {
         const auto rowvec = matrix.getRowCoefficients( row );
         for( int k = 0; k < rowvec.getLength(); ++k )
            coefficient[rowvec.getIndices()[k]] = rowvec.getValues()[k];

         // sum of x over the literals x minus sum of x over the literals
         // 1 - x <= 1 - number of literals 1 - x, times the sign of the row
         const REAL sign = crisrhs[r] ? 1 : -1;
         int ncomplemented = 0;
         auto change = [&]( int literal, bool inrow )
         {
            const bool positive = literal < ncols;
            const int col = positive ? literal : literal - ncols;
            const REAL target = positive ? sign : -sign;
            if( !positive )
               ++ncomplemented;
            if( !inrow || coefficient[col] != target )
               reductions.changeMatrixEntry( row, col, target );
         };
         for( int k = 0; k < size; ++k )
            change( clique[k], true );
         for( int a : newlits )
            change( a, false );

         if( crisrhs[r] )
         {
            const REAL newrhs = REAL( 1 - ncomplemented );
            if( newrhs != rhs[row] )
               reductions.changeRowRHS( row, newrhs );
         }
         else
         {
            const REAL newlhs = REAL( ncomplemented - 1 );
            if( newlhs != lhs[row] )
               reductions.changeRowLHS( row, newlhs );
         }
      }

      for( int r2 : contained )
         reductions.markRowRedundant( cliquerows[r2] );
   }

   return result;
}

} // namespace papilo

#endif
