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
#include "papilo/core/CliqueTable.hpp"
#include "papilo/core/Literal.hpp"
#include "papilo/core/PresolveMethod.hpp"
#include "papilo/core/Problem.hpp"
#include "papilo/core/ProblemUpdate.hpp"
#include "papilo/misc/ConflictGraph.hpp"
#include "papilo/misc/Vec.hpp"
#include <algorithm>
#include <boost/sort/pdqsort/pdqsort.hpp>
#include <cstdint>
#include <limits>

namespace papilo
{

/**
 * The clique rows of a problem for CliqueStrengthening: the rows on
 * binary columns that are equivalent to the sum of their literals being at
 * most one, with their literals, numbered as in ConflictGraph, in increasing
 * order. It finds the clique rows that a clique contains, and does not depend
 * on the number type.
 */
class CliqueRows
{
 public:
   /// adds a clique row: the given row of the problem, whose right-hand side
   /// gives the clique if rhs is set and else its left-hand side, with the literals
   /// rowlits[0], ..., rowlits[n - 1]; not after build()
   void
   add( int row, bool rhs, const int* rowlits, int n );

   /// the number of clique rows
   int
   getNRows() const
   {
      return (int)rows.size();
   }

   /// the row of the problem of clique row r
   int
   getRow( int r ) const
   {
      return rows[r];
   }

   /// whether the right-hand side of clique row r gives the clique, else its
   /// left-hand side; the other side is infinite or redundant
   bool
   isRhs( int r ) const
   {
      return isrhs[r] != 0;
   }

   /// the number of literals of clique row r
   int
   getSize( int r ) const
   {
      return start[r + 1] - start[r];
   }

   /// the literals of clique row r, in increasing order
   const int*
   getLiterals( int r ) const
   {
      return lits.data() + start[r];
   }

   /// prepares findContained() for literals below nliterals; to be called
   /// once, after the last clique row is added
   void
   build( int nliterals, std::int64_t& work );

   /// the clique rows from the longest to the shortest
   Vec<int>
   getOrder() const;

   /// whether clique row r was handled or found to be contained; after
   /// build()
   bool
   isHandled( int r ) const
   {
      return handled[r] != 0;
   }

   void
   setHandled( int r )
   {
      handled[r] = 1;
   }

   /// writes to contained the clique rows not handled yet that the clique
   /// of the literals of clique row r and the literals newlits contains, and
   /// marks them handled; after build()
   void
   findContained( int r, const Vec<int>& newlits, Vec<int>& contained,
                  std::int64_t& work );

 private:
   Vec<int> rows;
   Vec<uint8_t> isrhs;
   /// the literals of clique row r are lits[start[r]], ...,
   /// lits[start[r + 1] - 1]
   Vec<int> start{ 0 };
   Vec<int> lits;
   Vec<uint8_t> handled;

   /// each clique row is listed under one of its literals, the one in the
   /// fewest clique rows: a clique row is contained in a clique only if this
   /// literal is. The clique rows listed under literal l are litrows[k] for
   /// lrstart[l] <= k < lrend[l]; findContained() removes the rows handled
   /// from these lists when it meets them
   Vec<int> lrstart;
   Vec<int> lrend;
   Vec<int> litrows;

   /// marks of the literals of the clique of findContained()
   Vec<int> inclique;
   int cliquestamp = 0;

   /// the part of findContained() for the rows listed under a literal
   void
   checkRows( int literal, int cliquesize, Vec<int>& contained,
              std::int64_t& work );
};

inline void
CliqueRows::add( int row, bool rhs, const int* rowlits, int n )
{
   rows.push_back( row );
   isrhs.push_back( rhs ? 1 : 0 );
   lits.insert( lits.end(), rowlits, rowlits + n );
   std::sort( lits.begin() + start.back(), lits.end() );
   start.push_back( (int)lits.size() );
}

inline void
CliqueRows::build( int nliterals, std::int64_t& work )
{
   const int nrows = getNRows();
   Vec<int> keyliteral( nrows );
   lrstart.assign( nliterals + 1, 0 );
   {
      Vec<int> nrowsof( nliterals, 0 );
      for( int literal : lits )
         ++nrowsof[literal];
      for( int r = 0; r < nrows; ++r )
      {
         int key = lits[start[r]];
         for( int q = start[r] + 1; q < start[r + 1]; ++q )
            if( nrowsof[lits[q]] < nrowsof[key] )
               key = lits[q];
         keyliteral[r] = key;
         ++lrstart[key + 1];
      }
   }
   for( int l = 0; l < nliterals; ++l )
      lrstart[l + 1] += lrstart[l];
   lrend.assign( lrstart.begin() + 1, lrstart.end() );
   litrows.resize( nrows );
   Vec<int> fill( lrstart.begin(), lrstart.end() - 1 );
   for( int r = 0; r < nrows; ++r )
      litrows[fill[keyliteral[r]]++] = r;
   work += 2 * (std::int64_t)lits.size();

   handled.assign( nrows, 0 );
   inclique.assign( nliterals, 0 );
}

inline Vec<int>
CliqueRows::getOrder() const
{
   Vec<int> order( getNRows() );
   for( int r = 0; r < getNRows(); ++r )
      order[r] = r;
   boost::sort::pdqsort( order.begin(), order.end(),
                         [&]( int a, int b )
                         {
                            const int la = getSize( a );
                            const int lb = getSize( b );
                            return la > lb || ( la == lb && a < b );
                         } );
   return order;
}

inline void
CliqueRows::checkRows( int literal, int cliquesize, Vec<int>& contained,
                       std::int64_t& work )
{
   for( int p = lrstart[literal]; p < lrend[literal]; )
   {
      const int r2 = litrows[p];
      ++work;
      if( handled[r2] )
      {
         litrows[p] = litrows[--lrend[literal]];
         continue;
      }
      ++p;
      if( getSize( r2 ) > cliquesize )
         continue;
      bool iscontained = true;
      for( int q = start[r2]; q < start[r2 + 1]; ++q )
      {
         ++work;
         if( inclique[lits[q]] != cliquestamp )
         {
            iscontained = false;
            break;
         }
      }
      if( iscontained )
      {
         handled[r2] = 1;
         contained.push_back( r2 );
      }
   }
}

inline void
CliqueRows::findContained( int r, const Vec<int>& newlits, Vec<int>& contained,
                           std::int64_t& work )
{
   if( cliquestamp == std::numeric_limits<int>::max() )
   {
      std::fill( inclique.begin(), inclique.end(), 0 );
      cliquestamp = 0;
   }
   ++cliquestamp;
   for( int q = start[r]; q < start[r + 1]; ++q )
      inclique[lits[q]] = cliquestamp;
   for( int a : newlits )
      inclique[a] = cliquestamp;

   contained.clear();
   const int cliquesize = getSize( r ) + (int)newlits.size();
   for( int q = start[r]; q < start[r + 1]; ++q )
      checkRows( lits[q], cliquesize, contained, work );
   for( int a : newlits )
      checkRows( a, cliquesize, contained, work );
}

/**
 * Clique strengthening extends the clique rows of a problem, that is, the rows
 * on binary variables that allow at most one of their literals to be one, to
 * larger cliques of the conflict graph, and removes the clique rows that the
 * extended cliques contain.
 *
 * The conflict graph has a node for each binary variable x and for its
 * complement 1 - x. Its cliques are those of the clique table of the problem,
 * which is filled from all rows, not only from the clique rows, at the start of
 * presolving. For example, 3 x1 + 4 x2 + 4 x3 + y <= 7 with y >= 0 gives the
 * clique {x2, x3}, and x1 - x2 <= 0 gives the clique {x1, 1 - x2}. Without a
 * clique table, the clique rows are not extended, but clique rows that other
 * clique rows contain are still removed.
 *
 * A clique row such as x1 + x2 <= 1 is then extended greedily: the candidates
 * are the literals that conflict with all of its literals, taken by decreasing
 * degree, and each one is added if it conflicts with the ones added before.
 * The row is replaced by the extended clique, for example by
 * x1 + x2 + x4 - x5 <= 0 for the clique {x1, x2, x4, 1 - x5}, and the clique
 * rows that the extended clique contains are marked redundant. The rows are
 * handled from the largest to the smallest, so that a clique row that another
 * clique row contains is removed without being extended. The work of a call
 * is limited.
 *
 * The parts that do not depend on the number type are in classes of their
 * own: the conflict graph and the greedy extension in ConflictGraph, the
 * clique rows and the search for the clique rows that a clique contains in
 * CliqueRows. This class finds the clique rows and writes the reductions.
 *
 * Each extended row and the rows it removes form a transaction of their own,
 * which is valid without the others. It locks the bounds of the columns of the
 * extended clique and the rows it changes or removes. The new entries of the
 * rows need space in the matrix storage, which ProblemUpdate makes for all
 * transactions before they are applied, by shifting other rows or else by
 * reallocating the storage.
 *
 * The method is based on the conflict-based preprocessing of Brito and Santos
 * (https://doi.org/10.1016/j.cor.2020.105176), which is also used in COIN-OR
 * Cbc and SYMPHONY by the class CglCliqueStrengthening, see
 * https://github.com/coin-or/Cgl/tree/master/src/CglCliqueStrengthening.
 */
template <typename REAL>
class CliqueStrengthening : public PresolveMethod<REAL>
{
   /// maximal length of a clique row to be extended; longer clique rows are
   /// only used to remove the clique rows they contain
   int maxcliquerowsize = 256;
   /// maximal number of candidates for the greedy extension of a row
   int maxcandidates = 512;
   /// maximal number of elementary operations of a call
   std::int64_t maxwork = 5000000000;
   /// maximal number of calls
   int maxcalls = 1;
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
      this->setArgument( ArgumentType::kClique );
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
                  std::int64_t maxWork, int maxCalls = 1 )
   {
      maxcliquerowsize = maxCliqueRowSize;
      maxcandidates = maxCandidates;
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

   /// writes the side mult * row <= bound with its variables as literals with
   /// positive weights, the literal of column j being j for x_j and ncols + j
   /// for 1 - x_j; returns false if a variable of the row is not binary
   bool
   getKnapsack( const Problem<REAL>& problem, int row, const REAL& mult,
                const REAL& bound, Vec<Term>& terms, REAL& capacity ) const;

   /// adds the clique rows of the problem to cliquerows
   void
   findCliqueRows( const Problem<REAL>& problem, const Num<REAL>& num,
                   CliqueRows& cliquerows, std::int64_t& work ) const;

   /// adds the cliques of a clique table to the conflict graph, without the
   /// literals of columns that are removed from the table or not binary anymore
   void
   buildConflictGraph( const Problem<REAL>& problem,
                       const CliqueTable& cliquetable, ConflictGraph& graph,
                       std::int64_t& work ) const;

   /// adds the transaction that replaces clique row r by the clique of its
   /// literals and the literals newlits, unless newlits is empty, and that
   /// marks the clique rows contained redundant; coefficient is working
   /// storage with an entry for each column
   void
   addTransaction( const Problem<REAL>& problem, const CliqueRows& cliquerows,
                   int r, const Vec<int>& newlits, const Vec<int>& contained,
                   Vec<REAL>& coefficient, Reductions<REAL>& reductions ) const;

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

#ifndef PAPILO_HEADER_ONLY
extern template class PAPILO_EXPORT_TEMPLATE CliqueStrengthening<double>;
extern template class PAPILO_EXPORT_TEMPLATE CliqueStrengthening<Quad>;
extern template class PAPILO_EXPORT_TEMPLATE CliqueStrengthening<Rational>;
#endif /* !PAPILO_HEADER_ONLY */

template <typename REAL>
bool
CliqueStrengthening<REAL>::getKnapsack( const Problem<REAL>& problem, int row,
                                        const REAL& mult, const REAL& bound,
                                        Vec<Term>& terms, REAL& capacity ) const
{
   const int ncols = problem.getNCols();
   const auto rowvec = problem.getConstraintMatrix().getRowCoefficients( row );
   const int* indices = rowvec.getIndices();
   const REAL* values = rowvec.getValues();
   const int length = rowvec.getLength();

   terms.clear();
   capacity = bound;

   for( int k = 0; k < length; ++k )
   {
      const int col = indices[k];
      const REAL coef = mult * values[k];

      if( !isBinary( problem, col ) )
         return false;

      if( coef > 0 )
         terms.push_back( Term{ posLit( col, ncols ), coef } );
      else if( coef < 0 )
      {
         // coef x = coef - coef (1 - x)
         terms.push_back( Term{ negLit( col, ncols ), -coef } );
         capacity -= coef;
      }
   }

   return true;
}

template <typename REAL>
void
CliqueStrengthening<REAL>::findCliqueRows( const Problem<REAL>& problem,
                                           const Num<REAL>& num,
                                           CliqueRows& cliquerows,
                                           std::int64_t& work ) const
{
   const ConstraintMatrix<REAL>& matrix = problem.getConstraintMatrix();
   const Vec<RowFlags>& rflags = matrix.getRowFlags();
   const Vec<REAL>& lhs = matrix.getLeftHandSides();
   const Vec<REAL>& rhs = matrix.getRightHandSides();
   const Vec<int>& rowsizes = matrix.getRowSizes();
   Vec<Term> terms;
   Vec<int> lits;
   REAL capacity;

   // whether the literals of the side form a clique and the side has no other
   // consequence, and the other side, if finite, is redundant
   auto isCliqueSide = [&]( int row, bool isrhs )
   {
      if( rflags[row].test( isrhs ? RowFlag::kRhsInf : RowFlag::kLhsInf ) )
         return false;

      work += rowsizes[row];
      if( !getKnapsack( problem, row, isrhs ? REAL{ 1 } : REAL{ -1 },
                        isrhs ? rhs[row] : -lhs[row], terms, capacity ) )
         return false;

      const int n = (int)terms.size();
      if( n < 2 || n != rowsizes[row] )
         return false;

      // the row is at distance capacity from the side if all literals are
      // zero, which must satisfy the other side
      if( !rflags[row].test( RowFlag::kLhsInf, RowFlag::kRhsInf ) &&
          !num.isFeasLE( capacity, rhs[row] - lhs[row] ) )
         return false;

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
      return num.isFeasGT( min1 + min2, capacity ) &&
             num.isFeasLE( maxweight, capacity );
   };

   for( int row = 0; row < matrix.getNRows(); ++row )
   {
      if( rflags[row].test( RowFlag::kRedundant ) || rowsizes[row] < 2 )
         continue;

      const bool isrhs = isCliqueSide( row, true );
      if( !isrhs && !isCliqueSide( row, false ) )
         continue;

      lits.clear();
      for( const Term& t : terms )
         lits.push_back( t.literal );
      cliquerows.add( row, isrhs, lits.data(), (int)lits.size() );
   }
}

template <typename REAL>
void
CliqueStrengthening<REAL>::buildConflictGraph( const Problem<REAL>& problem,
                                               const CliqueTable& cliquetable,
                                               ConflictGraph& graph,
                                               std::int64_t& work ) const
{
   const int ncols = problem.getNCols();

   // the table is empty if it was not initialized
   if( cliquetable.nCliques() == 0 || cliquetable.ncols() != ncols )
      return;

   Vec<int> lits;
   for( int c = 0; c < cliquetable.nCliques(); ++c )
   {
      const auto clique = cliquetable.getClique( c );
      lits.clear();
      for( const int literal : clique )
      {
         const int col = varFromLit( literal, ncols ).first;
         if( !cliquetable.isColumnRemoved( col ) && isBinary( problem, col ) )
            lits.push_back( literal );
      }
      work += (std::int64_t)clique.size();
      if( lits.size() >= 2 )
         graph.addClique( lits.data(), (int)lits.size() );
   }
}

template <typename REAL>
void
CliqueStrengthening<REAL>::addTransaction( const Problem<REAL>& problem,
                                           const CliqueRows& cliquerows, int r,
                                           const Vec<int>& newlits,
                                           const Vec<int>& contained,
                                           Vec<REAL>& coefficient,
                                           Reductions<REAL>& reductions ) const
{
   const ConstraintMatrix<REAL>& matrix = problem.getConstraintMatrix();
   const int ncols = problem.getNCols();
   const int row = cliquerows.getRow( r );
   const int* clique = cliquerows.getLiterals( r );
   const int size = cliquerows.getSize( r );

   // the bounds of the columns of the extended clique must stay as they are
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
      reductions.lockRow( cliquerows.getRow( r2 ) );

   if( !newlits.empty() )
   {
      const auto rowvec = matrix.getRowCoefficients( row );
      for( int k = 0; k < rowvec.getLength(); ++k )
         coefficient[rowvec.getIndices()[k]] = rowvec.getValues()[k];

      // sum of x over the literals x minus sum of x over the literals
      // 1 - x <= 1 - number of literals 1 - x, times the sign of the row
      const REAL sign = cliquerows.isRhs( r ) ? 1 : -1;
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

      // the other side is redundant, but may not be for the new entries
      if( cliquerows.isRhs( r ) )
      {
         if( !matrix.getRowFlags()[row].test( RowFlag::kLhsInf ) )
            reductions.changeRowLHSInf( row );
         const REAL newrhs = REAL( 1 - ncomplemented );
         if( newrhs != matrix.getRightHandSides()[row] )
            reductions.changeRowRHS( row, newrhs );
      }
      else
      {
         if( !matrix.getRowFlags()[row].test( RowFlag::kRhsInf ) )
            reductions.changeRowRHSInf( row );
         const REAL newlhs = REAL( ncomplemented - 1 );
         if( newlhs != matrix.getLeftHandSides()[row] )
            reductions.changeRowLHS( row, newlhs );
      }
   }

   for( int r2 : contained )
      reductions.markRowRedundant( cliquerows.getRow( r2 ) );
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

   if( ++ncalls >= maxcalls )
      this->setEnabled( false );

   const int ncols = problem.getNCols();
   std::int64_t work = 0;

   CliqueRows cliquerows;
   findCliqueRows( problem, num, cliquerows, work );
   if( cliquerows.getNRows() == 0 )
      return PresolveStatus::kUnchanged;
   cliquerows.build( 2 * ncols, work );

   ConflictGraph graph( ncols );
   if( options.verification_with_VeriPB )
   {
      // VeriPB must find the conflicts by propagating the current rows, but
      // the rows of the clique table may have been changed since it was filled
      const ConstraintMatrix<REAL>& matrix = problem.getConstraintMatrix();
      CliqueTable cliquetable;
      cliquetable.setNcols( ncols );
      for( int row = 0; row < matrix.getNRows(); ++row )
         for( bool use_left_side : { true, false } )
            problem.extract_cliques( matrix, row, num,
                                     problem.getVariableDomains(), cliquetable,
                                     use_left_side,
                                     options.clique_extraction_factor );
      buildConflictGraph( problem, cliquetable, graph, work );
   }
   else
      buildConflictGraph( problem, problem.getCliqueTable(), graph, work );
   graph.build( work );

   // a transaction for each row, as each extension and its removed rows are
   // valid without the others
   const Vec<int> order = cliquerows.getOrder();
   Vec<int> newlits;
   Vec<int> contained;
   Vec<REAL> coefficient( ncols, 0 );
   PresolveStatus result = PresolveStatus::kUnchanged;

   for( int idx = 0; idx < (int)order.size(); ++idx )
   {
      if( work > maxwork )
         break;
      if( ( idx & 255 ) == 0 &&
          this->is_interrupted( timer, options.tlim,
                                options.early_exit_callback ) )
         break;

      const int r = order[idx];
      if( cliquerows.isHandled( r ) )
         continue;
      cliquerows.setHandled( r );

      newlits.clear();
      if( cliquerows.getSize( r ) <= maxcliquerowsize )
         graph.extendClique( cliquerows.getLiterals( r ),
                             cliquerows.getSize( r ), maxcandidates, newlits,
                             work );
      cliquerows.findContained( r, newlits, contained, work );

      if( newlits.empty() && contained.empty() )
         continue;

      result = PresolveStatus::kReduced;
      nextended += newlits.empty() ? 0 : 1;
      nremoved += (int)contained.size();
      addTransaction( problem, cliquerows, r, newlits, contained, coefficient,
                      reductions );
   }

   return result;
}

} // namespace papilo

#endif
