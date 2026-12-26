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

#ifndef _PAPILO_PRESOLVERS_CLIQUE_MERGING_HPP_
#define _PAPILO_PRESOLVERS_CLIQUE_MERGING_HPP_

#include "papilo/Config.hpp"
#include "papilo/core/PresolveMethod.hpp"
#include "papilo/core/PresolveOptions.hpp"
#include "papilo/core/Problem.hpp"
#include "papilo/core/ProblemUpdate.hpp"
#include <algorithm>
#include <boost/sort/pdqsort/pdqsort.hpp>
#include <unordered_map>
#include <set>
#include <vector>
#if PAPILO_HAS_TBB
#include "papilo/misc/tbb.hpp"
#endif

namespace papilo
{

template <typename REAL>
class CliqueMerging : public PresolveMethod<REAL>
{
/* Clique Merging works with cliques; constraints with binary variables, such that one binary variable being one 
 * implies all others in the row being zero. We then construct a graph with every binary in a clique being represented
 * by a vertex, and each implication by an edge. We then seek to enlarge the already given cliques with a greedy clique
 * algorithm, if the enlarged clique then covers other cliques, they can be marked redundant.
 */

   int maxedgesparallel = 1000000;
   int maxedgessequential = 100000;
   int maxcliquesize = 100;
   int maxgreedycalls = 10000;
   int maxcalls = 1;
   int ncalls = 0;

 public:
   CliqueMerging() : PresolveMethod<REAL>()
   {
      this->setName( "cliquemerging" );
      this->setTiming( PresolverTiming::kMedium );
      this->setType( PresolverType::kIntegralCols );
      this->setEnabled(false);
   }

   void
   addPresolverParams( ParameterSet& paramSet ) override
   {
      paramSet.addParameter( "cliquemerging.maxedgesparallel",
                             "maximum number of edges when executed in parallel",
                             maxedgesparallel, 0, std::numeric_limits<int>::max());

      paramSet.addParameter( "cliquemerging.maxedgessequential",
                             "maximum number of edges when executed sequentially ",
                             maxedgessequential, 0, std::numeric_limits<int>::max());

      paramSet.addParameter( "cliquemerging.maxcliquesize",
                             "maximal size of cliques considered for clique merging",
                              maxcliquesize, 0, std::numeric_limits<int>::max());

      paramSet.addParameter( "cliquemerging.maxgreedycalls",
                             "maximum number of greedy clique calls in a single thread",
                             maxgreedycalls, 0, std::numeric_limits<int>::max());

      paramSet.addParameter( "cliquemerging.maxcalls",
                             "maximum number of calls to the clique merging presolver",
                             maxcalls, 1, std::numeric_limits<int>::max());
   }

   PresolveStatus
   execute( const Problem<REAL>& problem,
            const ProblemUpdate<REAL>& problemUpdate, const Num<REAL>& num,
            Reductions<REAL>& reductions, const Timer& timer,
            int& reason_of_infeasibility ) override;

   void
   setParameters( int maxEdgesParallel, int maxEdgesSequential,
                  int maxCliqueSize, int maxGreedyCalls, int maxCalls = 1 );

   private:
   PAPILO_NO_EXPORT
   std::pair<std::set<int>, Vec<int>>
   greedyClique( const ConstraintMatrix<REAL>& matrix,
                 const std::set<std::pair<int, int>>& edges,
                 const std::unordered_map<int, std::set<int>>& Neighbourhoodlists,
                 int clique );

   private:
   PAPILO_NO_EXPORT
   bool
   isCovered( const ConstraintMatrix<REAL>& matrix, int row,
              const std::set<int>& newClique );

   bool
   is_clique( const Problem<REAL>& problem, int row, const Num<REAL>& num );

};

#ifndef PAPILO_HEADER_ONLY
extern template class PAPILO_EXPORT_TEMPLATE CliqueMerging<double>;
extern template class PAPILO_EXPORT_TEMPLATE CliqueMerging<Quad>;
extern template class PAPILO_EXPORT_TEMPLATE CliqueMerging<Rational>;
#endif /* !PAPILO_HEADER_ONLY */

template <typename REAL>
std::pair<std::set<int>, Vec<int>>
CliqueMerging<REAL>::greedyClique(
    const ConstraintMatrix<REAL>& matrix,
    const std::set<std::pair<int, int>>& edges,
    const std::unordered_map<int, std::set<int>>& Neighbourhoodlists, int clique )
{/*
   std::cout << "\nStarting Greedy Clique: " ;
   std::cout << clique ;*/
   std::set<int> newClique;
   Vec<int> newVertices;
   newVertices.reserve(2* maxcliquesize );
   assert( clique >= 0 );
   assert( clique < matrix.getNRows() );
   assert( clique >= 0 );
   assert( clique < matrix.getNRows() );
   const auto rowvec = matrix.getRowCoefficients( clique );
   const auto indices = rowvec.getIndices();

   for( int vertexIndex = 0; vertexIndex < rowvec.getLength(); ++vertexIndex )
   {
      newClique.emplace( indices[vertexIndex] );
   }
   std::set<int> Neighbourhood = Neighbourhoodlists.at( *newClique.begin() );
   for( int potentialNewVertex : Neighbourhood )
   {
      if( newClique.find( potentialNewVertex ) != newClique.end() )
         continue;
      bool isIn = true;
      for( int otherMember : newClique )
      {
         if( edges.find( std::pair<int, int>{ potentialNewVertex,
                                              otherMember } ) == edges.end() )
         {
            isIn = false;
            break;
         }
      }
      if( isIn )
      {
         newClique.emplace( potentialNewVertex );
         newVertices.emplace_back( potentialNewVertex );
         if( newVertices.end() - newVertices.begin() >= 2*maxcliquesize )
         {
            break;
         }
      }
   }
   std::pair<std::set<int>, Vec<int>> output;
   output.first = newClique;
   output.second = newVertices;
   return output;
}

template <typename REAL>
bool
CliqueMerging<REAL>::isCovered( const ConstraintMatrix<REAL>& matrix,
                                int row, const std::set<int>& newClique )
{
   assert( row >= 0 );
   assert( row < matrix.getNRows() );
   const auto rowVec = matrix.getRowCoefficients( row );
   const auto rowInds = rowVec.getIndices();

   for( int vertexIndex = 0; vertexIndex < rowVec.getLength(); ++vertexIndex )
   {
      if( newClique.find( rowInds[vertexIndex] ) == newClique.end() )
         return false;
   }
   return true;
}

template <typename REAL>
void
CliqueMerging<REAL>::setParameters( int maxEdgesParallel, int maxEdgesSequential,
                                    int maxCliqueSize, int maxGreedyCalls, int maxCalls )
{
   maxedgesparallel = maxEdgesParallel;
   maxedgessequential = maxEdgesSequential;
   maxcliquesize = maxCliqueSize;
   maxgreedycalls = maxGreedyCalls;
   maxcalls = maxCalls;
}

template <typename REAL>
PresolveStatus
CliqueMerging<REAL>::execute( const Problem<REAL>& problem,
                              const ProblemUpdate<REAL>& problemUpdate,
                              const Num<REAL>& num,
                              Reductions<REAL>& reductions, const Timer& timer,
                              int& reason_of_infeasibility )
{ 
   PresolveStatus result = PresolveStatus::kUnchanged;

   // the extended cliques are not derived in the certificate
   if( problemUpdate.getPresolveOptions().verification_with_VeriPB )
      return result;

   const auto& matrix = problem.getConstraintMatrix();

   const auto lb = problem.getLowerBounds();

   const auto ub = problem.getUpperBounds();

   std::vector<RowFlags> rowFlags = matrix.getRowFlags();

   const int nrows = matrix.getNRows();

   Vec<int> Cliques;
   Cliques.reserve(maxedgesparallel);

   std::set<std::pair<int, int>> edges;

   std::unordered_map<int, std::set<int>> neighbourLists;

   std::set<int> Vertices;

   for( int row = 0; row < nrows; ++row )
   {
      assert( row >= 0 );
      assert( row < matrix.getNRows() );
      const auto cliqueRow = matrix.getRowCoefficients( row );
      const auto cliqueIndices = cliqueRow.getIndices();

      bool cliqueCheck = is_clique( problem, row, num );
      if( !matrix.isRowRedundant( row ) &&
          cliqueCheck && cliqueRow.getLength() < maxcliquesize )
      {
         Cliques.push_back( row );
         rowFlags[row].set( RowFlag::kClique );
         for( int col = 0; col < cliqueRow.getLength(); ++col )
         {
            int vertex = cliqueIndices[col];
            Vertices.emplace( vertex );
            if( neighbourLists.find( vertex ) == neighbourLists.end() )
            {
               std::set<int> neighOfCol;
               neighbourLists[vertex] = neighOfCol ;
            }
            for( int otherCol = 0; otherCol < col; ++otherCol )
            {
               int otherVertex = cliqueIndices[otherCol];
               edges.emplace( std::pair<int, int>{ otherVertex, vertex } );
               edges.emplace( std::pair<int, int>{ vertex, otherVertex } );
               neighbourLists[vertex].emplace( otherVertex );
               neighbourLists[otherVertex].emplace( vertex );
            }
         }
      }
      else
      {
         rowFlags[row].unset( RowFlag::kClique );
      }
#if PAPILO_HAS_TBB
      if( edges.size() > static_cast<long unsigned int>(maxedgesparallel) )
#else
      if( edges.size() > static_cast<long unsigned int>(maxedgessequential) )
#endif
         break;
   }

#if PAPILO_HAS_TBB
   tbb::combinable<Vec<int>> completedCliquesComb;
#else   
   Vec<int> completedCliques;
#endif

#if PAPILO_HAS_TBB
   tbb::combinable<Vec<std::pair<Vec<int>,Vec<int>>>> reductionResults;
   tbb::parallel_for(
       tbb::blocked_range<int>( 0, Cliques.end() - Cliques.begin() ),
       [&]( const tbb::blocked_range<int>& r )
       {
          for( int cliqueInd = r.begin(); cliqueInd != r.end(); ++cliqueInd )
#else
   for( int cliqueInd = 0; cliqueInd < Cliques.end() - Cliques.begin() ;
        ++cliqueInd )
#endif
      {
#if PAPILO_HAS_TBB
      Vec<int> completedCliques = completedCliquesComb.combine( [](const Vec<int>& a, const Vec<int>& b) {
         std::vector<int> result = a;
         result.insert(result.end(), b.begin(), b.end() );
         return result;
      } );
#endif
      int clique = Cliques[cliqueInd];
      if( cliqueInd > maxgreedycalls )      
         break;
      if( std::find( completedCliques.begin(), completedCliques.end(),
                     clique ) != completedCliques.end() )
         continue;

      const std::pair<std::set<int>, Vec<int>> resultOfSearch =
          greedyClique( matrix, edges, neighbourLists, clique );

      const std::set<int> newClique = resultOfSearch.first;

      const Vec<int> newVertices = resultOfSearch.second;

#if PAPILO_HAS_TBB
      std::pair<Vec<int>,Vec<int>> reductionResult;
      reductionResult.first = newVertices ;
      reductionResult.first.push_back( clique );
#endif

      Vec<int> coveredCliques;
      for( int cl = 0; cl < Cliques.end() - Cliques.begin(); ++cl )
      {
         if( cl != cliqueInd && isCovered( matrix, Cliques[cl], newClique ) )
         {
            coveredCliques.push_back( cl );
            completedCliques.push_back( Cliques[cl] );
         }
      }

#if PAPILO_HAS_TBB
      reductionResult.second = coveredCliques;
#endif


      if( coveredCliques.end() - coveredCliques.begin() > 0 )
      {

#if PAPILO_HAS_TBB
         reductionResults.local().push_back( reductionResult );
#else

         result = PresolveStatus::kReduced;
         TransactionGuard<REAL> tg{ reductions };
         for( std::set<int>::iterator vertexIndex = newClique.begin();
              vertexIndex != newClique.end(); ++vertexIndex )
         {
            reductions.lockCol( *vertexIndex );
            reductions.lockColBounds( *vertexIndex );
         }
         for( int covRow = 0;
              covRow < coveredCliques.end() - coveredCliques.begin(); ++covRow )
         {
            reductions.lockRow( Cliques[coveredCliques[covRow]] );
         }
         reductions.lockRow( clique );
         assert( clique >= 0 );
         assert( clique < matrix.getNRows() );
         auto rowVector = matrix.getRowCoefficients( clique );
         auto rowValues = rowVector.getValues();
         auto rowInds = rowVector.getIndices();
         auto val = rowValues[0] * ( ub[rowInds[0]] - abs( lb[rowInds[0]] ) );
         for( int vertexIndex = 0;
              vertexIndex < newVertices.end() - newVertices.begin();
              ++vertexIndex )
         {
            reductions.changeMatrixEntry(
                clique, newVertices[vertexIndex],
                val * ( ub[newVertices[vertexIndex]] -
                        lb[newVertices[vertexIndex]] ) );
            assert( !num.isEq( val * ( ub[newVertices[vertexIndex]] -
                                       lb[newVertices[vertexIndex]] ),
                               0.0 ) );
         }
         for( int row = 0; row < coveredCliques.end() - coveredCliques.begin();
              ++row )
         {
            reductions.markRowRedundant( Cliques[coveredCliques[row]] );
         }
#endif
      }
   }
#if PAPILO_HAS_TBB
   });
   Vec<std::pair<Vec<int>,Vec<int>>> reductionResultsComb = reductionResults.combine( 
      [](const Vec<std::pair<Vec<int>,Vec<int>>>& a, const Vec<std::pair<Vec<int>,Vec<int>>>& b) {
      Vec<std::pair<Vec<int>,Vec<int>>> result = a;
      result.insert(result.end(), b.begin(), b.end() );
      return result;
   } );
   boost::sort::pdqsort(reductionResultsComb.begin(), reductionResultsComb.end());
   for( int reductionindex = 0; reductionindex < reductionResultsComb.end() - reductionResultsComb.begin(); ++reductionindex )
   {
      result = PresolveStatus::kReduced;
      TransactionGuard<REAL> tg{ reductions };
      Vec<int> covCliques = reductionResultsComb[reductionindex].second;
      int clique = reductionResultsComb[reductionindex].first.back();
      Vec<int> newVertices = reductionResultsComb[reductionindex].first;
      auto cliqueRow = matrix.getRowCoefficients( clique );
      auto cliqueIndices = cliqueRow.getIndices();
      for( int cliqueIndex = 0; cliqueIndex < cliqueRow.getLength(); ++cliqueIndex )
      {
         reductions.lockCol( cliqueIndices[cliqueIndex] );
         reductions.lockColBounds( cliqueIndices[cliqueIndex] );
      }
      for( int vertexIndex = 0; vertexIndex < newVertices.end() - newVertices.begin() - 1; ++vertexIndex )
      {
         reductions.lockCol( newVertices[vertexIndex] );
         reductions.lockColBounds( newVertices[vertexIndex] );
      }
      for( int rowIndex = 0; rowIndex < covCliques.end() - covCliques.begin(); ++rowIndex )
      {
         reductions.lockRow( Cliques[covCliques[rowIndex]] );
      }
      reductions.lockRow( clique );
      auto rowVector = matrix.getRowCoefficients( clique );
      auto rowValues = rowVector.getValues();
      auto rowInds = rowVector.getIndices();
      auto val = rowValues[0] * ( ub[rowInds[0]] - abs( lb[rowInds[0]] ) );
      for( int vertexIndex = 0;
            vertexIndex < newVertices.end() - newVertices.begin() - 1;
            ++vertexIndex )
      { 
         reductions.changeMatrixEntry(
            clique, newVertices[vertexIndex],
            val * ( ub[newVertices[vertexIndex]] -
                    lb[newVertices[vertexIndex]] ) );
      }
      for( int row = 0; row < covCliques.end() - covCliques.begin();
         ++row )
         {reductions.markRowRedundant( Cliques[covCliques[row]] );}
   }
#endif
   if (++ncalls == maxcalls)
      this->setEnabled( false );
   
   return result;
}

template<typename REAL>
bool
CliqueMerging<REAL>::is_clique(const Problem<REAL> &problem, int row, const Num<REAL> &num) {
   const auto& matrix = problem.getConstraintMatrix();
   const auto& variable_domains = problem.getVariableDomains();
   const RowFlags rowFlag = matrix.getRowFlags()[row];
   bool rhsClique = true;
   bool lhsClique = true;
   bool SOS1 = false;
   bool equation = false;
   if (rowFlag.test(RowFlag::kRhsInf))
      rhsClique = false;
   if (rowFlag.test(RowFlag::kLhsInf))
      lhsClique = false;
   if (!lhsClique && !rhsClique)
      return false;
   auto rowvec = matrix.getRowCoefficients(row);
   if (rowvec.getLength() <= 1 || rowFlag.test(RowFlag::kRedundant))
      return false;
   REAL minvalue = std::numeric_limits<REAL>::infinity();
   REAL maxvalue = -std::numeric_limits<REAL>::infinity();
   for (int j = 0; j < rowvec.getLength(); ++j) {
      int col = rowvec.getIndices()[j];
      if (!variable_domains.flags[col].test(ColFlag::kIntegral))
         return false;
      REAL coeff = rowvec.getValues()[j];
      REAL lb = variable_domains.lower_bounds[col];
      REAL ub = variable_domains.upper_bounds[col];
      if (!num.isEq(ub, 1))
         SOS1 = true;
      if (rhsClique && ((num.isEq(0, lb) && num.isLT(0, coeff)) ||
                        (num.isEq(0, ub) && num.isGT(0, coeff)))) {
         lhsClique = false;
         if (!(num.isGT(minvalue + abs(coeff),
                        matrix.getRightHandSides()[row]) &&
               num.isLE(abs(coeff), matrix.getRightHandSides()[row])))
            rhsClique = false;
         else if (num.isLT(abs(coeff), minvalue))
            minvalue = abs(coeff);
      } else if (lhsClique &&
                 ((num.isEq(0, ub) && num.isLT(0, coeff)) ||
                  (num.isEq(0, lb) && num.isGT(0, coeff)))) {
         rhsClique = false;
         if (!(num.isLT(maxvalue - abs(coeff),
                        matrix.getLeftHandSides()[row]) &&
               num.isGE(-abs(coeff), matrix.getLeftHandSides()[row])))
            lhsClique = false;
         else if (num.isGT(-abs(coeff), maxvalue))
            maxvalue = -abs(coeff);
      } else
         return false;
      if ((!lhsClique && !rhsClique) || SOS1)
         return false;
   }
   if ((rhsClique && num.isGT(matrix.getLeftHandSides()[row], 0.0)) || (lhsClique && num.isLT(
                                                                           matrix.getRightHandSides()[row], 0.0)))
      equation = true;
   return !equation && !SOS1;
}


} // namespace papilo

#endif
