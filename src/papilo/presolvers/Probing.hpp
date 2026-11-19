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

#ifndef _PAPILO_PRESOLVERS_PROBING_HPP_
#define _PAPILO_PRESOLVERS_PROBING_HPP_

#include "papilo/Config.hpp"
#include "papilo/core/CliqueProbingView.hpp"
#include "papilo/core/PresolveMethod.hpp"
#include "papilo/core/ProbingView.hpp"
#include "papilo/core/Problem.hpp"
#include "papilo/core/ProblemUpdate.hpp"
#include "papilo/misc/Array.hpp"
#include "papilo/misc/Hash.hpp"
#include "papilo/misc/Vec.hpp"
#include "papilo/misc/compress_vector.hpp"
#include "papilo/misc/Timer.hpp"
#include <iostream>
#include <algorithm>
#include <atomic>
#include <boost/functional/hash.hpp>
#include <set>
#include <tuple>
#ifdef PAPILO_TBB
#include "papilo/misc/tbb.hpp"
#endif

namespace papilo
{

const static int DEFAULT_MAX_BADGE_SIZE = -1;

template <typename REAL>
class Probing : public PresolveMethod<REAL>
{
   Vec<int> nprobed;
   Vec<int> nprobedcliques;
   int unsuccessfulcliqueprobing = 0;
   double clique_probing_time = 0.0;
   int maxinitialbadgesize = 1000;
   int minbadgesize = 10;
   int max_badge_size = DEFAULT_MAX_BADGE_SIZE;
   bool propagate_cliques = true;
   double mincontdomred = 0.3;
   int maxCliqueLength = 150;
   int max_probed_clique_vars = 3000;
   int clique_work_per_row = 10;
   int ratiocoveredcliquevars = 10;
   int initialbatchsize = 4;
   int cliquereductionfactor = 3;
   int minabortedvariables = 0;
   int numcliquefails = 3;

 public:
   Probing() : PresolveMethod<REAL>()
   {
      this->setName( "probing" );
      this->setTiming( PresolverTiming::kExhaustive );
      this->setType( PresolverType::kIntegralCols );
   }

   void
   compress( const Vec<int>& rowmap, const Vec<int>& colmap ) override
   {
      assert( colmap.size() == nprobed.size() );
      compress_vector( colmap, nprobed );
      Message::debug( this,
                      "compress was called, compressed nprobed vector from "
                      "size {} to size {}\n",
                      colmap.size(), nprobed.size() );
   }

   bool
   initialize( const Problem<REAL>& problem,
               const PresolveOptions& presolveOptions ) override
   {
      nprobed.clear();
      nprobedcliques.clear();
      unsuccessfulcliqueprobing = 0;
      nprobed.resize( problem.getNCols(), 0 );
      nprobedcliques.resize( problem.getCliqueTable().nCliques(), 0 );

      Message::debug( this, "initialized nprobed vector to size {}\n",
                      nprobed.size() );

      return true;
   }

   void
   addPresolverParams( ParameterSet& paramSet ) override
   {
      paramSet.addParameter( "probing.maxinitialbadgesize",
                             "maximum number of probing candidates probed in "
                             "the first badge of candidates",
                             maxinitialbadgesize, 1 );

      paramSet.addParameter( "probing.minbadgesize",
                             "minimum number of probing candidates probed in "
                             "a single badge of candidates",
                             minbadgesize, 1 );

      paramSet.addParameter( "probing.maxbadgesize",
                             "maximal number of probing candidates probed in "
                             "a single badge of candidates (-1, 0: unlimited)",
                             max_badge_size, DEFAULT_MAX_BADGE_SIZE );

      paramSet.addParameter( "probing.propagate_cliques",
                       "should the clique table be used for propagation",
                       propagate_cliques );

      paramSet.addParameter(
          "probing.mincontdomred",
          "minimum fraction of domain that needs to be reduced for continuous "
          "variables to accept a bound change in probing",
          mincontdomred, 0.0, 1.0 );

      paramSet.addParameter( "probing.maxCliqueLength",
                             "maximal size of cliques that are probed on ",
                             maxCliqueLength, 150 );

      paramSet.addParameter( "probing.max_probed_clique_vars",
                             "maximal number of variables in cliques that are probed on ",
                             max_probed_clique_vars, 3000 );

      paramSet.addParameter( "probing.clique_work_per_row",
                             "maximal number of nonzeros per row of the problem in the columns of the probed cliques ",
                             clique_work_per_row, 1 );

      paramSet.addParameter( "probing.ratiocoveredcliquevars",
                             "maximal ratio of variables in clique that are also covered by other probed cliques ",
                             ratiocoveredcliquevars, 2 );

      paramSet.addParameter( "probing.initialbatchsize",
                             "initial number of probed cliques ",
                             initialbatchsize, 2 );

      paramSet.addParameter( "probing.cliquereductionfactor",
                             "number of reductions per variable in probed clique to deem clique probing successful ",
                             cliquereductionfactor, 3 );

      paramSet.addParameter( "probing.minabortedvariables",
                             "minimum number of variables left in clique before we consider abort probing on the clique",
                             minabortedvariables, 0 );

      paramSet.addParameter( "probing.numcliquefails",
                             "number of times clique probing may fail before being disabled",
                             numcliquefails, -1 );
   }

   PresolveStatus
   execute( const Problem<REAL>& problem,
            const ProblemUpdate<REAL>& problemUpdate, const Num<REAL>& num,
            Reductions<REAL>& reductions, const Timer& timer,
            int& reason_of_infeasibility ) override;

   bool
   isBinaryVariable( REAL upper_bound, REAL lower_bound, int column_size,
                     const Flags<ColFlag>& colFlag ) const;

   void
   set_max_badge_size( int val );

   void set_propagate_cliques( bool val );

   void
   set_numcliquefails(int val)
   {
      this->numcliquefails = val;
   }

   void
   set_initialbatchsize(int val)
   {
      this->initialbatchsize = val;
   }

   void
   set_ratiocoveredcliquevars(int val)
   {
      this->ratiocoveredcliquevars = val;
   }
};

#ifdef PAPILO_USE_EXTERN_TEMPLATES
extern template class Probing<double>;
extern template class Probing<Quad>;
extern template class Probing<Rational>;
#endif

template <typename REAL>
PresolveStatus
Probing<REAL>::execute( const Problem<REAL>& problem,
                        const ProblemUpdate<REAL>& problemUpdate,
                        const Num<REAL>& num, Reductions<REAL>& reductions,
                        const Timer& timer, int& reason_of_infeasibility )
{
   if( problem.getNumIntegralCols() == 0 )
      return PresolveStatus::kUnchanged;

   const auto& domains = problem.getVariableDomains();
   const Vec<REAL>& lower_bounds = domains.lower_bounds;
   const Vec<REAL>& upper_bounds = domains.upper_bounds;
   const Vec<ColFlags>& cflags = domains.flags;

   const auto& consMatrix = problem.getConstraintMatrix();
   const auto& lhs = consMatrix.getLeftHandSides();
   const auto& rhs = consMatrix.getRightHandSides();
   const Vec<RowFlags>& rowFlags = consMatrix.getRowFlags();
   const auto& activities = problem.getRowActivities();
   const int ncols = problem.getNCols();
   const Vec<int>& colsize = consMatrix.getColSizes();
   const auto& colperm = problemUpdate.getRandomColPerm();

   const int nrows = problem.getNRows();
   const CliqueTable& cliqueTable = problem.getCliqueTable();
   const int ncliques = cliqueTable.nCliques();
   double clique_phase_seconds = 0.0;
   Timer clique_phase_timer( clique_phase_seconds );
   std::cout << "\nCliques at the start of clique probing:" << ncliques << "\n";
   // (clique index in the clique table, (score, is equation))
   Vec<std::pair<int,std::pair<int,bool>>> cliques;
   cliques.reserve( ncliques );
   // literals of the loaded cliques without the removed columns, indexed by
   // the clique index in the clique table
   Vec<Vec<int>> cliqueLits;
   Vec<int> probing_cands;
   probing_cands.reserve( ncols );

   if( unsuccessfulcliqueprobing <= numcliquefails && cliqueTable.ncols() == ncols )
   {
      cliqueLits.resize( ncliques );
      for( int cl = 0; cl < ncliques; ++cl )
      {
         const auto clique = cliqueTable.getClique( cl );
         Vec<int>& lits = cliqueLits[cl];
         lits.reserve( clique.size() );
         for( const int lit : clique )
         {
            const int col = varFromLit( lit, ncols ).first;
            assert( col >= 0 && col < ncols );
            if( cliqueTable.isColumnRemoved( col ) )
               continue;
            assert( cflags[col].test( ColFlag::kIntegral ) &&
                    !cflags[col].test( ColFlag::kLbInf, ColFlag::kUbInf ) &&
                    lower_bounds[col] >= 0 && upper_bounds[col] <= 1 );
            if( !isBinaryVariable( upper_bounds[col], lower_bounds[col],
                                   colsize[col], cflags[col] ) )
               continue;
            lits.push_back( lit );
         }
         const int cliquelen = static_cast<int>( lits.size() );
         if( cliquelen <= 1 || cliquelen >= maxCliqueLength )
         {
            lits.clear();
            continue;
         }
         const bool removedlits = cliquelen != static_cast<int>( clique.size() );
         cliques.emplace_back(
             cl, std::make_pair( 0, cliqueTable.cliqueIsEqual( cl ) && !removedlits ) );
      }
   }

   for( int i = 0; i != ncols; ++i )
   {
      if( isBinaryVariable( upper_bounds[i], lower_bounds[i], colsize[i],
                            cflags[i] ) )
         probing_cands.push_back( i );
   }


   if( probing_cands.empty() )
      return PresolveStatus::kUnchanged;

   Array<std::atomic_int> probing_scores( ncols );

   for( int i = 0; i != ncols; ++i )
      probing_scores[i].store( 0, std::memory_order_relaxed );

   if( nprobed.empty() )
   {
      nprobed.resize( size_t( ncols ), 0 );

      assert( static_cast<int>( nprobed.size() ) == ncols );
      assert( std::all_of( nprobed.begin(), nprobed.end(),
                           []( int n ) { return n == 0; } ) );
   }

   //TODO: think about this
   if( unsuccessfulcliqueprobing <= numcliquefails )
   {
      // the clique table may have been compressed in the meantime
      if( static_cast<int>( nprobedcliques.size() ) != ncliques )
         nprobedcliques.assign( static_cast<size_t>(ncliques), 0 );
   }

#ifdef PAPILO_TBB
   tbb::parallel_for(
       tbb::blocked_range<int>( 0, problem.getNRows() ),
       [&]( const tbb::blocked_range<int>& r )
       {
          Vec<std::pair<REAL, int>> binary_variables_in_row;
          for( int row = r.begin(); row != r.end(); ++row )
#else
   Vec<std::pair<REAL, int>> binary_variables_in_row;
   for( int row = 0; row != problem.getNRows(); ++row )
#endif
          {
             if( consMatrix.isRowRedundant( row ) )
                continue;

             if( ( activities[row].ninfmin != 0 ||
                   rowFlags[row].test( RowFlag::kRhsInf ) ) &&
                 ( activities[row].ninfmax != 0 ||
                   rowFlags[row].test( RowFlag::kLhsInf ) ) )
                continue;
             assert( row >= 0 && row < nrows );
             auto rowvec = consMatrix.getRowCoefficients( row );
             const int* colinds = rowvec.getIndices();
             const REAL* rowvals = rowvec.getValues();
             const int rowlen = rowvec.getLength();

             binary_variables_in_row.reserve( rowlen );

             for( int i = 0; i != rowlen; ++i )
             {
                int c = colinds[i];
                if( isBinaryVariable( upper_bounds[c], lower_bounds[c],
                                      colsize[c], cflags[c] ) )
                   binary_variables_in_row.emplace_back( rowvals[i], c );
             }

             const int nbinvarsrow =
                 static_cast<int>( binary_variables_in_row.size() );

             if( nbinvarsrow == 0 )
                continue;

             boost::sort::pdqsort( binary_variables_in_row.begin(),
                      binary_variables_in_row.end(),
                      []( const std::pair<REAL, int>& a,
                          const std::pair<REAL, int>& b )
                      { return abs( a.first ) > abs( b.first ); } );

             for( int i = 0; i < nbinvarsrow; ++i )
             {
                // TODO: wouldn't be simpler: calculate minimplcoef, if greater
                // equals than abs, then discard
                int col = binary_variables_in_row[i].second;
                REAL abscoef = abs( binary_variables_in_row[i].first );
                REAL minimplcoef = abscoef;

                if( activities[row].ninfmin == 0 &&
                    !rowFlags[row].test( RowFlag::kRhsInf ) )
                   minimplcoef = std::min(
                       minimplcoef,
                       REAL( rhs[row] - activities[row].min - abscoef ) );

                if( activities[row].ninfmax == 0 &&
                    !rowFlags[row].test( RowFlag::kLhsInf ) )
                   minimplcoef =
                       std::min( minimplcoef, REAL( activities[row].max -
                                                    abscoef - lhs[row] ) );

                if( num.isFeasLE( abscoef, minimplcoef ) )
                   break;

                int nimplbins = 0;
                for( int j = i + 1; j != nbinvarsrow; ++j )
                {
                   if( num.isFeasGT( abs( binary_variables_in_row[j].first ),
                                     minimplcoef ) )
                      ++nimplbins;
                   else
                      break;
                }

                if( nimplbins != 0 )
                   probing_scores[col].fetch_add( nimplbins,
                                                  std::memory_order_relaxed );
                else
                   break;
             }

             binary_variables_in_row.clear();
          }

#ifdef PAPILO_TBB
       } );
#endif

   Vec<std::pair<int,bool>> probingCliques;

   if( unsuccessfulcliqueprobing <= numcliquefails )
   {
#ifdef PAPILO_TBB
      tbb::parallel_for(
      tbb::blocked_range<int>( 0, cliques.end() - cliques.begin() ),
      [&]( const tbb::blocked_range<int>& r ) {
      for( int clique = r.begin(); clique != r.end(); ++clique )
#else
      for( int clique = 0; clique < cliques.end() - cliques.begin(); ++clique )
#endif
      {
         assert( cliques[clique].first >= 0 && cliques[clique].first < ncliques );
         const Vec<int>& cliquelits = cliqueLits[cliques[clique].first];
         for( const int lit : cliquelits )
         {
            const int col = varFromLit( lit, ncols ).first;
            cliques[clique].second.first += probing_scores[col];
            assert( isBinaryVariable( problem.getUpperBounds()[col], problem.getLowerBounds()[col],
            problem.getColSizes()[col], problem.getColFlags()[col]  ));
         }
         cliques[clique].second.first = cliques[clique].second.first
         / ( static_cast<int>( cliquelits.size() ) * ( nprobedcliques[cliques[clique].first] + 1 ) ) ;
      }
#ifdef PAPILO_TBB
      } );
#endif

      boost::sort::pdqsort( cliques.begin(), cliques.end(),
      []( const std::pair<int,std::pair<int,bool>>& clique1, const std::pair<int,std::pair<int,bool>>& clique2 )
      {
         return clique1.second.first > clique2.second.first ;
      } );

      int cliquevars = 0;
      int64_t cliquework = 0;
      Vec<bool> probedCliqueVars(ncols, false);
      probingCliques.reserve( cliques.end() - cliques.begin() );
      for( int clique = 0; clique < static_cast<int>(cliques.end() - cliques.begin()); ++clique )
      {
         assert( cliques[clique].first >= 0 && cliques[clique].first < ncliques );
         const Vec<int>& cliquelits = cliqueLits[cliques[clique].first];
         const int cliquelen = static_cast<int>( cliquelits.size() );
         int covered = 0;
         for( int ind = 0; ind < cliquelen && ratiocoveredcliquevars * covered <= cliquelen; ++ind )
         {
            if( probedCliqueVars[varFromLit( cliquelits[ind], ncols ).first] )
               covered += 1;
         }
         if( ratiocoveredcliquevars * covered <= cliquelen )
         {
            probingCliques.emplace_back( cliques[clique].first, cliques[clique].second.second );
            for( const int lit : cliquelits )
            {
               const int col = varFromLit( lit, ncols ).first;
               if( !probedCliqueVars[col] )
               {
                  probedCliqueVars[col] = true;
                  cliquevars += 1;
                  cliquework += colsize[col];
               }
            }
         }
         if( cliquevars > max_probed_clique_vars ||
             cliquework > static_cast<int64_t>( clique_work_per_row ) *
                              problem.getNRows() )
         {
            break;
         }
      }
   }

   std::set<int> probedvars;
   std::atomic_bool infeasible{ false };
   std::atomic_int infeasible_variable{ -1 };
   int batchend = 0;
   int totalnumpropagations = 0;
   int nprobedvars = 0;
   Vec<CliqueProbingSubstitution<REAL>> cliquesubstitutions;
   Vec<CliqueProbingBoundChg<REAL>> cliqueBoundChanges;
   int ncliquefixings = 0;
   int ncliqueboundchgs = 0;
   int ncliquesubstitutions = 0;
   int ncliquesidechgs = 0;
   int64_t amountofwork = 0;
#ifdef PAPILO_TBB
   Vec<int> change_to_equation_comb;
#endif

      HashMap<std::pair<int, int>, int, boost::hash<std::pair<int, int>>> cliqueSubstitutionsPos;
      Vec<int> cliqueBoundPos( size_t( 2 * ncols ), 0 );
      cliqueBoundChanges.reserve( ncols );

#ifdef PAPILO_TBB

      tbb::combinable<Vec<CliqueProbingBoundChg<REAL>>> clique_probing_bound_changes;
      tbb::combinable<Vec<CliqueProbingSubstitution<REAL>>> clique_probing_subs;
      tbb::combinable<Vec<int>> change_to_equation;
      tbb::combinable<int> amounts_of_work;
#else
      Vec<CliqueProbingBoundChg<REAL>> clique_probing_bound_changes;
      Vec<CliqueProbingSubstitution<REAL>> clique_probing_subs;
      Vec<int> change_to_equation;
#endif
   Vec<int> finalinds( static_cast<int>(probingCliques.end() - probingCliques.begin()), 0 );

   bool earlycliqueabort = false;

   if( unsuccessfulcliqueprobing <= numcliquefails )
   {
      auto propagate_cliques = [&]( int cliquestart, int cliqueend )
      {
#ifdef PAPILO_TBB
         tbb::enumerable_thread_specific<int> numpropagations(0);
         tbb::parallel_for( tbb::blocked_range<int>( cliquestart, cliqueend ),
         [&]( const tbb::blocked_range<int>& r )
         {
            for( int i = r.begin(); i < r.end(); ++i )
#else
            int numpropagations = 0;
            for( int i = cliquestart; i < cliqueend; ++i )
#endif
            {
               int clique = probingCliques[i].first;
               assert( clique >= 0 && clique < ncliques );
               const Vec<int>& cliquelits = cliqueLits[clique];
               for( const int lit : cliquelits )
               {
                  nprobed[varFromLit( lit, ncols ).first] +=1;
               }
               nprobedcliques[clique] += 1;
               CliqueProbingView<REAL> local_clique_probing_view( problem, num );
               local_clique_probing_view.setMinContDomRed( mincontdomred );


               if( infeasible.load( std::memory_order_relaxed ) )
                  break;

               std::tuple<bool,bool,int> cliqueProbingResult = local_clique_probing_view.probeClique(clique, cliquelits, static_cast<int>( cliquelits.size() ),
                  probing_cands, probingCliques[i].second, probing_scores, colsize, colperm, nprobed, cliquereductionfactor,
                  minabortedvariables );


               bool globalInfeasible = std::get<0>(cliqueProbingResult);
               finalinds[i] = std::get<2>(cliqueProbingResult);
               if( std::get<1>(cliqueProbingResult) && !probingCliques[i].second )
               {
#ifdef PAPILO_TBB
                  change_to_equation.local().emplace_back( clique );
#else
                  change_to_equation.emplace_back( clique );
#endif
               }
               if( !globalInfeasible )
                  globalInfeasible = local_clique_probing_view.analyzeImplications();
               if( globalInfeasible )
                     {
                        local_clique_probing_view.resetClique();
                        infeasible.store( true, std::memory_order_relaxed );
                        infeasible_variable.store( varFromLit( cliquelits[0], ncols ).first );
                        break;
                     }
#ifdef PAPILO_TBB
               numpropagations.local() += local_clique_probing_view.getNumPropagations();
               amounts_of_work.local() += local_clique_probing_view.getAmountOfWork();
#else
               numpropagations += local_clique_probing_view.getNumPropagations();
               amountofwork += local_clique_probing_view.getAmountOfWork();
#endif
               local_clique_probing_view.clearAmountOfWork();
               local_clique_probing_view.resetClique();
               Vec<CliqueProbingBoundChg<REAL>> local_bound_chgs = local_clique_probing_view.getProbingBoundChanges();
               Vec<CliqueProbingSubstitution<REAL>> local_subs = local_clique_probing_view.getProbingSubstitutions();
#ifdef PAPILO_TBB
               clique_probing_bound_changes.local().insert(clique_probing_bound_changes.local().end(),
                  local_bound_chgs.begin(), local_bound_chgs.end() );
               clique_probing_subs.local().insert(clique_probing_subs.local().end(),
                  local_subs.begin(), local_subs.end() );
#else
               clique_probing_bound_changes.insert(clique_probing_bound_changes.end(),
                  local_bound_chgs.begin(), local_bound_chgs.end() );
               clique_probing_subs.insert(clique_probing_subs.end(),
                  local_subs.begin(), local_subs.end() );
#endif
            }
#ifdef PAPILO_TBB
         } );
      totalnumpropagations += std::accumulate(numpropagations.begin(), numpropagations.end(), 0);
#else
      totalnumpropagations += numpropagations;
#endif
      };

      int batchsize = initialbatchsize;
      int batchstart = 0;
      batchend = std::min(batchstart + batchsize, static_cast<int>(probingCliques.end() - probingCliques.begin()));
      bool successlasttime = true;
      int prevcliquebc = 0;
      int prevcliquesubs = 0;
      int prevnumpropagations = 0;
      int64_t prevamountofwork = 0;
      Vec<int> boundscanstamp( size_t( 2 * ncols ), 0 );
      int boundscanepoch = 0;

      while( batchstart < static_cast<int>(probingCliques.end() - probingCliques.begin()) )
      {
         propagate_cliques( batchstart, std::min(batchend, static_cast<int>(probingCliques.end() - probingCliques.begin())) );
         int numcliquesubs = 0;
#ifdef PAPILO_TBB
         int numcliquereductions = 0;
         clique_probing_subs.combine_each([&numcliquesubs](
            Vec<CliqueProbingSubstitution<REAL>>& clique_probing_substitutions_local) {
            numcliquesubs += static_cast<int>(clique_probing_substitutions_local.size());
         });
         amounts_of_work.combine_each([&amountofwork]( int work )
         {
            amountofwork += work;
         });
         amounts_of_work.clear();
         ++boundscanepoch;
         int ndistinctcliquebc = 0;
         clique_probing_bound_changes.combine_each(
            [&ndistinctcliquebc, &boundscanstamp, boundscanepoch](
               Vec<CliqueProbingBoundChg<REAL>>& clique_probing_bound_changes_local )
            {
               for( const CliqueProbingBoundChg<REAL>& boundChg :
                       clique_probing_bound_changes_local )
               {
                  const size_t key =
                      2 * static_cast<size_t>( boundChg.col ) + boundChg.upper;
                  if( boundscanstamp[key] != boundscanepoch )
                  {
                     boundscanstamp[key] = boundscanepoch;
                     ++ndistinctcliquebc;
                  }
               }
            });
         const int deltacliquebc = ndistinctcliquebc - prevcliquebc;
         const int deltacliquesubs = numcliquesubs - prevcliquesubs;
         const int deltanumpropagations =
             totalnumpropagations - prevnumpropagations;
         const int64_t deltaamountofwork = amountofwork - prevamountofwork;
         prevcliquebc = ndistinctcliquebc;
         prevcliquesubs = numcliquesubs;
         prevnumpropagations = totalnumpropagations;
         prevamountofwork = amountofwork;
         numcliquereductions = deltacliquebc + deltacliquesubs;
         if( infeasible || numcliquereductions
            <= deltanumpropagations * cliquereductionfactor )
#else
         numcliquesubs = static_cast<int>(clique_probing_subs.size());
         ++boundscanepoch;
         int ndistinctcliquebc = 0;
         for( const CliqueProbingBoundChg<REAL>& boundChg :
                 clique_probing_bound_changes )
         {
            const size_t key =
                2 * static_cast<size_t>( boundChg.col ) + boundChg.upper;
            if( boundscanstamp[key] != boundscanepoch )
            {
               boundscanstamp[key] = boundscanepoch;
               ++ndistinctcliquebc;
            }
         }
         const int deltacliquebc = ndistinctcliquebc - prevcliquebc;
         const int deltacliquesubs = numcliquesubs - prevcliquesubs;
         const int deltanumpropagations =
             totalnumpropagations - prevnumpropagations;
         const int64_t deltaamountofwork = amountofwork - prevamountofwork;
         prevcliquebc = ndistinctcliquebc;
         prevcliquesubs = numcliquesubs;
         prevnumpropagations = totalnumpropagations;
         prevamountofwork = amountofwork;
         if( infeasible || (deltacliquebc + deltacliquesubs)
            <= deltanumpropagations * cliquereductionfactor )
#endif
         {
            if( deltaamountofwork <= 0 ||
                ( static_cast<double>(deltanumpropagations) * consMatrix.getNnz()
            * ( 1 + deltacliquebc + deltacliquesubs ) )
                    / static_cast<double>(deltaamountofwork) < 0.5 )
            {
               earlycliqueabort = true;
               break;
            }
            if( amountofwork > std::max<int64_t>(
                    static_cast<int64_t>( consMatrix.getNnz() ) * 2, 10000 ) ||
                amountofwork > std::max<int64_t>(
                    static_cast<int64_t>( problem.getNRows() ) * 2000, 10000 ) )
            {
               earlycliqueabort = true;
               break;
            }
            if( !successlasttime )
               break;
            else
            {
               successlasttime = false;
               batchstart = batchend;
               batchsize /= 2;
               batchend = batchstart + batchsize;
            }
         }
         else
         {
            successlasttime = true;
            batchstart = batchend;
            batchsize *= 2;
            batchend = batchstart + batchsize;
         }
      }
      if( infeasible )
      {
         reason_of_infeasibility =
             infeasible_variable.load( std::memory_order_relaxed );

         return PresolveStatus::kInfeasible;
      }
      for( int clique = 0; clique < std::min(batchend, static_cast<int>(probingCliques.end() - probingCliques.begin())); ++clique )
      {
         const Vec<int>& cliquelits = cliqueLits[probingCliques[clique].first];
         for( int ind = 0; ind < finalinds[clique]; ++ind )
         {
            const int col = varFromLit( cliquelits[ind], ncols ).first;
            probing_scores[col] = -100000;
            probedvars.emplace( col );
         }
         nprobedvars += finalinds[clique];
      }

      ncliquesubstitutions = -cliquesubstitutions.size();

#ifdef PAPILO_TBB
      change_to_equation_comb = change_to_equation.combine(
         [](const Vec<int>& a, const Vec<int>& b) {
         Vec<int> result = a;
         result.insert(result.end(), b.begin(), b.end() );
         return result;
      } );
#else
      Vec<int>& change_to_equation_comb = change_to_equation;
#endif
      // change_to_equation contains cliques of the clique table, where at
      // least one literal must be true. Since the clique may only be a part of
      // its corresponding row (e.g., a clique extracted from a knapsack row),
      // the row can not simply be changed to an equation. Instead, at least
      // one literal l of the clique is true and hence the activity of the row
      // is at least minact + min_l delta(l), where delta(l) is the increase of
      // the minimal activity if l is true. Analogously, the activity is at
      // most maxact - min_l delta'(l).
      // Additionally, the clique is upgraded to an equation in the clique
      // table. This is the only place modifying the clique table during
      // presolving and it is executed sequentially, hence it is safe to cast
      // the constness away.
      Vec<std::pair<int, int>> change_to_equation_rows;
      change_to_equation_rows.reserve( change_to_equation_comb.size() );
      for( const int clique : change_to_equation_comb )
      {
         assert( clique >= 0 && clique < ncliques );
         // removed columns changed their meaning, hence the clique is outdated
         if( cliqueLits[clique].size() != cliqueTable.getClique( clique ).size() )
            continue;
         const_cast<CliqueTable&>( cliqueTable ).setCliqueEqual( clique );
         const int row = cliqueTable.get_corresponding_row( clique );
         if( row < 0 || row >= nrows || consMatrix.isRowRedundant( row ) )
            continue;
         change_to_equation_rows.emplace_back( row, clique );
      }
      boost::sort::pdqsort( change_to_equation_rows.begin(), change_to_equation_rows.end() );
      change_to_equation_rows.erase(
          std::unique( change_to_equation_rows.begin(), change_to_equation_rows.end() ),
          change_to_equation_rows.end() );

      Vec<REAL> rowcoefs;
      if( !change_to_equation_rows.empty() )
         rowcoefs.resize( ncols, 0 );
      for( std::size_t first = 0; first < change_to_equation_rows.size(); )
      {
         const int row = change_to_equation_rows[first].first;
         assert( row >= 0 && row < nrows );
         auto rowvec = consMatrix.getRowCoefficients( row );
         const int rowlen = rowvec.getLength();
         const int* rowinds = rowvec.getIndices();
         const REAL* rowvals = rowvec.getValues();
         for( int j = 0; j < rowlen; ++j )
            rowcoefs[rowinds[j]] = rowvals[j];

         const RowActivity<REAL>& activity = activities[row];
         const bool minactfinite = activity.ninfmin == 0;
         const bool maxactfinite = activity.ninfmax == 0;
         bool lhsfound = false;
         bool rhsfound = false;
         REAL newlhs = 0;
         REAL newrhs = 0;

         std::size_t last = first;
         for( ; last < change_to_equation_rows.size() &&
                change_to_equation_rows[last].first == row;
              ++last )
         {
            const int clique = change_to_equation_rows[last].second;
            // smallest increase of the min activity and smallest decrease of
            // the max activity if one of the literals is true
            REAL minincrease = 0;
            REAL mindecrease = 0;
            bool firstlit = true;
            for( const int lit : cliqueLits[clique] )
            {
               const auto var = varFromLit( lit, ncols );
               const REAL coef = rowcoefs[var.first];
               // the activity of the binary variable is coef if the literal is
               // true and in [min(0, coef), max(0, coef)]
               const REAL litval = var.second ? coef : REAL{ 0 };
               const REAL increase = litval - num.min( coef, REAL{ 0 } );
               const REAL decrease = num.max( coef, REAL{ 0 } ) - litval;
               if( firstlit || increase < minincrease )
                  minincrease = increase;
               if( firstlit || decrease < mindecrease )
                  mindecrease = decrease;
               firstlit = false;
            }
            assert( !firstlit );

            if( minactfinite && num.isGT( minincrease, 0 ) )
            {
               const REAL lhscand = activity.min + minincrease;
               if( !lhsfound || lhscand > newlhs )
                  newlhs = lhscand;
               lhsfound = true;
            }
            if( maxactfinite && num.isGT( mindecrease, 0 ) )
            {
               const REAL rhscand = activity.max - mindecrease;
               if( !rhsfound || rhscand < newrhs )
                  newrhs = rhscand;
               rhsfound = true;
            }
         }

         for( int j = 0; j < rowlen; ++j )
            rowcoefs[rowinds[j]] = 0;
         first = last;

         const bool lhsinf = rowFlags[row].test( RowFlag::kLhsInf );
         const bool rhsinf = rowFlags[row].test( RowFlag::kRhsInf );
         if( lhsfound && ( lhsinf || num.isGT( newlhs, lhs[row] ) ) &&
             ( rhsinf || num.isLE( newlhs, rhs[row] ) ) )
         {
            reductions.changeRowLHS( row, newlhs );
            ++ncliquesidechgs;
         }
         if( rhsfound && ( rhsinf || num.isLT( newrhs, rhs[row] ) ) &&
             ( lhsinf || num.isGE( newrhs, lhs[row] ) ) )
         {
            reductions.changeRowRHS( row, newrhs );
            ++ncliquesidechgs;
         }
      }


#ifdef PAPILO_TBB
      Vec<CliqueProbingBoundChg<REAL>> cliqueProbingBoundChgs;
      clique_probing_bound_changes.combine_each(
      [&cliqueProbingBoundChgs]( Vec<CliqueProbingBoundChg<REAL>>& cliqueProbingBoundChgsLocal )
      {
         cliqueProbingBoundChgs.insert(cliqueProbingBoundChgs.end(),
            cliqueProbingBoundChgsLocal.begin(), cliqueProbingBoundChgsLocal.end());
      });

      Vec<CliqueProbingSubstitution<REAL>> cliqueProbingSubstitutions;
      clique_probing_subs.combine_each(
      [&cliqueProbingSubstitutions]( Vec<CliqueProbingSubstitution<REAL>>& cliqueProbingSubsLocal )
      {
         cliqueProbingSubstitutions.insert(cliqueProbingSubstitutions.end(),
            cliqueProbingSubsLocal.begin(), cliqueProbingSubsLocal.end());
      });
#else
      auto& cliqueProbingBoundChgs = clique_probing_bound_changes;
      auto& cliqueProbingSubstitutions = clique_probing_subs;
#endif

               for( const CliqueProbingSubstitution<REAL>& subst :
                     cliqueProbingSubstitutions )
               {
                  auto insres = cliqueSubstitutionsPos.emplace(
                     std::make_pair( subst.col1, subst.col2 ),
                     cliquesubstitutions.size() );

                  if( insres.second )
                     cliquesubstitutions.push_back( subst );
               }

               for( const CliqueProbingBoundChg<REAL>& boundChg : cliqueProbingBoundChgs )
               {
                  if( cliqueBoundPos[2 * boundChg.col + boundChg.upper] == 0 )
                  {
                     // found new bound change
                     cliqueBoundChanges.emplace_back( boundChg );
                     cliqueBoundPos[2 * boundChg.col + boundChg.upper] =
                        cliqueBoundChanges.size();

                     // check if column is now fixed
                     if( ( boundChg.upper &&
                           boundChg.bound == lower_bounds[boundChg.col] ) ||
                        ( !boundChg.upper &&
                           boundChg.bound == upper_bounds[boundChg.col] ) )
                        ++ncliquefixings;
                     else
                        ++ncliqueboundchgs;
                  }
                  else
                  {
                     // already changed that bound
                     CliqueProbingBoundChg<REAL>& cliqueOtherBoundChg = cliqueBoundChanges
                        [cliqueBoundPos[2 * boundChg.col + boundChg.upper] - 1];

                     if( boundChg.upper && boundChg.bound < cliqueOtherBoundChg.bound )
                     {
                        // new upper bound change is tighter
                        cliqueOtherBoundChg.bound = boundChg.bound;

                        // check if column is now fixed
                        if( boundChg.bound == lower_bounds[boundChg.col] )
                           ++ncliquefixings;

                        if( problemUpdate.getPresolveOptions()
                                 .verification_with_VeriPB )
                        {
                           if( boundChg.probing_col == -1 )
                              cliqueOtherBoundChg.probing_col = -1;
                        }
                     }
                     else if( !boundChg.upper &&
                              boundChg.bound > cliqueOtherBoundChg.bound )
                     {
                        // new lower bound change is tighter
                        cliqueOtherBoundChg.bound = boundChg.bound;

                        // check if column is now fixed
                        if( boundChg.bound == upper_bounds[boundChg.col] )
                           ++ncliquefixings;
                     }

                     // do only count fixings in this case for two reasons:
                     // 1) the number of bound changes depends on the order and
                     // would make probing non deterministic 2) the boundchange
                     // was already counted in previous rounds and will only be
                     // added once
                  }
               }

      ncliquesubstitutions += cliquesubstitutions.size();
   }

   PresolveStatus result = PresolveStatus::kUnchanged;

   if( unsuccessfulcliqueprobing <= numcliquefails )
   {
      if( ncliquefixings + ncliqueboundchgs + ncliquesubstitutions + ncliquesidechgs == 0 || earlycliqueabort )
            unsuccessfulcliqueprobing += 1;
      else
            unsuccessfulcliqueprobing = 0;

      if( !cliqueBoundChanges.empty() )
      {
         boost::sort::pdqsort( cliqueBoundChanges.begin(), cliqueBoundChanges.end(),
            []( const CliqueProbingBoundChg<REAL>& a, const CliqueProbingBoundChg<REAL>& b )
            {
               return std::make_pair( a.col, a.bound ) > std::make_pair( b.col, b.bound );
            } );
         for( const CliqueProbingBoundChg<REAL>& boundChg : cliqueBoundChanges )
         {
            bool binary = problem.getVariableDomains().isBinary( boundChg.col );
            if( boundChg.upper )
            {
               if( problemUpdate.getPresolveOptions().verification_with_VeriPB &&
                  boundChg.probing_col != -1 )
                  reductions.reason_probing_upper_bound_change(
                     boundChg.probing_col, boundChg.col );
               reductions.changeColUB( boundChg.col, boundChg.bound );
               if( binary )
               {
                  probing_scores[boundChg.col] = -100000;
               }
            }
            else
            {
               if( problemUpdate.getPresolveOptions().verification_with_VeriPB &&
                  boundChg.probing_col != -1 )
                  reductions.reason_probing_lower_bound_change(
                     boundChg.probing_col, boundChg.col );
               reductions.changeColLB( boundChg.col, boundChg.bound );
               if( binary )
               {
                  probing_scores[boundChg.col] = -100000;
               }
            }
         }

      result = PresolveStatus::kReduced;
      }

      if( !cliquesubstitutions.empty() )
      {
         boost::sort::pdqsort( cliquesubstitutions.begin(), cliquesubstitutions.end(),
                  []( const CliqueProbingSubstitution<REAL>& a,
                     const CliqueProbingSubstitution<REAL>& b )
                  {
                     return std::make_pair( a.col1, a.col2 ) >
                           std::make_pair( b.col1, b.col2 );
                  } );

         int lastsubstcol = -1;

         for( const CliqueProbingSubstitution<REAL>& subst : cliquesubstitutions )
         {
            if( subst.col1 == lastsubstcol )
               continue;

            lastsubstcol = subst.col1;
            reductions.replaceCol( subst.col1, subst.col2, subst.col2scale,
                                    subst.col2const );
         }

         result = PresolveStatus::kReduced;
      }

      if( ncliquesidechgs > 0 )
         result = PresolveStatus::kReduced;
   }

   /* everything above belongs to clique probing; regular probing starts
    * with the candidate sort below
    */
   clique_probing_time += clique_phase_timer.getTime();
   std::cout << "Total time spent on clique probing: " << clique_probing_time
             << " s" << std::endl;

   /* report of the clique-probing phase, in the format consumed by
    * Paper/logParser.py and Paper/logParserVars.py
    */
   if( unsuccessfulcliqueprobing <= numcliquefails )
   {
      std::cout << "\n\nClique Probing on "
                << std::min( static_cast<int>( probingCliques.size() ), batchend )
                << " Cliques with " << totalnumpropagations
                << " propagations on " << nprobedvars
                << " duplicate variables and " << probedvars.size()
                << " individual variables led to " << ncliquefixings
                << " fixings, "
#ifdef PAPILO_TBB
                << static_cast<int>( change_to_equation_comb.size() )
#else
                << static_cast<int>( change_to_equation.size() )
#endif
                << " changed lhs/rhs, "
                << static_cast<int>( cliqueBoundChanges.size() )
                << " " << ncliqueboundchgs
                << " Bound Changes and "
                << static_cast<int>( cliquesubstitutions.size() )
                << " " << ncliquesubstitutions
                << " Substitutions in \n"
                << clique_probing_time
                << " seconds." << std::endl;
   }

   boost::sort::pdqsort( probing_cands.begin(), probing_cands.end(),
            [this, &probing_scores, &colsize, &colperm]( int col1, int col2 )
            {
               std::pair<double, double> s1;
               std::pair<double, double> s2;
               if( nprobed[col2] == 0 && probing_scores[col2] != 0 )
                  s2.first = probing_scores[col2] /
                             static_cast<double>( colsize[col2] );
               else
                  s2.first = 0;
               if( nprobed[col1] == 0 && probing_scores[col1] != 0 )
                  s1.first = probing_scores[col1] /
                             static_cast<double>( colsize[col1] );
               else
                  s1.first = 0;

               s1.second =
                   ( probing_scores[col1].load( std::memory_order_relaxed ) /
                     static_cast<double>( 1 + nprobed[col1] * colsize[col1] ) );
               s2.second =
                   ( probing_scores[col2].load( std::memory_order_relaxed ) /
                     static_cast<double>( 1 + nprobed[col2] * colsize[col2] ) );
               return s1 > s2 || ( s1 == s2 && colperm[col1] < colperm[col2] );
            } );


   if( unsuccessfulcliqueprobing <= numcliquefails )
   {
      if( probing_scores[probing_cands[0]] < 0 )
      {
         probing_cands.clear();
         return result;
      }

      auto cutoff = std::partition_point(
         probing_cands.begin(),
         probing_cands.end(),
         [&](int x) { return probing_scores[x] >= 0; }
      );

      probing_cands.resize(std::distance(probing_cands.begin(), cutoff));

      assert( probing_scores[ probing_cands[ static_cast<int>(probing_cands.size()) - 1 ] ] >= 0 );
   }

   const Vec<int>& rowsize = consMatrix.getRowSizes();

   int current_badge_start = 0;
   amountofwork = 0;

   int64_t working_limit = consMatrix.getNnz() * 2;
   int initial_badge_limit = 0.1 * working_limit;

   const int nprobingcands = static_cast<int>( probing_cands.size() );
   int badge_size = 0;
   for( int i : probing_cands )
   {
      ++badge_size;

      if( badge_size == maxinitialbadgesize )
         break;

      initial_badge_limit -= colsize[i];
      if( initial_badge_limit <= 0 )
         break;

      auto colvec = consMatrix.getColumnCoefficients( i );
      const int* rowinds = colvec.getIndices();
      for( int k = 0; k != colvec.getLength(); ++k )
      {
         initial_badge_limit -= ( rowsize[rowinds[k]] - 1 );

         if( initial_badge_limit <= 0 )
            break;
      }

      if( initial_badge_limit <= 0 )
         break;
   }


   badge_size = std::max( std::min( nprobingcands, minbadgesize ), badge_size );

   int current_badge_end = std::max( 0, std::min(static_cast<int>(probing_cands.size()), current_badge_start + badge_size));
   assert(current_badge_end <= static_cast<int>(probing_cands.size()));
   int n_useless = 0;
   bool abort = false;
   double probingstarttime = timer.getTime();

   HashMap<std::pair<int, int>, int, boost::hash<std::pair<int, int>>> substitutionsPos;
   Vec<ProbingSubstitution<REAL>> substitutions;
   Vec<int> boundPos( size_t( 2 * ncols ), 0 );
   Vec<ProbingBoundChg<REAL>> boundChanges;
   boundChanges.reserve( ncols );


   // use tbb combinable so that each thread will copy the activities and
   // bounds at most once
#ifdef PAPILO_TBB
   tbb::combinable<ProbingView<REAL>> probing_views(
       [this, &problem, &num, &cliqueBoundChanges]()
       {
          ProbingView<REAL> probingView( problem, num, cliqueBoundChanges );
          probingView.setMinContDomRed( mincontdomred );
          return probingView;
       } );
#else
   ProbingView<REAL> probingView( problem, num, cliqueBoundChanges );
   probingView.setMinContDomRed( mincontdomred );
#endif

   do
   {
      Message::debug( this, "probing candidates {} to {}\n", current_badge_start, current_badge_end );

      auto propagate_variables = [&]( int start, int end )
      {
#ifdef PAPILO_TBB
         tbb::parallel_for(
             tbb::blocked_range<int>( start, end ),
             [&]( const tbb::blocked_range<int>& r )
             {
                ProbingView<REAL>& probingView = probing_views.local();

                for( int i = r.begin(); i != r.end(); ++i )
#else
         for( int i = start; i < end; i++ )
#endif
                {
                   if( PresolveMethod<REAL>::is_interrupted(
                           timer, problemUpdate.getPresolveOptions().tlim, problemUpdate.getPresolveOptions().early_exit_callback ) )
                      break;
                  assert(i >= 0);
                  assert(i < static_cast<int>(probing_cands.size()));
                   const int col = probing_cands[i];

                   assert(
                       cflags[col].test( ColFlag::kIntegral ) &&
                       ( lower_bounds[col] == 0 || upper_bounds[col] == 1 ) );

                   if(  probingView.origin_upper_bounds[col] == probingView.origin_lower_bounds[col] )
                   {
                      assert( probing_scores[col] == -100000 );
                      continue;
                   }

                   if( infeasible.load( std::memory_order_relaxed ) )
                      break;

                   assert( !probingView.isInfeasible() );
                   probingView.setProbingColumn( col, true );
                   probingView.propagateDomains(propagate_cliques);
                   probingView.storeImplications();
                   probingView.reset();

                   if( infeasible.load( std::memory_order_relaxed ) )
                      break;

                   assert( !probingView.isInfeasible() );
                   probingView.setProbingColumn( col, false );
                   probingView.propagateDomains(propagate_cliques);

                   bool globalInfeasible = probingView.analyzeImplications();
                   probingView.reset();

                   ++nprobed[col];

                   if( globalInfeasible )
                   {
                      infeasible.store( true, std::memory_order_relaxed );
                      infeasible_variable.store( col );
                      break;
                   }
                }
#ifdef PAPILO_TBB
             } );
#endif
      };

      int nfixings = 0;
      int nboundchgs = 0;
      int nsubstitutions = -substitutions.size();

      assert(current_badge_end <= static_cast<int>(probing_cands.size()));
      assert(current_badge_end >= 0);
      assert(current_badge_start >= 0 );
      assert(current_badge_start <= current_badge_end );
      propagate_variables( current_badge_start, current_badge_end);

      if( PresolveMethod<REAL>::is_time_exceeded(
              timer, problemUpdate.getPresolveOptions().tlim ) )
      {
         return PresolveStatus::kUnchanged;
      }

      if( infeasible.load( std::memory_order_relaxed ) )
      {
         reason_of_infeasibility =
             infeasible_variable.load( std::memory_order_relaxed );
         return PresolveStatus::kInfeasible;
      }

#ifdef PAPILO_TBB
      probing_views.combine_each(
          [&]( ProbingView<REAL>& probingView )
          {
#endif
             const auto& probingBoundChgs =
                 probingView.getProbingBoundChanges();
             const auto& probingSubstitutions =
                 probingView.getProbingSubstitutions();

             amountofwork += probingView.getAmountOfWork();

             for( const ProbingSubstitution<REAL>& subst :
                  probingSubstitutions )
             {
                auto insres = substitutionsPos.emplace(
                    std::make_pair( subst.col1, subst.col2 ),
                    substitutions.size() );

                if( insres.second )
                   substitutions.push_back( subst );
             }

             for( const ProbingBoundChg<REAL>& boundChg : probingBoundChgs )
             {
                if( boundPos[2 * boundChg.col + boundChg.upper] == 0 )
                {
                   // found new bound change
                   boundChanges.emplace_back( boundChg );
                   boundPos[2 * boundChg.col + boundChg.upper] =
                       boundChanges.size();

                   // check if column is now fixed
                   if( ( boundChg.upper &&
                         boundChg.bound == lower_bounds[boundChg.col] ) ||
                       ( !boundChg.upper &&
                         boundChg.bound == upper_bounds[boundChg.col] ) )
                      ++nfixings;
                   else
                      ++nboundchgs;
                }
                else
                {
                   // already changed that bound
                   ProbingBoundChg<REAL>& otherBoundChg = boundChanges
                       [boundPos[2 * boundChg.col + boundChg.upper] - 1];

                   if( boundChg.upper && boundChg.bound < otherBoundChg.bound )
                   {
                      // new upper bound change is tighter
                      otherBoundChg.bound = boundChg.bound;

                      // check if column is now fixed
                      if( boundChg.bound == lower_bounds[boundChg.col] )
                         ++nfixings;

                      if( problemUpdate.getPresolveOptions()
                              .verification_with_VeriPB )
                      {
                         if( boundChg.probing_col == -1 )
                            otherBoundChg.probing_col = -1;
                      }
                   }
                   else if( !boundChg.upper &&
                            boundChg.bound > otherBoundChg.bound )
                   {
                      // new lower bound change is tighter
                      otherBoundChg.bound = boundChg.bound;

                      // check if column is now fixed
                      if( boundChg.bound == upper_bounds[boundChg.col] )
                         ++nfixings;
                   }

                   // do only count fixings in this case for two reasons:
                   // 1) the number of bound changes depends on the order and
                   // would make probing non deterministic 2) the boundchange
                   // was already counted in previous rounds and will only be
                   // added once
                }
             }

             probingView.clearResults();
#ifdef PAPILO_TBB
          } );
#endif
      nsubstitutions += substitutions.size();

      {
         const double probingtime = timer.getTime() - probingstarttime;
         std::cout << "\nNormal probing on " << badge_size
                   << " variables found " << nfixings
                   << " fixings, " << nsubstitutions
                   << " Substitutions and " << nboundchgs
                   << " Boundchanges in " << probingtime
                   << " seconds." << std::endl;
         probingstarttime = timer.getTime();
      }

      current_badge_start = current_badge_end;

      if( nfixings == 0 && nboundchgs == 0 && nsubstitutions == 0 )
         n_useless += amountofwork;
      else
         n_useless = 0;

      Message::debug(
          this,
          "probing found: {} fixings, {} substitutions, {} bound changes\n",
          nfixings, nsubstitutions, nboundchgs );

      int64_t extrawork =
          ( ( 0.1 * ( nfixings + nsubstitutions ) + 0.01 * nboundchgs ) *
            consMatrix.getNnz() );

      working_limit -= amountofwork;
      working_limit += extrawork;

      if (amountofwork != 0)
      badge_size = static_cast<int>(
          ceil( badge_size * static_cast<double>( working_limit + extrawork ) /
                (double)amountofwork ) );
      else
         badge_size = nprobingcands - current_badge_start;
      badge_size = std::min( nprobingcands - current_badge_start, badge_size );
      if( max_badge_size > 0 )
         badge_size = std::min( max_badge_size, badge_size );
      current_badge_end = std::max(current_badge_start + badge_size, 0);

      abort = n_useless >= consMatrix.getNnz() * 2 || working_limit < 0 ||
              current_badge_start == current_badge_end ||
              PresolveMethod<REAL>::is_time_exceeded(
                  timer, problemUpdate.getPresolveOptions().tlim );
   } while( !abort );

   if( !boundChanges.empty() )
   {
      boost::sort::pdqsort( boundChanges.begin(), boundChanges.end(),
            []( const ProbingBoundChg<REAL>& a, const ProbingBoundChg<REAL>& b )
            {
               return std::make_pair( a.col, a.bound ) > std::make_pair( b.col, b.bound );
            } );
      for( const ProbingBoundChg<REAL>& boundChg : boundChanges )
      {
         bool binary = problem.getVariableDomains().isBinary( boundChg.col );
         if( boundChg.upper )
         {
            if( problemUpdate.getPresolveOptions().verification_with_VeriPB &&
                boundChg.probing_col != -1 )
               reductions.reason_probing_upper_bound_change(
                   boundChg.probing_col, boundChg.col );
            reductions.changeColUB( boundChg.col, boundChg.bound );
            if(binary)
            {
               probing_scores[boundChg.col] = -100000;
            }
         }
         else
         {
            if( problemUpdate.getPresolveOptions().verification_with_VeriPB &&
                boundChg.probing_col != -1 )
               reductions.reason_probing_lower_bound_change(
                   boundChg.probing_col, boundChg.col );
            reductions.changeColLB( boundChg.col, boundChg.bound );
            if(binary)
            {
               probing_scores[boundChg.col] = -100000;
            }
         }
      }

      result = PresolveStatus::kReduced;
   }

   if( !substitutions.empty() )
   {
      boost::sort::pdqsort( substitutions.begin(), substitutions.end(),
               []( const ProbingSubstitution<REAL>& a,
                   const ProbingSubstitution<REAL>& b )
               {
                  return std::make_pair( a.col1, a.col2 ) >
                         std::make_pair( b.col1, b.col2 );
               } );

      int lastsubstcol = -1;

      for( const ProbingSubstitution<REAL>& subst : substitutions )
      {
         if( subst.col1 == lastsubstcol )
            continue;

         lastsubstcol = subst.col1;

         reductions.replaceCol( subst.col1, subst.col2, subst.col2scale,
                                subst.col2const );
      }

      result = PresolveStatus::kReduced;
   }

   if( unsuccessfulcliqueprobing <= numcliquefails )
   {
      assert( ncliquefixings + ncliqueboundchgs + ncliquesubstitutions + ncliquesidechgs == 0
         || result == PresolveStatus::kInfeasible || result == PresolveStatus::kReduced);
   }

   return result;
}

template <typename REAL>
bool
Probing<REAL>::isBinaryVariable( REAL upper_bound, REAL lower_bound,
                                 int column_size,
                                 const Flags<ColFlag>& colFlag ) const
{
   return !colFlag.test( ColFlag::kUnbounded ) &&
          colFlag.test( ColFlag::kIntegral ) && column_size > 0 &&
          lower_bound == 0 && upper_bound == 1;
}

template <typename REAL>
void
Probing<REAL>::set_max_badge_size( int val )
{
   max_badge_size = val;
}

template <typename REAL>
void
Probing<REAL>::set_propagate_cliques( bool val )
{
   propagate_cliques = val;
}


} // namespace papilo

#endif
