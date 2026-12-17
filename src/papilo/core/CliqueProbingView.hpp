/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                           */
/*               This file is part of the program and library                */
/*    PaPILO --- Parallel Presolve for Integer and Linear Optimization       */
/*                                                                           */
/* Copyright (C) 2020-2025 Zuse Institute Berlin (ZIB)                       */
/*                                                                           */
/* This program is free software: you can redistribute it and/or modify      */
/* it under the terms of the GNU Lesser General Public License as published  */
/* by the Free Software Foundation, either version 3 of the License, or      */
/* (at your option) any later version.                                       */
/*                                                                           */
/* This program is distributed in the hope that it will be useful,           */
/* but WITHOUT ANY WARRANTY; without even the implied warranty of            */
/* MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the             */
/* GNU Lesser General Public License for more details.                       */
/*                                                                           */
/* You should have received a copy of the GNU Lesser General Public License  */
/* along with this program.  If not, see <https://www.gnu.org/licenses/>.    */
/*                                                                           */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef _PAPILO_CORE_CLIQUE_PROBING_VIEW_HPP_
#define _PAPILO_CORE_CLIQUE_PROBING_VIEW_HPP_

#include "papilo/Config.hpp"
#include "papilo/core/Problem.hpp"
#include "papilo/core/SingleRow.hpp"
#include "papilo/io/Message.hpp"
#include "papilo/misc/Array.hpp"
#include "papilo/misc/MultiPrecision.hpp"
#include "papilo/misc/Vec.hpp"
#include <memory>
#include <tuple>

namespace papilo
{

template <typename REAL>
struct CliqueProbingBoundChg
{
   REAL bound;
   unsigned int col : 31;
   unsigned int upper : 1;
   int probing_col : 32;

   CliqueProbingBoundChg( const bool upper_, const int col_, REAL bound_, int probing_col_ )
   {
      this->upper = upper_ ? 1 : 0;
      this->col = static_cast<unsigned int>( col_ );
      this->bound = bound_;
      this->probing_col = ( probing_col_ );
   }
};


template <typename REAL>
struct CliqueProbingSubstitution
{
   REAL col2scale;
   REAL col2const;
   int col1;
   int col2;

   CliqueProbingSubstitution( const int col1_, REAL col2scale_, const int col2_, REAL col2const_ )
       : col2scale( col2scale_ ), col2const( col2const_ ), col1( col1_ ),
         col2( col2_ )
   {
   }
};

template <typename REAL>
class CliqueProbingView
{
 public:
   CliqueProbingView( const Problem<REAL>& problem, const Num<REAL>& num );

   void
   setMinIntDomRed( const REAL& value )
   {
      this->minintdomred = value;
   }

   void
   setMinContDomRed( const REAL& value )
   {
      this->mincontdomred = value;
   }

   void
   reset();

#if PAPILO_HAS_TBB
   void
   parallelProbe( const tbb::blocked_range<int>& r, bool& initbounds, Vec<std::pair<int,REAL>>& changed_clique_lbs_inds_vals_thread_local, 
      Vec<std::pair<int,REAL>>& changed_clique_ubs_inds_vals_thread_local, Vec<std::tuple<int,int,REAL,int,REAL>>& sub_candidates_thread_local, bool& subs_initialized,
      Vec<int>& fix_to_zero_thread_local, bool& cliqueEquation, const Vec<int>& indices, const int& clique, const Vec<int>& binary_indices, const int& len )
   {
      assert( !indices.empty() );
      assert( r.begin() >= -static_cast<int>(!cliqueEquation) );
      assert( r.end() <= static_cast<int>(indices.size()) );
      probingClique = clique;
      cliqueind = indices;
      cliquelen = len;
      binary_inds = binary_indices;
      assert( !cliqueind.empty() );
      assert( cliquelen == static_cast<int>(cliqueind.size()) );
      for( int i = r.begin(); i < r.end(); ++i )
      {
         if( i == -1 )
         {
            assert( cliqueEquation == false);
            assert( !indices.empty() );
            setProbingColumn(-1);
            propagateDomains();
            if( isInfeasible() )
               cliqueEquation = true;
            else if( initbounds )
            {
               {
                  std::size_t keep = 0;
                  for( std::size_t k = 0; k < changed_clique_lbs_inds_vals_thread_local.size(); ++k )
                  {
                     auto& entry = changed_clique_lbs_inds_vals_thread_local[k];
                     if( num.isLT( probing_lower_bounds[entry.first], entry.second ) )
                        entry.second = probing_lower_bounds[entry.first];
                     if( !num.isLE( probing_lower_bounds[entry.first], problem.getLowerBounds()[entry.first] ) )
                     {
                        if( keep != k )
                           changed_clique_lbs_inds_vals_thread_local[keep] = std::move( entry );
                        ++keep;
                     }
                  }
                  changed_clique_lbs_inds_vals_thread_local.erase( changed_clique_lbs_inds_vals_thread_local.begin() + keep, changed_clique_lbs_inds_vals_thread_local.end() );
               }
               {
                  std::size_t keep = 0;
                  for( std::size_t k = 0; k < changed_clique_ubs_inds_vals_thread_local.size(); ++k )
                  {
                     auto& entry = changed_clique_ubs_inds_vals_thread_local[k];
                     if( num.isGT( probing_upper_bounds[entry.first], entry.second ) )
                        entry.second = probing_upper_bounds[entry.first];
                     if( !num.isGE( probing_upper_bounds[entry.first], problem.getUpperBounds()[entry.first] ) )
                     {
                        if( keep != k )
                           changed_clique_ubs_inds_vals_thread_local[keep] = std::move( entry );
                        ++keep;
                     }
                  }
                  changed_clique_ubs_inds_vals_thread_local.erase( changed_clique_ubs_inds_vals_thread_local.begin() + keep, changed_clique_ubs_inds_vals_thread_local.end() );
               }
               if( !subs_initialized )
               {
                  for( int var = 0; var != static_cast<int>(probing_lower_bounds.size()); ++var )
                     if( num.isEq( probing_upper_bounds[var], probing_lower_bounds[var] ) && problem.getLowerBounds()[var] != problem.getUpperBounds()[var]
                        && !probing_domain_flags[var].test( ColFlag::kUbInf ) )
                        sub_candidates_thread_local.emplace_back( var, -1, probing_upper_bounds[var], -1, REAL( 0 ) );
                  subs_initialized = true;
               }
               else
               {
                  int subsize = 0;
                  for( int var = 0; var < static_cast<int>(sub_candidates_thread_local.size()); ++var )
                  {
                     /* We need to have a fixing */
                     if( !num.isEq( probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )], probing_lower_bounds[std::get<0>( sub_candidates_thread_local[var] )] )
                        || probing_domain_flags[std::get<0>( sub_candidates_thread_local[var] )].test( ColFlag::kUbInf ) )
                        continue;
                     /* There can only be two different fixing values */
                     if( std::get<3>( sub_candidates_thread_local[var] ) != -1 && (!num.isEq( probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )],
                     std::get<2>( sub_candidates_thread_local[var] )) && !num.isEq( probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )],
                     std::get<4>( sub_candidates_thread_local[var] ) ) ) )
                        continue;
                     /* Only one of the fixings (that in first position) may be attained multiple times, the all zero fixing can't be the other one */
                     if( std::get<1>( sub_candidates_thread_local[var] ) == -1 && num.isEq( probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )],
                     std::get<4>( sub_candidates_thread_local[var] ) ) && std::get<3>( sub_candidates_thread_local[var] ) != -1 )
                        continue;
                     if( std::get<3>( sub_candidates_thread_local[var] ) == -1 && std::get<1>( sub_candidates_thread_local[var] ) == -1
                        && !num.isEq(std::get<2>( sub_candidates_thread_local[var] ), probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )] ) )
                        continue;
                     /* If this is first occasion of the second fixing, insert it */
                     if( std::get<3>( sub_candidates_thread_local[var] ) == -1 && std::get<1>( sub_candidates_thread_local[var] ) != -1
                        && !num.isEq(std::get<2>( sub_candidates_thread_local[var] ), probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )] ) )
                     {
                        std::get<3>( sub_candidates_thread_local[var] ) = std::get<1>( sub_candidates_thread_local[var] );
                        std::get<4>( sub_candidates_thread_local[var] ) = std::get<2>( sub_candidates_thread_local[var] );
                        std::get<2>( sub_candidates_thread_local[var] ) = probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )];
                        std::get<1>( sub_candidates_thread_local[var] ) = -1;
                     }
                     /* If this is the second occasion of the second fixing, switch it with the first */
                     else if( num.isEq( probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )],
                     std::get<4>( sub_candidates_thread_local[var] ) ) && std::get<3>( sub_candidates_thread_local[var] ) != -1 )
                     {
                        std::get<4>( sub_candidates_thread_local[var] ) = std::get<2>( sub_candidates_thread_local[var] );
                        std::get<3>( sub_candidates_thread_local[var] ) = std::get<1>( sub_candidates_thread_local[var] );
                        std::get<1>( sub_candidates_thread_local[var] ) = -1;
                        std::get<2>( sub_candidates_thread_local[var] ) = probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )];
                     }
                     /* If this is the second occasion of the first fixing, mark it */
                     else if( std::get<1>( sub_candidates_thread_local[var] ) != -1 )
                        std::get<1>( sub_candidates_thread_local[var] ) = -1;
                     if( subsize != var )
                        sub_candidates_thread_local[subsize] = std::move( sub_candidates_thread_local[var] );
                     ++subsize;
                  }
                  sub_candidates_thread_local.resize( subsize );
               }
            }
            else
            {
               cliqueEquation = false;
               for( int var = 0; var != static_cast<int>(probing_lower_bounds.size()); ++var )
               {
                  if( num.isGT(probing_lower_bounds[var], problem.getLowerBounds()[var]) )
                     changed_clique_lbs_inds_vals_thread_local.emplace_back(var, probing_lower_bounds[var]);
                  if( num.isLT(probing_upper_bounds[var], problem.getUpperBounds()[var]) )
                     changed_clique_ubs_inds_vals_thread_local.emplace_back(var, probing_upper_bounds[var]);
                  if( num.isEq( probing_upper_bounds[var], probing_lower_bounds[var] ) && problem.getLowerBounds()[var] != problem.getUpperBounds()[var]
                     && !probing_domain_flags[var].test( ColFlag::kUbInf ))
                     sub_candidates_thread_local.emplace_back( var, -1, probing_upper_bounds[var], -1, REAL( 0 ) );
               }
               subs_initialized = true;
               initbounds = true;
            }
            reset();
         }
         else
         {
            assert( !indices.empty() && i >= 0 && i < static_cast<int>(indices.size()) );
            setProbingColumn(i);
            propagateDomains();
            if( isInfeasible() )
            {
               fix_to_zero_thread_local.emplace_back( indices[i] );
               reset();
               continue;
            }
            if( !initbounds )
            {
               for( unsigned int var = 0; var != probing_lower_bounds.size(); ++var )
               {
                  if( num.isGT( probing_lower_bounds[var], problem.getLowerBounds()[var] ) )
                     changed_clique_lbs_inds_vals_thread_local.emplace_back(std::pair<int,REAL> {var, probing_lower_bounds[var] } );
                  if( num.isLT( probing_upper_bounds[var], problem.getUpperBounds()[var] ) )
                     changed_clique_ubs_inds_vals_thread_local.emplace_back(std::pair<int,REAL> {var, probing_upper_bounds[var] } );
                  if( num.isEq( probing_upper_bounds[var], probing_lower_bounds[var] ) && problem.getLowerBounds()[var] != problem.getUpperBounds()[var]
                     && !probing_domain_flags[var].test( ColFlag::kUbInf ) )
                     sub_candidates_thread_local.emplace_back( var, i, probing_upper_bounds[var], -1, REAL( 0 ) );
               }
               subs_initialized = true;
               initbounds = true;
               reset();
               continue;
            }

            {
               std::size_t keep = 0;
               for( std::size_t k = 0; k < changed_clique_lbs_inds_vals_thread_local.size(); ++k )
               {
                  auto& entry = changed_clique_lbs_inds_vals_thread_local[k];
                  if( num.isLT( probing_lower_bounds[entry.first], entry.second ) )
                     entry.second = probing_lower_bounds[entry.first];
                  if( !num.isLE( probing_lower_bounds[entry.first], problem.getLowerBounds()[entry.first] ) )
                  {
                     if( keep != k )
                        changed_clique_lbs_inds_vals_thread_local[keep] = std::move( entry );
                     ++keep;
                  }
               }
               changed_clique_lbs_inds_vals_thread_local.erase( changed_clique_lbs_inds_vals_thread_local.begin() + keep, changed_clique_lbs_inds_vals_thread_local.end() );
            }
            {
               std::size_t keep = 0;
               for( std::size_t k = 0; k < changed_clique_ubs_inds_vals_thread_local.size(); ++k )
               {
                  auto& entry = changed_clique_ubs_inds_vals_thread_local[k];
                  if( num.isGT( probing_upper_bounds[entry.first], entry.second ) )
                     entry.second = probing_upper_bounds[entry.first];
                  if( !num.isGE( probing_upper_bounds[entry.first], problem.getUpperBounds()[entry.first] ) )
                  {
                     if( keep != k )
                        changed_clique_ubs_inds_vals_thread_local[keep] = std::move( entry );
                     ++keep;
                  }
               }
               changed_clique_ubs_inds_vals_thread_local.erase( changed_clique_ubs_inds_vals_thread_local.begin() + keep, changed_clique_ubs_inds_vals_thread_local.end() );
            }
            if( !subs_initialized )
            {
               for( int var = 0; var != static_cast<int>(probing_lower_bounds.size()); ++var )
                  if( num.isEq( probing_upper_bounds[var], probing_lower_bounds[var] ) && problem.getLowerBounds()[var] != problem.getUpperBounds()[var]
                     && !probing_domain_flags[var].test( ColFlag::kUbInf ) )
                     sub_candidates_thread_local.emplace_back( var, i, probing_upper_bounds[var], -1, REAL( 0 ) );
               subs_initialized = true;
            }
            else
            {
               int subsize = 0;
               for( int var = 0; var < static_cast<int>(sub_candidates_thread_local.size()); ++var )
               {
                  /* We need to have a fixing */
                  if( !num.isEq( probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )], probing_lower_bounds[std::get<0>( sub_candidates_thread_local[var] )] )
                     || probing_domain_flags[std::get<0>( sub_candidates_thread_local[var] )].test( ColFlag::kUbInf ) )
                     continue;
                  /* There can only be two different fixing values */
                  if( std::get<3>( sub_candidates_thread_local[var] ) != -1 && (!num.isEq( probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )],
                  std::get<2>( sub_candidates_thread_local[var] )) && !num.isEq( probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )],
                  std::get<4>( sub_candidates_thread_local[var] ) ) ) )
                     continue;
                  /* Only one of the fixings (that in first position) may be attained multiple times, the all zero fixing can't be the other one */
                  if( std::get<1>( sub_candidates_thread_local[var] ) == -1 && num.isEq( probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )],
                  std::get<4>( sub_candidates_thread_local[var] ) ) && std::get<3>( sub_candidates_thread_local[var] ) != -1 )
                     continue;
                  /* If this is first occasion of the second fixing, insert it */
                  if( std::get<3>( sub_candidates_thread_local[var] ) == -1
                     && !num.isEq(std::get<2>( sub_candidates_thread_local[var] ), probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )] ) )
                  {
                     std::get<3>( sub_candidates_thread_local[var] ) = i;
                     std::get<4>( sub_candidates_thread_local[var] ) = probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )];
                  }
                  /* If this is the second occasion of the second fixing, switch it with the first */
                  else if( num.isEq( probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )],
                  std::get<4>( sub_candidates_thread_local[var] ) ) && std::get<3>( sub_candidates_thread_local[var] ) != -1 )
                  {
                     std::get<4>( sub_candidates_thread_local[var] ) = std::get<2>( sub_candidates_thread_local[var] );
                     std::get<3>( sub_candidates_thread_local[var] ) = std::get<1>( sub_candidates_thread_local[var] );
                     std::get<1>( sub_candidates_thread_local[var] ) = -1;
                     std::get<2>( sub_candidates_thread_local[var] ) = probing_upper_bounds[std::get<0>( sub_candidates_thread_local[var] )];
                  }
                  /* If this is the second occasion of the first fixing, mark it */
                  else if( std::get<1>( sub_candidates_thread_local[var] ) != -1 )
                     std::get<1>( sub_candidates_thread_local[var] ) = -1;
                  if( subsize != var )
                     sub_candidates_thread_local[subsize] = std::move( sub_candidates_thread_local[var] );
                  ++subsize;
               }
               sub_candidates_thread_local.resize( subsize );
            }
            reset();
         }
      }
      assert( !cliqueind.empty() );
   }
#endif

   std::tuple<bool,bool,int>
   probeClique( const int clique, const Vec<int>& indices, const int len, const Vec<int>& binary_indices, 
      bool equation, Array<std::atomic_int>& probing_scores, const Vec<int>& colsize, const Vec<int>& colperm,
      Vec<int>& nprobed, int cliquereductionfactor, int minabortedvariables )
   {
      alreadyinitialized = true;
      binary_inds = binary_indices;
      fewreductions = false;
      probingClique = clique;
      for( int ind = 0; ind < len; ++ind )
      {
         cliqueind.emplace_back( indices[ind] );
      }
      assert( !cliqueind.empty() );
      assert(len == static_cast<int>(cliqueind.size()));
      cliquelen = len;

      assert(len == static_cast<int>(cliqueind.size()));
      assert(changed_clique_ubs_inds_vals.empty());
      assert(changed_clique_lbs_inds_vals.empty());
      equationBefore = equation;
      cliqueEquation = equation;

      bool initbounds = false;
#if PAPILO_HAS_TBB
      tbb::combinable<std::pair<Vec<std::tuple<int,int,REAL,int,REAL>>,bool>> sub_candidates_thread;
      tbb::combinable<std::pair<Vec<std::pair<int,REAL>>,bool>> changed_clique_ubs_inds_vals_initbounds_thread;
      tbb::combinable<std::pair<Vec<std::pair<int,REAL>>,bool>> changed_clique_lbs_inds_vals_initbounds_thread;
      tbb::combinable<int> amount_of_work;
      tbb::combinable<Vec<int>> fix_to_zero_thread;
      Vec<int> fix_to_zero_combined;
      Vec<std::tuple<int,int,REAL,int,REAL>> sub_candidates_combined;
      Vec<std::pair<int,REAL>> changed_clique_lbs_inds_vals_combined;
      Vec<std::pair<int,REAL>> changed_clique_ubs_inds_vals_combined;

      assert( !cliqueind.empty() );


      int batchstart = -(!equation);
      int batchend = std::min( batchstart + 24, len );
      while( batchstart != len )
      {
         assert( !cliqueind.empty() );
         tbb::parallel_for( tbb::blocked_range<int>( batchstart, batchend ),
            [&]( const tbb::blocked_range<int>& r )
            {

               assert( cliqueind.size() > 0 );
               Vec<int> localcliqueind = cliqueind;
               bool initbounds_thread_local = initbounds;
               if( !changed_clique_lbs_inds_vals_initbounds_thread.local().second )
               {
                  changed_clique_lbs_inds_vals_initbounds_thread.local().first = changed_clique_lbs_inds_vals_combined;
                  changed_clique_ubs_inds_vals_initbounds_thread.local().first = changed_clique_ubs_inds_vals_combined;
               }
               else
                  initbounds_thread_local = true;
               CliqueProbingView local_clique_probing( problem, num );
               local_clique_probing.setMinContDomRed( mincontdomred );


               assert( !localcliqueind.empty() );

               local_clique_probing.parallelProbe( r, initbounds_thread_local, changed_clique_lbs_inds_vals_initbounds_thread.local().first, 
               changed_clique_ubs_inds_vals_initbounds_thread.local().first, sub_candidates_thread.local().first, sub_candidates_thread.local().second,
               fix_to_zero_thread.local(), cliqueEquation, localcliqueind, clique, binary_inds, cliquelen );

               assert( !localcliqueind.empty() );
               changed_clique_lbs_inds_vals_initbounds_thread.local().second = initbounds_thread_local;
               changed_clique_ubs_inds_vals_initbounds_thread.local().second = initbounds_thread_local;
               amount_of_work.local() += local_clique_probing.getAmountOfWork();
               
            }
         );

         numpropagations += batchend - batchstart;


         fix_to_zero_thread.combine_each([&](const std::vector<int>& fix_to_zero_local ) {
            fix_to_zero_combined.insert(fix_to_zero_combined.end(), fix_to_zero_local.begin(), fix_to_zero_local.end());
         });
         fix_to_zero_thread.clear();
         //TODO: my IDE tells me that this is variable is not used.
         bool initlowerbounds = initbounds;

         changed_clique_lbs_inds_vals_initbounds_thread.combine_each([&]( const std::pair<Vec<std::pair<int,REAL>>,bool>& changed_clique_lbs_inds_vals_initbounds_local ) 
         {
                     
            if( !initlowerbounds && changed_clique_lbs_inds_vals_initbounds_local.second )
            {
               changed_clique_lbs_inds_vals_combined = changed_clique_lbs_inds_vals_initbounds_local.first;
               initlowerbounds = true;
            }
            else if( initlowerbounds && changed_clique_lbs_inds_vals_initbounds_local.second )
            {
               std::size_t keep = 0;
               std::size_t il = 0;
               for( std::size_t ic = 0; ic < changed_clique_lbs_inds_vals_combined.size(); ++ic )
               {
                  while( il < changed_clique_lbs_inds_vals_initbounds_local.first.size() && changed_clique_lbs_inds_vals_initbounds_local.first[il].first < changed_clique_lbs_inds_vals_combined[ic].first )
                     ++il;
                  if( il == changed_clique_lbs_inds_vals_initbounds_local.first.size() )
                     break;
                  if( changed_clique_lbs_inds_vals_initbounds_local.first[il].first != changed_clique_lbs_inds_vals_combined[ic].first )
                     continue;
                  if( num.isGT( changed_clique_lbs_inds_vals_combined[ic].second, changed_clique_lbs_inds_vals_initbounds_local.first[il].second ) )
                     changed_clique_lbs_inds_vals_combined[ic].second = changed_clique_lbs_inds_vals_initbounds_local.first[il].second;
                  if( keep != ic )
                     changed_clique_lbs_inds_vals_combined[keep] = std::move( changed_clique_lbs_inds_vals_combined[ic] );
                  ++keep;
                  ++il;
               }
               changed_clique_lbs_inds_vals_combined.erase( changed_clique_lbs_inds_vals_combined.begin() + keep, changed_clique_lbs_inds_vals_combined.end() );
            }
            
         });


         bool initupperbounds = initbounds;

         changed_clique_ubs_inds_vals_initbounds_thread.combine_each([&]( const std::pair<Vec<std::pair<int,REAL>>,bool>& changed_clique_ubs_inds_vals_initbounds_local ) 
         {
            
            if( !initupperbounds && changed_clique_ubs_inds_vals_initbounds_local.second )
            {
               changed_clique_ubs_inds_vals_combined = changed_clique_ubs_inds_vals_initbounds_local.first;
               initupperbounds = true;
            }
            else if( initupperbounds && changed_clique_ubs_inds_vals_initbounds_local.second )
            {
               std::size_t keep = 0;
               std::size_t il = 0;
               for( std::size_t ic = 0; ic < changed_clique_ubs_inds_vals_combined.size(); ++ic )
               {
                  while( il < changed_clique_ubs_inds_vals_initbounds_local.first.size() && changed_clique_ubs_inds_vals_initbounds_local.first[il].first < changed_clique_ubs_inds_vals_combined[ic].first )
                     ++il;
                  if( il == changed_clique_ubs_inds_vals_initbounds_local.first.size() )
                     break;
                  if( changed_clique_ubs_inds_vals_initbounds_local.first[il].first != changed_clique_ubs_inds_vals_combined[ic].first )
                     continue;
                  if( num.isLT( changed_clique_ubs_inds_vals_combined[ic].second, changed_clique_ubs_inds_vals_initbounds_local.first[il].second ) )
                     changed_clique_ubs_inds_vals_combined[ic].second = changed_clique_ubs_inds_vals_initbounds_local.first[il].second;
                  if( keep != ic )
                     changed_clique_ubs_inds_vals_combined[keep] = std::move( changed_clique_ubs_inds_vals_combined[ic] );
                  ++keep;
                  ++il;
               }
               changed_clique_ubs_inds_vals_combined.erase( changed_clique_ubs_inds_vals_combined.begin() + keep, changed_clique_ubs_inds_vals_combined.end() );
            }
         });


         initbounds = initupperbounds;
         changed_clique_lbs_inds_vals_initbounds_thread.clear();
         changed_clique_ubs_inds_vals_initbounds_thread.clear();

         batchstart = batchend;
         batchend = std::min( batchstart + 24, len );
      }

      bool init_subs = false;
      sub_candidates_thread.combine_each([&](const std::pair<std::vector<std::tuple<int,int, REAL, int, REAL>>,bool>& sub_candidates_local )
      {
         if( !init_subs && sub_candidates_local.second )
         {
            sub_candidates_combined = sub_candidates_local.first;
            init_subs = true;
         }
         else if( init_subs && sub_candidates_local.second )
         {
            int subs_size = 0;
            int subs_index = 0;
            for( int i = 0; i < static_cast<int>(sub_candidates_local.first.size()); i++ )
            {
               if( subs_index >= static_cast<int>(sub_candidates_combined.size()) )
                  break;
               if( std::get<0>( sub_candidates_local.first[i] ) < std::get<0>( sub_candidates_combined[subs_index] ) )
                  continue;
               while( std::get<0>( sub_candidates_local.first[i] ) > std::get<0>( sub_candidates_combined[subs_index] ) && subs_index < static_cast<int>(sub_candidates_combined.size()) - 1 )
                  subs_index++;
               if( std::get<0>( sub_candidates_local.first[i] ) == std::get<0>( sub_candidates_combined[subs_index] ) )
               {
                  /* We agree on the first fixing value */
                  if( num.isEq( std::get<2>( sub_candidates_local.first[i] ), std::get<2>( sub_candidates_combined[subs_index] ) )
                     && ( std::get<3>( sub_candidates_local.first[i] ) == -1 || std::get<3>( sub_candidates_combined[subs_index] ) == -1) )
                  {
                     std::get<1>( sub_candidates_combined[subs_index] ) = -1;
                     if( std::get<3>( sub_candidates_local.first[i] ) != -1 )
                     {
                        std::get<3>( sub_candidates_combined[subs_index] ) = std::get<3>( sub_candidates_local.first[i] );
                        std::get<4>( sub_candidates_combined[subs_index] ) = std::get<4>( sub_candidates_local.first[i] );
                     }
                  }
                  /* First and second fixings correspond */
                  else if( num.isEq( std::get<2>( sub_candidates_local.first[i] ), std::get<4>( sub_candidates_combined[subs_index] ) ) && std::get<1>( sub_candidates_combined[subs_index] ) != -1
                     && std::get<3>( sub_candidates_local.first[i] ) == -1 && std::get<3>( sub_candidates_combined[subs_index] ) != -1 )
                  {
                     std::get<3>( sub_candidates_combined[subs_index] ) = std::get<1>( sub_candidates_combined[subs_index] );
                     std::get<4>( sub_candidates_combined[subs_index] ) = std::get<2>( sub_candidates_combined[subs_index] );
                     std::get<1>( sub_candidates_combined[subs_index] ) = -1;
                     std::get<2>( sub_candidates_combined[subs_index] ) = std::get<2>( sub_candidates_local.first[i] );
                  }
                  else if( num.isEq( std::get<4>( sub_candidates_local.first[i] ), std::get<2>( sub_candidates_combined[subs_index] ) ) && std::get<1>( sub_candidates_local.first[i] ) != -1
                     && std::get<3>( sub_candidates_combined[subs_index] ) == -1 && std::get<3>( sub_candidates_local.first[i] ) != -1 )
                  {
                     std::get<3>( sub_candidates_combined[subs_index] ) = std::get<1>( sub_candidates_local.first[i] );
                     std::get<4>( sub_candidates_combined[subs_index] ) = std::get<2>( sub_candidates_local.first[i] );
                     std::get<1>( sub_candidates_combined[subs_index] ) = -1;
                  }
                  /* We get a second fixing */
                  else if( ( std::get<1>(sub_candidates_combined[subs_index]) != -1 || std::get<1>(sub_candidates_local.first[i]) != -1 )
                     && std::get<3>(sub_candidates_combined[subs_index]) == -1 && std::get<3>(sub_candidates_local.first[i]) == -1 )
                  {
                     if( std::get<1>(sub_candidates_local.first[i]) == -1 )
                     {
                        std::get<3>(sub_candidates_combined[subs_index]) = std::get<1>(sub_candidates_combined[subs_index]);
                        std::get<4>(sub_candidates_combined[subs_index]) = std::get<2>(sub_candidates_combined[subs_index]);
                        std::get<1>(sub_candidates_combined[subs_index]) = std::get<1>(sub_candidates_local.first[i]);
                        std::get<2>(sub_candidates_combined[subs_index]) = std::get<2>(sub_candidates_local.first[i]);
                     }
                     else
                     {
                        std::get<3>(sub_candidates_combined[subs_index]) = std::get<1>(sub_candidates_local.first[i]);
                        std::get<4>(sub_candidates_combined[subs_index]) = std::get<2>(sub_candidates_local.first[i]);
                     }
                  }
                  else
                     continue;
                  if( subs_index != subs_size )
                     sub_candidates_combined[subs_size] = std::move(sub_candidates_combined[subs_index]);
                  subs_size++;
               }
            }
            sub_candidates_combined.resize( subs_size );
         }
      });




      amount_of_work.combine_each([&]( int work ) {
         amountofwork += work;
      });
      amount_of_work.clear();

      
      changed_clique_lbs_inds_vals = changed_clique_lbs_inds_vals_combined;
      changed_clique_ubs_inds_vals = changed_clique_ubs_inds_vals_combined;
      sub_candidates = sub_candidates_combined;
      fix_to_zero = fix_to_zero_combined;

      return { fix_to_zero.end() - fix_to_zero.begin() == cliquelen && cliqueEquation, cliqueEquation && !equationBefore, cliquelen } ;
#else
      if(!equation)
      {
         reset();
         setProbingColumn(-1);

         cliqueEquation = false;

         propagateDomains();

         numpropagations += 1;
         if( isInfeasible() )
         {
            cliqueEquation = true;
         }
         else
         {
            for( int var = 0; var != static_cast<int>(probing_lower_bounds.size()); ++var )
            {
               if( num.isGT(probing_lower_bounds[var], problem.getLowerBounds()[var]) )
               {
                  changed_clique_lbs_inds_vals.emplace_back(var, probing_lower_bounds[var]);
               }
               if( num.isLT(probing_upper_bounds[var], problem.getUpperBounds()[var]) )
               {
                  changed_clique_ubs_inds_vals.emplace_back(var, probing_upper_bounds[var]);
               }
               if( num.isEq( probing_upper_bounds[var], probing_lower_bounds[var] ) && problem.getLowerBounds()[var] != problem.getUpperBounds()[var]
                  && !probing_domain_flags[var].test( ColFlag::kUbInf ) )
                  sub_candidates.emplace_back( var, -1, probing_upper_bounds[var], -1, REAL( 0 ) );
            }
            initbounds = true;
         }
         reset();
      }

      for( int i = 0; i < cliquelen; ++i )
      {
         if( ( static_cast<int>(changed_clique_lbs_inds_vals.size()) * 2
             + static_cast<int>(changed_clique_ubs_inds_vals.size()) * 2 - cliquelen + i * 4 ) < cliquelen * cliquereductionfactor
             && initbounds && cliquelen - i > minabortedvariables )
         {     
            fewreductions = true;
            return { false, cliqueEquation && !equationBefore, i } ;
         }
         reset();
         assert( probing_upper_bounds[varFromLit( cliqueind[i], ncols ).first] == 1.0 );
         assert( probing_lower_bounds[varFromLit( cliqueind[i], ncols ).first] == 0.0 );
         setProbingColumn( i );

         propagateDomains();

         numpropagations += 1;
         if( isInfeasible() )
         {
            fix_to_zero.emplace_back( probingLit );
            reset();
            continue;
         }
         if( !initbounds )
         {
            for( unsigned int var = 0; var != probing_lower_bounds.size(); ++var )
            {
               if( num.isGT( probing_lower_bounds[var], problem.getLowerBounds()[var] ) )
               {
                  changed_clique_lbs_inds_vals.emplace_back(std::pair<int,REAL> {var, probing_lower_bounds[var] } );
               }
               if( num.isLT( probing_upper_bounds[var], problem.getUpperBounds()[var] ) )
               {
                  changed_clique_ubs_inds_vals.emplace_back(std::pair<int,REAL> {var, probing_upper_bounds[var] } );
               }
               if( num.isEq( probing_upper_bounds[var], probing_lower_bounds[var] ) && problem.getLowerBounds()[var] != problem.getUpperBounds()[var]
                  && !probing_domain_flags[var].test( ColFlag::kUbInf ) )
                  sub_candidates.emplace_back( var, i, probing_upper_bounds[var], -1, REAL( 0 ) );
            }
            initbounds = true;
            reset();
            continue;
         }
         {
            std::size_t keep = 0;
            for( std::size_t k = 0; k < changed_clique_lbs_inds_vals.size(); ++k )
            {
               auto& entry = changed_clique_lbs_inds_vals[k];
               if( num.isLT( probing_lower_bounds[entry.first], entry.second ) )
                  entry.second = probing_lower_bounds[entry.first];
               if( !num.isLE( probing_lower_bounds[entry.first], problem.getLowerBounds()[entry.first] ) )
               {
                  if( keep != k )
                     changed_clique_lbs_inds_vals[keep] = std::move( entry );
                  ++keep;
               }
            }
            changed_clique_lbs_inds_vals.erase( changed_clique_lbs_inds_vals.begin() + keep, changed_clique_lbs_inds_vals.end() );
         }
         {
            std::size_t keep = 0;
            for( std::size_t k = 0; k < changed_clique_ubs_inds_vals.size(); ++k )
            {
               auto& entry = changed_clique_ubs_inds_vals[k];
               if( num.isGT( probing_upper_bounds[entry.first], entry.second ) )
                  entry.second = probing_upper_bounds[entry.first];
               if( !num.isGE( probing_upper_bounds[entry.first], problem.getUpperBounds()[entry.first] ) )
               {
                  if( keep != k )
                     changed_clique_ubs_inds_vals[keep] = std::move( entry );
                  ++keep;
               }
            }
            changed_clique_ubs_inds_vals.erase( changed_clique_ubs_inds_vals.begin() + keep, changed_clique_ubs_inds_vals.end() );
         }
         int subsize = 0;
            for( int var = 0; var < static_cast<int>(sub_candidates.size()); ++var )
            {
               /* We need to have a fixing */
               if( !num.isEq( probing_upper_bounds[std::get<0>( sub_candidates[var] )], probing_lower_bounds[std::get<0>( sub_candidates[var] )] )
                  || probing_domain_flags[std::get<0>( sub_candidates[var] )].test( ColFlag::kUbInf ) )
                  continue;
               /* There can only be two different fixing values */
               if( std::get<3>( sub_candidates[var] ) != -1 && (!num.isEq( probing_upper_bounds[std::get<0>( sub_candidates[var] )],
               std::get<2>( sub_candidates[var] )) && !num.isEq( probing_upper_bounds[std::get<0>( sub_candidates[var] )],
               std::get<4>( sub_candidates[var] ) ) ) )
                  continue;
               /* Only one of the fixings (that in first position) may be attained multiple times, the all zero fixing can't be the other one */
               if( std::get<1>( sub_candidates[var] ) == -1 && num.isEq( probing_upper_bounds[std::get<0>( sub_candidates[var] )],
               std::get<4>( sub_candidates[var] ) ) && std::get<3>( sub_candidates[var] ) != -1 )
                  continue;
               /* If this is first occasion of the second fixing, insert it */
               if( std::get<3>( sub_candidates[var] ) == -1
                  && !num.isEq(std::get<2>( sub_candidates[var] ), probing_upper_bounds[std::get<0>( sub_candidates[var] )] ) )
               {
                  std::get<3>( sub_candidates[var] ) = i;
                  std::get<4>( sub_candidates[var] ) = probing_upper_bounds[std::get<0>( sub_candidates[var] )];
               }
               /* If this is the second occasion of the second fixing, switch it with the first */
               else if( num.isEq( probing_upper_bounds[std::get<0>( sub_candidates[var] )],
               std::get<4>( sub_candidates[var] ) ) && std::get<3>( sub_candidates[var] ) != -1 )
               {
                  std::get<4>( sub_candidates[var] ) = std::get<2>( sub_candidates[var] );
                  std::get<3>( sub_candidates[var] ) = std::get<1>( sub_candidates[var] );
                  std::get<1>( sub_candidates[var] ) = -1;
                  std::get<2>( sub_candidates[var] ) = probing_upper_bounds[std::get<0>( sub_candidates[var] )];
               }
               /* If this is the second occasion of the first fixing, mark it */
               else if( std::get<1>( sub_candidates[var] ) != -1 )
                  std::get<1>( sub_candidates[var] ) = -1;
               if( subsize != var )
                  sub_candidates[subsize] = std::move( sub_candidates[var] );
               ++subsize;
            }
            sub_candidates.resize( subsize );
         reset();
       }

      return { fix_to_zero.end() - fix_to_zero.begin() == cliquelen && cliqueEquation, cliqueEquation && !equationBefore, cliquelen } ;
#endif
   }

   /// sets the literals of the clique for probing: col == -1 sets all literals
   /// to false, otherwise the literal at position col is set to true and all
   /// other literals are set to false
   void
   setProbingColumn( const int col )
   {
      if( col == -1 )
      {
         probingLit = -1;
         probingCol = varFromLit( cliqueind[0], ncols ).first;
         for( int i = 0; i < cliquelen; ++i )
            setLiteral( cliqueind[i], false );
      }
      else
      {
         assert(col >= 0 && col < static_cast<int>(cliqueind.size() ));
         probingLit = cliqueind[col];
         probingCol = varFromLit( probingLit, ncols ).first;
         setLiteral( probingLit, true );
         for( int i = 0; i < cliquelen; ++i )
         {
            if( i == col )
               continue;
            setLiteral( cliqueind[i], false );
         }
      }
   }

   /// a positive literal is true iff the column is 1, a negative literal is
   /// true iff the column is 0
   void
   setLiteral( const int lit, const bool value )
   {
      const auto var = varFromLit( lit, ncols );
      if( var.second == value )
         changeLb( var.first, 1.0 );
      else
         changeUb( var.first, 0.0 );
   }

   void
   resetClique()
   {
    assert( alreadyinitialized == true );
    reset();
    changed_clique_ubs_inds_vals.clear();
    changed_clique_lbs_inds_vals.clear();
    assert(changed_clique_ubs_inds_vals.empty());
    assert(changed_clique_lbs_inds_vals.empty());
    sub_candidates.clear();
    fix_to_zero.clear();
    cliqueind.clear();
    probingClique = -1;
    cliquelen = -1;
    cliqueEquation = false;
    equationBefore = false;
    fewreductions = false;
    numpropagations = 0;

    alreadyinitialized = false;
   }

   void
   activityChanged( ActivityChange actchange, int rowid,
                    RowActivity<REAL>& activity );
   void
   changeLb( int col, REAL newlb );

   void
   changeUb( int col, REAL newub );

   bool
   analyzeImplications();

   void
   propagateDomains();

   bool
   isInfeasible() const
   {
      return infeasible;
   }

   int
   getNumSubstitutions() const
   {
      return static_cast<int>( substitutions.size() );
   }

   Vec<CliqueProbingBoundChg<REAL>>&
   getProbingBoundChanges()
   {
      return boundChanges;
   }


   Vec<CliqueProbingSubstitution<REAL>>&
   getProbingSubstitutions()
   {
      return substitutions;
   }

   const Vec<CliqueProbingBoundChg<REAL>>&
   getProbingBoundChanges() const
   {
      return boundChanges;
   }

   const Vec<CliqueProbingSubstitution<REAL>>&
   getProbingSubstitutions() const
   {
      return substitutions;
   }

   int64_t
   getAmountOfWork() const
   {
      return amountofwork;
   }

   int
   getNumPropagations()
   {
      return numpropagations;
   }

   const Vec<REAL>&
   getProbingLowerBounds() const
   {
      return probing_lower_bounds;
   }

   const Vec<REAL>&
   getProbingUpperBounds() const
   {
      return probing_upper_bounds;
   }

   const Vec<ColFlags>&
   getProbingDomainFlags() const
   {
      return probing_domain_flags;
   }

   void
   clearResults()
   {
      amountofwork = 0;
      boundChanges.clear();
      substitutions.clear();
   }

   void
   clearAmountOfWork()
   {
      amountofwork = 0;
   }

   bool
   stillRunning()
   {
      return alreadyinitialized ;
   }

 private:
   // reference to problem and numerics class
   const Problem<REAL>& problem;
   const Num<REAL>& num;
   REAL minintdomred;
   REAL mincontdomred;

   // datastructures used for probing
   Vec<int> changed_lbs;
   Vec<int> changed_ubs;
   Vec<int> changed_activities;
   Vec<REAL> probing_lower_bounds;
   Vec<REAL> probing_upper_bounds;
   Vec<ColFlags> probing_domain_flags;
   Vec<RowActivity<REAL>> probing_activities;

   Vec<std::pair<int,REAL>> changed_clique_lbs_inds_vals;
   Vec<std::pair<int,REAL>> changed_clique_ubs_inds_vals;

   Vec<int> binary_inds;
   /* First int for variable index, second int for index of variable that caused first fixing (-1 if this was the all zero assignment or if the fixing has
    * already occurred at least twice, this fixing is also always moved to be the first), first REAL for first fixing value, third int for variable index
    * that caused the second fixing (-1 if this hasn't occurred yet), second REAL for second fixing value */
   Vec<std::tuple<int,int,REAL,int,REAL>> sub_candidates;
   Vec<int> fix_to_zero;

   Vec<int> prop_activities;
   Vec<int> next_prop_activities;

   bool infeasible;
   int round;
   int ncols;
   int probingCol;
   int probingLit;
   int probingClique;
   bool probingValue;
   Vec<int> cliqueind;
   int cliquelen;
   bool cliqueEquation;
   bool equationBefore;

   bool alreadyinitialized = false;

   // datastructures for storing result of probing on one value
   Vec<CliqueProbingBoundChg<REAL>> otherValueImplications;
   bool otherValueInfeasible;
   Vec<bool> infeasibleAssignments;

   // results of probing and statistics
   Vec<CliqueProbingBoundChg<REAL>> boundChanges;
   Vec<CliqueProbingSubstitution<REAL>> substitutions;

   int64_t amountofwork;
   
   bool fewreductions;
   int numpropagations = 0;
};

#ifndef PAPILO_HEADER_ONLY
extern template class PAPILO_EXPORT_TEMPLATE CliqueProbingView<double>;
extern template class PAPILO_EXPORT_TEMPLATE CliqueProbingView<Quad>;
extern template class PAPILO_EXPORT_TEMPLATE CliqueProbingView<Rational>;
#endif /* !PAPILO_HEADER_ONLY */

template <typename REAL>
CliqueProbingView<REAL>::CliqueProbingView( const Problem<REAL>& problem_,
                                const Num<REAL>& num_ )
    : problem( problem_ ), num( num_ ),
      probing_lower_bounds( problem_.getLowerBounds() ),
      probing_upper_bounds( problem_.getUpperBounds() ),
      probing_domain_flags( problem_.getColFlags() ),
      probing_activities( problem_.getRowActivities() )
{
   round = -2;
   infeasible = false;
   amountofwork = 0;
   numpropagations = 0;
   ncols = problem_.getNCols();
   probingCol = -1;
   probingLit = -1;
   probingClique = -1;
   probingValue = false;
   otherValueInfeasible = false;
   minintdomred = num.getFeasTol() * 1000;
   mincontdomred = 0.3;

   alreadyinitialized = false;
}

template <typename REAL>
void
CliqueProbingView<REAL>::reset()
{
   const Vec<int>& rowsize = problem.getConstraintMatrix().getRowSizes();

   const auto& orig_lbs = problem.getLowerBounds();
   for( int i : changed_lbs )
   {
      if( i < 0 )
      {
         int c = -i - 1;
         assert( !probing_domain_flags[c].test( ColFlag::kLbUseless ) &&
                 problem.getColFlags()[c].test( ColFlag::kLbUseless ) );
         probing_domain_flags[c].set( ColFlag::kLbUseless );
#ifndef NDEBUG
         probing_lower_bounds[c] = orig_lbs[c];
#endif
      }
      else
         probing_lower_bounds[i] = orig_lbs[i];
   }
   changed_lbs.clear();

   const auto& orig_ubs = problem.getUpperBounds();
   for( int i : changed_ubs )
   {
      if( i < 0 )
      {
         int c = -i - 1;
         assert( !probing_domain_flags[c].test( ColFlag::kUbUseless ) &&
                 problem.getColFlags()[c].test( ColFlag::kUbUseless ) );
         probing_domain_flags[c].set( ColFlag::kUbUseless );
#ifndef NDEBUG
         probing_upper_bounds[c] = orig_ubs[c];
#endif
      }
      else
         probing_upper_bounds[i] = orig_ubs[i];
   }
   changed_ubs.clear();

   const auto& orig_activities = problem.getRowActivities();
   for( int i : changed_activities )
   {
      amountofwork += rowsize[i];
      probing_activities[i] = orig_activities[i];
   }
   changed_activities.clear();

   // reset should result in original domains and activities
   assert( std::equal( orig_lbs.begin(), orig_lbs.end(),
                       probing_lower_bounds.begin() ) );
   assert( std::equal( orig_ubs.begin(), orig_ubs.end(),
                       probing_upper_bounds.begin() ) );
   assert( std::equal(
       orig_activities.begin(), orig_activities.end(),
       probing_activities.begin(),
       []( const RowActivity<REAL>& a, const RowActivity<REAL>& b ) {
          return a.ninfmax == b.ninfmax && a.ninfmin == b.ninfmin &&
                 a.min == b.min && a.max == b.max &&
                 a.lastchange == b.lastchange;
       } ) );

   round = -2;
   prop_activities.clear();
   next_prop_activities.clear();
   infeasible = false;
   probingCol = -1;
   probingLit = -1;
}

template <typename REAL>
void
CliqueProbingView<REAL>::activityChanged( ActivityChange actchange, int rowid,
                                    RowActivity<REAL>& activity )
{
   const auto& consMatrix = problem.getConstraintMatrix();
   const auto& lhs = consMatrix.getLeftHandSides();
   const auto& rhs = consMatrix.getRightHandSides();
   const auto& rflags = consMatrix.getRowFlags();

   // mark the lastchange fields with round values starting from -2
   // and counting backward By doing this we avoid that we need to
   // alter the lastchange field after copying the original activities
   // since they are always larger or equal to -1
   if( activity.lastchange > -2 )
      changed_activities.push_back(
          rowid ); // activity was changed for the first time

   if( activity.lastchange != round )
      next_prop_activities.push_back( rowid );

   activity.lastchange = round;

   // check if the updated activity is reliable or if it is zero relative to
   // the initial activity
   const RowActivity<REAL>& origactivity = problem.getRowActivities()[rowid];

   bool unreliable;

   if( actchange == ActivityChange::kMin )
      unreliable = ( activity.ninfmin <= 1 && activity.min != 0 &&
                     origactivity.min != 0 &&
                     num.isZero( activity.min / origactivity.min ) );
   else
      unreliable = ( activity.ninfmax <= 1 && activity.max != 0 &&
                     origactivity.max != 0 &&
                     num.isZero( activity.max / origactivity.max ) );

   if( unreliable )
   {
      auto rowvec = problem.getConstraintMatrix().getRowCoefficients( rowid );

      activity = compute_row_activity( rowvec.getValues(), rowvec.getIndices(),
                                       rowvec.getLength(), probing_lower_bounds,
                                       probing_upper_bounds,
                                       probing_domain_flags, round );
   }

   // check for infeasibility
   if( actchange == ActivityChange::kMin && activity.ninfmin == 0 &&
       !rflags[rowid].test( RowFlag::kRhsInf ) &&
       num.isFeasLT( rhs[rowid], activity.min ) &&
       num.isSafeLT( rhs[rowid], activity.min ) )
   {
      Message::debug( this,
                      "[{}:{}] probing on col {} with val {} is infeasible min "
                      "activity is {:.15}, right hand side is {:.15}, and "
                      "original max activity was {:.15}\n",
                      __FILE__, __LINE__, probingCol, probingValue,
                      double( activity.min ), double( rhs[rowid] ),
                      double( problem.getRowActivities()[rowid].min ) );
      infeasible = true;
   }

   if( actchange == ActivityChange::kMax && activity.ninfmax == 0 &&
       !rflags[rowid].test( RowFlag::kLhsInf ) &&
       num.isFeasGT( lhs[rowid], activity.max ) &&
       num.isSafeGT( lhs[rowid], activity.max ) )
   {
      Message::debug( this,
                      "[{}:{}] probing on col {} with val {} is infeasible max "
                      "activity is {:.15}, left hand side is {:.15}, and "
                      "original max activity was {:.15}\n",
                      __FILE__, __LINE__, probingCol, probingValue,
                      double( activity.max ), double( lhs[rowid] ),
                      double( problem.getRowActivities()[rowid].max ) );
      infeasible = true;
   }
}

template <typename REAL>
void
CliqueProbingView<REAL>::changeLb( int col, REAL newlb )
{
   const auto& consMatrix = problem.getConstraintMatrix();
   auto colvec = consMatrix.getColumnCoefficients( col );
   const auto& orig_lbs = problem.getLowerBounds();

   // bound must be tighter than current domains
   bool lbinf = probing_domain_flags[col].test( ColFlag::kLbUseless );
   assert( lbinf || probing_lower_bounds[col] != newlb );

   Message::debug( this, "changing probing lower bound of col {} to {}\n", col,
                   double( newlb ) );

   if( lbinf )
   {
      // bound was not altered yet, store the negative (index + 1) to
      // indicate that the infinity flag was altered
      probing_domain_flags[col].unset( ColFlag::kLbUseless );
      changed_lbs.push_back( -col - 1 );
   }
   else if( probing_lower_bounds[col] == orig_lbs[col] &&
            !problem.getColFlags()[col].test( ColFlag::kLbUseless ) )
      // if bound was not altered yet remember it in the index vector
      changed_lbs.push_back( col );

   // change the bound in the domain vector
   REAL oldlb = probing_lower_bounds[col];
   probing_lower_bounds[col] = newlb;

   // update the probing activities by using the column view
   update_activities_after_boundchange(
       colvec.getValues(), colvec.getIndices(), colvec.getLength(),
       BoundChange::kLower, oldlb, newlb, lbinf, probing_activities,
       [this]( ActivityChange actChange, int rowid,
               RowActivity<REAL>& activity ) {
          activityChanged( actChange, rowid, activity );
       },
       true );
}

template <typename REAL>
void
CliqueProbingView<REAL>::changeUb( int col, REAL newub )
{
   const auto& consMatrix = problem.getConstraintMatrix();
   auto colvec = consMatrix.getColumnCoefficients( col );
   const auto& orig_ubs = problem.getUpperBounds();

   // bound must be tighter than current domains
   bool ubinf = probing_domain_flags[col].test( ColFlag::kUbUseless );
   assert( ubinf || probing_upper_bounds[col] != newub );

   Message::debug( this, "changing probing upper bound of col {} to {}\n", col,
                   double( newub ) );

   if( ubinf )
   {
      // bound was not altered yet, store the negative (index + 1) to
      // indicate that the infinity flag was altered
      probing_domain_flags[col].unset( ColFlag::kUbUseless );
      changed_ubs.push_back( -col - 1 );
   }
   else if( probing_upper_bounds[col] == orig_ubs[col] &&
            !problem.getColFlags()[col].test( ColFlag::kUbUseless ) )
      // if bound was not altered yet remember it in the index vector
      changed_ubs.push_back( col );

   // change the bound in the domain vector
   REAL oldub = probing_upper_bounds[col];
   probing_upper_bounds[col] = newub;

   // update the probing activities by using the column view
   update_activities_after_boundchange(
       colvec.getValues(), colvec.getIndices(), colvec.getLength(),
       BoundChange::kUpper, oldub, newub, ubinf, probing_activities,
       [this]( ActivityChange actChange, int rowid,
               RowActivity<REAL>& activity ) {
          activityChanged( actChange, rowid, activity );
       },
       true );
}


template <typename REAL>
bool
CliqueProbingView<REAL>::analyzeImplications()
{
   // fix_to_zero contains the literals that are set to false
   for( int ind = 0; ind < static_cast<int>(fix_to_zero.end() - fix_to_zero.begin()); ++ind )
   {
      const auto var = varFromLit( fix_to_zero[ind], ncols );
      if( var.second )
         boundChanges.emplace_back(
            CliqueProbingBoundChg<REAL>( true, var.first, 0.0, -1 ) );
      else
         boundChanges.emplace_back(
            CliqueProbingBoundChg<REAL>( false, var.first, 1.0, -1 ) );
   }
   const int firstcliquecol = varFromLit( cliqueind[0], ncols ).first;
   if( fix_to_zero.end() - fix_to_zero.begin() == cliquelen && cliqueEquation )
   {
      return true;
   }

   if( fewreductions )
      return false;
   else
   {
      for( const auto& col : changed_clique_lbs_inds_vals )
      {
         boundChanges.emplace_back(
            CliqueProbingBoundChg<REAL>( false, col.first, col.second, firstcliquecol ) );
      }
      for( const auto& col : changed_clique_ubs_inds_vals )
      {
         boundChanges.emplace_back(
            CliqueProbingBoundChg<REAL>( true, col.first, col.second, firstcliquecol ) );
      }
      for( int ind = 0; ind < static_cast<int>(sub_candidates.size()); ++ind )
      {
         const auto& cand = sub_candidates[ind];
         if( std::get<3>( cand ) == -1 )
            continue;
         const int col = std::get<0>( cand );
         const REAL firstvalue = std::get<2>( cand );
         const REAL secondvalue = std::get<4>( cand );
         const auto second = varFromLit( cliqueind[std::get<3>( cand )], ncols );
         bool usesecond = second.first != col;
         bool usefirst = false;
         if( std::get<1>( cand ) != -1 )
         {
            const auto first = varFromLit( cliqueind[std::get<1>( cand )], ncols );
            usefirst = first.first != col && ( !usesecond || first.first < second.first );
            if( usefirst )
               usesecond = false;
         }
         if( !usesecond && !usefirst )
            continue;
         const auto lit = usefirst ? varFromLit( cliqueind[std::get<1>( cand )], ncols ) : second;
         const REAL valuetrue = usefirst ? firstvalue : secondvalue;
         const REAL valuefalse = usefirst ? secondvalue : firstvalue;
         if( lit.second )
            substitutions.emplace_back(
               CliqueProbingSubstitution<REAL>( col, valuetrue - valuefalse, lit.first, valuefalse ) );
         else
            substitutions.emplace_back(
               CliqueProbingSubstitution<REAL>( col, valuefalse - valuetrue, lit.first, valuetrue ) );
      }
      return false;
   }
}

template <typename REAL>
void
CliqueProbingView<REAL>::propagateDomains()
{
   const auto& consMatrix = problem.getConstraintMatrix();
   const auto& lhs = consMatrix.getLeftHandSides();
   const auto& rhs = consMatrix.getRightHandSides();
   const auto& rflags = consMatrix.getRowFlags();

   using std::swap;

   swap( prop_activities, next_prop_activities );
   next_prop_activities.clear();

   while( !prop_activities.empty() )
   {
      int curr_round = round--;

      Message::debug( this,
                      "starting probing propagation round {} on {} rows\n",
                      -curr_round - 2, prop_activities.size() );

      for( int candrow : prop_activities )
      {
         bool propagate = false;

         if( !rflags[candrow].test( RowFlag::kRhsInf ) &&
             probing_activities[candrow].ninfmin <= 1 )
            propagate = true;

         if( !rflags[candrow].test( RowFlag::kLhsInf ) &&
             probing_activities[candrow].ninfmax <= 1 )
            propagate = true;

         if( !propagate )
            continue;

         auto rowvec = consMatrix.getRowCoefficients( candrow );

         propagate_row( num, candrow,
             rowvec.getValues(), rowvec.getIndices(), rowvec.getLength(),
             probing_activities[candrow], lhs[candrow], rhs[candrow],
             rflags[candrow], probing_lower_bounds, probing_upper_bounds,
             probing_domain_flags,
             [this]( BoundChange bndChg, int colid, REAL newbound , int row ) {
                if( num.isHugeVal( newbound ) )
                   return;

                bool isint = probing_domain_flags[colid].test(
                    ColFlag::kIntegral, ColFlag::kImplInt );

                if( bndChg == BoundChange::kLower )
                {
                   if( isint )
                      newbound = num.feasCeil( newbound );

                   if( !probing_domain_flags[colid].test( ColFlag::kUbInf ) &&
                       newbound > probing_upper_bounds[colid] )
                   {
                      if( num.isFeasGT( newbound,
                                        probing_upper_bounds[colid] ) )
                      {
                         Message::debug( this,
                                         "[{}:{}] probing on col {} with "
                                         "val {} is infeasible\n",
                                         __FILE__, __LINE__, probingCol,
                                         probingValue );
                         infeasible = true;
                         return;
                      }

                      newbound = probing_upper_bounds[colid];
                   }

                   REAL delta = newbound - probing_lower_bounds[colid];
                   bool finiteDomain =
                       !probing_domain_flags[colid].test( ColFlag::kUbInf );

                   REAL mindomred = isint ? minintdomred : mincontdomred;

                   // Boundchanges on unbounded variables [lb, inf) or (-inf, ub]
                   // are ignored since their fixing will probably not lead to
                   // additional fixings nor infeasibility
                   // but will trigger a huge sequence of bound changes
                   if( probing_domain_flags[colid].test(
                           ColFlag::kLbUseless ) ||
                       ( finiteDomain && delta > 0 &&
                         ( delta / ( probing_upper_bounds[colid] -
                                     probing_lower_bounds[colid] ) >=
                           mindomred ) ) )
                      changeLb( colid, newbound );
                }
                else
                {
                   assert( bndChg == BoundChange::kUpper );
                   if( isint )
                      newbound = num.feasFloor( newbound );

                   if( !probing_domain_flags[colid].test( ColFlag::kLbInf ) &&
                       newbound < probing_lower_bounds[colid] )
                   {
                      if( num.isFeasLT( newbound,
                                        probing_lower_bounds[colid] ) )
                      {
                         Message::debug( this,
                                         "[{}:{}] probing on col {} with "
                                         "val {} is infeasible\n",
                                         __FILE__, __LINE__, probingCol,
                                         probingValue );
                         infeasible = true;
                         return;
                      }

                      newbound = probing_lower_bounds[colid];
                   }

                   REAL delta = probing_upper_bounds[colid] - newbound;
                   bool finiteDomain =
                       !probing_domain_flags[colid].test( ColFlag::kLbInf );

                   REAL mindomred = isint ? minintdomred : mincontdomred;

                   // Boundchanges on unbounded variables [lb, inf) or (-inf, ub]
                   // are ignored since their fixing will probably not lead to
                   // additional fixings nor infeasibility
                   // but will trigger a huge sequence of bound changes
                   if( probing_domain_flags[colid].test(
                           ColFlag::kUbUseless ) ||
                       ( finiteDomain && delta > 0 &&
                         ( delta / ( probing_upper_bounds[colid] -
                                     probing_lower_bounds[colid] ) >=
                           mindomred ) ) )
                      changeUb( colid, newbound );
                }
             } );
         if( infeasible )
            return;
      }

      swap( prop_activities, next_prop_activities );
      next_prop_activities.clear();
   }
}

} // namespace papilo

#endif
