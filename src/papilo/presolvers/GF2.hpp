/*
 * SPDX-FileCopyrightText: Copyright (c) 2025, NVIDIA CORPORATION & AFFILIATES. All rights reserved.
 * SPDX-License-Identifier: Apache-2.0
 */


/*
 * GF(2) Presolve Explanation:
 *
 * This routine simplifies binary (0/1) constraints using linear algebra over GF(2),
 * the finite field with two elements (0 and 1) where:
 *    - Addition is modulo 2 (1 + 1 = 0, like XOR)
 *    - Multiplication is normal (1*1 = 1, 0*1 = 0)
 *
 * Steps:
 * 1. Represent all binary constraints as a matrix equation over GF(2):
 *       A * x = b (mod 2)
 * 2. Perform Gaussian elimination modulo 2:
 *       - Choose pivot rows and eliminate 1s in the same column in other rows using XOR
 *       - Repeat for all columns to simplify the system
 * 3. From the simplified system:
 *       - Fix variables (set some x_i = 0 or 1)
 *
 */

#ifndef _PAPILO_PRESOLVERS_GF2_HPP_
#define _PAPILO_PRESOLVERS_GF2_HPP_

#include <unordered_map>

#include "papilo/core/PresolveMethod.hpp"
#include "papilo/core/Problem.hpp"
#include "papilo/core/ProblemUpdate.hpp"

namespace papilo
{

const static int DEFAULT_GF2_LIMIT = 1000;

/// presolver that solves systems of parity (XOR) equations over GF(2) and
/// fixes the participating variables if the solution is unique
template <typename REAL>
class GF2 final : public PresolveMethod<REAL>
{

   int limit = DEFAULT_GF2_LIMIT;


 public:
   GF2() : PresolveMethod<REAL>()
   {
      this->setName( "gf2" );
      this->setTiming( PresolverTiming::kMedium );
      this->setType( PresolverType::kIntegralCols );
   }

   bool
   check_variables_and_coeff_in_constraint(
       const Vec<ColFlags>& col_flags,
       const std::vector<REAL, typename AllocatorTraits<REAL>::type>&
           lower_bounds,
       const std::vector<REAL, typename AllocatorTraits<REAL>::type>&
           upper_bounds,
       std::unordered_map<size_t, size_t>& gf2_bin_vars,
       std::unordered_map<size_t, size_t>& gf2_key_vars, int& key_var_idx,
       REAL& key_var_coeff, Vec<std::pair<size_t, REAL>>& constraint_bin_vars,
       const SparseVectorView<REAL>& row_coeff, const Num<REAL>& num );

   PresolveStatus
   execute( const Problem<REAL>& problem,
            const ProblemUpdate<REAL>& problemUpdate, const Num<REAL>& num,
            Reductions<REAL>& reductions, const Timer& timer,
            int& reason_of_infeasibility ) override;

   void
   addPresolverParams( ParameterSet& paramSet ) override
   {
      paramSet.addParameter( "gf2.limit",
                             "Upper bound on the number of constraints considered during GF2 presolver processing.", limit
                             , DEFAULT_GF2_LIMIT );
   }

   struct gf2_constraint_t
   {
      size_t cstr_idx;
      Vec<std::pair<size_t, REAL>> bin_vars;
      std::pair<size_t, REAL> key_var;
      size_t rhs; // 0 or 1

      gf2_constraint_t() = default;
      gf2_constraint_t( size_t cstr_idx,
                        std::vector<std::pair<size_t, REAL>> bin_vars,
                        std::pair<size_t, REAL> key_var, size_t rhs )
          : cstr_idx( cstr_idx ), bin_vars( std::move( bin_vars ) ),
            key_var( key_var ), rhs( rhs )
      {
      }
      gf2_constraint_t( const gf2_constraint_t& other ) = default;
      gf2_constraint_t( gf2_constraint_t&& other ) noexcept = default;
      gf2_constraint_t&
      operator=( const gf2_constraint_t& other ) = default;
      gf2_constraint_t&
      operator=( gf2_constraint_t&& other ) noexcept = default;
   };
};

#ifndef PAPILO_HEADER_ONLY
extern template class PAPILO_EXPORT_TEMPLATE GF2<double>;
extern template class PAPILO_EXPORT_TEMPLATE GF2<Quad>;
extern template class PAPILO_EXPORT_TEMPLATE GF2<Rational>;
#endif /* !PAPILO_HEADER_ONLY */

template <typename i_t>
static i_t
positive_modulo( i_t i, i_t n )
{
   return ( i % n + n ) % n;
}

enum class GF2SolveResult
{
   kUnique,     // the system has exactly one solution, stored in x
   kSingular,   // the system is consistent but has several solutions
   kInconsistent // the system has no solution
};

// this is kind-of a stopgap implementation (as in practice MIPLIB2017 only
// contains a couple of GF2 problems and they're small) but cuDSS could be used
// for this since A is likely to be sparse and low-bandwidth (i think?) unlikely
// to occur in real-world problems however. doubt it'd be worth the effort
// trashes A and b
static inline GF2SolveResult
gf2_solve( std::vector<std::vector<int>>& A, std::vector<int>& b,
           std::vector<int>& x )
{
   const int N = static_cast<int>( A.size() );
   int rank = 0;
   for( int col = 0; col < N; ++col )
   {
      int pivot = -1;
      for( int row = rank; row < N; ++row )
      {
         if( A[row][col] )
         {
            pivot = row;
            break;
         }
      }
      // no pivot: the column is free, the system is rank deficient
      if( pivot == -1 )
         continue;

      std::swap( A[rank], A[pivot] );
      std::swap( b[rank], b[pivot] );

      // eliminate the column in all other rows (Gauss-Jordan)
      for( int row = 0; row < N; ++row )
      {
         if( row != rank && A[row][col] )
         {
            for( int k = col; k < N; ++k )
               A[row][k] ^= A[rank][k];
            b[row] ^= b[rank];
         }
      }
      ++rank;
   }

   // rows rank..N-1 are zero now; a nonzero right hand side means 0 = 1
   for( int row = rank; row < N; ++row )
      if( b[row] )
         return GF2SolveResult::kInconsistent;

   if( rank < N )
      return GF2SolveResult::kSingular;

   // full rank: A is the identity matrix
   for( int i = 0; i < N; ++i )
      x[i] = b[i];
   return GF2SolveResult::kUnique;
}

template <typename REAL>
bool
GF2<REAL>::check_variables_and_coeff_in_constraint(
    const Vec<ColFlags>& col_flags,
    const std::vector<REAL, typename AllocatorTraits<REAL>::type>& lower_bounds,
    const std::vector<REAL, typename AllocatorTraits<REAL>::type>& upper_bounds,
    std::unordered_map<size_t, size_t>& gf2_bin_vars,
    std::unordered_map<size_t, size_t>& gf2_key_vars, int& key_var_idx,
    REAL& key_var_coeff, Vec<std::pair<size_t, REAL>>& constraint_bin_vars,
    const SparseVectorView<REAL>& row_coeff, const Num<REAL>& num )
{
   const int* row_indices = row_coeff.getIndices();
   const REAL* row_values = row_coeff.getValues();
   const int row_length = row_coeff.getLength();
   for( int j = 0; j < row_length; ++j )
   {
      if( !num.isIntegral( row_values[j] ) )
         return false;

      int var_idx = row_indices[j];

      REAL coeff = num.round( row_values[j] );

      // Check if variable is integer
      if( !col_flags[var_idx].test( ColFlag::kIntegral ) )
         return false;

      bool is_binary = col_flags[var_idx].test( ColFlag::kLbInf ) ? false
                       : col_flags[var_idx].test( ColFlag::kUbInf )
                           ? false
                           : ( lower_bounds[var_idx] == 0.0 &&
                               upper_bounds[var_idx] == 1.0 );

      bool abs2 = coeff == 2 || coeff == -2;
      bool abs1 = coeff == 1 || coeff == -1;
      // Check coefficient constraints
      if( is_binary && !abs1 && !abs2 )
         return false;
      if( !is_binary && !abs2 )
         return false;

      // Key variable (coefficient of 2)
      if( abs2 )
      {
         if( key_var_idx != -1 )
            return false;

         key_var_idx = var_idx;
         key_var_coeff = coeff;
      }
      else
      {
         // Binary variable
         constraint_bin_vars.push_back( { var_idx, coeff } );
      }
   }

   if( key_var_idx == -1 )
      return false;

   // the row is a GF2 row: only now register its variables
   gf2_key_vars.insert( { static_cast<size_t>( key_var_idx ),
                          gf2_key_vars.size() } );
   for( const auto& bin : constraint_bin_vars )
      gf2_bin_vars.insert( { bin.first, gf2_bin_vars.size() } );
   return true;
}

template <typename REAL>
PresolveStatus
GF2<REAL>::execute( const Problem<REAL>& problem,
                    const ProblemUpdate<REAL>& problemUpdate,
                    const Num<REAL>& num, Reductions<REAL>& reductions,
                    const Timer& timer, int& reason_of_infeasibility )
{
   const auto& constraint_matrix = problem.getConstraintMatrix();
   const auto& lhs_values = constraint_matrix.getLeftHandSides();
   const auto& domains = problem.getVariableDomains();
   const auto& col_flags = domains.flags;
   const auto& lower_bounds = domains.lower_bounds;
   const auto& upper_bounds = domains.upper_bounds;

   const int num_rows = constraint_matrix.getNRows();

   std::unordered_map<size_t, size_t> gf2_bin_vars;
   std::unordered_map<size_t, size_t> gf2_key_vars;
   std::vector<gf2_constraint_t> gf2_constraints;

   for( int cstr_idx = 0; cstr_idx < num_rows; ++cstr_idx )
   {
      int key_var_idx = -1;
      REAL key_var_coeff = 0.0;

      std::vector<std::pair<size_t, REAL>> constraint_bin_vars;

      // Check constraint coefficients
      auto row_coeff = constraint_matrix.getRowCoefficients( cstr_idx );
      REAL rhs = num.round( lhs_values[cstr_idx] );

      // Check if this is an equality constraint
      if( problem.getRowFlags()[cstr_idx].test( RowFlag::kRedundant ) ||
          !problem.getRowFlags()[cstr_idx].test( RowFlag::kEquation ) ||
          !num.isIntegral( lhs_values[cstr_idx] ) )
         continue;

      // Only accept 0, 1, -1 as rhs
      if( rhs != 0.0 && rhs != 1.0 && rhs != -1.0 )
         continue;

      if( !check_variables_and_coeff_in_constraint(
              col_flags, lower_bounds, upper_bounds, gf2_bin_vars, gf2_key_vars,
              key_var_idx, key_var_coeff, constraint_bin_vars, row_coeff,
              num ) )
         continue;

      gf2_constraints.emplace_back(
          static_cast<size_t>( cstr_idx ), std::move( constraint_bin_vars ),
          std::pair<size_t, REAL>{ key_var_idx, key_var_coeff },
          positive_modulo( static_cast<int>( rhs ), 2 ) );
   }

   // If no GF2 constraints found, return unchanged
   if( gf2_constraints.empty() )
      return PresolveStatus::kUnchanged;

   // Skip if that would cause computational explosion (O(n^3) with simple
   // gaussian elimination)
   if( gf2_constraints.size() > static_cast<unsigned int>(limit) )
      return PresolveStatus::kUnchanged;

   // Validate structure
   if( gf2_key_vars.size() != gf2_constraints.size() ||
       gf2_bin_vars.size() != gf2_constraints.size() )
      return PresolveStatus::kUnchanged;

   // a variable must not be a key variable and a binary variable at once
   for( const auto& key : gf2_key_vars )
      if( gf2_bin_vars.count( key.first ) != 0 )
         return PresolveStatus::kUnchanged;

   // Create inverse mappings
   std::unordered_map<size_t, size_t> gf2_bin_vars_invmap;
   for( const auto& bin : gf2_bin_vars )
      gf2_bin_vars_invmap.insert( { bin.second, bin.first } );

   // Build binary matrix
   // Could be a flat vector but. oh well. in practice N is small
   std::vector<std::vector<int>> A(
       gf2_constraints.size(), std::vector<int>( gf2_constraints.size(), 0 ) );
   std::vector<int> b( gf2_constraints.size() );
   for( size_t i = 0; i < gf2_constraints.size(); ++i )
   {
      const auto& cons = gf2_constraints[i];
      for( auto bin : cons.bin_vars )
         A[i][gf2_bin_vars[bin.first]] = 1;
      b[i] = static_cast<int>( cons.rhs );
   }

   std::vector<int> solution( gf2_constraints.size() );
   switch( gf2_solve( A, b, solution ) )
   {
   case GF2SolveResult::kInconsistent:
      return PresolveStatus::kInfeasible;
   case GF2SolveResult::kSingular:
      // the parity system does not determine the binaries uniquely
      return PresolveStatus::kUnchanged;
   case GF2SolveResult::kUnique:
      break;
   }

   std::unordered_map<size_t, REAL> fixings;
   // Fix binary variables
   for( size_t sol_idx = 0; sol_idx < gf2_constraints.size(); ++sol_idx )
      fixings[gf2_bin_vars_invmap[sol_idx]] = solution[sol_idx];

   // Compute fixings for key variables by solving for the constraint
   for( const auto& cons : gf2_constraints )
   {
      auto key_var_idx = cons.key_var.first;
      auto key_var_coeff = cons.key_var.second;
      REAL constraint_rhs = lhs_values[cons.cstr_idx]; // equality constraint
      REAL lhs = -constraint_rhs;
      for( auto bin : cons.bin_vars )
      {
         lhs += fixings[bin.first] * bin.second;
      }
      REAL value = num.round( -lhs / key_var_coeff );
      if( ( !col_flags[key_var_idx].test( ColFlag::kLbInf ) &&
            num.isLT( value, lower_bounds[key_var_idx] ) ) ||
          ( !col_flags[key_var_idx].test( ColFlag::kUbInf ) &&
            num.isGT( value, upper_bounds[key_var_idx] ) ) )
         return PresolveStatus::kInfeasible;
      fixings[key_var_idx] = value;
   }

   auto status = PresolveStatus::kUnchanged;
   TransactionGuard<REAL> rg{ reductions };
   for( const auto& iter : fixings )
   {
      auto var_idx = iter.first;
      auto fixing = iter.second;
      if( num.isZero( fixing ) )
         reductions.fixCol( var_idx, 0 );
      else
         reductions.fixCol( var_idx, fixing );
      status = PresolveStatus::kReduced;
   }

   return status;
}

} // namespace papilo

#endif
