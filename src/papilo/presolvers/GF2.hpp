/*
 * SPDX-FileCopyrightText: Copyright (c) 2025, NVIDIA CORPORATION & AFFILIATES. All rights reserved.
 * SPDX-License-Identifier: Apache-2.0
 */


/*
 * GF(2) Presolve Explanation:
 *
 * This routine simplifies parity constraints using linear algebra over GF(2),
 * the finite field with two elements (0 and 1) where:
 *    - Addition is modulo 2 (1 + 1 = 0, like XOR)
 *    - Multiplication is normal (1*1 = 1, 0*1 = 0)
 *
 * A parity constraint is an equation
 *       sum_i (+-1) x_i  +-  2 z  =  b
 * with binary x_i, one integer "key" variable z and an integral b. Modulo 2 it
 * reads  sum_i x_i = b (mod 2).
 *
 * Steps:
 * 1. Collect all parity constraints into a (rectangular) system over GF(2):
 *       A * x = b (mod 2),  A in {0,1}^(m x n)
 * 2. Bring A into reduced row echelon form (Gauss-Jordan modulo 2).
 *       - A zero row with right hand side 1 means 0 = 1: the problem is
 *         infeasible.
 * 3. From the reduced system:
 *       - A row whose only nonzero is its pivot fixes the pivot variable to the
 *         right hand side. If A has full column rank, every binary variable is
 *         fixed this way.
 *       - A key variable is fixed if all binary variables of its constraint are
 *         fixed.
 *
 * The approach is based on the xor constraint handler of SCIP (cons_xor.c,
 * scipopt.org): the recognition of parity constraints follows the upgrade of
 * linear constraints to xor constraints (linconsUpgdXor), and the treatment of
 * the GF(2) system follows the Gauss propagator (checkSystemGF2), which also
 * works on rectangular systems and detects infeasibility from 0 = 1 rows.
 * Unlike checkSystemGF2, this presolver also fixes the variables that are
 * determined by a rank deficient system.
 */

#ifndef _PAPILO_PRESOLVERS_GF2_HPP_
#define _PAPILO_PRESOLVERS_GF2_HPP_

#include <cstdint>
#include <unordered_map>

#include "papilo/core/PresolveMethod.hpp"
#include "papilo/core/Problem.hpp"
#include "papilo/core/ProblemUpdate.hpp"

namespace papilo
{

const static int DEFAULT_GF2_LIMIT = 1000;

/// presolver that solves systems of parity (XOR) equations over GF(2) and
/// fixes the variables that are determined by them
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
       int& key_var_idx, REAL& key_var_coeff,
       Vec<std::pair<size_t, REAL>>& constraint_bin_vars,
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
                             "Upper bound on the number of parity constraints "
                             "and on the number of binary variables in them "
                             "considered during GF2 presolver processing.",
                             limit, DEFAULT_GF2_LIMIT );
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

/// dense m x n matrix over GF(2), each row packed into 64 bit words
struct GF2Matrix
{
   int nrows;
   int ncols;
   int nwords;
   std::vector<std::vector<uint64_t>> rows;
   std::vector<uint8_t> rhs;

   GF2Matrix( int m, int n )
       : nrows( m ), ncols( n ), nwords( ( n + 63 ) / 64 ),
         rows( m, std::vector<uint64_t>( ( n + 63 ) / 64, 0 ) ), rhs( m, 0 )
   {
   }

   bool
   get( int row, int col ) const
   {
      return ( rows[row][col / 64] >> ( col % 64 ) ) & 1u;
   }

   void
   set( int row, int col )
   {
      rows[row][col / 64] |= uint64_t{ 1 } << ( col % 64 );
   }
};

/// result of eliminating a GF(2) system
struct GF2EliminationResult
{
   bool consistent = true;
   /// fixed_value[col] is 0 or 1 if the system determines column col, else -1
   std::vector<int> fixed_value;
};

// this is kind-of a stopgap implementation (as in practice MIPLIB2017 only
// contains a couple of GF2 problems and they're small) but cuDSS could be used
// for this since A is likely to be sparse and low-bandwidth (i think?) unlikely
// to occur in real-world problems however. doubt it'd be worth the effort
//
// Brings the system into reduced row echelon form (trashes it) and reports
// whether it is consistent and which columns it determines.
static inline GF2EliminationResult
gf2_eliminate( GF2Matrix& M )
{
   GF2EliminationResult result;
   result.fixed_value.assign( M.ncols, -1 );

   std::vector<int> pivot_col;
   int rank = 0;
   for( int col = 0; col < M.ncols && rank < M.nrows; ++col )
   {
      int pivot = -1;
      for( int row = rank; row < M.nrows; ++row )
      {
         if( M.get( row, col ) )
         {
            pivot = row;
            break;
         }
      }
      // no pivot: the column is free
      if( pivot == -1 )
         continue;

      std::swap( M.rows[rank], M.rows[pivot] );
      std::swap( M.rhs[rank], M.rhs[pivot] );

      // eliminate the column in all other rows (Gauss-Jordan); the words left
      // of the pivot word are zero in the pivot row
      const auto& pivot_row = M.rows[rank];
      for( int row = 0; row < M.nrows; ++row )
      {
         if( row != rank && M.get( row, col ) )
         {
            for( int w = col / 64; w < M.nwords; ++w )
               M.rows[row][w] ^= pivot_row[w];
            M.rhs[row] ^= M.rhs[rank];
         }
      }
      pivot_col.push_back( col );
      ++rank;
   }

   // rows rank..nrows-1 are zero now; a nonzero right hand side means 0 = 1
   for( int row = rank; row < M.nrows; ++row )
   {
      if( M.rhs[row] )
      {
         result.consistent = false;
         return result;
      }
   }

   // a pivot row without free columns determines its pivot variable
   for( int row = 0; row < rank; ++row )
   {
      const int col = pivot_col[row];
      bool only_pivot = true;
      for( int w = 0; w < M.nwords && only_pivot; ++w )
      {
         uint64_t word = M.rows[row][w];
         if( w == col / 64 )
            word &= ~( uint64_t{ 1 } << ( col % 64 ) );
         only_pivot = ( word == 0 );
      }
      if( only_pivot )
         result.fixed_value[col] = M.rhs[row];
   }

   return result;
}

template <typename REAL>
bool
GF2<REAL>::check_variables_and_coeff_in_constraint(
    const Vec<ColFlags>& col_flags,
    const std::vector<REAL, typename AllocatorTraits<REAL>::type>& lower_bounds,
    const std::vector<REAL, typename AllocatorTraits<REAL>::type>& upper_bounds,
    int& key_var_idx, REAL& key_var_coeff,
    Vec<std::pair<size_t, REAL>>& constraint_bin_vars,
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

   return key_var_idx != -1;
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

   // binary variable -> column of the GF2 system
   std::unordered_map<size_t, int> gf2_bin_vars;
   std::vector<size_t> gf2_bin_vars_invmap;
   std::vector<gf2_constraint_t> gf2_constraints;

   for( int cstr_idx = 0; cstr_idx < num_rows; ++cstr_idx )
   {
      // Check if this is an equality constraint with integral sides
      if( problem.getRowFlags()[cstr_idx].test( RowFlag::kRedundant ) ||
          !problem.getRowFlags()[cstr_idx].test( RowFlag::kEquation ) ||
          !num.isIntegral( lhs_values[cstr_idx] ) )
         continue;

      int key_var_idx = -1;
      REAL key_var_coeff = 0.0;
      std::vector<std::pair<size_t, REAL>> constraint_bin_vars;

      if( !check_variables_and_coeff_in_constraint(
              col_flags, lower_bounds, upper_bounds, key_var_idx,
              key_var_coeff, constraint_bin_vars,
              constraint_matrix.getRowCoefficients( cstr_idx ), num ) )
         continue;

      if( static_cast<int>( gf2_constraints.size() ) >= limit )
         return PresolveStatus::kUnchanged;

      for( const auto& bin : constraint_bin_vars )
      {
         if( gf2_bin_vars.emplace( bin.first, gf2_bin_vars_invmap.size() )
                 .second )
            gf2_bin_vars_invmap.push_back( bin.first );
      }
      // Skip if that would cause computational explosion (O(m*n*min(m,n))
      // with simple gaussian elimination)
      if( static_cast<int>( gf2_bin_vars_invmap.size() ) > limit )
         return PresolveStatus::kUnchanged;

      const REAL rhs = num.round( lhs_values[cstr_idx] );
      // REAL may be Quad or Rational: compute the parity of the integral rhs
      // without going through int
      const REAL half = num.round( rhs / 2 );
      const size_t parity = num.isEq( rhs, 2 * half ) ? 0 : 1;

      gf2_constraints.emplace_back(
          static_cast<size_t>( cstr_idx ), std::move( constraint_bin_vars ),
          std::pair<size_t, REAL>{ key_var_idx, key_var_coeff }, parity );
   }

   // If no GF2 constraints found, return unchanged
   if( gf2_constraints.empty() )
      return PresolveStatus::kUnchanged;

   // Build the binary matrix
   const int nrows = static_cast<int>( gf2_constraints.size() );
   const int ncols = static_cast<int>( gf2_bin_vars_invmap.size() );
   GF2Matrix M( nrows, ncols );
   for( int i = 0; i < nrows; ++i )
   {
      const auto& cons = gf2_constraints[i];
      for( const auto& bin : cons.bin_vars )
         M.set( i, gf2_bin_vars[bin.first] );
      M.rhs[i] = static_cast<uint8_t>( cons.rhs );
   }

   const GF2EliminationResult elim = gf2_eliminate( M );
   if( !elim.consistent )
      return PresolveStatus::kInfeasible;

   // Fix the binary variables determined by the system
   std::unordered_map<size_t, REAL> fixings;
   for( int col = 0; col < ncols; ++col )
   {
      if( elim.fixed_value[col] != -1 )
         fixings[gf2_bin_vars_invmap[col]] = REAL( elim.fixed_value[col] );
   }

   // A key variable is determined by its constraint if all binary variables
   // in it are fixed
   for( const auto& cons : gf2_constraints )
   {
      const auto key_var_idx = cons.key_var.first;
      const auto& key_var_coeff = cons.key_var.second;

      REAL activity = 0;
      bool determined = true;
      for( const auto& bin : cons.bin_vars )
      {
         auto it = fixings.find( bin.first );
         if( it == fixings.end() )
         {
            determined = false;
            break;
         }
         activity += it->second * bin.second;
      }
      if( !determined )
         continue;

      // equality constraint: activity + coeff * z = rhs
      const REAL value =
          num.round( ( lhs_values[cons.cstr_idx] - activity ) / key_var_coeff );
      if( ( !col_flags[key_var_idx].test( ColFlag::kLbInf ) &&
            num.isLT( value, lower_bounds[key_var_idx] ) ) ||
          ( !col_flags[key_var_idx].test( ColFlag::kUbInf ) &&
            num.isGT( value, upper_bounds[key_var_idx] ) ) )
         return PresolveStatus::kInfeasible;

      // the key variable may be determined by several constraints (or also be
      // a binary variable of the system); all values are implied, so they
      // have to agree
      auto inserted = fixings.emplace( key_var_idx, value );
      if( !inserted.second && !num.isEq( inserted.first->second, value ) )
         return PresolveStatus::kInfeasible;
   }

   if( fixings.empty() )
      return PresolveStatus::kUnchanged;

   TransactionGuard<REAL> rg{ reductions };
   for( const auto& iter : fixings )
   {
      if( num.isZero( iter.second ) )
         reductions.fixCol( iter.first, 0 );
      else
         reductions.fixCol( iter.first, iter.second );
   }

   return PresolveStatus::kReduced;
}

} // namespace papilo

#endif
