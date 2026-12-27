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

#ifndef _PAPILO_CORE_PROBLEM_HPP_
#define _PAPILO_CORE_PROBLEM_HPP_

#include "CliqueTable.hpp"
#include "papilo/Config.hpp"
#include "papilo/core/ConstraintMatrix.hpp"
#include "papilo/core/ImplTable.hpp"
#include "papilo/core/Objective.hpp"
#include "papilo/core/ProblemFlag.hpp"
#include "papilo/core/SingleRow.hpp"
#include "papilo/core/SymmetryStorage.hpp"
#include "papilo/core/VariableDomains.hpp"
#include "papilo/io/Message.hpp"
#include "papilo/misc/MultiPrecision.hpp"
#include "papilo/misc/StableSum.hpp"
#include "papilo/misc/String.hpp"
#include "papilo/misc/Vec.hpp"
#include "papilo/misc/fmt.hpp"
#if PAPILO_HAS_TBB
#include "papilo/misc/tbb.hpp"
#endif

namespace papilo
{

/// struct to hold counters for up an downlocks of a column
struct Locks
{
   int up;
   int down;

   template <typename Archive>
   void
   serialize( Archive& ar, const unsigned int version )
   {
      ar& up;
      ar& down;
   }
};

/// class representing the problem consisting of the constraint matrix, the left
/// and right hand side values, the variable domains, the column bounds,
/// column integrality restrictions, and the objective function
template <typename REAL>
class Problem
{
 public:
   /// set objective function
   void
   setObjective( Vec<REAL> coefficients, REAL offset = 0.0 )
   {
      objective = Objective<REAL>{ std::move( coefficients ), offset };
   }

   /// set objective function
   void
   setObjective( Objective<REAL>&& obj )
   {
      objective = obj;
   }

   void
   set_problem_type( ProblemFlag flag)
   {
      problem_flags.set( flag );
   }

   const CliqueTable&
   getCliqueTable() const {
      return clique_table;
   }

   bool
   test_problem_type( const ProblemFlag flag) const
   {
      return problem_flags.test( flag );
   }

   /// set (transposed) constraint matrix
   void
   setConstraintMatrix( SparseStorage<REAL> cons_matrix, Vec<REAL> lhs_values,
                        Vec<REAL> rhs_values, Vec<RowFlags> row_flags,
                        bool transposed = false )
   {
      assert( lhs_values.size() == rhs_values.size() );
      assert( lhs_values.size() == row_flags.size() );
      assert( ( transposed ? cons_matrix.getNCols()
                           : cons_matrix.getNRows() ) == static_cast<int>(row_flags.size()) );

      auto cons_matrix_other = cons_matrix.getTranspose();
      if( transposed )
         constraintMatrix = ConstraintMatrix<REAL>{
             std::move( cons_matrix_other ), std::move( cons_matrix ),
             std::move( lhs_values ), std::move( rhs_values ),
             std::move( row_flags ) };
      else
         constraintMatrix = ConstraintMatrix<REAL>{
             std::move( cons_matrix ), std::move( cons_matrix_other ),
             std::move( lhs_values ), std::move( rhs_values ),
             std::move( row_flags ) };
   }

   void init_impl_table(const Num<REAL> &num) {
      implication_table.setNcols(getNCols());

      for (int i = 0; i < getNRows(); i++) {
         auto row_flag = constraintMatrix.getRowFlags()[i];
         if (constraintMatrix.getRowSizes()[i] == 2 && !row_flag.test(RowFlag::kEquation)) {
            auto coefficients = constraintMatrix.getRowCoefficients(i);
            auto index_0 = coefficients.getIndices()[0];
            auto index_1 = coefficients.getIndices()[1];
            auto is_binary_0 = getVariableDomains().isBinary(index_0);
            auto is_binary_1 = getVariableDomains().isBinary(index_1);
            int bin,non_bin;
            REAL bin_coeff, non_bin_coef;
            if (is_binary_0 && ! is_binary_1) {
               bin = index_0;
               non_bin = index_1;
               non_bin_coef = coefficients.getValues()[1];
               bin_coeff = coefficients.getValues()[0];

            }
            else if (!is_binary_0 &&  is_binary_1) {
               bin = index_1;
               non_bin = index_0;
               non_bin_coef = coefficients.getValues()[0];
               bin_coeff = coefficients.getValues()[1];

            }
            else
               continue;

            auto handle = [&](REAL side_val, bool is_le) {
               REAL normalized_side_val = side_val / non_bin_coef;

               // dividing by a negative flips inequality
               if (num.isLT(non_bin_coef, 0))
                  is_le = !is_le;

               REAL normalized_coeff = bin_coeff / non_bin_coef;

               if (is_le) {
                  REAL bound = getVariableDomains().upper_bounds[non_bin];

                  if (getVariableDomains().flags[non_bin].test(ColFlag::kUbInf) || num.isLT(normalized_side_val, bound))
                     implication_table.add(bin, false, non_bin, true, normalized_side_val);

                  if (getVariableDomains().flags[non_bin].test(ColFlag::kUbInf) || num.isLT(normalized_side_val - normalized_coeff, bound))
                     implication_table.add(bin, true, non_bin, true, normalized_side_val - normalized_coeff);
               }
               else {
                  REAL bound = getVariableDomains().lower_bounds[non_bin];

                  if (getVariableDomains().flags[non_bin].test(ColFlag::kLbInf) || num.isGT(normalized_side_val, bound))
                     implication_table.add(bin, false, non_bin, false, normalized_side_val);

                  if (getVariableDomains().flags[non_bin].test(ColFlag::kLbInf) ||
                      num.isGT(normalized_side_val - normalized_coeff, bound))
                     implication_table.add(bin, true, non_bin, false, normalized_side_val - normalized_coeff);
               }
            };

            if (!row_flag.test(RowFlag::kRhsInf))
               handle(constraintMatrix.getRightHandSides()[i], true);

            if (!row_flag.test(RowFlag::kLhsInf))
               handle(constraintMatrix.getLeftHandSides()[i], false);
         }
      }
      //TODO: handle double aggregations and other constraints
   }

   /// extraction_factor: limits the cliques extracted from one side of a
   /// knapsack constraint: the largest clique is always added, further ones
   /// only until their nonzeros exceed extraction_factor times the number of
   /// binary variables of the constraint
   void init_clique_table(const Num<REAL>& num, double extraction_factor = 2.0)
   {
      clique_table.setNcols(getNCols());
      for (int i = 0; i < getNRows(); ++i) {
         extract_cliques( constraintMatrix, i, num, getVariableDomains(), clique_table, true, extraction_factor);
         extract_cliques( constraintMatrix, i, num, getVariableDomains(), clique_table, false, extraction_factor);
      }
      clique_table.constructLitWiseRepr();
   }

   void
   init_impl_and_clique_table( const Num<REAL>& num, double extraction_factor = 2.0 ) {
      init_impl_table(num);
      init_clique_table(num, extraction_factor);
   }

   /// notify the clique table that the parallel columns col1 and col2 are
   /// merged: col1 is removed and col2 changes its meaning, hence both are
   /// removed from the clique table
   void
   notify_CliqueTable_about_parallel_columns( int col1, int col2 )
   {
      if( clique_table.nCliques() == 0 )
         return;
      clique_table.removeColumn( col1 );
      clique_table.removeColumn( col2 );
   }

   /// notify the clique table that column col is substituted (its value is
   /// then defined by other columns and its bounds in the domains are no
   /// longer meaningful), hence it is removed from the clique table
   void
   notify_CliqueTable_about_substituted_column( int col )
   {
      if( clique_table.nCliques() == 0 )
         return;
      clique_table.removeColumn( col );
   }

   /// notify the clique table that a clique row is now the clique of the given
   /// literals, and that this clique contains the clique rows containedrows,
   /// which are removed; the table changes in update_CliqueTable()
   void
   notify_CliqueTable_about_strengthened_clique( const Vec<int>& literals,
                                                 int row,
                                                 const Vec<int>& containedrows )
   {
      if( clique_table.nCliques() == 0 || clique_table.ncols() != getNCols() )
         return;
      clique_table.addStrengthenedClique( literals, row, containedrows );
   }

   /// replace the cliques in the clique table by the strengthened cliques that
   /// contain them; must not be called while presolvers use the clique table
   void
   update_CliqueTable()
   {
      clique_table.applyStrengthenedCliques();
   }

   /// whether the right-hand side of a clique row gives the clique; the other
   /// side is infinite or redundant by the bounds of the variables
   bool
   isCliqueRhs( int row, const Num<REAL>& num ) const
   {
      const RowFlags& rflags = constraintMatrix.getRowFlags()[row];
      if( rflags.test( RowFlag::kRhsInf ) )
         return false;
      if( rflags.test( RowFlag::kLhsInf ) )
         return true;
      const auto data = constraintMatrix.getRowCoefficients( row );
      REAL minactivity = 0;
      for( int i = 0; i < data.getLength(); ++i )
         if( data.getValues()[i] < 0 )
            minactivity += data.getValues()[i];
      return num.isFeasLE( constraintMatrix.getLeftHandSides()[row],
                           minactivity );
   }


   /// set constraint matrix
   void
   setConstraintMatrix( ConstraintMatrix<REAL>&& cons_matrix )
   {
      constraintMatrix = cons_matrix;
   }

   /// set domains of variables
   void
   setVariableDomains( VariableDomains<REAL>&& domains )
   {
      variableDomains = domains;

      nintegers = 0;
      ncontinuous = 0;

      for( ColFlags cf : variableDomains.flags )
      {
         if( cf.test( ColFlag::kIntegral ) )
            ++nintegers;
         else
            ++ncontinuous;
      }
   }

   bool
   is_objective_negated() const
   {
      return objective_negated;
   }

   void
   set_objective_negated( const bool flag )
   {
      objective_negated = flag;
   }


   /// set domains of variables
   void
   setVariableDomains( Vec<REAL> lower_bounds, Vec<REAL> upper_bounds,
                       Vec<ColFlags> col_flags )
   {
      variableDomains = VariableDomains<REAL>{ std::move( lower_bounds ),
                                               std::move( upper_bounds ),
                                               std::move( col_flags ) };
      nintegers = 0;
      ncontinuous = 0;

      for( ColFlags cf : variableDomains.flags )
      {
         if( cf.test( ColFlag::kIntegral ) )
            ++nintegers;
         else
            ++ncontinuous;
      }
   }

   /// returns number of active integral columns
   int
   getNumIntegralCols() const
   {
      return nintegers;
   }

   /// returns number of active integral columns
   int&
   getNumIntegralCols()
   {
      return nintegers;
   }

   /// returns number of active continuous columns
   int
   getNumContinuousCols() const
   {
      return ncontinuous;
   }

   /// returns number of active continuous columns
   int&
   getNumContinuousCols()
   {
      return ncontinuous;
   }

   /// set variable names
   void
   setVariableNames( Vec<String> var_names )
   {
      variableNames = std::move( var_names );
   }

   /// set constraint names
   void
   setConstraintNames( Vec<String> cons_names )
   {
      constraintNames = std::move( cons_names );
   }

   void
   setCliqueTable( CliqueTable&& clique_table_ )
   {
      clique_table = std::move( clique_table_ );
   }


   /// set problem name
   void
   setName( String name_ )
   {
      this->name = std::move( name_ );
   }

   /// get the problem matrix
   const ConstraintMatrix<REAL>&
   getConstraintMatrix() const
   {
      return constraintMatrix;
   }

   /// get the problem matrix
   ConstraintMatrix<REAL>&
   getConstraintMatrix()
   {
      return constraintMatrix;
   }

   /// get number of columns
   int
   getNCols() const
   {
      return constraintMatrix.getNCols();
   }

   /// get number of rows
   int
   getNRows() const
   {
      return constraintMatrix.getNRows();
   }

   /// get the objective function
   const Objective<REAL>&
   getObjective() const
   {
      return objective;
   }

   /// get the objective function
   Objective<REAL>&
   getObjective()
   {
      return objective;
   }

   /// get the variable domains
   const VariableDomains<REAL>&
   getVariableDomains() const
   {
      return variableDomains;
   }

   /// get the variable domains
   VariableDomains<REAL>&
   getVariableDomains()
   {
      return variableDomains;
   }

   const Vec<ColFlags>&
   getColFlags() const
   {
      return variableDomains.flags;
   }

   Vec<ColFlags>&
   getColFlags()
   {
      return variableDomains.flags;
   }

   const Vec<RowFlags>&
   getRowFlags() const
   {
      return constraintMatrix.getRowFlags();
   }

   Vec<RowFlags>&
   getRowFlags()
   {
      return constraintMatrix.getRowFlags();
   }

   /// get the variable names
   const Vec<String>&
   getVariableNames() const
   {
      return variableNames;
   }

   /// get the constraint names
   const Vec<String>&
   getConstraintNames() const
   {
      return constraintNames;
   }

   /// get the problem name
   const String&
   getName() const
   {
      return name;
   }

   /// get the (dense) vector of variable lower bounds
   const Vec<REAL>&
   getLowerBounds() const
   {
      return variableDomains.lower_bounds;
   }

   /// get the (dense) vector of variable lower bounds
   Vec<REAL>&
   getLowerBounds()
   {
      return variableDomains.lower_bounds;
   }

   /// get the (dense) vector of variable upper bounds
   const Vec<REAL>&
   getUpperBounds() const
   {
      return variableDomains.upper_bounds;
   }

   /// get the (dense) vector of variable upper bounds
   Vec<REAL>&
   getUpperBounds()
   {
      return variableDomains.upper_bounds;
   }

   /// get the (dense) vector of column sizes
   const Vec<int>&
   getColSizes() const
   {
      return constraintMatrix.getColSizes();
   }

   /// get the (dense) vector of column sizes
   Vec<int>&
   getColSizes()
   {
      return constraintMatrix.getColSizes();
   }

   /// get the (dense) vector of row sizes
   const Vec<int>&
   getRowSizes() const
   {
      return constraintMatrix.getRowSizes();
   }

   /// get the (dense) vector of row sizes
   Vec<int>&
   getRowSizes()
   {
      return constraintMatrix.getRowSizes();
   }

   const SymmetryStorage&
   getSymmetries() const
   {
      return symmetries;
   }

   SymmetryStorage&
   getSymmetries()
   {
      return symmetries;
   }

   void extract_cliques(const ConstraintMatrix<REAL> &matrix, int row,
                       const Num<REAL> &num, const VariableDomains<REAL> &domains, CliqueTable &cliqueTable, bool use_left_side,
                       double extraction_factor) const {
      const int nCols = getNCols();
      auto flags = matrix.getRowFlags()[row];

      if (flags.test(RowFlag::kRedundant))
         return;

      auto rowvec = matrix.getRowCoefficients(row);

      if (rowvec.getLength() <= 1)
         return;

      struct BinVar {
         int col;
         REAL coef;
         bool negated;
      };

      std::vector<BinVar> binary_vars;
      // the clique can only be an equation if the non-binary columns of the
      // row are fixed, otherwise their activity is not constant
      bool nonbinary_unfixed = false;

      REAL normalized_rhs;

      if (use_left_side) {
         if (flags.test(RowFlag::kLhsInf))
            return;
         normalized_rhs = -matrix.getLeftHandSides()[row];
      }
      else {
         if (flags.test(RowFlag::kRhsInf))
            return;
         normalized_rhs = matrix.getRightHandSides()[row];
      }
      assert((use_left_side && !flags.test(RowFlag::kLhsInf)) ||
             (!use_left_side && !flags.test(RowFlag::kRhsInf)));

      for (int j = 0; j < rowvec.getLength(); ++j)
      {
         int col = rowvec.getIndices()[j];
         REAL coef = rowvec.getValues()[j];

         if (num.isZero(coef))
            continue;

         if (use_left_side)
            coef = -coef;

         if (!domains.isBinary(col))
         {
            if (domains.flags[col].test(ColFlag::kLbInf, ColFlag::kUbInf) ||
                !num.isEq(domains.lower_bounds[col], domains.upper_bounds[col]))
               nonbinary_unfixed = true;
            if (num.isGT(coef, 0))
            {
               if (domains.flags[col].test(ColFlag::kLbInf))
                  return;
               normalized_rhs -= coef * domains.lower_bounds[col];
            }
            else
            {
               if (domains.flags[col].test(ColFlag::kUbInf))
                  return;
               normalized_rhs -= coef * domains.upper_bounds[col];
            }
            continue;
         }
         bool negated = false;

         if (num.isLT(coef,0))
         {
            coef = -coef;
            normalized_rhs += coef;
            negated = true;
         }
         binary_vars.push_back({col, coef, negated});
      }


      REAL rhs = normalized_rhs;

      // there can be no clique in a constraint with a single binary variable
      if (binary_vars.size() <= 1)
         return;

      // ---------- sort descending ----------
      std::sort(binary_vars.begin(), binary_vars.end(),
                [](const BinVar &a, const BinVar &b) {
                   return a.coef > b.coef;
                });

      // if the two largest coefficients do not exceed the rhs, then no clique is possible
      if (!num.isGT(binary_vars[0].coef + binary_vars[1].coef, rhs))
         return;

      // ---------- special set-packing case ----------
      // for example  a x + a y + a z < 2 * a
      if (num.isEq(binary_vars.front().coef, binary_vars.back().coef) &&
          num.isLT(rhs, REAL(2) * binary_vars.back().coef)) {
         Vec<int> clique;
         clique.reserve(binary_vars.size());
         for (auto &v: binary_vars) {
            clique.push_back(
               v.negated ? negLit(v.col, nCols) : posLit(v.col, nCols));
         }

         // exactly one literal is true only if the remaining rhs equals the
         // coefficient of the binary variables
         const bool equation = flags.test(RowFlag::kEquation) && !nonbinary_unfixed &&
                               num.isEq(rhs, binary_vars.back().coef);
         cliqueTable.add(clique, equation, row);
         return;
      }

      // first ensure that the "major" clique is also included
      // It has at least two variables, since the two largest coefficients exceed rhs as checked above.
      // for example for 10 x0 + 9 x1 + 8 x2 + 7 x3 + 6 x4 + 5 x5 + 4 x6 + 3 x7 + 2 x8 + 1 x9  <=  10.5
      // this would be x0 + x1 + x2 + x3 + x4 + x5 <=1
      const size_t nbinaries = binary_vars.size();
      size_t cliquesize = 2;
      while (cliquesize < nbinaries &&
             num.isGT(binary_vars[cliquesize - 1].coef, rhs - binary_vars[cliquesize].coef))
         ++cliquesize;

      auto literal = [&](const size_t i) {
         return binary_vars[i].negated ? negLit(binary_vars[i].col, nCols) : posLit(binary_vars[i].col, nCols);
      };

      Vec<int> clique;
      clique.reserve(cliquesize);
      for (size_t i = 0; i < cliquesize; ++i)
         clique.push_back(literal(i));
      cliqueTable.add(clique, false, row);

      // limit the nonzeros of the cliques extracted from one side of a knapsack constraint to this factor times its number of binary variables (the largest clique is always extracted)
      const double maxnonzeros = extraction_factor * static_cast<double>(nbinaries);
      double nonzeros = static_cast<double>(cliquesize);
      size_t nlarger = cliquesize - 1;
      for (size_t k = cliquesize; k < nbinaries && nonzeros <= maxnonzeros; ++k) {
         const REAL limit = rhs - binary_vars[k].coef;
         while (nlarger > 0 && !num.isGT(binary_vars[nlarger - 1].coef, limit))
            --nlarger;
         if (nlarger == 0)
            break;
         clique.resize(nlarger);
         clique.push_back(literal(k));
         cliqueTable.add(clique, false, row);
         nonzeros += static_cast<double>(clique.size());
      }
   }

   bool is_rhs_clique(const ConstraintMatrix<REAL>& matrix, int row, const Num<REAL>& num ) const
   {
      const RowFlags rowFlag = matrix.getRowFlags()[row];
      bool SOS1 = false;
      if( rowFlag.test( RowFlag::kRhsInf ) )
         return false;
      auto rowvec = matrix.getRowCoefficients( row );
      if( rowvec.getLength() <= 1 || rowFlag.test( RowFlag::kRedundant ))
         return false;
      REAL minvalue = std::numeric_limits<REAL>::infinity();
      for( int j = 0; j < rowvec.getLength(); ++j )
      {
         int col = rowvec.getIndices()[j];
         if( !variableDomains.flags[col].test( ColFlag::kIntegral ) )
            return false;
         REAL coeff = rowvec.getValues()[j];
         REAL lb = variableDomains.lower_bounds[col];
         REAL ub = variableDomains.upper_bounds[col];
         if( !num.isEq( ub, 1 ) )
            SOS1 = true;
         if( ( num.isEq( 0, lb ) && num.isLT( 0, coeff ) ) ||
            ( num.isEq( 0, ub ) && num.isGT( 0, coeff ) ) ) 
         {
            if( !( num.isGT( minvalue + abs( coeff ),
                           matrix.getRightHandSides()[row] ) &&
                  num.isLE( abs( coeff ), matrix.getRightHandSides()[row] ) ) )
                  return false;
            else if( num.isLT( abs( coeff ), minvalue ) )
               minvalue = abs( coeff );
         }
         else
            return false;
         if( SOS1 )
            return false;
      }
      return true;
   }

   std::pair<bool,bool>
   is_clique_and_equation( const ConstraintMatrix<REAL>& matrix, int row, const Num<REAL>& num ) const
   {
      RowFlags rowFlag = matrix.getRowFlags()[row];
      bool rhsClique = true;
      bool lhsClique = true;
      bool SOS1 = false;
      bool equation = false;
      if( rowFlag.test( RowFlag::kRhsInf ) )
         rhsClique = false;
      if( rowFlag.test( RowFlag::kLhsInf ) )
         lhsClique = false;
      if( !lhsClique && !rhsClique )
         return {false, false};
      auto rowvec = matrix.getRowCoefficients( row );
      if( rowvec.getLength() <= 1 || rowFlag.test( RowFlag::kRedundant ))
         return {false, false};
      REAL minvalue = std::numeric_limits<REAL>::infinity();
      REAL maxvalue = -std::numeric_limits<REAL>::infinity();
      for( int j = 0; j < rowvec.getLength(); ++j )
      {
         int col = rowvec.getIndices()[j];
         if( !variableDomains.flags[col].test( ColFlag::kIntegral ) )
            return {false, false};
         REAL coeff = rowvec.getValues()[j];
         REAL lb = variableDomains.lower_bounds[col];
         REAL ub = variableDomains.upper_bounds[col];
         if( !num.isEq( ub, 1 ) )
            SOS1 = true;
         if( rhsClique && ( ( num.isEq( 0, lb ) && num.isLT( 0, coeff ) ) ||
                            ( num.isEq( 0, ub ) && num.isGT( 0, coeff ) ) ) )
         {
            lhsClique = false;
            if( !( num.isGT( minvalue + abs( coeff ),
                             matrix.getRightHandSides()[row] ) &&
                   num.isLE( abs( coeff ), matrix.getRightHandSides()[row] ) ) )
               rhsClique = false;
            else if( num.isLT( abs( coeff ), minvalue ) )
               minvalue = abs( coeff );
         }
         else if( lhsClique &&
                  ( ( num.isEq( 0, ub ) && num.isLT( 0, coeff ) ) ||
                    ( num.isEq( 0, lb ) && num.isGT( 0, coeff ) ) ) )
         {
            rhsClique = false;
            if( !( num.isLT( maxvalue - abs( coeff ),
                             matrix.getLeftHandSides()[row] ) &&
                   num.isGE( -abs( coeff ), matrix.getLeftHandSides()[row] ) ) )
               lhsClique = false;
            else if( num.isGT( -abs( coeff ), maxvalue ) )
               maxvalue = -abs( coeff );
         }
         else
            return {false, false};
         if( ( !lhsClique && !rhsClique ) || SOS1 )
            return {false, false};
      }
      if( (rhsClique && !rowFlag.test( RowFlag::kLhsInf ) && num.isGT(matrix.getLeftHandSides()[row],0.0)) || (lhsClique && !rowFlag.test( RowFlag::kRhsInf ) && num.isLT(matrix.getRightHandSides()[row],0.0)) )
         equation = true;
      return {!SOS1, equation} ;
   }


   /// substitute a variable in the objective using an equality constraint
   /// given by a row index
   void
   substituteVarInObj( const Num<REAL>& num, int col, int equalityrow );

   bool
   computeSolViolations( const Num<REAL>& num, const Vec<REAL>& sol,
                         REAL& boundviolation, REAL& rowviolation,
                         REAL& intviolation ) const
   {
      if( (int) sol.size() != getNCols() )
         return false;

      boundviolation = 0;
      intviolation = 0;

      for( int i = 0; i != getNCols(); ++i )
      {
         if( !variableDomains.flags[i].test( ColFlag::kLbInf ) &&
             sol[i] < variableDomains.lower_bounds[i] )
         {
            REAL thisviol = variableDomains.lower_bounds[i] - sol[i];

            if( !num.isFeasZero( thisviol ) )
               Message::debug( this,
                               "lower bound {} of column {} with solution "
                               "value {} is violated by {}\n",
                               double( variableDomains.lower_bounds[i] ), i,
                               double( sol[i] ), double( thisviol ) );

            boundviolation = num.max( boundviolation, thisviol );
         }

         if( !variableDomains.flags[i].test( ColFlag::kUbInf ) &&
             sol[i] > variableDomains.upper_bounds[i] )
         {
            REAL thisviol = sol[i] - variableDomains.upper_bounds[i];

            if( !num.isFeasZero( thisviol ) )
               Message::debug( this,
                               "upper bound {} of column {} with solution "
                               "value {} is violated by {}\n",
                               double( variableDomains.upper_bounds[i] ), i,
                               double( sol[i] ), double( thisviol ) );

            boundviolation = num.max( boundviolation, thisviol );
         }

         if( variableDomains.flags[i].test( ColFlag::kIntegral ) )
         {
            REAL thisviol = abs( num.round( sol[i] ) - sol[i] );

            if( !num.isFeasZero( thisviol ) )
               Message::debug( this,
                               "integrality of column {} with solution value "
                               "{} is violated by {}\n",
                               i, double( sol[i] ), double( thisviol ) );

            intviolation = num.max( intviolation, thisviol );
         }
      }

      rowviolation = 0;

      const Vec<RowFlags>& rflags = getRowFlags();
      const Vec<REAL>& lhs = constraintMatrix.getLeftHandSides();
      const Vec<REAL>& rhs = constraintMatrix.getRightHandSides();

      for( int i = 0; i != getNRows(); ++i )
      {
         auto rowvec = constraintMatrix.getRowCoefficients( i );
         const REAL* vals = rowvec.getValues();
         const int* inds = rowvec.getIndices();

         StableSum<REAL> activitySum;
         for( int j = 0; j != rowvec.getLength(); ++j )
            activitySum.add( sol[inds[j]] * vals[j] );

         REAL activity = activitySum.get();

         if( !rflags[i].test( RowFlag::kRhsInf )
             && num.isFeasGT( activity, rhs[i] ) )
         {
            Message::debug( this,
                            "the activity {} of constraint {}  "
                            "{} is greater than the righthandside {}\n",
                            activity, i, rhs[i] );
            rowviolation = num.max( rowviolation, activity - rhs[i] );
         }

         if( !rflags[i].test( RowFlag::kLhsInf )
             && num.isFeasLT( activity, rhs[i] ) )
         {
            Message::debug( this,
                            "the activity {} of constraint {}  "
                            "{} is greater than the lefthandside {}\n",
                            activity, i, lhs[i] );
            rowviolation = num.max( rowviolation, lhs[i] - activity );
         }
      }

      return num.isFeasZero( boundviolation ) &&
             num.isFeasZero( intviolation ) && num.isFeasZero( rowviolation );
   }

   REAL
   computeSolObjective( const Vec<REAL>& sol ) const
   {
      assert( (int) sol.size() == getNCols() );

      StableSum<REAL> obj( objective.offset );
      for( int i = 0; i < getNCols(); ++i )
         obj.add( sol[i] * objective.coefficients[i] );

      return obj.get();
   }

   /// return const reference to vector of row activities
   const Vec<RowActivity<REAL>>&
   getRowActivities() const
   {
      return rowActivities;
   }

   /// return reference to vector of row activities
   Vec<RowActivity<REAL>>&
   getRowActivities()
   {
      return rowActivities;
   }

   /// returns a reference to the vector of locks of each column, the locks
   /// include the objective cutoff constraint
   Vec<Locks>&
   getLocks()
   {
      return locks;
   }

   std::pair<Vec<int>, Vec<int>>
   compress( bool full = false )
   {
      std::pair<Vec<int>, Vec<int>> mappings =
          constraintMatrix.compress( full );

      // update information about columns that is stored by index
#if PAPILO_HAS_TBB
      tbb::parallel_invoke(
          [this, &mappings, full]() {
             compress_vector( mappings.second, objective.coefficients );
             if( full )
                objective.coefficients.shrink_to_fit();
          },
          [this, &mappings, full]() {
             variableDomains.compress( mappings.second, full );
          },
          [this, &mappings, full]() {
             symmetries.compress( mappings.second, full );
          },
          [this, &mappings, full]() {
               implication_table.compress( mappings.second, full );
           },
           [this, &mappings, full]() {
               clique_table.compress( mappings.first, mappings.second, full );
           },
          [this, &mappings, full]() {
             // compress row activities
             // recomputeAllActivities();
             if( rowActivities.size() != 0 )
                compress_vector( mappings.first, rowActivities );

             if( full )
                rowActivities.shrink_to_fit();
          } );
#else
      compress_vector( mappings.second, objective.coefficients );
      variableDomains.compress( mappings.second, full );
      symmetries.compress( mappings.second, full );
      implication_table.compress( mappings.second, full );
      clique_table.compress( mappings.first, mappings.second, full );
      if( rowActivities.size() != 0 )
         compress_vector( mappings.first, rowActivities );
      if( full )
      {
         objective.coefficients.shrink_to_fit();
         rowActivities.shrink_to_fit();
      }
#endif

      // compress row activities
      return mappings;
   }

   ///@Deprecated
   void
   setInputTolerance( REAL inputTolerance_ )
   {
      this->inputTolerance = std::move( inputTolerance_ );
   }

   void
   recomputeAllActivities()
   {
      rowActivities.resize( getNRows() );

      // loop through rows once, compute initial acitvities, detect trivial
      // redundancy
#if PAPILO_HAS_TBB
      tbb::parallel_for(
          tbb::blocked_range<int>( 0, getNRows() ),
          [this]( const tbb::blocked_range<int>& r ) {
             for( int row = r.begin(); row < r.end(); ++row )
#else
      for( int row = 0; row < getNRows(); ++row )
#endif
             {
                auto rowvec = constraintMatrix.getRowCoefficients( row );
                rowActivities[row] = compute_row_activity(
                    rowvec.getValues(), rowvec.getIndices(), rowvec.getLength(),
                    variableDomains.lower_bounds, variableDomains.upper_bounds,
                    variableDomains.flags );
             }
#if PAPILO_HAS_TBB
          } );
#endif
   }

   void
   recomputeLocks()
   {
      locks.resize( getNCols() );

      // loop through rows once, compute initial activities, detect trivial
      // redundancy
#if PAPILO_HAS_TBB
      tbb::parallel_for(
          tbb::blocked_range<int>( 0, getNCols() ),
          [this]( const tbb::blocked_range<int>& c ) {
             for( int col = c.begin(); col != c.end(); ++col )
#else
      for( int col = 0; col < getNCols(); ++col )
#endif
             {
                auto colvec = constraintMatrix.getColumnCoefficients( col );

                const REAL* vals = colvec.getValues();
                const int* inds = colvec.getIndices();
                int len = colvec.getLength();
                const auto& rflags = getRowFlags();

                for( int i = 0; i != len; ++i )
                   count_locks( vals[i], rflags[inds[i]], locks[col].down,
                                locks[col].up );
             }
#if PAPILO_HAS_TBB
          } );
#endif
   }

   std::pair<int, int>
   removeRedundantBounds( const Num<REAL>& num, Vec<ColFlags>& cflags,
                          Vec<RowActivity<REAL>>& activities ) const
   {
      const Vec<REAL>& lhs = constraintMatrix.getLeftHandSides();
      const Vec<REAL>& rhs = constraintMatrix.getRightHandSides();
      const Vec<int>& colsize = constraintMatrix.getColSizes();
      const Vec<RowFlags>& rflags = getRowFlags();

      const Vec<REAL>& lbs = getLowerBounds();
      const Vec<REAL>& ubs = getUpperBounds();
      int nremoved = 0;
      int nnewfreevars = 0;

      Vec<std::tuple<int, REAL, int>> colperm( getNCols() );

      for( int i = 0; i != getNCols(); ++i )
         colperm[i] = std::make_tuple(
             colsize[i],
             constraintMatrix.getColumnCoefficients( i ).getDynamism(), i );

      boost::sort::pdqsort( colperm.begin(), colperm.end() );

      for( const auto& tuple : colperm )
      {
         int col = std::get<2>( tuple );

         if( cflags[col].test( ColFlag::kInactive ) ||
             !cflags[col].test( ColFlag::kUnbounded ) )
            continue;

         auto colvec = constraintMatrix.getColumnCoefficients( col );
         const int* colrows = colvec.getIndices();
         const REAL* colvals = colvec.getValues();
         const int collen = colvec.getLength();

         int k = 0;

         ColFlags colf = cflags[col];

         while( ( !colf.test( ColFlag::kLbInf ) ||
                  !colf.test( ColFlag::kUbInf ) ) &&
                k != collen )
         {
            int row = colrows[k];

            if( rflags[row].test( RowFlag::kRedundant ) )
            {
               ++k;
               continue;
            }

            if( !colf.test( ColFlag::kLbInf ) &&
                row_implies_LB( num, lhs[row], rhs[row], rflags[row],
                                activities[row], colvals[k], lbs[col], ubs[col],
                                cflags[col] ) )
               colf.set( ColFlag::kLbInf );

            if( !colf.test( ColFlag::kUbInf ) &&
                row_implies_UB( num, lhs[row], rhs[row], rflags[row],
                                activities[row], colvals[k], lbs[col], ubs[col],
                                cflags[col] ) )
               colf.set( ColFlag::kUbInf );

            ++k;
         }

         if( colf.test( ColFlag::kLbInf ) && colf.test( ColFlag::kUbInf ) )
         {
            int oldnremoved = nremoved;
            if( !cflags[col].test( ColFlag::kLbInf ) )
            {
               update_activities_remove_finite_bound( colrows, colvals, collen,
                                                      BoundChange::kLower,
                                                      lbs[col], activities );
               cflags[col].set( ColFlag::kLbInf );
               ++nremoved;
            }

            if( !cflags[col].test( ColFlag::kUbInf ) )
            {
               update_activities_remove_finite_bound( colrows, colvals, collen,
                                                      BoundChange::kUpper,
                                                      ubs[col], activities );
               cflags[col].set( ColFlag::kUbInf );
               ++nremoved;
            }

            if( oldnremoved != nremoved )
               ++nnewfreevars;
         }
      }

      return std::make_pair( nremoved, nnewfreevars );
   }

   template <typename Archive>
   void
   serialize( Archive& ar, const unsigned int version )
   {
      ar& name;
      ar& inputTolerance;
      ar& objective;
      ar& problem_flags;

      ar& constraintMatrix;
      ar& variableDomains;
      ar& ncontinuous;
      ar& nintegers;

      ar& variableNames;
      ar& constraintNames;
      ar& rowActivities;

      ar& locks;

      //TODO:
//      ar& symmetries;
   }

 private:
   String name;
   //@Deprecated
   REAL inputTolerance{ 0 };
   Objective<REAL> objective;
   ProblemFlags problem_flags;
   ConstraintMatrix<REAL> constraintMatrix;
   VariableDomains<REAL> variableDomains;
   int ncontinuous;
   int nintegers;
   bool objective_negated = false;
   VariableDomains<REAL> domains;

   Vec<String> variableNames;
   Vec<String> constraintNames;

   /// minimal and maximal row activities
   Vec<RowActivity<REAL>> rowActivities;

   /// up and down locks for each column
   Vec<Locks> locks;

   SymmetryStorage symmetries;

   ImplTable<REAL> implication_table;
   CliqueTable clique_table;
};

template <typename REAL>
void
Problem<REAL>::substituteVarInObj( const Num<REAL>& num, int col, int row )
{
   auto& consMatrix = getConstraintMatrix();
   auto& objcoefficients = getObjective().coefficients;
   REAL freevarCoefInObj = objcoefficients[col];

   if( freevarCoefInObj == REAL{ 0 } )
      return;

   const auto equalityrow = consMatrix.getRowCoefficients( row );
   const int length = equalityrow.getLength();
   const REAL* values = equalityrow.getValues();
   const int* indices = equalityrow.getIndices();

   int consid = consMatrix.getSparseIndex( col, row );
   assert( consid >= 0 );
   assert( indices[consid] == col );
   REAL freevarCoefInCons = values[consid];

   REAL substscale = -freevarCoefInObj / freevarCoefInCons;

   objcoefficients[col] = REAL{ 0.0 };
   for( int j = 0; j < length; ++j )
   {
      if( indices[j] == col )
         continue;

      REAL newobjcoeff = objcoefficients[indices[j]] + values[j] * substscale;
      if( num.isZero( newobjcoeff ) )
         newobjcoeff = 0;

      objcoefficients[indices[j]] = newobjcoeff;
   }

   assert( consMatrix.getRowFlags()[row].test( RowFlag::kEquation ) &&
           !consMatrix.getRowFlags()[row].test( RowFlag::kRhsInf ) &&
           !consMatrix.getRowFlags()[row].test( RowFlag::kLhsInf ) &&
           consMatrix.getLeftHandSides()[row] ==
               consMatrix.getRightHandSides()[row] );
   getObjective().offset -= consMatrix.getLeftHandSides()[row] * substscale;
}

} // namespace papilo

#endif
