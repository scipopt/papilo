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

#ifndef PAPILO_VERI_VERI_PB_HPP_
#define PAPILO_VERI_VERI_PB_HPP_

//turn on to enable some comments and extended checks
//#define VERIPB_DEBUG


#include "papilo/Config.hpp"
#include "papilo/core/Problem.hpp"
#include "papilo/misc/Hash.hpp"
#include "papilo/misc/Num.hpp"
#include "papilo/misc/Vec.hpp"
#include "papilo/misc/compress_vector.hpp"
#include "papilo/misc/fmt.hpp"
#include "papilo/verification/ArgumentType.hpp"
#include "papilo/verification/CertificateInterface.hpp"

namespace papilo
{

using boost::multiprecision::cpp_int;

static const char* const NEGATED = "~";
static const char* const COMMENT = "* ";
static const char* const CONCLUSION = "conclusion ";
static const char* const OUTPUT = "output ";
static const char* const NONE = "NONE";
static const char* const EQUIOPTIMAL = "EQUIOPTIMAL FILE";
static const char* const EQUISATISFIABLE = "EQUISATISFIABLE FILE";
static const char* const DELETE_CONS = "delc ";
static const char* const DELETE_DERIVED_CONS = "deld ";
static const char* const OBJECTIVE_DIFF = "obju diff ";
static const char* const POL = "pol ";
static const char* const RUP = "rup ";
static const char* const RED = "red ";
static const char* const EQUAL_CHECK = "e ";
static const char* const SATURATION = "s";
static const char* const WEAKENING = "w";
static const int UNKNOWN = -1;
static const int UNKNOWN_SKIP_DELETING = 0;
static const char* const MOVE_LAST_CONS_TO_CORE = "core id -1\n";

template <typename REAL>
class VeriPb : public CertificateInterface<REAL>
{
 public:

   Num<REAL> num;
   std::ofstream proof_out;

   int propagation_option;
   int status = 0; // 1 = solved, -1 = infeasible -2 = finished;

   Objective<REAL> stored_objective;


   /// mapping constraint from PaPILO to constraint ids from PaPILO to VeriPb
   Vec<int> rhs_row_mapping;
   Vec<int> lhs_row_mapping;

   /// information required for optimization problems
   bool is_optimization_problem = false;
   int cause = -1;
   std::pair<int, int> cause_parallel_rows = { -1, -1 };
   // pol derivation proving the infeasibility of cause_parallel_rows
   String infeasible_pol;
   int row_forcing_propagation = -1;

   ////
   int stored_dominating_col = UNKNOWN;
   int stored_dominated_col = UNKNOWN;
   Vec<int> weakened_columns{};
   std::pair<int, int> row_with_gcd = {UNKNOWN, UNKNOWN};
   int row_implying_lb = UNKNOWN;
   int row_implying_ub = UNKNOWN;
   int parallel_remaining_row = UNKNOWN;

   /// PaPILO does not care about the integrality of the coefficient
   /// therefore store scale factors to ensure the integrality
   Vec<int> scale_factor;


   Vec<int> fixed_variable;


   /// this holds the id of the next generated constraint of VeriPB
   int next_constraint_id = 0;

   /// skip reductions
   bool skip_deleting_rhs_set = false;
   int skip_deleting_rhs_constraint_id = UNKNOWN_SKIP_DELETING;
   bool skip_deleting_lhs_set = false;
   int skip_deleting_lhs_constraint_id = UNKNOWN_SKIP_DELETING;
   int skip_changing_rhs = UNKNOWN;
   int skip_changing_lhs = UNKNOWN;
   bool saturation_already_called = false;



#ifdef VERIPB_DEBUG
   int validate_row = UNKNOWN;
#endif

   /// this stores the changed entries for the current row (otherwise refer to
   /// the matrix_buffer)
   HashMap<int, int> changed_entries_during_current_tsxs{};

   const Vec<int>&
   getRowScalingFactor() override
   {
      return scale_factor;
   }

   VeriPb( const Problem<REAL>& _problem, const Num<REAL>& _num, PresolveOptions options ) :
         num( _num ), propagation_option(options.veripb_propagation_option)
   {
      rhs_row_mapping.reserve( _problem.getNRows() );
      lhs_row_mapping.reserve( _problem.getNRows() );
      scale_factor.reserve( _problem.getNRows() );

      fixed_variable.reserve(_problem.getNCols());
      std::fill_n(std::back_inserter(fixed_variable), _problem.getNCols(), 0);


      stored_objective = Objective<REAL>(_problem.getObjective());
      auto coefficients = stored_objective.coefficients;

      for( int i = 0; i < _problem.getNRows(); ++i )
      {
         scale_factor.push_back( 1 );
         if( !_problem.getRowFlags()[i].test( RowFlag::kLhsInf ) )
         {
            next_constraint_id++;
            lhs_row_mapping.push_back( next_constraint_id );
         }
         else
            lhs_row_mapping.push_back( UNKNOWN );
         if( !_problem.getRowFlags()[i].test( RowFlag::kRhsInf ) )
         {
            next_constraint_id++;
            rhs_row_mapping.push_back( next_constraint_id );
         }
         else
            rhs_row_mapping.push_back( UNKNOWN );
      }
      for( int i = 0; i < _problem.getNCols(); ++i )
      {
         if( coefficients[i] != 0 )
         {
            is_optimization_problem = true;
            break;
         }
      }

      assert( rhs_row_mapping.size() == lhs_row_mapping.size() );
      assert( static_cast<int>(rhs_row_mapping.size()) == _problem.getNRows() );

      auto problem_name = _problem.getName();
      int length = problem_name.length();
      int ending = 4;
#if PAPILO_HAS_BOOST_IOSTREAMS_ZLIB
      if( problem_name.substr( length - 3 ) == ".gz" )
         ending = 7;
#endif
#if PAPILO_HAS_BOOST_IOSTREAMS_BZIP2
      if( problem_name.substr( length - 4 ) == ".bz2" )
         ending = 8;
#endif
      proof_out =
          std::ofstream( problem_name.substr( 0, length - ending ) + ".pbp" );
   }

   void
   print_header() override
   {
      proof_out << "pseudo-Boolean proof version 2.0\n";
      proof_out << COMMENT << "Log files generated by PaPILO "
                << PAPILO_VERSION_MAJOR << "." << PAPILO_VERSION_MINOR << "."
                << PAPILO_VERSION_PATCH;
#if PAPILO_HAS_GITHASH
      proof_out << " [GitHash: " << PAPILO_GITHASH << " ]";
#endif
      proof_out << "\n";
      proof_out << "f " << next_constraint_id << "\n";
      proof_out << std::fixed;
   };

   void
   start_transaction() override
   {
      skip_changing_lhs = UNKNOWN;
      skip_changing_rhs = UNKNOWN;
      skip_deleting_lhs_constraint_id = UNKNOWN_SKIP_DELETING;
      skip_deleting_rhs_constraint_id = UNKNOWN_SKIP_DELETING;
      skip_deleting_lhs_set = false;
      skip_deleting_rhs_set = false;
      stored_dominating_col = UNKNOWN;
      stored_dominated_col = UNKNOWN;
      changed_entries_during_current_tsxs.clear();
      saturation_already_called = false;
      row_with_gcd = {UNKNOWN, UNKNOWN};
      row_implying_lb = UNKNOWN;
      weakened_columns.clear();
      row_implying_ub = UNKNOWN;
      parallel_remaining_row = UNKNOWN;
#ifdef VERIPB_DEBUG
      validate_row = UNKNOWN;
#endif
   };

   void
   end_transaction( const Problem<REAL>& problem,
                    const Vec<int>& var_mapping, const Vec<int>& dirty_row_states ) override
   {
      stored_dominating_col = UNKNOWN;
      stored_dominated_col = UNKNOWN;
      if( row_with_gcd.first != UNKNOWN )
      {
         int row = row_with_gcd.first;
         assert( ( lhs_row_mapping[row] == UNKNOWN &&
                   rhs_row_mapping[row] != UNKNOWN ) ||
                 ( rhs_row_mapping[row] == UNKNOWN &&
                   lhs_row_mapping[row] != UNKNOWN ) );
         if( lhs_row_mapping[row] != UNKNOWN )
            change_lhs( row, row_with_gcd.second,
                        problem.getConstraintMatrix().getRowCoefficients( row ),
                        problem.getVariableNames(), var_mapping,
                        ArgumentType::kWeakening );
         else
            change_rhs( row, row_with_gcd.second,
                        problem.getConstraintMatrix().getRowCoefficients( row ),
                        problem.getVariableNames(), var_mapping,
                        ArgumentType::kWeakening );
      }
      assert(weakened_columns.empty());
#ifdef VERIPB_DEBUG
      if( validate_row != UNKNOWN )
      {
         verify_changed_row( validate_row, problem, var_mapping, dirty_row_states );
         validate_row = UNKNOWN;
      }
      proof_out << "*end trans " << next_constraint_id << "\n";
#endif
   };

   void
   flush() override
   {
      proof_out.flush();
   };

   void
   change_upper_bound( REAL val, int col, const Problem<REAL>& problem,
                       const Vec<int>& var_mapping, MatrixBuffer<REAL>& matrix_buffer,
                       ArgumentType argument = ArgumentType::kPrimal ) override
   {
      next_constraint_id++;
      assert( val == 0 );
      const Vec<String>& names = problem.getVariableNames();
      const int orig_col = var_mapping[col];
      switch( argument ) {
         case ArgumentType::kPropagation: {
            if(propagation_option == 1)
            {
               assert( row_forcing_propagation != -1 );
               propagate_row( row_forcing_propagation, col, val, false, problem,
                              var_mapping );
               break;
            }
            proof_out << RUP << "1 " << NEGATED << names[orig_col] << " >= 1 ; ";
            REAL coeff = 0;
            auto row_coefficients = problem.getConstraintMatrix().getRowCoefficients(row_forcing_propagation);
            for (int i = 0; i < row_coefficients.getLength(); ++i)
               if (row_coefficients.getIndices()[i] == col) {
                  coeff = row_coefficients.getValues()[i];
                  break;
               }
            assert(coeff != 0);
            if (coeff < 0)
               proof_out << lhs_row_mapping[row_forcing_propagation] << "\n";
            else
               proof_out << rhs_row_mapping[row_forcing_propagation] << "\n";
            break;
         }
         case ArgumentType::kPrimal:
            if( stored_dominated_col == orig_col)
            {
               assert(stored_dominating_col != UNKNOWN);
               proof_out << RED << "1 " << NEGATED << names[orig_col] << " >= 1 ; "
                         << names[orig_col] << " -> 0 " << names[stored_dominating_col] << " -> 0";
               proof_out << "\n";
               proof_out << DELETE_DERIVED_CONS <<  next_constraint_id - 1 << " ;\n";
               break;
            }

            proof_out << RUP << "1 " << NEGATED << names[orig_col] << " >= 1 ; \n";
            break;
      case ArgumentType::kAggregation:
      case ArgumentType::kDual:
      case ArgumentType::kSymmetry:
         proof_out << RED << "1 " << NEGATED << names[orig_col] << " >= 1 ; "
                   << names[orig_col] << " -> 0";
         proof_out << "\n";
         break;
      default:
         assert( false );
         return;
      }
      proof_out << MOVE_LAST_CONS_TO_CORE;
      int cons_id_fixing = next_constraint_id;
      auto col_coeff =
          problem.getConstraintMatrix().getColumnCoefficients( col );
      for( int row_index = 0; row_index < col_coeff.getLength(); row_index++ )
      {
         int row = col_coeff.getIndices()[row_index];
         if( problem.getRowFlags()[row].test( RowFlag::kRedundant ) )
         {
            assert( rhs_row_mapping[row] == UNKNOWN );
            assert( lhs_row_mapping[row] == UNKNOWN );
            continue;
         }
         assert( num.isIntegral( col_coeff.getValues()[row_index] *
                                 scale_factor[row] ) );
         REAL unscaled_row_value;
         // check if the matrix coefficients were updated since the last call
         const MatrixEntry<REAL>* entry = matrix_buffer.template findEntry<false>( row, col);
         if( entry != nullptr )
            unscaled_row_value = entry->val;
         else
            unscaled_row_value = col_coeff.getValues()[row_index];
         assert(num.isIntegral(unscaled_row_value * scale_factor[row]));
         cpp_int row_value =
             cast_to_cpp( unscaled_row_value * scale_factor[row] );
         if( !problem.getRowFlags()[row].test( RowFlag::kLhsInf ) )
         {
            next_constraint_id++;
            assert( lhs_row_mapping[row] != UNKNOWN );
            if( row_value < 0 )
               proof_out << POL << lhs_row_mapping[row] << " "
                         << names[orig_col] << " " << abs( row_value )
                         << " * +\n";
            else
               proof_out << POL << lhs_row_mapping[row] << " " << cons_id_fixing
                         << " " << abs( row_value ) << " * +\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            proof_out << DELETE_CONS << lhs_row_mapping[row];
            lhs_row_mapping[row] = next_constraint_id;
            if( problem.getConstraintMatrix().getRowCoefficients(row).getLength() >1 )
            {
               proof_out << " ; ; begin \n\t";
               if( row_value < 0 )
                  proof_out << POL << lhs_row_mapping[row] << " "
                            << cons_id_fixing << " " << abs( row_value )
                            << " * +\n";
               else
                  proof_out << POL << lhs_row_mapping[row] << " "
                            << names[orig_col] << " " << abs( row_value )
                            << " * +\n";
               proof_out << "end";
               next_constraint_id += 2;
            }
            proof_out << "\n";
         }
         if( !problem.getRowFlags()[row].test( RowFlag::kRhsInf ) )
         {
            next_constraint_id++;
            assert( rhs_row_mapping[row] != UNKNOWN );
            if( row_value > 0 )
               proof_out << POL << rhs_row_mapping[row] << " "
                         << names[orig_col] << " " << abs( row_value )
                         << " * +\n";
            else
               proof_out << POL << rhs_row_mapping[row] << " " << cons_id_fixing
                         << " " << abs( row_value ) << " * +\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            proof_out << DELETE_CONS << rhs_row_mapping[row];
            rhs_row_mapping[row] = next_constraint_id;
            if( problem.getConstraintMatrix().getRowCoefficients(row).getLength() >1 )
            {
               proof_out << " ; ; begin \n\t";
               if( row_value > 0 )
                  proof_out << POL << rhs_row_mapping[row] << " "
                            << cons_id_fixing << " " << abs( row_value )
                            << " * +\n";
               else
                  proof_out << POL << rhs_row_mapping[row] << " "
                            << names[orig_col] << " " << abs( row_value )
                            << " * +\n";
               proof_out << "end";
               next_constraint_id += 2;
            }
            proof_out << "\n";
         }
      }

      const auto obj_coeff = cast_to_long(stored_objective.coefficients[col]);
      assert( obj_coeff == problem.getObjective().coefficients[col] );
      if( obj_coeff != 0)
         proof_out << OBJECTIVE_DIFF << (-obj_coeff ) << " " << names[orig_col] << ";\n";
      stored_objective.coefficients[col] = 0;
      fixed_variable[col] = -1;
      proof_out << DELETE_CONS <<  cons_id_fixing << " ; " << names[orig_col] << " 0 ;\n";
   }

   void
   change_lower_bound( REAL val, int col, const Problem<REAL>& problem,
                       const Vec<int>& var_mapping, MatrixBuffer<REAL>& matrix_buffer,
                       ArgumentType argument = ArgumentType::kPrimal ) override
   {
      next_constraint_id++;
      assert( val == 1 );
      const Vec<String>& names = problem.getVariableNames();
      int orig_col = var_mapping[col];
      switch( argument ) {
         case ArgumentType::kPropagation:{
            if( propagation_option == 1)
            {
               assert( row_forcing_propagation != -1 );
               propagate_row( row_forcing_propagation, col, val, true, problem,
                              var_mapping );
               break;
            }
            proof_out << RUP << "1 " << names[orig_col] << " >= " << cast_to_long(val) << " ;";
            REAL coeff = 0;
            auto row_coefficients = problem.getConstraintMatrix().getRowCoefficients(row_forcing_propagation);
            for (int i = 0; i < row_coefficients.getLength(); ++i)
               if (row_coefficients.getIndices()[i] == col) {
                  coeff = row_coefficients.getValues()[i];
                  break;
               }
            assert(coeff != 0);
            if (coeff > 0)
               proof_out << lhs_row_mapping[row_forcing_propagation] << "\n";
            else
               proof_out << rhs_row_mapping[row_forcing_propagation] << "\n";
            break;
      }
      case ArgumentType::kPrimal:
         if( stored_dominating_col == orig_col)
         {
            assert(stored_dominated_col != UNKNOWN);
            proof_out << RED << "1 " << names[orig_col]
                      << " >= " << cast_to_long( val ) << " ; "
                      << names[orig_col] << " -> " << cast_to_long( val ) << " "
                      << names[stored_dominated_col] << " -> 1";
            proof_out << "\n";
            proof_out << DELETE_DERIVED_CONS <<  next_constraint_id - 1 << " ;\n";
            break;
         }
         proof_out << RUP << "1 " << names[orig_col]
                   << " >= " << cast_to_long( val ) << " ;\n";
         break;
      case ArgumentType::kAggregation:
      case ArgumentType::kDual:
      case ArgumentType::kSymmetry:
         proof_out << RED << "1 " << names[orig_col]
                   << " >= " << cast_to_long( val ) << " ; "
                   << names[orig_col] << " -> " << cast_to_long( val );
         proof_out << "\n";
         break;
      default:
         assert( false );
         return;
      }
      proof_out << MOVE_LAST_CONS_TO_CORE;
      int cons_id_fixing = next_constraint_id;
      auto col_coeff =
          problem.getConstraintMatrix().getColumnCoefficients( col );
      for( int row_index = 0; row_index < col_coeff.getLength(); row_index++ )
      {
         int row = col_coeff.getIndices()[row_index];
         if( problem.getRowFlags()[row].test( RowFlag::kRedundant ) )
         {
            assert( rhs_row_mapping[row] == UNKNOWN );
            assert( lhs_row_mapping[row] == UNKNOWN );
            continue;
         }
         assert( num.isIntegral( col_coeff.getValues()[row_index] *
                                 scale_factor[row] ) );
         REAL unscaled_row_value;
         // check if the matrix coefficients were updated since the last call
         const MatrixEntry<REAL>* entry = matrix_buffer.template findEntry<false>( row, col);
         if( entry != nullptr )
            unscaled_row_value = entry->val;
         else
            unscaled_row_value = col_coeff.getValues()[row_index];
         assert(num.isIntegral(unscaled_row_value * scale_factor[row]));
         cpp_int row_value =
             cast_to_cpp( unscaled_row_value * scale_factor[row] );
         if( !problem.getRowFlags()[row].test( RowFlag::kLhsInf ) )
         {
            next_constraint_id++;
            assert( lhs_row_mapping[row] != UNKNOWN );
            if( row_value > 0 )
               proof_out << POL << lhs_row_mapping[row] << " " << NEGATED
                         << names[orig_col] << " " << abs( row_value )
                         << " * +\n";
            else
               proof_out << POL << lhs_row_mapping[row] << " " << cons_id_fixing
                         << " " << abs( row_value ) << " * +\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            proof_out << DELETE_CONS << lhs_row_mapping[row];
            lhs_row_mapping[row] = next_constraint_id;
            if( problem.getConstraintMatrix().getRowCoefficients(row).getLength() >1 )
            {
               proof_out << " ; ; begin \n\t";
               if( row_value > 0 )
                  proof_out << POL << lhs_row_mapping[row] << " "
                            << cons_id_fixing << " " << abs( row_value )
                            << " * +\n";
               else
                  proof_out << POL << lhs_row_mapping[row] << " " << NEGATED
                            << names[orig_col] << " " << abs( row_value )
                            << " * +\n";
               proof_out << "end";
               next_constraint_id += 2;
            }
            proof_out << "\n";
         }
         if( !problem.getRowFlags()[row].test( RowFlag::kRhsInf ) )
         {
            next_constraint_id++;
            assert( rhs_row_mapping[row] != UNKNOWN );
            if( row_value < 0 )
               proof_out << POL << rhs_row_mapping[row] << " " << NEGATED
                         << names[orig_col] << " " << abs( row_value )
                         << " * +\n";
            else
               proof_out << POL << rhs_row_mapping[row] << " " << cons_id_fixing
                         << " " << abs( row_value ) << " * +\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            proof_out << DELETE_CONS << rhs_row_mapping[row];
            rhs_row_mapping[row] = next_constraint_id;
            if( problem.getConstraintMatrix().getRowCoefficients(row).getLength() >1 )
            {
               proof_out << " ; ; begin \n\t";
               if( row_value < 0 )
                  proof_out << POL << rhs_row_mapping[row] << " "
                            << cons_id_fixing << " " << abs( row_value )
                            << " * +\n";
               else
                  proof_out << POL << rhs_row_mapping[row] << " " << NEGATED
                            << names[orig_col] << " " << abs( row_value )
                            << " * +\n";
               proof_out << "end";
               next_constraint_id += 2;
            }
            proof_out << "\n";
         }
      }
      const auto obj_coeff = cast_to_long(stored_objective.coefficients[col]);
      assert( obj_coeff == problem.getObjective().coefficients[col] );
      if( obj_coeff != 0)
      {
         proof_out << OBJECTIVE_DIFF << (-obj_coeff ) << " " << names[orig_col] << " " << cast_to_long(obj_coeff * val)<< " ;\n";
         stored_objective.offset += obj_coeff * val;
      }
      stored_objective.coefficients[col] = 0;
      proof_out << DELETE_CONS <<  cons_id_fixing << " ; " << names[orig_col] << " 1 ;\n";
      fixed_variable[col] = 1;
   }

   void
   dominating_columns( int dominating_column, int dominated_column,
                       const Vec<String>& names, const Vec<int>& var_mapping) override
   {
      next_constraint_id++;
      stored_dominating_col = var_mapping[dominating_column];
      stored_dominated_col = var_mapping[dominated_column];
      const auto name_dominating = names[stored_dominating_col];
      const auto name_dominated = names[stored_dominated_col];
      proof_out << RED << "1 " << name_dominating << " +1 " << NEGATED
                << name_dominated << " >= 1 ; " << name_dominating << " -> "
                << name_dominated << " " << name_dominated << " -> "
                << name_dominating;
      proof_out << "\n";
   }

   void
   add_probing_reasoning( bool is_upper, int causing_col, int col,
                          const Vec<String>& names,
                          const Vec<int>& var_mapping) override
   {
      const auto& name_causing_col = names[var_mapping[causing_col]];
      const auto& name_col = names[var_mapping[col]];
      next_constraint_id++;
      proof_out << RUP << "1 " << name_causing_col << " +1 ";
      if(is_upper)
         proof_out << NEGATED;
      proof_out << name_col << " >= 1;\n";
      next_constraint_id++;
      proof_out << RUP << "1 " << NEGATED << name_causing_col << " +1 ";
      if(is_upper)
         proof_out << NEGATED;
      proof_out << name_col << " >= 1;\n";
   }

   void
   store_gcd( int row, REAL gcd ) override
   {
      assert( num.isIntegral( gcd ) );
      row_with_gcd = {row, cast_to_long( gcd )};
   };

   void
   store_parallel_row(const int row ) override
   {
      // proof_out << COMMENT << " remaining row " << row << " ;\n";
      parallel_remaining_row = row;
   };

   void
   store_implied_bound( int row, REAL lowerbound ) override
   {
      assert(lowerbound == 1 || lowerbound == 0 );
      if( lowerbound == 1 )
         row_implying_lb = row;
      else
         row_implying_ub = row;
   };


   void
   change_rhs( int row, REAL val, const SparseVectorView<REAL>& data,
               const Vec<String>& names, const Vec<int>& var_mapping,
               ArgumentType argument = ArgumentType::kPrimal ) override
   {
      if( skip_changing_rhs == row )
      {
         skip_changing_rhs = UNKNOWN;
         return;
      }
      // logged by extend_clique()
      if( argument == ArgumentType::kClique )
         return;
      next_constraint_id++;
      switch( argument )
      {
      case ArgumentType::kPrimal:
      case ArgumentType::kPropagation:
      case ArgumentType::kAggregation:
      case ArgumentType::kDual:
      case ArgumentType::kSymmetry:
      case ArgumentType::kSaturation:
      {
         assert( num.isIntegral( val * scale_factor[row] ) );
         proof_out << RUP;
         int offset = 0;
         for( int i = 0; i < data.getLength(); i++ )
         {
            int unscaled_coeff = cast_to_long( data.getValues()[i] );
            assert( unscaled_coeff != 0 );
            auto found = changed_entries_during_current_tsxs.find( data.getIndices()[i] );
            if( found != changed_entries_during_current_tsxs.end() )
            {
               unscaled_coeff = found->second;
               if( unscaled_coeff == 0 )
                  continue;
            }
            if( i != 0 )
               proof_out << " +";
            int coeff = unscaled_coeff * scale_factor[row];
            proof_out << abs( coeff ) << " ";
            if( coeff > 0 )
            {
               offset += coeff;
               proof_out << NEGATED;
            }
            proof_out << names[var_mapping[data.getIndices()[i]]];
         }
         proof_out << " >=  "
                   << abs( offset ) -
                          cast_to_long( val ) * scale_factor[row]
                   << ";\n";
         break;
      }
      case ArgumentType::kWeakening:
      {
         assert( rhs_row_mapping[row] != UNKNOWN );
         assert( row_with_gcd.first == row );
         int gcd = row_with_gcd.second;
         proof_out << POL << rhs_row_mapping[row] << " " << gcd << " d " << gcd << " *\n";
#ifdef VERIPB_DEBUG
         assert( validate_row == row || validate_row == UNKNOWN );
         validate_row = row;
#endif
         row_with_gcd = {UNKNOWN, UNKNOWN};
         break;
      }
      default:
         assert( false );
      }
      proof_out << MOVE_LAST_CONS_TO_CORE;
      // the row may not have had a rhs before (e.g. converted to an equation)
      if( rhs_row_mapping[row] != UNKNOWN )
         proof_out << DELETE_CONS << rhs_row_mapping[row] << "\n";
      rhs_row_mapping[row] = next_constraint_id;
   }

   void
   change_lhs( int row, REAL val, const SparseVectorView<REAL>& data,
               const Vec<String>& names, const Vec<int>& var_mapping, ArgumentType argument = ArgumentType::kPrimal ) override
   {
      if( skip_changing_lhs == row )
      {
         skip_changing_lhs = UNKNOWN;
         return;
      }
      // logged by extend_clique()
      if( argument == ArgumentType::kClique )
         return;
      next_constraint_id++;
      switch( argument )
      {
      case ArgumentType::kPrimal:
      case ArgumentType::kPropagation:
      case ArgumentType::kAggregation:
      case ArgumentType::kDual:
      case ArgumentType::kSymmetry:
      case ArgumentType::kSaturation:
      {
         assert( num.isIntegral( val * scale_factor[row] ) );
         proof_out << RUP;
         int offset = 0;
         for( int i = 0; i < data.getLength(); i++ )
         {
            int unscaled_coeff = cast_to_long( data.getValues()[i] );
            assert( unscaled_coeff != 0 );
            auto found = changed_entries_during_current_tsxs.find( data.getIndices()[i] );
            if( found != changed_entries_during_current_tsxs.end() )
            {
               unscaled_coeff = found->second;
               if( unscaled_coeff == 0 )
                  continue;
            }
            if( i != 0 )
               proof_out << " +";
            int coeff = unscaled_coeff * scale_factor[row];
            proof_out << abs( coeff ) << " ";
            if( coeff < 0 )
            {
               proof_out << NEGATED;
               offset += coeff;
            }
            proof_out << names[var_mapping[data.getIndices()[i]]];
         }

         proof_out << " >=  "
                   << cast_to_long( val ) * scale_factor[row] + abs( offset )
                   << ";\n";
         break;
      }
      case ArgumentType::kWeakening:
      {
         assert( lhs_row_mapping[row] != UNKNOWN );
         assert( row_with_gcd.first == row );
         int gcd = row_with_gcd.second;
         proof_out << POL << lhs_row_mapping[row] << " " << gcd << " d " << gcd << " *\n";
#ifdef VERIPB_DEBUG
         assert( validate_row == row || validate_row == UNKNOWN );
         validate_row = row;
#endif
         row_with_gcd = {UNKNOWN, UNKNOWN};
         break;
      }
      default:
         assert( false );
      }
      proof_out << MOVE_LAST_CONS_TO_CORE;
      // the row may not have had a lhs before (e.g. converted to an equation)
      if( lhs_row_mapping[row] != UNKNOWN )
         proof_out << DELETE_CONS << lhs_row_mapping[row] << "\n";
      lhs_row_mapping[row] = next_constraint_id;
   }

   void
   change_rhs_parallel_row( int row, REAL val, int parallel_row,
                            const Problem<REAL>& problem,
                            const Vec<int>& var_mapping ) override
   {
      REAL factor_row = problem.getConstraintMatrix().getRowCoefficients( row ).getValues()[0] * scale_factor[row];
      REAL factor_parallel = problem.getConstraintMatrix().getRowCoefficients( parallel_row )
                                 .getValues()[0] *
                             scale_factor[parallel_row];
      REAL factor = factor_row / factor_parallel;
      assert( abs( factor ) >= 1 );
#ifdef VERIPB_DEBUG
      proof_out << COMMENT;
      if( factor < 0 )
         proof_out << lhs_row_mapping[parallel_row];
      else
         proof_out << rhs_row_mapping[parallel_row];
      proof_out << " is parallel to " << rhs_row_mapping[row] << "/"
                << lhs_row_mapping[row] << " are parallel.\n";
#endif
      if( abs( factor ) == 1 )
      {
         // rhs_row_mapping[row] can be KNOWN for example if Singleton relaxed a
         // constraint.
         if( rhs_row_mapping[row] != UNKNOWN )
         {
            proof_out << DELETE_CONS << rhs_row_mapping[row];
            if( factor == 1 )
               rhs_row_mapping[row] = rhs_row_mapping[parallel_row];
            else
               rhs_row_mapping[row] = lhs_row_mapping[parallel_row];
            int used_row = rhs_row_mapping[parallel_row];
            if( factor < 0)
               used_row = lhs_row_mapping[parallel_row];
            proof_out << " ; ; begin\n\t" << POL << used_row << " -1 + \nend -1";
            next_constraint_id+=2;
            proof_out << "\n";
         }
         else
         {
            if( factor == 1 )
               rhs_row_mapping[row] = rhs_row_mapping[parallel_row];
            else
               rhs_row_mapping[row] = lhs_row_mapping[parallel_row];
         }
         if(factor < 0) {
            skip_deleting_rhs_set = true;
            skip_deleting_rhs_constraint_id = -rhs_row_mapping[row];
         }
         else {
            skip_deleting_rhs_set = true;
            skip_deleting_rhs_constraint_id = rhs_row_mapping[row];
         }
      }
      else
      {
         if( factor > 0 )
         {
            bool is_not_integral = false;
            if( !num.isIntegral( factor ) )
            {
               is_not_integral = true;
               factor = factor_row;
            }
            assert( rhs_row_mapping[parallel_row] != UNKNOWN );
            next_constraint_id++;
            proof_out << POL << rhs_row_mapping[parallel_row] << " " <<  (int) factor << " *\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            if( rhs_row_mapping[row] != UNKNOWN )
            {
               proof_out << DELETE_CONS << rhs_row_mapping[row] << "\n";
               rhs_row_mapping[row] = next_constraint_id;
               int used_row = rhs_row_mapping[parallel_row];
               proof_out << " ; ; begin\n\t" << POL << used_row << " " << factor <<" * -1 + \nend -1";
               next_constraint_id += 2;
               proof_out << "\n";
            }
            else
               rhs_row_mapping[row] = next_constraint_id;
            //TODO: handle also lhs

            // scale also lhs
            if( lhs_row_mapping[row] != UNKNOWN && is_not_integral )
            {
               next_constraint_id++;
               proof_out << POL << lhs_row_mapping[row] << " " << (int) factor_parallel << " *\n";
               proof_out << MOVE_LAST_CONS_TO_CORE;
               proof_out << DELETE_CONS << lhs_row_mapping[row] ;
               lhs_row_mapping[row] = next_constraint_id;
               int used_row = lhs_row_mapping[parallel_row];
               proof_out << " ; ; begin\n\t" << POL << used_row << " " << cast_to_long(factor) <<" * -1 + \nend -1";
               next_constraint_id += 2;
               proof_out << "\n";
               scale_factor[row] *= cast_to_long( abs( factor_parallel ) );
            }
         }
         else
         {
            bool is_not_integral = false;
            if( !num.isIntegral( factor ) )
            {
               is_not_integral = true;
               factor = factor_row;
            }
            next_constraint_id++;
            assert( lhs_row_mapping[parallel_row] != UNKNOWN );
            proof_out << POL << lhs_row_mapping[parallel_row] << " " << (int) abs( factor ) << " *\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            if( rhs_row_mapping[row] != UNKNOWN )
            {
               proof_out << DELETE_CONS << rhs_row_mapping[row];
               rhs_row_mapping[row] = next_constraint_id;
               int used_row = lhs_row_mapping[parallel_row];
               proof_out << " ; ; begin\n\t" << POL << used_row << " " << (int) abs( factor ) <<" * -1 + \nend -1";
               next_constraint_id += 2;
               proof_out << "\n";
            }
            else
            {
               rhs_row_mapping[row] = next_constraint_id;
            }
            // scale also lhs
            if( lhs_row_mapping[row] != UNKNOWN && is_not_integral )
            {
               next_constraint_id++;
               proof_out << POL << lhs_row_mapping[row] << " " << cast_to_long( abs( factor_parallel ) ) << " *\n";
               proof_out << MOVE_LAST_CONS_TO_CORE;
               proof_out << DELETE_CONS << lhs_row_mapping[row];
               lhs_row_mapping[row] = next_constraint_id;
               int used_row;
               if( factor > 0)
                  used_row = rhs_row_mapping[row];
               else
                  used_row = lhs_row_mapping[row];
               proof_out << " ; ; begin\n\t" << POL << used_row  <<" -1 " << cast_to_long (abs( factor_parallel )) << " * + \nend -1";
               next_constraint_id += 2;
               proof_out << "\n";
               scale_factor[row] *= cast_to_long( abs( factor_parallel ) );
            }
         }
      }
   }

   void
   change_lhs_parallel_row( int row, REAL val, int parallel_row,
                            const Problem<REAL>& problem ) override
   {
      REAL factor_row = problem.getConstraintMatrix()
                            .getRowCoefficients( row )
                            .getValues()[0] *
                        scale_factor[row];
      REAL factor_parallel = problem.getConstraintMatrix()
                                 .getRowCoefficients( parallel_row )
                                 .getValues()[0] *
                             scale_factor[parallel_row];
      REAL factor = factor_row / factor_parallel;
      assert( abs( factor ) >= 1 );
#ifdef VERIPB_DEBUG
      proof_out << COMMENT;
      if( factor > 0 )
         proof_out << lhs_row_mapping[parallel_row];
      else
         proof_out << rhs_row_mapping[parallel_row];
      proof_out << " is parallel to " << rhs_row_mapping[row] << "/"
                << lhs_row_mapping[row] << " are parallel.\n";
#endif
      // shift the constraint ids
      if( abs( factor ) == 1 )
      {
         // lhs_row_mapping[row] can be KNOWN for example if Singleton relaxed a
         // constraint.
         if( lhs_row_mapping[row] != UNKNOWN )
         {
            proof_out << DELETE_CONS << lhs_row_mapping[row];
            if( factor == 1 )
               lhs_row_mapping[row] = lhs_row_mapping[parallel_row];
            else
               lhs_row_mapping[row] = rhs_row_mapping[parallel_row];
            int used_row = lhs_row_mapping[parallel_row];
            if( factor < 0)
               used_row = rhs_row_mapping[parallel_row];
            proof_out << " ; ; begin\n" << POL << used_row << " -1 + \nend -1";
            next_constraint_id+=2;
            proof_out << "\n";
         }
         else
         {
            assert( ( lhs_row_mapping[row] != UNKNOWN && factor == -1 ) ||
                    ( factor == 1 && rhs_row_mapping[row] != UNKNOWN ) );
            assert( factor == 1 || factor == -1 );
            if( factor == 1 )
               lhs_row_mapping[row] = lhs_row_mapping[parallel_row];
            else
               lhs_row_mapping[row] = rhs_row_mapping[parallel_row];
         }
         if(factor > 0 ) {
            skip_deleting_lhs_set = true;
            skip_deleting_lhs_constraint_id = lhs_row_mapping[row];
         }
         else {
            skip_deleting_rhs_set = true;
            skip_deleting_rhs_constraint_id = -rhs_row_mapping[row];
         }

      }
      else
      {
         if( factor > 0 )
         {
            bool is_not_integral = false;
            if( !num.isIntegral( factor ) )
            {
               is_not_integral = true;
               factor = factor_row;
            }
            next_constraint_id++;
            proof_out << POL << lhs_row_mapping[parallel_row] << " " << (int) factor << " *\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            if( lhs_row_mapping[row] != UNKNOWN )
            {
               proof_out << DELETE_CONS << lhs_row_mapping[row];
               lhs_row_mapping[row] = next_constraint_id;
               int used_row = lhs_row_mapping[parallel_row];
               proof_out << " ; ; begin\n" << POL << used_row << " " << cast_to_long( factor ) <<" * -1 + \nend -1";
               next_constraint_id += 2;
               proof_out << "\n";
            }
            else
               lhs_row_mapping[row] = next_constraint_id;
            // scale also rhs
            if( rhs_row_mapping[row] != UNKNOWN && is_not_integral )
            {
               next_constraint_id++;
               proof_out << POL << rhs_row_mapping[row] << " "
                         << (int) factor_parallel << " *\n";
               proof_out << MOVE_LAST_CONS_TO_CORE;
               proof_out << DELETE_CONS << rhs_row_mapping[row];
               rhs_row_mapping[row] = next_constraint_id;
               int used_row = rhs_row_mapping[parallel_row];
               if( factor < 0)
                  used_row = lhs_row_mapping[parallel_row];
               proof_out << " ; ; begin\n" << POL << used_row << " " << cast_to_long( factor ) <<" * -1 + \nend -1";
               next_constraint_id += 2;
               proof_out << "\n";
               scale_factor[row] *= cast_to_long( abs( factor_parallel ) );
            }
         }
         else
         {
            bool is_not_integral = false;
            if( !num.isIntegral( factor ) )
            {
               is_not_integral = true;
               factor = factor_row;
            }
            next_constraint_id++;
            assert( rhs_row_mapping[parallel_row] != UNKNOWN );
            proof_out << POL << rhs_row_mapping[parallel_row] << " " << (int) abs( factor ) << " *\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            if( lhs_row_mapping[row] != UNKNOWN )
            {
               proof_out << DELETE_CONS << lhs_row_mapping[row];
               lhs_row_mapping[row] = next_constraint_id;
               // int used_row = lhs_row_mapping[parallel_row];
               int used_row = rhs_row_mapping[parallel_row];
               proof_out << " ; ; begin\n\t" << POL << used_row << " " << (int) abs( factor ) <<" * -1 + \nend -1";
               next_constraint_id += 2;
               proof_out << "\n";
            }
            else
               lhs_row_mapping[row] = next_constraint_id;
            // scale also rhs
            if( rhs_row_mapping[row] != UNKNOWN && is_not_integral )
            {
               next_constraint_id++;
               proof_out << POL << rhs_row_mapping[row] << " " << (int) abs( factor_parallel ) << " *\n";
               proof_out << MOVE_LAST_CONS_TO_CORE;
               proof_out << DELETE_CONS << rhs_row_mapping[row];
               rhs_row_mapping[row] = next_constraint_id;
               int used_row = lhs_row_mapping[parallel_row];
               proof_out << " ; ; begin\n\t" << POL << used_row << " " << (int) abs( factor ) <<" * -1 + \nend -1";
               next_constraint_id += 2;
               proof_out << "\n";
               scale_factor[row] *= cast_to_long( abs( factor_parallel ) );
            }
         }
      }
   }

   void
   change_lhs_inf( int row ) override
   {
      proof_out << DELETE_CONS << lhs_row_mapping[row] << "\n";
      lhs_row_mapping[row] = UNKNOWN;
   }

   void
   change_rhs_inf( int row ) override
   {
      proof_out << DELETE_CONS << rhs_row_mapping[row] << "\n";
      rhs_row_mapping[row] = UNKNOWN;
   }

   void
   change_matrix_entry( int row, int col, REAL new_val,
                        const SparseVectorView<REAL>& data, RowFlags& rflags,
                        REAL lhs, REAL rhs, const Vec<String>& names,
                        const Vec<int>& var_mapping, bool is_next_reduction_matrix_entry, ArgumentType argument ) override
   {
      // logged by extend_clique()
      if( argument == ArgumentType::kClique )
         return;
      // remove singleton variable from equation
      changed_entries_during_current_tsxs.emplace( col, cast_to_long( new_val ) );
      if( argument == ArgumentType::kAggregation )
      {
         assert( lhs == rhs );
         assert( !rflags.test( RowFlag::kLhsInf ) );
         assert( !rflags.test( RowFlag::kRhsInf ) );
         assert( new_val == 0 );
         assert( skip_changing_lhs == UNKNOWN );
         assert( skip_changing_rhs == UNKNOWN );
         skip_changing_lhs = UNKNOWN;
         skip_changing_rhs = UNKNOWN;
         int old_value = 0;
         for( int i = 0; i < data.getLength(); i++ )
            if( data.getIndices()[i] == col )
            {
               assert(
                   num.isIntegral( data.getValues()[i] * scale_factor[row] ) );
               old_value =
                   cast_to_long( data.getValues()[i] * scale_factor[row] );
            }
         assert( old_value != 0 );

         const auto& name = names[var_mapping[col]];
         assert( num.isIntegral( new_val ) );
         int diff = old_value - cast_to_long( new_val );
         if( !rflags.test( RowFlag::kLhsInf ) )
         {
            next_constraint_id++;
            assert( lhs_row_mapping[row] != UNKNOWN );
            if( old_value > 0 )
               proof_out << POL << lhs_row_mapping[row] << " " << NEGATED
                         << name << " " << abs( diff ) << " * +\n";
            else
               proof_out << POL << lhs_row_mapping[row] << " " << name << " "
                         << abs( diff ) << " * +\n";
            skip_changing_lhs = row;
            proof_out << MOVE_LAST_CONS_TO_CORE;
            proof_out << DELETE_CONS << lhs_row_mapping[row];
            lhs_row_mapping[row] = next_constraint_id;
            if( old_value > 0 )
               proof_out << " ; " << name << " -> 1" ;
            else
               proof_out << " ; " << name << " -> 0" ;
            proof_out << "\n";
         }
         if( !rflags.test( RowFlag::kRhsInf ) )
         {
            next_constraint_id++;
            assert( rhs_row_mapping[row] != UNKNOWN );
            skip_changing_rhs = row;
            if( old_value < 0 )
            {
               proof_out << POL << rhs_row_mapping[row] << " " << NEGATED
                         << name << " " << abs( diff ) << " * +\n";
            }
            else
            {
               proof_out << POL << rhs_row_mapping[row] << " " << name << " "
                         << abs( diff ) << " * +\n";
            }
            proof_out << MOVE_LAST_CONS_TO_CORE;
            proof_out << DELETE_CONS << rhs_row_mapping[row];
            rhs_row_mapping[row] = next_constraint_id;
            if( old_value < 0 )
               proof_out << " ; " << name << " -> 1" ;
            else
               proof_out << " ; " << name << " -> 0" ;
            proof_out << "\n";
         }

         return;
      }
      else if( argument == ArgumentType::kSaturation )
      {
         if( saturation_already_called )
            return;
         next_constraint_id++;
         assert( !rflags.test( RowFlag::kEquation ) );
         assert( rflags.test( RowFlag::kRhsInf ) ||
                 rflags.test( RowFlag::kLhsInf ) );
         proof_out << POL;
         if( !rflags.test( RowFlag::kRhsInf ) )
         {
            assert( rhs_row_mapping[row] != UNKNOWN );
            proof_out << rhs_row_mapping[row] << " ";
            skip_changing_rhs = next_constraint_id;
         }
         else
         {
            assert( lhs_row_mapping[row] != UNKNOWN );
            proof_out << lhs_row_mapping[row] << " ";
            skip_changing_lhs = next_constraint_id;
         }
         proof_out << SATURATION << "\n";
         proof_out << MOVE_LAST_CONS_TO_CORE;
         if( !rflags.test( RowFlag::kRhsInf ) )
         {
            proof_out << DELETE_CONS << rhs_row_mapping[row];
            rhs_row_mapping[row] = next_constraint_id;
            proof_out << " ; ; begin \n\t" << POL << rhs_row_mapping[row] << " -1 +\nend -1";
            next_constraint_id += 2;
            proof_out << "\n";
         }
         else
         {
            proof_out << DELETE_CONS << lhs_row_mapping[row];
            lhs_row_mapping[row] = next_constraint_id;
            proof_out << " ; ; begin \n\t" << POL << lhs_row_mapping[row] << " -1 +\nend -1";
            next_constraint_id += 2;
            proof_out << "\n";
         }
         skip_changing_lhs = row;
         skip_changing_rhs = row;
         saturation_already_called = true;
#ifdef VERIPB_DEBUG
         assert( validate_row == row || validate_row == UNKNOWN );
         validate_row = row;
#endif
      }
      else if( argument == ArgumentType::kWeakening )
      {

         assert( new_val == 0 );
         weakened_columns.push_back(col);
         if( is_next_reduction_matrix_entry )
         {
            return;
         }
         assert( rflags.test( RowFlag::kRhsInf ) ||
                 rflags.test( RowFlag::kLhsInf ) );
         next_constraint_id++;
         proof_out << POL;
         if( rhs_row_mapping[row] != UNKNOWN )
         {
            assert( !rflags.test( RowFlag::kRhsInf ) );
            proof_out << rhs_row_mapping[row] << " ";
         }
         else
         {
            assert( !rflags.test( RowFlag::kLhsInf ) );
            proof_out << lhs_row_mapping[row] << " ";
         }
         for( int c : weakened_columns)
            proof_out << names[var_mapping[c]] << " " << WEAKENING << " ";
         proof_out << "\n";
         weakened_columns.clear();
         proof_out << MOVE_LAST_CONS_TO_CORE;
         if( rhs_row_mapping[row] != UNKNOWN )
         {
            proof_out << DELETE_CONS << rhs_row_mapping[row];
            rhs_row_mapping[row] = next_constraint_id;
            proof_out << " ; ; begin\n\t" << POL << next_constraint_id << " " << row_with_gcd.second << " d " << row_with_gcd.second << " * -1 + \nend -1" ;
            next_constraint_id+=2;
            proof_out << "\n";
         }
         else
         {
            proof_out << DELETE_CONS << lhs_row_mapping[row];
            lhs_row_mapping[row] = next_constraint_id;
            proof_out << " ; ; begin\n\t" << POL << next_constraint_id << " " << row_with_gcd.second << " d " << row_with_gcd.second << " * -1 + \nend -1" ;
            next_constraint_id+=2;
            proof_out << "\n";

         }
#ifdef VERIPB_DEBUG
         assert( validate_row == row || validate_row == UNKNOWN );
         validate_row = row;
#endif
      }
      else
      {
         assert( false );
      }
   }

   /// The negation of the extended clique says that at least two of its literals
   /// are one. A new literal that is one propagates all other literals to zero,
   /// hence each new literal is zero by reverse unit propagation. Then two
   /// literals of the clique row are one, and adding the clique row gives a
   /// contradiction. A clique row in the extended clique is implied by it.
   void
   extend_clique( int row, const Vec<std::pair<int, REAL>>& newentries,
                  const Vec<int>& containedrows,
                  const Problem<REAL>& currentProblem,
                  const Vec<int>& var_mapping ) override
   {
      if( status == -2 )
         return;

      const bool is_rhs = currentProblem.isCliqueRhs( row, num );
      int& clique_id = ( is_rhs ? rhs_row_mapping : lhs_row_mapping )[row];
      assert( clique_id != UNKNOWN );
      // whether the constraint clique_id is the sum of the literals
      bool is_normalized = true;

      if( !newentries.empty() )
      {
         const auto data =
             currentProblem.getConstraintMatrix().getRowCoefficients( row );

         Vec<String> literals;
         HashSet<int> cols{};
         for( int i = 0; i < data.getLength(); ++i )
         {
            cols.insert( data.getIndices()[i] );
            literals.push_back( negated_clique_literal(
                data.getIndices()[i], data.getValues()[i], is_rhs,
                currentProblem, var_mapping ) );
         }
         const std::size_t nold = literals.size();
         for( const auto& entry : newentries )
            if( cols.count( entry.first ) == 0 )
               literals.push_back(
                   negated_clique_literal( entry.first, entry.second, is_rhs,
                                           currentProblem, var_mapping ) );

         proof_out << RED;
         for( const String& literal : literals )
            proof_out << "1 " << literal << " ";
         proof_out << ">= " << literals.size() - 1 << " ; ; begin\n";
         const int negation_id = ++next_constraint_id;
         for( std::size_t i = nold; i < literals.size(); ++i )
            proof_out << "\t" << RUP << "1 " << literals[i] << " >= 1 ;\n";
         // the two smallest weights of the clique row exceed its side, hence
         // the second smallest one as multiplier gives a contradiction
         const long multiplier =
             clique_weights( row, currentProblem ).second_smallest;
         proof_out << "\t" << POL << negation_id;
         for( std::size_t i = nold; i < literals.size(); ++i )
            proof_out << " " << ++next_constraint_id << " +";
         if( multiplier != 1 )
            proof_out << " " << multiplier << " *";
         proof_out << " " << clique_id << " +\nend -1\n";
         next_constraint_id += 2;
         proof_out << MOVE_LAST_CONS_TO_CORE;

         const int new_id = next_constraint_id;
         delete_contained_clique( row, clique_id, new_id, currentProblem );
         clique_id = new_id;
         scale_factor[row] = 1;
      }
      else
         is_normalized = clique_weights( row, currentProblem ).largest == 1;

      for( int contained : containedrows )
      {
         const bool contained_is_rhs =
             currentProblem.isCliqueRhs( contained, num );
         int& contained_id = ( contained_is_rhs ? rhs_row_mapping
                                                : lhs_row_mapping )[contained];
         if( is_normalized )
            delete_contained_clique( contained, contained_id, clique_id,
                                     currentProblem );
         else
            delete_clique_by_propagation( contained, contained_id,
                                          contained_is_rhs, currentProblem,
                                          var_mapping );
         contained_id = UNKNOWN;
         // the other side is redundant by the bounds of the variables
         int& other =
             ( contained_is_rhs ? lhs_row_mapping : rhs_row_mapping )[contained];
         if( other != UNKNOWN )
            proof_out << DELETE_CONS << other << "\n";
         other = UNKNOWN;
      }
   }

   void
   sparsify( int eqrow, int candrow, REAL scale,
             const Problem<REAL>& currentProblem ) override
   {
      const ConstraintMatrix<REAL>& matrix =
          currentProblem.getConstraintMatrix();
      int scale_eqrow = scale_factor[eqrow];
      int scale_candrow = scale_factor[candrow];
      assert( scale != 0 );
      REAL scale_updated = scale * scale_candrow / scale_eqrow;
      if( num.isIntegral( scale_updated ) )
      {
         int int_scale_updated = cast_to_long( scale_updated );
         if( !matrix.getRowFlags()[candrow].test( RowFlag::kRhsInf ) )
         {
            next_constraint_id++;
            assert( rhs_row_mapping[candrow] != UNKNOWN );
            assert( rhs_row_mapping[eqrow] != UNKNOWN );
            if( int_scale_updated > 0 )
               proof_out << POL << rhs_row_mapping[eqrow] << " "
                         << abs( int_scale_updated ) << " * "
                         << rhs_row_mapping[candrow] << " +\n";
            else
               proof_out << POL << lhs_row_mapping[eqrow] << " "
                         << abs( int_scale_updated ) << " * "
                         << rhs_row_mapping[candrow] << " +\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            proof_out << DELETE_CONS << rhs_row_mapping[candrow];
            rhs_row_mapping[candrow] = next_constraint_id;
            proof_out << " ; ; begin \n\t";
            if( int_scale_updated > 0 )
               proof_out << POL << lhs_row_mapping[eqrow] << " "
                         << abs( int_scale_updated ) << " * "
                         << rhs_row_mapping[candrow] << " +\n";
            else
               proof_out << POL << rhs_row_mapping[eqrow] << " "
                         << abs( int_scale_updated ) << " * "
                         << rhs_row_mapping[candrow] << " +\n";
            proof_out << "end";
            next_constraint_id += 2;
            proof_out << "\n";
         }
         if( !matrix.getRowFlags()[candrow].test( RowFlag::kLhsInf ) )
         {
            next_constraint_id++;
            assert( lhs_row_mapping[candrow] != UNKNOWN );
            assert( lhs_row_mapping[eqrow] != UNKNOWN );
            if( int_scale_updated > 0 )
               proof_out << POL << lhs_row_mapping[eqrow] << " "
                         << abs( int_scale_updated ) << " * "
                         << lhs_row_mapping[candrow] << " +\n";
            else
               proof_out << POL << rhs_row_mapping[eqrow] << " "
                         << abs( int_scale_updated ) << " * "
                         << lhs_row_mapping[candrow] << " +\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            proof_out << DELETE_CONS << lhs_row_mapping[candrow];
            lhs_row_mapping[candrow] = next_constraint_id;
            proof_out << " ; ; begin \n\t";
            if( int_scale_updated > 0 )
               proof_out << POL << rhs_row_mapping[eqrow] << " "
                         << abs( int_scale_updated ) << " * "
                         << lhs_row_mapping[candrow] << " +\n";
            else
               proof_out << POL << lhs_row_mapping[eqrow] << " "
                         << abs( int_scale_updated ) << " * "
                         << lhs_row_mapping[candrow] << " +\n";
            proof_out << "end";
            next_constraint_id += 2;
            proof_out << "\n";
         }
      }
      else if( num.isIntegral( 1.0 / scale_updated ) )
      {
         int int_scale_updated = cast_to_long( 1.0 / scale_updated );

         if( !matrix.getRowFlags()[candrow].test( RowFlag::kRhsInf ) )
         {
            next_constraint_id++;
            assert( rhs_row_mapping[candrow] != UNKNOWN );
            assert( rhs_row_mapping[eqrow] != UNKNOWN );
            if( int_scale_updated > 0 )
               proof_out << POL << rhs_row_mapping[candrow] << " "
                         << abs( int_scale_updated ) << " * "
                         << rhs_row_mapping[eqrow] << " +\n";
            else
               proof_out << POL << rhs_row_mapping[candrow] << " "
                         << abs( int_scale_updated ) << " * "
                         << lhs_row_mapping[eqrow] << " +\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            proof_out << DELETE_CONS << rhs_row_mapping[candrow] << "";
            rhs_row_mapping[candrow] = next_constraint_id;
            proof_out << " ; ; begin \n\t";
            if( int_scale_updated > 0 )
               proof_out << POL << lhs_row_mapping[eqrow] << " "
                         << next_constraint_id  << " + "
                         << abs( int_scale_updated ) << " d \n";
            else
               proof_out << POL << rhs_row_mapping[eqrow] << " "
                         << next_constraint_id  << " + "
                         << abs( int_scale_updated ) << " d \n";
            proof_out << "end";
            next_constraint_id += 2;
            proof_out << "\n";
         }
         if( !matrix.getRowFlags()[candrow].test( RowFlag::kLhsInf ) )
         {
            next_constraint_id++;
            assert( lhs_row_mapping[candrow] != UNKNOWN );
            assert( lhs_row_mapping[eqrow] != UNKNOWN );
            if( int_scale_updated > 0 )
               proof_out << POL << lhs_row_mapping[candrow] << " "
                         << abs( int_scale_updated ) << " * "
                         << lhs_row_mapping[eqrow] << " +\n";
            else
               proof_out << POL << lhs_row_mapping[candrow] << " "
                         << abs( int_scale_updated ) << " * "
                         << rhs_row_mapping[eqrow] << " +\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            proof_out << DELETE_CONS << lhs_row_mapping[candrow];
            lhs_row_mapping[candrow] = next_constraint_id;
            proof_out << " ; ; begin \n\t";
            if( int_scale_updated > 0 )
               proof_out << POL << rhs_row_mapping[eqrow] << " "
                         << next_constraint_id  << " + "
                         << abs( int_scale_updated ) << " d \n";
            else
               proof_out << POL << lhs_row_mapping[eqrow] << " "
                         << next_constraint_id  << " + "
                         << abs( int_scale_updated ) << " d \n";

            proof_out << "end";
            next_constraint_id += 2;
            proof_out << "\n";
         }
         scale_factor[candrow] *= abs(int_scale_updated);
      }
      else
      {
         auto frac = sparsify_convert_scale_to_frac( eqrow, candrow, scale, matrix );
         assert( frac.second / frac.first == -scale );
         int frac_eqrow =
             abs( cast_to_long( frac.second * scale_candrow ) );
         int frac_candrow = abs( cast_to_long( frac.first * scale_eqrow ) );

         if( !matrix.getRowFlags()[candrow].test( RowFlag::kRhsInf ) )
         {
            next_constraint_id++;
            assert( rhs_row_mapping[candrow] != UNKNOWN );
            assert( rhs_row_mapping[eqrow] != UNKNOWN );
            if( scale > 0 )
               proof_out << POL << rhs_row_mapping[candrow] << " "
                         << frac_candrow << " * " << rhs_row_mapping[eqrow]
                         << " " << frac_eqrow << " * +\n";
            else
               proof_out << POL << rhs_row_mapping[candrow] << " "
                         << frac_candrow << " * " << lhs_row_mapping[eqrow]
                         << " " << frac_eqrow << " * +\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            proof_out << DELETE_CONS << rhs_row_mapping[candrow];
            rhs_row_mapping[candrow] = next_constraint_id;
            proof_out << " ; ; begin \n\t";
            if( scale > 0 )
               proof_out << POL << rhs_row_mapping[candrow] << " " << lhs_row_mapping[eqrow] << " " << frac_eqrow << " * + "
                         << frac_candrow << " d "  <<"\n";
            else
               proof_out << POL << rhs_row_mapping[candrow] << " " << rhs_row_mapping[eqrow] << " " << frac_eqrow << " * + "
                         << frac_candrow << " d "  <<"\n";
            proof_out << "end";
            next_constraint_id += 2;
            proof_out << "\n";
         }
         if( !matrix.getRowFlags()[candrow].test( RowFlag::kLhsInf ) )
         {
            next_constraint_id++;
            assert( lhs_row_mapping[candrow] != UNKNOWN );
            assert( lhs_row_mapping[eqrow] != UNKNOWN );
            if( scale > 0 )
               proof_out << POL << lhs_row_mapping[candrow] << " "
                         << frac_candrow << " * " << lhs_row_mapping[eqrow]
                         << " " << frac_eqrow << " * +\n";
            else
               proof_out << POL << lhs_row_mapping[candrow] << " "
                         << frac_candrow << " * " << rhs_row_mapping[eqrow]
                         << " " << frac_eqrow << " * +\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            proof_out << DELETE_CONS << lhs_row_mapping[candrow];
            lhs_row_mapping[candrow] = next_constraint_id;
            proof_out << " ; ; begin \n\t";
            if( scale > 0 )
               proof_out << POL << lhs_row_mapping[candrow] << " " << rhs_row_mapping[eqrow] << " " << frac_eqrow << " * + "
                         << frac_candrow << " d "  <<"\n";
            else
               proof_out << POL << lhs_row_mapping[candrow] << " " << lhs_row_mapping[eqrow] << " " << frac_eqrow << " * + "
                         << frac_candrow << " d "  <<"\n";
            proof_out << "end";
            next_constraint_id += 2;
            proof_out << "\n";
         }
         scale_factor[candrow] *= abs(frac_candrow);
      }
   }

   void
   substitute( int col, const SparseVectorView<REAL>& equality, REAL offset, REAL old_obj_coeff,
               const Problem<REAL>& currentProblem, const Vec<String>& names,
               const Vec<int>& var_mapping ) override {
      assert( num.isIntegral( offset ) );
      const REAL* values = equality.getValues();
      const int* indices = equality.getIndices();
      assert( equality.getLength() == 2 );
      assert( num.isIntegral( values[0] ) && num.isIntegral( values[1] ) );
      assert( cast_to_long( values[0] ) != 0 );
      assert( cast_to_long( values[1] ) != 0 );
      REAL substitute_factor = indices[0] == col ? values[0] : values[1];

      next_constraint_id++;
      int orig_index_0 = var_mapping[indices[0]];
      int orig_index_1 = var_mapping[indices[1]];

      int first_constraint_id = next_constraint_id;
#ifdef VERIPB_DEBUG
      proof_out << COMMENT << "postsolve stack : row id " << next_constraint_id << "\n";
#endif
      proof_out << RUP;

      int lhs = cast_to_long( offset );
      proof_out << abs( cast_to_long( values[0] ) ) << " ";
      if( values[0] < 0 )
      {
         proof_out << NEGATED;
         lhs += abs( cast_to_long( values[0] ) );
      }
      proof_out << names[orig_index_0] << " +"
                << abs( cast_to_long( values[1] ) ) << " ";
      if( values[1] < 0 )
      {
         proof_out << NEGATED;
         lhs += abs( cast_to_long( values[1] ) );
      }
      proof_out << names[orig_index_1] << " >= " << lhs << ";\n";
      int lhs_id = next_constraint_id;
      proof_out << MOVE_LAST_CONS_TO_CORE;

      next_constraint_id++;
      int second_constraint_id = next_constraint_id;

#ifdef VERIPB_DEBUG
      proof_out << COMMENT << "postsolve stack : row id " << next_constraint_id << "\n";
#endif
      proof_out << RUP;
      int rhs = -cast_to_long( offset );
      proof_out << abs( cast_to_long( values[0] ) ) << " ";
      if( values[0] > 0 )
      {
         proof_out << NEGATED;
         rhs += abs( cast_to_long( values[0] ) );
      }
      proof_out << names[orig_index_0] << " +"
                << abs( cast_to_long( values[1] ) ) << " ";
      if( values[1] > 0 )
      {
         proof_out << NEGATED;
         rhs += abs( cast_to_long( values[1] ) );
      }
      proof_out << names[orig_index_1] << " >= " << rhs << ";\n";

      proof_out << MOVE_LAST_CONS_TO_CORE;

      substitute( col, substitute_factor, lhs_id, next_constraint_id,
                  currentProblem );
         apply_substitution_to_objective(col, equality, offset);
         if(old_obj_coeff != 0)
         {
            proof_out << OBJECTIVE_DIFF ;
            for( int i=0 ; i < 2; i++)
               if(indices[i] == col)
                  proof_out << cast_to_long( -old_obj_coeff ) << " " << names[var_mapping[indices[i]]] << " ";
               else
                  proof_out << cast_to_long(-old_obj_coeff * values[0]/values[1]) << " " << names[var_mapping[indices[i]]] << " ";
            proof_out << cast_to_long(offset * old_obj_coeff * values[0]/values[1]) << ";";
            if ( abs(old_obj_coeff) != 1 )
            {
               proof_out << " begin\n\tproofgoal #1\n\t\t" << POL;
               if(old_obj_coeff/ substitute_factor < 0 )
                  proof_out << first_constraint_id << " " << cast_to_long( abs( old_obj_coeff ) ) << " * " << " -1 " << cast_to_long( abs( substitute_factor ) ) << " * +";
               else
                  proof_out << second_constraint_id << " " << cast_to_long( abs( old_obj_coeff ) ) << " * " << " -1 " << cast_to_long( abs( substitute_factor ) ) << " * +";
               proof_out << "\t\nend -1\n\tproofgoal #2\n\t\t" << POL;
               if(old_obj_coeff/ substitute_factor > 0 )
                  proof_out << first_constraint_id << " " << cast_to_long( abs( old_obj_coeff ) ) << " * " << " -1 " << cast_to_long( abs( substitute_factor ) ) << " * +";
               else
                  proof_out << second_constraint_id << " " << cast_to_long( abs( old_obj_coeff ) ) << " * " << " -1 " << cast_to_long( abs( substitute_factor ) ) << " * +";
               proof_out << "\t\nend -1\nend";
               next_constraint_id += 4;
            }
            proof_out << "\n";
         }

         proof_out << DELETE_CONS << first_constraint_id << " ; ";
         int index = indices[0] == col ? 0 : 1;
         const auto& name = names[var_mapping[indices[index]]];
         int value = (values[index] > 0) ? 1 : 0;
         proof_out << name << " -> " << value;
         proof_out << "\n";

         proof_out << DELETE_CONS << second_constraint_id << " ; ";
         value = (values[index] > 0) ? 0 : 1;
         proof_out << name << " -> " << value;
         proof_out << "\n";
   }

   void
   substitute_col_singleton_implied( int col, int row, REAL old_obj_coeff, const Problem<REAL>& currentProblem, const Vec<int>& var_mapping  ) override
   {
      const ConstraintMatrix<REAL>& matrix =
          currentProblem.getConstraintMatrix();
      auto col_vec = matrix.getColumnCoefficients( col );
      auto row_data = matrix.getRowCoefficients( row );
      REAL substitute_factor = get_coeff_in_col_vec(row, col_vec);

      const String name = currentProblem.getVariableNames()[var_mapping[col]];
      assert(col_vec.getLength() == 1);
      apply_substitution_to_objective(col, row_data, matrix.getLeftHandSides()[row]);
      if( old_obj_coeff != 0)
      {
         proof_out << OBJECTIVE_DIFF << cast_to_cpp( -old_obj_coeff ) << " " << name << " ";
         REAL factor = old_obj_coeff / substitute_factor;
         REAL offset = currentProblem.getConstraintMatrix().getRightHandSides()[row];
         for(int i=0; i<row_data.getLength(); i++)
         {
            int index = row_data.getIndices()[i];
            if( index == col || fixed_variable[index]  == -1 )
               continue;
            if(fixed_variable[index]  == 1)
            {
               offset -= row_data.getValues()[i];
               continue;
            }
            proof_out  << cast_to_cpp( -factor * row_data.getValues()[i] ) << " " << currentProblem.getVariableNames()[var_mapping[index]] << " ";
         }
         proof_out << cast_to_cpp(offset * factor) << ";";

         if( abs(old_obj_coeff) != 1)
         {
            proof_out << " begin\n\tproofgoal #1\n\t\t" << POL;
            if(old_obj_coeff/ substitute_factor < 0 )
               proof_out << lhs_row_mapping[row] << " " << cast_to_cpp( abs( old_obj_coeff ) ) << " * " << " -1 " << cast_to_cpp( abs( substitute_factor ) ) << " * +";
            else
               proof_out << rhs_row_mapping[row] << " " << cast_to_cpp( abs( old_obj_coeff ) ) << " * " << " -1 " << cast_to_cpp( abs( substitute_factor ) ) << " * +";
            proof_out << "\nend -1\n\tproofgoal #2\n\t\t" << POL;
            if(old_obj_coeff/ substitute_factor > 0 )
               proof_out << lhs_row_mapping[row] << " " << cast_to_cpp( abs( old_obj_coeff ) ) << " * " << " -1 " << cast_to_cpp( abs( substitute_factor ) ) << " * +";
            else
               proof_out << rhs_row_mapping[row] << " " << cast_to_cpp( abs( old_obj_coeff ) ) << " * " << " -1 " << cast_to_cpp( abs( substitute_factor ) ) << " * +";
            proof_out << "\nend -1\nend";
            next_constraint_id += 4;
         }
         proof_out << "\n";
      }
      proof_out << DELETE_CONS << lhs_row_mapping[row];
      if( substitute_factor > 0)
         proof_out << " ; " << name << " -> 1";
      else
         proof_out << " ; " << name << " -> 0";
      proof_out << "\n";
      proof_out << DELETE_CONS << rhs_row_mapping[row];
      if( substitute_factor < 0)
         proof_out << " ; " << name << " -> 1";
      else
         proof_out << " ; " << name << " -> 0";
      proof_out << "\n";
      skip_deleting_rhs_set = true;
      skip_deleting_lhs_set = true;
      skip_deleting_rhs_constraint_id = rhs_row_mapping[row];
      skip_deleting_lhs_constraint_id = lhs_row_mapping[row];
   };

   void
   substitute( int col, int substituted_row, REAL old_obj_coeff, const Problem<REAL>& currentProblem, const Vec<int>& var_mapping, ArgumentType argument  )  override {
      const ConstraintMatrix<REAL>& matrix =
          currentProblem.getConstraintMatrix();
      auto col_vec = matrix.getColumnCoefficients( col );
      auto row_data = matrix.getRowCoefficients( substituted_row );

      REAL substitute_factor = get_coeff_in_col_vec( substituted_row, col_vec );
      assert(substitute_factor != 0);
      const String name = currentProblem.getVariableNames()[var_mapping[col]];
      int implied_constraint_lhs = -1;
      int implied_constraint_rhs = -1;
      if( row_implying_lb != UNKNOWN || row_implying_ub != UNKNOWN)
      {
         if( substitute_factor > 0)
         {
            proof_out << POL << lhs_row_mapping[substituted_row] << " " << NEGATED << name << " " << abs( cast_to_long( substitute_factor )) << " * +\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            proof_out << POL << rhs_row_mapping[substituted_row] << " " << name << " " << abs( cast_to_long( substitute_factor )) << " * +\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            implied_constraint_lhs = next_constraint_id + 1;
            implied_constraint_rhs = next_constraint_id + 2;
         }
         else
         {
            proof_out << POL << rhs_row_mapping[substituted_row] << " " << NEGATED << name << " " << abs( cast_to_long( substitute_factor )) << " * +\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            proof_out << POL << lhs_row_mapping[substituted_row] << " " << name << " " << abs( cast_to_long( substitute_factor )) << " * +\n";
            proof_out << MOVE_LAST_CONS_TO_CORE;
            implied_constraint_rhs = next_constraint_id + 1;
            implied_constraint_lhs = next_constraint_id + 2;
         }
         next_constraint_id++;
         next_constraint_id++;
      }
      if( col_vec.getLength() != 1)
      {
         substitute( col, substitute_factor, lhs_row_mapping[substituted_row],
                     rhs_row_mapping[substituted_row], currentProblem,
                     substituted_row );
      }
      else if (argument != ArgumentType::kAggregation)
      {

         skip_deleting_lhs_constraint_id = lhs_row_mapping[substituted_row];
         skip_deleting_rhs_constraint_id = rhs_row_mapping[substituted_row];
         skip_deleting_rhs_set = true;
         skip_deleting_lhs_set = true;
      }
      assert( !matrix.getRowFlags()[substituted_row].test( RowFlag::kRhsInf ) );
      assert( !matrix.getRowFlags()[substituted_row].test( RowFlag::kLhsInf ) );
         assert(matrix.getLeftHandSides()[substituted_row] == matrix.getRightHandSides()[substituted_row]);
         apply_substitution_to_objective(col, row_data, matrix.getLeftHandSides()[substituted_row]);
         if( old_obj_coeff != 0)
         {
            proof_out << OBJECTIVE_DIFF << cast_to_cpp( -old_obj_coeff ) << " " << name << " ";
            REAL factor = old_obj_coeff / substitute_factor;
            REAL offset = currentProblem.getConstraintMatrix().getRightHandSides()[substituted_row];
            for( int i = 0; i < row_data.getLength(); i++ )
            {
               int index = row_data.getIndices()[i];
               if( index == col || fixed_variable[index]  == -1  )
                  continue;
               if(fixed_variable[index]  == 1)
               {
                  offset -= row_data.getValues()[i];
                  continue;
               }
               proof_out  << cast_to_cpp(( -factor ) * row_data.getValues()[i] ) << " " << currentProblem.getVariableNames()[var_mapping[index]] << " ";
            }
            proof_out << cast_to_cpp( offset * factor) << ";";
            if( abs(old_obj_coeff) != 1)
            {
               proof_out << " begin\n\tproofgoal #1\n\t\t" << POL;
               if(old_obj_coeff/ substitute_factor < 0 )
                  proof_out << lhs_row_mapping[substituted_row] << " " << cast_to_cpp( abs( old_obj_coeff ) ) << " * " << " -1 " << cast_to_cpp( abs( substitute_factor ) ) << " * +";
               else
                  proof_out << rhs_row_mapping[substituted_row] << " " << cast_to_cpp( abs( old_obj_coeff ) ) << " * " << " -1 " << cast_to_cpp( abs( substitute_factor ) ) << " * +";
               proof_out << "\nend -1\n\tproofgoal #2\n\t\t" << POL;
               if(old_obj_coeff/ substitute_factor > 0 )
                  proof_out << lhs_row_mapping[substituted_row] << " " << cast_to_cpp( abs( old_obj_coeff ) ) << " * " << " -1 " << cast_to_cpp( abs( substitute_factor ) ) << " * +";
               else
                  proof_out << rhs_row_mapping[substituted_row] << " " << cast_to_cpp( abs( old_obj_coeff ) ) << " * " << " -1 " << cast_to_cpp( abs( substitute_factor ) ) << " * +";
               proof_out << "\nend -1\nend";
               next_constraint_id += 4;
            }
            proof_out << "\n";

         }
         if (argument == ArgumentType::kAggregation)
            return;
#ifdef VERIPB_DEBUG
         proof_out << COMMENT << "postsolve stack : row id "
                   << lhs_row_mapping[substituted_row] << "\n";
#endif
         proof_out << DELETE_CONS << rhs_row_mapping[substituted_row];
         if( substitute_factor > 0)
            proof_out << " ; " << name << " -> 0";
         else
            proof_out << " ; " << name << " -> 1";
         if( row_implying_lb != UNKNOWN || row_implying_ub != UNKNOWN)
         {
            proof_out << " ; begin\n\t" << POL << implied_constraint_lhs << " " ;
                if( substitute_factor < 0)
               proof_out << NEGATED ;
            proof_out << name << " " << abs( cast_to_cpp( substitute_factor )) << " * +\nend";
            next_constraint_id += 2;
         }
         proof_out << "\n";

#ifdef VERIPB_DEBUG
         proof_out << COMMENT << "postsolve stack : row id "
                << rhs_row_mapping[substituted_row] << "\n";
#endif
         proof_out << DELETE_CONS << lhs_row_mapping[substituted_row];
         if( substitute_factor < 0)
            proof_out << " ; " <<  name << " -> 0";
         else
            proof_out << " ; " << name << " -> 1";

         if( row_implying_lb != UNKNOWN || row_implying_ub != UNKNOWN)
         {
            proof_out << " ; begin\n\t" << POL << implied_constraint_rhs << " " ;
            if( substitute_factor > 0)
               proof_out << NEGATED ;
            proof_out << name << " " << abs( cast_to_cpp( substitute_factor )) << " * +\nend";
            next_constraint_id += 2;
         }
         proof_out << "\n";

         if( row_implying_lb != UNKNOWN || row_implying_ub != UNKNOWN)
         {
            /**
             * lb implied externally + coeff > 0 -> proof rhs
             * ub implied externally + coeff > 0 -> proof lhs
             * lb implied externally + coeff < 0 -> proof lhs
             * ub implied externally + coeff < 0 -> proof rhs
             */
            if( row_implying_lb != UNKNOWN && substitute_factor > 0)
            {
               REAL coeff_lb = get_coeff_in_col_vec( row_implying_lb, col_vec );
               int contradiction = coeff_lb > 0 ? lhs_row_mapping[row_implying_lb]: rhs_row_mapping[row_implying_lb];
               assert(contradiction != UNKNOWN);
               proof_out << DELETE_CONS << implied_constraint_rhs << " ; ; begin\n\t" << POL << contradiction
                         << " -1 +\nend\n";
               next_constraint_id += 2;
            }
            else if ( row_implying_ub != UNKNOWN && substitute_factor < 0)
            {
               REAL coeff_ub = get_coeff_in_col_vec( row_implying_ub, col_vec );
               int contradiction = coeff_ub > 0 ? rhs_row_mapping[row_implying_ub]: lhs_row_mapping[row_implying_ub];
               assert(contradiction != UNKNOWN);
               proof_out << DELETE_CONS << implied_constraint_rhs << " ; ; begin\n\t" << POL << contradiction << " -1 +\nend\n";
               next_constraint_id += 2;
            }
            else
               proof_out << DELETE_CONS << implied_constraint_rhs << "\n";

            if( row_implying_ub != UNKNOWN && substitute_factor > 0)
            {
               REAL coeff_ub = get_coeff_in_col_vec( row_implying_ub, col_vec );
               int contradiction = coeff_ub > 0 ? rhs_row_mapping[row_implying_ub]: lhs_row_mapping[row_implying_ub];
               assert(contradiction != UNKNOWN);
               // assert( (get_coeff_in_col_vec( row_implying_ub, col_vec ) >0  && rhs_row_mapping[row_implying_ub] != UNKNOWN)
               //         || (lhs_row_mapping[row_implying_ub] != UNKNOWN));
               proof_out << DELETE_CONS << implied_constraint_lhs << " ; ; begin\n\t" << POL << contradiction << " -1 +\nend\n";
               next_constraint_id += 2;
            }
            else if ( row_implying_lb != UNKNOWN && substitute_factor < 0)
            {
               REAL coeff_lb = get_coeff_in_col_vec( row_implying_lb, col_vec );
               int contradiction = coeff_lb > 0 ? lhs_row_mapping[row_implying_lb]: rhs_row_mapping[row_implying_lb];
               assert(contradiction != UNKNOWN);
               // assert( get_coeff_in_col_vec( row_implying_lb, col_vec ) < 0  && (lhs_row_mapping[row_implying_ub] != UNKNOWN
               //         || rhs_row_mapping[row_implying_lb] != UNKNOWN));
               proof_out << DELETE_CONS << implied_constraint_lhs << " ; ; begin\n\t" << POL << contradiction << " -1 +\nend\n";
               next_constraint_id += 2;
            }
            else
               proof_out << DELETE_CONS << implied_constraint_lhs << "\n";
         }

   }

   void
   mark_row_redundant( int row, const Problem<REAL>& currentProblem, ArgumentType argument = ArgumentType::kPrimal ) override
   {
      if(status == -2)
         return;
      // logged by extend_clique()
      if( argument == ArgumentType::kClique )
         return;
      assert( lhs_row_mapping[row] != UNKNOWN ||
              rhs_row_mapping[row] != UNKNOWN );
      if( lhs_row_mapping[row] != UNKNOWN )
      {
         if(skip_deleting_lhs_set && lhs_row_mapping[row] == skip_deleting_lhs_constraint_id ) {
            skip_deleting_lhs_constraint_id = UNKNOWN_SKIP_DELETING;
            skip_deleting_lhs_set = false;
         }
         else if( skip_deleting_rhs_set && lhs_row_mapping[row] == -skip_deleting_rhs_constraint_id ) {
            skip_deleting_rhs_set = false;
            skip_deleting_rhs_constraint_id = UNKNOWN_SKIP_DELETING;
         }
         else
         {
            proof_out << DELETE_CONS << lhs_row_mapping[row];
            if(argument == ArgumentType::kRedundant)
            {
               assert(parallel_remaining_row != UNKNOWN);
               int coeff_remaining =
                   cast_to_long(
                       currentProblem.getConstraintMatrix()
                           .getRowCoefficients( parallel_remaining_row )
                           .getValues()[0] ) * scale_factor[parallel_remaining_row];
               int coeff =
                   cast_to_long( currentProblem.getConstraintMatrix()
                                         .getRowCoefficients( row )
                                         .getValues()[0] ) * scale_factor[row];
               if(abs(coeff/coeff_remaining) != 1)
               {
                  int use_row_to_proof =lhs_row_mapping[parallel_remaining_row];
                  if( coeff * 1.0 / coeff_remaining < 0 )
                     use_row_to_proof = rhs_row_mapping[parallel_remaining_row];
                  proof_out << " ; ; begin\n\t" << POL << use_row_to_proof
                            << " " << abs( coeff ) << " * -1 "
                            << abs( coeff_remaining ) << " * +\nend -1";
                  next_constraint_id += 2;
               }
            }
            proof_out << "\n";
         }
         lhs_row_mapping[row] = UNKNOWN;
      }
      if( rhs_row_mapping[row] != UNKNOWN )
      {
         if( skip_deleting_lhs_set &&  rhs_row_mapping[row] == -skip_deleting_lhs_constraint_id ) {
            skip_deleting_lhs_set = false;
            skip_deleting_lhs_constraint_id = UNKNOWN_SKIP_DELETING;
         }
         else if( skip_deleting_rhs_set && rhs_row_mapping[row] == skip_deleting_rhs_constraint_id ) {
            skip_deleting_rhs_set = false;
            skip_deleting_rhs_constraint_id = UNKNOWN_SKIP_DELETING;
         }
         else
         {
            proof_out << DELETE_CONS << rhs_row_mapping[row];
            if( argument == ArgumentType::kRedundant )
            {
               assert( parallel_remaining_row != UNKNOWN );
               int coeff_remaining =
                   cast_to_long(
                       currentProblem.getConstraintMatrix()
                           .getRowCoefficients( parallel_remaining_row )
                           .getValues()[0] )* scale_factor[parallel_remaining_row];
               int coeff =
                   cast_to_long( currentProblem.getConstraintMatrix()
                                         .getRowCoefficients( row )
                                         .getValues()[0] )
                        * scale_factor[row];
               if(abs(coeff/coeff_remaining) != 1)
               {
                  int use_row_to_proof =rhs_row_mapping[parallel_remaining_row];
                  if( coeff *1.0/ coeff_remaining < 0 )
                     use_row_to_proof = lhs_row_mapping[parallel_remaining_row];
                  proof_out << " ; ; begin\n\t" << POL << use_row_to_proof
                            << " " << abs( coeff ) << " * -1 "
                            << abs( coeff_remaining ) << " * +\nend -1";
                  next_constraint_id+=2;
               }
            }
            proof_out << "\n";
         }
         rhs_row_mapping[row] = UNKNOWN;
      }
   }

   void
   log_solution( const Solution<REAL>& orig_solution, const Vec<String>& names, REAL origobj ) override
   {
      if( is_optimization_problem )
         proof_out << "o";
      else
         proof_out << "sol";
      next_constraint_id++;
      for( unsigned int i = 0; i < orig_solution.primal.size(); i++ )
      {
         assert( orig_solution.primal[i] == 0 || orig_solution.primal[i] == 1 );
         proof_out << " ";
         if( orig_solution.primal[i] == 0 )
            proof_out << NEGATED;
         proof_out << names[i];
      }
      next_constraint_id++;
      proof_out << "\n";
      status = 1;
      end_proof((int)origobj);
   };

   void
   setInfeasibleCause(int col) override
   {
      cause = col;
   }

   /// derives 0 >= k (k > 0) from two contradicting parallel rows.
   /// The derivation is computed here (and written in infeasible()) since
   /// row indices, scale factors and constraint ids are consistent now.
   void
   setInfeasibleCauseParallelRows( int row1, int row2,
                                   const Problem<REAL>& problem ) override
   {
      cause_parallel_rows = { row1, row2 };
      infeasible_pol.clear();

      const auto& matrix = problem.getConstraintMatrix();
      const auto& rflags = matrix.getRowFlags();
      const auto& lhs = matrix.getLeftHandSides();
      const auto& rhs = matrix.getRightHandSides();

      // first coefficient of the rows as they appear in the proof
      REAL a0 = matrix.getRowCoefficients( row1 ).getValues()[0] *
                scale_factor[row1];
      REAL b0 = matrix.getRowCoefficients( row2 ).getValues()[0] *
                scale_factor[row2];
      assert( num.isIntegral( a0 ) && num.isIntegral( b0 ) );

      // a side of a row in the form  sign * c * x >= val
      struct Side
      {
         int id;
         int sign;
         REAL val;
      };
      auto get_sides = [&]( int row, const REAL& c0 ) {
         Vec<Side> sides;
         if( !rflags[row].test( RowFlag::kLhsInf ) &&
             lhs_row_mapping[row] != UNKNOWN )
            sides.push_back( { lhs_row_mapping[row], c0 > 0 ? 1 : -1,
                               lhs[row] * scale_factor[row] } );
         if( !rflags[row].test( RowFlag::kRhsInf ) &&
             rhs_row_mapping[row] != UNKNOWN )
            sides.push_back( { rhs_row_mapping[row], c0 > 0 ? -1 : 1,
                               -rhs[row] * scale_factor[row] } );
         return sides;
      };

      // multiplying the side of row1 with |b0| and the side of row2 with
      // |a0| cancels all variables if the first coefficients have opposite
      // signs; the result is 0 >= mult1 * val1 + mult2 * val2
      REAL mult1 = abs( b0 );
      REAL mult2 = abs( a0 );
      bool found = false;
      Side best1{ UNKNOWN, 0, 0 };
      Side best2{ UNKNOWN, 0, 0 };
      REAL best_rhs = 0;
      for( const Side& s1 : get_sides( row1, a0 ) )
         for( const Side& s2 : get_sides( row2, b0 ) )
         {
            if( s1.sign == s2.sign )
               continue;
            REAL derived_rhs = mult1 * s1.val + mult2 * s2.val;
            if( derived_rhs > 0 && ( !found || derived_rhs > best_rhs ) )
            {
               found = true;
               best1 = s1;
               best2 = s2;
               best_rhs = derived_rhs;
            }
         }

      if( !found )
      {
         proof_out << COMMENT << "parallel rows " << row1 << " and " << row2
                   << " do not yield a contradiction\n";
         return;
      }

      infeasible_pol = fmt::format(
          "{}{} {} * {} {} * +\n", POL, best1.id,
          cast_to_cpp( mult1 ).str(), best2.id, cast_to_cpp( mult2 ).str() );
   }

   void
   infeasible( ) override
   {
      if( status == -2)
         return;
      next_constraint_id++;
      proof_out << "u >= 1 ;\n";
      status = -1;
      end_proof();
   };

   void
   infeasible( const Vec<int>& colmapping, const Vec<String>& names ) override
   {
      if( status == -2)
         return;
      if(cause != -1)
      {
         next_constraint_id++;
         proof_out << RUP << "1 " << names[colmapping[cause]] << " >= 1 ;\n";
      }
      if( !infeasible_pol.empty() )
      {
         next_constraint_id++;
         proof_out << infeasible_pol;
      }
      next_constraint_id++;
      proof_out << "u >= 1 ;\n";
      status = -1;
      end_proof();
   };

   void
   end_proof( ) override
   {
      end_proof( 0 ) ;
   }



   void
   symmetries( const SymmetryStorage& symmetries, const Vec<String>& names,
               const Vec<int>& var_mapping ) override
   {
      if( symmetries.symmetries.empty() )
         return;
#ifdef VERIPB_DEBUG
      proof_out << COMMENT << "symmetries: \n";
#endif
      for(Symmetry symmetry: symmetries.symmetries)
      {
         const auto& name_dominating = names[var_mapping[symmetry.getDominatingCol()]];
         const auto& name_dominated = names[var_mapping[symmetry.getDominatedCol()]];
         switch( symmetry.getSymmetryType() )
         {
         case SymmetryType::kXgeY:
            proof_out << RED << "1 " << name_dominating << " +1 " << NEGATED
                      << name_dominated << " >= 1 ; " << name_dominating << " -> "
                      << name_dominated << " " << name_dominated << " -> "
                      << name_dominating << "\n";
            break;
         case SymmetryType::kXplusYge1:
            proof_out << RED << "1 " << name_dominating << " +1 "
                      << name_dominated << " >= 1 ; " << name_dominating << " -> ~"
                      << name_dominated << " " << name_dominated << " -> ~"
                      << name_dominating << "\n";
            break;
         default:
            assert(false);
         }

      }
   };

   void
   compress( const Vec<int>& rowmapping, const Vec<int>& colmapping,
             bool full = false ) override
   {
      flush();
#if PAPILO_HAS_TBB
      tbb::parallel_invoke(
          [this, &rowmapping, full]()
          {
             compress_vector( rowmapping, lhs_row_mapping );
             if( full )
                lhs_row_mapping.shrink_to_fit();
          },
          [this, &rowmapping, full]()
          {
             compress_vector( rowmapping, scale_factor );
             if( full )
                scale_factor.shrink_to_fit();
          },
          [this, &colmapping, full]()
          {
             compress_vector( colmapping, fixed_variable );
             if( full )
                fixed_variable.shrink_to_fit();
          },
          [this, &colmapping, full]()
          {
             compress_vector( colmapping, stored_objective.coefficients );
             if( full )
                stored_objective.coefficients.shrink_to_fit();
          },
          [this, &rowmapping, full]()
          {
             compress_vector( rowmapping, rhs_row_mapping );
             if( full )
                rhs_row_mapping.shrink_to_fit();
          } );
#else
      compress_vector( rowmapping, lhs_row_mapping );
      compress_vector( rowmapping, rhs_row_mapping );
      compress_vector( rowmapping, scale_factor );
      compress_vector( colmapping, stored_objective.coefficients );
      if( full )
      {
         rhs_row_mapping.shrink_to_fit();
         lhs_row_mapping.shrink_to_fit();
         scale_factor.shrink_to_fit();
         stored_objective.coefficients.shrink_to_fit();
      }
#endif
   }

   void
   log_forcing_row ( int row ) override {
      row_forcing_propagation = row;
   }


 private:
   /// the negation of the literal of a column in a clique row
   String
   negated_clique_literal( int col, const REAL& value, bool is_rhs,
                           const Problem<REAL>& problem,
                           const Vec<int>& var_mapping ) const
   {
      const String& name = problem.getVariableNames()[var_mapping[col]];
      return ( value > 0 ) == is_rhs ? NEGATED + name : name;
   }

   struct CliqueWeights
   {
      long second_smallest;
      long largest;
   };

   /// absolute values of the coefficients of a clique row in the proof
   CliqueWeights
   clique_weights( int row, const Problem<REAL>& problem )
   {
      const auto data = problem.getConstraintMatrix().getRowCoefficients( row );
      assert( data.getLength() >= 2 );
      long smallest = std::numeric_limits<long>::max();
      CliqueWeights weights{ smallest, 0 };
      for( int i = 0; i < data.getLength(); ++i )
      {
         const long weight = cast_to_long( REAL( abs( data.getValues()[i] ) ) *
                                           scale_factor[row] );
         weights.largest = std::max( weights.largest, weight );
         if( weight < smallest )
         {
            weights.second_smallest = smallest;
            smallest = weight;
         }
         else if( weight < weights.second_smallest )
            weights.second_smallest = weight;
      }
      return weights;
   }

   /// deletes the constraint id of a clique row that is contained in the
   /// clique given by the constraint clique_id with coefficients one. No weight
   /// of the clique row exceeds its side, hence the largest one as multiplier
   /// gives a contradiction to the negation
   void
   delete_contained_clique( int row, int id, int clique_id,
                            const Problem<REAL>& problem )
   {
      assert( id != UNKNOWN );
      const long multiplier = clique_weights( row, problem ).largest;
      proof_out << DELETE_CONS << id << " ; ; begin\n\t" << POL << clique_id;
      if( multiplier != 1 )
         proof_out << " " << multiplier << " *";
      proof_out << " -1 +\nend -1\n";
      next_constraint_id += 2;
   }

   /// deletes the constraint id of a clique row by showing that each literal
   /// is zero if two of them are one; each pair of literals must conflict by
   /// unit propagation
   void
   delete_clique_by_propagation( int row, int id, bool is_rhs,
                                 const Problem<REAL>& problem,
                                 const Vec<int>& var_mapping )
   {
      assert( id != UNKNOWN );
      const auto data = problem.getConstraintMatrix().getRowCoefficients( row );
      proof_out << DELETE_CONS << id << " ; ; begin\n";
      for( int i = 0; i < data.getLength(); ++i )
         proof_out << "\t" << RUP << "1 "
                   << negated_clique_literal( data.getIndices()[i],
                                              data.getValues()[i], is_rhs,
                                              problem, var_mapping )
                   << " >= 1 ;\n";
      proof_out << "\t" << RUP << ">= 1 ;\nend -1\n";
      // the negated constraint and the steps of the subproof
      next_constraint_id += data.getLength() + 2;
   }

   PAPILO_NO_EXPORT
   REAL
   get_coeff_in_col_vec( int substituted_row,
                       const SparseVectorView<REAL>& col_vec )
   {
      for( int i = 0; i < col_vec.getLength(); i++ )
         if( col_vec.getIndices()[i] == substituted_row )
            return col_vec.getValues()[i] * scale_factor[substituted_row];
      assert(false);
      return 0;
   };

   PAPILO_NO_EXPORT
   void
   end_proof( int obj )
   {
      if( status == -2)
         return;
      if (status == -1 || status == 1 )
         proof_out << OUTPUT << NONE << " \n";
      else if (is_optimization_problem)
         proof_out << OUTPUT << EQUIOPTIMAL << " \n";
      else
         proof_out << OUTPUT << EQUISATISFIABLE << " \n";
      proof_out << CONCLUSION;
      if(is_optimization_problem)
      {
         if( status > 0 )
            proof_out << "BOUNDS " << obj << " " << obj;
         else if( status < 0 )
            proof_out << " BOUNDS INF INF";
         else
            proof_out << NONE;
      }
      else
      {
         if( status > 0 )
            proof_out << "SAT";
         else if( status < 0 )
            proof_out << "UNSAT";
         else
            proof_out << NONE;
      }
      proof_out << "\n";
      proof_out << "end pseudo-Boolean proof\n";
      status = -2;
   };

   
   PAPILO_NO_EXPORT
   void
   apply_substitution_to_objective(int sub_col, const SparseVectorView<REAL>& equality, REAL rhs)
   {
      if(stored_objective.coefficients[sub_col] == 0 )
         return;
      REAL factor = 0;
      const REAL* values = equality.getValues();
      const int* indices = equality.getIndices();
      for(int i=0; i<equality.getLength(); i++)
         if( indices[i] == sub_col)
         {
            factor = stored_objective.coefficients[sub_col]/ values[i];
            break;
         }
      for(int i=0; i<equality.getLength(); i++)
      {
         if( indices[i] == sub_col || fixed_variable[indices[i]]  == -1)
            continue;
         if( fixed_variable[indices[i]]  == 1 )
         {
            stored_objective.offset -= factor * values[i];
            continue;
         }
         stored_objective.coefficients[indices[i]] -= factor * values[i];
      }
      stored_objective.offset += rhs * factor ;
      stored_objective.coefficients[sub_col] = 0;
   }




   PAPILO_NO_EXPORT
   long
   cast_to_long( const REAL& x )
   {
      return (long) floor( REAL( x + REAL( 0.5 ) ) );
   }

   cpp_int cast_to_cpp(const REAL& x)
   {
      return x >= 0
          ? cpp_int(x + 0.5)
          : cpp_int(x - 0.5);
   }


   void
   substitute( int col, REAL substitute_factor, int lhs_id, int rhs_id,
               const Problem<REAL>& currentProblem, int skip_row_id = UNKNOWN )
   {
      const ConstraintMatrix<REAL>& matrix =
          currentProblem.getConstraintMatrix();
      auto col_vec = matrix.getColumnCoefficients( col );

      for( int i = 0; i < col_vec.getLength(); i++ )
      {
         int row = col_vec.getIndices()[i];
         if( row == skip_row_id )
            continue;
         if( matrix.getRowFlags()[row].test( RowFlag::kRedundant ) )
         {
            assert( rhs_row_mapping[row] == UNKNOWN );
            assert( lhs_row_mapping[row] == UNKNOWN );
            continue;
         }
         REAL factor = col_vec.getValues()[i] * abs(scale_factor[row]);
         if( num.isIntegral( factor / substitute_factor ) )
         {
            cpp_int val = cast_to_cpp( factor / substitute_factor );
            if( !matrix.getRowFlags()[row].test( RowFlag::kRhsInf ) )
            {
               next_constraint_id++;
               assert( rhs_row_mapping[row] != UNKNOWN );
               if( substitute_factor * factor > 0 )
                  proof_out << POL << lhs_id << " " << val << " * "
                            << rhs_row_mapping[row] << " +\n";
               else
                  proof_out << POL << rhs_id << " " << abs( val ) << " * "
                            << rhs_row_mapping[row] << " +\n";
               proof_out << MOVE_LAST_CONS_TO_CORE;
               proof_out << DELETE_CONS << rhs_row_mapping[row];
               rhs_row_mapping[row] = next_constraint_id;
               proof_out << " ; ; begin \n\t";
               if( substitute_factor * factor > 0 )
                  proof_out << POL << " " << rhs_row_mapping[row] << " " << rhs_id <<  " " << abs( val ) << " * + \n";
               else
                  proof_out << POL << " " << rhs_row_mapping[row] << " " << lhs_id << " " << abs( val ) << " * + \n";

               proof_out << "end";
               next_constraint_id += 2;
               proof_out << "\n";
            }
            if( !matrix.getRowFlags()[row].test( RowFlag::kLhsInf ) )
            {
               next_constraint_id++;
               assert( lhs_row_mapping[row] != UNKNOWN );
               if( substitute_factor * factor > 0 )
                  proof_out << POL << rhs_id << " " << val << " * "
                            << lhs_row_mapping[row] << " +\n";
               else
                  proof_out << POL << lhs_id << " " << abs( val ) << " * "
                            << lhs_row_mapping[row] << " +\n";
               proof_out << MOVE_LAST_CONS_TO_CORE;
               proof_out << DELETE_CONS << lhs_row_mapping[row];
               lhs_row_mapping[row] = next_constraint_id;
               proof_out << " ; ; begin \n\t";
               if( substitute_factor * factor > 0 )
                  proof_out << POL << lhs_row_mapping[row] << " " << lhs_id << " " << abs( val ) << " * + \n";
               else
                  proof_out << POL << lhs_row_mapping[row] << " " << rhs_id << " " << abs( val ) << " * + \n";
               proof_out << "end";
               next_constraint_id += 2;
               proof_out << "\n";
            }
         }
         else if( num.isIntegral( substitute_factor / factor ) )
         {
            scale_factor[row] *=
                cast_to_long( abs( substitute_factor / factor ) );
            cpp_int val = abs( cast_to_cpp( substitute_factor / factor ) );
            assert( val > 0 );
            if( !matrix.getRowFlags()[row].test( RowFlag::kRhsInf ) )
            {
               next_constraint_id++;
               assert( rhs_row_mapping[row] != UNKNOWN );
               if( substitute_factor * factor > 0 )
                  proof_out << POL << rhs_row_mapping[row] << " " << val << " * " << lhs_id << " +\n";
               else
                  proof_out << POL << rhs_row_mapping[row] << " " << val << " * " << rhs_id << " +\n";
               proof_out << MOVE_LAST_CONS_TO_CORE;
               proof_out << DELETE_CONS << rhs_row_mapping[row];
               rhs_row_mapping[row] = next_constraint_id;
               proof_out << " ; ; begin \n\t";
               if( substitute_factor * factor > 0 )
                  proof_out << POL << rhs_row_mapping[row] << " " << rhs_id << " + "  << abs( val ) << " d\n";
               else
                  proof_out << POL << rhs_row_mapping[row] << " " << lhs_id << " + " << abs( val ) << " d\n";
               proof_out << "end";
               next_constraint_id += 2;
               proof_out << "\n";

            }
            if( !matrix.getRowFlags()[row].test( RowFlag::kLhsInf ) )
            {
               next_constraint_id++;
               assert( lhs_row_mapping[row] != UNKNOWN );
               if( substitute_factor * factor > 0 )
                  proof_out << POL << lhs_row_mapping[row] << " " << val
                            << " * " << rhs_id << " +\n";
               else
                  proof_out << POL << lhs_row_mapping[row] << " " << val
                            << " * " << lhs_id << " +\n";
               proof_out << MOVE_LAST_CONS_TO_CORE;
               proof_out << DELETE_CONS << lhs_row_mapping[row];
               lhs_row_mapping[row] = next_constraint_id;
               proof_out << " ; ; begin \n\t";
               if( substitute_factor * factor < 0 )
                  proof_out << POL << lhs_row_mapping[row] << " " << rhs_id << " + " << abs( val ) << " d\n";
               else
                  proof_out << POL << lhs_row_mapping[row] << " " << lhs_id << " + " << abs( val ) << " d\n";
               proof_out << "end";
               next_constraint_id += 2;
               proof_out << "\n";
            }
         }
         else
         {
            assert( num.isIntegral( substitute_factor ) );
            assert( num.isIntegral( factor ) );
            scale_factor[row] *= cast_to_long( abs( substitute_factor ) );
            cpp_int val = abs( cast_to_cpp( factor ) );
            cpp_int val2 = abs( cast_to_cpp( substitute_factor ) );

            if( !matrix.getRowFlags()[row].test( RowFlag::kRhsInf ) )
            {
               next_constraint_id++;
               assert( rhs_row_mapping[row] != UNKNOWN );
               if( substitute_factor * factor > 0 )
                  proof_out << POL << lhs_id << " " << val << " * "
                            << rhs_row_mapping[row] << " " << val2 << " * +\n";
               else
                  proof_out << POL << rhs_id << " " << val << " * "
                            << rhs_row_mapping[row] << " " << val2 << " * +\n";
               proof_out << MOVE_LAST_CONS_TO_CORE;
               proof_out << DELETE_CONS << rhs_row_mapping[row];
               rhs_row_mapping[row] = next_constraint_id;
               proof_out << " ; ; begin \n\t";
               if( substitute_factor * factor > 0 )
                  proof_out << POL << rhs_id << " " << abs( val ) << " * " << rhs_row_mapping[row] << " + " << abs( val2 ) << " d\n";
               else
                  proof_out << POL << lhs_id << " " << abs( val ) << " * " << rhs_row_mapping[row] << " + " << abs( val2 ) << " d\n";
               proof_out << "end";
               next_constraint_id += 2;
               proof_out << "\n";
            }
            if( !matrix.getRowFlags()[row].test( RowFlag::kLhsInf ) )
            {
               next_constraint_id++;
               assert( lhs_row_mapping[row] != UNKNOWN );
               if( substitute_factor * factor > 0 )
                  proof_out << POL << rhs_id << " " << val << " * "
                            << lhs_row_mapping[row] << " " << val2 << " * +\n";
               else
                  proof_out << POL << lhs_id << " " << val << " * "
                            << lhs_row_mapping[row] << " " << val2 << " * +\n";
               proof_out << MOVE_LAST_CONS_TO_CORE;
               proof_out << DELETE_CONS << lhs_row_mapping[row];
               lhs_row_mapping[row] = next_constraint_id;
               proof_out << " ; ; begin \n\t";
               if( substitute_factor * factor > 0 )
                  proof_out << POL << lhs_id << " " << abs( val ) << " * " << lhs_row_mapping[row] << " + " << abs( val2 ) << " d\n";
               else
                  proof_out << POL << rhs_id << " " << abs( val ) << " * " << lhs_row_mapping[row] << " + " << abs( val2 ) << " d\n";
               proof_out << "end";
               next_constraint_id += 2;
               proof_out << "\n";
            }
         }
      }

   };

   PAPILO_NO_EXPORT
   std::pair<REAL, REAL>
   sparsify_convert_scale_to_frac( int eqrow, int candrow, REAL scale,
                                   const ConstraintMatrix<REAL>& matrix ) const
   {
      auto data_eq_row = matrix.getRowCoefficients( eqrow );
      auto data_cand_row = matrix.getRowCoefficients( candrow );
      int counter_eq_row = 0;
      int counter_cand_row = 0;
      while( true )
      {
         assert( counter_eq_row < data_eq_row.getLength() );
         int col_index_eq = data_eq_row.getIndices()[counter_eq_row];
         if( counter_cand_row >= data_cand_row.getLength() )
         {
            REAL val_eq = data_eq_row.getValues()[counter_eq_row];
            return { val_eq, val_eq * -scale };
         }
         int col_index_cand = data_cand_row.getIndices()[counter_cand_row];
         if( col_index_eq == col_index_cand)
         {
            counter_eq_row++;
            counter_cand_row++;
         }
         else if( col_index_eq > col_index_cand )
            counter_cand_row++;
         else
         {
            REAL val_eq = data_eq_row.getValues()[counter_eq_row];
            return { val_eq, val_eq * -scale };
         }
      }
      assert(false);
      return {-1, -1};
   }

#ifdef VERIPB_DEBUG
   PAPILO_NO_EXPORT
   void
   verify_changed_row( int row, const Problem<REAL>& problem, const Vec<int>& var_mapping, const Vec<int>& dirty_row_states )
   {
      auto constraintMatrix = problem.getConstraintMatrix();
      auto data = constraintMatrix.getRowCoefficients( validate_row );
      const RowFlags& rflags = constraintMatrix.getRowFlags()[validate_row];
      const REAL lhs = constraintMatrix.getLeftHandSides()[validate_row];
      const REAL rhs = constraintMatrix.getRightHandSides()[validate_row];
      const Vec<String>& names = problem.getVariableNames();
      assert( rhs_row_mapping[row] != UNKNOWN ||
                lhs_row_mapping[row] != UNKNOWN );
      if( lhs_row_mapping[row] != UNKNOWN )
      {
         if (std::find(dirty_row_states.begin(), dirty_row_states.end(), row) != dirty_row_states.end())
            proof_out << COMMENT << " dirty row state ";
         proof_out << EQUAL_CHECK << lhs_row_mapping[row] << " ";
         int offset = 0;
         for( int i = 0; i < data.getLength(); i++ )
         {

            REAL value = data.getValues()[i];
            int index = data.getIndices()[i];
            auto found = changed_entries_during_current_tsxs.find( index );
            if( found != changed_entries_during_current_tsxs.end() )
            {
               value = found->second;
               if( value == 0 )
                  continue;
            }
            if(problem.getUpperBounds()[index] == problem.getLowerBounds()[index])
            {
               assert(num.isIntegral(problem.getUpperBounds()[index] * value * scale_factor[row]));
               offset -= num.round_to_int(problem.getUpperBounds()[index] * value * scale_factor[row]);
               continue;
            }
            if( i != 0 )
               proof_out << "+";
            proof_out << num.round_to_int( abs( value ) * scale_factor[row] )
                      << " ";
            if( value < 0 )
            {
               offset += num.round_to_int( value );
               proof_out << NEGATED;
            }
            assert( var_mapping.size() > index );
            proof_out << names[var_mapping[index]] << " ";
         }
         proof_out << ">= "
                   << num.round_to_int( lhs ) * scale_factor[row] +
                          abs( offset )
                   << ";\n";
      }
      if( rhs_row_mapping[row] != UNKNOWN )
      {
         if (std::find(dirty_row_states.begin(), dirty_row_states.end(), row) != dirty_row_states.end())
            proof_out << COMMENT << " dirty row state ";
         proof_out << EQUAL_CHECK << rhs_row_mapping[row] << " ";
         int offset = 0;
         for( int i = 0; i < data.getLength(); i++ )
         {
            REAL value = data.getValues()[i];
            int index = data.getIndices()[i];

            auto found = changed_entries_during_current_tsxs.find( index );
            if( found != changed_entries_during_current_tsxs.end() )
            {
               value = found->second;
               if( value == 0 )
                  continue;
            }
            if(problem.getUpperBounds()[index] == problem.getLowerBounds()[index])
            {
               assert(num.isIntegral(problem.getUpperBounds()[index] * value * scale_factor[row]));
               offset -= num.round_to_int(problem.getUpperBounds()[index] * value * scale_factor[row]);
               continue;
            }
            if( i != 0 )
               proof_out << "+";
            proof_out << num.round_to_int( abs( value ) * scale_factor[row] )
                      << " ";
            if( value > 0 )
            {
               offset += num.round_to_int( value );
               proof_out << NEGATED;
            }
            else
            assert( var_mapping.size() > index );
            proof_out << names[var_mapping[index]] << " ";
         }
         proof_out << ">= "
                   << abs( offset ) -
                          num.round_to_int( rhs ) * scale_factor[row]
                   << ";\n";
      }
   }
#endif



   int
   convert_substitution_to_col( const int cols ) const
   {
      if(cols >= 0)
         return cols;
      return abs(cols + 1);
   }

   void
   propagate_row( int row, int col, REAL val, bool is_lb,
                  const Problem<REAL>& problem, const Vec<int>& var_mapping )
   {
      proof_out << POL << " ";
      const Vec<String>& names = problem.getVariableNames();
      const SparseVectorView<REAL>& row_data = problem.getConstraintMatrix().getRowCoefficients( row );
      const REAL* values = row_data.getValues();
      const int* indices = row_data.getIndices();
      auto& col_flags = problem.getVariableDomains().flags;
      bool is_lhs = false;
      if(lhs_row_mapping[row] != UNKNOWN && rhs_row_mapping[row] != UNKNOWN)
      {    
         REAL col_coef = 0;
         for(int i = 0; i < row_data.getLength(); i++)
            if( indices[i] == col )
            {
               col_coef = values[i];
               break;
            }
         assert( col_coef != 0);
         is_lhs = (is_lb && col_coef > 0) || (!is_lb && col_coef < 0);
      }
      else if(lhs_row_mapping[row] != UNKNOWN)
      {
         assert(rhs_row_mapping[row] == UNKNOWN);
         is_lhs = true;
      }
      else
      {
         assert(lhs_row_mapping[row] == UNKNOWN);
         is_lhs = false;
      }
      if(is_lhs)
         proof_out << lhs_row_mapping[row];
      else
         proof_out << rhs_row_mapping[row];
      proof_out <<  " " ;
      REAL col_coef = 0;
      for(int i = 0; i < row_data.getLength(); i++)
      {
         int c = indices[i];
         if(c == col)
         {
            col_coef = values[i];
            continue;
         }
         if( col_flags[c].test(ColFlag::kFixed, ColFlag::kSubstituted) )
            continue ;
         assert(num.isIntegral( values[i]));
         if(!( (values[i] < 0 && is_lhs) || (values[i] > 0 && !is_lhs)) )
            proof_out << NEGATED;
         proof_out << names[var_mapping[c]] << " " << cast_to_cpp( abs( values[i] ) ) << " * + ";
      }
      assert(col_coef != 0);
      proof_out << cast_to_cpp( abs( col_coef ) ) << " d\n";
      assert(
          (col_coef > 0 && is_lb && lhs_row_mapping[row]!= UNKNOWN) ||
          (col_coef < 0 && is_lb && rhs_row_mapping[row]!= UNKNOWN) ||
          (col_coef > 0 && !is_lb && rhs_row_mapping[row]!= UNKNOWN) ||
          (col_coef < 0 && !is_lb && lhs_row_mapping[row]!= UNKNOWN)
                  );
#ifdef VERIPB_DEBUG
      int orig_col = var_mapping[col];
      if(is_lb)
         proof_out << EQUAL_CHECK << next_constraint_id <<  " +1 " << names[orig_col] << " >= 1 ;\n";
      else 
         proof_out << EQUAL_CHECK << next_constraint_id << " +1 " << NEGATED << names[orig_col] << " >= 1 ;\n";

#endif
   }
};

} // namespace papilo

#endif
