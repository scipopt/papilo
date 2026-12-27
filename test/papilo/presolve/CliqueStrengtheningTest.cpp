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

#include "papilo/presolvers/CliqueStrengthening.hpp"
#include "papilo/core/PresolveMethod.hpp"
#include "papilo/core/Problem.hpp"
#include "papilo/core/ProblemBuilder.hpp"
#include "papilo/external/catch/catch_amalgamated.hpp"
#include "papilo/misc/ConflictGraph.hpp"
#include "papilo/verification/VeriPb.hpp"

#include <cstdio>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <tuple>

using namespace papilo;

namespace
{

struct Row
{
   Vec<std::pair<int, double>> entries;
   double lhs;
   double rhs;
   bool lhsinf;
   bool rhsinf;
};

Row
lessEqual( Vec<std::pair<int, double>> entries, double rhs )
{
   return Row{ std::move( entries ), 0.0, rhs, true, false };
}

Row
greaterEqual( Vec<std::pair<int, double>> entries, double lhs )
{
   return Row{ std::move( entries ), lhs, 0.0, false, true };
}

/// builds a problem whose columns are binary unless listed in continuous
/// with bounds [0, 10]
Problem<double>
setupProblem( int ncols, const Vec<Row>& rows,
              const std::set<int>& continuous = {} )
{
   Vec<std::string> columnNames;
   Vec<double> objective( ncols, -1.0 );
   Vec<double> lowerBounds( ncols, 0.0 );
   Vec<double> upperBounds( ncols, 1.0 );
   Vec<uint8_t> isIntegral( ncols, 1 );
   for( int j = 0; j < ncols; ++j )
   {
      columnNames.push_back( "x" + std::to_string( j ) );
      if( continuous.count( j ) )
      {
         upperBounds[j] = 10.0;
         isIntegral[j] = 0;
      }
   }

   Vec<std::string> rowNames;
   Vec<double> lhs;
   Vec<double> rhs;
   Vec<uint8_t> lhsInfinity;
   Vec<uint8_t> rhsInfinity;
   Vec<std::tuple<int, int, double>> entries;
   for( int i = 0; i < (int)rows.size(); ++i )
   {
      rowNames.push_back( "r" + std::to_string( i ) );
      lhs.push_back( rows[i].lhs );
      rhs.push_back( rows[i].rhs );
      lhsInfinity.push_back( rows[i].lhsinf ? 1 : 0 );
      rhsInfinity.push_back( rows[i].rhsinf ? 1 : 0 );
      for( const auto& e : rows[i].entries )
         entries.emplace_back( i, e.first, e.second );
   }

   ProblemBuilder<double> pb;
   pb.reserve( (int)entries.size(), (int)rows.size(), ncols );
   pb.setNumRows( (int)rows.size() );
   pb.setNumCols( ncols );
   pb.setColUbAll( upperBounds );
   pb.setColLbAll( lowerBounds );
   pb.setObjAll( objective );
   pb.setObjOffset( 0.0 );
   pb.setColIntegralAll( isIntegral );
   pb.setRowLhsAll( lhs );
   pb.setRowRhsAll( rhs );
   pb.setRowLhsInfAll( lhsInfinity );
   pb.setRowRhsInfAll( rhsInfinity );
   pb.addEntryAll( entries );
   pb.setColNameAll( columnNames );
   pb.setRowNameAll( rowNames );
   pb.setProblemName( "matrix for testing clique strengthening" );
   Problem<double> problem = pb.build();
   problem.init_clique_table( Num<double>{} );
   return problem;
}

/// the reductions of a call, sorted by kind
struct Result
{
   PresolveStatus status;
   int nextended;
   int nremoved;
   std::set<int> redundant;
   std::map<std::pair<int, int>, double> entries;
   std::map<int, double> newrhs;
   std::map<int, double> newlhs;
   std::set<int> lhsinf;
   std::set<int> rhsinf;
   std::set<int> lockedrows;
   /// columns whose bounds are locked
   std::set<int> lockedcols;
   int ntransactions;
};

Result
run( Problem<double>& problem )
{
   CliqueStrengthening<double> presolvingMethod{};
   double time = 0.0;
   Timer t{ time };
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, {}, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, {}, {} );
   Reductions<double> reductions{};
   int cause = -1;

   Result result;
   result.status = presolvingMethod.execute( problem, problemUpdate, {},
                                             reductions, t, cause );
   result.nextended = presolvingMethod.getNExtended();
   result.nremoved = presolvingMethod.getNRemoved();
   result.ntransactions = (int)reductions.getTransactions().size();
   for( int i = 0; i < (int)reductions.size(); ++i )
   {
      const auto& red = reductions.getReduction( i );
      if( red.row >= 0 && red.col >= 0 )
         result.entries[{ red.row, red.col }] = red.newval;
      else if( red.row >= 0 && red.col == RowReduction::REDUNDANT )
         result.redundant.insert( red.row );
      else if( red.row >= 0 && red.col == RowReduction::RHS )
         result.newrhs[red.row] = red.newval;
      else if( red.row >= 0 && red.col == RowReduction::LHS )
         result.newlhs[red.row] = red.newval;
      else if( red.row >= 0 && red.col == RowReduction::LHS_INF )
         result.lhsinf.insert( red.row );
      else if( red.row >= 0 && red.col == RowReduction::RHS_INF )
         result.rhsinf.insert( red.row );
      else if( red.row >= 0 && red.col == RowReduction::LOCKED )
         result.lockedrows.insert( red.row );
      else if( red.col >= 0 && red.row == ColReduction::BOUNDS_LOCKED )
         result.lockedcols.insert( red.col );
   }
   return result;
}

} // namespace

TEST_CASE( "clique-strengthening-edges", "[presolve]" )
{
   // the edges of a triangle: x0 + x1 <= 1, x0 + x2 <= 1, x1 + x2 <= 1
   // become the clique x0 + x1 + x2 <= 1
   Problem<double> problem =
       setupProblem( 3, { lessEqual( { { 0, 1.0 }, { 1, 1.0 } }, 1.0 ),
                          lessEqual( { { 0, 1.0 }, { 2, 1.0 } }, 1.0 ),
                          lessEqual( { { 1, 1.0 }, { 2, 1.0 } }, 1.0 ) } );

   Result result = run( problem );

   REQUIRE( result.status == PresolveStatus::kReduced );
   REQUIRE( result.ntransactions == 1 );
   REQUIRE( result.nextended == 1 );
   REQUIRE( result.nremoved == 2 );
   REQUIRE( result.entries.size() == 1 );
   REQUIRE( result.entries.at( { 0, 2 } ) == 1.0 );
   REQUIRE( result.newrhs.empty() );
   REQUIRE( result.redundant == std::set<int>{ 1, 2 } );
   REQUIRE( result.lockedrows == std::set<int>{ 0, 1, 2 } );
   REQUIRE( result.lockedcols == std::set<int>{ 0, 1, 2 } );
}

TEST_CASE( "clique-strengthening-conflicts-of-other-rows", "[presolve]" )
{
   // r0: x0 + x1 <= 1 is a clique row
   // r1: 4 x0 + 4 x2 + 3 x3 + x4 <= 7, x4 >= 0 continuous: x0 and x2
   //     conflict, x3 does not
   // r2: 2 x1 + 2 x2 <= 3 is a clique row
   // r0 becomes x0 + x1 + x2 <= 1, r2 is removed, r1 stays
   Problem<double> problem = setupProblem(
       5,
       { lessEqual( { { 0, 1.0 }, { 1, 1.0 } }, 1.0 ),
         lessEqual( { { 0, 4.0 }, { 2, 4.0 }, { 3, 3.0 }, { 4, 1.0 } }, 7.0 ),
         lessEqual( { { 1, 2.0 }, { 2, 2.0 } }, 3.0 ) },
       { 4 } );

   Result result = run( problem );

   REQUIRE( result.status == PresolveStatus::kReduced );
   REQUIRE( result.nextended == 1 );
   REQUIRE( result.nremoved == 1 );
   REQUIRE( result.entries.size() == 1 );
   REQUIRE( result.entries.at( { 0, 2 } ) == 1.0 );
   REQUIRE( result.redundant == std::set<int>{ 2 } );
   REQUIRE( result.lockedrows.count( 1 ) == 0 );
}

TEST_CASE( "clique-strengthening-without-clique-table", "[presolve]" )
{
   // without a clique table, no row is extended, but x0 + x1 <= 1 is still
   // removed as x0 + x1 + x2 <= 1 contains it
   Problem<double> problem = setupProblem(
       4, { lessEqual( { { 0, 1.0 }, { 1, 1.0 } }, 1.0 ),
            lessEqual( { { 0, 1.0 }, { 1, 1.0 }, { 2, 1.0 } }, 1.0 ),
            lessEqual( { { 0, 1.0 }, { 3, 1.0 } }, 1.0 ),
            lessEqual( { { 1, 1.0 }, { 3, 1.0 } }, 1.0 ),
            lessEqual( { { 2, 1.0 }, { 3, 1.0 } }, 1.0 ) } );
   problem.setCliqueTable( CliqueTable{} );

   Result result = run( problem );

   REQUIRE( result.nextended == 0 );
   REQUIRE( result.nremoved == 1 );
   REQUIRE( result.entries.empty() );
   REQUIRE( result.redundant == std::set<int>{ 0 } );
}

TEST_CASE( "clique-strengthening-ignores-changed-columns", "[presolve]" )
{
   // the triangle of clique-strengthening-edges, but the clique table is
   // outdated for x2, so no row is extended
   for( bool removed : { true, false } )
   {
      Problem<double> problem =
          setupProblem( 3, { lessEqual( { { 0, 1.0 }, { 1, 1.0 } }, 1.0 ),
                             lessEqual( { { 0, 1.0 }, { 2, 1.0 } }, 1.0 ),
                             lessEqual( { { 1, 1.0 }, { 2, 1.0 } }, 1.0 ) } );
      if( removed )
         problem.notify_CliqueTable_about_substituted_column( 2 );
      else
         problem.getUpperBounds()[2] = 2.0;

      Result result = run( problem );

      REQUIRE( result.status == PresolveStatus::kUnchanged );
   }
}

TEST_CASE( "clique-strengthening-complemented-literal", "[presolve]" )
{
   // r0: x0 + x1 <= 1, r1: x0 - x2 <= 0, r2: x1 - x2 <= 0
   // x0, x1 and 1 - x2 form a clique: x0 + x1 + 1 - x2 <= 1
   Problem<double> problem =
       setupProblem( 3, { lessEqual( { { 0, 1.0 }, { 1, 1.0 } }, 1.0 ),
                          lessEqual( { { 0, 1.0 }, { 2, -1.0 } }, 0.0 ),
                          lessEqual( { { 1, 1.0 }, { 2, -1.0 } }, 0.0 ) } );

   Result result = run( problem );

   REQUIRE( result.status == PresolveStatus::kReduced );
   REQUIRE( result.nextended == 1 );
   REQUIRE( result.nremoved == 2 );
   REQUIRE( result.entries.size() == 1 );
   REQUIRE( result.entries.at( { 0, 2 } ) == -1.0 );
   REQUIRE( result.newrhs.at( 0 ) == 0.0 );
   REQUIRE( result.redundant == std::set<int>{ 1, 2 } );
}

TEST_CASE( "clique-strengthening-keeps-rows-that-fix", "[presolve]" )
{
   // r0: 48 x0 + 48 x1 + 53 x2 <= 48 makes x0, x1 and x2 conflict but also
   // fixes x2 to zero, so that it is not a clique row and stays
   // r1: x0 + x1 <= 1 becomes x0 + x1 + x2 <= 1
   Problem<double> problem = setupProblem(
       3, { lessEqual( { { 0, 48.0 }, { 1, 48.0 }, { 2, 53.0 } }, 48.0 ),
            lessEqual( { { 0, 1.0 }, { 1, 1.0 } }, 1.0 ) } );

   Result result = run( problem );

   REQUIRE( result.status == PresolveStatus::kReduced );
   REQUIRE( result.nextended == 1 );
   REQUIRE( result.nremoved == 0 );
   REQUIRE( result.entries.size() == 1 );
   REQUIRE( result.entries.at( { 1, 2 } ) == 1.0 );
   REQUIRE( result.redundant.empty() );
}

TEST_CASE( "clique-strengthening-greater-equal", "[presolve]" )
{
   // r0: -2 x0 - 2 x1 >= -3 is the clique row x0 + x1 <= 1 as a greater-equal
   // row with other coefficients, r1: x0 + x2 <= 1, r2: x1 + x2 <= 1
   // r0 becomes -x0 - x1 - x2 >= -1
   Problem<double> problem =
       setupProblem( 3, { greaterEqual( { { 0, -2.0 }, { 1, -2.0 } }, -3.0 ),
                          lessEqual( { { 0, 1.0 }, { 2, 1.0 } }, 1.0 ),
                          lessEqual( { { 1, 1.0 }, { 2, 1.0 } }, 1.0 ) } );

   Result result = run( problem );

   REQUIRE( result.status == PresolveStatus::kReduced );
   REQUIRE( result.nextended == 1 );
   REQUIRE( result.nremoved == 2 );
   REQUIRE( result.entries.size() == 3 );
   REQUIRE( result.entries.at( { 0, 0 } ) == -1.0 );
   REQUIRE( result.entries.at( { 0, 1 } ) == -1.0 );
   REQUIRE( result.entries.at( { 0, 2 } ) == -1.0 );
   REQUIRE( result.newlhs.at( 0 ) == -1.0 );
   REQUIRE( result.redundant == std::set<int>{ 1, 2 } );
}

TEST_CASE( "clique-strengthening-ranged-rows", "[presolve]" )
{
   // x0, x1 and 1 - x2 form a clique, as in
   // clique-strengthening-complemented-literal
   const Vec<Row> edges{ lessEqual( { { 0, 1.0 }, { 2, -1.0 } }, 0.0 ),
                         lessEqual( { { 1, 1.0 }, { 2, -1.0 } }, 0.0 ) };

   SECTION( "redundant left-hand side" )
   {
      // 0 <= x0 + x1 <= 1 becomes x0 + x1 - x2 <= 0
      Problem<double> problem = setupProblem(
          3, { Row{ { { 0, 1.0 }, { 1, 1.0 } }, 0.0, 1.0, false, false },
               edges[0], edges[1] } );
      Result result = run( problem );
      REQUIRE( result.nextended == 1 );
      REQUIRE( result.redundant == std::set<int>{ 1, 2 } );
      REQUIRE( result.newrhs.at( 0 ) == 0.0 );
      REQUIRE( result.lhsinf == std::set<int>{ 0 } );
      REQUIRE( result.rhsinf.empty() );
   }

   SECTION( "redundant right-hand side" )
   {
      // -1 <= -x0 - x1 <= 0 becomes -x0 - x1 + x2 >= 0
      Problem<double> problem = setupProblem(
          3, { Row{ { { 0, -1.0 }, { 1, -1.0 } }, -1.0, 0.0, false, false },
               edges[0], edges[1] } );
      Result result = run( problem );
      REQUIRE( result.nextended == 1 );
      REQUIRE( result.redundant == std::set<int>{ 1, 2 } );
      REQUIRE( result.newlhs.at( 0 ) == 0.0 );
      REQUIRE( result.rhsinf == std::set<int>{ 0 } );
      REQUIRE( result.lhsinf.empty() );
   }

   SECTION( "equation" )
   {
      // x0 + x1 = 1 is no clique row, as its left-hand side is needed
      Problem<double> problem = setupProblem(
          2, { Row{ { { 0, 1.0 }, { 1, 1.0 } }, 1.0, 1.0, false, false },
               lessEqual( { { 0, 1.0 }, { 1, 1.0 } }, 1.0 ) } );
      Result result = run( problem );
      REQUIRE( result.nextended == 0 );
      REQUIRE( result.redundant.count( 0 ) == 0 );
   }
}

TEST_CASE( "clique-strengthening-contained-row", "[presolve]" )
{
   // r0: x0 + x1 + x2 <= 1 contains r1: x0 + x2 <= 1, which is removed
   // without an extension
   Problem<double> problem = setupProblem(
       3, { lessEqual( { { 0, 1.0 }, { 1, 1.0 }, { 2, 1.0 } }, 1.0 ),
            lessEqual( { { 0, 1.0 }, { 2, 1.0 } }, 1.0 ) } );

   Result result = run( problem );

   REQUIRE( result.status == PresolveStatus::kReduced );
   REQUIRE( result.nextended == 0 );
   REQUIRE( result.nremoved == 1 );
   REQUIRE( result.entries.empty() );
   REQUIRE( result.redundant == std::set<int>{ 1 } );
   REQUIRE( result.lockedrows == std::set<int>{ 0, 1 } );
}

TEST_CASE( "clique-strengthening-no-clique", "[presolve]" )
{
   // x0 + x1 + x2 <= 2 has no conflicts
   Problem<double> problem = setupProblem(
       3, { lessEqual( { { 0, 1.0 }, { 1, 1.0 }, { 2, 1.0 } }, 2.0 ) } );

   Result result = run( problem );

   REQUIRE( result.status == PresolveStatus::kUnchanged );
   REQUIRE( result.ntransactions == 0 );
}

TEST_CASE( "clique-strengthening-apply", "[presolve]" )
{
   // the reductions for the triangle with the complemented literal apply:
   // r0 becomes x0 + x1 - x2 <= 0 and r1 and r2 are removed
   Problem<double> problem =
       setupProblem( 3, { lessEqual( { { 0, 1.0 }, { 1, 1.0 } }, 1.0 ),
                          lessEqual( { { 0, 1.0 }, { 2, -1.0 } }, 0.0 ),
                          lessEqual( { { 1, 1.0 }, { 2, -1.0 } }, 0.0 ) } );
   problem.recomputeAllActivities();

   CliqueStrengthening<double> presolvingMethod{};
   Num<double> num{};
   Message msg{};
   double time = 0.0;
   Timer t{ time };
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   Reductions<double> reductions{};
   int cause = -1;

   REQUIRE( presolvingMethod.execute( problem, problemUpdate, num, reductions,
                                      t, cause ) == PresolveStatus::kReduced );
   REQUIRE( reductions.getTransactions().size() == 1 );

   const auto& transaction = reductions.getTransactions()[0];
   const auto result = problemUpdate.applyTransaction(
       reductions.getReductions().data() + transaction.start,
       reductions.getReductions().data() + transaction.end,
       ArgumentType::kPrimal );
   REQUIRE( result == ApplyResult::kApplied );
   problemUpdate.flushChangedCoeffs();
   problemUpdate.flush( true );

   const auto& matrix = problem.getConstraintMatrix();
   REQUIRE( problem.getRowFlags()[1].test( RowFlag::kRedundant ) );
   REQUIRE( problem.getRowFlags()[2].test( RowFlag::kRedundant ) );
   const auto row = matrix.getRowCoefficients( 0 );
   REQUIRE( row.getLength() == 3 );
   std::map<int, double> coefficients;
   for( int k = 0; k < row.getLength(); ++k )
      coefficients[row.getIndices()[k]] = row.getValues()[k];
   REQUIRE( coefficients ==
            std::map<int, double>{ { 0, 1.0 }, { 1, 1.0 }, { 2, -1.0 } } );
   REQUIRE( matrix.getRightHandSides()[0] == 0.0 );
}

TEST_CASE( "clique-strengthening-overlapping-cliques-apply", "[presolve]" )
{
   // two triangles that share x2: x0 x1 x2 and x2 x3 x4; both extensions
   // change rows with x2 and are applied one after the other
   Problem<double> problem =
       setupProblem( 5, { lessEqual( { { 0, 1.0 }, { 1, 1.0 } }, 1.0 ),
                          lessEqual( { { 0, 1.0 }, { 2, 1.0 } }, 1.0 ),
                          lessEqual( { { 1, 1.0 }, { 2, 1.0 } }, 1.0 ),
                          lessEqual( { { 3, 1.0 }, { 4, 1.0 } }, 1.0 ),
                          lessEqual( { { 2, 1.0 }, { 3, 1.0 } }, 1.0 ),
                          lessEqual( { { 2, 1.0 }, { 4, 1.0 } }, 1.0 ) } );
   problem.recomputeAllActivities();

   CliqueStrengthening<double> presolvingMethod{};
   Num<double> num{};
   Message msg{};
   double time = 0.0;
   Timer t{ time };
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   Reductions<double> reductions{};
   int cause = -1;

   REQUIRE( presolvingMethod.execute( problem, problemUpdate, num, reductions,
                                      t, cause ) == PresolveStatus::kReduced );
   REQUIRE( presolvingMethod.getNExtended() == 2 );
   REQUIRE( presolvingMethod.getNRemoved() == 4 );
   REQUIRE( reductions.getTransactions().size() == 2 );

   for( const auto& transaction : reductions.getTransactions() )
      REQUIRE( problemUpdate.applyTransaction(
                   reductions.getReductions().data() + transaction.start,
                   reductions.getReductions().data() + transaction.end,
                   ArgumentType::kPrimal ) == ApplyResult::kApplied );
   problemUpdate.flushChangedCoeffs();
   problemUpdate.flush( true );

   const auto& rflags = problem.getRowFlags();
   REQUIRE( !rflags[0].test( RowFlag::kRedundant ) );
   REQUIRE( !rflags[3].test( RowFlag::kRedundant ) );
   for( int row : { 1, 2, 4, 5 } )
      REQUIRE( rflags[row].test( RowFlag::kRedundant ) );
   REQUIRE( problem.getConstraintMatrix().getRowSizes()[0] == 3 );
   REQUIRE( problem.getConstraintMatrix().getRowSizes()[3] == 3 );
}

TEST_CASE( "clique-strengthening-large-extension-apply", "[presolve]" )
{
   // x0 + x1 <= 1 extends to the clique x0 + ... + x19 <= 1 of the knapsack
   // row 2 x0 + ... + 2 x19 + y <= 3; the knapsack row 2 x1 + 2 x20 + ... +
   // 2 x39 + y <= 3 makes the degree of x1 large, so the candidates are
   // checked against x1 by their cliques, and the greedy extension changes
   // to the adjacency among the candidates after a few of them
   Vec<std::pair<int, double>> first;
   Vec<std::pair<int, double>> second{ { 1, 2.0 } };
   for( int j = 0; j < 20; ++j )
      first.emplace_back( j, 2.0 );
   for( int j = 20; j < 40; ++j )
      second.emplace_back( j, 2.0 );
   first.emplace_back( 40, 1.0 );
   second.emplace_back( 40, 1.0 );
   Problem<double> problem =
       setupProblem( 41,
                     { lessEqual( { { 0, 1.0 }, { 1, 1.0 } }, 1.0 ),
                       lessEqual( first, 3.0 ), lessEqual( second, 3.0 ) },
                     { 40 } );
   problem.recomputeAllActivities();

   Result result = run( problem );

   REQUIRE( result.status == PresolveStatus::kReduced );
   REQUIRE( result.ntransactions == 1 );
   REQUIRE( result.nextended == 1 );
   REQUIRE( result.nremoved == 0 );
   std::map<std::pair<int, int>, double> expected;
   for( int j = 2; j < 20; ++j )
      expected[{ 0, j }] = 1.0;
   REQUIRE( result.entries == expected );
   REQUIRE( result.newrhs.empty() );
   REQUIRE( result.redundant.empty() );

   CliqueStrengthening<double> presolvingMethod{};
   Num<double> num{};
   Message msg{};
   double time = 0.0;
   Timer t{ time };
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   Reductions<double> reductions{};
   int cause = -1;
   REQUIRE( presolvingMethod.execute( problem, problemUpdate, num, reductions,
                                      t, cause ) == PresolveStatus::kReduced );
   REQUIRE( reductions.getTransactions().size() == 1 );
   const auto& transaction = reductions.getTransactions()[0];
   REQUIRE( problemUpdate.applyTransaction(
                reductions.getReductions().data() + transaction.start,
                reductions.getReductions().data() + transaction.end,
                ArgumentType::kPrimal ) == ApplyResult::kApplied );
   problemUpdate.flushChangedCoeffs();
   problemUpdate.flush( true );

   const auto row = problem.getConstraintMatrix().getRowCoefficients( 0 );
   REQUIRE( row.getLength() == 20 );
   for( int k = 0; k < row.getLength(); ++k )
   {
      REQUIRE( row.getIndices()[k] == k );
      REQUIRE( row.getValues()[k] == 1.0 );
   }
   REQUIRE( problem.getConstraintMatrix().getRightHandSides()[0] == 1.0 );
}

TEST_CASE( "clique-strengthening-greedy-adds-one-of-nonadjacent", "[presolve]" )
{
   // for each of x14, ..., x17 the knapsack row 2 x0 + ... + 2 x13 + 2 x_b +
   // y <= 3: x2, ..., x17 all conflict with x0 and x1 and x2, ..., x13 with
   // each other, but x14, ..., x17 do not conflict with each other, so the
   // greedy extension of x0 + x1 <= 1 by decreasing degree takes x2, ...,
   // x13 and then only x14, partly by the adjacency among the candidates
   Vec<Row> rows{ lessEqual( { { 0, 1.0 }, { 1, 1.0 } }, 1.0 ) };
   for( int b = 14; b < 18; ++b )
   {
      Vec<std::pair<int, double>> entries;
      for( int j = 0; j < 14; ++j )
         entries.emplace_back( j, 2.0 );
      entries.emplace_back( b, 2.0 );
      entries.emplace_back( 18, 1.0 );
      rows.push_back( lessEqual( entries, 3.0 ) );
   }
   Problem<double> problem = setupProblem( 19, rows, { 18 } );

   Result result = run( problem );

   REQUIRE( result.status == PresolveStatus::kReduced );
   REQUIRE( result.nextended == 1 );
   std::map<std::pair<int, int>, double> expected;
   for( int j = 2; j < 15; ++j )
      expected[{ 0, j }] = 1.0;
   REQUIRE( result.entries == expected );
   REQUIRE( result.lockedrows == std::set<int>{ 0 } );
   std::set<int> lockedcols;
   for( int j = 0; j < 15; ++j )
      lockedcols.insert( j );
   REQUIRE( result.lockedcols == lockedcols );
}

TEST_CASE( "clique-table-strengthened-cliques", "[presolve]" )
{
   const int n = 5;
   CliqueTable table;
   table.setNcols( n );
   table.add( { 0, 1 }, false, 0 );
   table.add( { 0, 2 }, true, 1 );
   table.add( { 1, 2 }, false, 2 );
   // another clique of row 2 and the clique of another row
   table.add( { 2, 3 }, false, 2 );
   table.add( { 0, 1 }, false, 3 );
   table.constructLitWiseRepr();

   table.addStrengthenedClique( { 0, 1, 2, negLit( 4, n ) }, 0, { 1, 2 } );
   REQUIRE( table.nCliques() == 5 );
   table.applyStrengthenedCliques();

   auto clique = [&]( int c )
   {
      const auto span = table.getClique( c );
      return std::vector<int>( span.begin(), span.end() );
   };
   REQUIRE( table.nCliques() == 3 );
   REQUIRE( clique( 0 ) == std::vector<int>{ 2, 3 } );
   REQUIRE( table.get_corresponding_row( 0 ) == 2 );
   REQUIRE( clique( 1 ) == std::vector<int>{ 0, 1 } );
   REQUIRE( table.get_corresponding_row( 1 ) == 3 );
   REQUIRE( clique( 2 ) == std::vector<int>{ 0, 1, 2, negLit( 4, n ) } );
   REQUIRE( table.get_corresponding_row( 2 ) == 0 );
   // a literal of the contained clique {0, 2} is true
   REQUIRE( !table.cliqueIsEqual( 0 ) );
   REQUIRE( !table.cliqueIsEqual( 1 ) );
   REQUIRE( table.cliqueIsEqual( 2 ) );
   const auto cliques = table.getLit( negLit( 4, n ) );
   REQUIRE( std::vector<int>( cliques.begin(), cliques.end() ) ==
            std::vector<int>{ 2 } );

   table.applyStrengthenedCliques();
   REQUIRE( table.nCliques() == 3 );

   // the equation is not valid if a literal of the clique is outdated
   table.setCliqueEqual( 1 );
   table.removeColumn( 1 );
   table.addStrengthenedClique( { 0, 3 }, 3, {} );
   table.applyStrengthenedCliques();
   REQUIRE( table.nCliques() == 3 );
   REQUIRE( clique( 2 ) == std::vector<int>{ 0, 3 } );
   REQUIRE( !table.cliqueIsEqual( 2 ) );
}

TEST_CASE( "clique-strengthening-updates-clique-table", "[presolve]" )
{
   // the triangle with the complemented literal; the third row is ranged and
   // gives the clique by its left-hand side
   Problem<double> problem =
       setupProblem( 3, { lessEqual( { { 0, 1.0 }, { 1, 1.0 } }, 1.0 ),
                          lessEqual( { { 0, 1.0 }, { 2, -1.0 } }, 0.0 ),
                          Row{ { { 1, -1.0 }, { 2, 1.0 } }, 0.0, 1.0, false,
                               false } } );
   problem.recomputeAllActivities();
   REQUIRE( problem.getCliqueTable().nCliques() == 3 );

   CliqueStrengthening<double> presolvingMethod{};
   Num<double> num{};
   Message msg{};
   double time = 0.0;
   Timer t{ time };
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   Reductions<double> reductions{};
   int cause = -1;
   REQUIRE( presolvingMethod.execute( problem, problemUpdate, num, reductions,
                                      t, cause ) == PresolveStatus::kReduced );
   REQUIRE( reductions.getTransactions().size() == 1 );
   const auto& transaction = reductions.getTransactions()[0];
   REQUIRE( problemUpdate.applyTransaction(
                reductions.getReductions().data() + transaction.start,
                reductions.getReductions().data() + transaction.end,
                presolvingMethod.getArgument() ) == ApplyResult::kApplied );

   // the clique table changes when the reductions are flushed
   const CliqueTable& table = problem.getCliqueTable();
   REQUIRE( table.nCliques() == 3 );
   problemUpdate.flush( true );
   REQUIRE( table.nCliques() == 1 );
   const auto clique = table.getClique( 0 );
   REQUIRE( std::set<int>( clique.begin(), clique.end() ) ==
            std::set<int>{ 0, 1, negLit( 2, 3 ) } );
   REQUIRE( table.get_corresponding_row( 0 ) == 0 );
}

TEST_CASE( "clique-strengthening-certificate", "[presolve]" )
{
   // x0 + x1 <= 1 is extended by 1 - x2 and contains the other two rows
   Problem<double> problem =
       setupProblem( 3, { lessEqual( { { 0, 1.0 }, { 1, 1.0 } }, 1.0 ),
                          lessEqual( { { 0, 1.0 }, { 2, -1.0 } }, 0.0 ),
                          lessEqual( { { 1, 1.0 }, { 2, -1.0 } }, 0.0 ) } );
   problem.setName( "clique-strengthening-certificate.opb" );
   Vec<String> names{ "a", "b", "c" };
   problem.setVariableNames( names );

   {
      VeriPb<double> certificate{ problem, Num<double>{}, PresolveOptions{} };
      certificate.extend_clique( 0, { { 2, -1.0 } }, { 1, 2 }, problem,
                                 { 0, 1, 2 } );
      REQUIRE( certificate.rhs_row_mapping == Vec<int>{ 9, -1, -1 } );
      REQUIRE( certificate.lhs_row_mapping == Vec<int>{ -1, -1, -1 } );
   }

   std::ifstream file( "clique-strengthening-certificate.pbp" );
   std::stringstream proof;
   proof << file.rdbuf();
   file.close();
   std::remove( "clique-strengthening-certificate.pbp" );
   REQUIRE( proof.str() == "red 1 ~a 1 ~b 1 c >= 2 ; ; begin\n"
                           "\trup 1 ~a >= 1 ;\n"
                           "\trup 1 ~b >= 1 ;\n"
                           "\trup 1 c >= 1 ;\n"
                           "\trup >= 1 ;\nend -1\n"
                           "core id -1\n"
                           "delc 1 ; ; begin\n"
                           "\trup 1 ~a >= 1 ;\n"
                           "\trup 1 ~b >= 1 ;\n"
                           "\trup >= 1 ;\nend -1\n"
                           "delc 2 ; ; begin\n"
                           "\trup 1 ~a >= 1 ;\n"
                           "\trup 1 c >= 1 ;\n"
                           "\trup >= 1 ;\nend -1\n"
                           "delc 3 ; ; begin\n"
                           "\trup 1 ~b >= 1 ;\n"
                           "\trup 1 c >= 1 ;\n"
                           "\trup >= 1 ;\nend -1\n" );
}

TEST_CASE( "conflict-graph-extends-clique", "[presolve]" )
{
   // literals 0, ..., 3 for x0, ..., x3 and 4, ..., 7 for 1 - x0, ..., 1 - x3;
   // the cliques {0, 1, 2}, {0, 2, 3}, {1, 3} and {0, 5}: 2 and 3 conflict
   // with 0 and 1 and with each other, so they extend the clique {0, 1}
   ConflictGraph graph( 4 );
   const int a[] = { 0, 1, 2 };
   const int b[] = { 2, 3, 0 };
   const int c[] = { 1, 3 };
   const int d[] = { 5, 0 };
   graph.addClique( a, 3 );
   graph.addClique( b, 3 );
   graph.addClique( c, 2 );
   graph.addClique( d, 2 );
   REQUIRE( graph.getNCliques() == 4 );
   REQUIRE( graph.getSize() == 10 );

   std::int64_t work = 0;
   graph.build( work );
   REQUIRE( work == 20 );
   REQUIRE( graph.getNCliquesOf( 0 ) == 3 );
   REQUIRE( graph.getDegree( 0 ) == 5 );
   REQUIRE( graph.getDegree( 1 ) == 3 );
   REQUIRE( graph.getDegree( 2 ) == 4 );
   REQUIRE( graph.getDegree( 7 ) == 0 );
   REQUIRE( graph.shareClique( 0, 3 ) );
   REQUIRE( graph.shareClique( 0, 5 ) );
   REQUIRE( !graph.shareClique( 2, 5 ) );
   REQUIRE( graph.complement( 1 ) == 5 );
   REQUIRE( graph.complement( 5 ) == 1 );

   const int clique[] = { 0, 1 };
   Vec<int> newlits;
   graph.extendClique( clique, 2, 10, newlits, work );
   REQUIRE( newlits == Vec<int>{ 2, 3 } );

   // with one candidate allowed, only the one of largest degree
   graph.extendClique( clique, 2, 1, newlits, work );
   REQUIRE( newlits == Vec<int>{ 2 } );

   // 1 conflicts with 0 and 2 in {0, 1, 2} and with 3 in {1, 3}
   const int other[] = { 0, 2, 3 };
   graph.extendClique( other, 3, 10, newlits, work );
   REQUIRE( newlits == Vec<int>{ 1 } );

   // no literal conflicts with both 0 and 5
   const int last[] = { 0, 5 };
   graph.extendClique( last, 2, 10, newlits, work );
   REQUIRE( newlits.empty() );
}

TEST_CASE( "conflict-graph-greedy-skips-nonadjacent", "[presolve]" )
{
   // 2 and 3 both conflict with 0 and 1 but not with each other, and have
   // the same degree, so the clique {0, 1} is extended by 2 only
   ConflictGraph graph( 4 );
   const int a[] = { 0, 1, 2 };
   const int b[] = { 0, 1, 3 };
   graph.addClique( a, 3 );
   graph.addClique( b, 3 );
   std::int64_t work = 0;
   graph.build( work );

   const int clique[] = { 0, 1 };
   Vec<int> newlits;
   graph.extendClique( clique, 2, 10, newlits, work );
   REQUIRE( newlits == Vec<int>{ 2 } );
}

TEST_CASE( "clique-rows-contained", "[presolve]" )
{
   // the clique rows {0, 1, 2}, {1, 0} and {3, 2}: the clique of the first
   // and literal 3 contains the other two
   CliqueRows cliquerows;
   const int a[] = { 2, 0, 1 };
   const int b[] = { 1, 0 };
   const int c[] = { 3, 2 };
   cliquerows.add( 10, true, a, 3 );
   cliquerows.add( 11, false, b, 2 );
   cliquerows.add( 12, true, c, 2 );
   REQUIRE( cliquerows.getNRows() == 3 );
   REQUIRE( cliquerows.getRow( 1 ) == 11 );
   REQUIRE( !cliquerows.isRhs( 1 ) );
   REQUIRE( cliquerows.getSize( 0 ) == 3 );
   REQUIRE( Vec<int>( cliquerows.getLiterals( 0 ),
                      cliquerows.getLiterals( 0 ) + 3 ) ==
            Vec<int>{ 0, 1, 2 } );

   std::int64_t work = 0;
   cliquerows.build( 8, work );
   REQUIRE( work == 14 );
   REQUIRE( cliquerows.getOrder() == Vec<int>{ 0, 1, 2 } );

   Vec<int> contained;
   cliquerows.setHandled( 0 );
   cliquerows.findContained( 0, {}, contained, work );
   REQUIRE( contained == Vec<int>{ 1 } );
   REQUIRE( cliquerows.isHandled( 1 ) );
   REQUIRE( !cliquerows.isHandled( 2 ) );

   cliquerows.findContained( 0, { 3 }, contained, work );
   REQUIRE( contained == Vec<int>{ 2 } );
   REQUIRE( cliquerows.isHandled( 2 ) );
}
