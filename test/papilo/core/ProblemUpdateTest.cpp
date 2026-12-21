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

#include "papilo/core/Problem.hpp"
#include "papilo/core/ProblemBuilder.hpp"
#include "papilo/core/Reductions.hpp"
#include "papilo/presolvers/DualInfer.hpp"
#include "papilo/presolvers/ImplIntDetection.hpp"

#include "papilo/external/catch/catch_amalgamated.hpp"

namespace papilo
{
Problem<double>
setupProblemPresolveSingletonRow();

Problem<double>
setupProblemPresolveSingletonRowFixed();

Problem<double>
setupProblemWIthCliques();

Problem<double>
setupProblemWithProbing();

TEST_CASE( "trivial-presolve-empty-row", "[core]" )
{
   ProblemBuilder<double> problemBuilder;
   problemBuilder.setNumRows( 1 );
   problemBuilder.setNumCols( 3 );
   problemBuilder.setColLbAll( { 0.0, 0.0, 0.0 } );
   problemBuilder.setColUbAll( { 0.0, 0.0, 1.0 } );
   problemBuilder.setObjAll( { 0.0, 0.0, 0.0 } );
   problemBuilder.setRowLhsAll( { -1.0 } );
   problemBuilder.setRowRhsAll( { 1.0 } );
   problemBuilder.addEntryAll( { { 0, 0, 1.0 }, { 0, 1, 1.0 } } );

   Num<double> num{};
   Message msg{};
   Problem<double> problem = problemBuilder.build();
   problem.recomputeAllActivities();
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve{ problem, num, presolveOptions };
   ProblemUpdate<double> problemUpdate{ problem, postsolve, statistics, presolveOptions, num, msg };

   problemUpdate.markColFixed( 0 );
   problemUpdate.markColFixed( 1 );
   REQUIRE( problem.getRowSizes()[0] == 2 );

   PresolveStatus status = problemUpdate.trivialRowPresolve();
   REQUIRE( status == PresolveStatus::kUnchanged );
   REQUIRE( problem.getRowFlags()[0].test( RowFlag::kRedundant ) );

   status = problemUpdate.flush( true );
   REQUIRE( status == PresolveStatus::kReduced );
   REQUIRE( problem.getRowSizes()[0] == -1 );

   double time = 0.0;
   Timer timer{ time };
   Reductions<double> reductions{};
   DualInfer<double> dualInfer{};
   int cause = -1;
   status = dualInfer.execute( problem, problemUpdate, num, reductions, timer, cause );
   REQUIRE( status == PresolveStatus::kUnchanged );
}

TEST_CASE( "trivial-presolve-singleton-row", "[core]" )
{
   Num<double> num{};
   Message msg{};
   Problem<double> problem = setupProblemPresolveSingletonRow();
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   problemUpdate.trivialPresolve();
   REQUIRE( problem.getUpperBounds()[2] == 1 );
   REQUIRE( problem.getRowFlags()[1].test( RowFlag::kRedundant ) );
}

TEST_CASE( "trivial-presolve-singleton-row-pt-2", "[core]" )
{
   Num<double> num{};
   Message msg{};
   Problem<double> problem = setupProblemPresolveSingletonRowFixed();
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   problemUpdate.trivialPresolve();

   REQUIRE( problem.getUpperBounds()[2] == 1 );
   REQUIRE( problem.getLowerBounds()[2] == 1 );
   REQUIRE( problem.getRowFlags()[1].test( RowFlag::kRedundant ) );
   REQUIRE( problemUpdate.getSingletonCols().size() == 2 );
}

TEST_CASE( "trivial-presolve-objective-round-off", "[core]" )
{
   const double inf = std::numeric_limits<double>::infinity();
   double obj = 0.0;
   bool fixed = false;
   // min x + objy * y  s.t.  x + coefy * y >= 1, x >= 0, lby <= y <= uby
   auto presolve = [&]( double objy, double coefy, double lby, double uby,
                        int dualreds ) {
      ProblemBuilder<double> builder;
      builder.setNumRows( 1 );
      builder.setNumCols( 2 );
      builder.setObjAll( { 1.0, objy } );
      builder.setColLbAll( { 0.0, lby } );
      builder.setColUbAll( { inf, uby } );
      builder.setColLbInf( 1, lby == -inf );
      builder.setColUbInf( 0, true );
      builder.setColUbInf( 1, uby == inf );
      builder.setRowLhs( 0, 1.0 );
      builder.setRowRhsInf( 0, true );
      builder.addEntryAll( { { 0, 0, 1.0 }, { 0, 1, coefy } } );
      Problem<double> problem = builder.build();
      problem.recomputeAllActivities();

      Num<double> num{};
      Message msg{};
      Statistics statistics{};
      PresolveOptions presolveOptions{};
      presolveOptions.dualreds = dualreds;
      PostsolveStorage<double> postsolve{ problem, num, presolveOptions };
      ProblemUpdate<double> problemUpdate{ problem, postsolve, statistics,
                                           presolveOptions, num, msg };
      PresolveStatus status = problemUpdate.trivialPresolve();
      obj = problem.getObjective().coefficients[1];
      fixed = problem.getColFlags()[1].test( ColFlag::kFixed );
      return status;
   };

   // round-off errors must not be interpreted as an improving direction
   REQUIRE( presolve( -5.5e-17, 1.0, 0.0, inf, 2 ) ==
            PresolveStatus::kUnchanged );
   REQUIRE( obj == 0.0 );
   REQUIRE( presolve( 5.5e-17, -1.0, -inf, 0.0, 2 ) ==
            PresolveStatus::kUnchanged );
   REQUIRE( obj == 0.0 );

   // if only weak dual reductions are allowed, columns with zero objective must
   // not be fixed
   REQUIRE( presolve( -5.5e-17, 1.0, 0.0, 5.0, 1 ) ==
            PresolveStatus::kUnchanged );
   REQUIRE( !fixed );

   // coefficients larger than epsilon are kept
   REQUIRE( presolve( -1e-6, 1.0, 0.0, inf, 2 ) ==
            PresolveStatus::kUnbndOrInfeas );
   REQUIRE( obj == -1e-6 );
}

TEST_CASE( "trivial-presolve-singleton-row-integral-bound-respects-row",
           "[core]" )
{
   const double inf = std::numeric_limits<double>::infinity();
   double lb = 0.0;
   double ub = 0.0;
   // removes the singleton row lhs <= coef * z <= rhs with integral z
   auto presolve = [&]( double coef, double lhs, double rhs, double collb,
                        double colub ) {
      ProblemBuilder<double> builder;
      builder.setNumRows( 1 );
      builder.setNumCols( 1 );
      builder.setColLb( 0, collb );
      builder.setColUb( 0, colub );
      builder.setColIntegral( 0, true );
      builder.setRowLhsInf( 0, lhs == -inf );
      builder.setRowRhsInf( 0, rhs == inf );
      if( lhs != -inf )
         builder.setRowLhs( 0, lhs );
      if( rhs != inf )
         builder.setRowRhs( 0, rhs );
      builder.addEntry( 0, 0, coef );
      Problem<double> problem = builder.build();
      problem.recomputeAllActivities();

      Num<double> num{};
      num.setFeasTol( 1e-5 );
      Message msg{};
      Statistics statistics{};
      PresolveOptions presolveOptions{};
      PostsolveStorage<double> postsolve{ problem, num, presolveOptions };
      ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                           presolveOptions, num, msg );
      PresolveStatus status = problemUpdate.removeSingletonRow( 0 );
      REQUIRE( problem.getRowFlags()[0].test( RowFlag::kRedundant ) );
      lb = problem.getLowerBounds()[0];
      ub = problem.getUpperBounds()[0];
      return status;
   };

   // the implied bound is within feastol of an integer but rounding to it would
   // violate the row by 0.012
   REQUIRE( presolve( -1555.35, -inf, -0.012, 0, 10 ) ==
            PresolveStatus::kReduced );
   REQUIRE( lb == 1.0 );
   REQUIRE( presolve( 1555.35, 0.012, inf, 0, 10 ) ==
            PresolveStatus::kReduced );
   REQUIRE( lb == 1.0 );
   REQUIRE( presolve( 1555.35, -inf, 1555.338, 0, 1 ) ==
            PresolveStatus::kReduced );
   REQUIRE( ub == 0.0 );
   REQUIRE( presolve( -1555.35, -1555.338, inf, 0, 1 ) ==
            PresolveStatus::kReduced );
   REQUIRE( ub == 0.0 );

   // no integral value within the bounds satisfies the row
   REQUIRE( presolve( 1555.35, 1555.362, inf, 0, 1 ) ==
            PresolveStatus::kInfeasible );

   // the rounded bound satisfies the row within feastol
   REQUIRE( presolve( 1555.35, 5e-6, inf, 0, 1 ) ==
            PresolveStatus::kUnchanged );
   REQUIRE( lb == 0.0 );
   REQUIRE( presolve( 1555.35, -inf, 1555.349995, 0, 1 ) ==
            PresolveStatus::kUnchanged );
   REQUIRE( ub == 1.0 );

   // round-off errors of large sides do not tighten the bound
   REQUIRE( presolve( 1e12 / 3, 1.0000000000000002e12, inf, 0, 3 ) ==
            PresolveStatus::kReduced );
   REQUIRE( lb == 3.0 );
}

TEST_CASE( "clique-row-flag-detection1", "[core]" )
{
   Num<double> num{};
   Problem<double> problem = setupProblemWIthCliques();
   REQUIRE( !problem.is_clique( problem.getConstraintMatrix(), 0, num )  );
}

TEST_CASE( "clique-row-flag-detection2", "[core]" )
{
   Num<double> num{};
   Problem<double> problem = setupProblemWIthCliques();
   REQUIRE( !problem.is_clique( problem.getConstraintMatrix(), 1, num ) );
}

TEST_CASE( "clique-row-flag-detection3", "[core]" )
{
   Num<double> num{};
   Problem<double> problem = setupProblemWIthCliques();
   REQUIRE( !problem.is_clique( problem.getConstraintMatrix(), 2, num ) );
}

TEST_CASE( "clique-row-flag-detection4", "[core]" )
{
   Num<double> num{};
   Problem<double> problem = setupProblemWIthCliques();
   REQUIRE( !problem.is_clique( problem.getConstraintMatrix(), 3, num ) );
}

TEST_CASE( "clique-row-flag-detection5", "[core]" )
{
   Num<double> num{};
   Problem<double> problem = setupProblemWIthCliques();
   REQUIRE( !problem.is_clique( problem.getConstraintMatrix(), 4, num ) );
}

TEST_CASE( "clique-row-flag-detection6", "[core]" )
{
   Num<double> num{};
   Problem<double> problem = setupProblemWIthCliques();
   REQUIRE( !problem.is_clique( problem.getConstraintMatrix(), 5, num ) );
}

TEST_CASE( "clique-row-flag-detection7", "[core]" )
{
   Num<double> num{};
   Problem<double> problem = setupProblemWIthCliques();
   REQUIRE( !problem.is_clique( problem.getConstraintMatrix(), 6, num ) );
}

TEST_CASE( "clique-row-flag-detection8", "[core]" )
{
   Num<double> num{};
   Problem<double> problem = setupProblemWIthCliques();
   REQUIRE( !problem.is_clique( problem.getConstraintMatrix(), 7, num ) );
}

TEST_CASE( "clique-row-flag-detection9", "[core]" )
{
   Num<double> num{};
   Problem<double> problem = setupProblemWIthCliques();
   REQUIRE( problem.is_clique( problem.getConstraintMatrix(), 8, num ) );
}

TEST_CASE( "clique-row-flag-detection10", "[core]" )
{
   Num<double> num{};
   Problem<double> problem = setupProblemWithProbing();
   REQUIRE( !problem.is_clique( problem.getConstraintMatrix(), 0, num ) );
}

Problem<double>
setupProblemWithProbing()
{
   // x + 2y<=1
   // y + z + w <=1
   Vec<double> coefficients{ 1.0, 1.0, 1.0, 1.0 };
   Vec<double> upperBounds{ 1.0, 1.0, 1.0, 1.0 };
   Vec<double> lowerBounds{ 0.0, 0.0, 0.0, 0.0 };
   Vec<uint8_t> isIntegral{ 1, 1, 1, 1 };

   Vec<double> rhs{ 1.0 };
   Vec<std::string> rowNames{ "A1" };
   Vec<std::string> columnNames{ "c1", "c2", "c3", "c4" };
   Vec<std::tuple<int, int, double>> entries{
       std::tuple<int, int, double>{ 0, 0, 1.0 },
       std::tuple<int, int, double>{ 0, 1, 2.0 },
   };

   ProblemBuilder<double> pb;
   pb.reserve( entries.size(), rowNames.size(), columnNames.size() );
   pb.setNumRows( rowNames.size() );
   pb.setNumCols( columnNames.size() );
   pb.setColUbAll( upperBounds );
   pb.setColLbAll( lowerBounds );
   pb.setObjAll( coefficients );
   pb.setObjOffset( 0.0 );
   pb.setColIntegralAll( isIntegral );
   pb.setRowRhsAll( rhs );
   pb.addEntryAll( entries );
   pb.setColNameAll( columnNames );
   pb.setProblemName( "matrix for testing probing" );
   Problem<double> problem = pb.build();
   return problem;
}


Problem<double>
setupProblemPresolveSingletonRow()
{

   const Vec<double> coefficients{ 3.0, 1.0, 1.0 };
   Vec<std::string> rowNames{ "A1", "A2" };
   Vec<std::string> columnNames{ "x", "y", "z" };
   const Vec<double> rhs{ 3.0, 1.0 };
   const Vec<double> upperBounds{ 3.0, 7.0, 7.0 };
   const Vec<double> lowerBounds{ 0.0, 0.0, 0.0 };
   Vec<uint8_t> integral = Vec<uint8_t>{ 1, 1, 1 };

   Vec<std::tuple<int, int, double>> entries{
       std::tuple<int, int, double>{ 0, 0, 2.0 },
       std::tuple<int, int, double>{ 0, 1, 1.0 },
       std::tuple<int, int, double>{ 0, 2, 1.0 },
       std::tuple<int, int, double>{ 1, 2, 1.0 } };

   ProblemBuilder<double> pb;
   pb.reserve( (int) entries.size(), (int)  rowNames.size(), (int) columnNames.size() );
   pb.setNumRows( (int) rowNames.size() );
   pb.setNumCols( (int) columnNames.size() );
   pb.setColUbAll( upperBounds );
   pb.setColLbAll( lowerBounds );
   pb.setObjAll( coefficients );
   pb.setObjOffset( 0.0 );
   pb.setColIntegralAll( integral );
   pb.setRowRhsAll( rhs );
   pb.addEntryAll( entries );
   pb.setColNameAll( columnNames );
   pb.setProblemName( "matrix for singleton row" );
   Problem<double> problem = pb.build();
   return problem;
}

Problem<double>
setupProblemPresolveSingletonRowFixed()
{
   Num<double> num{};
   const Vec<double> coefficients{ 3.0, 1.0, 1.0 };
   Vec<std::string> rowNames{ "A1", "A2" };
   Vec<std::string> columnNames{ "x", "y", "z" };
   const Vec<double> rhs{ 3.0, 1.0 };
   const Vec<double> upperBounds{ 3.0, 7.0, 7.0 };
   const Vec<double> lowerBounds{ 0.0, 0.0, 0.0 };
   Vec<uint8_t> integral = Vec<uint8_t>{ 1, 1, 1 };

   Vec<std::tuple<int, int, double>> entries{
       std::tuple<int, int, double>{ 0, 0, 2.0 },
       std::tuple<int, int, double>{ 0, 1, 1.0 },
       std::tuple<int, int, double>{ 0, 2, 1.0 },
       std::tuple<int, int, double>{ 1, 2, 1.0 } };

   ProblemBuilder<double> pb;
   pb.reserve( (int) entries.size(), (int) rowNames.size(), (int) columnNames.size() );
   pb.setNumRows( (int) rowNames.size() );
   pb.setNumCols( (int) columnNames.size() );
   pb.setColUbAll( upperBounds );
   pb.setColLbAll( lowerBounds );
   pb.setObjAll( coefficients );
   pb.setObjOffset( 0.0 );
   pb.setColIntegralAll( integral );
   pb.setRowRhsAll( rhs );
   pb.addEntryAll( entries );
   pb.setColNameAll( columnNames );
   pb.setProblemName( "matrix for singleton row fixed" );
   Problem<double> problem = pb.build();
   problem.getConstraintMatrix().modifyLeftHandSide( 1,num, rhs[1] );
   return problem;
}
Problem<double>
setupProblemWIthCliques()
{
   Num<double> num{};
   const Vec<double> coefficients{ 1.0, 1.0, -1.0, 1.0, 1.0, -1.0, 1.0 };
   Vec<std::string> rowNames{ "A1", "A2", "A3", "A4", "A5",
                              "A6", "A7", "A8", "A9" };
   Vec<std::string> columnNames{ "x", "y", "z", "a", "b", "c", "d" };
   const Vec<double> rhs{ 1.0, 2.0, 2.0, 2.0, 1.0, 1.0, 1.0, 1.0, 1.0 };
   const Vec<double> lhs{ -10.0, -10.0, -10.0, -10.0, -10.0,
                          -10.0, -10.0, -10.0, -10.0 };
   const Vec<double> upperBounds{ 1.0, 1.0, 0.0, 5.0, 1.0, 0.0, 1.0 };
   const Vec<double> lowerBounds{ 0.0, 0.0, -1.0, 0.0, 0.0, -5.0, 0.0 };
   Vec<uint8_t> integral = Vec<uint8_t>{ 1, 1, 1, 1, 0, 1, 1 };

   Vec<std::tuple<int, int, double>> entries{
       std::tuple<int, int, double>{ 0, 0, 1.0 },
       std::tuple<int, int, double>{ 0, 1, 1.0 },
       std::tuple<int, int, double>{ 0, 2, -1.0 },
       // First Row is a SOS1, but not a Clique
       std::tuple<int, int, double>{ 1, 0, 1.0 },
       std::tuple<int, int, double>{ 1, 1, 1.0 },
       std::tuple<int, int, double>{ 1, 2, -1.0 },
       // Second Row is not a Clique, not SOS1
       std::tuple<int, int, double>{ 2, 0, 1.0 },
       std::tuple<int, int, double>{ 2, 1, 2.0 },
       std::tuple<int, int, double>{ 2, 2, -1.5 },
       // Third Row is a SOS1, but no Clique
       std::tuple<int, int, double>{ 3, 0, 1.5 },
       std::tuple<int, int, double>{ 3, 1, 2.0 },
       std::tuple<int, int, double>{ 3, 3, 1.0 },
       // Fourth row is a SOS1 but no clique
       std::tuple<int, int, double>{ 4, 0, 2.0 },
       std::tuple<int, int, double>{ 4, 1, 1.0 },
       std::tuple<int, int, double>{ 4, 2, -1.0 },
       // Fifth Row is not a Clique, no SOS1
       std::tuple<int, int, double>{ 5, 0, 1.0 },
       std::tuple<int, int, double>{ 5, 1, 0.5 },
       std::tuple<int, int, double>{ 5, 4, -1.0 },
       // Sixth Row is not a Clique, no SOS1
       std::tuple<int, int, double>{ 6, 0, -5.0 },
       std::tuple<int, int, double>{ 6, 2, 6.0 },
       std::tuple<int, int, double>{ 6, 5, 5.5 },
       // Seventh Row is not a Clique, but a SOS1
       std::tuple<int, int, double>{ 7, 0, -5.0 },
       std::tuple<int, int, double>{ 7, 2, 6.0 },
       std::tuple<int, int, double>{ 7, 5, 5.0 },
       // Eigth Row is not a Clique, no SOS1
       std::tuple<int, int, double>{ 8, 0, 1.0 },
       std::tuple<int, int, double>{ 8, 1, 1.0 },
       std::tuple<int, int, double>{ 8, 6, 1.0 },
       // Ninth Row is a clique, no SOS1
   };

   ProblemBuilder<double> pb;
   pb.reserve( (int)entries.size(), (int)rowNames.size(),
               (int)columnNames.size() );
   pb.setNumRows( (int)rowNames.size() );
   pb.setNumCols( (int)columnNames.size() );
   pb.setColUbAll( upperBounds );
   pb.setColLbAll( lowerBounds );
   pb.setObjAll( coefficients );
   pb.setObjOffset( 0.0 );
   pb.setColIntegralAll( integral );
   pb.setRowRhsAll( rhs );
   pb.setRowLhsAll( lhs );
   pb.addEntryAll( entries );
   pb.setColNameAll( columnNames );
   pb.setProblemName( "matrix for cliques" );
   Problem<double> problem = pb.build();
   return problem;
}
} // namespace papilo
