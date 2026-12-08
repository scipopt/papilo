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
setupProblemWithCliques(Vec<double>& rhs, Vec<double>& lhs, Vec<double>& upperBounds, Vec<double>& lowerBounds, Vec<std::tuple<int, int, double>>& entries, Vec<uint8_t>& integral);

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

TEST_CASE( "substitute-variable-in-objective-updates-offset", "[core]" )
{
   // min 3x + y  s.t.  2x + y = 4; substituting x = 2 - y/2 yields 6 - y/2
   ProblemBuilder<double> builder;
   builder.setNumRows( 1 );
   builder.setNumCols( 2 );
   builder.setObjAll( { 3.0, 1.0 } );
   builder.setColLbAll( { 0.0, 0.0 } );
   builder.setColUbAll( { 10.0, 10.0 } );
   builder.setRowLhs( 0, 4.0 );
   builder.setRowRhs( 0, 4.0 );
   builder.addEntryAll( { { 0, 0, 2.0 }, { 0, 1, 1.0 } } );
   Problem<double> problem = builder.build();
   problem.substituteVarInObj( Num<double>{}, 0, 0 );
   REQUIRE( problem.getObjective().coefficients[0] == 0.0 );
   REQUIRE( problem.getObjective().coefficients[1] == -0.5 );
   REQUIRE( problem.getObjective().offset == 6.0 );
}

TEST_CASE( "clique-detection-1", "[core]") {
   Vec<std::tuple<int, int, double>> entries{
      // x + y - z <= 1, z in [-1,1]
      // z can take value 1 and relax the constraint:
      // x + y - 1 <= 1  -> x + y <= 2
      // Therefore x and y can both be 1 -> no clique
      std::tuple<int, int, double>{ 0, 0, 1.0 },
      std::tuple<int, int, double>{ 0, 1, 1.0 },
      std::tuple<int, int, double>{ 0, 2, -1.0 },
   };
   Vec<uint8_t> integral{1,1,1};
   Vec<double> lb{0,0,-1};
   Vec<double> ub{1,1,1};
   Vec<double> rhs{1};
   Vec<double> lhs{-10};
   auto problem = setupProblemWithCliques(rhs, lhs, ub, lb, entries, integral);
   problem.init_clique_table({});
   REQUIRE(problem.getCliqueTable().nCliques() == 0);
}

TEST_CASE( "clique-detection-2", "[core]") {
   Vec<std::tuple<int, int, double>> entries{
      // 1.5x + 2y + z <= 2, z in [0,5]
      // z has a positive coefficient, therefore the best relaxation is z = 0:
      // 1.5x + 2y <= 2
      // 1.5 + 2 > 2, hence x and y cannot both be 1
      // -> clique {x,y}
      std::tuple<int, int, double>{ 0, 0, 1.5 },
      std::tuple<int, int, double>{ 0, 1, 2.0 },
      std::tuple<int, int, double>{ 0, 2, 1 },
   };
   Vec<uint8_t> integral{1,1,1};
   Vec<double> lb{0,0,0};
   Vec<double> ub{1,1,5};
   Vec<double> rhs{2};
   Vec<double> lhs{-10};
   auto problem = setupProblemWithCliques(rhs, lhs, ub, lb, entries, integral);
   problem.init_clique_table({});
   REQUIRE(problem.getCliqueTable().nCliques() == 1);
   REQUIRE(problem.getCliqueTable().getClique(0).size() == 2);
   REQUIRE(problem.getCliqueTable().getClique(0)[0] == 1);
   REQUIRE(problem.getCliqueTable().getClique(0)[1] == 0);
   REQUIRE(problem.getCliqueTable().get_corresponding_row(0) == 0);
}

TEST_CASE( "clique-detection-3", "[core]") {
   Vec<std::tuple<int, int, double>> entries{
      // x + 0.5y - b <= 1, b in [0,1]
      // Best relaxation: b = 1
      // x + 0.5y - 1 <= 1 -> x + 0.5y <= 2
      // x = y = 1 is feasible
      // -> no clique
      std::tuple<int, int, double>{ 0, 0, 1 },
      std::tuple<int, int, double>{ 0, 1, 0.5 },
      std::tuple<int, int, double>{ 0, 2, -1 },
   };
   Vec<uint8_t> integral{1,1,1};
   Vec<double> lb{0,0,0};
   Vec<double> ub{1,1,1};
   Vec<double> rhs{1};
   Vec<double> lhs{-10};
   auto problem = setupProblemWithCliques(rhs, lhs, ub, lb, entries, integral);
   problem.init_clique_table({});
   REQUIRE(problem.getCliqueTable().nCliques() == 0);
}

TEST_CASE( "clique-detection-4", "[core]") {
   Vec<std::tuple<int, int, double>> entries{
      // x + y + d <= 1, d in [0,1]
      // Best relaxation: d = 0
      // x + y <= 1
      // -> clique {x,y}
      std::tuple<int, int, double>{ 0, 0, 1 },
      std::tuple<int, int, double>{ 0, 1, 1 },
      std::tuple<int, int, double>{ 0, 2, 1 },
   };
   Vec<uint8_t> integral{1,1,1};
   Vec<double> lb{0,0,0};
   Vec<double> ub{1,1,1};
   Vec<double> rhs{1};
   Vec<double> lhs{-10};
   auto problem = setupProblemWithCliques(rhs, lhs, ub, lb, entries, integral);
   problem.init_clique_table({});
   REQUIRE(problem.getCliqueTable().nCliques() == 1);
   REQUIRE(problem.getCliqueTable().getClique(0).size() == 3);
   REQUIRE(problem.getCliqueTable().getClique(0)[0] == 0);
   REQUIRE(problem.getCliqueTable().getClique(0)[1] == 1);
   REQUIRE(problem.getCliqueTable().getClique(0)[2] == 2);
   REQUIRE(problem.getCliqueTable().get_corresponding_row(0) == 0);
}

TEST_CASE( "clique-detection-5", "[core]") {
   Vec<std::tuple<int, int, double>> entries{
      // x - y <= 0
      // -> clique x, not y
      std::tuple<int, int, double>{ 0, 0, 1 },
      std::tuple<int, int, double>{ 0, 1, -1 },
   };
   Vec<uint8_t> integral{1,1};
   Vec<double> lb{0,0};
   Vec<double> ub{1,1};
   Vec<double> rhs{-1};
   Vec<double> lhs{-10};

   auto problem = setupProblemWithCliques(rhs, lhs, ub, lb, entries, integral);
   problem.init_clique_table({});

   REQUIRE(problem.getCliqueTable().nCliques() == 1);
}


TEST_CASE( "clique-detection-6", "[core]") {
   Vec<std::tuple<int, int, double>> entries{
      // x + y + z <= 2
      // only forbids all three variables being one
      // no pairwise conflict
      std::tuple<int, int, double>{0,0,1},
      std::tuple<int, int, double>{0,1,1},
      std::tuple<int, int, double>{0,2,1},
   };
   Vec<uint8_t> integral{1,1,1};
   Vec<double> lb{0,0,0};
   Vec<double> ub{1,1,1};
   Vec<double> rhs{2};
   Vec<double> lhs{-10};

   auto problem = setupProblemWithCliques(rhs, lhs, ub, lb, entries, integral);
   problem.init_clique_table({});

   REQUIRE(problem.getCliqueTable().nCliques() == 0);
}


TEST_CASE( "clique-detection-7", "[core]") {
   Vec<std::tuple<int, int, double>> entries{
      // x + y <= 1
      std::tuple<int, int, double>{0,0,1},
      std::tuple<int, int, double>{0,1,1},

      // z + w <= 1
      std::tuple<int, int, double>{1,2,1},
      std::tuple<int, int, double>{1,3,1},
   };

   Vec<uint8_t> integral{1,1,1,1};
   Vec<double> lb{0,0,0,0};
   Vec<double> ub{1,1,1,1};
   Vec<double> rhs{1,1};
   Vec<double> lhs{-10,-10};

   auto problem = setupProblemWithCliques(rhs, lhs, ub, lb, entries, integral);
   problem.init_clique_table({});

   REQUIRE(problem.getCliqueTable().nCliques() == 2);
}


TEST_CASE( "clique-detection-8", "[core]") {
   Vec<std::tuple<int, int, double>> entries{
      // x + y <= 1
      std::tuple<int, int, double>{0,0,1},
      std::tuple<int, int, double>{0,1,1},
   };

   // y is integer but not binary
   Vec<uint8_t> integral{1,1};
   Vec<double> lb{0,0};
   Vec<double> ub{1,2};
   Vec<double> rhs{1};
   Vec<double> lhs{-10};

   auto problem = setupProblemWithCliques(rhs, lhs, ub, lb, entries, integral);
   problem.init_clique_table({});

   REQUIRE(problem.getCliqueTable().nCliques() == 0);
}


TEST_CASE( "clique-detection-9", "[core]") {
   Vec<std::tuple<int, int, double>> entries{
      // 0.5x + 0.5y <= 0.99
      // x=y=1 gives 1 > 0.99
      // -> clique
      std::tuple<int, int, double>{0,0,0.5},
      std::tuple<int, int, double>{0,1,0.5},
   };

   Vec<uint8_t> integral{1,1};
   Vec<double> lb{0,0};
   Vec<double> ub{1,1};
   Vec<double> rhs{0.99};
   Vec<double> lhs{-10};

   auto problem = setupProblemWithCliques(rhs, lhs, ub, lb, entries, integral);
   problem.init_clique_table({});

   REQUIRE(problem.getCliqueTable().nCliques() == 1);
}


TEST_CASE( "clique-detection-10", "[core]") {
   Vec<std::tuple<int, int, double>> entries{
      // x + y <= 1
      // continuous variables should not create cliques
      std::tuple<int, int, double>{0,0,1},
      std::tuple<int, int, double>{0,1,1},
   };

   Vec<uint8_t> integral{0,0};
   Vec<double> lb{0,0};
   Vec<double> ub{1,1};
   Vec<double> rhs{1};
   Vec<double> lhs{-10};

   auto problem = setupProblemWithCliques(rhs, lhs, ub, lb, entries, integral);
   problem.init_clique_table({});

   REQUIRE(problem.getCliqueTable().nCliques() == 0);
}


TEST_CASE( "clique-detection-11", "[core]") {
   Vec<std::tuple<int, int, double>> entries{
      // x1+x2+x3+x4 <= 1
      // all variables mutually exclusive
      std::tuple<int, int, double>{0,0,1},
      std::tuple<int, int, double>{0,1,1},
      std::tuple<int, int, double>{0,2,1},
      std::tuple<int, int, double>{0,3,1},
   };

   Vec<uint8_t> integral{1,1,1,1};
   Vec<double> lb{0,0,0,0};
   Vec<double> ub{1,1,1,1};
   Vec<double> rhs{1};
   Vec<double> lhs{-10};

   auto problem = setupProblemWithCliques(rhs, lhs, ub, lb, entries, integral);
   problem.init_clique_table({});

   REQUIRE(problem.getCliqueTable().nCliques() == 1);
   REQUIRE(problem.getCliqueTable().getClique(0).size() == 4);
}

TEST_CASE( "clique-detection-limit", "[core]") {
   // 10 x0 + 9 x1 + ... + 1 x9 <= 10.5
   // -> cliques of size 6, 5, 4, 3 and 2, the largest has to be stored first
   Vec<std::tuple<int, int, double>> entries;
   for( int i = 0; i < 10; ++i )
      entries.emplace_back( 0, i, 10.0 - i );

   Vec<uint8_t> integral( 10, 1 );
   Vec<double> lb( 10, 0.0 );
   Vec<double> ub( 10, 1.0 );
   Vec<double> rhs{10.5};
   Vec<double> lhs{-100};

   auto extract = [&]( double factor ) {
      auto problem = setupProblemWithCliques(rhs, lhs, ub, lb, entries, integral);
      problem.init_clique_table({}, factor);
      const auto& table = problem.getCliqueTable();
      Vec<Vec<int>> cliques;
      for( int i = 0; i < table.nCliques(); ++i )
      {
         const auto clique = table.getClique( i );
         cliques.emplace_back( clique.begin(), clique.end() );
      }
      return cliques;
   };

   const Vec<Vec<int>> all{ { 0, 1, 2, 3, 4, 5 },
                            { 0, 1, 2, 3, 6 },
                            { 0, 1, 2, 7 },
                            { 0, 1, 8 },
                            { 0, 9 } };

   REQUIRE( extract( 100.0 ) == all );
   // the largest clique is always stored
   REQUIRE( extract( 0.0 ) == Vec<Vec<int>>{ all[0] } );
   // stop as soon as more than 10 nonzeros are stored
   REQUIRE( extract( 1.0 ) == Vec<Vec<int>>{ all[0], all[1] } );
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
setupProblemWithCliques(Vec<double>& rhs, Vec<double>& lhs, Vec<double>& upperBounds, Vec<double>& lowerBounds, Vec<std::tuple<int, int, double>>& entries, Vec<uint8_t>& integral)
{
   Num<double> num{};
   const Vec<double> coefficients(upperBounds.size());
   Vec<std::string> rowNames(rhs.size(), "");
   Vec<std::string> columnNames(upperBounds.size(), "");
   // const Vec<double> rhs{ 1.0, 2.0, 2.0, 1.0, 1.0, 1.0, 1.0 };
   // const Vec<double> lhs{ -10.0, -10.0, -10.0, -10.0, -10.0, -10.0, -10 };
   // const Vec<double> upperBounds{ 1.0, 1.0, 1.0, 5.0, 1.0, 0.0, 1.0 };
   // const Vec<double> lowerBounds{ 0.0, 0.0, -1.0, 0.0, 0.0, -5.0, 0.0 };
   // Vec<uint8_t> integral = Vec<uint8_t>{ 1, 1, 1, 1, 0, 1, 1 };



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

TEST_CASE( "transaction-makes-space-for-new-entries", "[core]" )
{
   // the row x0 + x1 <= 1 has space for a few more entries; the second row
   // gives each column an entry and so space for more
   const int ncols = 10;
   Vec<std::tuple<int, int, double>> entries{ { 0, 0, 1.0 }, { 0, 1, 1.0 } };
   for( int col = 0; col < ncols; ++col )
      entries.emplace_back( 1, col, 1.0 );
   auto build = [&]()
   {
      ProblemBuilder<double> problemBuilder;
      problemBuilder.setNumRows( 2 );
      problemBuilder.setNumCols( ncols );
      problemBuilder.setColLbAll( Vec<double>( ncols, 0.0 ) );
      problemBuilder.setColUbAll( Vec<double>( ncols, 1.0 ) );
      problemBuilder.setColIntegralAll( Vec<uint8_t>( ncols, 1 ) );
      problemBuilder.setObjAll( Vec<double>( ncols, -1.0 ) );
      problemBuilder.setRowLhsInfAll( { 1, 1 } );
      problemBuilder.setRowRhsAll( { 1.0, 5.0 } );
      problemBuilder.addEntryAll( entries );
      Problem<double> problem = problemBuilder.build();
      problem.recomputeAllActivities();
      return problem;
   };

   // a transaction that adds all other columns to the first row
   Reductions<double> reductions{};
   {
      TransactionGuard<double> tg{ reductions };
      reductions.changeRowRHS( 0, 2.0 );
      for( int col = 2; col < ncols; ++col )
         reductions.changeMatrixEntry( 0, col, 1.0 );
   }
   const auto& tx = reductions.getTransactions()[0];
   const Reduction<double>* first =
       reductions.getReductions().data() + tx.start;
   const Reduction<double>* last = reductions.getReductions().data() + tx.end;

   Num<double> num{};
   Message msg{};
   Statistics statistics{};

   for( int maxshift : { 10, 0 } )
   {
      // the row has not enough space; the transaction is applied after
      // shifting the second row, or without shifting after reallocating
      Problem<double> problem = build();
      const auto& ranges = problem.getConstraintMatrix().getRangeInfo().first;
      REQUIRE( ranges[1].start - ranges[0].end < ncols - 2 );
      PresolveOptions presolveOptions{};
      presolveOptions.maxshiftperrow = maxshift;
      PostsolveStorage<double> postsolve{ problem, num, presolveOptions };
      ProblemUpdate<double> problemUpdate{
          problem, postsolve, statistics, presolveOptions, num, msg };
      REQUIRE( problemUpdate.applyTransaction( first, last,
                                               ArgumentType::kPrimal ) ==
               ApplyResult::kApplied );
      REQUIRE( problem.getConstraintMatrix().getRowSizes()[0] == ncols );
      REQUIRE( problem.getConstraintMatrix().getRowSizes()[1] == ncols );
      REQUIRE( problem.getConstraintMatrix().getRightHandSides()[0] == 2.0 );
      for( int col = 0; col < ncols; ++col )
         REQUIRE( problem.getConstraintMatrix().getColSizes()[col] == 2 );
   }

   {
      // a new entry in an inactive column is rejected
      Problem<double> problem = build();
      PresolveOptions presolveOptions{};
      PostsolveStorage<double> postsolve{ problem, num, presolveOptions };
      ProblemUpdate<double> problemUpdate{
          problem, postsolve, statistics, presolveOptions, num, msg };
      problem.getColFlags()[5].set( ColFlag::kFixed );
      REQUIRE( problemUpdate.applyTransaction( first, last,
                                               ArgumentType::kPrimal ) ==
               ApplyResult::kRejected );
      REQUIRE( problem.getConstraintMatrix().getRowSizes()[0] == 2 );
   }

   {
      // space for all reductions at once skips the inactive column: the
      // first row gets space for the 7 other new entries
      Problem<double> problem = build();
      PresolveOptions presolveOptions{};
      presolveOptions.maxshiftperrow = 0;
      PostsolveStorage<double> postsolve{ problem, num, presolveOptions };
      ProblemUpdate<double> problemUpdate{
          problem, postsolve, statistics, presolveOptions, num, msg };
      problem.getColFlags()[5].set( ColFlag::kFixed );
      REQUIRE( !problemUpdate.makeSpaceForNewEntries( first, last, true ) );
      const auto& matrix = problem.getConstraintMatrix();
      const auto& ranges = matrix.getRangeInfo().first;
      REQUIRE( ranges[1].start - ranges[0].end >= ncols - 3 );
      REQUIRE( matrix.getRowSizes()[0] == 2 );
   }
}

} // namespace papilo
