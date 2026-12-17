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

#include "papilo/presolvers/Probing.hpp"
#include "papilo/external/catch/catch_amalgamated.hpp"
#include "papilo/core/PresolveMethod.hpp"
#include "papilo/core/Problem.hpp"
#include "papilo/core/ProblemBuilder.hpp"

#include <algorithm>
#include <tuple>

using namespace papilo;

/// Collects the emitted reductions as (col, row, newval) triples in a
/// deterministic order. The clique probing loop is parallelised when PaPILO is
/// built with TBB, so the order in which the reductions are appended differs
/// between a TBB and a serial build; sorting makes the expectations below
/// independent of that while still pinning down the exact multiset.
static Vec<std::tuple<int, int, double>>
collectReductions( const Reductions<double>& reductions )
{
   Vec<std::tuple<int, int, double>> collected;
   collected.reserve( reductions.getReductions().size() );
   for( const Reduction<double>& reduction : reductions.getReductions() )
      collected.emplace_back( reduction.col, reduction.row,
                              (double)reduction.newval );
   std::sort( collected.begin(), collected.end() );
   return collected;
}

Problem<double>
setupProblemWithProbing();

Problem<double>
setupProblemWithProbingWithNoBinary();

Problem<double>
setupProblemWithCliqueProbing();

Problem<double>
setupProblemWithCliqueProbingSubstitution();

Problem<double>
setupProblemWithProbingSubstitutionOfInteger();

Problem<double>
setupProblemWithProbingSubstitutionOfInfiniteColumn( double lb_y, bool lb_y_inf,
                                                     double ub_y, bool ub_y_inf,
                                                     double coef_p, double rhs );

TEST_CASE("happy-path-probing", "[presolve]") {
   Num<double> num{};
   double time = 0.0;
   int cause = -1;
   Timer t{time};
   Message msg{};
   Problem<double> problem = setupProblemWithProbing();
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   presolveOptions.dualreds = 0;
   PostsolveStorage<double> postsolve =
         PostsolveStorage<double>(problem, num, presolveOptions);
   ProblemUpdate<double> problemUpdate(problem, postsolve, statistics,
                                       presolveOptions, num, msg);
   Probing<double> presolvingMethod{};
   Reductions<double> reductions{};
   problem.recomputeAllActivities();

   PresolveStatus presolveStatus =
         presolvingMethod.execute(problem, problemUpdate, num, reductions, t, cause);

   REQUIRE(presolveStatus == PresolveStatus::kReduced);
   REQUIRE(reductions.size() == 1);
   REQUIRE(reductions.getReduction( 0 ).col == 1);
   REQUIRE(reductions.getReduction( 0 ).row ==
      papilo::ColReduction::UPPER_BOUND);
   REQUIRE(reductions.getReduction( 0 ).newval == 0);
}


TEST_CASE("failed-path-probing-on-not-binary-variables", "[presolve]") {
   double time = 0.0;
   int cause = -1;
   Timer t{time};
   Num<double> num{};
   Message msg{};
   Problem<double> problem = setupProblemWithProbingWithNoBinary();
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   presolveOptions.dualreds = 0;
   PostsolveStorage<double> postsolve =
         PostsolveStorage<double>(problem, num, presolveOptions);
   ProblemUpdate<double> problemUpdate(problem, postsolve, statistics,
                                       presolveOptions, num, msg);
   Probing<double> presolvingMethod{};
   Reductions<double> reductions{};
   problem.recomputeAllActivities();

   PresolveStatus presolveStatus =
         presolvingMethod.execute(problem, problemUpdate, num, reductions, t, cause);

   REQUIRE(presolveStatus == PresolveStatus::kUnchanged);
}

TEST_CASE("clique-probing-1", "[presolve]") {
   Num<double> num{};
   double time = 0.0;
   int cause = -1;
   Timer t{time};
   Message msg{};
   Problem<double> problem = setupProblemWithCliqueProbing();
   problem.init_clique_table(num);
   assert(problem.getCliqueTable().nCliques() == 3);
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   presolveOptions.dualreds = 0;
   auto postsolve = PostsolveStorage<double>(problem, num, presolveOptions);
   ProblemUpdate<double> problemUpdate(problem, postsolve, statistics,
                                       presolveOptions, num, msg);
   Probing<double> presolvingMethod{};
   Reductions<double> reductions{};
   problem.recomputeAllActivities();

   PresolveStatus presolveStatus =
         presolvingMethod.execute(problem, problemUpdate, num, reductions, t, cause);

   REQUIRE(presolveStatus == PresolveStatus::kReduced);

   // y - v = 0 yields the cliques {y, ~v} and {~y, v} in the clique table, so
   // column 4 can be replaced by column 1, on top of the upper bound change on
   // column 3. With TBB clique probing and probing both find the replacement,
   // whereas the serial clique probing aborts early on such small cliques and
   // only probing finds it. Hence, duplicates are ignored. replaceCol() emits
   // two entries per replacement: (factor, REPLACE, col1) followed by
   // (offset, NONE, col2).
   Vec<std::tuple<int, int, double>> red = collectReductions( reductions );
   red.erase( std::unique( red.begin(), red.end() ), red.end() );
   REQUIRE( red.size() == 3 );

   // col4 = 1 * col1 + 0
   REQUIRE( red[0] == std::make_tuple( 1, (int)ColReduction::NONE, 0.0 ) );
   REQUIRE( red[2] == std::make_tuple( 4, (int)ColReduction::REPLACE, 1.0 ) );

   // upper bound of col3 is tightened to 1
   REQUIRE( red[1] ==
            std::make_tuple( 3, (int)ColReduction::UPPER_BOUND, 1.0 ) );
}


TEST_CASE("clique-probing-2", "[presolve]") {
   Num<double> num{};
   double time = 0.0;
   int cause = -1;
   Timer t{time};
   Message msg{};
   Problem<double> problem = setupProblemWithCliqueProbingSubstitution();
   problem.init_clique_table(num);
   assert(problem.getCliqueTable().nCliques() == 11);
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   presolveOptions.dualreds = 0;
   auto postsolve =
         PostsolveStorage<double>(problem, num, presolveOptions);
   ProblemUpdate<double> problemUpdate(problem, postsolve, statistics,
                                       presolveOptions, num, msg);
   Probing<double> presolvingMethod{};
   Reductions<double> reductions{};
   problem.recomputeAllActivities();

   PresolveStatus presolveStatus =
         presolvingMethod.execute(problem, problemUpdate, num, reductions, t, cause);

   REQUIRE(presolveStatus == PresolveStatus::kReduced);

   // The assertions below hold for both a TBB and a serial build: the two
   // configurations emit exactly the same reductions, only the order differs,
   // which collectReductions() normalises away.
   Vec<std::tuple<int, int, double>> red = collectReductions( reductions );
   REQUIRE( red.size() == 16 );

   // col0 is the offset column of col5 = 1 * col0 + 0, found twice
   REQUIRE( red[0] ==
            std::make_tuple( 0, (int)ColReduction::NONE, 0.0 ) );
   REQUIRE( red[1] ==
            std::make_tuple( 0, (int)ColReduction::NONE, 0.0 ) );

   // upper bound of col1 is tightened to 0
   REQUIRE( red[2] ==
            std::make_tuple( 1, (int)ColReduction::UPPER_BOUND, 0.0 ) );

   // col2 is the offset column of col9 = 1 * col2 + 0, found twice
   REQUIRE( red[3] ==
            std::make_tuple( 2, (int)ColReduction::NONE, 0.0 ) );
   REQUIRE( red[4] ==
            std::make_tuple( 2, (int)ColReduction::NONE, 0.0 ) );

   // upper bound of col3 is tightened to 0
   REQUIRE( red[5] ==
            std::make_tuple( 3, (int)ColReduction::UPPER_BOUND, 0.0 ) );

   // col4 is the offset column of col8 = -1 * col4 + 1, found twice
   REQUIRE( red[6] ==
            std::make_tuple( 4, (int)ColReduction::NONE, 1.0 ) );
   REQUIRE( red[7] ==
            std::make_tuple( 4, (int)ColReduction::NONE, 1.0 ) );

   // col5 = 1 * col0 + 0, found twice
   REQUIRE( red[8] ==
            std::make_tuple( 5, (int)ColReduction::REPLACE, 1.0 ) );
   REQUIRE( red[9] ==
            std::make_tuple( 5, (int)ColReduction::REPLACE, 1.0 ) );

   // lower bound of col6 is tightened to 1
   REQUIRE( red[10] ==
            std::make_tuple( 6, (int)ColReduction::LOWER_BOUND, 1.0 ) );

   // upper bound of col7 is tightened to 0
   REQUIRE( red[11] ==
            std::make_tuple( 7, (int)ColReduction::UPPER_BOUND, 0.0 ) );

   // col8 = -1 * col4 + 1, found twice
   REQUIRE( red[12] ==
            std::make_tuple( 8, (int)ColReduction::REPLACE, -1.0 ) );
   REQUIRE( red[13] ==
            std::make_tuple( 8, (int)ColReduction::REPLACE, -1.0 ) );

   // col9 = 1 * col2 + 0, found twice
   REQUIRE( red[14] ==
            std::make_tuple( 9, (int)ColReduction::REPLACE, 1.0 ) );
   REQUIRE( red[15] ==
            std::make_tuple( 9, (int)ColReduction::REPLACE, 1.0 ) );
}

TEST_CASE( "probing-substitution-of-integer-by-binary", "[presolve]" )
{
   double time = 0.0;
   int cause = -1;
   Timer t{ time };
   Num<double> num{};
   Message msg{};
   Problem<double> problem = setupProblemWithProbingSubstitutionOfInteger();
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   presolveOptions.dualreds = 0;
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   Probing<double> presolvingMethod{};
   Reductions<double> reductions{};
   problem.recomputeAllActivities();

   PresolveStatus presolveStatus =
       presolvingMethod.execute( problem, problemUpdate, num, reductions, t, cause );

   // probing on p yields y = 1 + p; the integer y must be replaced and not the
   // binary p, since the substitution is not invertible in this form
   REQUIRE( presolveStatus == PresolveStatus::kReduced );
   REQUIRE( reductions.size() == 2 );
   REQUIRE( reductions.getReduction( 0 ).row == papilo::ColReduction::REPLACE );
   REQUIRE( reductions.getReduction( 0 ).col == 0 );
   REQUIRE( reductions.getReduction( 0 ).newval == 1 );
   REQUIRE( reductions.getReduction( 1 ).row == papilo::ColReduction::NONE );
   REQUIRE( reductions.getReduction( 1 ).col == 1 );
   REQUIRE( reductions.getReduction( 1 ).newval == 1 );
}

TEST_CASE( "probing-substitution-of-column-with-infinite-bound", "[presolve]" )
{
   // the stored value of the infinite bound of y must not be transferred to p
   struct Instance
   {
      double lb_y;
      bool lb_y_inf;
      double ub_y;
      bool ub_y_inf;
      double coef_p, rhs;
   };
   const Vec<Instance> instances{ // y in (-inf, 1]: y = -1 + 2 * p
                                  { 0, true, 1, false, -2, -1 },
                                  // y in [-1, inf): y = 1 - 2 * p
                                  { -1, false, 0, true, 2, 1 } };

   for( const Instance& i : instances )
   {
      Problem<double> problem =
          setupProblemWithProbingSubstitutionOfInfiniteColumn(
              i.lb_y, i.lb_y_inf, i.ub_y, i.ub_y_inf, i.coef_p, i.rhs );
      double time = 0.0;
      int cause = -1;
      Timer t{ time };
      Num<double> num{};
      Message msg{};
      Statistics statistics{};
      PresolveOptions presolveOptions{};
      presolveOptions.dualreds = 0;
      PostsolveStorage<double> postsolve =
          PostsolveStorage<double>( problem, num, presolveOptions );
      ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                           presolveOptions, num, msg );
      Probing<double> presolvingMethod{};
      Reductions<double> reductions{};
      problem.recomputeAllActivities();
      problemUpdate.checkChangedActivities();

      REQUIRE( presolvingMethod.execute( problem, problemUpdate, num,
                                         reductions, t, cause ) ==
               PresolveStatus::kReduced );
      REQUIRE( reductions.size() == 2 );
      REQUIRE( reductions.getReduction( 0 ).row ==
               papilo::ColReduction::REPLACE );
      REQUIRE( reductions.getReduction( 0 ).col == 0 );

      problemUpdate.setPostponeSubstitutions( false );
      const auto& reds = reductions.getReductions();
      const auto& transaction = reductions.getTransactions()[0];
      auto status = problemUpdate.applyTransaction(
                   reds.data() + transaction.start,
                   reds.data() + transaction.end,
                   ArgumentType::kPrimal );
      REQUIRE( (status == ApplyResult::kApplied) );

      const Vec<ColFlags>& flags = problem.getColFlags();
      REQUIRE( flags[0].test( ColFlag::kSubstituted ) );
      REQUIRE_FALSE( flags[1].test( ColFlag::kFixed ) );
      REQUIRE( problem.getLowerBounds()[1] == 0 );
      REQUIRE( problem.getUpperBounds()[1] == 1 );
   }
}

Problem<double>
setupProblemWithProbing() {
   // x + 2y<=1
   Vec<double> coefficients{1.0, 1.0, 1.0, 1.0};
   Vec<double> upperBounds{1.0, 1.0, 1.0, 1.0};
   Vec<double> lowerBounds{0.0, 0.0, 0.0, 0.0};
   Vec<uint8_t> isIntegral{1, 1, 1, 1};

   Vec<double> rhs{1.0};
   Vec<std::string> rowNames{"A1"};
   Vec<std::string> columnNames{"c1", "c2", "c3", "c4"};
   Vec<std::tuple<int, int, double> > entries{
      std::tuple<int, int, double>{0, 0, 1.0},
      std::tuple<int, int, double>{0, 1, 2.0},
   };

   ProblemBuilder<double> pb;
   pb.reserve(entries.size(), rowNames.size(), columnNames.size());
   pb.setNumRows(rowNames.size());
   pb.setNumCols(columnNames.size());
   pb.setColUbAll(upperBounds);
   pb.setColLbAll(lowerBounds);
   pb.setObjAll(coefficients);
   pb.setObjOffset(0.0);
   pb.setColIntegralAll(isIntegral);
   pb.setRowRhsAll(rhs);
   pb.addEntryAll(entries);
   pb.setColNameAll(columnNames);
   pb.setProblemName("matrix for testing probing");
   Problem<double> problem = pb.build();
   return problem;
}

Problem<double>
setupProblemWithProbingWithNoBinary() {
   // 2x + y <= 1
   // y + z <= 1
   Vec<double> coefficients{1.0, 1.0, 1.0, 1.0};
   Vec<double> upperBounds{4.0, 3.0, 2.0, 3.0};
   Vec<double> lowerBounds{0.0, 0.0, 0.0, 0.0};
   Vec<uint8_t> isIntegral{1, 1, 1, 1};

   Vec<double> rhs{3.0, 3.0};
   Vec<std::string> rowNames{"A1", "A2"};
   Vec<std::string> columnNames{"c1", "c2", "c3", "c4"};
   Vec<std::tuple<int, int, double> > entries{
      std::tuple<int, int, double>{0, 0, 1.0},
      std::tuple<int, int, double>{0, 1, 1.0},
      std::tuple<int, int, double>{1, 1, 1.0},
      std::tuple<int, int, double>{1, 2, 1.0}
   };

   ProblemBuilder<double> pb;
   pb.reserve(entries.size(), rowNames.size(), columnNames.size());
   pb.setNumRows(rowNames.size());
   pb.setNumCols(columnNames.size());
   pb.setColUbAll(upperBounds);
   pb.setColLbAll(lowerBounds);
   pb.setObjAll(coefficients);
   pb.setObjOffset(0.0);
   pb.setColIntegralAll(isIntegral);
   pb.setRowRhsAll(rhs);
   pb.addEntryAll(entries);
   pb.setColNameAll(columnNames);
   pb.setProblemName("matrix for testing probing no binaries");
   Problem<double> problem = pb.build();
   return problem;
}

Problem<double>
setupProblemWithCliqueProbing() {
   // x + y + z <= 1
   // x + w <= 2
   // -x + w <= 1
   // y - v = 0
   Vec<double> coefficients{1.0, 1.0, 1.0, 1.0, 1.0};
   Vec<double> upperBounds{1.0, 1.0, 1.0, 2.0, 1.0};
   Vec<double> lowerBounds{0.0, 0.0, 0.0, 0.0, 0.0};
   Vec<uint8_t> isIntegral{1, 1, 1, 1, 1};

   Vec<double> rhs{1.0, 2.0, 1.0, 0.0};
   Vec<double> lhs{0.0, 0.0, 0.0, 0.0};
   Vec<std::string> rowNames{"A1", "A2", "A3", "A4"};
   Vec<std::string> columnNames{"c1", "c2", "c3", "c4", "c5"};
   Vec<std::tuple<int, int, double> > entries{
      std::tuple<int, int, double>{0, 0, 1.0},
      std::tuple<int, int, double>{0, 1, 1.0},
      std::tuple<int, int, double>{0, 2, 1.0},

      std::tuple<int, int, double>{1, 0, 1.0},
      std::tuple<int, int, double>{1, 3, 1.0},

      std::tuple<int, int, double>{2, 0, -1.0},
      std::tuple<int, int, double>{2, 3, 1.0},

      std::tuple<int, int, double>{3, 1, 1.0},
      std::tuple<int, int, double>{3, 4, -1.0},
   };

   ProblemBuilder<double> pb;
   pb.reserve(entries.size(), rowNames.size(), columnNames.size());
   pb.setNumRows(rowNames.size());
   pb.setNumCols(columnNames.size());
   pb.setColUbAll(upperBounds);
   pb.setColLbAll(lowerBounds);
   pb.setObjAll(coefficients);
   pb.setObjOffset(0.0);
   pb.setColIntegralAll(isIntegral);
   pb.setRowRhsAll(rhs);
   pb.setRowLhsAll(lhs);
   pb.addEntryAll(entries);
   pb.setColNameAll(columnNames);
   pb.setProblemName("matrix for testing clique probing");
   Problem<double> problem = pb.build();
   return problem;
}

Problem<double>
setupProblemWithCliqueProbingSubstitution() {
   // x1 + x2 + x3 + x4 + x5 <= 1
   // x1 - x6 = 0
   // x2 + x7 = 1
   // x3 - x10 = 0
   // x4 - x8 = 0
   // x5 + x9 = 1
   // x1 - x2 + x3 - x4 + x5 - x11 == 0
   // x1 - x2 + x3 - x4 + x5 - x12 == 0
   // x1 - x2 + x3 - x4 + x5 - x13 == 0
   // x1 - x2 + x3 - x4 + x5 - x14 == 0
   // x1 - x2 + x3 - x4 + x5 - x15 == 0
   // x1 - x2 + x3 - x4 + x5 - x16 == 0

   Vec<double> coefficients{1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
   Vec<double> upperBounds{1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
   Vec<double> lowerBounds{0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
   Vec<uint8_t> isIntegral{1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};

   Vec<double> rhs{1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
   Vec<double> lhs{0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
   Vec<std::string> rowNames{"A1", "A2", "A3", "A4", "A5", "A6", "A7", "A8", "A9", "A10", "A11", "A12"};
   Vec<std::string> columnNames{
      "c1", "c2", "c3", "c4", "c5", "c6", "c7", "c8", "c9", "c10", "c11", "c12", "c13", "c14", "c15", "c16"
   };
   Vec<std::tuple<int, int, double> > entries{
      std::tuple<int, int, double>{0, 0, 1.0},
      std::tuple<int, int, double>{0, 1, 1.0},
      std::tuple<int, int, double>{0, 2, 1.0},
      std::tuple<int, int, double>{0, 3, 1.0},
      std::tuple<int, int, double>{0, 4, 1.0},

      std::tuple<int, int, double>{1, 0, 1.0},
      std::tuple<int, int, double>{1, 5, -1.0},

      std::tuple<int, int, double>{2, 1, 1.0},
      std::tuple<int, int, double>{2, 6, 1.0},

      std::tuple<int, int, double>{3, 2, 1.0},
      std::tuple<int, int, double>{3, 9, -1.0},

      std::tuple<int, int, double>{4, 3, 1.0},
      std::tuple<int, int, double>{4, 7, -1.0},

      std::tuple<int, int, double>{5, 4, 1.0},
      std::tuple<int, int, double>{5, 8, 1.0},

      std::tuple<int, int, double>{6, 0, 1.0},
      std::tuple<int, int, double>{6, 1, -1.0},
      std::tuple<int, int, double>{6, 2, 1.0},
      std::tuple<int, int, double>{6, 3, -1.0},
      std::tuple<int, int, double>{6, 4, 1.0},
      std::tuple<int, int, double>{6, 10, -1.0},

      std::tuple<int, int, double>{7, 0, 1.0},
      std::tuple<int, int, double>{7, 1, -1.0},
      std::tuple<int, int, double>{7, 2, 1.0},
      std::tuple<int, int, double>{7, 3, -1.0},
      std::tuple<int, int, double>{7, 4, 1.0},
      std::tuple<int, int, double>{7, 11, -1.0},

      std::tuple<int, int, double>{8, 0, 1.0},
      std::tuple<int, int, double>{8, 1, -1.0},
      std::tuple<int, int, double>{8, 2, 1.0},
      std::tuple<int, int, double>{8, 3, -1.0},
      std::tuple<int, int, double>{8, 4, 1.0},
      std::tuple<int, int, double>{8, 12, -1.0},

      std::tuple<int, int, double>{9, 0, 1.0},
      std::tuple<int, int, double>{9, 1, -1.0},
      std::tuple<int, int, double>{9, 2, 1.0},
      std::tuple<int, int, double>{9, 3, -1.0},
      std::tuple<int, int, double>{9, 4, 1.0},
      std::tuple<int, int, double>{9, 13, -1.0},

      std::tuple<int, int, double>{10, 0, 1.0},
      std::tuple<int, int, double>{10, 1, -1.0},
      std::tuple<int, int, double>{10, 2, 1.0},
      std::tuple<int, int, double>{10, 3, -1.0},
      std::tuple<int, int, double>{10, 4, 1.0},
      std::tuple<int, int, double>{10, 14, -1.0},

      std::tuple<int, int, double>{11, 0, 1.0},
      std::tuple<int, int, double>{11, 1, -1.0},
      std::tuple<int, int, double>{11, 2, 1.0},
      std::tuple<int, int, double>{11, 3, -1.0},
      std::tuple<int, int, double>{11, 4, 1.0},
      std::tuple<int, int, double>{11, 15, -1.0},

   };

   ProblemBuilder<double> pb;
   pb.reserve(entries.size(), rowNames.size(), columnNames.size());
   pb.setNumRows(rowNames.size());
   pb.setNumCols(columnNames.size());
   pb.setColUbAll(upperBounds);
   pb.setColLbAll(lowerBounds);
   pb.setObjAll(coefficients);
   pb.setObjOffset(0.0);
   pb.setColIntegralAll(isIntegral);
   pb.setRowRhsAll(rhs);
   pb.setRowLhsAll(lhs);
   pb.addEntryAll(entries);
   pb.setColNameAll(columnNames);
   pb.setProblemName("matrix for testing clique probing substitutions");
   Problem<double> problem = pb.build();
   return problem;
}

// ---------------------------------------------------------------------------
// clique probing on the clique table: literals of removed or non-binary
// columns have to be filtered before a clique is probed
// ---------------------------------------------------------------------------

struct TestRow
{
   Vec<std::pair<int, double>> entries;
   double lhs;
   double rhs;
   bool lhsinf;
   bool rhsinf;
};

static Problem<double>
setupBinaryProblem( const Vec<double>& lowerBounds,
                    const Vec<double>& upperBounds, const Vec<TestRow>& rows )
{
   const int ncols = static_cast<int>( lowerBounds.size() );
   const int nrows = static_cast<int>( rows.size() );
   Vec<std::tuple<int, int, double>> entries;
   Vec<double> lhs;
   Vec<double> rhs;
   for( int r = 0; r < nrows; ++r )
   {
      for( const auto& e : rows[r].entries )
         entries.emplace_back( r, e.first, e.second );
      lhs.push_back( rows[r].lhs );
      rhs.push_back( rows[r].rhs );
   }
   Vec<std::string> columnNames;
   for( int c = 0; c < ncols; ++c )
      columnNames.push_back( "c" + std::to_string( c + 1 ) );

   ProblemBuilder<double> pb;
   pb.reserve( static_cast<int>( entries.size() ), nrows, ncols );
   pb.setNumRows( nrows );
   pb.setNumCols( ncols );
   pb.setColUbAll( upperBounds );
   pb.setColLbAll( lowerBounds );
   pb.setObjAll( Vec<double>( ncols, 1.0 ) );
   pb.setObjOffset( 0.0 );
   pb.setColIntegralAll( Vec<uint8_t>( ncols, 1 ) );
   pb.setRowRhsAll( rhs );
   pb.setRowLhsAll( lhs );
   for( int r = 0; r < nrows; ++r )
   {
      pb.setRowLhsInf( r, rows[r].lhsinf );
      pb.setRowRhsInf( r, rows[r].rhsinf );
   }
   pb.addEntryAll( entries );
   pb.setColNameAll( columnNames );
   pb.setProblemName( "matrix for testing clique probing on the clique table" );
   return pb.build();
}

static PresolveStatus
runProbing( Problem<double>& problem, Reductions<double>& reductions )
{
   Num<double> num{};
   double time = 0.0;
   int cause = -1;
   Timer t{ time };
   Message msg{};
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   presolveOptions.dualreds = 0;
   auto postsolve = PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   Probing<double> presolvingMethod{};
   presolvingMethod.initialize( problem, presolveOptions );
   problem.recomputeAllActivities();
   return presolvingMethod.execute( problem, problemUpdate, num, reductions, t,
                                    cause );
}

static bool
hasReduction( Reductions<double>& reductions, int col, int row, double val )
{
   for( int i = 0; i < static_cast<int>( reductions.size() ); ++i )
   {
      const auto& red = reductions.getReduction( i );
      if( red.col == col && red.row == row && red.newval == val )
         return true;
   }
   return false;
}

static bool
hasReductionOnCol( Reductions<double>& reductions, int col )
{
   for( int i = 0; i < static_cast<int>( reductions.size() ); ++i )
      if( reductions.getReduction( i ).col == col )
         return true;
   return false;
}

// x + y + z <= 1
// x + w <= 2
// -x + w <= 1
// x, y, z binary, w in [0,2]
static Vec<TestRow>
cliqueProbingRows()
{
   return { { { { 0, 1.0 }, { 1, 1.0 }, { 2, 1.0 } }, 0.0, 1.0, true, false },
            { { { 0, 1.0 }, { 3, 1.0 } }, 0.0, 2.0, true, false },
            { { { 0, -1.0 }, { 3, 1.0 } }, 0.0, 1.0, true, false } };
}

TEST_CASE( "clique-probing-fixed-column-in-clique-table", "[presolve]" )
{
   Num<double> num{};
   Problem<double> problem =
       setupBinaryProblem( { 0, 0, 0, 0 }, { 1, 1, 1, 2 }, cliqueProbingRows() );
   problem.init_clique_table( num );
   REQUIRE( problem.getCliqueTable().nCliques() == 1 );
   REQUIRE( problem.getCliqueTable().getClique( 0 ).size() == 3 );

   // z is fixed after the clique table was built, hence the clique still
   // contains z and the literal has to be filtered before probing the clique
   problem.getUpperBounds()[2] = 0;

   Reductions<double> reductions{};
   PresolveStatus presolveStatus = runProbing( problem, reductions );

   REQUIRE( presolveStatus == PresolveStatus::kReduced );
   REQUIRE( reductions.size() == 1 );
   REQUIRE( hasReduction( reductions, 3, ColReduction::UPPER_BOUND, 1 ) );
}

TEST_CASE( "clique-probing-removed-column-in-clique-table", "[presolve]" )
{
   Num<double> num{};
   Problem<double> problem =
       setupBinaryProblem( { 0, 0, 0, 0 }, { 1, 1, 1, 2 }, cliqueProbingRows() );
   problem.init_clique_table( num );
   REQUIRE( problem.getCliqueTable().nCliques() == 1 );

   // z is removed from the clique table but its literal is only dropped in the
   // next compress
   problem.notify_CliqueTable_about_substituted_column( 2 );
   REQUIRE( problem.getCliqueTable().isColumnRemoved( 2 ) );
   REQUIRE( problem.getCliqueTable().getClique( 0 ).size() == 3 );

   Reductions<double> reductions{};
   PresolveStatus presolveStatus = runProbing( problem, reductions );

   REQUIRE( presolveStatus == PresolveStatus::kReduced );
   REQUIRE( reductions.size() == 1 );
   REQUIRE( hasReduction( reductions, 3, ColReduction::UPPER_BOUND, 1 ) );
   REQUIRE( !hasReductionOnCol( reductions, 2 ) );
}

TEST_CASE( "clique-probing-clique-shrinks-to-single-literal", "[presolve]" )
{
   Num<double> num{};
   Problem<double> problem =
       setupBinaryProblem( { 0, 0, 0, 0 }, { 1, 1, 1, 2 }, cliqueProbingRows() );
   problem.init_clique_table( num );
   REQUIRE( problem.getCliqueTable().nCliques() == 1 );

   // after filtering y and z only x is left, hence the clique is not probed;
   // the bound on w is still found by probing x
   problem.getUpperBounds()[1] = 0;
   problem.getUpperBounds()[2] = 0;

   Reductions<double> reductions{};
   PresolveStatus presolveStatus = runProbing( problem, reductions );

   REQUIRE( presolveStatus == PresolveStatus::kReduced );
   REQUIRE( reductions.size() == 1 );
   REQUIRE( hasReduction( reductions, 3, ColReduction::UPPER_BOUND, 1 ) );
}

TEST_CASE( "clique-probing-equation-with-removed-column-is-no-equation",
           "[presolve]" )
{
   // x + y + z = 1
   // x + w <= 1
   // y + w <= 1
   Num<double> num{};
   Vec<TestRow> rows{
       { { { 0, 1.0 }, { 1, 1.0 }, { 2, 1.0 } }, 1.0, 1.0, false, false },
       { { { 0, 1.0 }, { 3, 1.0 } }, 0.0, 1.0, true, false },
       { { { 1, 1.0 }, { 3, 1.0 } }, 0.0, 1.0, true, false } };
   Problem<double> problem =
       setupBinaryProblem( { 0, 0, 0, 0 }, { 1, 1, 1, 1 }, rows );
   problem.init_clique_table( num );
   REQUIRE( problem.getCliqueTable().nCliques() == 3 );
   REQUIRE( problem.getCliqueTable().cliqueIsEqual( 0 ) );

   // without z the clique {x, y} is no equation anymore: if it was probed as
   // equation, x = 1 and y = 1 both imply w = 0, which is wrong for z = 1
   problem.notify_CliqueTable_about_substituted_column( 2 );

   Reductions<double> reductions{};
   PresolveStatus presolveStatus = runProbing( problem, reductions );

   REQUIRE( presolveStatus == PresolveStatus::kUnchanged );
   REQUIRE( !hasReductionOnCol( reductions, 3 ) );
}

TEST_CASE( "clique-probing-negated-literals", "[presolve]" )
{
   // x + y >= 1     -> clique {~x, ~y}
   // w - x <= 0     -> clique {~x, w}
   // w - y <= 0     -> clique {~y, w}
   // x + y + w <= 2
   Num<double> num{};
   Vec<TestRow> rows{ { { { 0, 1.0 }, { 1, 1.0 } }, 1.0, 0.0, false, true },
                      { { { 2, 1.0 }, { 0, -1.0 } }, 0.0, 0.0, true, false },
                      { { { 2, 1.0 }, { 1, -1.0 } }, 0.0, 0.0, true, false },
                      { { { 0, 1.0 }, { 1, 1.0 }, { 2, 1.0 } }, 0.0, 2.0, true,
                        false } };
   Problem<double> problem = setupBinaryProblem( { 0, 0, 0 }, { 1, 1, 1 }, rows );
   problem.init_clique_table( num );
   const CliqueTable& cliqueTable = problem.getCliqueTable();
   REQUIRE( cliqueTable.nCliques() == 3 );
   const auto clique = cliqueTable.getClique( 0 );
   REQUIRE( clique.size() == 2 );
   REQUIRE( clique[0] == negLit( 0, 3 ) );
   REQUIRE( clique[1] == negLit( 1, 3 ) );

   Reductions<double> reductions{};
   PresolveStatus presolveStatus = runProbing( problem, reductions );

   // x = 0 or y = 0 implies w = 0, and x = y = 1 implies w = 0 by the last row
   REQUIRE( presolveStatus == PresolveStatus::kReduced );
   REQUIRE( reductions.size() == 1 );
   REQUIRE( hasReduction( reductions, 2, ColReduction::UPPER_BOUND, 0 ) );
}

TEST_CASE( "clique-probing-removed-column-is-ignored", "[presolve]" )
{
   // x + y <= 1
   // x + w <= 1
   // y + w <= 1
   // z + w <= 1
   Vec<TestRow> rows{ { { { 0, 1.0 }, { 1, 1.0 } }, 0.0, 1.0, true, false },
                      { { { 0, 1.0 }, { 3, 1.0 } }, 0.0, 1.0, true, false },
                      { { { 1, 1.0 }, { 3, 1.0 } }, 0.0, 1.0, true, false },
                      { { { 2, 1.0 }, { 3, 1.0 } }, 0.0, 1.0, true, false } };
   Problem<double> problem =
       setupBinaryProblem( { 0, 0, 0, 0 }, { 1, 1, 1, 1 }, rows );

   // the clique x + y + z = 1 is outdated since z changed its meaning and is
   // removed from the clique table. If z was still probed, x = 1, y = 1 and
   // z = 1 would all imply w = 0, which is wrong for x = y = z = 0
   CliqueTable cliqueTable;
   cliqueTable.setNcols( 4 );
   cliqueTable.add( { posLit( 0, 4 ), posLit( 1, 4 ), posLit( 2, 4 ) }, true,
                    -1 );
   cliqueTable.constructLitWiseRepr();
   cliqueTable.removeColumn( 2 );
   problem.setCliqueTable( std::move( cliqueTable ) );

   Reductions<double> reductions{};
   PresolveStatus presolveStatus = runProbing( problem, reductions );

   REQUIRE( presolveStatus == PresolveStatus::kUnchanged );
   REQUIRE( !hasReductionOnCol( reductions, 3 ) );
}

TEST_CASE( "clique-probing-tightens-knapsack-row", "[presolve]" )
{
   // 3x + 3y + 3z + w <= 5   -> clique {x, y, z}
   // x + y + z + u >= 1
   // u - x <= 0
   // probing the clique {x, y, z} shows that one of x, y, z has to be 1, since
   // x = y = z = 0 implies u = 1 and hence x = 1. The knapsack row can not be
   // changed to an equation, but its activity is at least 3
   Num<double> num{};
   Vec<TestRow> rows{
       { { { 0, 3.0 }, { 1, 3.0 }, { 2, 3.0 }, { 3, 1.0 } }, 0.0, 5.0, true,
         false },
       { { { 0, 1.0 }, { 1, 1.0 }, { 2, 1.0 }, { 4, 1.0 } }, 1.0, 0.0, false,
         true },
       { { { 4, 1.0 }, { 0, -1.0 } }, 0.0, 0.0, true, false } };
   Problem<double> problem =
       setupBinaryProblem( { 0, 0, 0, 0, 0 }, { 1, 1, 1, 1, 1 }, rows );
   problem.init_clique_table( num );

   Reductions<double> reductions{};
   PresolveStatus presolveStatus = runProbing( problem, reductions );

   REQUIRE( presolveStatus == PresolveStatus::kReduced );
   REQUIRE( hasReduction( reductions, RowReduction::LHS, 0, 3 ) );
   REQUIRE( !hasReduction( reductions, RowReduction::RHS, 0, 3 ) );
}

TEST_CASE( "clique-probing-upgrades-clique-to-equation", "[presolve]" )
{
   // same problem as in clique-probing-tightens-knapsack-row: probing the
   // clique {x, y, z} shows that exactly one of x, y, z is 1, hence the clique
   // is upgraded to an equation in the clique table
   Num<double> num{};
   Vec<TestRow> rows{
       { { { 0, 3.0 }, { 1, 3.0 }, { 2, 3.0 }, { 3, 1.0 } }, 0.0, 5.0, true,
         false },
       { { { 0, 1.0 }, { 1, 1.0 }, { 2, 1.0 }, { 4, 1.0 } }, 1.0, 0.0, false,
         true },
       { { { 4, 1.0 }, { 0, -1.0 } }, 0.0, 0.0, true, false } };
   Problem<double> problem =
       setupBinaryProblem( { 0, 0, 0, 0, 0 }, { 1, 1, 1, 1, 1 }, rows );
   problem.init_clique_table( num );

   const CliqueTable& cliqueTable = problem.getCliqueTable();
   int knapsackclique = -1;
   for( int cl = 0; cl < cliqueTable.nCliques(); ++cl )
      if( cliqueTable.get_corresponding_row( cl ) == 0 &&
          cliqueTable.getClique( cl ).size() == 3 )
         knapsackclique = cl;
   REQUIRE( knapsackclique >= 0 );
   REQUIRE( !cliqueTable.cliqueIsEqual( knapsackclique ) );

   Reductions<double> reductions{};
   runProbing( problem, reductions );

   REQUIRE( cliqueTable.cliqueIsEqual( knapsackclique ) );
}

Problem<double>
setupProblemWithProbingSubstitutionOfInteger()
{
   // y - p = 1
   // y integer in [1,2], p binary
   Vec<double> coefficients{ 1.0, 1.0 };
   Vec<double> upperBounds{ 2.0, 1.0 };
   Vec<double> lowerBounds{ 1.0, 0.0 };
   Vec<uint8_t> isIntegral{ 1, 1 };

   Vec<double> rhs{ 1.0 };
   Vec<double> lhs{ 1.0 };
   Vec<std::string> rowNames{ "A1" };
   Vec<std::string> columnNames{ "y", "p" };
   Vec<std::tuple<int, int, double>> entries{
       std::tuple<int, int, double>{ 0, 0, 1.0 },
       std::tuple<int, int, double>{ 0, 1, -1.0 } };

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
   pb.setRowLhsAll( lhs );
   pb.addEntryAll( entries );
   pb.setColNameAll( columnNames );
   pb.setProblemName( "matrix for testing probing substitution of integer" );
   Problem<double> problem = pb.build();
   return problem;
}

Problem<double>
setupProblemWithProbingSubstitutionOfInfiniteColumn( double lb_y, bool lb_y_inf,
                                                     double ub_y, bool ub_y_inf,
                                                     double coef_p, double rhs )
{
   // y + coef_p * p = rhs
   // -100 <= y + p + z <= 100
   // y integer in [lb_y, ub_y], p binary, z continuous
   ProblemBuilder<double> pb;
   pb.reserve( 5, 2, 3 );
   pb.setNumRows( 2 );
   pb.setNumCols( 3 );
   pb.setColLbAll( Vec<double>{ lb_y, 0.0, 0.0 } );
   pb.setColUbAll( Vec<double>{ ub_y, 1.0, 10.0 } );
   pb.setColLbInf( 0, lb_y_inf );
   pb.setColUbInf( 0, ub_y_inf );
   pb.setObjAll( Vec<double>{ 1.0, 1.0, 1.0 } );
   pb.setObjOffset( 0.0 );
   pb.setColIntegralAll( Vec<uint8_t>{ 1, 1, 0 } );
   pb.setRowRhsAll( Vec<double>{ rhs, 100.0 } );
   pb.setRowLhsAll( Vec<double>{ rhs, -100.0 } );
   pb.addEntryAll( Vec<std::tuple<int, int, double>>{ { 0, 0, 1.0 },
                                                      { 0, 1, coef_p },
                                                      { 1, 0, 1.0 },
                                                      { 1, 1, 1.0 },
                                                      { 1, 2, 1.0 } } );
   pb.setColNameAll( Vec<std::string>{ "y", "p", "z" } );
   pb.setProblemName( "matrix for testing probing substitution with infinite "
                      "bound" );
   return pb.build();
}
