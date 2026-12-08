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

#include "papilo/presolvers/Sparsify.hpp"
#include "papilo/external/catch/catch_amalgamated.hpp"
#include "papilo/core/PresolveMethod.hpp"
#include "papilo/core/Problem.hpp"
#include "papilo/core/ProblemBuilder.hpp"

using namespace papilo;

Problem<double>
setupProblemWithSparsify();

Problem<double>
setupProblemWithSparsify2Equalities();

Problem<double>
setupProblemForSparsifyWithOneMiss( uint8_t binary );

Problem<double>
setupProblemForSparsifyWithOneMiss_2( uint8_t binary );

Problem<double>
setupProblemForSparsifyWithContinuousVariableMissTwo();

Problem<double>
setupProblemForSparsifyWithSmallCoefficients( double coef1, double coef2 );

TEST_CASE( "happy-path-sparsify", "[presolve]" )
{
   Num<double> num{};
      double time = 0.0;
   int cause = -1;
   Timer t{ time };
   Message msg{};
   Problem<double> problem = setupProblemWithSparsify();
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   Sparsify<double> presolvingMethod{};
   Reductions<double> reductions{};
   problem.recomputeAllActivities();

   PresolveStatus presolveStatus =
       presolvingMethod.execute( problem, problemUpdate, num, reductions, t, cause );
   REQUIRE( presolveStatus == PresolveStatus::kReduced );
   REQUIRE( reductions.size() == 3 );
   REQUIRE( reductions.getReduction( 0 ).row == 0 );
   REQUIRE( reductions.getReduction( 0 ).col == RowReduction::LOCKED );
   REQUIRE( reductions.getReduction( 0 ).newval == 0 );

   REQUIRE( reductions.getReduction( 1 ).row == 0 );
   REQUIRE( reductions.getReduction( 1 ).col == RowReduction::SPARSIFY );
   REQUIRE( reductions.getReduction( 1 ).newval == 1 );

   REQUIRE( reductions.getReduction( 2 ).row == 1 );
   REQUIRE( reductions.getReduction( 2 ).col == RowReduction::NONE );
   REQUIRE( reductions.getReduction( 2 ).newval == -1 );
}

TEST_CASE( "happy-path-sparsify-two-equalities", "[presolve]" )
{
      double time = 0.0;
   int cause = -1;
   Timer t{ time };
   Num<double> num{};
   Message msg{};
   Problem<double> problem = setupProblemWithSparsify2Equalities();
   const PresolveOptions presolveOptions {};
   Statistics statistics{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   Sparsify<double> presolvingMethod{};
   Reductions<double> reductions{};
   problem.recomputeAllActivities();

   PresolveStatus presolveStatus =
       presolvingMethod.execute( problem, problemUpdate, num, reductions, t, cause );
   REQUIRE( presolveStatus == PresolveStatus::kReduced );
   REQUIRE( reductions.size() == 6 );
   REQUIRE( reductions.getReduction( 0 ).row == 0 );
   REQUIRE( reductions.getReduction( 0 ).col == RowReduction::LOCKED );
   REQUIRE( reductions.getReduction( 0 ).newval == 0 );

   REQUIRE( reductions.getReduction( 1 ).row == 0 );
   REQUIRE( reductions.getReduction( 1 ).col == RowReduction::SPARSIFY );
   REQUIRE( reductions.getReduction( 1 ).newval == 1 );

   REQUIRE( reductions.getReduction( 2 ).row == 1 );
   REQUIRE( reductions.getReduction( 2 ).col == RowReduction::NONE );
   REQUIRE( reductions.getReduction( 2 ).newval == -3 );

   REQUIRE( reductions.getReduction( 0 ).row == 0 );
   REQUIRE( reductions.getReduction( 0 ).col == RowReduction::LOCKED );
   REQUIRE( reductions.getReduction( 0 ).newval == 0 );

   REQUIRE( reductions.getReduction( 1 ).row == 0 );
   REQUIRE( reductions.getReduction( 1 ).col == RowReduction::SPARSIFY );
   REQUIRE( reductions.getReduction( 1 ).newval == 1 );

   REQUIRE( reductions.getReduction( 2 ).row == 1 );
   REQUIRE( reductions.getReduction( 2 ).col == RowReduction::NONE );
   REQUIRE( reductions.getReduction( 2 ).newval == -3 );
}

TEST_CASE( "failed-path-sparsify-if-misses-one-for-integer", "[presolve]" )
{
   Num<double> num{};
   Message msg{};
      double time = 0.0;
   int cause = -1;
   Timer t{ time };

   Problem<double> problem = setupProblemForSparsifyWithOneMiss( 1 );
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   Sparsify<double> presolvingMethod{};
   Reductions<double> reductions{};
   problem.recomputeAllActivities();

   PresolveStatus presolveStatus =
       presolvingMethod.execute( problem, problemUpdate, num, reductions, t, cause );
   REQUIRE( presolveStatus == PresolveStatus::kUnchanged );
}


// TODO: test disabled (and not registered in test/CMakeLists.txt) because
//       Sparsify returns kUnchanged here. The equation c1 + c2 + c3 = 4 would
//       cancel c2 and c3 in c2 + c3 <= 2 and add c1, i.e. save one nonzero.
//       Sparsify::execute counts the cancelled nonzeros without the pivot
//       entry (ncancel starts at currcancel and only counts the further entries
//       with equal scale), so it computes a net gain of 0 instead of 1 and
//       rejects the candidate. The same off-by-one rejects every cancellation
//       with a net gain of exactly one nonzero. Decide whether to fix the count
//       in Sparsify (changes presolve results, needs a benchmark run) or to
//       expect kUnchanged here; then re-enable the REQUIRE and register the
//       test.
TEST_CASE( "happy-path-sparsify-if-misses-one-for-continuous", "[presolve]" )
{
   Num<double> num{};
   Message msg{};
      double time = 0.0;
   int cause = -1;
   Timer t{ time };

   Problem<double> problem = setupProblemForSparsifyWithOneMiss( 0 );
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   Sparsify<double> presolvingMethod{};
   Reductions<double> reductions{};
   problem.recomputeAllActivities();

//   PresolveStatus presolveStatus =
       presolvingMethod.execute( problem, problemUpdate, num, reductions, t, cause );
//   REQUIRE( presolveStatus == PresolveStatus::kReduced );
}

TEST_CASE( "happy-path-sparsify-if-misses-one-for-continuous_2", "[presolve]" )
{
   Num<double> num{};
   Message msg{};
      double time = 0.0;
   int cause = -1;
   Timer t{ time };

   Problem<double> problem = setupProblemForSparsifyWithOneMiss_2( 0 );
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   Sparsify<double> presolvingMethod{};
   Reductions<double> reductions{};
   problem.recomputeAllActivities();

   PresolveStatus presolveStatus =
       presolvingMethod.execute( problem, problemUpdate, num, reductions, t, cause );
   // TODO:
   REQUIRE( presolveStatus == PresolveStatus::kReduced );
}

TEST_CASE( "failed-path-sparsify-if-misses-two-for-continuous", "[presolve]" )
{
   Num<double> num{};
   Message msg{};
      double time = 0.0;
   int cause = -1;
   Timer t{ time };

   Problem<double> problem =
       setupProblemForSparsifyWithContinuousVariableMissTwo();
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg);
   Sparsify<double> presolvingMethod{};
   Reductions<double> reductions{};
   problem.recomputeAllActivities();

   PresolveStatus presolveStatus =
       presolvingMethod.execute( problem, problemUpdate, num, reductions, t, cause );
   REQUIRE( presolveStatus == PresolveStatus::kUnchanged );
}

TEST_CASE( "failed-path-sparsify-negligible-scale", "[presolve]" )
{
   Num<double> num{};
   Message msg{};
   double time = 0.0;
   int cause = -1;
   Timer t{ time };

   // the scales 1.7e-18 and -1.9e-18 count as equal within epsilon, see
   // github.com/scipopt/papilo/issues/103
   Problem<double> problem = setupProblemForSparsifyWithSmallCoefficients(
       -1.734723475976807e-18, -1.894851796836205e-18 );
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   Sparsify<double> presolvingMethod{};
   Reductions<double> reductions{};
   problem.recomputeAllActivities();

   PresolveStatus presolveStatus =
       presolvingMethod.execute( problem, problemUpdate, num, reductions, t, cause );
   REQUIRE( presolveStatus == PresolveStatus::kUnchanged );
   REQUIRE( reductions.size() == 0 );
}

TEST_CASE( "happy-path-sparsify-small-scale", "[presolve]" )
{
   Num<double> num{};
   Message msg{};
   double time = 0.0;
   int cause = -1;
   Timer t{ time };

   Problem<double> problem =
       setupProblemForSparsifyWithSmallCoefficients( 1e-3, -1e-3 );
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   Sparsify<double> presolvingMethod{};
   Reductions<double> reductions{};
   problem.recomputeAllActivities();

   PresolveStatus presolveStatus =
       presolvingMethod.execute( problem, problemUpdate, num, reductions, t, cause );
   REQUIRE( presolveStatus == PresolveStatus::kReduced );
   REQUIRE( reductions.size() == 3 );
   REQUIRE( reductions.getReduction( 1 ).col == RowReduction::SPARSIFY );
   REQUIRE( reductions.getReduction( 2 ).row == 1 );
   REQUIRE( reductions.getReduction( 2 ).newval == Catch::Approx( -1e-3 ) );
}

Problem<double>
setupProblemWithSparsify()
{
   Num<double> num{};
   Vec<double> coefficients{ 3.0, 1.0, 1.0 };
   Vec<double> upperBounds{ 3.0, 3.0, 3.0 };
   Vec<double> lowerBounds{ 0.0, 0.0, 0.0 };

   Vec<double> rhs{ 4.0, 2.0 };
   Vec<std::string> rowNames{ "r1", "r2" };
   Vec<std::string> columnNames{ "c1", "c2", "c3" };
   Vec<std::tuple<int, int, double>> entries{
       std::tuple<int, int, double>{ 0, 0, 1.0 },
       std::tuple<int, int, double>{ 0, 1, 1.0 },
       std::tuple<int, int, double>{ 1, 0, 1.0 },
       std::tuple<int, int, double>{ 1, 1, 1.0 },
       std::tuple<int, int, double>{ 1, 2, 1.0 },
   };

   ProblemBuilder<double> pb;
   pb.reserve( entries.size(), rowNames.size(), columnNames.size() );
   pb.setNumRows( rowNames.size() );
   pb.setNumCols( columnNames.size() );
   pb.setColUbAll( upperBounds );
   pb.setColLbAll( lowerBounds );
   pb.setObjAll( coefficients );
   pb.setObjOffset( 0.0 );
   pb.setRowRhsAll( rhs );
   pb.addEntryAll( entries );
   pb.setColNameAll( columnNames );
   pb.setProblemName( "matrix for testing sparsify" );
   Problem<double> problem = pb.build();
   problem.getConstraintMatrix().modifyLeftHandSide( 0,num, rhs[0] );
   problem.getConstraintMatrix().modifyLeftHandSide( 1, num, rhs[1] );
   return problem;
}

Problem<double>
setupProblemWithSparsify2Equalities()
{
   Num<double> num{};
   Vec<double> coefficients{ 3.0, 1.0, 1.0 };
   Vec<double> upperBounds{ 3.0, 3.0, 3.0 };
   Vec<double> lowerBounds{ 0.0, 0.0, 0.0 };

   Vec<double> rhs{ 4.0, 2.0 };
   Vec<std::string> rowNames{ "r1", "r2" };
   Vec<std::string> columnNames{ "c1", "c2", "c3" };
   Vec<std::tuple<int, int, double>> entries{
       std::tuple<int, int, double>{ 0, 0, 1.0 },
       std::tuple<int, int, double>{ 0, 1, 1.0 },
       std::tuple<int, int, double>{ 1, 0, 3.0 },
       std::tuple<int, int, double>{ 1, 1, 3.0 },
   };

   ProblemBuilder<double> pb;
   pb.reserve( entries.size(), rowNames.size(), columnNames.size() );
   pb.setNumRows( rowNames.size() );
   pb.setNumCols( columnNames.size() );
   pb.setColUbAll( upperBounds );
   pb.setColLbAll( lowerBounds );
   pb.setObjAll( coefficients );
   pb.setObjOffset( 0.0 );
   pb.setRowRhsAll( rhs );
   pb.addEntryAll( entries );
   pb.setColNameAll( columnNames );
   pb.setProblemName( "matrix for testing sparsify" );
   Problem<double> problem = pb.build();
   problem.getConstraintMatrix().modifyLeftHandSide( 0, num, rhs[0] );
   problem.getConstraintMatrix().modifyLeftHandSide( 1, num, rhs[1] );
   return problem;
}

Problem<double>
setupProblemForSparsifyWithOneMiss_2( uint8_t binary )
{
   Num<double> num{};
   Vec<double> coefficients{ 3.0, 1.0, 1.0 };
   Vec<double> upperBounds{ 3.0, 3.0, 3.0 };
   Vec<double> lowerBounds{ 0.0, 0.0, 0 };
   Vec<uint8_t> integral{ binary, binary, binary };

   Vec<double> rhs{ 4.0, 2.0 };
   Vec<std::string> rowNames{ "r1", "r2" };
   Vec<std::string> columnNames{ "c1", "c2", "c3" };
   Vec<std::tuple<int, int, double>> entries{
       std::tuple<int, int, double>{ 1, 0, 1.0 },
       std::tuple<int, int, double>{ 0, 1, 1.0 },
       std::tuple<int, int, double>{ 0, 2, 1.0 },
       std::tuple<int, int, double>{ 1, 2, 1.0 },
       std::tuple<int, int, double>{ 1, 1, 1.0 },
   };

   ProblemBuilder<double> pb;
   pb.reserve( entries.size(), rowNames.size(), columnNames.size() );
   pb.setNumRows( rowNames.size() );
   pb.setNumCols( columnNames.size() );
   pb.setColUbAll( upperBounds );
   pb.setColLbAll( lowerBounds );
   pb.setColIntegralAll( integral );
   pb.setObjAll( coefficients );
   pb.setObjOffset( 0.0 );
   pb.setRowRhsAll( rhs );
   pb.addEntryAll( entries );
   pb.setColNameAll( columnNames );
   pb.setProblemName( "Sparsify test: only 2 columns" );
   Problem<double> problem = pb.build();
   problem.getConstraintMatrix().modifyLeftHandSide( 0, num, rhs[0] );
   return problem;
}

Problem<double>
setupProblemForSparsifyWithOneMiss( uint8_t binary )
{
   Num<double> num{};
   Vec<double> coefficients{ 3.0, 1.0, 1.0 };
   Vec<double> upperBounds{ 3.0, 3.0, 3.0 };
   Vec<double> lowerBounds{ 0.0, 0.0, 0 };
   Vec<uint8_t> integral{ binary, binary, binary };

   Vec<double> rhs{ 4.0, 2.0 };
   Vec<std::string> rowNames{ "r1", "r2" };
   Vec<std::string> columnNames{ "c1", "c2", "c3" };
   Vec<std::tuple<int, int, double>> entries{
       std::tuple<int, int, double>{ 0, 0, 1.0 },
       std::tuple<int, int, double>{ 0, 1, 1.0 },
       std::tuple<int, int, double>{ 0, 2, 1.0 },
       std::tuple<int, int, double>{ 1, 2, 1.0 },
       std::tuple<int, int, double>{ 1, 1, 1.0 },
   };

   ProblemBuilder<double> pb;
   pb.reserve( entries.size(), rowNames.size(), columnNames.size() );
   pb.setNumRows( rowNames.size() );
   pb.setNumCols( columnNames.size() );
   pb.setColUbAll( upperBounds );
   pb.setColLbAll( lowerBounds );
   pb.setColIntegralAll( integral );
   pb.setObjAll( coefficients );
   pb.setObjOffset( 0.0 );
   pb.setRowRhsAll( rhs );
   pb.addEntryAll( entries );
   pb.setColNameAll( columnNames );
   pb.setProblemName( "Sparsify test: only 2 columns" );
   Problem<double> problem = pb.build();
   problem.getConstraintMatrix().modifyLeftHandSide( 0, num, rhs[0] );
   return problem;
}

Problem<double>
setupProblemForSparsifyWithContinuousVariableMissTwo()
{
   Num<double> num{};
   Vec<double> coefficients{ 3.0, 1.0, 1.0 , 1.0};
   Vec<double> upperBounds{ 3.0, 3.0, 3.0, 4.0 };
   Vec<double> lowerBounds{ 0.0, 0.0, 0, 0 };

   Vec<double> rhs{ 4.0, 2.0 };
   Vec<std::string> rowNames{ "r1", "r2" };
   Vec<std::string> columnNames{ "c1", "c2", "c3", "c4" };
   Vec<std::tuple<int, int, double>> entries{
       std::tuple<int, int, double>{ 0, 0, 1.0 },
       std::tuple<int, int, double>{ 0, 1, 1.0 },
       std::tuple<int, int, double>{ 0, 2, 1.0 },
       std::tuple<int, int, double>{ 0, 3, 1.0 },
       std::tuple<int, int, double>{ 1, 0, 1.0 },
       std::tuple<int, int, double>{ 1, 1, 1.0 },
   };

   ProblemBuilder<double> pb;
   pb.reserve( entries.size(), rowNames.size(), columnNames.size() );
   pb.setNumRows( rowNames.size() );
   pb.setNumCols( columnNames.size() );
   pb.setColUbAll( upperBounds );
   pb.setColLbAll( lowerBounds );
   pb.setObjAll( coefficients );
   pb.setObjOffset( 0.0 );
   pb.setRowRhsAll( rhs );
   pb.addEntryAll( entries );
   pb.setColNameAll( columnNames );
   pb.setProblemName( "Sparsify test: only 2 columns" );
   Problem<double> problem = pb.build();
   problem.getConstraintMatrix().modifyLeftHandSide( 0, num, rhs[0] );
   return problem;
}

Problem<double>
setupProblemForSparsifyWithSmallCoefficients( double coef1, double coef2 )
{
   Num<double> num{};
   Vec<double> coefficients{ 1.0, 1.0, 1.0 };
   Vec<double> upperBounds{ 3.0, 3.0, 3.0 };
   Vec<double> lowerBounds{ 0.0, 0.0, 0.0 };

   Vec<double> rhs{ 1.0, 2.0 };
   Vec<std::string> rowNames{ "r1", "r2" };
   Vec<std::string> columnNames{ "c1", "c2", "c3" };
   Vec<std::tuple<int, int, double>> entries{
       std::tuple<int, int, double>{ 0, 0, 1.0 },
       std::tuple<int, int, double>{ 0, 1, -1.0 },
       std::tuple<int, int, double>{ 0, 2, 10.0 },
       std::tuple<int, int, double>{ 1, 0, coef1 },
       std::tuple<int, int, double>{ 1, 1, coef2 },
       std::tuple<int, int, double>{ 1, 2, 1.123 },
   };

   ProblemBuilder<double> pb;
   pb.reserve( entries.size(), rowNames.size(), columnNames.size() );
   pb.setNumRows( rowNames.size() );
   pb.setNumCols( columnNames.size() );
   pb.setColUbAll( upperBounds );
   pb.setColLbAll( lowerBounds );
   pb.setObjAll( coefficients );
   pb.setObjOffset( 0.0 );
   pb.setRowRhsAll( rhs );
   pb.addEntryAll( entries );
   pb.setColNameAll( columnNames );
   pb.setProblemName( "matrix for testing sparsify with small coefficients" );
   Problem<double> problem = pb.build();
   problem.getConstraintMatrix().modifyLeftHandSide( 0, num, rhs[0] );
   return problem;
}
