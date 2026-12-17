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

#include <cstdio>
#include <string>
#include "papilo/core/Problem.hpp"
#include "papilo/core/ProblemBuilder.hpp"
#include "papilo/external/catch/catch_amalgamated.hpp"
#include "papilo/io/MpsParser.hpp"
#include "papilo/io/MpsWriter.hpp"

using namespace papilo;

// min (or max) 3x + 2y + 5  s.t.  x + y <= 4,  x, y integer in [0,3].
// A maximization problem is stored negated, as MpsParser stores it.
static Problem<double>
setupProblemWithObjectiveConstant( bool maximize )
{
   const double sign = maximize ? -1.0 : 1.0;
   ProblemBuilder<double> pb;
   pb.reserve( 2, 1, 2 );
   pb.setNumRows( 1 );
   pb.setNumCols( 2 );
   pb.setObj( 0, sign * 3.0 );
   pb.setObj( 1, sign * 2.0 );
   pb.setObjOffset( sign * 5.0 );
   for( int col = 0; col < 2; ++col )
   {
      pb.setColLbInf( col, false );
      pb.setColUbInf( col, false );
      pb.setColLb( col, 0.0 );
      pb.setColUb( col, 3.0 );
      pb.setColIntegral( col, true );
   }
   pb.setRowLhsInf( 0, true );
   pb.setRowRhsInf( 0, false );
   pb.setRowRhs( 0, 4.0 );
   pb.addEntry( 0, 0, 1.0 );
   pb.addEntry( 0, 1, 1.0 );
   pb.setColName( 0, "x" );
   pb.setColName( 1, "y" );
   pb.setRowName( 0, "r" );
   pb.setProblemName( "objective-constant" );
   Problem<double> problem = pb.build();
   problem.set_objective_negated( maximize );
   return problem;
}

// write the problem with MpsWriter, read it back with MpsParser and compare the objectives
static void
checkObjectiveRoundTrip( bool maximize )
{
   Problem<double> problem = setupProblemWithObjectiveConstant( maximize );
   const std::string filename =
       maximize ? "mps_writer_objective_max.mps" : "mps_writer_objective_min.mps";
   Vec<int> row_mapping{ 0 };
   Vec<int> col_mapping{ 0, 1 };
   MpsWriter<double>::writeProb( filename, problem, row_mapping, col_mapping );
   boost::optional<Problem<double>> read = MpsParser<double>::loadProblem( filename );
   std::remove( filename.c_str() );

   REQUIRE( read.is_initialized() );
   REQUIRE( read->is_objective_negated() == maximize );
   REQUIRE( read->getObjective().offset == problem.getObjective().offset );
   REQUIRE( read->getObjective().coefficients == problem.getObjective().coefficients );
}

TEST_CASE( "mps-writer-objective-constant", "[io]" )
{
   checkObjectiveRoundTrip( false );
}

TEST_CASE( "mps-writer-maximization", "[io]" )
{
   checkObjectiveRoundTrip( true );
}
