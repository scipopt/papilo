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

#include "papilo/core/PresolveMethod.hpp"
#include "papilo/core/Problem.hpp"
#include "papilo/core/ProblemBuilder.hpp"
#include "papilo/presolvers/GF2.hpp"
#include "papilo/external/catch/catch_amalgamated.hpp"

#include <map>

using namespace papilo;

namespace
{

struct GF2TestProblem
{
   Vec<double> lb;
   Vec<double> ub;
   Vec<uint8_t> integral;
   Vec<double> lhs;
   Vec<double> rhs;
   Vec<std::tuple<int, int, double>> entries;
};

Problem<double>
buildGF2Problem( const GF2TestProblem& data )
{
   const int ncols = static_cast<int>( data.lb.size() );
   const int nrows = static_cast<int>( data.lhs.size() );
   ProblemBuilder<double> pb;
   pb.reserve( static_cast<int>( data.entries.size() ), nrows, ncols );
   pb.setNumRows( nrows );
   pb.setNumCols( ncols );
   pb.setColUbAll( data.ub );
   pb.setColLbAll( data.lb );
   pb.setObjAll( Vec<double>( ncols, 0.0 ) );
   pb.setObjOffset( 0.0 );
   pb.setColIntegralAll( data.integral );
   pb.setRowLhsAll( data.lhs );
   pb.setRowRhsAll( data.rhs );
   pb.addEntryAll( data.entries );
   pb.setProblemName( "gf2 presolve test" );
   return pb.build();
}

PresolveStatus
runGF2( Problem<double>& problem, Reductions<double>& reductions )
{
   double time = 0.0;
   int cause = -1;
   Timer t{ time };
   Num<double> num{};
   Message msg{};
   Statistics statistics{};
   PresolveOptions presolveOptions{};
   PostsolveStorage<double> postsolve =
       PostsolveStorage<double>( problem, num, presolveOptions );
   ProblemUpdate<double> problemUpdate( problem, postsolve, statistics,
                                        presolveOptions, num, msg );
   GF2<double> presolvingMethod{};
   return presolvingMethod.execute( problem, problemUpdate, num, reductions,
                                    t, cause );
}

std::map<int, double>
collectFixings( const Reductions<double>& reductions )
{
   std::map<int, double> fixings;
   for( const auto& red : reductions.getReductions() )
      if( red.row == ColReduction::FIXED )
         fixings[red.col] = red.newval;
   return fixings;
}

// columns: 0 = x, 1 = y (binary), 2 = z1, 3 = z2 (integer key variables)
// GF(2) system:
//    x + y - 2 z1 = -1   ->  x xor y = 1
//        y - 2 z2 =  0   ->  y = 0
// unique solution: x = 1, y = 0, z1 = 1, z2 = 0
GF2TestProblem
uniqueSystem()
{
   GF2TestProblem p;
   p.lb = { 0.0, 0.0, 0.0, 0.0 };
   p.ub = { 1.0, 1.0, 10.0, 10.0 };
   p.integral = { 1, 1, 1, 1 };
   p.lhs = { -1.0, 0.0 };
   p.rhs = { -1.0, 0.0 };
   p.entries = { { 0, 0, 1.0 },  { 0, 1, 1.0 }, { 0, 2, -2.0 },
                 { 1, 1, 1.0 },  { 1, 3, -2.0 } };
   return p;
}

} // namespace

TEST_CASE( "happy-path-gf2", "[presolve]" )
{
   Problem<double> problem = buildGF2Problem( uniqueSystem() );
   Reductions<double> reductions{};

   REQUIRE( runGF2( problem, reductions ) == PresolveStatus::kReduced );

   auto fixings = collectFixings( reductions );
   REQUIRE( fixings.size() == 4 );
   REQUIRE( fixings[0] == 1.0 );
   REQUIRE( fixings[1] == 0.0 );
   REQUIRE( fixings[2] == 1.0 );
   REQUIRE( fixings[3] == 0.0 );
}

TEST_CASE( "gf2-rows-not-at-start-of-matrix", "[presolve]" )
{
   // Prepend a ranged row 0 <= x + y <= 2 so that the GF2 rows have the indices 1 and
   // 2, which are not valid positions in the 2x2 GF2 system.
   GF2TestProblem p = uniqueSystem();
   p.lhs.insert( p.lhs.begin(), 0.0 );
   p.rhs.insert( p.rhs.begin(), 2.0 );
   for( auto& e : p.entries )
      std::get<0>( e ) += 1;
   p.entries.insert( p.entries.begin(), { { 0, 0, 1.0 }, { 0, 1, 1.0 } } );
   Problem<double> problem = buildGF2Problem( p );
   Reductions<double> reductions{};

   REQUIRE( runGF2( problem, reductions ) == PresolveStatus::kReduced );

   auto fixings = collectFixings( reductions );
   REQUIRE( fixings.size() == 4 );
   REQUIRE( fixings[0] == 1.0 );
   REQUIRE( fixings[1] == 0.0 );
   REQUIRE( fixings[2] == 1.0 );
   REQUIRE( fixings[3] == 0.0 );
}

TEST_CASE( "gf2-rejected-row-does-not-pollute-system", "[presolve]" )
{
   // Append a row w + 0.5 v = 1 with a binary w and a continuous v. The row is
   // rejected only after w has been looked at; w must not become part of the
   // GF2 system.
   GF2TestProblem p = uniqueSystem();
   p.lb.insert( p.lb.end(), { 0.0, 0.0 } );
   p.ub.insert( p.ub.end(), { 1.0, 10.0 } );
   p.integral.insert( p.integral.end(), { 1, 0 } );
   p.lhs.push_back( 1.0 );
   p.rhs.push_back( 1.0 );
   p.entries.insert( p.entries.end(), { { 2, 4, 1.0 }, { 2, 5, 0.5 } } );
   Problem<double> problem = buildGF2Problem( p );
   Reductions<double> reductions{};

   REQUIRE( runGF2( problem, reductions ) == PresolveStatus::kReduced );

   auto fixings = collectFixings( reductions );
   REQUIRE( fixings.size() == 4 );
   REQUIRE( fixings.count( 4 ) == 0 );
   REQUIRE( fixings.count( 5 ) == 0 );
}

TEST_CASE( "gf2-singular-system-is-not-infeasible", "[presolve]" )
{
   // x + y - 2 z1 = 1 and x + y - 2 z2 = 1 both say x xor y = 1. The system
   // is singular but feasible (x = 1, y = 0 or x = 0, y = 1).
   GF2TestProblem p = uniqueSystem();
   p.lhs = { 1.0, 1.0 };
   p.rhs = { 1.0, 1.0 };
   p.entries = { { 0, 0, 1.0 }, { 0, 1, 1.0 }, { 0, 2, -2.0 },
                 { 1, 0, 1.0 }, { 1, 1, 1.0 }, { 1, 3, -2.0 } };
   Problem<double> problem = buildGF2Problem( p );
   Reductions<double> reductions{};

   REQUIRE( runGF2( problem, reductions ) == PresolveStatus::kUnchanged );
   REQUIRE( reductions.size() == 0 );
}

TEST_CASE( "gf2-inconsistent-system-is-infeasible", "[presolve]" )
{
   // x + y - 2 z1 = 1 and x + y - 2 z2 = 0 require x xor y to be 1 and 0.
   GF2TestProblem p = uniqueSystem();
   p.lhs = { 1.0, 0.0 };
   p.rhs = { 1.0, 0.0 };
   p.entries = { { 0, 0, 1.0 }, { 0, 1, 1.0 }, { 0, 2, -2.0 },
                 { 1, 0, 1.0 }, { 1, 1, 1.0 }, { 1, 3, -2.0 } };
   Problem<double> problem = buildGF2Problem( p );
   Reductions<double> reductions{};

   REQUIRE( runGF2( problem, reductions ) == PresolveStatus::kInfeasible );
}

TEST_CASE( "gf2-key-variable-outside-bounds-is-infeasible", "[presolve]" )
{
   // The unique solution needs z1 = 1, but z1 is bounded by 0.
   GF2TestProblem p = uniqueSystem();
   p.ub[2] = 0.0;
   Problem<double> problem = buildGF2Problem( p );
   Reductions<double> reductions{};

   REQUIRE( runGF2( problem, reductions ) == PresolveStatus::kInfeasible );
}

TEST_CASE( "gf2-overdetermined-system", "[presolve]" )
{
   // three parity constraints on two binaries (full column rank):
   //    x          - 2 z1 = 1   ->  x = 1
   //        y      - 2 z2 = 0   ->  y = 0
   //    x + y      - 2 z3 = 1   ->  x xor y = 1 (implied)
   GF2TestProblem p;
   p.lb = { 0.0, 0.0, 0.0, 0.0, 0.0 };
   p.ub = { 1.0, 1.0, 10.0, 10.0, 10.0 };
   p.integral = { 1, 1, 1, 1, 1 };
   p.lhs = { 1.0, 0.0, 1.0 };
   p.rhs = { 1.0, 0.0, 1.0 };
   p.entries = { { 0, 0, 1.0 }, { 0, 2, -2.0 }, { 1, 1, 1.0 },
                 { 1, 3, -2.0 }, { 2, 0, 1.0 }, { 2, 1, 1.0 },
                 { 2, 4, -2.0 } };
   Problem<double> problem = buildGF2Problem( p );
   Reductions<double> reductions{};

   REQUIRE( runGF2( problem, reductions ) == PresolveStatus::kReduced );

   auto fixings = collectFixings( reductions );
   REQUIRE( fixings.size() == 5 );
   REQUIRE( fixings[0] == 1.0 );
   REQUIRE( fixings[1] == 0.0 );
   REQUIRE( fixings[2] == 0.0 );
   REQUIRE( fixings[3] == 0.0 );
   REQUIRE( fixings[4] == 0.0 );
}

TEST_CASE( "gf2-underdetermined-system-partial-fixing", "[presolve]" )
{
   // two parity constraints on three binaries:
   //    x + y + w - 2 z1 = 1
   //        y + w - 2 z2 = 0
   // the sum gives x = 1; y and w are free (y = w), so z1 and z2 stay open
   GF2TestProblem p;
   p.lb = { 0.0, 0.0, 0.0, 0.0, 0.0 };
   p.ub = { 1.0, 1.0, 1.0, 10.0, 10.0 };
   p.integral = { 1, 1, 1, 1, 1 };
   p.lhs = { 1.0, 0.0 };
   p.rhs = { 1.0, 0.0 };
   p.entries = { { 0, 0, 1.0 }, { 0, 1, 1.0 }, { 0, 2, 1.0 },
                 { 0, 3, -2.0 }, { 1, 1, 1.0 }, { 1, 2, 1.0 },
                 { 1, 4, -2.0 } };
   Problem<double> problem = buildGF2Problem( p );
   Reductions<double> reductions{};

   REQUIRE( runGF2( problem, reductions ) == PresolveStatus::kReduced );

   auto fixings = collectFixings( reductions );
   REQUIRE( fixings.size() == 1 );
   REQUIRE( fixings[0] == 1.0 );
}

TEST_CASE( "gf2-key-variable-with-conflicting-values-is-infeasible",
           "[presolve]" )
{
   // x - 2 z = 1 gives x = 1, z = 0; y - 2 z = -1 gives y = 1, z = 1
   GF2TestProblem p;
   p.lb = { 0.0, 0.0, 0.0 };
   p.ub = { 1.0, 1.0, 10.0 };
   p.integral = { 1, 1, 1 };
   p.lhs = { 1.0, -1.0 };
   p.rhs = { 1.0, -1.0 };
   p.entries = { { 0, 0, 1.0 }, { 0, 2, -2.0 }, { 1, 1, 1.0 },
                 { 1, 2, -2.0 } };
   Problem<double> problem = buildGF2Problem( p );
   Reductions<double> reductions{};

   REQUIRE( runGF2( problem, reductions ) == PresolveStatus::kInfeasible );
}

TEST_CASE( "gf2-arbitrary-integral-rhs", "[presolve]" )
{
   // x + 2 z = 3  ->  x = 1, z = 1
   GF2TestProblem p;
   p.lb = { 0.0, 0.0 };
   p.ub = { 1.0, 10.0 };
   p.integral = { 1, 1 };
   p.lhs = { 3.0 };
   p.rhs = { 3.0 };
   p.entries = { { 0, 0, 1.0 }, { 0, 1, 2.0 } };
   Problem<double> problem = buildGF2Problem( p );
   Reductions<double> reductions{};

   REQUIRE( runGF2( problem, reductions ) == PresolveStatus::kReduced );

   auto fixings = collectFixings( reductions );
   REQUIRE( fixings.size() == 2 );
   REQUIRE( fixings[0] == 1.0 );
   REQUIRE( fixings[1] == 1.0 );
}
