/**
 * @file   impltable.h
 * @brief  Implication table
 *
 * @author Domenico Salvagnin dominiqs@gmail.com
 */

#ifndef PAPILO_IMPLTABLE
#define PAPILO_IMPLTABLE

#include <cassert>

#include "papilo/core/Literal.hpp"
#include "papilo/misc/Vec.hpp"

#include <algorithm>

/** An implication of the form:
 *
 * (x = 0/1) -> (y >=/<= value)
 *
 * Encoding is as follows:
 *
 * Implication               | Lit | Implied
 * -----------------------------------------
 * (x[b] = 1) -> (y[j] >= l) |   b |     j+n
 * (x[b] = 0) -> (y[j] >= l) | b+n |     j+n
 * (x[b] = 1) -> (y[j] <= u) |   b |       j
 * (x[b] = 0) -> (y[j] <= u) | b+n |       j
 * -----------------------------------------
 *
 * So both lit and implied are in [0,2*ncols).
 *
 * In any case, the value stored in BOUND is the actual one (no negation
 * there!).
 */
namespace papilo
{
inline int
makeImplied( int var, int ncols, bool isUpper )
{
   return isUpper ? var : var + ncols;
}

inline std::pair<int, bool>
getImplied( int implied, int ncols )
{
   if( implied < ncols )
      return { implied, true };
   return { implied - ncols, false };
}

template <typename REAL>
class Implication
{
public:
   Implication() : lit( -1 ), implied( -1 ), bound( 0.0 ) {}
   Implication( int l, int y, REAL v ) : lit( l ), implied( y ), bound( v ) {}
   int lit;
   int implied;
   REAL bound;
};

/** Collection of implications
 *
 * This is used to store implications of the form:
 *
 * (binvar = 0/1) -> (implied >=/<= bound)
 *
 * where binvar is a binary variable and implied is a non-binary variable
 * (implications between binary variables are stored in the cliquetable!).
 *
 */

template<typename REAL>
class ImplTable
{
 public:
   /* Getters */
   inline int
   nImpls() const
   {
      return impls.size();
   }

   inline int
   ncols() const
   {
      return n;
   }

   Vec<Implication<REAL>>
   getImpls() const
   {
      return impls;
   }

   Vec<Implication<REAL>> getImplsByBin( int binvar, bool isPos )
   {
      assert( ( binvar >= 0 ) && binvar < n );
      assert( sorted );
      int lit = makeLit( binvar, n, isPos );
      return Vec<Implication<REAL>>( impls.data() + firstBin[lit],
                                           impls.data() + firstBin[lit + 1] );
   }

   Vec<Implication<REAL>>   getImplsByImplied( int implied, bool isUpper )
   {
      assert( ( implied >= 0 ) && implied < n );
      assert( sorted );
      assert( byImpliedValid );
      assert( byImpliedSorted );
      int var = makeImplied( implied, n, isUpper );
      return Vec<Implication<REAL>>( byImplied.data() + firstImplied[var],
                                           byImplied.data() + firstImplied[var + 1] );
   }

   /* Modifiers */
   void
   clear()
   {
      impls.clear();
      byImplied.clear();
   }

   /* Set the number of columns */
   void
   setNcols( const int _n )
   {
      n = _n;
      clear();
   }
   void
   add( int binvar, bool fixval, int implied, bool isUpper, REAL bound )
   {
      int lit = makeLit( binvar, n, fixval );
      int var = makeImplied( implied, n, isUpper );
      impls.emplace_back( lit, var, bound );
      sorted = false;
      byImpliedValid = false;
      byImpliedSorted = false;
   }

   void
   sort()
   {
      if (impls.empty())
         return;
      // first of all, sort by binary variables (bucket sort)
      Vec<size_t> count( 2 * n, 0 );
      for( const auto& impl : impls )
         count[impl.lit]++;

      firstBin.resize( 2 * n + 1 );
      std::fill( firstBin.begin(), firstBin.end(), 0 );
      for( int lit = 1; lit <= 2 * n; lit++ )
         firstBin[lit] = firstBin[lit - 1] + count[lit - 1];

      // use by implied vector as temporary storage (it will be rewritten
      // anyway)
      byImplied.resize( nImpls() );
      Vec<size_t> start = firstBin;
      for( const auto& impl : impls )
         byImplied[start[impl.lit]++] = impl;
      std::swap( byImplied, impls );

      for( int lit = 0; lit < 2 * n; lit++ )
      {
         assert( start[lit] == firstBin[lit + 1] );
      }
      sorted = true;

      // now fill sorted representation by implied variable (again a bucket
      // sort)
      std::fill( count.begin(), count.end(), 0 );
      for( const auto& impl : impls )
         count[impl.implied]++;

      firstImplied.resize( 2 * n + 1 );
      std::fill( firstImplied.begin(), firstImplied.end(), 0 );
      for( int var = 1; var <= 2 * n; var++ )
         firstImplied[var] = firstImplied[var - 1] + count[var - 1];
      start = firstImplied;
      for( const auto& impl : impls )
         byImplied[start[impl.implied]++] = impl;

      for( int var = 0; var < 2 * n; var++ )
      {
         assert( start[var] == firstImplied[var + 1] );
      }
      byImpliedValid = true;

      /* We store the implications in the "by implied" array sorted by bound.
       * For example, if there are k implications that impose a upper bound u_i
       * on variable y, those are sorted such that u1 <= u2 <= ... <= uk,
       * i.e., from stronger to weaker (and similarly for lower bounds).
       * This is to speed up backward propagation.
       */
      for( int var = 0; var < 2 * n; var++ )
      {
         double mult = var < n ? +1.0 : -1.0;
         std::sort( byImplied.data() + firstImplied[var],
                    byImplied.data() + firstImplied[var + 1],
                    [=]( const Implication<REAL>& x, const Implication<REAL>& y )
                    { return ( mult * x.bound ) < ( mult * y.bound ); } );
      }

      for (int var = 0; var < 2 * n; var++) {
         for (size_t i = firstImplied[var] + 1; i < firstImplied[var + 1]; i++) {
            assert(((var < n ? 1.0 : -1.0) * byImplied[i - 1].bound) <= ((var < n ? 1.0 : -1.0) * byImplied[i].bound));
         }
      }
      byImpliedSorted = true;
   }

   void
   compress( const std::pair<Vec<int>, Vec<int>>::first_type& mapping,
             bool full = false)
   {
      //TODO: compressing can lead to variable fixings. This is currently fine since this data will be found in trivialPresolving. If however, the clique table gets more elaborted this needs to be extended to take variable fixings.
      int offset = 0;
      int new_ncols = 0;
      for (const int i: mapping)
         if (i != -1)
            new_ncols++;
      assert(static_cast<size_t>(new_ncols) <= mapping.size());
      for( std::size_t i = 0; i < impls.size(); ++i )
      {
         auto old_lit = varFromLit( impls[i].lit, n);
         auto old_implied = getImplied( impls[i].implied, n );
         assert( old_lit.first >= 0 && old_lit.first < n );
         assert( old_implied.first >= 0 && old_implied.first < n );
         int new_var_lit_index = mapping[old_lit.first];
         if( new_var_lit_index == -1 )
         {
            offset++;
            continue;
         }
         int new_implied_index = mapping[old_implied.first];
         if( new_implied_index == -1 )
         {
            offset++;
            continue;
         }
         int new_lit = makeLit( new_var_lit_index, new_ncols, old_lit.second );
         int new_implied = makeImplied( new_implied_index, new_ncols, old_implied.second );
         impls[i - offset] = { new_lit, new_implied, impls[i].bound };
      }
      impls.resize( impls.size() - offset );
      n = new_ncols;
      sort();
   }

 private:
   int n = 0;
   Vec<Implication<REAL>> impls;
   bool sorted = false;
   Vec<std::size_t> firstBin;  //< first implication for each binary
   Vec<Implication<REAL>> byImplied; //< copy by implied variable
   bool byImpliedValid = false;
   Vec<std::size_t> firstImplied; //< first implication for each implied
   bool byImpliedSorted = false;  //< are implications sorted by bound?
};

} // namespace papilo
#endif /* IMPLTABLE_H */
