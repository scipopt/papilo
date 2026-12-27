/**
 * @file cliquetable.h
 * @brief Cliquetable
 *
 * @author Domenico Salvagnin dominiqs@gmail.com
 */

#ifndef PAPILO_CLIQUE_TABLE
#define PAPILO_CLIQUE_TABLE

#include "papilo/core/Literal.hpp"
#include "papilo/misc/Vec.hpp"

#include <algorithm>
#include <vector>
#include "papilo/misc/Span.hpp"

/** Collection of cliques
 *
 * Column indices are in the range [0,ncols) for positive literals and
 * [ncols,2ncols) for negative literals.
 */

namespace papilo {

   static constexpr int UNKNOWN_CLIQUE_ORIGIN = -1;


   class VectorList {
   public:
      VectorList() : beg{0} {
      }

      inline int
      nVectors() const {
         return num_cliques;
      }

      inline int
      maxValue() const {
         return maxVal;
      }

      inline size_t
      nNonzeros() const {
         return beg[num_cliques];
      }

      /* Get a view on the i-th vector */

      inline Span<const int>
   operator[](const int i) const {
      assert(i >= 0 && i < num_cliques);
      assert(!beg.empty());
      assert(beg.size() > static_cast<size_t>(i + 1));
      assert(!data.empty());
      assert(data.size() >= beg[i + 1]);
      return Span<const int>{data.data() + beg[i], data.data() + beg[i + 1]};
      }

      inline void
      setMaxValue(int mv) {
         maxVal = mv;
      }

      /* Add a vector to the list */
      inline void
      add(const Vec<int>& vec) {
         add(vec.begin(), vec.end());
      }

      /* Add a vector (passed as a initializer_list) to the list */
      template<typename T>
      inline void
      add(std::initializer_list<T> vec) {
         add(vec.begin(), vec.end());
      }

      void
      compress(const Vec<int>& col_mapping, const int new_red_column_size, Vec<char>& type,
               const std::vector<char>& removed_cols) {
         int write = 0;
         const int old_column = static_cast<int>(col_mapping.size());

         for (int clique = 0; clique < num_cliques; ++clique) {
            const size_t start = beg[clique];
            const size_t end = beg[clique + 1];

            beg[clique] = write;

            for (size_t idx = start; idx < end; ++idx) {
               const int lit = data[idx];
               const auto pair = varFromLit(lit, old_column);
               const int col_index = pair.first;
               const bool is_positive_lit = pair.second;
               assert(col_index >= 0);
               assert(col_mapping.size() > static_cast<size_t>(pair.first));
               const bool removed = static_cast<size_t>(col_index) < removed_cols.size() &&
                                    removed_cols[col_index];
               const int new_index = removed ? -1 : col_mapping[col_index];
               //TODO: this is too conservative
               if (new_index == -1) {
                  type[clique] = 'L';   // dropped literal not known to be 0 -> equality no longer valid
                  continue;
               }
               if (is_positive_lit)
                  data[write] = posLit(new_index, new_red_column_size);
               else
                  data[write] = negLit(new_index, new_red_column_size);
               assert(data[write] >= 0);
               assert(data[write] < 2* new_red_column_size);
               write++;
            }
         }
         /* if no data is present then the number of cliques should be zero */
         data.resize(write);
         beg[num_cliques] = write;
         maxVal = std::max(1, 2 * new_red_column_size);
      }

      void remove_empty_cliques(std::vector<char> & type, std::vector<int> & corresponding_row)
      {
         if (num_cliques <= 0) return;

         size_t current_ncliques  = 0;
         // compact valid cliques
         for (int i = 0; i < num_cliques; ++i) {
            const size_t start = beg[i];
            const size_t end   = beg[i + 1];

            if (start != end) {
               beg[current_ncliques ] = start;
               type[current_ncliques] = type[i];
               corresponding_row[current_ncliques] = corresponding_row[i];
               ++current_ncliques;
            }
         }

         // always keep final sentinel position (end of data)
         beg[current_ncliques] = beg[num_cliques];

         num_cliques = static_cast<int>(current_ncliques );
         if (num_cliques == 0) {
            beg.assign(1, 0);
            data.resize(0);
            type.resize(0);
            corresponding_row.resize(0);
            return;
         }
         // resize to new compact size
         beg.resize(current_ncliques  + 1);
         corresponding_row.resize(current_ncliques);
         type.resize(current_ncliques);
      }

      /* Construct a transposed vector list */
      VectorList
      transpose() {
         VectorList transposed;

         /* compute value counts */
         assert(maxVal > 0);
         std::vector<int> count(maxVal, 0);
         for (int i = 0; i < num_cliques; i++) {
            for (const auto &v: (*this)[i]) {
               assert(( v >= 0 ) && ( v < maxVal ));
               ++count[v];
            }
         }

         /* compute beg (for bucket sort) */
         transposed.beg.resize(maxVal + 1);
         transposed.beg[0] = 0;
         for (int v = 1; v <= maxVal; v++) {
            transposed.beg[v] = transposed.beg[v - 1] + count[v - 1];
         }
         assert(transposed.beg[maxVal] == nNonzeros());

         std::vector<size_t> start = transposed.beg;

         transposed.data.resize(nNonzeros());

         /* bucket sort */
         for (int i = 0; i < num_cliques; i++) {
            for (const auto &v: (*this)[i])
               transposed.data[start[v]++] = i;
         }

         assert([&]{
            for (int v = 0; v < maxVal; ++v)
            if (start[v] != transposed.beg[v + 1]) return false;
            return true;
            }());

         transposed.num_cliques = maxVal;
         transposed.maxVal = num_cliques;

         return transposed;
      }

      /* Comparison operators */
      bool
      operator==(const VectorList &other) const {
         if (nVectors() != other.nVectors())
            return false;
         if (maxValue() != other.maxValue())
            return false;
         if (nNonzeros() != other.nNonzeros())
            return false;
         if (!std::equal(beg.begin(), beg.end(), other.beg.begin()))
            return false;
         if (!std::equal(data.begin(), data.end(), other.data.begin()))
            return false;
         return true;
      }

      bool
      operator!=(const VectorList &other) const {
         return !(*this == other);
      }

   private:
      int num_cliques = 0; //< number of vectors
      int maxVal = 1; //< upper bound on integer values
      std::vector<size_t> beg; //< size k+1
      std::vector<int> data; //< size #nnz
      // helper function to handle addition
      template<typename ForwardIterator>
      inline void
      add(ForwardIterator first, ForwardIterator last) {
         data.insert(data.end(), first, last);
         beg.push_back(data.size());
         num_cliques++;
      }
   };


   class CliqueTable {
   public:
      /* Getters */
      inline int
      nCliques() const {
         return cliques.nVectors();
      }

      inline int
      ncols() const {
         return n;
      }

      inline int
      nNonzeros() const {
         return cliques.nNonzeros();
      }

      const inline Span<const int>
      getClique(const int cl) const {
         assert(cl >= 0 && cl < cliques.nVectors());
         return cliques[cl];
      }

      inline bool
      cliqueIsEqual(const int cl) const {
         assert(cl >= 0 && cl < cliques.nVectors());
         return (type[cl] == 'E');
      }

      const inline Span<const int>
      getLit(const int lit) const {
         assert(hasLitwise);
         assert(lit >= 0);
         assert(lit < 2 * n);

         return literals[lit];
      }

      /* Is the column removed from the clique table (its literals are dropped in the next compress) */
      inline bool
      isColumnRemoved(const int col) const {
         assert(col >= 0 && col < n);
         return static_cast<size_t>(col) < removed_cols.size() && removed_cols[col];
      }

      /* Remove the column from the clique table, e.g., since its meaning changed.
       * Its literals are ignored from now on and dropped in the next compress. */
      void
      removeColumn(const int col) {
         assert(col >= 0 && col < n);
         if (removed_cols.size() < static_cast<size_t>(n))
            removed_cols.resize(n, 0);
         removed_cols[col] = 1;
      }

      /* Upgrade the clique to an equation, i.e., exactly one of its literals is true */
      void
      setCliqueEqual(const int cl) {
         assert(cl >= 0 && cl < cliques.nVectors());
         type[cl] = 'E';
      }

      /* Set the number of columns (this invalidates the litwise repr) */
      inline void
      setNcols(const int _n) {
         n = _n;
         cliques.setMaxValue(2 * n);
         hasLitwise = false;
      }

      /* Add a clique to the cliquetable */
      void
      add(const Vec<int> &clique, const bool isEqual, const int corresponding_row) {
         assert(!clique.empty());
         cliques.add(clique);
         type.push_back(isEqual ? 'E' : 'L');
         corresponding_rows.push_back(corresponding_row);
         hasLitwise = false;
      }

      /* Store that the given row is now the given clique, and that the cliques of
       * this row and of the rows in contained may be contained in it. The clique
       * table does not change until applyStrengthenedCliques() is called. */
      void
      addStrengthenedClique(const Vec<int> &clique, const int row, const Vec<int> &contained) {
         assert(!clique.empty());
         const int index = strengthened.nVectors();
         strengthened.add(clique);
         strengthened_rows.push_back(row);
         replaced_rows.emplace_back(row, index);
         for (const int r: contained)
            replaced_rows.emplace_back(r, index);
      }

      /* Add the stored strengthened cliques and remove the cliques they replace,
       * i.e., the cliques of the stored rows that are contained in them. Other
       * cliques of these rows are kept. This changes the indices of the cliques. */
      void
      applyStrengthenedCliques() {
         const int nstrengthened = strengthened.nVectors();
         if (nstrengthened == 0)
            return;

         std::sort(replaced_rows.begin(), replaced_rows.end());

         // the cliques in the table that may be contained in a strengthened clique
         std::vector<std::pair<int, int>> candidates;
         for (int cl = 0; cl < nCliques(); ++cl) {
            const int row = corresponding_rows[cl];
            if (row == -1)
               continue;
            for (auto it = std::lower_bound(replaced_rows.begin(), replaced_rows.end(),
                                            std::make_pair(row, 0));
                 it != replaced_rows.end() && it->first == row; ++it)
               candidates.emplace_back(it->second, cl);
         }
         std::sort(candidates.begin(), candidates.end());

         std::vector<char> replaced(nCliques(), 0);
         std::vector<char> strengthened_type(nstrengthened, 'L');
         std::vector<int> mark(2 * static_cast<size_t>(n), -1);
         int marked = -1;
         for (const auto &candidate: candidates) {
            const int index = candidate.first;
            const int cl = candidate.second;
            if (marked != index) {
               for (const int lit: strengthened[index])
                  mark[lit] = index;
               marked = index;
            }
            bool contained = true;
            bool has_removed_column = false;
            for (const int lit: cliques[cl]) {
               if (isColumnRemoved(varFromLit(lit, n).first))
                  has_removed_column = true;
               else if (mark[lit] != index) {
                  contained = false;
                  break;
               }
            }
            if (!contained)
               continue;
            replaced[cl] = 1;
            // a literal of the contained clique is true, hence also one of the strengthened clique
            if (type[cl] == 'E' && !has_removed_column)
               strengthened_type[index] = 'E';
         }

         VectorList new_cliques;
         std::vector<char> new_type;
         std::vector<int> new_rows;
         auto append = [&](const Span<const int> clique, const char clique_type, const int row) {
            new_cliques.add(Vec<int>(clique.begin(), clique.end()));
            new_type.push_back(clique_type);
            new_rows.push_back(row);
         };
         for (int cl = 0; cl < nCliques(); ++cl)
            if (!replaced[cl])
               append(cliques[cl], type[cl], corresponding_rows[cl]);
         for (int index = 0; index < nstrengthened; ++index)
            append(strengthened[index], strengthened_type[index], strengthened_rows[index]);
         new_cliques.setMaxValue(2 * n);

         cliques = std::move(new_cliques);
         type = std::move(new_type);
         corresponding_rows = std::move(new_rows);
         strengthened = VectorList();
         strengthened_rows.clear();
         replaced_rows.clear();
         hasLitwise = false;
         constructLitWiseRepr();
      }

      /* Construct literal wise representation */
      void
      constructLitWiseRepr() {
         if (hasLitwise)
            return;

         literals = cliques.transpose();
         hasLitwise = true;
      }

      void
      compress(const std::pair<Vec<int>, Vec<int> >::first_type &row_mapping,
               const std::pair<Vec<int>, Vec<int> >::first_type &col_mapping,
               const bool full = false) {
         applyStrengthenedCliques();
         assert(corresponding_rows.size() == static_cast<size_t>(nCliques()));
         assert(type.size() == static_cast<size_t>(nCliques()));
         assert(cliques.nVectors() == nCliques());
         //TODO maybe we want to delete the cliques?
         for (int i = 0; i < nCliques(); i++)
               corresponding_rows[i] = corresponding_rows[i] == -1 ? -1 : row_mapping[corresponding_rows[i]];

         int red_col_size = 0;
         for (const int i: col_mapping)
            if (i != -1)
               red_col_size++;
         n = red_col_size;
         //TODO: compressing can lead to variable fixings. This is currently fine since this data will be found in trivialPresolving. If however, the clique table gets more elaborted this needs to be extended to take variable fixings.
         cliques.compress(col_mapping, n, type, removed_cols);
         removed_cols.clear();
         cliques.remove_empty_cliques(type,corresponding_rows);
         hasLitwise = false;
         constructLitWiseRepr();
      }

      int
      get_corresponding_row(const int cl) const {return corresponding_rows[cl];}

      // void print(const Vec<int>& mapping, const Vec<std::string>& varnames) const {
         // std::cout << "Clique table has " << nCliques() << " cliques" << std::endl;
         // for (int i = 0; i < nCliques(); i++) {
         //    auto clique = cliques[i];
         //    for (const int lit : clique) {
         //       const auto var = varFromLit(lit, n);
         //       const auto sign = var.second ? "+" : "-";
         //       std::cout << sign << varnames[mapping[var.first]] << " ";
         //    }
         //    std::cout << std::string(type[i] == 'E' ? "E" : "-")  << std::endl;
         // }
         // std::cout << std::endl;
      // };

   private:
      VectorList cliques; //< clique repr
      std::vector<char> type; //< 'E' for equality cliques, 'L' for the others
      std::vector<int> corresponding_rows;
      std::vector<char> removed_cols; //< columns removed from the clique table (dropped in the next compress)
      VectorList literals; //< literal repr
      VectorList strengthened; //< cliques to be added by applyStrengthenedCliques()
      std::vector<int> strengthened_rows; //< corresponding rows of the cliques in strengthened
      std::vector<std::pair<int, int>> replaced_rows; //< (row, index in strengthened) of the rows whose cliques may be replaced
      int n = 0; //< number of columns
      bool hasLitwise = false; //< is the literal wise repr valid?
   };
} // namespace papilo

#endif /* CLIQUETABLE_H */
