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

#ifndef _PAPILO_MISC_SPAN_HPP_
#define _PAPILO_MISC_SPAN_HPP_

#include <cstddef>
#include <cassert>


namespace papilo
{
   template <typename T>
   class Span {
   public:
      using element_type = T;
      using value_type = typename std::remove_cv<T>::type;
      using pointer = T*;
      using reference = T&;
      using iterator = T*;

      // Constructors
      Span() : ptr_(nullptr), size_(0) {}

      Span(T* ptr, std::size_t size)
         : ptr_(ptr), size_(size) {}

      Span(T* first, T* last)
         : ptr_(first), size_(static_cast<std::size_t>(last - first)) {}

      // Iterators
      iterator begin() const { return ptr_; }
      iterator end()   const { return ptr_ + size_; }

      // Element access
      reference operator[](std::size_t i) const {
         assert(i < size_);
         return ptr_[i];
      }

      reference front() const {
         assert(size_ > 0);
         return ptr_[0];
      }

      reference back() const {
         assert(size_ > 0);
         return ptr_[size_ - 1];
      }

      // Observers
      std::size_t size() const { return size_; }
      bool empty() const { return size_ == 0; }

      pointer data() const { return ptr_; }

      // Subspan
      Span<T> subspan(std::size_t offset, std::size_t count = npos) const {
         assert(offset <= size_);
         std::size_t rcount = (count == npos || offset + count > size_)
                              ? (size_ - offset)
                              : count;
         return Span<T>(ptr_ + offset, rcount);
      }

      static constexpr std::size_t npos = static_cast<std::size_t>(-1);

   private:
      T* ptr_;
      std::size_t size_;
   };

} // namespace papilo

#endif
