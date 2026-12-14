//=================================
// include guard
#ifndef __ARRAY_TEMPLATE_INCLUDED__
#define __ARRAY_TEMPLATE_INCLUDED__


//=================================
// Array2D<T>: a row-major 2D array (rows x cols) built on Storage<T>.
//
// Rule of zero: Array2D declares no destructor, copy, or move operations.
// Its members (a Storage<T> and two ints) already copy, move, and clean up
// correctly, so the compiler-generated versions are exactly right.
//=================================
// array class
#include <cassert>
#include <iostream>
#include <limits>
#include <string.h>
#include <sstream>

#include "storage.hpp"


// TODO (modern C++ cleanup commit): remove these.  using-declarations at
// global scope in a header leak into every file that includes it; several
// .cpp files currently rely on them.
//=================================
using std::cout;
using std::cin;
using std::endl;
using std::numeric_limits;
using std::ofstream;
using std::max;



// undefine to disable range checking
#define RANGE_CHECK



// undefine to disable range checking
#define RANGE_CHECK





class overdetermined : public std::domain_error{

   public:
     overdetermined() 
        : std::domain_error("solution is over-determined")
     {}
};

class underdetermined : public std::domain_error{

   public:
      underdetermined() 
         : std::domain_error("solution is under-determined")
      {}
};



// bracket_proxy lets a(r)[c] style access read as a[r][c].
template <typename ArrayClass, typename Result>
class bracket_proxy {
public:
    bracket_proxy(ArrayClass& A, int r) : A(A), r(r) {}
    Result& operator[](int c) { return A(r, c); }
    //const Result& operator[](int c){return const A(r,c); }
private:
    ArrayClass& A;
    int r;
};






template <class T>
class Array2D {
public:
    Array2D() = default;                       // empty 0 x 0 array

    // rows x cols, zero-filled
    Array2D(int numrows, int numcols)
        : nrows_(numrows), ncols_(numcols),
          data_(static_cast<std::size_t>(numrows) * numcols) {}

    // n x n identity matrix
    static Array2D identity(int n) {
        Array2D I(n, n);
        for (int i = 0; i < n; ++i) I(i, i) = T(1);
        return I;
    }

    // sizes
    int         rows() const noexcept { return nrows_; }
    int         cols() const noexcept { return ncols_; }
    std::size_t size() const noexcept { return data_.size(); }
    bool        isSquare() const noexcept { return nrows_ == ncols_; }

    // raw access (for loops over all entries)
    T*       data()       noexcept { return data_.data(); }
    const T* data() const noexcept { return data_.data(); }

    // element access: (row, col) and flat (i)
    T& operator()(int i, int j) {
        check_indices(i, j);
        return data_[static_cast<std::size_t>(i) * ncols_ + j];
    }
    const T& operator()(int i, int j) const {
        check_indices(i, j);
        return data_[static_cast<std::size_t>(i) * ncols_ + j];
    }
    T& operator()(int i) {
        check_index(i);
        return data_[i];
    }
    const T& operator()(int i) const {
        check_index(i);
        return data_[i];
    }

    // a[r][c] access
    bracket_proxy<Array2D, T> operator[](int r) {
        return bracket_proxy<Array2D, T>(*this, r);
    }

    // fill every entry with one value:  a = 0.;
    Array2D& operator=(const T& value) {
        for (std::size_t k = 0; k < size(); ++k) data_[k] = value;
        return *this;
    }

    // linear algebra (defined in arrayops.hpp)
    Array2D invert();
    Array2D inverse() const;

    // printing
    void print() const;
    std::ostringstream& print(std::ostringstream& out) const;

    int istat = 0;   // status flag set by GaussSeidelInv (see arrayops.hpp)

private:
    void check_indices(int i, int j) const {
        assert(i >= 0 && i < nrows_);
        assert(j >= 0 && j < ncols_);
        (void)i; (void)j;
    }
    void check_index(int i) const {
        assert(i >= 0 && static_cast<std::size_t>(i) < size());
        (void)i;
    }

    int        nrows_ = 0;
    int        ncols_ = 0;
    Storage<T> data_;
};


template <class T>
void Array2D<T>::print() const {
    auto oldp = std::cout.precision(std::numeric_limits<T>::digits10 + 1);
    for (int i = 0; i < nrows_; ++i) {
        std::cout << "\n";
        for (int j = 0; j < ncols_; ++j) {
            std::cout << (*this)(i, j) << " ";
        }
    }
    std::cout << "\n" << std::endl;
    std::cout.precision(oldp);
}


template <class T>
std::ostringstream& Array2D<T>::print(std::ostringstream& out) const {
    for (int i = 0; i < nrows_; ++i) {
        for (int j = 0; j < ncols_; ++j) {
            out << (*this)(i, j) << (j == ncols_ - 1 ? " \n" : " ");
        }
    }
    return out;
}


// free-function print for anything with rows(), cols(), and (i,j)
template <typename T>
void print(T const& c) {
    for (int i = 0; i < c.rows(); ++i) {
        std::cout << '\n';
        for (int j = 0; j < c.cols(); ++j) {
            std::cout << c(i, j) << ' ';
        }
    }
    std::cout << " \n" << std::endl;
}


#endif //ARRAY_TEMPLATE_HPP
