

//=================================
// include guard
#ifndef ARRAYOPS_HPP
#define ARRAYOPS_HPP

// template <class T>
// class Array2D; //fwd declaration

// #include "array_template.hpp"

#include <cmath>

// addition of Array2Ds + scalar
template <class T>
Array2D<T> 
operator+(const Array2D<T>& a, T const& b) {

    Array2D<T> result(a.rows(),a.cols());

    int size = a.size();
    for(size_t i=0; i < size; i++) {
    	result.data()[i] = a.data()[i] + b;
    }
    return result;
}

// addition of two Array2Ds
template <class T>
Array2D<T> 
operator+(const Array2D<T>& a, const Array2D<T>& b) {
	assert(a.rows() == b.rows());
	assert(a.cols() == b.cols());

    Array2D<T> result(a.rows(),a.cols());

    int size = a.size();
    for(size_t i=0; i < size; i++) {
    	result.data()[i] = a.data()[i] + b.data()[i];
    }
    return result;
}



// subtraction of Array2Ds - scalar
template <class T>
Array2D<T> 
operator-(const Array2D<T>& a, T const& b) {

    Array2D<T> result(a.rows(),a.cols());

    int size = a.size();
    for(size_t i=0; i < size; i++) {
    	result.data()[i] = a.data()[i] - b;
    }
    return result;
}

// subtraction of two Array2Ds
template <class T>
Array2D<T> 
operator-(const Array2D<T>& a, const Array2D<T>& b) {
	assert(a.rows() == b.rows());
	assert(a.cols() == b.cols() );

    Array2D<T> result(a.rows(),a.cols() );

    int size = a.size();
    for(size_t i=0; i < size; i++) {
    	result.data()[i] = a.data()[i] - b.data()[i];
    }
    return result;
}


// multiplication of scalar and Array2D
template<typename T>
Array2D<T> 
operator*(T const& s, Array2D<T> const& a)
{
    Array2D<T> result(a.rows(),a.cols());
    for (size_t k = 0; k<a.size(); ++k) {
        result.data()[k] = s*a.data()[k];
    }
    return result;
}
template<typename T>
Array2D<T> 
operator*(Array2D<T> const& a, T const& s)
{
    Array2D<T> result(a.rows(),a.cols());
    for (size_t k = 0; k<a.size(); ++k) {
        result.data()[k] = s*a.data()[k];
    }
    return result;
}


// elementwise multiplication of two Array2Ds
template <class T>
Array2D<T> 
operator*(const Array2D<T>& a, const Array2D<T>& b) {
	assert(a.rows() == b.rows());
	assert(a.cols() == b.cols());

    Array2D<T> result(a.rows(),a.cols());

    int size = a.size();
    for(size_t i=0; i < size; i++) {
    	result.data()[i] = a.data()[i] * b.data()[i];
    }
    return result;
}


// elementwise division of an Array2D by a scalar
template<typename T>
Array2D<T> 
operator/(Array2D<T> const& a , T const& s )
{
    Array2D<T> result(a.rows(),a.cols());
    for (size_t k = 0; k<a.size(); ++k) {
        result.data()[k] = a.data()[k]/s;
    }
    return result;
}


// matmul of two Array2D into a third
/**
    this matmul creates a new Array2D, c.
*/
template <class T>
Array2D<T> 
matmul(const Array2D<T>& a, const Array2D<T>& b) {

	assert(a.cols() == b.rows());

    Array2D<T> c(a.rows(),b.cols());
    c = 0.;

    for( size_t i=0; i<a.rows(); ++i ) {
        for( size_t k=0; k<b.cols(); ++k ) {
            c(i,k) = a(i,0) * b(0,k);
        }
        for( size_t j=1; j<a.cols(); ++j ) {
            for( size_t  k=0; k<b.cols(); ++k ) {
                c(i,k) += a(i,j) * b(j,k);
            }
        }
    }


    // for (size_t i = 0; i < a.rows(); i++) {
    //     for (size_t k = 0; k < a.cols(); k++) {
    //         for (size_t j = 0; j < b.cols(); j++) {
    //             c(i, j) += a(i, k) * b(k, j);
    //         }
    //     }
    // }
    return c;
}



// matmul of two Array2D into a third
/**
    this matmul over-writes Array2D c
*/
template <class T>
Array2D<T> 
matmul(const Array2D<T>& a, const Array2D<T>& b, Array2D<T>& c) {
    
	assert(a.cols() == b.rows());
    assert(a.rows() == c.rows());
	assert(b.cols() == c.cols());

    c = 0.;

    for( size_t i=0; i<a.rows(); ++i ) {
        for( size_t k=0; k<b.cols(); ++k ) {
            c(i,k) = a(i,0) * b(0,k);
        }
        for( size_t j=1; j<a.cols(); ++j ) {
            for( size_t  k=0; k<b.cols(); ++k ) {
                c(i,k) += a(i,j) * b(j,k);
            }
        }
    }

    // for (size_t i = 0; i < a.rows(); i++) {
    //     for (size_t k = 0; k < a.cols(); k++) {
    //         for (size_t j = 0; j < b.cols(); j++) {
    //             c(i, j) += a(i, k) * b(k, j);
    //         }
    //     }
    // }
    return c;
}


// multiplication of Array2D and scalar
// addition of scalar and Array2D
// addition of Array2D and scalar
//...



// Dot of two Array2Ds
// this matmul creates a new Array2D, c.
template <class T>
Array2D<T> 
Dot(const Array2D<T>& a, const Array2D<T>& b) {
	assert(a.cols() == b.rows());
    Array2D<T> c(a.rows(),b.cols());
    c = 0.;
    for( size_t i=0; i<a.rows(); ++i ) {
        for( size_t k=0; k<b.cols(); ++k ) {
            c(i,k) = a(i,0) * b(0,k);
        }
        for( size_t j=1; j<a.cols(); ++j ) {
            for( size_t  k=0; k<b.cols(); ++k ) {
                c(i,k) += a(i,j) * b(j,k);
            }
        }
    }
    return c;
}


// Makes a m x m matrix with all diagonal elements to 1, and other elements
// to 0.
// template <class T>
// Array2D<T> 
// makeIdentity(size_t m) {
//     Array2D<T> c(m,m);
//     c = 0.;
//     for(size_t i = 0; i < c.rows(); ++i ) {
//         c(i,i) = 1.0;
//     }
//     return c;
// }



// for the unused Gauss-Seidel inverse (replaced by Eigen)
// template <class T>
// T Dotscalar(const Array2D<T>& a, const Array2D<T>& b) {
// 	assert(a.cols() == 1);
// 	assert(b.cols() == 1);
// 	assert(a.rows() == b.rows());

//     T c;
//     c = 0.;
//     for( size_t i=0; i<a.rows(); ++i ) {
//         for( size_t k=0; k<b.rows(); ++k ) {
//             c += a(i,0) * b(k),0;
//         }
//     }
//     return c;
// }


// unused, but old one seems wrong and has possibly confusing name
// leaving it above for future work if I choose to compute my own 5x5 inverses again. 
// (replaced by Eigen)
template <class T>
T Dotscalar(const Array2D<T>& a, const Array2D<T>& b) {
	assert(a.cols() == 1);
	assert(b.cols() == 1);
	assert(a.rows() == b.rows());

    T c;
    c = 0.;
    // 
    for( int i=0; i<a.rows(); ++i ) {
        c += a(i,0) * b(i,0);
    }
    return c;
}

// Cross two 1D Array2Ds
// this matmul creates a new 1D Array2D, c.
template <class T>
Array2D<T> 
Cross(const Array2D<T>& a, const Array2D<T>& b) {
	assert(a.cols() == b.rows());
	assert(a.cols() == 1);
	assert(b.rows() == 1);

    Array2D<T> c(a.rows(),1);

    c(0,0) =   a(1,0)*b(2,0) - a(2,0)*b(1,0);
    c(1,0) = -(a(0,0)*b(2,0) - a(2,0)*b(0,0));
    c(2,0) =   a(0,0)*b(1,0) - a(1,0)*b(0,0);

    return c;
}


//
//***********************************************************
// misc functions
template <class T>
T MaxColVal(Array2D<T> A, int col) {
  T max_ = 0.0;
  for (int i = 0; i < A.rows(); i++) {
    max_ = std::max(max_,A(i,col));
  }
  return max_;
}


template <class T>
Array2D<T>
abs( Array2D<T>& A ) {
    Array2D<T> result(A.rows(),A.cols());
    for (int i = 0; i < A.size(); i++) {
        result.data()[i] = abs( A.data()[i] );
    }
    return result;
}



// inverse


// Gauss Siedel Solve Am = b
/**
*    a m = b
*    n = inv(a)*b
* 
*/
template <class T>
Array2D<T> 
GaussSeidelInv(const Array2D<T>& a, 
                        Array2D<T>& m, 
                        const Array2D<T>& b) {
    
	assert(a.cols() == b.rows());
    assert(a.rows() == m.rows());
	assert(b.cols() == m.cols());

    int p = a.rows(); // a = pxp matrix


    Array2D<T> n = m; // bad sizing.  The ans size = size(a)
    n = 0;
    Array2D<T> np1 = n;

    int q   = 100;
    T convg = 10.;
    T tol   = 1.0;


        while (q > 0 && convg > tol) {
        for (size_t i = 0; i < p; i++) {
            //np1 = m;
            n(i) = b(i) / a(i,i);
            for (size_t j = 0; j < p; j++) {
                if (j == i){
                    continue;
                }
                np1(i) = -m(i);
                  n(i) =  n(i) - ( ( a(i,j) / a(i,i) ) * m(j) );
                  m(i) =  n(i);
            }
            //cout<<"x"<<i + 1 << "="<<n[i]<<" ";
        }
        //cout << "\n";
        convg = Dotscalar(n,np1);
        q--;
    }
    if (q==0) n.istat = 1;
    return n;
}


template <typename T>
Array2D<T> Array2D<T>::invert() {
    //JET_ASSERT(isSquare());
    if (not isSquare()) {
        std::cout << "ERROR, trying to directly invert nonsquare matrix " << std::endl;
        std::exit(EXIT_FAILURE);
    }

    // Computes inverse matrix using Gaussian elimination method.
    // https://martin-thoma.com/solving-linear-equations-with-gaussian-elimination/
    size_t n = rows();
    Array2D& a = *this;
    
    //Array2D<T> rhs(true, n, n);
    Array2D<T> rhs = Array2D<T>::identity(n);
    //cout << "this is the identity: \n";
    //rhs.print();

    // Partial pivoting
    for (size_t i = 0; i < n; ++i) {
        // Search for maximum in this column
        T maxEl = std::abs(a(i, i));
        size_t maxRow = i;
        for (size_t k = i+1; k < n; k++) {
            if ( std::abs(a(k, i)) > maxEl ) {
                maxEl = std::abs(a(k, i));
                maxRow = k;
            }
        }

        // Swap maximum row with current row (column by column)
        //if (maxRow != i) {
        //for (size_t k = i; k < n; ++k) {
        // // for (size_t k = i; k < n+1; ++k) {
        for (size_t k = i+1; k < n; ++k) {
            // std::swap(a(maxRow, k), a(i, k));
            // std::swap(rhs(maxRow, k), rhs(i, k));
            T tmp = a[maxRow][k];
            a[maxRow][k] = a[i][k];
            a[i][k] = tmp;
        }
        //}

        // Make all rows except this one 0 in current column
        // for (size_t k = 0; k < n; ++k) {
        //     if (k == i) {
        //         continue;
        //     }
        for (size_t k = i+1; k < n; k++) {
            T c = -a(k, i) / a(i, i);
            //for (size_t j = 0; j < n; ++j) {
            // // for (size_t j = i; j < n+1; j++) {
            for (size_t j = i+1; j < n; j++) {
                //rhs(k, j) += c * rhs(i, j);
                if (i == j) {
                    a(k, j) = 0;
                // } else if (i < j) {
                //     a(k, j) += c * a(i, j);
                // }
                } else {
                    a(k, j) += c * a(i, j);
                }
            }
        }

        // Scale
        // for (size_t k = 0; k < n; ++k) {
        //     T c = 1 / a(k, k);
        //     for (size_t j = 0; j < n; ++j) {
        //         a(k, j) *= c;
        //         rhs(k, j) *= c;
        //     }
        // }
    }


    // Solve equation Ax=b for an upper triangular matrix A
    // Array2D<T> x(n,1);
    // for (int i=n-1; i>=0; i--) {
    //     x[i][0] = a[i][n]/a[i][i];
    //     for (int k=i;k>=0; k--) {
    //         a[k][n] = a[k][n] - ( x[i][0]* a[k][i] );
    //     }
    // }

    //set(rhs);
    return a;
}



template <typename T>
Array2D<T> Array2D<T>::inverse() const {

    //JET_ASSERT(isSquare());
    if (not isSquare()) {
        std::cout << "ERROR, trying to directly invert nonsquare matrix " << std::endl;
        std::exit(EXIT_FAILURE);
    }

    // Computes inverse matrix using Gaussian elimination method.
    // https://martin-thoma.com/solving-linear-equations-with-gaussian-elimination/
    size_t n = rows();
    //Array2D& a = *this; // const - non const bug!
    Array2D a = *this;  // work on a copy; *this is const
    //Array2D<T> rhs = makeIdentity(n);
    // Array2D<T> rhs(n,n); 
    // rhs = makeIdentity(n);
    //Array2D<T> rhs(true, n, n); // - now replaced by a named factory function
    Array2D<T> rhs = Array2D<T>::identity(n);
    //cout << "is this the identity?: \n";
    //print(rhs);

    // Partial pivoting
    for (size_t i = 0; i < n; ++i) {
        // Search for maximum in this column
        T maxEl = std::fabs(a(i, i));
        size_t maxRow = i;
        for (size_t k = i + 1; k < n; ++k) {
            if (std::fabs(a(k, i)) > maxEl) {
                maxEl = std::fabs(a(k, i));
                maxRow = k;
            }
        }

        // Swap maximum row with current row (column by column)
        if (maxRow != i) {
            for (size_t k = i; k < n; ++k) {
                std::swap(a(maxRow, k), a(i, k));
                std::swap(rhs(maxRow, k), rhs(i, k));
            }
        }

        // Make all rows except this one 0 in current column
        for (size_t k = 0; k < n; ++k) {
            if (k == i) {
                continue;
            }
            T c = -a(k, i) / a(i, i);
            for (size_t j = 0; j < n; ++j) {
                rhs(k, j) += c * rhs(i, j);
                if (i == j) {
                    a(k, j) = 0;
                } else if (i < j) {
                    a(k, j) += c * a(i, j);
                }
            }
        }

        // Scale
        for (size_t k = 0; k < n; ++k) {
            T c = 1 / a(k, k);
            for (size_t j = 0; j < n; ++j) {
                a(k, j) *= c;
                rhs(k, j) *= c;
            }
        }
    }

    return rhs;
}

// template <typename T>
// Array2D<T> Array2D<T>::inverse() const
// {
//     Array2D<T> mat(rows(),cols());
//     size_t row, column, step;
//     size_t rows = nrows;
//     T mult;

//     size_t i = 0, j = 0, k = 0, n = 0;
//     T d = 0.0;

//     mat = 0.0;
//     // Initializing Right-hand side to identity matrix
//     for( i = 0; i < n; ++i)
//     {
//         // for(j = 0; j < 2*n; ++j)
//         // {
//         //     if(j == (i+n))
//         //     {
//         //         mat[i][j] = 1;
//         //     }
//         // }
//         mat[i][i] = 1.0;
//     }


//     // Partial pivoting
//     for(i = n; i > 1; --i)
//     {
//         if(mat[i-1][1] < mat[i][1])
//         {
//             for(j = 0; j < 2*n; ++j)
//             {
//                 d = mat[i][j];
//                 mat[i][j] = mat[i-1][j];
//                 mat[i-1][j] = d;
//             }
//         }
//     }





//     // Pivoted output
//     //cout << "Pivoted output: " << std::endl;
//     // for( i = 0; i < n; ++i)
//     // {
//     //     for(j = 0; j < 2*n; ++j)
//     //     {
//     //         std::cout << mat[i][j] << "\t";
//     //     }
//     //     std::cout << std::endl;
//     // }
//     // std::cout << std::endl;
    
//     // Reducing To Diagonal Matrix
//     for(i = 0; i < n; ++i)
//     {
//         for(j = 0; j < 2*n; ++j)
//         {
//             if(j != i)
//             {
//                 d = mat[j][i] / mat[i][i];
//                 for(k = 0; k < n*2; ++k)
//                 {
//                     mat[j][k] -= mat[i][k]*d;
//                 }
//             }
//         }
//     }



//     // Reducing To Unit Matrix
//     for(i = 0; i < n; ++i)
//     {
//         d = mat[i][i];
//         for(j = 0; j < 2*n; ++j)
//         {
//             mat[i][j] = mat[i][j]/d;
//         }
//     }
    

//     return mat;
// }


// overload negation
template<typename T>
Array2D<T> 
operator-(Array2D<T> const& a)
{
    Array2D<T> result(a.rows(),a.cols());
    for (size_t k = 0; k<a.size(); ++k) {
        result.data()[k] = -1.0*a.data()[k];
    }
    return result;
}


#endif // ARRAYOPS_HPP