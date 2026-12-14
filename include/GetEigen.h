#ifndef GET_EIGEN_H
#define GET_EIGEN_H

//-----------------------------------------------------------------
// Eigen is header-only and included the portable way: <Eigen/Dense>.
// The Makefile finds it with pkg-config, or:  make EIGEN_INC=<path>
//
// Here are some options for installing Eigen on your system:
//
//   System          Install                                   Include path
//   --------------  ----------------------------------------  ---------------------------------
//   Ubuntu / WSL    sudo apt install libeigen3-dev pkg-config  /usr/include/eigen3
//   macOS           brew install eigen pkg-config              $(brew --prefix)/include/eigen3
//   Windows MSYS2   pacman -S mingw-w64-ucrt-x86_64-eigen3     /ucrt64/include/eigen3
//-----------------------------------------------------------------
#include <Eigen/Dense>   // includes Eigen/Core

#endif // GET_EIGEN_H


