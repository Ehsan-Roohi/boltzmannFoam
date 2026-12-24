/*---------------------------------------------------------------------------*\
  boltzmannFoam: deterministic Boltzmann solver for OpenFOAM

  FFTW 3 interface for single and double precision. Any library with this
  interface can serve, for example MKL.

  This header has no OpenFOAM dependency.
\*---------------------------------------------------------------------------*/

#ifndef kinetic_fftwTraits_H
#define kinetic_fftwTraits_H

#include <fftw3.h>
#include <cstddef>

namespace kinetic
{

template<class Real> struct fftwTraits;

#define makeFftwTraits(Real, P)                                                \
template<> struct fftwTraits<Real>                                             \
{                                                                              \
    typedef P##_complex complex;                                               \
    typedef P##_plan plan;                                                     \
                                                                               \
    static Real* realArray(const std::size_t n) { return P##_alloc_real(n); }  \
    static complex* complexArray(const std::size_t n)                          \
    { return P##_alloc_complex(n); }                                           \
    static void free(void* p) { P##_free(p); }                                 \
                                                                               \
    static plan forward(const int n, Real* r, complex* c)                      \
    { return P##_plan_dft_r2c_3d(n, n, n, r, c, FFTW_MEASURE); }               \
    static plan backward(const int n, complex* c, Real* r)                     \
    { return P##_plan_dft_c2r_3d(n, n, n, c, r, FFTW_MEASURE); }               \
    static void execute(const plan p) { P##_execute(p); }                      \
    static void destroy(plan p) { P##_destroy_plan(p); }                       \
};

makeFftwTraits(double, fftw)
makeFftwTraits(float, fftwf)

#undef makeFftwTraits

} // End namespace kinetic

#endif
