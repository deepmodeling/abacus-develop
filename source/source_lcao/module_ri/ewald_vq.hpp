//=======================
// AUTHOR : jiyy
// DATE :   2024-03-08
//=======================

#ifndef EWALD_VQ_HPP
#define EWALD_VQ_HPP

// Ewald_Vq is a template, so its members are defined in headers. They are
// grouped by subject:
//   ewald_vq_init.hpp        initialisation
//   ewald_vq_gauss.hpp       Gaussian blocks
//   ewald_vq_realspace.hpp   real-space blocks
//   ewald_vq_reciprocal.hpp  reciprocal-space blocks and Ewald sums
//   ewald_vq_tail.hpp        check of the real-space range of the Ewald sums

#include "ewald_vq_init.hpp"
#include "ewald_vq_gauss.hpp"
#include "ewald_vq_realspace.hpp"
#include "ewald_vq_reciprocal.hpp"
#include "ewald_vq_tail.hpp"

#endif
