#ifndef MODULE_BASE_YLM_BATCH_H
#define MODULE_BASE_YLM_BATCH_H

#include "source_base/matrix.h"
#include "source_base/vector3.h"

namespace ModuleBase
{

class YlmReal
{
  public:
    /**
     * @brief Evaluate real spherical harmonics for a matrix of directions.
     *
     * @param lmax2 Number of channels, (lmax+1)^2.
     * @param ng Number of directions.
     * @param g Cartesian coordinates of the input vectors.
     * @param ylm Output with one row per channel and one column per direction.
     * Exact zero vectors use the positive y direction.
     */
    static void Ylm_Real(
        const int lmax2,
        const int ng,
        const ModuleBase::Vector3<double> *g,
        matrix &ylm);

    /**
     * @brief Evaluate real spherical harmonics for packed directions.
     *
     * @param ctx Execution device.
     * @param lmax2 Number of channels, (lmax+1)^2.
     * @param ng Number of directions.
     * @param g Packed Cartesian coordinates, [ng,3].
     * @param ylm Output with one row per channel and one column per direction.
     * Exact zero vectors use the positive y direction.
     */
    template <typename FPTYPE, typename Device>
    static void Ylm_Real(
        Device *ctx,
        const int lmax2,
        const int ng,
        const FPTYPE *g,
        FPTYPE *ylm);

    /**
     * @brief Cartesian angular gradients for packed xyz input vectors.
     * @param lmax2 Number of channels, (lmax+1)^2.
     * @param ng Number of points.
     * @param g Input coordinates, [ng,3].
     * @param grad Output [lmax2,ng] for one axis or [3,lmax2,ng] for all.
     * @param axis 0, 1 or 2 for one axis, 3 for all axes.
     * The PW batch convention assigns zero to the exact zero-momentum entry.
     */
    template <typename Real>
    static void grad_sph_harm(
        int lmax2,
        int ng,
        const Real *g,
        Real *grad,
        int axis);

    /**
     * @brief Evaluate values and all three angular gradients for packed coordinates [ng,3].
     * Values have shape [lmax2,ng] and gradients [3,lmax2,ng].
     * At zero momentum the values use the positive y axis and the gradients vanish.
     */
    template <typename Real>
    static void value_grad(
        int lmax2,
        int ng,
        const Real *g,
        Real *values,
        Real *grad);
};

} // namespace ModuleBase

#endif
