#ifndef ABACUS_TB09_SPHERE_INTERNAL_H
#define ABACUS_TB09_SPHERE_INTERNAL_H

#include "tb09_sphere.h"

#ifdef __LIBXC

#include "source_hamilt/module_xc/libxc_host.h"
#include <stdexcept>
#include <xc.h>

namespace hamilt
{
namespace tb09
{
namespace detail
{
class Tb09SphereFunctional
{
  public:
    Tb09SphereFunctional() : function_{}, initialized_(false) {}

    ~Tb09SphereFunctional()
    {
        if (initialized_)
        {
            xc_func_end(&function_);
        }
    }

    Tb09SphereFunctional(const Tb09SphereFunctional &) = delete;
    Tb09SphereFunctional &operator=(const Tb09SphereFunctional &) = delete;

    void initialize(int functional, const char *message, int polarization)
    {
        if (XC_Functional_Libxc::init_func_host(&function_, functional, polarization) != 0)
        {
            throw std::runtime_error(message);
        }
        initialized_ = true;
    }

    xc_func_type *get() { return &function_; }

  private:
    xc_func_type function_;
    bool initialized_;
};

void add_spin_sphere(
    const Sphere &sphere,
    const std::vector<double> &occupation,
    int nproj,
    int nspin,
    double c,
    double sign,
    std::vector<double> &matrix);
} // namespace detail
} // namespace tb09
} // namespace hamilt

#endif
#endif // ABACUS_TB09_SPHERE_INTERNAL_H
