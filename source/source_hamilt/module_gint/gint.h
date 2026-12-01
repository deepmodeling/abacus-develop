#ifndef ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_H
#define ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_H

#include "gint_info.h"
#include "gint_type.h"
#include <cassert>
#include <memory>

namespace ModuleGint
{

class Gint
{
  public:
    // Legacy solver entry points use the grid registered by the owning solver.
    Gint() : gint_info_(solver_info_) {}
    explicit Gint(const GintInfo &info) : gint_info_(&info) {}
    virtual ~Gint() = default;

    static void set_gint_info(GintInfo *info) { solver_info_ = info; }

    static const GintInfo &get_gint_info()
    {
        // set_gint_info() must have been called by the owning ESolver before any
        // grid integration runs; dereferencing a null gint_info_ here would be UB.
        assert(solver_info_ != nullptr && "Gint::set_gint_info() has not been called");
        return *solver_info_;
    }

  protected:
    const GintInfo *const gint_info_;

  private:
    static const GintInfo *solver_info_;
};

} // namespace ModuleGint

#endif // ABACUS_SOURCE_HAMILT_MODULE_GINT_GINT_H
