#ifndef ABACUS_SHARED_RADIAL_TABLES_TEST_H
#define ABACUS_SHARED_RADIAL_TABLES_TEST_H

#include "source_base/parallel_reduce.h"
#include "source_lcao/center2orb_orb11.h"
#include "source_lcao/center2orb_orb21.h"
#include <cmath>
#include <gtest/gtest.h>
#include <memory>
#include <utility>
#include <vector>

class SharedRadialTablesTest : public testing::Test
{
  public:
    using WeakOwner = std::weak_ptr<const Parallel_Common::SharedDoubleBuffer>;

    static std::vector<WeakOwner> owners(const Center2_Orb::Orb11 &orbital) { return {orbital.radial_storage_}; }

    static std::vector<WeakOwner> owners(const Center2_Orb::Orb21 &orbital)
    {
        std::vector<WeakOwner> result;
        for (const std::pair<const int, Center2_Orb::Orb11> &pair : orbital.orb11s)
        {
            result.push_back(pair.second.radial_storage_);
        }
        return result;
    }

    template <typename Orbital>
    static bool storage_matches(const std::vector<std::unique_ptr<Orbital>> &orbitals, const bool shared)
    {
        int valid = !orbitals.empty();
        std::shared_ptr<const Parallel_Common::SharedDoubleBuffer> first;
        for (const std::unique_ptr<Orbital> &orbital : orbitals)
        {
            const std::vector<WeakOwner> observed = owners(*orbital);
            valid = valid && !observed.empty();
            for (const WeakOwner &weak : observed)
            {
                const std::shared_ptr<const Parallel_Common::SharedDoubleBuffer> owner = weak.lock();
                if (shared)
                {
                    valid = valid && owner && owner->node_size() >= 2 && owner->size() > 0;
                    if (!first)
                    {
                        first = owner;
                    }
                    // Compare ownership only inside this process, never MPI virtual addresses.
                    valid = valid && owner == first;
                }
                else
                {
                    valid = valid && !owner;
                }
            }
        }
        Parallel_Reduce::reduce_min(valid);
        return valid != 0;
    }

    static Numerical_Orbital_Lm make_orbital(const int l, const int index, const int nr)
    {
        const double dr = 0.02;
        const double cutoff = (nr - 1) * dr;
        std::vector<double> radial(nr);
        std::vector<double> rab(nr, dr);
        std::vector<double> values(nr);
        for (int ir = 0; ir < nr; ++ir)
        {
            const double r = ir * dr;
            const double tail = cutoff - r;
            const double exponent = -(0.7 + 0.03 * index) * r;
            radial[ir] = r;
            values[ir] = std::pow(r, l) * tail * tail * std::exp(exponent);
        }
        Numerical_Orbital_Lm orbital;
        const double *rab_ptr = rab.data();
        const double *radial_ptr = radial.data();
        const double *values_ptr = values.data();
        orbital.set_orbital_info(
            "X", 0, l, index, nr, rab_ptr, radial_ptr, Numerical_Orbital_Lm::Psi_Type::Psi, values_ptr, 65, 0.1, 0.01,
            false, true, true);
        return orbital;
    }

    static std::vector<Numerical_Orbital_Lm> make_basis(const int cycle)
    {
        const int short_nr = 81 - 10 * cycle;
        const int long_nr = 101 - 10 * cycle;
        std::vector<Numerical_Orbital_Lm> basis;
        const int angular[] = {0, 0, 1, 2, 2, 1};
        const int lengths[] = {short_nr, long_nr, long_nr, short_nr, long_nr, short_nr};
        for (int index = 0; index < 6; ++index)
        {
            const int l = angular[index];
            const int nr = lengths[index];
            const Numerical_Orbital_Lm orbital = make_orbital(l, index, nr);
            basis.push_back(orbital);
        }
        return basis;
    }

    static std::vector<ModuleBase::Vector3<double>> positions(const double cutoff)
    {
        const double inside = cutoff - 0.03;
        const double outside = cutoff + 0.1;
        std::vector<ModuleBase::Vector3<double>> result;
        for (const double distance : {0.0, 0.73, inside, outside})
        {
            const double x = 0.8 * distance;
            const double y = 0.36 * distance;
            const double z = 0.48 * distance;
            result.emplace_back(x, y, z);
        }
        return result;
    }

    static std::vector<ModuleBase::Vector3<double>> partition_positions(const double cutoff)
    {
        std::vector<ModuleBase::Vector3<double>> points = positions(cutoff);
        // Probe half a mesh step past each eight-row boundary.
        for (double r = 0.01; r < cutoff; r += 0.16)
        {
            points.emplace_back(0.6 * r, 0.8 * r, 0.0);
        }
        return points;
    }

    static void compare(const double actual, const double expected)
    {
        const double tolerance = 2e-11 * (1.0 + std::abs(expected));
        EXPECT_NEAR(actual, expected, tolerance);
    }

    static void compare(const ModuleBase::Vector3<double> &actual, const ModuleBase::Vector3<double> &expected)
    {
        const ModuleBase::Vector3<double> difference = actual - expected;
        const double error = difference.norm();
        const double tolerance = 2e-10 * (1.0 + expected.norm());
        EXPECT_LT(error, tolerance);
    }

    template <typename Orbital>
    static void release(std::vector<std::unique_ptr<Orbital>> &orbitals)
    {
        std::vector<WeakOwner> observed;
        for (const std::unique_ptr<Orbital> &orbital : orbitals)
        {
            const std::vector<WeakOwner> current = owners(*orbital);
            observed.insert(observed.end(), current.begin(), current.end());
        }
        // Every rank drops its final owners in the same order, before the next build.
        orbitals.clear();
        for (const WeakOwner &owner : observed)
        {
            EXPECT_TRUE(owner.expired());
        }
    }
};

#endif
