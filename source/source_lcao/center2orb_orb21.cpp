//=========================================================
// AUTHOR : Peize Lin
// DATE : 2016-01-24
//=========================================================

#include "center2orb_orb21.h"

#include "source_base/constants.h"
#include "source_base/module_math/module_ylm/ylm.h"

#include <cmath>
#include <stdexcept>

Center2_Orb::Orb21::Orb21(const Numerical_Orbital_Lm& nA1_in,
                          const Numerical_Orbital_Lm& nA2_in,
                          const Numerical_Orbital_Lm& nB_in,
                          const ModuleBase::Sph_Bessel_Recursive::D2* psb,
                          const ORB_gaunt_table& MGT_in)
    : nA1(nA1_in), nA2(nA2_in), nB(nB_in), MGT(MGT_in)
{
    bessel_table_.table = psb;
    bessel_table_.dr = radial_step(psb, nA1);
}

void Center2_Orb::Orb21::prepare_radial_table()
{
    std::shared_ptr<ProductOrbitals> products = std::make_shared<ProductOrbitals>();
    const Numerical_Orbital_Lm& nA_short = (this->nA1.getNr() <= this->nA2.getNr()) ? this->nA1 : this->nA2;

    std::vector<double> nA_tmp(nA_short.getNr());
    for (size_t ir = 0; ir != nA_tmp.size(); ++ir)
    {
        nA_tmp[ir] = this->nA1.getPsi(ir) * this->nA2.getPsi(ir);
    }

    const int LA1 = this->nA1.getL();
    const int LA2 = this->nA2.getL();
    for (int LA = std::abs(LA1 - LA2); LA <= LA1 + LA2; ++LA)
    {
        if ((LA - std::abs(LA1 - LA2)) % 2 == 1) // if LA+LB-LAB == odd, then Gaunt_Coefficients = 0
        {
            continue;
        }

        (*products)[LA].set_orbital_info(
            nA_short.getLabel(),
            nA_short.getType(),
            LA,
            1, // N?
            nA_short.getNr(),
            nA_short.getRab(),
            nA_short.getRadial(),
            Numerical_Orbital_Lm::Psi_Type::Psi,
            nA_tmp.data(),
            nA_short.getNk(),
            nA_short.getDk(),
            nA_short.getDruniform(),
            false,
            true,
            false); // Product orbitals use reciprocal-space gradients, not zty.
    }
    this->nA = std::move(products);
    this->bind_product_orbitals();
}

void Center2_Orb::Orb21::bind_product_orbitals()
{
    this->orb11s.clear();
    for (const ProductOrbitals::value_type &product : *this->nA)
    {
        this->orb11s.emplace(
            product.first, Orb11(
                               product.second,
                               this->nB,
                               this->bessel_table_,
                               this->MGT));
    }
}

void Center2_Orb::Orb21::prepare_origin(const std::vector<Orb21*>& orbitals)
{
    prepare_radial_tables(orbitals);
}

std::vector<double> Center2_Orb::Orb21::overlap_at_origin() const
{
    if (!nA)
    {
        throw std::logic_error("Orb21::overlap_at_origin() requires prepared products. Call prepare_origin() first.");
    }
    const int l1 = nA1.getL();
    const int l2 = nA2.getL();
    const int l = nB.getL();
    const int width = 2 * l + 1;
    std::vector<double> result((2 * l1 + 1) * (2 * l2 + 1) * width);
    if (nA->count(l) == 0)
    {
        return result;
    }
    std::vector<double> y;
    ModuleBase::Ylm::rl_sph_harm(0, 0.0, 0.0, 0.0, y);
    const double monopole = Center2_Orb::overlap_at_origin(nA->at(l), nB) * y[0];
    // The monopole couples identical real spherical harmonics only.
    for (int m = 0; m < width; ++m)
    {
        const int idx = MGT.get_lm_index(l, m);
        const double value = MGT.Gaunt_Coefficients(idx, idx, 0) * monopole;
        for (int a = 0; a <= 2 * l1; ++a)
        {
            const int i = MGT.get_lm_index(l1, a);
            for (int b = 0; b <= 2 * l2; ++b)
            {
                const int j = MGT.get_lm_index(l2, b);
                result[(a * (2 * l2 + 1) + b) * width + m] = MGT.Gaunt_Coefficients(i, j, idx) * value;
            }
        }
    }
    return result;
}

void Center2_Orb::Orb21::init_radial_table()
{
    this->prepare_radial_table();
    for (std::pair<const int, Orb11> &orbital : this->orb11s)
    {
        orbital.second.init_radial_table();
    }
}

void Center2_Orb::Orb21::init_radial_table(const std::set<size_t>& radials)
{
    if (!this->nA)
    {
        this->prepare_radial_table();
    }
    for (std::pair<const int, Orb11> &orbital : this->orb11s)
    {
        orbital.second.init_radial_table(radials);
    }
}

void Center2_Orb::Orb21::init_radial_table(const std::vector<Orb21 *> &orbitals, const bool use_gpu)
{
    const std::vector<Orb11 *> pairs = prepare_radial_tables(orbitals);
    Orb11::init_radial_table(pairs, use_gpu);
}

void Center2_Orb::Orb21::init_radial_table(
    const std::vector<Orb21*>& orbitals,
    const bool use_gpu,
    const Parallel_Common::SharedMemoryContext& sharing)
{
    const std::vector<Orb11*> pairs = prepare_radial_tables(orbitals);
    Orb11::init_radial_table(pairs, use_gpu, sharing);
}

void Center2_Orb::Orb21::init_radial_table(const std::vector<Orb21 *> &orbitals, const std::set<size_t> &radials)
{
    std::vector<Orb21 *> uninitialized;
    for (Orb21 *orbital : orbitals)
    {
        if (!orbital->nA)
        {
            uninitialized.push_back(orbital);
        }
    }
    prepare_radial_tables(uninitialized);
    for (Orb21 *orbital : orbitals)
    {
        orbital->init_radial_table(radials);
    }
}

std::vector<Center2_Orb::Orb11 *> Center2_Orb::Orb21::prepare_radial_tables(const std::vector<Orb21 *> &orbitals)
{
    std::vector<Orb11 *> pairs;
    // A product depends on its two orbitals on center A, not the orbital on
    // center B. Share it within this build and retain ownership with each user.
    std::map<
        const Numerical_Orbital_Lm *, std::map<const Numerical_Orbital_Lm *, std::shared_ptr<const ProductOrbitals>>>
        products;
    for (Orb21 *orbital : orbitals)
    {
        // Orbital transforms grow the shared Bessel cache, so prepare them serially.
        std::shared_ptr<const ProductOrbitals> &product = products[&orbital->nA1][&orbital->nA2];
        if (!product)
        {
            orbital->prepare_radial_table();
            product = orbital->nA;
        }
        else
        {
            orbital->nA = product;
            orbital->bind_product_orbitals();
        }
        for (std::pair<const int, Orb11> &pair : orbital->orb11s)
        {
            pairs.push_back(&pair.second);
        }
    }
    return pairs;
}

double Center2_Orb::Orb21::cal_overlap(const ModuleBase::Vector3<double>& RA,
                                       const ModuleBase::Vector3<double>& RB,
                                       const int& mA1,
                                       const int& mA2,
                                       const int& mB) const
{
    const int LA1 = this->nA1.getL();
    const int LA2 = this->nA2.getL();
    const int idx1 = this->MGT.get_lm_index(LA1, mA1);
    const int idx2 = this->MGT.get_lm_index(LA2, mA2);
    const double* Gaunt_Coefficients_ptr = &(this->MGT.Gaunt_Coefficients(idx1, idx2, 0));

    double overlap = 0.0;

    for (const std::pair<const int, Center2_Orb::Orb11>& orb11: this->orb11s)
    {
        const int LA = orb11.first;

        for (int mA = 0; mA != 2 * LA + 1; ++mA)
        // const int mA=mA1+mA2;
        {
            const double Gaunt_real_A1_A2_A12 = *(Gaunt_Coefficients_ptr + this->MGT.get_lm_index(LA, mA));
            if (0 == Gaunt_real_A1_A2_A12)
            {
                continue;
            }

            overlap += Gaunt_real_A1_A2_A12 * orb11.second.cal_overlap(RA, RB, mA, mB);
        }
    }

    return overlap;
}

ModuleBase::Vector3<double> Center2_Orb::Orb21::cal_grad_overlap(const ModuleBase::Vector3<double>& RA,
                                                                 const ModuleBase::Vector3<double>& RB,
                                                                 const int& mA1,
                                                                 const int& mA2,
                                                                 const int& mB) const
{
    const int LA1 = this->nA1.getL();
    const int LA2 = this->nA2.getL();
    const int idx1 = this->MGT.get_lm_index(LA1, mA1);
    const int idx2 = this->MGT.get_lm_index(LA2, mA2);
    const double* Gaunt_Coefficients_ptr = &(this->MGT.Gaunt_Coefficients(idx1, idx2, 0));

    ModuleBase::Vector3<double> grad_overlap(0.0, 0.0, 0.0);

    for (const std::pair<const int, Center2_Orb::Orb11>& orb11: this->orb11s)
    {
        const int LA = orb11.first;

        for (int mA = 0; mA != 2 * LA + 1; ++mA)
        // const int mA=mA1+mA2;
        {
            const double Gaunt_real_A1_A2_A12 = *(Gaunt_Coefficients_ptr + this->MGT.get_lm_index(LA, mA));
            if (0 == Gaunt_real_A1_A2_A12)
            {
                continue;
            }

            grad_overlap += Gaunt_real_A1_A2_A12 * orb11.second.cal_grad_overlap(RA, RB, mA, mB);
        }
    }

    return grad_overlap;
}

template <typename T>
std::vector<T> Center2_Orb::Orb21::cal_magnetic_components(
    const ModuleBase::Vector3<double> &RA, const ModuleBase::Vector3<double> &RB,
    std::vector<T> (Orb11::*evaluate)(const ModuleBase::Vector3<double> &, const ModuleBase::Vector3<double> &)
        const) const
{
    const int LA1 = this->nA1.getL();
    const int LA2 = this->nA2.getL();
    const int count_A1 = 2 * LA1 + 1;
    const int count_A2 = 2 * LA2 + 1;
    const int count_B = 2 * this->nB.getL() + 1;
    const int count = count_A1 * count_A2 * count_B;
    std::vector<T> result(count);
    for (const std::pair<const int, Center2_Orb::Orb11> &orbital : this->orb11s)
    {
        const int LA = orbital.first;
        const int count_A = 2 * LA + 1;
        // These two-center overlaps are shared by all ways to couple the
        // magnetic components of the two original orbitals on center A.
        const std::vector<T> overlaps = (orbital.second.*evaluate)(RA, RB);
        for (int ma1 = 0; ma1 < count_A1; ++ma1)
        {
            const int idx1 = this->MGT.get_lm_index(LA1, ma1);
            for (int ma2 = 0; ma2 < count_A2; ++ma2)
            {
                const int idx2 = this->MGT.get_lm_index(LA2, ma2);
                const int offset = (ma1 * count_A2 + ma2) * count_B;
                for (int ma = 0; ma < count_A; ++ma)
                {
                    const int idx = this->MGT.get_lm_index(LA, ma);
                    const double coefficient = this->MGT.Gaunt_Coefficients(idx1, idx2, idx);
                    if (coefficient == 0.0)
                    {
                        continue;
                    }
                    for (int mb = 0; mb < count_B; ++mb)
                    {
                        result[offset + mb] += coefficient * overlaps[ma * count_B + mb];
                    }
                }
            }
        }
    }
    return result;
}

std::vector<double> Center2_Orb::Orb21::cal_overlap(
    const ModuleBase::Vector3<double> &RA, const ModuleBase::Vector3<double> &RB) const
{
    return this->cal_magnetic_components<double>(RA, RB, &Orb11::cal_overlap);
}

std::vector<ModuleBase::Vector3<double>> Center2_Orb::Orb21::cal_grad_overlap(
    const ModuleBase::Vector3<double> &RA, const ModuleBase::Vector3<double> &RB) const
{
    return this->cal_magnetic_components<ModuleBase::Vector3<double>>(RA, RB, &Orb11::cal_grad_overlap);
}
