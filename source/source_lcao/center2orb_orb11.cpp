//=========================================================
// AUTHOR : Peize Lin
// DATE : 2016-01-24
//=========================================================

#include "center2orb_orb11.h"

#include "center2orb.h"
#include "source_base/constants.h"
#include "source_base/module_math/math_integral.h"
#include "source_base/mathzone_add1.h"
#include "source_base/module_external/blas_connector.h"
#include "source_base/timer.h"

#ifdef __CUDA
#include "source_base/module_device/memory_op.h"

#include <ATen/core/tensor.h>
#include <ATen/kernels/blas.h>
#endif
#include "source_base/module_math/math_polyint.h"
#include "source_base/sph_bessel_recursive.h"
#include "source_base/module_math/module_ylm/ylm.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <functional>
#include <limits>
#include <memory>
#include <stdexcept>
#include <tuple>

Center2_Orb::Orb11::Orb11(const Numerical_Orbital_Lm& nA_in,
                          const Numerical_Orbital_Lm& nB_in,
                          const ModuleBase::Sph_Bessel_Recursive::D2* psb,
                          const ORB_gaunt_table& MGT_in)
    : nA(nA_in), nB(nB_in), psb_(psb), MGT(MGT_in)
{
}

void Center2_Orb::Orb11::init_radial_table()
{
    const int rmesh = Center2_Orb::get_rmesh(this->nA.getRcut(), this->nB.getRcut(), dr_);

    const int LA = this->nA.getL();
    const int LB = this->nB.getL();
    for (int LAB = std::abs(LA - LB); LAB <= LA + LB; ++LAB)
    {
        if ((LAB - std::abs(LA - LB)) % 2 == 1) // if LA+LB-LAB == odd, then Gaunt_Coefficients = 0
        {
            continue;
        }

        this->Table_r[LAB].resize(rmesh, 0);
        this->Table_dr[LAB].resize(rmesh, 0);

        Center2_Orb::cal_ST_Phi12_R(1,
                                    LAB,
                                    this->nA,
                                    this->nB,
                                    rmesh,
                                    this->Table_r[LAB],
                                    this->Table_dr[LAB],
                                    psb_);
    }
    return;
}

void Center2_Orb::Orb11::init_radial_table(const std::set<size_t>& radials)
{
    const int LA = this->nA.getL();
    const int LB = this->nB.getL();

    const size_t rmesh = Center2_Orb::get_rmesh(this->nA.getRcut(), this->nB.getRcut(), dr_);

    std::set<size_t> radials_used;
    for (const size_t& ir: radials)
    {
        if (ir < rmesh)
        {
            radials_used.insert(ir);
        }
    }

    for (int LAB = std::abs(LA - LB); LAB <= LA + LB; ++LAB)
    {
        if ((LAB - std::abs(LA - LB)) % 2 == 1) // if LA+LB-LAB == odd, then Gaunt_Coefficients = 0
        { 
            continue;
        }

        this->Table_r[LAB].resize(rmesh, 0);
        this->Table_dr[LAB].resize(rmesh, 0);

        Center2_Orb::cal_ST_Phi12_R(1,
                                    LAB,
                                    this->nA,
                                    this->nB,
                                    radials_used,
                                    this->Table_r[LAB],
                                    this->Table_dr[LAB],
                                    psb_);
    }
}

namespace
{
double radial_product(const Numerical_Orbital_Lm &left, const Numerical_Orbital_Lm &right, const int ik)
{
    if (!left.get_psif().empty() && !right.get_psi_k2().empty())
    {
        return left.getPsif(ik) * right.getPsi_k2(ik);
    }
    if (!left.get_psi_k().empty() && !right.get_psi_k().empty())
    {
        return left.getPsi_k(ik) * right.getPsi_k(ik);
    }
    if (!left.get_psi_k2().empty() && !right.get_psif().empty())
    {
        return left.getPsi_k2(ik) * right.getPsif(ik);
    }
    return 0.0;
}
} // namespace

void Center2_Orb::Orb11::init_radial_table(const std::vector<Orb11 *> &orbitals, const bool use_gpu)
{
    const Parallel_Common::SharedMemoryContext private_storage;
    init_radial_table(orbitals, use_gpu, private_storage);
}

void Center2_Orb::Orb11::init_radial_table(
    const std::vector<Orb11*>& orbitals,
    const bool use_gpu,
    const Parallel_Common::SharedMemoryContext& sharing)
{
    ModuleBase::timer::start("Center2_Orb", "init_radial_table");
    std::size_t elements = 0;
    std::uint64_t layout = 14695981039346656037ULL;
    for (const Orb11* orbital : orbitals)
    {
        const double cutoff_a = orbital->nA.getRcut();
        const double cutoff_b = orbital->nB.getRcut();
        const int rmesh = Center2_Orb::get_rmesh(cutoff_a, cutoff_b, orbital->dr_);
        const int angular_difference = orbital->nA.getL() - orbital->nB.getL();
        const int first_l = std::abs(angular_difference);
        const int last_l = orbital->nA.getL() + orbital->nB.getL();
        const std::size_t channels = (last_l - first_l) / 2 + 1;
        const std::size_t count = 2 * channels * rmesh;
        if (elements > std::numeric_limits<std::size_t>::max() - count)
        {
            throw std::overflow_error("radial table allocation size");
        }
        elements += count;
        const int fields[] = {orbital->nA.getL(), orbital->nB.getL(), orbital->nA.getType(),
                              orbital->nB.getType(), orbital->nA.getChi(), orbital->nB.getChi(),
                              orbital->nA.getNk(), orbital->nB.getNk(), rmesh};
        for (const int field : fields)
        {
            layout = (layout ^ static_cast<std::uint64_t>(field)) * 1099511628211ULL;
        }
        const double spacing = orbital->nA.getDk();
        std::uint64_t spacing_bits = 0;
        std::memcpy(&spacing_bits, &spacing, sizeof(spacing_bits));
        layout = (layout ^ spacing_bits) * 1099511628211ULL;
    }
    const std::function<void(double*, int, int)> initialize = [&orbitals, use_gpu](double* values, int rank, int size)
    {
        build_radial_tables(orbitals, use_gpu, values, rank, size);
    };
    const std::shared_ptr<const Parallel_Common::SharedDoubleBuffer> storage =
        sharing.build_parallel(elements, layout, initialize);
    if (storage)
    {
        std::size_t offset = 0;
        for (Orb11* orbital : orbitals)
        {
            const double cutoff_a = orbital->nA.getRcut();
            const double cutoff_b = orbital->nB.getRcut();
            const int rmesh = Center2_Orb::get_rmesh(cutoff_a, cutoff_b, orbital->dr_);
            const int angular_difference = orbital->nA.getL() - orbital->nB.getL();
            const int first_l = std::abs(angular_difference);
            const int last_l = orbital->nA.getL() + orbital->nB.getL();
            const std::size_t channels = (last_l - first_l) / 2 + 1;
            orbital->radial_storage_ = storage;
            orbital->radial_offset_ = offset;
            offset += 2 * channels * rmesh;
        }
    }
    ModuleBase::timer::end("Center2_Orb", "init_radial_table");
}

void Center2_Orb::Orb11::build_radial_tables(const std::vector<Orb11*>& orbitals,
                                           const bool use_gpu,
                                           double* shared_values,
                                           const int rank,
                                           const int size)
{
    ModuleBase::timer::start("Center2_Orb", "build_radial_tables");
#ifndef __CUDA
    if (use_gpu)
    {
        throw std::invalid_argument("GPU radial tables require a CUDA build");
    }
#else
    if (use_gpu)
    {
        container::kernels::createGpuBlasHandle();
    }
#endif
    std::size_t offset = 0;
    // Group by quadrature grid and angular momentum. All orbitals in a batch
    // belong to one Matrix_Orbs object and share its immutable Bessel table.
    struct RadialTask
    {
        Orb11* orbital;
        double* values;
        double* derivatives;
    };
    using Grid = std::tuple<int, int, int, double>;
    std::map<Grid, std::vector<RadialTask>> groups;
    for (Orb11 *orbital : orbitals)
    {
        if (orbital->psb_ != orbitals.front()->psb_)
        {
            throw std::invalid_argument("A radial batch must share its Bessel table");
        }
        const double cutoff_a = orbital->nA.getRcut();
        const double cutoff_b = orbital->nB.getRcut();
        const int rmesh = Center2_Orb::get_rmesh(cutoff_a, cutoff_b, orbital->dr_);
        const int kmesh = orbital->nA.getNk();
        const double dk = orbital->nA.getDk();
        const int first_l = std::abs(orbital->nA.getL() - orbital->nB.getL());
        const int last_l = orbital->nA.getL() + orbital->nB.getL();
        for (int l = first_l; l <= last_l; l += 2)
        {
            RadialTask task{orbital, nullptr, nullptr};
            if (shared_values)
            {
                task.values = shared_values + offset;
                offset += rmesh;
                task.derivatives = shared_values + offset;
                offset += rmesh;
            }
            else
            {
                orbital->Table_r[l].resize(rmesh);
                orbital->Table_dr[l].resize(rmesh);
                task.values = orbital->Table_r[l].data();
                task.derivatives = orbital->Table_dr[l].data();
            }
            groups[Grid(l, kmesh, rmesh, dk)].push_back(task);
        }
    }
    for (const std::pair<const Grid, std::vector<RadialTask>> &group : groups)
    {
        const int l = std::get<0>(group.first);
        const int kmesh = std::get<1>(group.first);
        const int rmesh = std::get<2>(group.first);
        const double dk = std::get<3>(group.first);
        const std::vector<RadialTask>& tasks = group.second;
        const std::vector<std::vector<std::vector<double>>> &bessel = tasks.front().orbital->psb_->get_jlx();
        const double *kpoint = tasks.front().orbital->nA.getKpoint();
        // Bound all three device buffers together: at most 160 MiB, released
        // before returning to the SCF/LibRI contraction stages.
        constexpr std::size_t input_limit = 16 * 1024 * 1024 / sizeof(double);
        constexpr std::size_t table_limit = 128 * 1024 * 1024 / sizeof(double);
        constexpr std::size_t output_limit = 16 * 1024 * 1024 / sizeof(double);
        if (kmesh < 3 || kmesh % 2 == 0 || static_cast<std::size_t>(kmesh) > input_limit)
        {
            throw std::invalid_argument("Unsupported radial quadrature grid for batched tables");
        }
        const std::size_t radial_limit = std::min(table_limit / (2 * kmesh), output_limit / 2);
        // Assign contiguous cache-line-sized chunks, with the partial tail on the last writer.
        constexpr int chunk = 64 / sizeof(double);
        const int chunks = 1 + (rmesh - 1) / chunk;
        const int local = chunks / size + (rank < chunks % size);
        if (local == 0)
        {
            continue;
        }
        const int begin = chunk * (rank * (chunks / size) + std::min(rank, chunks % size));
        const int end = std::min<std::size_t>(rmesh, begin + std::size_t(local) * chunk);
        const int radial_block = std::min<std::size_t>(end - begin, radial_limit);
        const std::size_t batch_limit = std::min(input_limit / kmesh, output_limit / (2 * radial_block));
        const int batch_size = std::min<std::size_t>(tasks.size(), std::min<std::size_t>(128, batch_limit));
        const std::size_t input_size = static_cast<std::size_t>(batch_size) * kmesh;
        const std::size_t table_size = static_cast<std::size_t>(2 * radial_block) * kmesh;
        const std::size_t output_size = static_cast<std::size_t>(batch_size) * 2 * radial_block;
        std::vector<double> input(input_size);
        std::vector<double> table(table_size);
        std::vector<double> output(output_size);
        double *input_ptr = input.data();
        double *table_ptr = table.data();
        double *output_ptr = output.data();
#ifdef __CUDA
        std::unique_ptr<container::Tensor> workspace;
        if (use_gpu)
        {
            const int64_t workspace_size = input_size + table_size + output_size;
            const container::TensorShape shape({workspace_size});
            workspace.reset(
                new container::Tensor(container::DataType::DT_DOUBLE, container::DeviceType::GpuDevice, shape));
            input_ptr = workspace->data<double>();
            table_ptr = input_ptr + input_size;
            output_ptr = table_ptr + table_size;
        }
#endif
        for (int radial_start = begin; radial_start < end; radial_start += radial_block)
        {
            const int rows = std::min(radial_block, end - radial_start);
            const int columns = 2 * rows;
            const double derivative_factor = -(l + 1.0) / (2 * l + 1.0);
            const double lower_factor = l / (l + 1.0);
            for (int ir = 0; ir < rows; ++ir)
            {
                const int radial = radial_start + ir;
                for (int ik = 0; ik < kmesh; ++ik)
                {
                    const double lower = l == 0 ? 0.0 : bessel[l - 1][radial][ik];
                    table[(2 * ir) * kmesh + ik] = bessel[l][radial][ik];
                    table[(2 * ir + 1) * kmesh + ik] =
                        derivative_factor * kpoint[ik] * (bessel[l + 1][radial][ik] - lower_factor * lower);
                }
            }
#ifdef __CUDA
            if (use_gpu)
            {
                const std::size_t count = static_cast<std::size_t>(columns) * kmesh;
                base_device::memory::synchronize_memory_op<double, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(
                    table_ptr, table.data(), count);
            }
#endif
            for (std::size_t start = 0; start < tasks.size(); start += batch_size)
            {
                const int count = std::min<std::size_t>(batch_size, tasks.size() - start);
                for (int it = 0; it < count; ++it)
                {
                    const Orb11& orbital = *tasks[start + it].orbital;
                    for (int ik = 0; ik < kmesh; ++ik)
                    {
                        const int weight = (ik == 0 || ik == kmesh - 1) ? 1 : (ik % 2 == 1 ? 4 : 2);
                        const double product = radial_product(orbital.nA, orbital.nB, ik);
                        input[it * kmesh + ik] = product * weight * dk * ModuleBase::FOUR_PI / 3.0;
                    }
                }
#ifdef __CUDA
                if (use_gpu)
                {
                    const std::size_t size = static_cast<std::size_t>(count) * kmesh;
                    base_device::memory::synchronize_memory_op<
                        double, base_device::DEVICE_GPU, base_device::DEVICE_CPU>()(input_ptr, input.data(), size);
                }
#endif
#ifdef __CUDA
                if (use_gpu)
                {
                    const double one = 1.0;
                    const double zero = 0.0;
                    container::kernels::blas_gemm<double, container::DEVICE_GPU>()(
                        'T',
                        'N',
                        columns,
                        count,
                        kmesh,
                        &one,
                        table_ptr,
                        kmesh,
                        input_ptr,
                        kmesh,
                        &zero,
                        output_ptr,
                        columns);
                }
                else
#endif
                {
                    BlasConnector::gemm_cm('T', 'N', columns, count, kmesh,
                                           1.0, table_ptr, kmesh, input_ptr, kmesh,
                                           0.0, output_ptr, columns, base_device::AbacusDevice_t::CpuDevice);
                }
#ifdef __CUDA
                if (use_gpu)
                {
                    const std::size_t size = static_cast<std::size_t>(count) * columns;
                    base_device::memory::synchronize_memory_op<
                        double, base_device::DEVICE_CPU, base_device::DEVICE_GPU>()(output.data(), output_ptr, size);
                }
#endif
                for (int it = 0; it < count; ++it)
                {
                    double* values = tasks[start + it].values;
                    double* derivatives = tasks[start + it].derivatives;
                    for (int ir = 0; ir < rows; ++ir)
                    {
                        values[radial_start + ir] = output[it * columns + 2 * ir];
                        derivatives[radial_start + ir] = output[it * columns + 2 * ir + 1];
                    }
                }
            }
        }
        // Preserve the analytic R=0 convention used by cal_overlap.
        if (begin == 0 && l > 0)
        {
            std::vector<double> integrand(kmesh);
            for (const RadialTask& task : tasks)
            {
                const Orb11* orbital = task.orbital;
                for (int ik = 0; ik < kmesh; ++ik)
                {
                    integrand[ik] = radial_product(orbital->nA, orbital->nB, ik) * std::pow(kpoint[ik], l);
                }
                double integral = 0.0;
                ModuleBase::Integral::Simpson_Integral(
                    kmesh,
                    integrand.data(),
                    dk,
                    integral);
                task.values[0] =
                    ModuleBase::FOUR_PI / ModuleBase::Mathzone_Add1::dualfac(2 * l + 1) * integral;
            }
        }
    }
    ModuleBase::timer::end("Center2_Orb", "build_radial_tables");
}

const double* Center2_Orb::Orb11::radial_values(const int l, const int rmesh, const bool derivative) const
{
    if (!this->radial_storage_)
    {
        const std::map<int, std::vector<double>>& tables = derivative ? this->Table_dr : this->Table_r;
        return tables.at(l).data();
    }
    const int angular_difference = this->nA.getL() - this->nB.getL();
    const int first_l = std::abs(angular_difference);
    const std::size_t channel = (l - first_l) / 2;
    const std::size_t part = derivative ? 1 : 0;
    const std::size_t offset = this->radial_offset_ + (2 * channel + part) * rmesh;
    return this->radial_storage_->data() + offset;
}

double Center2_Orb::Orb11::cal_overlap(const ModuleBase::Vector3<double>& RA,
                                       const ModuleBase::Vector3<double>& RB,
                                       const int& mA,
                                       const int& mB) const
{
    const double tiny1 = 1e-12; // why 1e-12?
    const double tiny2 = 1e-10; // why 1e-10?

    const ModuleBase::Vector3<double> delta_R = RB - RA;
    const double distance_true = delta_R.norm();
    const double distance = (distance_true >= tiny1) ? distance_true : distance_true + tiny1;
    const double RcutA = this->nA.getRcut();
    const double RcutB = this->nB.getRcut();
    if (distance > (RcutA + RcutB))
    {
        return 0.0;
    }

    const int LA = this->nA.getL();
    const int LB = this->nB.getL();

    std::vector<double> rly;
    ModuleBase::Ylm::rl_sph_harm(LA + LB, // max LAB
                                 delta_R.x,
                                 delta_R.y,
                                 delta_R.z,
                                 rly);

    double overlap = 0.0;
    const int idx1 = this->MGT.get_lm_index(LA, mA);
    const int idx2 = this->MGT.get_lm_index(LB, mB);
    const double* Gaunt_Coefficients_ptr = &(this->MGT.Gaunt_Coefficients(idx1, idx2, 0));

    const int rmesh = Center2_Orb::get_rmesh(RcutA, RcutB, dr_);
    const int angular_difference = LA - LB;
    const int first_l = std::abs(angular_difference);
    const int last_l = LA + LB;
    for (int LAB = first_l; LAB <= last_l; LAB += 2)
    {
        const double* values = this->radial_values(LAB, rmesh, false);
        const double distance_power = std::pow(distance, LAB);
        const int phase = (LA - LB - LAB) / 2;
        const double i_exp = std::pow(-1.0, phase);
        const double Interp_Tlm = (distance > tiny2) ? ModuleBase::PolyInt::Polynomial_Interpolation(
                                                           values,
                                                           rmesh,
                                                           dr_,
                                                           distance)
                                                     : values[0];

        for (int mAB = 0; mAB != 2 * LAB + 1; ++mAB)
        // const int mAB = mA + mB;
        {
            const int idx3 = this->MGT.get_lm_index(LAB, mAB);
            const double Gaunt_real_A_B_AB = *(Gaunt_Coefficients_ptr + idx3);
            if (0 == Gaunt_real_A_B_AB)
            {
                continue;
            }

            const double ylm_solid = rly[idx3];
            if (0 == ylm_solid)
            {
                continue;
            }
            const double ylm_real = (distance > tiny2) ? ylm_solid / distance_power : ylm_solid;

            overlap +=
                //			pow(2*PI,1.5)
                i_exp * Gaunt_real_A_B_AB * Interp_Tlm * ylm_real;
        }
    }

    return overlap;
}

ModuleBase::Vector3<double> Center2_Orb::Orb11::cal_grad_overlap( // caoyu add 2021-11-19
    const ModuleBase::Vector3<double>& RA,
    const ModuleBase::Vector3<double>& RB,
    const int& mA,
    const int& mB) const
{
    const double tiny1 = 1e-12; // same as `cal_overlap`
    const double tiny2 = 1e-10; // same as `cal_overlap`

    const ModuleBase::Vector3<double> delta_R = RB - RA;
    const double distance_true = delta_R.norm();
    const double distance = (distance_true >= tiny1) ? distance_true : distance_true + tiny1;
    const double RcutA = this->nA.getRcut();
    const double RcutB = this->nB.getRcut();
    if (distance > (RcutA + RcutB))
    {
        return ModuleBase::Vector3<double>(0.0, 0.0, 0.0);
    }

    const int LA = this->nA.getL();
    const int LB = this->nB.getL();
    const int idx1 = this->MGT.get_lm_index(LA, mA);
    const int idx2 = this->MGT.get_lm_index(LB, mB);
    const double* Gaunt_Coefficients_ptr = &(this->MGT.Gaunt_Coefficients(idx1, idx2, 0));

    const int LAB2 = (LA + LB + 1) * (LA + LB + 1);
    std::vector<double> rly(LAB2);
    std::vector<ModuleBase::Vector3<double>> grly;
    std::vector<double> tmp_grly(LAB2 * 3);
    ModuleBase::Ylm::grad_rl_sph_harm(LA + LB, delta_R.x, delta_R.y, delta_R.z, rly.data(), tmp_grly.data());
    grly.reserve(LAB2);
    for (int i=0; i<LAB2; ++i)
    {
        grly.emplace_back(tmp_grly[i*3], tmp_grly[i*3+1], tmp_grly[i*3+2]);
    }

    ModuleBase::Vector3<double> grad_overlap(0.0, 0.0, 0.0);

    const int rmesh = Center2_Orb::get_rmesh(RcutA, RcutB, dr_);
    const int angular_difference = LA - LB;
    const int first_l = std::abs(angular_difference);
    const int last_l = LA + LB;
    for (int LAB = first_l; LAB <= last_l; LAB += 2)
    {
        const double* values = this->radial_values(LAB, rmesh, false);
        const double distance_power = std::pow(distance, LAB);
        const int phase = (LA - LB - LAB) / 2;
        const double i_exp = std::pow(-1.0, phase);
        const double Interp_Tlm = (distance > tiny2) ? ModuleBase::PolyInt::Polynomial_Interpolation(
                                                           values,
                                                           rmesh,
                                                           dr_,
                                                           distance)
                                                     : values[0];
        const double* derivatives = this->radial_values(LAB, rmesh, true);
        const double grad_Interp_Tlm = (distance > tiny2) ? ModuleBase::PolyInt::Polynomial_Interpolation(
                                                                derivatives,
                                                                rmesh,
                                                                dr_,
                                                                distance) -
                                                                Interp_Tlm * LAB / distance
                                                          : 0.0;
        for (int mAB = 0; mAB != 2 * LAB + 1; ++mAB)
        // const int mAB = mA + mB;
        {
            const int idx3 = this->MGT.get_lm_index(LAB, mAB);
            const double Gaunt_real_A_B_AB = *(Gaunt_Coefficients_ptr + idx3);
            if (0 == Gaunt_real_A_B_AB)
            {
                continue;
            }

            const double ylm_solid = rly[idx3];
            const double ylm_real = (distance > tiny2) ? ylm_solid / distance_power : ylm_solid;

            const ModuleBase::Vector3<double> gylm_solid = grly[idx3];
            const ModuleBase::Vector3<double> gylm_real = (distance > tiny2) ? gylm_solid / distance_power : gylm_solid;

            grad_overlap += i_exp //			pow(2*PI,1.5)
                            * Gaunt_real_A_B_AB
                            * (Interp_Tlm * gylm_real + grad_Interp_Tlm * ylm_real * delta_R / distance);
        }
    }

    return grad_overlap;
}

template <typename T> std::vector<T> Center2_Orb::Orb11::contract_angular(const std::vector<T> &components) const
{
    const int LA = this->nA.getL();
    const int LB = this->nB.getL();
    const int count_A = 2 * LA + 1;
    const int count_B = 2 * LB + 1;
    const int count = count_A * count_B;
    std::vector<T> result(count);
    for (int ma = 0; ma < count_A; ++ma)
    {
        const int idx_A = this->MGT.get_lm_index(LA, ma);
        for (int mb = 0; mb < count_B; ++mb)
        {
            const int idx_B = this->MGT.get_lm_index(LB, mb);
            const double *coefficients = &this->MGT.Gaunt_Coefficients(idx_A, idx_B, 0);
            T &value = result[ma * count_B + mb];
            // Keep the scalar path's angular-momentum accumulation order.
            const int angular_difference = LA - LB;
            const int first_l = std::abs(angular_difference);
            const int last_l = LA + LB;
            for (int l = first_l; l <= last_l; l += 2)
            {
                for (int m = 0; m <= 2 * l; ++m)
                {
                    const int idx = this->MGT.get_lm_index(l, m);
                    if (coefficients[idx] != 0.0)
                    {
                        value += coefficients[idx] * components[idx];
                    }
                }
            }
        }
    }
    return result;
}

std::vector<double> Center2_Orb::Orb11::cal_overlap(
    const ModuleBase::Vector3<double> &RA, const ModuleBase::Vector3<double> &RB) const
{
    const double tiny1 = 1e-12;
    const double tiny2 = 1e-10;
    const ModuleBase::Vector3<double> delta_R = RB - RA;
    const double distance_true = delta_R.norm();
    const double distance = distance_true >= tiny1 ? distance_true : distance_true + tiny1;
    const int LA = this->nA.getL();
    const int LB = this->nB.getL();
    const double RcutA = this->nA.getRcut();
    const double RcutB = this->nB.getRcut();
    if (distance > RcutA + RcutB)
    {
        const int count = (2 * LA + 1) * (2 * LB + 1);
        return std::vector<double>(count);
    }

    const int lmax = LA + LB;
    std::vector<double> rly;
    ModuleBase::Ylm::rl_sph_harm(
        lmax,
        delta_R.x,
        delta_R.y,
        delta_R.z,
        rly);
    const int angular_count = (lmax + 1) * (lmax + 1);
    std::vector<double> components(angular_count);
    const int rmesh = Center2_Orb::get_rmesh(RcutA, RcutB, this->dr_);
    const int angular_difference = LA - LB;
    const int first_l = std::abs(angular_difference);
    const int last_l = LA + LB;
    for (int l = first_l; l <= last_l; l += 2)
    {
        const double* values = this->radial_values(l, rmesh, false);
        const double distance_power = std::pow(distance, l);
        const int phase = (LA - LB - l) / 2;
        const double i_exp = std::pow(-1.0, phase);
        const double radial = distance > tiny2 ? ModuleBase::PolyInt::Polynomial_Interpolation(
                                                     values,
                                                     rmesh,
                                                     dr_,
                                                     distance)
                                               : values[0];
        for (int m = 0; m <= 2 * l; ++m)
        {
            const int idx = this->MGT.get_lm_index(l, m);
            const double angular = distance > tiny2 ? rly[idx] / distance_power : rly[idx];
            components[idx] = i_exp * radial * angular;
        }
    }
    return this->contract_angular(components);
}

std::vector<ModuleBase::Vector3<double>> Center2_Orb::Orb11::cal_grad_overlap(
    const ModuleBase::Vector3<double> &RA, const ModuleBase::Vector3<double> &RB) const
{
    const double tiny1 = 1e-12;
    const double tiny2 = 1e-10;
    const ModuleBase::Vector3<double> delta_R = RB - RA;
    const double distance_true = delta_R.norm();
    const double distance = distance_true >= tiny1 ? distance_true : distance_true + tiny1;
    const int LA = this->nA.getL();
    const int LB = this->nB.getL();
    const double RcutA = this->nA.getRcut();
    const double RcutB = this->nB.getRcut();
    if (distance > RcutA + RcutB)
    {
        const int count = (2 * LA + 1) * (2 * LB + 1);
        return std::vector<ModuleBase::Vector3<double>>(count);
    }

    const int lmax = LA + LB;
    const int angular_count = (lmax + 1) * (lmax + 1);
    const int gradient_count = 3 * angular_count;
    std::vector<double> rly(angular_count);
    std::vector<double> grly(gradient_count);
    ModuleBase::Ylm::grad_rl_sph_harm(
        lmax,
        delta_R.x,
        delta_R.y,
        delta_R.z,
        rly.data(),
        grly.data());
    std::vector<ModuleBase::Vector3<double>> components(angular_count);
    const int rmesh = Center2_Orb::get_rmesh(RcutA, RcutB, this->dr_);
    const int angular_difference = LA - LB;
    const int first_l = std::abs(angular_difference);
    const int last_l = LA + LB;
    for (int l = first_l; l <= last_l; l += 2)
    {
        const double* values = this->radial_values(l, rmesh, false);
        const double distance_power = std::pow(distance, l);
        const int phase = (LA - LB - l) / 2;
        const double i_exp = std::pow(-1.0, phase);
        const double radial = distance > tiny2 ? ModuleBase::PolyInt::Polynomial_Interpolation(
                                                     values,
                                                     rmesh,
                                                     dr_,
                                                     distance)
                                               : values[0];
        const double* derivatives = this->radial_values(l, rmesh, true);
        const double derivative = distance > tiny2 ? ModuleBase::PolyInt::Polynomial_Interpolation(
                                                         derivatives,
                                                         rmesh,
                                                         dr_,
                                                         distance) -
                                                         radial * l / distance
                                                   : 0.0;
        for (int m = 0; m <= 2 * l; ++m)
        {
            const int idx = this->MGT.get_lm_index(l, m);
            const double angular = distance > tiny2 ? rly[idx] / distance_power : rly[idx];
            const int offset = 3 * idx;
            const double gx = grly[offset];
            const double gy = grly[offset + 1];
            const double gz = grly[offset + 2];
            const ModuleBase::Vector3<double> solid_gradient(gx, gy, gz);
            const ModuleBase::Vector3<double> angular_gradient =
                distance > tiny2 ? solid_gradient / distance_power : solid_gradient;
            components[idx] = i_exp * (radial * angular_gradient + derivative * angular * delta_R / distance);
        }
    }
    return this->contract_angular(components);
}
