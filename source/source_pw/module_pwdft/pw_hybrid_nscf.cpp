#include "pw_hybrid_nscf.h"
#include "pw_hybrid_source.h"
#include "source_base/module_container/ATen/core/tensor.h"
#include "source_base/module_out/filename.h"
#include "source_base/parallel_device.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"
#include "source_cell/reciprocal_grid.h"
#include "source_cell/unitcell.h"
#include "source_hamilt/module_xc/general_exx_info.h"
#include "source_io/module_parameter/input_parameter.h"
#include "source_io/module_wf/read_wfc_pw.h"
#include "source_pw/module_pwdft/op_pw_exx.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace pw
{
namespace
{
// Check the stored Miller mapping before delegating coefficient loading to the unchanged IO reader.
void validate_source_grid(
    const std::string &filename,
    const ModulePW::PW_Basis_K &basis,
    int iq,
    int npw)
{
    std::ifstream in(filename, std::ios::binary);
    in.seekg(160);
    int record = 0;
    in.read(reinterpret_cast<char *>(&record), sizeof(record));
    if (record != 12LL * npw)
    {
        ModuleBase::WARNING_QUIT("PW_Hybrid_NSCF", "Invalid EXX source Miller record");
    }
    const int grid[3] = {basis.nx, basis.ny, basis.nz};
    std::set<long long> indices;
    for (int ig = 0; ig < npw; ++ig)
    {
        int miller[3] = {};
        ModuleBase::Vector3<double> direct_g;
        for (int axis = 0; axis < 3; ++axis)
        {
            in.read(reinterpret_cast<char *>(&miller[axis]), sizeof(int));
            if (!in || miller[axis] < 0 || miller[axis] >= grid[axis])
            {
                ModuleBase::WARNING_QUIT("PW_Hybrid_NSCF", "EXX source Miller index is incompatible with FFT grid");
            }
            direct_g[axis] = miller[axis] <= grid[axis] / 2 ? miller[axis] : miller[axis] - grid[axis];
        }
        const ModuleBase::Vector3<double> gk = direct_g * basis.G + basis.kvec_c[iq];
        const long long index = (static_cast<long long>(miller[0]) * basis.ny + miller[1]) * basis.nz + miller[2];
        if (gk.norm2() > basis.gk_ecut * (1.0 + 1e-10) || !indices.insert(index).second)
        {
            ModuleBase::WARNING_QUIT("PW_Hybrid_NSCF", "EXX source Miller mapping is incompatible with FFT basis");
        }
    }
}

void init_source_points(
    const std::vector<ExxSourceHeader> &headers,
    const int spin_mult,
    const Input_para &inp,
    const UnitCell &ucell,
    const ModulePW::PW_Basis_K &pw_wfc,
    K_Vectors *points)
{
    const int nks = headers.size();
    points->set_nks(nks);
    points->set_nkstot(nks);
    int nq = nks / spin_mult;
    points->set_nkstot_nospin(nq);
    points->set_spin_mult(spin_mult);
    points->kvec_d.resize(nks);
    points->kvec_c.resize(nks);
    points->wk.resize(nks);
    points->isk.resize(nks);
    const ModuleBase::Matrix3 inverse_reciprocal = ucell.G.Inverse();
    for (int iq = 0; iq < nks; ++iq)
    {
        const ExxSourceHeader &metadata = headers[iq];
        if (metadata.ecutwfc != inp.ecutwfc)
        {
            ModuleBase::WARNING_QUIT("PW_Hybrid_NSCF", "EXX source wavefunction cutoff differs from the current basis");
        }
        ModuleBase::Vector3<double> &q = points->kvec_c[iq];
        q.x = metadata.kvec_c[0];
        q.y = metadata.kvec_c[1];
        q.z = metadata.kvec_c[2];
        points->kvec_d[iq] = q * inverse_reciprocal;
        points->wk[iq] = metadata.weight;
        points->isk[iq] = iq / nq;
    }
    points->para_k.kinfo(nq, 1, 0, pw_wfc.poolrank, pw_wfc.poolnproc, inp.nspin);
}

bool source_parameter_matches(const std::string &key, std::string source_value, std::string target_value)
{
    if (key == "dft_functional")
    {
        const auto lowercase = [](unsigned char value) { return std::tolower(value); };
        std::transform(source_value.begin(), source_value.end(), source_value.begin(), lowercase);
        std::transform(target_value.begin(), target_value.end(), target_value.begin(), lowercase);
    }
    if (source_value == target_value)
    {
        return true;
    }
    std::istringstream source(source_value);
    std::istringstream target(target_value);
    double source_number = 0;
    double target_number = 0;
    if (!(source >> source_number) || !(target >> target_number))
    {
        return false;
    }
    std::string remaining;
    if ((source >> remaining) || (target >> remaining))
    {
        return false;
    }
    // INPUT.info may print doubles with the standard six significant digits.
    const double scale = std::max(std::abs(source_number), std::abs(target_number));
    return std::isfinite(source_number) && std::isfinite(target_number) &&
           std::abs(source_number - target_number) <= 5e-6 * scale;
}

void validate_unreduced_source_mesh(const K_Vectors &points, const int nq)
{
    if (nq <= 0)
    {
        return;
    }
    const double weight_tol = 1.0e-6;
    const double kpt_tol = 1.0e-5;
    double min_wk = points.wk[0];
    double max_wk = points.wk[0];
    for (int iq = 1; iq < nq; ++iq)
    {
        min_wk = std::min(min_wk, points.wk[iq]);
        max_wk = std::max(max_wk, points.wk[iq]);
    }
    const double wk_scale = std::max(1.0, max_wk);
    const bool unequal_weights = (max_wk - min_wk) > weight_tol * wk_scale;
    bool missing_neg_k = false;
    for (int iq = 0; iq < nq && !missing_neg_k; ++iq)
    {
        ModuleBase::Vector3<double> neg_k = -points.kvec_d[iq];
        ModuleCell::restrict_kpt(neg_k, kpt_tol);
        bool found = false;
        for (int jq = 0; jq < nq; ++jq)
        {
            if (ModuleCell::kpoints_equivalent(neg_k, points.kvec_d[jq], kpt_tol))
            {
                found = true;
                break;
            }
        }
        if (!found)
        {
            missing_neg_k = true;
        }
    }
    if (unequal_weights || missing_neg_k)
    {
        ModuleBase::WARNING_QUIT(
            "PW_Hybrid_NSCF",
            "Hybrid NSCF requires an unreduced SCF EXX source; re-run the source SCF with symmetry = -1.");
    }
}

// Read the source file layout and smearing while comparing the two Hamiltonians.
void check_source_input(
    const Input_para &inp,
    const std::string &readin_dir,
    int *out_app_flag,
    int *out_freq_ion,
    std::string *smearing)
{
    std::map<std::string, std::string> expected;
    expected["dft_functional"] = inp.dft_functional;
    expected["exx_singularity_correction"] = inp.exx_singularity_correction;
    const std::vector<std::pair<std::string, std::vector<std::string>>> terms = {{"exx_erfc_alpha", inp.exx_erfc_alpha},
        {"exx_erfc_omega", inp.exx_erfc_omega}, {"exx_fock_alpha", inp.exx_fock_alpha}};
    for (const std::pair<std::string, std::vector<std::string>> &term : terms)
    {
        std::ostringstream value;
        for (const std::string &number : term.second)
        {
            // Zero-valued Fock coefficients are equivalent to omitting the term.
            if (term.first == "exx_fock_alpha" && std::stod(number) == 0.0)
            {
                continue;
            }
            value << number << ' ';
        }
        expected[term.first] = value.str();
    }
    std::ostringstream cutoff;
    cutoff << inp.ecutexx;
    expected["ecutexx"] = cutoff.str();
    expected["exx_gamma_extra"] = inp.exx_gamma_extra ? "1" : "0";
    if (inp.nspin == 4)
    {
        expected["lspinorb"] = inp.lspinorb ? "1" : "0";
        expected["noncolin"] = inp.noncolin ? "1" : "0";
        expected["gga_grad"] = std::to_string(inp.gga_grad);
    }
    std::ifstream input(readin_dir + "INPUT.info");
    std::string line;
    std::map<std::string, std::string> saved;
    while (std::getline(input, line))
    {
        std::istringstream record(line.substr(0, line.find('#')));
        std::string key;
        record >> key;
        if (key == "out_app_flag")
        {
            record >> *out_app_flag;
        }
        else if (key == "out_freq_ion")
        {
            record >> *out_freq_ion;
        }
        else if (key == "smearing_method")
        {
            record >> *smearing;
        }
        else if (expected.count(key))
        {
            std::getline(record, saved[key]);
        }
    }
    if (saved.size() != expected.size() || *out_app_flag < 0 || *out_freq_ion < 0 || smearing->empty())
    {
        ModuleBase::WARNING(
            "PW_Hybrid_NSCF", "EXX source configuration is incomplete or unavailable in INPUT.info. "
                              "Verify the source SCF settings.");
    }
    for (const std::pair<const std::string, std::string> &item : saved)
    {
        std::istringstream original(item.second);
        std::istringstream current(expected.at(item.first));
        std::string source_value;
        std::string target_value;
        bool mismatch = false;
        while (original >> source_value)
        {
            // Mirror the target-side normalization for saved zero Fock coefficients.
            if (item.first == "exx_fock_alpha" && std::stod(source_value) == 0.0)
            {
                continue;
            }
            if (!(current >> target_value))
            {
                mismatch = true;
                break;
            }
            if (!source_parameter_matches(item.first, source_value, target_value))
            {
                mismatch = true;
            }
        }
        if (current >> target_value)
        {
            mismatch = true;
        }
        if (mismatch)
        {
            const std::string message = "EXX source configuration differs for " + item.first +
                                        ". Continuing with the frozen SCF source and current NSCF settings.";
            ModuleBase::WARNING("PW_Hybrid_NSCF", message);
        }
    }
}
} // namespace

void validate_hybrid_nscf(const Input_para &inp, const General_Exx_Info &info)
{
    if (inp.calculation != "nscf" || !info.cal_exx)
    {
        return;
    }
    bool has_fock = false;
    const std::map<Conv_Coulomb_Pot_K::Coulomb_Type, std::vector<std::map<std::string, std::string>>>::const_iterator
        fock = info.coulomb_param.find(Conv_Coulomb_Pot_K::Coulomb_Type::Fock);
    if (fock != info.coulomb_param.end())
    {
        // An explicit zero coefficient (`exx_fock_alpha 0`) retains a Fock entry but is
        // equivalent to omitting the term; only a nonzero coefficient is unscreened exchange.
        for (const std::map<std::string, std::string> &term : fock->second)
        {
            if (std::stod(term.at("alpha")) != 0.0)
            {
                has_fock = true;
                break;
            }
        }
    }
    bool compatible_device = inp.device == "cpu";
#ifdef __CUDA
    compatible_device = compatible_device || inp.device == "gpu";
#endif
    const bool compatible_exchange = !inp.exxace && !inp.exx_gamma_extra && !has_fock;
    const bool compatible_targets = inp.symmetry != "1" && inp.init_wfc != "file" && !inp.cal_force && !inp.cal_stress;
    if (!compatible_device || !compatible_exchange || !compatible_targets)
    {
        ModuleBase::WARNING_QUIT(
            "PW_Hybrid_NSCF", "Hybrid NSCF currently requires CPU or CUDA GPU, symmetry=-1/0, "
                              "exxace=false, exx_gamma_extra=false, screened exchange, "
                              "cal_force=cal_stress=false and fresh target wavefunctions");
    }
}

template <typename T, typename Device>
void prepare_exx_nscf(
    const Input_para &inp,
    const UnitCell &ucell,
    const ModulePW::PW_Basis_K *pw_wfc,
    hamilt::OperatorEXXPW<T, Device> &op_exx,
    const std::string &readin_dir)
{
    ModuleBase::timer::start("PW_Hybrid_NSCF", "prepare_exx_nscf");
    std::unique_ptr<K_Vectors> source_points(new K_Vectors);
    ModuleBase::matrix source_weights;
    const int spin_mult = inp.nspin == 2 ? 2 : 1;
    const int npol = inp.nspin == 4 ? 2 : 1;
    std::vector<std::string> wfc_files;
    std::vector<ExxSourceHeader> headers;
    try
    {
        int source_mode = -1;
        int source_freq = -1;
        std::string smearing;
        check_source_input(inp, readin_dir, &source_mode, &source_freq, &smearing);
        std::ifstream occupations;
        const int step = open_exx_occ(readin_dir, source_mode, &occupations);
        const int iter = step > 0 ? read_occ_iter(occupations) : 0;
        const std::string dir = step > 0 ? readin_dir + "PSI/" : readin_dir;
        // Mode 2 with out_freq_ion=0 writes fixed wavefunction names in PSI/.
        bool indexed = step > 0 && source_freq > 0;
        // The EXX source wavefunction files hold every band and both
        // components, so the optional filename blocks are switched off.
        const int band = 0;
        const std::string component = "";
        const int band_group = 0;
        const std::string variant = "";
        const int spin = 0;
        if (step > 0 && source_freq < 0)
        {
            // Without the source settings exactly one of the two names must exist.
            const std::string fixed = ModuleIO::filename_output(
                dir, "wf", "pw", 0, {0}, inp.nspin, spin_mult, 2, 0, false, -1, -1, band, component, band_group,
                variant, spin);
            const std::string numbered = ModuleIO::filename_output(
                dir, "wf", "pw", 0, {0}, inp.nspin, spin_mult, 2, 2, false, step - 1, iter, band, component, band_group,
                variant, spin);
            indexed = std::ifstream(numbered).is_open();
            if (indexed == std::ifstream(fixed).is_open())
            {
                throw std::runtime_error("Expected exactly one EXX source file: " + fixed + " or " + numbered);
            }
        }
        const int out_app_flag = indexed ? 2 : 0;

        // The first filename only needs the spin multiplicity. Its header gives the full mesh size.
        wfc_files.push_back(
            ModuleIO::filename_output(
                dir, "wf", "pw", 0, {0}, inp.nspin, spin_mult, 2, out_app_flag, false, step - 1, iter, band, component,
                band_group, variant, spin));
        std::ifstream first(wfc_files.front(), std::ios::binary);
        headers.push_back(read_exx_source_header(first, npol));
        const int nks = headers.front().nks;
        std::vector<int> &indices = source_points->ik2iktot;
        indices.resize(nks);
        std::iota(indices.begin(), indices.end(), 0);
        for (int iq = 1; iq < nks; ++iq)
        {
            wfc_files.push_back(
                ModuleIO::filename_output(
                    dir, "wf", "pw", iq, indices, inp.nspin, nks, 2, out_app_flag, false, step - 1, iter, band,
                    component, band_group, variant, spin));
            std::ifstream in(wfc_files.back(), std::ios::binary);
            headers.push_back(read_exx_source_header(in, npol));
        }
        read_exx_source_occupations(occupations, headers, inp.nspin, smearing, source_weights);
    }
    catch (const std::exception &error)
    {
        ModuleBase::WARNING_QUIT("PW_Hybrid_NSCF", error.what());
    }
    const int nks = headers.size();
    init_source_points(headers, spin_mult, inp, ucell, *pw_wfc, source_points.get());
    const int nq = nks / spin_mult;
    validate_unreduced_source_mesh(*source_points, nq);
    std::unique_ptr<ModulePW::PW_Basis_K> source_basis(new ModulePW::PW_Basis_K(inp.device, inp.precision));
#ifdef __MPI
    source_basis->initmpi(pw_wfc->poolnproc, pw_wfc->poolrank, pw_wfc->pool_world);
#endif
    source_basis->initgrids(ucell.lat0, ucell.latvec, pw_wfc->nx, pw_wfc->ny, pw_wfc->nz);
    source_basis->initparameters(false, inp.ecutwfc, nks, source_points->kvec_d.data());
    // Preserve the exact stored Cartesian coordinates expected by the existing reader.
    for (int iq = 0; iq < nks; ++iq)
    {
        source_basis->kvec_c[iq] = source_points->kvec_c[iq];
    }
    source_basis->fft_bundle.initfftmode(inp.fft_mode);
    source_basis->setuptransform();
    source_basis->collect_local_pw(inp.erf_ecut, inp.erf_height, inp.erf_sigma);
    const int nbands = source_weights.nc;
    const int nbasis = npol * source_basis->npwk_max;
    using ContainerDevice = typename ct::PsiToContainer<Device>::type;
    ct::Tensor source_psi(
        ct::DataTypeToEnum<T>::value, ct::DeviceTypeToEnum<ContainerDevice>::value, {nks, nbands, nbasis});
    T *orbitals = source_psi.data<T>();
    ModuleBase::ComplexMatrix wfc(nbands, nbasis);
    for (int iq = 0; iq < nks; ++iq)
    {
        validate_source_grid(wfc_files[iq], *source_basis, iq, headers[iq].npw);
        ModuleIO::read_wfc_pw(
            wfc_files[iq], source_basis.get(), pw_wfc->poolrank, pw_wfc->poolnproc, nbands, npol, iq, iq, nks, wfc);
        base_device::memory::cast_memory_op<T, std::complex<double>, Device, base_device::DEVICE_CPU>()(
            orbitals + static_cast<std::size_t>(iq) * wfc.size, wfc.c, wfc.size);
    }
    op_exx.set_source(
        std::move(source_basis), std::move(source_points), std::move(source_psi), std::move(source_weights));
    ModuleBase::timer::end("PW_Hybrid_NSCF", "prepare_exx_nscf");
}

template void prepare_exx_nscf<std::complex<float>, base_device::DEVICE_CPU>(
    const Input_para &,
    const UnitCell &,
    const ModulePW::PW_Basis_K *,
    hamilt::OperatorEXXPW<std::complex<float>, base_device::DEVICE_CPU> &,
    const std::string &);
template void prepare_exx_nscf<std::complex<double>, base_device::DEVICE_CPU>(
    const Input_para &,
    const UnitCell &,
    const ModulePW::PW_Basis_K *,
    hamilt::OperatorEXXPW<std::complex<double>, base_device::DEVICE_CPU> &,
    const std::string &);
#if defined(__CUDA) || defined(__ROCM)
template void prepare_exx_nscf<std::complex<float>, base_device::DEVICE_GPU>(
    const Input_para &,
    const UnitCell &,
    const ModulePW::PW_Basis_K *,
    hamilt::OperatorEXXPW<std::complex<float>, base_device::DEVICE_GPU> &,
    const std::string &);
template void prepare_exx_nscf<std::complex<double>, base_device::DEVICE_GPU>(
    const Input_para &,
    const UnitCell &,
    const ModulePW::PW_Basis_K *,
    hamilt::OperatorEXXPW<std::complex<double>, base_device::DEVICE_GPU> &,
    const std::string &);
#endif
} // namespace pw
