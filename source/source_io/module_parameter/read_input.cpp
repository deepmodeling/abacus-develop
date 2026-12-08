#include "read_input.h"
#include "availability_validator.h"
#ifdef __ELPA
#include <elpa/elpa_version.h>
#if ELPA_API_VERSION >= 20221101
#include <elpa/elpa_configured_options.h>
#endif
#endif
#ifdef __MPI
#include "source_base/parallel_common.h"
#endif


#include <algorithm>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <array>
#include <vector>
#include <cassert>
#include <cctype>
#include <limits.h>
#include <limits>
#include <stdexcept>
#include "source_base/formatter.h"
#include "source_base/fs_compat.h"
#include "source_base/global_file.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_base/module_device/device.h"

namespace ModuleIO
{

bool ReadInput::check_mode = false;

ReadInput::ReadInput(const int& rank)
{
    this->rank = rank;

    // add items
    this->item_system();
    this->item_sys_grid();
    this->item_sys_init();
    this->item_sys_cell();
    this->item_sys_dev();
    // The order of the item_elec_stru_* calls below determines the parameter
    // order in the generated documentation
    // (docs/advanced/input_files/input-main.md), so it must stay
    // basis -> occ -> mix -> iter -> lcao. Preserve this ordering when adding
    // new parameters.
    this->item_elec_stru_basis();
    this->item_elec_stru_occ();
    this->item_elec_stru_mix();
    this->item_elec_stru_iter();
    this->item_elec_stru_lcao();
    this->item_relax();
    // The order of the item_md_* calls below determines the parameter order in
    // the generated documentation. Preserve this ordering when adding new
    // parameters.
    this->item_md_core();
    this->item_md_cell();
    this->item_md_ext();
    this->item_ofdft();
    this->item_sdft();
    this->item_deepks();
    this->item_rt_tddft();
    this->item_td_efield();
    this->item_td_waveform();
    this->item_tdofdft();
    this->item_lr_tddft();
    this->item_bse();
    this->item_dfpt();
    // The order of the item_output_* calls below determines the parameter order
    // in the generated documentation, so it must stay
    // basic -> wfc -> band -> mat_hs -> mat_core -> misc. Preserve this
    // ordering when adding new parameters.
    this->item_output_basic();
    this->item_output_wfc();
    this->item_output_band();
    this->item_output_mat_hs();
    this->item_output_mat_core();
    this->item_output_misc();
    this->item_postprocess();
    this->item_model();
    this->item_exx();
    this->item_dftu();
    this->item_others();

    if (!this->input_lists.empty())
    {
        std::map<std::string, AvailabilityValueKind> parameter_types;
        std::map<std::string, AvailabilityExpr> expressions;
        std::map<std::string, AvailabilityValueKind> bound_types;
        for (const std::pair<std::string, Input_Item>& entry : this->input_lists)
        {
            parameter_types[entry.first] = availability_value_kind(entry.second.type);
            expressions[entry.first] = entry.second.get_availability_expr();
            if (entry.second.domain.bound()) { bound_types[entry.first] = entry.second.domain.kind(); }
        }
        for (const std::pair<std::string, Input_Item>& entry : this->input_lists)
        {
            entry.second.domain.validate_schema(entry.first, bound_types);
            validate_availability_expr(entry.first,
                                       entry.second.get_availability_expr(),
                                       parameter_types);
            validate_availability_self_contained(entry.first,
                                                 entry.second.get_availability_expr(),
                                                 expressions);
        }
    }
    initialize_default_metadata();
}

void ReadInput::read_parameters(Parameter& param, const std::string& filename_in)
{
    ModuleBase::TITLE("ReadInput", "read_parameters");

    // 1. only rank 0 read the input file
    std::string input_error;
    if (this->rank == 0)
    {
        context_ = InputContext::detect(param.globalv.nproc);
        resolutions_.clear();
        // We can also easily add other input file formats here
        input_error = this->read_txt_input(param, filename_in);
    }
#ifdef __MPI
    // All ranks must leave together before the parameter broadcasts below.
    Parallel_Common::bcast_string(input_error);
#endif
    if (!input_error.empty())
    {
        const std::string message = "Invalid parameters in " + filename_in + ":\n" + input_error;
        ModuleBase::WARNING_QUIT("ReadInput", message);
        return;
    }

    // 2. check the number of atom types from STRU file
    // set the global directories
    this->set_global_dir(param.inp, param.sys); 
    if (this->check_ntype_flag && this->rank == 0)
    {
        check_ntype(param.globalv.global_in_stru, param.input.ntype);
    }

    // 3. broadcast input parameters
    // It must be after the check_ntype, because some parameters need to be filled due to ntype
    for (std::function<void (Parameter&)>& bcastfunc: this->bcastfuncs)
    {
        bcastfunc(param);
    }

    // 4. set the globalv parameters, some parameters in different processes are different. e.g. rank, log_file
    this->set_globalv(param.inp, param.sys);

    // 5. check the value of the parameters
    // It must be after the check_ntype, because some parameters need to be checked according to ntype
    // It must be after the set_globalv, because some parameters need to be checked according to param.sys
    if (this->rank == 0)
    {
        for (std::pair<std::string, ModuleIO::Input_Item>& input_item: this->input_lists)
        {
            Input_Item* checkvalue_item = &(input_item.second);
            if (checkvalue_item->check_value != nullptr)
            {
                checkvalue_item->check_value(*checkvalue_item, param);
            }
        }
    }

    // 6. Initialize GPU device context (unified entry point)
    // This must be after bcastfunc to ensure param.inp.device is synchronized across all ranks
    // This replaces scattered cudaSetDevice/hipSetDevice calls throughout the codebase
    if (param.inp.device == "gpu")
    {
        base_device::DeviceContext::instance().init();
    }

    if (this->check_mode)
    {
        std::cout << "----------------------------------------------------------" << std::endl;
        std::cout << "  INPUT parameters have been successfully checked!" << std::endl;
        std::cout << "----------------------------------------------------------" << std::endl;
        exit(0);
        return;
    }
}




bool ReadInput::is_explicit(const std::string& label) const
{
    return std::any_of(readvalue_items.begin(), readvalue_items.end(),
                       [&label](const Input_Item* item) { return item->label == label; });
}

std::string ReadInput::prepare_input(Parameter& param)
{
    std::string errors = validate_explicit_tokens();
    errors += validate_multitoken_values();

    if (!errors.empty())
    {
        return errors;
    }

    // 1) read the value of the parameters
    for (ModuleIO::Input_Item*& readvalue_item: this->readvalue_items)
    {
        readvalue_item->read_value(*readvalue_item, param);
    }

    // Reject incompatible ELPA GPU builds before the device reset hook probes
    // hardware. read_parameters broadcasts this error to every MPI rank.
    if (param.inp.basis_type == "lcao" && param.inp.ks_solver == "elpa" && param.inp.device == "gpu")
    {
        std::string elpa_gpu_error;
#ifndef __ELPA
        elpa_gpu_error = "device gpu with ks_solver elpa requires ABACUS built with -DENABLE_ELPA=ON.";
#elif defined(__CUDA)
#if !ELPA_WITH_NVIDIA_GPU_VERSION
        elpa_gpu_error = "device gpu with ks_solver elpa requires an ELPA build with NVIDIA GPU support.";
#endif
#elif defined(__ROCM)
#if ELPA_API_VERSION < 20241103
        elpa_gpu_error = "device gpu with ks_solver elpa requires ELPA API >= 20241103 for AMD GPU support.";
#elif !ELPA_WITH_AMD_GPU_VERSION || ELPA_WITH_NVIDIA_GPU_VERSION
        elpa_gpu_error = "device gpu with ks_solver elpa requires an AMD GPU ELPA build matching USE_ROCM, without NVIDIA GPU support.";
#endif
#else
        elpa_gpu_error = "device gpu with ks_solver elpa requires ABACUS built with -DUSE_CUDA=ON or -DUSE_ROCM=ON.";
#endif
        if (!elpa_gpu_error.empty())
        {
            return elpa_gpu_error + "\nSee " + input_manual_link("ks_solver") + "\n";
        }
    }

#if !defined(ABACUS_LIBXC_CUDA) || !defined(__CUDA)
    // Return a shared error before any legacy callback can terminate rank 0 alone.
    if (param.inp.device == "gpu" && param.inp.device_xc == "gpu")
    {
        return "device_xc gpu requires ABACUS built with -DENABLE_LIBXC_CUDA=ON.\nSee "
               + input_manual_link("device_xc") + "\n";
    }
#endif

    // Keep legacy request validation unchanged. The staged resolver separately
    // parses the original tokens, so aliases cannot hide a migrated request.
    InputValues supplied_values;
    for (const Input_Item* item : this->readvalue_items)
    {
        if (item->domain.bound()) { supplied_values[item->label] = item->domain.value(param); }
    }

    errors = resolve_staged_defaults(param, supplied_values);
    if (!errors.empty()) { return errors; }
    // basis_type remains legacy: retain the compatibility check on its parsed
    // request/default, after staged choices but before legacy normalization.
    // Environment capability validation must not consume this future choice.
    errors = validate_input_device_basis(param.inp.device, param.inp.basis_type);
    if (!errors.empty()) { return errors; }
    InputValues values;
    const std::function<void()> snapshot_values = [&]() {
        for (const std::pair<std::string, Input_Item>& entry : this->input_lists)
        {
            if (entry.second.domain.bound()) { values[entry.first] = entry.second.domain.value(param); }
        }
    };
    snapshot_values();

    // Unmigrated defaults retain their existing order. Staged values are already
    // final; a legacy callback may consume them but must never change them.
    for (std::pair<std::string, ModuleIO::Input_Item>& input_item: this->input_lists)
    {
        Input_Item* resetvalue_item = &(input_item.second);
        if (resetvalue_item->reset_value != nullptr) 
        {
            resetvalue_item->reset_value(*resetvalue_item, param);
            errors = check_finalized_defaults(param, resetvalue_item->label);
            if (!errors.empty()) { return errors; }
            snapshot_values();
        }
        const std::vector<AvailabilityCondition> defaults = resetvalue_item->domain.choice_defaults(values);
        for (const AvailabilityCondition& required : defaults)
        {
            if (is_explicit(required.param) || resolutions_.count(required.param) != 0) { continue; }
            const std::vector<std::pair<std::string, Input_Item>>::const_iterator target = std::find_if(
                input_lists.begin(), input_lists.end(),
                [&required](const std::pair<std::string, Input_Item>& entry) { return entry.first == required.param; });
            Input_Item default_input(target->second);
            default_input.str_values = required.values;
            default_input.read_value(default_input, param);
            errors = check_finalized_defaults(param, required.param);
            if (!errors.empty()) { return errors; }
            const InputValue resolved = default_input.domain.value(param);
            values[required.param] = resolved;
            const std::string rendered = resolved.format();
            ModuleBase::GlobalFunc::AUTO_SET(required.param, rendered);
        }
    }

    this->normalize_hs_output_options(param);
    this->normalize_occ_mat_options(param);
    this->normalize_out_eband_alias(param);
    this->normalize_td_output_frequency(param);
    this->normalize_dm_output_options(param);
    errors = check_finalized_defaults(param, "legacy alias normalization");
    if (!errors.empty()) { return errors; }

    // The CSR angular-momentum writer indexes the scalar real-harmonic basis.
    // In nspin = 4 the spinor basis doubles nlocal and uses a different
    // magnetic-quantum-number ordering, so only the spin-up block could be
    // filled; reject the request before the calculation starts.
    if (param.input.nspin == 4 && param.input.out_mat_l[0] != 0)
    {
        errors += "Invalid INPUT parameter 'out_mat_l': nspin = 4 is not supported because only the scalar "
                  "(npol = 1) angular-momentum block can be written; set out_mat_l to 0.\n";
    }
    if (param.input.nspin == 4 && param.input.out_mat_p[0] != 0)
    {
        errors += "Invalid INPUT parameter 'out_mat_p': nspin = 4 is not supported because the momentum matrix "
                  "is written as a scalar (npol = 1) block; set out_mat_p to 0.\n";
    }

    // The dense text body writer asserts a positive precision. These checks run
    // on rank 0 inside prepare_input and the accumulated errors are broadcast
    // to every rank before aborting, so the message must be returned here
    // rather than raised with WARNING_QUIT (which would leave the other ranks
    // blocked in the broadcast).
    if (param.input.out_dmk[1] <= 0)
    {
        errors += "Invalid INPUT parameter 'out_dmk': precision must be a positive integer.\n";
    }
    if (param.input.out_hsk[1] <= 0)
    {
        errors += "Invalid INPUT parameter 'out_hsk': precision must be a positive integer.\n";
    }
    if (param.input.out_mat_tk[1] <= 0)
    {
        errors += "Invalid INPUT parameter 'out_mat_tk': precision must be a positive integer.\n";
    }
    if (param.input.out_stru[1] < 0)
    {
        errors += "Invalid INPUT parameter 'out_stru': the optional second value must be >= 0.\n";
    }

    snapshot_values();

    // Evaluate requirements with explicit values taking precedence over defaults,
    // so a reset cannot hide a conflicting user request.
    InputValues requested_values = values;
    for (const InputValues::value_type& supplied : supplied_values)
    {
        requested_values[supplied.first] = supplied.second;
    }

    // Legacy validation-only rules still inspect the original request. New rules
    // preserve explicit targets above and validate the effective configuration below,
    // allowing documented automatic values and aliases to finish normalizing.
    for (const std::pair<std::string, Input_Item>& entry : this->input_lists)
    {
        errors += entry.second.domain.validate_requirements(entry.first, requested_values, false);
    }
    if (!errors.empty()) { return errors; }

    // Check effective values, including defaults, through the same domains.
    for (const std::pair<std::string, Input_Item>& entry : this->input_lists)
    {
        errors += entry.second.domain.validate_resolved(entry.first, values);
    }
    if (!errors.empty()) { return errors; }
    for (const std::pair<std::string, Input_Item>& entry : this->input_lists)
    {
        errors += entry.second.domain.validate_requirements(entry.first, values);
    }
    return errors;
}


void ReadInput::check_ntype(const std::string& fn, int& param_ntype)
{
    std::ifstream ifa(fn.c_str(), std::ios::in);
    if (!ifa)
    {
        GlobalV::ofs_warning << fn;
        ModuleBase::WARNING_QUIT("ReadInput::check_ntype", "Can not find the file: " + fn);
    }

    int ntype_stru = 0;
    std::string temp;
    if (ModuleBase::GlobalFunc::SCAN_BEGIN(ifa, "ATOMIC_SPECIES"))
    {
        while (true)
        {
            ModuleBase::GlobalFunc::READ_VALUE(ifa, temp);
            if (temp == "LATTICE_CONSTANT" || temp == "NUMERICAL_ORBITAL" || temp == "NUMERICAL_DESCRIPTOR"
                || temp == "PAW_FILES" || ifa.eof())
            {
                break;
            }
            else if (!temp.empty() && std::isalpha(static_cast<unsigned char>(temp[0])))
            {
                ntype_stru += 1;
            }
        }
    }

    if (ntype_stru <= 0)
    {
        ModuleBase::WARNING_QUIT("ReadInput::check_ntype",
                                 "Failed to detect valid ntype from STRU: no valid ATOMIC_SPECIES entries were found.");
    }

    if (param_ntype < 0)
    {
        ModuleBase::WARNING_QUIT("ReadInput::check_ntype", "The ntype in INPUT should not be less than 0.");
    }
    else if (param_ntype != 0 && param_ntype != ntype_stru)
    {
        ModuleBase::WARNING_QUIT("ReadInput::check_ntype",
                                 "The ntype in INPUT is not equal to the ntype "
                                 "counted in STRU, check it.");
    }
    else if (param_ntype == 0)
    {
        param_ntype = ntype_stru;
        GlobalV::ofs_running << " 'ntype' is automatically set to " << param_ntype << std::endl;
    }
}


void ReadInput::add_item(const Input_Item& item)
{
    // Normally only rank 0 reads the input file
    // But rank -1 is used for help system mode where items should also be added
    if (this->rank == 0 || this->rank == -1)
    {
        this->input_lists.push_back(make_pair(item.label, item));
    }
}

} // namespace ModuleIO
