#include "read_input.h"
#include "availability_validator.h"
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
#include <map>
#include <stdexcept>
#include "source_base/formatter.h"
#include "source_base/fs_compat.h"
#include "source_base/global_file.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"
#include "source_base/module_device/device.h"
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>

namespace ModuleIO
{

std::string longstring(const std::vector<std::string>& words)
{
    return FmtCore::join(" ", words);
}

namespace
{
const std::array<std::string, 7> true_literals = {"true", "1", "t", "yes", "y", "on", ".true."};
const std::array<std::string, 7> false_literals = {"false", "0", "f", "no", "n", "off", ".false."};

// A scalar token is only valid when it is consumed completely: std::stoi alone
// accepts numeric prefixes such as "1junk" and throws std::out_of_range on an
// overflowing value.
bool is_integer_token(const std::string& token)
{
    size_t consumed = 0;
    try
    {
        std::stoi(token, &consumed);
    }
    catch (const std::exception&)
    {
        return false;
    }
    return consumed == token.size();
}

bool is_boolean_token(const std::string& token)
{
    const std::string lower = FmtCore::lower(token);
    return std::find(true_literals.begin(), true_literals.end(), lower) != true_literals.end()
           || std::find(false_literals.begin(), false_literals.end(), lower) != false_literals.end();
}

// Collect the grouped options before merging them with any independent INPUT lines.
std::string parse_ks_solver_options(const std::vector<std::string>& tokens,
                                    std::map<std::string, std::string>& options)
{
    const std::string& method = tokens.front();
    if (method != "dav_subspace" && method != "lobpcg")
    {
        return "Grouped options are supported only for dav_subspace and lobpcg.";
    }

    std::vector<std::string> keys = {"subspace"};
    if (method == "lobpcg") { keys.push_back("locking"); }
    bool named = false;
    for (size_t i = 1; i < tokens.size(); ++i)
    {
        const std::string& token = tokens[i];
        const size_t equals = token.find('=');
        std::string key;
        std::string value;
        if (equals == std::string::npos)
        {
            if (named) { return "Positional options must precede named options."; }
            if (i > keys.size()) { return "Too many positional options for " + method + "."; }
            key = keys[i - 1];
            value = token;
        }
        else
        {
            named = true;
            if (equals == 0 || equals + 1 == token.size() || token.find('=', equals + 1) != std::string::npos)
            {
                return "Expected a single key=value token, got '" + token + "'.";
            }
            key = token.substr(0, equals);
            value = token.substr(equals + 1);
            if (std::find(keys.begin(), keys.end(), key) == keys.end())
            {
                return "Unknown option '" + key + "' for " + method + ". Valid keys: " + longstring(keys) + ".";
            }
        }
        const std::string label = key == "subspace" ? "diag_subspace" : "lobpcg_locking";
        if (!options.emplace(label, value).second) { return "Duplicate grouped option '" + key + "'."; }
    }
    return "";
}
} // namespace

bool assume_as_boolean(const std::string& val)
{
    const std::string val_ = FmtCore::lower(val);

    const std::array<std::string, 7>& t_ = true_literals;
    const std::array<std::string, 7>& f_ = false_literals;
    // This will work because std::array<T, N>::size() is a constexpr function
    // Ouch it is of C++17 standard...
    // static_assert(t_.size() == f_.size(), "t_ and f_ must have the same lengths");
#ifdef __DEBUG // C++11 can do this
    assert(t_.size() == f_.size());
#endif

    if (std::find(t_.begin(), t_.end(), val_) != t_.end())
    {
        return true;
    }
    else if (std::find(f_.begin(), f_.end(), val_) != f_.end())
    {
        return false;
    }
    else
    {
        std::string warnmsg = "Bad boolean parameter ";
        warnmsg.append(val);
        warnmsg.append(", please check the input parameters in file INPUT");
        ModuleBase::WARNING_QUIT("Input", warnmsg);
    }
}

std::string to_dir(const std::string& str)
{
    std::string str_dir = str;
    if (str_dir.empty())
    {
        return "./";
    }
    else if (str_dir.back() != '/')
    {
        str_dir += "/";
    }
    
    return str_dir;
}

void read_information(std::stringstream& ifs, std::vector<std::string>& output, const std::string& delimiters)
{
    std::string line;
    getline(ifs, line);

    std::istringstream iss(line);
    std::string word;
    while (iss >> word)
    {
        if (delimiters.find(word[0]) != std::string::npos || (word == "//" && !output.empty()))
        {
            break;
        }
        output.push_back(word);
    }
}

bool ReadInput::check_mode = false;

bool filter_nonascii_and_comment(std::ifstream& ifs,
                       std::stringstream& out_ascii_stream)
{
    if (!ifs.is_open()) 
    {
        if (!ifs) return false;
    }

    std::streampos old_pos = ifs.tellg();
    ifs.clear();
    ifs.seekg(0, std::ios::beg);

    char c = '\0';
    while (ifs.get(c)) 
    {
        // If comment start, skip until end of line (but keep the newline)
        if (c == '#') 
        {
            char d = '\0';
            bool newline_found = false;
            while (ifs.get(d)) 
            {
                if (d == '\n' || d == '\r') 
                {
                    // preserve line break in output
                    out_ascii_stream.put('\n');
                    // If CRLF, consume the LF after CR (already wrote a single '\n')
                    if (d == '\r' && ifs.peek() == '\n') 
                    {
                        ifs.get(d); // consume '\n'
                    }
                    newline_found = true;
                    break;
                }
            }
            if (!newline_found) 
            {
                // reached EOF while skipping comment
                break;
            }
            continue;
        }

        unsigned char uc = static_cast<unsigned char>(c);
        if (uc <= 0x7F) 
        {
            // ASCII character
            out_ascii_stream.put(c);
        }
        else 
        {
            // replace non-ASCII with space character
            out_ascii_stream.put(' ');
        }
    }

    // recover ifstream state and position
    ifs.clear();
    ifs.seekg(old_pos, std::ios::beg);

    return true;
}


ReadInput::ReadInput(const int& rank)
{
    this->rank = rank;

    // add items
    this->item_system();
    this->item_elec_stru();
    this->item_relax();
    this->item_md();
    this->item_ofdft();
    this->item_sdft();
    this->item_deepks();
    this->item_rt_tddft();
    this->item_tdofdft();
    this->item_lr_tddft();
    this->item_bse();
    this->item_dfpt();
    this->item_output();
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
}

void ReadInput::read_parameters(Parameter& param, const std::string& filename_in)
{
    ModuleBase::TITLE("ReadInput", "read_parameters");

    // 1. only rank 0 read the input file
    std::string input_error;
    if (this->rank == 0)
    {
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

void ReadInput::create_directory(const Parameter& param)
{
    ModuleBase::TITLE("ReadInput", "create_directory");

    // mohan move forward 2011-02-26
    //----------------------------------------------------------
    // OTHRE CLASS MEMBER FUNCTION :
    // NAME : Run::make_dir( dir name : OUT.suffix)
    //----------------------------------------------------------
    bool out_dir = false;
    if (param.input.out_app_flag == 0
        && ((param.input.out_hsr[0] == 1 || param.input.out_hsr[0] == 2)
            || param.input.out_mat_r[0] || param.input.out_mat_t[0]
            || param.input.out_mat_dh[0] || param.input.out_mat_ds[0]))
    {
        out_dir = true;
    }
    bool out_wfc_dir = false;
    if (param.input.out_wfc_lcao && param.input.out_app_flag == 0)
    {
        out_wfc_dir = true;
    }
    // NOTE: "make_dir_out" must be called by all processes!!!
    //       Maybe it is not good, because only rank 0 can create the directory.
    ModuleBase::Global_File::make_dir_out(param.input.suffix,
                                          param.input.calculation,
                                          out_dir,
                                          out_wfc_dir,
                                          this->rank,
                                          param.input.mdp.md_restart,
                                          param.input.out_alllog,
                                          param.globalv.global_out_dir,
                                          param.globalv.global_matrix_dir,
                                          param.globalv.global_wfc_dir,
                                          param.globalv.global_mlkedf_descriptor_dir,
                                          param.globalv.global_deepks_label_elec_dir,
                                          param.globalv.log_file,
                                          param.input.of_ml_gene_data,
                                          param.input.deepks_out_freq_elec > 0); // xiaohui add 2013-09-01

    if (this->rank == 0 && param.input.calculation == "md" && param.mdp.md_restart
        && !param.globalv.global_in_stru.empty())
    {
        const std::string full_path = ModuleBase::absolute_path_for_log(param.globalv.global_in_stru);
        GlobalV::ofs_running << "Read file: " << full_path << std::endl;
    }

    // The unified subdirectories used when out_app_flag == 2 (STRUC/, PSI/,
    // CHG/, POT/, ELF/, DOS/, DIP/, MAT/) are NOT created here. Each output
    // writer creates its target directory lazily at write time via
    // ModuleBase::ensure_directory, so this routine no longer needs to
    // predict which outputs the user requested (a predicate that had to be
    // fixed by hand for every new writer).

    //const std::string ss = "test -d " + PARAM.inp.read_file_dir;
    struct stat st;
    if (stat(PARAM.inp.read_file_dir.c_str(), &st) != 0 || !S_ISDIR(st.st_mode))
    {
        ModuleBase::WARNING_QUIT("ReadInput", "please set right files directory for reading in.");
    }
    return;
}

void ReadInput::write_parameters(const Parameter& param, const std::string& filename_out)
{
    if (this->rank == 0)
    {
        this->write_txt_input(param, filename_out);
    }
}

std::string ReadInput::read_txt_input(Parameter& param, const std::string& filename)
{
    ModuleBase::TITLE("ReadInput", "read_txt_input");

    std::stringstream ascii_stream;

    std::ifstream ifs(filename.c_str(), std::ios::in);

    if (!ifs)
    {
        return "Cannot open the INPUT file. Check the file path and read permissions.\n";
    }

    ifs.clear();
    ifs.seekg(0);

    filter_nonascii_and_comment(ifs, ascii_stream);
    ifs.clear();

    // file close after reading

    int ierr = 0;
    ascii_stream.rdstate();
    while (ascii_stream.good())
    {
        std::string word;
        ascii_stream >> word;
        ascii_stream.ignore(150, '\n');
        if (word == "INPUT_PARAMETERS")
        {
            ierr = 1;
            break;
        }
    }

    if (ierr == 0)
    {
        return "Missing INPUT_PARAMETERS header. The parameter list must start with INPUT_PARAMETERS.\n"
               "See https://abacus.deepmodeling.com/en/latest/advanced/input_files/input-main.html\n";
    }

    ascii_stream.rdstate();
    while (ascii_stream.good())
    {
        std::string word; // temporary variable to store the keyword read-in
        if (!(ascii_stream >> word)) { break; }
        word = FmtCore::lower(word); // the lowercase of the keyword
        std::vector<std::pair<std::string, ModuleIO::Input_Item>>::iterator it = std::find_if(input_lists.begin(), input_lists.end(),
            [&word](const std::pair<std::string, Input_Item>& item) { return item.first == word; });
        if (it != this->input_lists.end()) // find the keyword
        {
            Input_Item* p_item = &(it->second);
            // Preserve the legacy EOF handling until a domain declares the
            // required token count. Some legacy readers accept empty values.
            if (ascii_stream.eof() && p_item->domain.empty())
            {
                break;
            }
            if (std::find(readvalue_items.begin(), readvalue_items.end(), p_item) != readvalue_items.end())
            {
                return "The parameter " + p_item->label + " has been read twice. Specify it only once.\nSee "
                       + input_manual_link(p_item->label) + "\n";
            }
            this->readvalue_items.push_back(p_item);
            // qianrui delete '/' 2024-07-10, because path has '/' head.
            read_information(ascii_stream, p_item->str_values, "#!");
        }
        else // otherwise, it should be a comment or an unrecognized parameter
        {
            if (word[0] != '#' && word[0] != '/' && word[0] != '!') // if not recognized
            {
                return "Unknown INPUT parameter '" + word + "'. Check the parameter name.\n"
                       "See https://abacus.deepmodeling.com/en/latest/advanced/input_files/input-main.html\n";
            }
            // otherwise, it is a comment. However, ...
            // but it is not always to be shorter than 150 characters
            // we can use ignore to skip the rest of the line
            ascii_stream.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
        }

        ascii_stream.rdstate();
        if (ascii_stream.eof())
        {
            break;
        }
        else if (ascii_stream.bad())
        {
            return "Cannot read the INPUT parameter list: stream error.\n";
        }
        else if (ascii_stream.fail())
        {
            return "Cannot read the INPUT parameter list: failed to extract a parameter.\n";
        }
    }

    return this->prepare_input(param);
}

std::string ReadInput::prepare_input(Parameter& param)
{
    const std::string solver_error = this->normalize_ks_solver_options();
    if (!solver_error.empty()) { return solver_error; }

    // Validate original tokens before any reader or default hook can discard
    // an invalid value. In particular, std::stoi alone accepts numeric prefixes.
    std::string errors;
    for (const Input_Item* item : this->readvalue_items)
    {
        errors += item->domain.validate_explicit(item->label, item->str_values);
    }

    // out_dos, out_mat_xc and out_mat_p take one or two tokens. Their vector
    // domains skip the whole-token validation of the scalar readers, so check
    // that every supplied token is a complete value before any read hook runs.
    for (const ModuleIO::Input_Item* item : this->readvalue_items)
    {
        const bool starts_with_boolean = item->label == "out_mat_xc" || item->label == "out_mat_p";
        if (!starts_with_boolean && item->label != "out_dos")
        {
            continue;
        }
        bool valid = item->str_values.size() == 1 || item->str_values.size() == 2;
        if (valid)
        {
            valid = starts_with_boolean ? is_boolean_token(item->str_values[0])
                                        : is_integer_token(item->str_values[0]);
        }
        if (valid && item->str_values.size() == 2)
        {
            valid = is_integer_token(item->str_values[1]);
        }
        if (!valid)
        {
            errors += input_diagnostic(item->label, longstring(item->str_values), "supplied",
                                       starts_with_boolean ? "Expected a Boolean and an optional Integer."
                                                           : "Expected one Integer and an optional precision Integer.");
        }
    }

    if (!errors.empty())
    {
        return errors;
    }

    // 1) read the value of the parameters
    for (ModuleIO::Input_Item*& readvalue_item: this->readvalue_items)
    {
        readvalue_item->read_value(*readvalue_item, param);
    }

#if !defined(ABACUS_LIBXC_CUDA) || !defined(__CUDA)
    // Return a shared input error before the device reset hook probes rank 0 for a GPU.
    if (param.inp.device == "gpu" && param.inp.device_xc == "gpu")
    {
        return "device_xc gpu requires ABACUS built with -DENABLE_LIBXC_CUDA=ON.\nSee "
               + input_manual_link("device_xc") + "\n";
    }
#endif

    InputValues supplied_values;
    for (const Input_Item* item : this->readvalue_items)
    {
        if (item->domain.bound()) { supplied_values[item->label] = item->domain.value(param); }
    }

    // 2) reset this value when some conditions are met
    //    e.g. if (calulation_type == "nscf") then set "init_chg" to "file".
    for (std::pair<std::string, ModuleIO::Input_Item>& input_item: this->input_lists)
    {
        Input_Item* resetvalue_item = &(input_item.second);
        if (resetvalue_item->reset_value != nullptr) 
        {
            resetvalue_item->reset_value(*resetvalue_item, param);
        }
    }

    this->normalize_hs_output_options(param);
    this->normalize_occ_mat_options(param);
    this->normalize_out_eband_alias(param);
    this->normalize_td_output_frequency(param);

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

    // Snapshot typed effective values once for shared domain and dependency checks.
    InputValues values;
    for (const std::pair<std::string, Input_Item>& entry : this->input_lists)
    {
        if (entry.second.domain.bound()) { values[entry.first] = entry.second.domain.value(param); }
    }

    // Evaluate requirements with explicit values taking precedence over defaults,
    // so a reset cannot hide a conflicting user request.
    InputValues requested_values = values;
    for (const InputValues::value_type& supplied : supplied_values)
    {
        requested_values[supplied.first] = supplied.second;
    }
    for (const std::pair<std::string, Input_Item>& entry : this->input_lists)
    {
        errors += entry.second.domain.validate_requirements(entry.first, requested_values);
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

std::string ReadInput::normalize_ks_solver_options()
{
    const auto grouped = std::find_if(readvalue_items.begin(), readvalue_items.end(), [](const Input_Item* item) {
        return item->label == "ks_solver" && item->str_values.size() > 1;
    });
    if (grouped == readvalue_items.end()) { return ""; }

    Input_Item& solver = **grouped;
    const std::string supplied = longstring(solver.str_values);
    std::map<std::string, std::string> options;
    const std::string syntax_error = parse_ks_solver_options(solver.str_values, options);
    if (!syntax_error.empty()) { return input_diagnostic(solver.label, supplied, "supplied", syntax_error); }

    for (auto& entry : input_lists)
    {
        const auto option = options.find(entry.first);
        if (option == options.end()) { continue; }
        Input_Item& item = entry.second;
        const std::string& value = option->second;
        const std::vector<std::string> tokens = {value};
        const std::string error = item.domain.validate_explicit(item.label, tokens);
        if (!error.empty()) { return "In grouped ks_solver options:\n" + error; }

        // Presence in the explicit input list also distinguishes an empty line from an omitted one.
        if (std::find(readvalue_items.begin(), readvalue_items.end(), &item) == readvalue_items.end())
        {
            item.str_values = tokens;
            readvalue_items.push_back(&item);
            continue;
        }
        const std::string independent_error = item.domain.validate_explicit(item.label, item.str_values);
        if (!independent_error.empty()) { return independent_error; }
        const std::string& independent = item.str_values.front();
        const bool equal = item.label == "diag_subspace" ? std::stoi(independent) == std::stoi(value)
                                                        : independent == value;
        if (!equal)
        {
            const std::string conflict = "Grouped value '" + value + "' conflicts with " + item.label + " " + independent + ".";
            return input_diagnostic(solver.label, supplied, "supplied", conflict);
        }
    }
    solver.str_values.resize(1);
    return "";
}

void ReadInput::normalize_occ_mat_options(Parameter& param)
{
    // init_occ_mat is the current name of the former omc parameter; keep
    // accepting omc so that INPUT files written by older versions still work.
    const auto item_is_read = [this](const std::string& label) {
        const std::vector<std::pair<std::string, ModuleIO::Input_Item>>::iterator item = std::find_if(
            this->input_lists.begin(),
            this->input_lists.end(),
            [&label](const std::pair<std::string, Input_Item>& entry) { return entry.first == label; });
        return item != this->input_lists.end() && item->second.is_read();
    };

    const bool init_occ_mat_is_read = item_is_read("init_occ_mat");
    const bool omc_is_read = item_is_read("omc");
    if (init_occ_mat_is_read)
    {
        if (omc_is_read)
        {
            ModuleBase::WARNING("ReadInput", "both init_occ_mat and omc are set; init_occ_mat takes precedence");
        }
    }
    else
    {
        param.input.init_occ_mat = param.input.omc;
    }
}

void ReadInput::normalize_hs_output_options(Parameter& param)
{
    const auto item_is_read = [this](const std::string& label) {
        const std::vector<std::pair<std::string, ModuleIO::Input_Item>>::iterator item = std::find_if(
            this->input_lists.begin(),
            this->input_lists.end(),
            [&label](const std::pair<std::string, Input_Item>& entry) { return entry.first == label; });
        return item != this->input_lists.end() && item->second.is_read();
    };

    const bool out_hsk_is_read = item_is_read("out_hsk");
    const bool out_mat_hs_is_read = item_is_read("out_mat_hs");
    if (out_hsk_is_read)
    {
        if (out_mat_hs_is_read)
        {
            ModuleBase::WARNING("ReadInput", "both out_hsk and out_mat_hs are set; out_hsk takes precedence");
        }
    }
    else
    {
        param.input.out_hsk = param.input.out_mat_hs;
    }

    const bool out_hsr_is_read = item_is_read("out_hsr");
    const bool out_mat_hs2_is_read = item_is_read("out_mat_hs2");
    const bool out_hsr_npz_is_read = item_is_read("out_hsr_npz");
    param.input.out_hsr_npz_compat = false;
    if (out_hsr_is_read)
    {
        if (out_mat_hs2_is_read || out_hsr_npz_is_read)
        {
            ModuleBase::WARNING(
                "ReadInput",
                "out_hsr is set together with out_mat_hs2 or out_hsr_npz; out_hsr takes precedence");
        }
        param.input.out_hsr_npz = false;
    }
    else if (param.input.out_mat_hs2[0] != 0)
    {
        param.input.out_hsr = param.input.out_mat_hs2;
        param.input.out_hsr_npz_compat = param.input.out_hsr_npz;
    }
    else if (param.input.out_hsr_npz)
    {
        param.input.out_hsr[0] = 3;
        param.input.out_hsr[1] = 8;
    }

    if (param.input.qo_switch)
    {
        param.input.out_hsk[0] = 1;
    }

    // Merge the legacy out_mat_h_* aliases into their canonical k-space names.
    // Each alias is accepted for backward compatibility; when both names are
    // present the canonical new name takes precedence. out_mat_h_t is an alias
    // for out_mat_tk because both produce the T(k) NAO text matrices (the
    // former via the redundant write_h_t path, now removed).
    const auto merge_alias = [&](const char* new_label, const char* old_label,
                                 std::vector<int>& new_val, const std::vector<int>& old_val) {
        const bool new_is_read = item_is_read(new_label);
        const bool old_is_read = item_is_read(old_label);
        if (new_is_read)
        {
            if (old_is_read)
            {
                ModuleBase::WARNING("ReadInput",
                                    std::string("both ") + new_label + " and " + old_label
                                        + " are set; " + new_label + " takes precedence");
            }
        }
        else if (old_is_read)
        {
            new_val = old_val;
        }
    };

    merge_alias("out_mat_tk", "out_mat_h_t", param.input.out_mat_tk, param.input.out_mat_h_t);
    merge_alias("out_mat_vnlk", "out_mat_h_vnl", param.input.out_mat_vnlk, param.input.out_mat_h_vnl);
    merge_alias("out_mat_vlk", "out_mat_h_vl", param.input.out_mat_vlk, param.input.out_mat_h_vl);
    merge_alias("out_mat_vhk", "out_mat_h_vh", param.input.out_mat_vhk, param.input.out_mat_h_vh);
    merge_alias("out_mat_vxck", "out_mat_h_vxc", param.input.out_mat_vxck, param.input.out_mat_h_vxc);
    merge_alias("out_mat_exxk", "out_mat_h_exx", param.input.out_mat_exxk, param.input.out_mat_h_exx);
}

void ReadInput::normalize_out_eband_alias(Parameter& param)
{
    const auto item_is_read = [this](const std::string& label) {
        const std::vector<std::pair<std::string, ModuleIO::Input_Item>>::iterator item = std::find_if(
            this->input_lists.begin(),
            this->input_lists.end(),
            [&label](const std::pair<std::string, Input_Item>& entry) { return entry.first == label; });
        return item != this->input_lists.end() && item->second.is_read();
    };

    // out_eband_terms is the legacy spelling of out_eband. Accepting it keeps
    // existing INPUT files working instead of aborting on an unknown keyword;
    // the canonical out_eband wins when both are present.
    const bool out_eband_is_read = item_is_read("out_eband");
    const bool out_eband_terms_is_read = item_is_read("out_eband_terms");
    if (out_eband_is_read)
    {
        if (out_eband_terms_is_read)
        {
            ModuleBase::WARNING("ReadInput", "both out_eband and out_eband_terms are set; out_eband takes precedence");
        }
    }
    else if (out_eband_terms_is_read)
    {
        param.input.out_eband = param.input.out_eband_terms_compat;
    }
}

void ReadInput::normalize_td_output_frequency(Parameter& param)
{
    const auto item_is_read = [this](const std::string& label) {
        const std::vector<std::pair<std::string, ModuleIO::Input_Item>>::iterator item = std::find_if(
            this->input_lists.begin(),
            this->input_lists.end(),
            [&label](const std::pair<std::string, Input_Item>& entry) { return entry.first == label; });
        return item != this->input_lists.end() && item->second.is_read();
    };

    // out_freq_td is the legacy RT-TDDFT spelling of out_freq_ion. Both counted
    // completed electronic evolution steps, so the value can be forwarded
    // unchanged. The canonical out_freq_ion wins when both are present.
    if (!item_is_read("out_freq_td"))
    {
        return;
    }
    if (param.input.esolver_type != "tddft")
    {
        ModuleBase::WARNING("ReadInput", "out_freq_td is only available in RT-TDDFT and is ignored");
        return;
    }
    ModuleBase::WARNING("ReadInput", "out_freq_td is deprecated; use out_freq_ion instead");
    if (item_is_read("out_freq_ion"))
    {
        ModuleBase::WARNING("ReadInput", "both out_freq_ion and out_freq_td are set; out_freq_ion takes precedence");
        return;
    }
    if (param.input.out_freq_td_compat > 0)
    {
        param.input.out_freq_ion = param.input.out_freq_td_compat;
    }
}

void ReadInput::write_txt_input(const Parameter& param, const std::string& filename)
{
    ModuleBase::TITLE("ReadInput", "write_txt_input");
    std::ofstream ofs(filename.c_str(), std::ios::out);
    ofs << "INPUT_PARAMETERS" << std::endl;
    ofs << std::setiosflags(std::ios::left);

    ofs << "#Parameters (1.System)" << std::endl;
    for (std::pair<std::string, ModuleIO::Input_Item>& item: this->input_lists)
    {
        Input_Item* p_item = &(item.second);
        // An inactive mixed-only weight must not become explicit INPUT on reread.
        if (p_item->label == "dftu_alpha" && param.inp.dftu_dc != "mixed")
        {
            continue;
        }
        // Do not serialize an inactive internal marker as a public INPUT value.
        if (!p_item->domain.can_write(param)) { continue; }
        if (p_item->get_final_value == nullptr) {
            continue;
}
        p_item->get_final_value(*p_item, param);
        if (p_item->label == "ks_solver")
        {
            ofs << "\n#Parameters (2.Electronic structure)" << std::endl;
        }
        else if (p_item->label == "nb2d")
        {
            ofs << "\n#Parameters (3.LCAO)" << std::endl;
        }
        else if (p_item->label == "relax_method")
        {
            ofs << "\n#Parameters (4.Relaxation)" << std::endl;
        }
        else if (p_item->label == "md_type")
        {
            ofs << "\n#Parameters (5.Molecular dynamics)" << std::endl;
        }
        else if (p_item->label == "of_kinetic")
        {
            ofs << "\n#Parameters (6.orbital free density functional theory)" << std::endl;
        }
        else if (p_item->label == "method_sto")
        {
            ofs << "\n#Parameters (7.Stochastic DFT)" << std::endl;
        }
        else if (p_item->label == "deepks_out_labels")
        {
            ofs << "\n#Parameters (8.DeepKS)" << std::endl;
        }
        else if (p_item->label == "td_dt")
        {
            ofs << "\n#Parameters (9.rt-tddft)" << std::endl;
        }
        else if (p_item->label == "lr_nstates")
        {
            ofs << "\n#Parameters (10.lr-tddft)" << std::endl;
        }
        else if (p_item->label == "out_stru")
        {
            ofs << "\n#Parameters (11.Output)" << std::endl;
        }
        else if (p_item->label == "dos_emin_ev")
        {
            ofs << "\n#Parameters (12.Postprocess)" << std::endl;
        }
        else if (p_item->label == "efield_flag")
        {
            ofs << "\n#Parameters (13.Model)" << std::endl;
        }
        else if (p_item->label == "vdw_method")
        {
            ofs << "\n#Parameters (14.vdW Correction)" << std::endl;
        }
        else if (p_item->label == "exx_fock_alpha")
        {
            ofs << "\n#Parameters (15.exx)" << std::endl;
        }
        else if (p_item->label == "dft_plus_u")
        {
            ofs << "\n#Parameters (16.dft+u)" << std::endl;
        }
        else if (p_item->label == "sc_mag_switch")
        {
            ofs << "\n#Parameters (17.non-collinear spin-constrained DFT)" << std::endl;
        }
        else if (p_item->label == "qo_switch")
        {
            ofs << "\n#Parameters (18.Quasiatomic Orbital analysis)" << std::endl;
        }
        else if (p_item->label == "pexsi_npole")
        {
            ofs << "\n#Parameters (19.PEXSI)" << std::endl;
        }
        else if (p_item->label == "out_alllog")
        {
            ofs << "\n#Parameters (20.Test)" << std::endl;
        }

        ModuleBase::GlobalFunc::OUTP(ofs, p_item->label, p_item->final_value.str(), p_item->annotation);
    }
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

int ReadInput::current_md_step(const std::string& file_dir)
{
    std::stringstream ssc;
    ssc << file_dir << "Restart_md.txt";
    std::ifstream file(ssc.str().c_str());

    if (!file)
    {
        ModuleBase::WARNING_QUIT("current_md_step", "no Restart_md.txt");
    }

    int md_step = 0;
    file >> md_step;
    file.close();

    return md_step;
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

std::string nofound_str(std::vector<std::string> init_chgs, const std::string& str)
{
    std::string warningstr = "The parameter ";
    warningstr.append(str);
    warningstr.append(" must be ");
    for(int i = 0; i < init_chgs.size(); i++)
    {
        warningstr.append("'");
        warningstr.append(init_chgs[i]);
        warningstr.append("'");
        if(i < init_chgs.size() - 2)
        {
            warningstr.append(", ");
        }
        else if(i == init_chgs.size() - 2)
        {
            warningstr.append(" or ");
        }
    }
    warningstr.append("!");

    return warningstr;
}

} // namespace ModuleIO
