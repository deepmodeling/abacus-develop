#ifndef READ_INPUT_H
#define READ_INPUT_H

#include "input_item.h"
#include "source_io/module_parameter/parameter.h"

#include <fstream>
#include <sstream>
#include <string>

namespace ModuleIO
{
class ReadInput
{
  public:
    ReadInput(const int& rank);
    ~ReadInput() {};
    /**
     * @brief clear all input items
     */
    void clear()
    {
        for (std::pair<std::string, ModuleIO::Input_Item>& item: input_lists)
        {
            item.second.final_value.str("");
            item.second.str_values.clear();
        }
        readvalue_items.clear();
        resolutions_.clear();
    }

    /**
     * @brief Get all registered input items (for help system)
     * @return Reference to the vector of input items
     */
    const std::vector<std::pair<std::string, Input_Item>>& get_input_lists() const
    {
        return input_lists;
    }
    /**
     * @brief read in parameters from input file
     *
     * @param param parameters of ABACUS
     * @param filename_in read INPUT file name
     */
    void read_parameters(Parameter& param, const std::string& filename_in);

    /// Whether this reader saw the keyword; INPUT parsing runs on rank 0.
    bool is_explicit(const std::string& label) const;

    /// Provenance and facts belong to rank 0; finalized INPUT is broadcast as before.
    const InputResolutions& resolutions() const { return resolutions_; }
    const InputContext& context() const { return context_; }

    /**
     * @brief Create a directory for output files
     *
     * @param param parameters of ABACUS
     */
    void create_directory(const Parameter& param);

    /**
     * @brief write out parameters to output file
     *
     * @param param parameters of ABACUS
     * @param filename_out write output file name
     */
    void write_parameters(const Parameter& param, const std::string& filename_out);
    static bool check_mode;
    bool check_ntype_flag = true; ///< check ntype from STRU file

  private:
    friend class ReadInputStageTest;
    void initialize_default_metadata();
    std::string resolve_staged_defaults(Parameter& param, const InputValues& requests);
    std::string check_finalized_defaults(const Parameter& param, const std::string& writer) const;
    InputContext context_;
    InputResolutions resolutions_;
    std::string default_metadata_error_;
    /**
     * @brief read INPUT file of txt format
     *
     * @param param parameters of ABACUS
     * @param filename INPUT
     * @return Empty on success, otherwise shared input-validation diagnostics.
     */
    std::string read_txt_input(Parameter& param, const std::string& filename);
    /// Validate the raw tokens of every keyword supplied in the INPUT file.
    std::string validate_explicit_tokens();
    /// Validate the keywords that accept one or two tokens.
    std::string validate_multitoken_values();
    /// Validate explicit domains, read values, resolve defaults and validate
    /// resolved domains. Return diagnostics before entering the calculation.
    std::string prepare_input(Parameter& param);
    /**
     * @brief Resolve the primary H/S output options and their legacy aliases.
     *
     * This is called after all INPUT values have been read so that the result
     * does not depend on the order of keywords in the INPUT file.
     */
    void normalize_hs_output_options(Parameter& param);
    /**
     * @brief Resolve init_occ_mat and its legacy alias omc.
     *
     * This is called after all INPUT values have been read so that the result
     * does not depend on the order of keywords in the INPUT file.
     */
    void normalize_occ_mat_options(Parameter& param);
    /**
     * @brief Resolve out_eband and its legacy alias out_eband_terms.
     *
     * This is called after all INPUT values have been read so that the result
     * does not depend on the order of keywords in the INPUT file.
     */
    void normalize_out_eband_alias(Parameter& param);
    /**
     * @brief Resolve out_freq_td, the legacy RT-TDDFT alias of out_freq_ion.
     *
     * This is called after all INPUT values have been read so that the result
     * does not depend on the order of keywords in the INPUT file.
     *
     * @param param parameters of ABACUS
     */
    void normalize_td_output_frequency(Parameter& param);
    /**
     * @brief Resolve out_dm_npz, the legacy deprecated alias of out_dmr with format 2.
     *
     * This is called after all INPUT values have been read so that the result
     * does not depend on the order of keywords in the INPUT file. The canonical
     * out_dmr takes precedence when both parameters are present.
     *
     * @param param parameters of ABACUS
     */
    void normalize_dm_output_options(Parameter& param);
    /**
     * @brief write INPUT file of txt format
     *
     * @param param parameters of ABACUS
     * @param filename output file name
     */
    void write_txt_input(const Parameter& param, const std::string& filename);
    /**
     * @brief determine the md step in restart case
     *
     * @param file_dir directory of Restart_md.txt
     * @return md step
     */
    int current_md_step(const std::string& file_dir);
    /**
     * @brief count_nype from STRU file
     *
     */
    void check_ntype(const std::string& fn, int& param_ntype);
    /**
     * @brief add item to input list
     *
     * @param item input_item
     */
    void add_item(const Input_Item& item);
    /// @brief set System_para according to input parameters
    /// INPUT and STRU need to refer to each other in ABACUS,
    /// so it is necessary to obtain the file paths related to all inputs
    void set_global_dir(const Input_para& inp, System_para& sys);
    // set System_para according to input parameters
    void set_globalv(const Input_para& inp, System_para& sys);
    // system items
    void item_system();
    // system items for the k-point and FFT grids
    void item_sys_grid();
    // system items for lattice symmetry, called by item_system()
    void item_symmetry();
    // system items for initial wavefunction / charge / velocity
    void item_sys_init();
    // system items for the cell geometry and file paths
    void item_sys_cell();
    // system items for device, precision and parallel control
    void item_sys_dev();
    // electronic structure items, split by parameter domain. The constructor
    // calls them in the order basis -> occ -> mix -> iter -> lcao.
    void item_elec_stru_basis();
    void item_elec_stru_occ();
    static std::string tb09_input_errors(const Parameter& param);
    void item_elec_stru_mix();
    void item_elec_stru_iter();
    void item_elec_stru_lcao();
    // items for relax
    void item_relax();
    // molecular dynamics items, split by parameter domain. The constructor
    // calls them in the order core -> cell -> ext.
    void item_md_core();
    void item_md_cell();
    void item_md_ext();
    // items for ofdft
    void item_ofdft();
    // items for the ML-based kinetic energy density functional in ofdft
    void item_ofdft_ml();
    // items for sdft
    void item_sdft();
    // items for deepks
    void item_deepks();
    // items for the spherical Bessel descriptor, called by item_deepks()
    void item_deepks_bessel();
    // items for the DeePKS pair training, called by item_deepks()
    void item_deepks_pair();
    // items for real time tddft
    void item_rt_tddft();
    void add_td_real_item(Input_Item& item, std::vector<double> Input_para::*field,
                          const char* default_value, const char* unit, const char* availability);
    // items for the tddft analytic external field and periodic dipoles
    void item_td_efield();
    // items for the tddft analytic waveform shapes and time window
    void item_td_waveform();
    // items for td-ofdft
    void item_tdofdft();
    // items for linear response tddft
    void item_lr_tddft();
    /** @brief Register the optional NAC state-pair and spin controls. */
    void item_lr_nacv();
    /** @brief Register the NAC orbital-response convergence controls. */
    void item_lr_nacv_response();
    // items for BSE
    void item_bse();
    // items for density functional perturbation theory
    void item_dfpt();
    // output items, split by parameter domain. The constructor calls them in
    // the order basic -> wfc -> band -> mat_hs -> mat_core -> misc.
    void item_output_basic();
    void item_output_wfc();
    void item_output_band();
    void item_output_mat_hs();
    void item_output_mat_core();
    void item_output_misc();
    // items for RPA-related outputs, called by item_output_misc()
    void item_output_rpa();
    // items for band/wavefunction-related outputs, called by item_output_misc()
    void item_output_bands_wfc();
    // items for postprocess
    void item_postprocess();
    // items for DOS/STM post-processing, called by item_postprocess()
    void item_dos_stm();
    // items for electronic-conductivity post-processing, called by item_postprocess()
    void item_cond();
    // items for the wannier90 interface, called by item_postprocess()
    void item_wannier();
    // items for some models
    void item_model();
    // items for the van der Waals correction
    void item_vdw();
    void item_sccs();
    // items for exx
    void item_exx();
    // items for the advanced / specialized EXX thresholds and auxiliary-basis
    // controls, called by item_exx()
    void item_exx_advanced();
    // items for the RPA correlation energy, called by item_exx()
    void item_rpa();
    // items for dft+u
    void item_dftu();
    // items for other
    void item_others();
    // spin-constrained DFT items, called by item_others()
    void item_deltaspin();
    // quasiatomic orbital analysis items, called by item_others()
    void item_qo();
    // PEXSI solver items, called by item_others()
    void item_pexsi();

  private:
    int rank = 0; ///< rank of MPI

    // All input items
    // std::map<std::string, Input_Item> input_lists;
    // use vector instead of map to keep the order of input items
    std::vector<std::pair<std::string, Input_Item>> input_lists;

    // read value if INPUT file has this item
    // This function will be done only when INPUT file has them.
    std::vector<Input_Item*> readvalue_items;
    //-----------------------------------------------------------------

    // bcast all values function
    // if no MPI, this function will resize the vector
    // This function must be done, no matter INPUT file has them or not.
    std::vector<std::function<void(Parameter&)>> bcastfuncs;
};

// convert string vector to a long string
std::string longstring(const std::vector<std::string>& str_values);
// whether the token is a complete integer, without any trailing characters
bool is_integer_token(const std::string& token);
// whether the token is a complete boolean literal
bool is_boolean_token(const std::string& token);
// split the stream into tokens separated by any character in delimiters
void read_information(std::stringstream& ifs, std::vector<std::string>& output, const std::string& delimiters);
// convert string to bool
bool assume_as_boolean(const std::string& val);
// convert to directory format
std::string to_dir(const std::string& str);
// return a warning string if the string is not found in the vector
std::string nofound_str(std::vector<std::string> init_chgs, const std::string& str);

// filter non-ASCII characters from ifstream and output to stringstream
// return true if successful, false otherwise
bool filter_nonascii_and_comment(std::ifstream& ifs, std::stringstream& out_ascii_stream);

/**
 * @brief Validate per-component amplitudes, periodic source geometry and RT-TDDFT waveform parameters.
 *
 * @param input Input parameters after all values and dynamic defaults are resolved.
 */
void check_td_efield_parameters(const Input_para& input);


} // namespace ModuleIO

#endif
