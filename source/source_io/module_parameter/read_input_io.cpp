#include "read_input.h"

#include <fstream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "source_base/formatter.h"
#include "source_base/fs_compat.h"
#include "source_base/global_file.h"
#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "source_base/tool_title.h"

#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>

namespace ModuleIO
{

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
    const bool out_deepks_dir = param.input.deepks_out_freq_elec > 0 || param.input.deepks_out_freq_exx > 0;
    // NOTE: "make_dir_out" must be called by all processes!!!
    //       Maybe it is not good, because only rank 0 can create the directory.
    ModuleBase::Global_File::make_dir_out(
        param.input.suffix, param.input.calculation, out_dir, out_wfc_dir, this->rank, param.input.mdp.md_restart,
        param.input.out_alllog, param.globalv.global_out_dir, param.globalv.global_matrix_dir,
        param.globalv.global_wfc_dir, param.globalv.global_mlkedf_descriptor_dir,
        param.globalv.global_deepks_label_elec_dir, param.globalv.log_file, param.input.of_ml_gene_data,
        out_deepks_dir); // xiaohui add 2013-09-01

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
        if ((p_item->label == "td_efield_amp" && param.inp.td_efield_amp.empty())
            || (p_item->label == "td_dipole_moment" && param.inp.td_dipole_moment.empty()))
        {
            continue;
        }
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
} // namespace ModuleIO
