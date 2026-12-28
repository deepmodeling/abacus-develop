#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"

#include <exception>

namespace ModuleIO
{
void ReadInput::item_sdft()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    {
        Input_Item item("method_sto");
        item.domain.set_choices({"1", "2"});
        item.annotation = "1: slow and save memory, 2: fast and waste memory";
        item.category = "Electronic structure (SDFT)";
        item.type = "Integer";
        item.description = R"(Different methods to do stochastic DFT
* 1: Calculate twice, this method cost less memory but is slower.
* 2: Calculate once but needs much more memory. This method is much faster. Besides, it calculates with a smaller nche_sto. However, when the memory is not enough, only method 1 can be used.)";
        item.default_value = "2";
        item.unit = "";
        item.set_availability("esolver_type==sdft");
        read_sync_int(input.method_sto);
        this->add_item(item);
    }
    {
        Input_Item item("nbands_sto");
        item.annotation = "number of stochstic orbitals";
        item.category = "Electronic structure (SDFT)";
        item.type = "Integer or string";
        item.description = R"(The number of stochastic orbitals
* 1-1000000: Perform stochastic DFT. Increasing the number of bands improves accuracy and reduces stochastic errors; To perform mixed stochastic-deterministic DFT, you should set nbands, which represents the number of KS orbitals.
* 0: Invalid. Use all for the complete-basis SDFT mode.
* all: All complete basis sets are used to replace stochastic orbitals with the Chebyshev method (CT), resulting in the same results as KSDFT without stochastic errors.)";
        item.default_value = "256";
        item.unit = "";
        item.set_availability("esolver_type==sdft");
        item.read_value = [](const Input_Item& item, Parameter& para) {
            std::string nbandsto_str = strvalue;
            if (nbandsto_str != "all")
            {
                std::size_t parsed_chars = 0;
                try
                {
                    para.input.nbands_sto = std::stoi(nbandsto_str, &parsed_chars);
                }
                catch (const std::exception&)
                {
                    ModuleBase::WARNING_QUIT("ReadInput",
                                             "nbands_sto should be in the range of 1 to 1000000 or be all");
                }
                if (parsed_chars != nbandsto_str.size())
                {
                    ModuleBase::WARNING_QUIT("ReadInput",
                                             "nbands_sto should be in the range of 1 to 1000000 or be all");
                }
            }
            else
            {
                para.input.nbands_sto = 0;
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            const bool use_complete_basis = item.is_read() && strvalue == "all";
            if ((!use_complete_basis && para.input.nbands_sto < 1) || para.input.nbands_sto > 1000000)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "nbands_sto should be in the range of 1 to 1000000 or be all");
            }
        };
        item.get_final_value = [](Input_Item& item, const Parameter& para) {
            if (item.str_values.size() == 0) // no nbands_sto in INPUT
            {
                item.final_value << para.input.nbands_sto;
            }
            else
            {
                item.final_value << item.str_values[0];
            }
        };
        add_int_bcast(input.nbands_sto);
        this->add_item(item);
    }
    {
        Input_Item item("nche_sto");
        item.annotation = "Chebyshev expansion orders";
        item.category = "Electronic structure (SDFT)";
        item.type = "Integer";
        item.description = "Chebyshev expansion orders for stochastic DFT.";
        item.default_value = "100";
        item.unit = "";
        item.set_availability("esolver_type==sdft");
        read_sync_int(input.nche_sto);
        this->add_item(item);
    }
    {
        Input_Item item("emin_sto");
        item.annotation = "trial energy to guess the lower bound of eigen "
                          "energies of the Hamitonian operator";
        item.category = "Electronic structure (SDFT)";
        item.type = "Real";
        item.description = "Trial energy to guess the lower bound of eigen energies of the Hamiltonian Operator.";
        item.default_value = "0.0";
        item.unit = "Ry";
        item.set_availability("esolver_type==sdft");
        read_sync_double(input.emin_sto);
        this->add_item(item);
    }
    {
        Input_Item item("emax_sto");
        item.annotation = "trial energy to guess the upper bound of eigen "
                          "energies of the Hamitonian operator";
        item.category = "Electronic structure (SDFT)";
        item.type = "Real";
        item.description = "Trial energy to guess the upper bound of eigen energies of the Hamiltonian Operator.";
        item.default_value = "0.0";
        item.unit = "Ry";
        item.set_availability("esolver_type==sdft");
        read_sync_double(input.emax_sto);
        this->add_item(item);
    }
    {
        Input_Item item("seed_sto");
        item.annotation = "the random seed to generate stochastic orbitals";
        item.category = "Electronic structure (SDFT)";
        item.type = "Integer";
        item.description = R"(The random seed to generate stochastic orbitals.
* >= 0: Stochastic orbitals have the form of exp(i*theta), where theta is a uniform distribution in [0, 2*pi).
* 0: the seed is decided by time(NULL).
* <= -1: Stochastic orbitals have the form of +1 or -1 with equal probability.
* -1: the seed is decided by time(NULL).)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==sdft");
        read_sync_int(input.seed_sto);
        this->add_item(item);
    }
    {
        Input_Item item("initsto_ecut");
        item.annotation = "maximum ecut to init stochastic bands";
        item.category = "Electronic structure (SDFT)";
        item.type = "Real";
        item.description = R"(Stochastic wave functions are initialized in a large box generated by "4*initsto_ecut".
Set initsto_ecut >= ecutwfc to enable this initialization; a value below ecutwfc turns it off.
In this mode the stochastic orbitals are generated from a global random field, so SDFT results are
the same for any number of processors and k-point pools. Besides, coefficients of the same G stay
the same when ecutwfc is raised up to initsto_ecut.
[NOTE] initsto_freq > 0 refreshes the orbitals with the legacy rank-dependent generator, so the
processor-count independence only holds while initsto_freq = 0.)";
        item.default_value = "0.0";
        item.unit = "Ry";
        item.set_availability("esolver_type==sdft");
        read_sync_double(input.initsto_ecut);
        this->add_item(item);
    }
    {
        Input_Item item("initsto_freq");
        item.annotation = "regenerate the stochastic orbitals every initsto_freq ionic steps";
        item.category = "Electronic structure (SDFT)";
        item.type = "Integer";
        item.description = R"(Regenerate the stochastic orbitals every initsto_freq ionic steps. The refresh
happens in before_scf of the selected ionic step, so it applies to any run with more than one ionic
step (md, relax and cell-relax), not only to md.
* positive integer N: generate new stochastic orbitals at ionic steps N, 2N, 3N, ...
* 0: never regenerate the stochastic orbitals.)";
        item.default_value = "0";
        item.unit = "";
        item.set_availability("esolver_type==sdft");
        read_sync_int(input.initsto_freq);
        this->add_item(item);
    }
    {
        Input_Item item("npart_sto");
        item.annotation = "Reduce memory when calculating Stochastic DOS";
        item.category = "Electronic structure (SDFT)";
        item.type = "Integer";
        item.description = "Make memory cost to 1/npart_sto times of the previous one when running the post process of SDFT like DOS or conductivities.";
        item.default_value = "1";
        item.unit = "";
        item.set_availability("esolver_type==sdft and ((method_sto==2 and out_dos contains 1) or (basis_type==pw and cal_cond==true))");
        read_sync_int(input.npart_sto);
        this->add_item(item);
    }
}
} // namespace ModuleIO
