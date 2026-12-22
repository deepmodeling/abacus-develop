#include "source_base/global_function.h"
#include "source_base/tool_quit.h"
#include "read_input.h"
#include "read_input_tool.h"

namespace ModuleIO
{
void ReadInput::item_elec_stru()
{
    // NOTE: The order of add_item() calls below determines the parameter order
    // in the generated documentation (docs/advanced/input_files/input-main.md).
    // Please preserve this ordering when adding new parameters.
    item_elec_stru_basis();
    item_elec_stru_occ();
    item_elec_stru_mix();
    item_elec_stru_iter();

    // LCAO
    {
        Input_Item item("nb2d");
        item.domain.set_rule("value>=0");
        item.annotation = "matrix 2d division";
        item.category = "System variables";
        item.type = "Integer";
        item.description = "In LCAO calculations, the Hamiltonian and overlap matrices are distributed across 2D processor grid. This parameter controls the 2D block size for distribution.";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.nb2d);
        this->add_item(item);
    }
    {
        Input_Item item("lmaxmax");
        item.annotation = "maximum of l channels used";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Integer";
        item.description = "If not equals to 2, then the maximum l channels on LCAO is set to lmaxmax. If 2, then the number of l channels will be read from the LCAO data sets. Normally no input should be supplied for this variable so that it is kept as its default.";
        item.default_value = "2.";
        item.unit = "";
        read_sync_int(input.lmaxmax);
        this->add_item(item);
    }
    {
        Input_Item item("lcao_ecut");
        item.annotation = "energy cutoff for LCAO";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Real";
        item.description = "Energy cutoff (in Ry) for two-center integrals in LCAO. The two-center integration table are obtained via a k space integral whose upper limit is about sqrt(lcao_ecut).";
        item.default_value = "ecutwfc";
        item.unit = "";
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.lcao_ecut == 0 && para.input.basis_type == "lcao")
            {
                para.input.lcao_ecut = para.input.ecutwfc;
                ModuleBase::GlobalFunc::AUTO_SET("lcao_ecut", para.input.ecutwfc);
            }
        };
        read_sync_double(input.lcao_ecut);
        this->add_item(item);
    }
    {
        Input_Item item("lcao_dk");
        item.annotation = "delta k for 1D integration in LCAO";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Real";
        item.description = "the interval of k points for two-center integrals. The two-center integration table are obtained via a k space integral on a uniform grid with spacing lcao_dk.";
        item.default_value = "0.01";
        item.unit = "Bohr";
        read_sync_double(input.lcao_dk);
        this->add_item(item);
    }
    {
        Input_Item item("lcao_dr");
        item.annotation = "delta r for 1D integration in LCAO";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Real";
        item.description = "r spacing of the integration table of two-center integrals.";
        item.default_value = "0.01";
        item.unit = "Bohr";
        read_sync_double(input.lcao_dr);
        this->add_item(item);
    }
    {
        Input_Item item("lcao_rmax");
        item.annotation = "max R for 1D two-center integration table";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Real";
        item.description = "Maximum distance for the two-center integration table.";
        item.default_value = "30";
        item.unit = "Bohr";
        read_sync_double(input.lcao_rmax);
        this->add_item(item);
    }
    {
        Input_Item item("search_radius");
        item.annotation = "input search radius (Bohr)";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Real";
        item.description = "Searching radius in finding the neighbouring atoms. By default the radius will be automatically determined by the cutoffs of orbitals and nonlocal beta projectors.";
        item.default_value = "-1";
        item.unit = "Bohr";
        read_sync_double(input.search_radius);
        this->add_item(item);
    }
    {
        Input_Item item("bx");
        item.domain.set_rule("value>=0 and value<=10");
        item.annotation = "division of an element grid in FFT grid along x";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Integer";
        item.description = "In the matrix operation of grid integral, bx/by/bz grids (in x, y, z directions) are treated as a whole as a matrix element. A different value will affect the calculation speed. The default is 0, which means abacus will automatically calculate these values.";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.bx);
        this->add_item(item);
    }
    {
        Input_Item item("by");
        item.domain.set_rule("value>=0 and value<=10");
        item.annotation = "division of an element grid in FFT grid along y";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Integer";
        item.description = "In the matrix operation of grid integral, bx/by/bz grids (in x, y, z directions) are treated as a whole as a matrix element. A different value will affect the calculation speed. The default is 0, which means abacus will automatically calculate these values.";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.by);
        this->add_item(item);
    }
    {
        Input_Item item("bz");
        item.domain.set_rule("value>=0 and value<=10");
        item.annotation = "division of an element grid in FFT grid along z";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Integer";
        item.description = "In the matrix operation of grid integral, bx/by/bz grids (in x, y, z directions) are treated as a whole as a matrix element. A different value will affect the calculation speed. The default is 0, which means abacus will automatically calculate these values.";
        item.default_value = "0";
        item.unit = "";
        read_sync_int(input.bz);
        this->add_item(item);
    }
    {
        Input_Item item("elpa_num_thread");
        item.annotation = "Number of threads need to use in elpa";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Integer";
        item.description = "Number of threads used in one elpa calculation.\n\nIf the number is below 0 or 0 or beyond the max number of threads, all elpa calculation will be using all mpi threads";
        item.default_value = "-1";
        item.unit = "";
        read_sync_int(input.elpa_num_thread);
        this->add_item(item);
    }
    {
        Input_Item item("num_stream");
        item.annotation = "the nstream in compute the LCAO with CUDA";
        item.category = "Numerical atomic orbitals related variables";
        item.type = "Integer";
        item.description = "The number of CUDA streams used in LCAO calculations with GPU acceleration.";
        item.default_value = "4";
        item.unit = "";
        read_sync_int(input.nstream);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_nao_ecut");
        item.annotation = "energy cutoff for spherical bessel functions(Ry)";
        item.category = "NAOs";
        item.type = "String";
        item.description = "\"Energy cutoff\" (in Ry) of spherical Bessel functions. The number of spherical Bessel functions that constitute the radial parts of NAOs is determined by sqrt(bessel_nao_ecut)*bessel_nao_rcut/.";
        item.default_value = "ecutwfc";
        item.unit = "";
        read_sync_string(input.bessel_nao_ecut);
        item.reset_value = [](const Input_Item& item, Parameter& para) {
            if (para.input.bessel_nao_ecut == "default")
            {
                para.input.bessel_nao_ecut = std::to_string(para.input.ecutwfc);
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            if (std::stod(para.input.bessel_nao_ecut) < 0)
            {
                ModuleBase::WARNING_QUIT("ReadInput", "bessel_nao_ecut must >= 0");
            }
        };
        this->add_item(item);
    }
    {
        Input_Item item("bessel_nao_tolerence");
        item.annotation = "tolerence for spherical bessel root";
        item.category = "NAOs";
        item.type = "Real";
        item.description = "Tolerance when searching for the zeros of spherical Bessel functions.";
        item.default_value = "1.0e-12";
        item.unit = "";
        read_sync_double(input.bessel_nao_tolerence);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_nao_rcut");
        item.annotation = "radial cutoff for spherical bessel functions(a.u.)";
        item.category = "NAOs";
        item.type = "Vector of Real (N values)";
        item.description = "Cutoff radius (in Bohr) and the common node of spherical Bessel functions used to construct the NAOs.";
        item.default_value = "6.0";
        item.unit = "";
        item.read_value = [](const Input_Item& item, Parameter& para) {
            size_t count = item.get_size();
            for (int i = 0; i < count; i++)
            {
                para.input.bessel_nao_rcuts.push_back(std::stod(item.str_values[i]));
            }
        };
        item.check_value = [](const Input_Item& item, const Parameter& para) {
            for(double rcut: para.input.bessel_nao_rcuts)
            {
                if (rcut < 0)
                {
                    ModuleBase::WARNING_QUIT("ReadInput", "bessel_nao_rcut must >= 0");
                }
            }
        };
        sync_doublevec(input.bessel_nao_rcuts, para.input.bessel_nao_rcuts.size(), 0.0);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_nao_smooth");
        item.annotation = "spherical bessel smooth or not";
        item.category = "NAOs";
        item.type = "Boolean";
        item.description = "If True, NAOs will be smoothed near the cutoff radius. See bessel_nao_rcut and bessel_nao_sigma for parameters.";
        item.default_value = "True";
        item.unit = "";
        read_sync_bool(input.bessel_nao_smooth);
        this->add_item(item);
    }
    {
        Input_Item item("bessel_nao_sigma");
        item.annotation = "spherical bessel smearing_sigma";
        item.category = "NAOs";
        item.type = "Real";
        item.description = "Smoothing range (in Bohr). See also bessel_nao_smooth.";
        item.default_value = "0.1";
        item.unit = "";
        read_sync_double(input.bessel_nao_sigma);
        this->add_item(item);
    }
}
} // namespace ModuleIO
