#include "chg_mix.h"
#include "chg_drho.h"
#include "chg_precond.h"
#include "chg_rho_detail.h"
#include "chg_tau.h"
#include "chg_uspp.h"

#include <functional>
#include <memory>

#include "source_base/module_mixing/broyden_mixing.h"
#include "source_base/module_mixing/pulay_mixing.h"
#include "source_base/timer.h"
#include "source_base/tool_quit.h"

Charge_Mixing::Charge_Mixing()
{
    // unique_ptr members default-construct to nullptr
}

Charge_Mixing::~Charge_Mixing()
{
    // unique_ptr members (mixing, mixing_highf) are released automatically
}

void Charge_Mixing::set_mixing(const MixingConfig& cfg,
                               ModulePW::PW_Basis* rhopw_in,
                               ModulePW::PW_Basis* rhodpw_in,
                               double& omega_in,
                               double& tpiba_in)
{
    // store the aggregated config; init_mixing/mix_rho and the stateless
    // Kerker kernels all read nspin, scf_thr_type, double_grid, mixing_gg0,
    // mixing_gg0_mag, mixing_gg0_min, mixing_angle, mixing_dmr from cfg_
    // instead of PARAM/GlobalV. cfg_ is treated as an immutable INPUT
    // snapshot; runtime overrides (e.g. close_kerker_gg0) live as flags on
    // Charge_Mixing itself, never by mutating cfg_.
    this->cfg_ = cfg;
    // store the smooth and dense grids
    this->rhopw = rhopw_in;
    this->rhodpw = rhodpw_in;
    // omega and tpiba are pointers to external runtime state (cell volume
    // and lattice constant) that changes across SCF iterations; they are
    // not INPUT parameters and therefore stay out of MixingConfig.
    this->omega = &omega_in;
    this->tpiba = &tpiba_in;
    // check the paramters
    if (this->cfg_.mixing_beta > 1.0 || this->cfg_.mixing_beta < 0.0)
    {
        ModuleBase::WARNING_QUIT("Charge_Mixing", "You'd better set mixing_beta to [0.0, 1.0]!");
    }
    if (this->cfg_.nspin >= 2 && this->cfg_.mixing_beta_mag < 0.0)
    {
        ModuleBase::WARNING_QUIT("Charge_Mixing", "You'd better set mixing_beta_mag >= 0.0!");
    }

    if (!(this->cfg_.mixing_mode == "plain" || this->cfg_.mixing_mode == "broyden" || this->cfg_.mixing_mode == "pulay"))
    {
        ModuleBase::WARNING_QUIT("Charge_Mixing", "This Mixing mode is not implemended yet,coming soon.");
    }

    // print into running.log
    //GlobalV::ofs_running << "\n\n";
    GlobalV::ofs_running << "\n";
    GlobalV::ofs_running << " >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>"
           ">>>>" << std::endl;
    GlobalV::ofs_running << " |                                                                 "
           "   |" << std::endl;
    GlobalV::ofs_running << " | Setup charge mixing parameters                                  "
           "   |" << std::endl;
    GlobalV::ofs_running << " |                                                                 "
           "   |" << std::endl;
    GlobalV::ofs_running << " <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<"
           "<<<<" << std::endl;
    GlobalV::ofs_running << "\n";


    ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "mixing_type", this->cfg_.mixing_mode);
    ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "mixing_beta", this->cfg_.mixing_beta);
    ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "mixing_gg0", cfg_.mixing_gg0);
    ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "mixing_gg0_min", cfg_.mixing_gg0_min);

    if (this->cfg_.nspin==2 || this->cfg_.nspin==4)
    {
        ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "mixing_beta_mag", this->cfg_.mixing_beta_mag);
        ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "mixing_gg0_mag", cfg_.mixing_gg0_mag);
    }
    if (cfg_.mixing_angle > 0)
    {
        ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "mixing_angle", cfg_.mixing_angle);
    }

    ModuleBase::GlobalFunc::OUT(GlobalV::ofs_running, "mixing_ndim", this->cfg_.mixing_ndim);

    return;
}

void Charge_Mixing::init_mixing()
{
    // this init should be called at the 1-st iteration of each scf loop

    ModuleBase::TITLE("Charge_Mixing", "init_mixing");
    ModuleBase::timer::start("Charge_Mixing", "init_mixing");

    /// Fail fast when set_mixing was skipped: the grid sizes below would
    /// otherwise dereference a null pointer.
    if (this->rhopw == nullptr)
    {
        ModuleBase::WARNING_QUIT("Charge_Mixing",
                                 "set_mixing must be called before init_mixing");
    }
    if (this->cfg_.scf_thr_type != 1 && this->rhodpw == nullptr)
    {
        ModuleBase::WARNING_QUIT("Charge_Mixing", "dense grid must be set before real-space mixing");
    }

    // (re)construct mixing object
    if (this->cfg_.mixing_mode == "broyden")
    {
        this->mixing = std::unique_ptr<Base_Mixing::Broyden_Mixing>(
            new Base_Mixing::Broyden_Mixing(this->cfg_.mixing_ndim, this->cfg_.mixing_beta));
    }
    else if (this->cfg_.mixing_mode == "plain")
    {
        this->mixing = std::unique_ptr<Base_Mixing::Plain_Mixing>(
            new Base_Mixing::Plain_Mixing(this->cfg_.mixing_beta));
    }
    else if (this->cfg_.mixing_mode == "pulay")
    {
        this->mixing = std::unique_ptr<Base_Mixing::Pulay_Mixing>(
            new Base_Mixing::Pulay_Mixing(this->cfg_.mixing_ndim, this->cfg_.mixing_beta));
    }
    else
    {
        ModuleBase::WARNING_QUIT("Charge_Mixing", "This Mixing mode is not implemended yet,coming soon.");
    }

    if ( this->cfg_.double_grid)
    {
        // ONLY smooth part of charge density is mixed by specific mixing method
        // The high_frequency part is mixed by plain mixing method.
        this->mixing_highf = std::unique_ptr<Base_Mixing::Plain_Mixing>(
            new Base_Mixing::Plain_Mixing(this->cfg_.mixing_beta));
    }

    // allocate memory for mixing data, if exists, free it first and then allocate new memory
    // initailize rho_mdata
    if (this->cfg_.scf_thr_type == 1)
    {
        if (this->cfg_.nspin == 4 && this->cfg_.mixing_angle > 0 )
        {
            this->mixing->init_mixing_data(this->rho_mdata,
                                        this->rhopw->npw * 2,
                                        sizeof(std::complex<double>));
        }
        else
        {
            this->mixing->init_mixing_data(this->rho_mdata,
                                        this->rhopw->npw * this->cfg_.nspin,
                                        sizeof(std::complex<double>));
        }
    }
    else
    {
        // Real-space mixing histories follow the dense-grid layout of Charge.
        if (this->cfg_.nspin == 4 && this->cfg_.mixing_angle > 0 )
        {
            this->mixing->init_mixing_data(this->rho_mdata, this->rhodpw->nrxx * 2, sizeof(double));
        }
        else
        {
            this->mixing->init_mixing_data(this->rho_mdata, this->rhodpw->nrxx * this->cfg_.nspin, sizeof(double));
        }
    }

    // initailize tau_mdata
    if (cfg_.mixing_tau)
    {
        if (this->cfg_.scf_thr_type == 1)
        {
            this->mixing->init_mixing_data(this->tau_mdata,
                                           this->rhopw->npw * this->cfg_.nspin,
                                           sizeof(std::complex<double>));
        }
        else
        {
            this->mixing->init_mixing_data(this->tau_mdata, this->rhodpw->nrxx * this->cfg_.nspin, sizeof(double));
        }
    }

    // Auxiliary histories use the coefficients of this newly constructed mixer.
    this->dmr_mdata.reset();
    this->uom_mdata.reset();
    ModuleBase::timer::end("Charge_Mixing", "init_mixing");

    return;
}
