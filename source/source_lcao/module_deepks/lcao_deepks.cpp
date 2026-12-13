#include "source_io/module_parameter/parameter.h"

#ifdef __MLALGO

#include "deepks_iterate.h"
#include "lcao_deepks.h"
#include "source_base/omp_thread_guard.h"

// Constructor of the class
template <typename T>
LCAO_Deepks<T>::LCAO_Deepks()
{
    deepks_param.inl_index = new ModuleBase::IntArray[1];
    gedm = nullptr;
    gedm_mag = nullptr;
    this->phialpha.resize(1);
}

// Desctructor of the class
template <typename T>
LCAO_Deepks<T>::~LCAO_Deepks()
{
    delete[] deepks_param.inl_index;

    //=======1. to use deepks, pdm is required==========
    pdm.clear();
    //=======2. "deepks_scf" part==========
    // if (PARAM.inp.deepks_scf)
    if (gedm)
    {
        // delete gedm**
        for (int inl = 0; inl < this->deepks_param.inlmax; inl++)
        {
            delete[] gedm[inl];
        }
        delete[] gedm;
    }
    if (gedm_mag)
    {
        for (int inl = 0; inl < this->deepks_param.inlmax; inl++)
        {
            delete[] gedm_mag[inl];
        }
        delete[] gedm_mag;
    }
    pdm_mag.clear();
    delete dm_r_mag;
}

template <typename T>
void LCAO_Deepks<T>::init(const LCAO_Orbitals& orb,
                          const int nat,
                          const int ntype,
                          const int nks,
                          const Parallel_Orbitals& pv_in,
                          std::vector<int> na,
                          std::ofstream& ofs)
{
    ModuleBase::TITLE("LCAO_Deepks", "init");
    ModuleBase::timer::start("LCAO_Deepks", "init");
    const ModuleBase::OmpThreadGuard thread_guard;

    ofs << " >>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>" << std::endl;
    ofs << " |                                                                    |" << std::endl;
    ofs << " |                      #Initialize DeePKS (LCAO)#                    |" << std::endl;
    ofs << " | Setup machine-Learning-Based DeePKS method based on NAO basis set  |" << std::endl;
    ofs << " |                                                                    |" << std::endl;
    ofs << " <<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<<" << std::endl;

    const int lm = orb.get_lmax_d();
    const int nm = orb.get_nchimax_d();
    const int tot_inl_per_atom = orb.Alpha[0].getTotal_nchi();

    assert(lm >= 0);
    assert(nm >= 0);
    assert(tot_inl_per_atom >= 0);

    int tot_inl = tot_inl_per_atom * nat;

    if (PARAM.inp.deepks_equiv)
    {
        tot_inl = nat;
    }

    this->deepks_param.lmaxd = lm;
    this->deepks_param.nmaxd = nm;
    this->deepks_param.nchi_d_l.assign(lm + 1, 0);
    for (int l = 0; l <= lm; ++l)
    {
        this->deepks_param.nchi_d_l[l] = orb.Alpha[0].getNchi(l);
    }

    ofs << " Lmax of descriptor " << deepks_param.lmaxd << std::endl;
    ofs << " Nmax of descriptor " << deepks_param.nmaxd << std::endl;

    int pdm_size = 0;
    this->deepks_param.inlmax = tot_inl;
    this->pdm.resize(this->deepks_param.inlmax);

    // cal n(descriptor) per atom , related to Lmax, nchi(L) and m. (not total_nchi!)
    if (!PARAM.inp.deepks_equiv)
    {
        this->deepks_param.des_per_atom = 0; // mohan add 2021-04-21
        for (int l = 0; l <= deepks_param.lmaxd; l++)
        {
            this->deepks_param.des_per_atom += orb.Alpha[0].getNchi(l) * (2 * l + 1);
        }
        this->deepks_param.n_descriptor = nat * this->deepks_param.des_per_atom;

        this->init_index(ntype, nat, na, tot_inl, orb, ofs);
    }

    if (!PARAM.inp.deepks_equiv)
    {
        // ofs << " total basis (all atoms) for descriptor = " << std::endl;

        // init pdm
        for (int inl = 0; inl < this->deepks_param.inlmax; inl++)
        {
            int nm = 2 * deepks_param.inl2l[inl] + 1;
            pdm_size += nm * nm;
            this->pdm[inl] = torch::zeros({nm, nm}, torch::kFloat64);
        }
    }
    else
    {
        for (int il = 0; il < this->deepks_param.lmaxd + 1; il++)
        {
            pdm_size += (2 * il + 1) * orb.Alpha[0].getNchi(il);
        }
        pdm_size = pdm_size * pdm_size;
        this->deepks_param.des_per_atom = pdm_size;
        ofs << " Equivariant version, pdm matrices size " << pdm_size << std::endl;
        for (int iat = 0; iat < nat; iat++)
        {
            this->pdm[iat] = torch::zeros({pdm_size}, torch::kFloat64);
        }
    }

    if (PARAM.inp.nspin == 2 && !PARAM.inp.deepks_equiv) // magnetization-channel PDM
    {
        this->pdm_mag.resize(this->deepks_param.inlmax);
        for (int inl = 0; inl < this->deepks_param.inlmax; ++inl)
        {
            this->pdm_mag[inl] = torch::zeros_like(this->pdm[inl]);
        }
    }

    this->pv = &pv_in;

    ModuleBase::timer::end("LCAO_Deepks", "init");
    return;
}

template <typename T>
void LCAO_Deepks<T>::init_index(const int ntype,
                                const int nat,
                                std::vector<int> na,
                                const int Total_nchi,
                                const LCAO_Orbitals& orb,
                                std::ofstream& ofs)
{
    delete[] this->deepks_param.inl_index;
    this->deepks_param.inl_index = new ModuleBase::IntArray[ntype];
    this->deepks_param.inl2l.resize(this->deepks_param.inlmax, 0);

    int inl = 0;
    int alpha = 0;
    for (int it = 0; it < ntype; it++)
    {
        this->deepks_param.inl_index[it].create(na[it], this->deepks_param.lmaxd + 1, this->deepks_param.nmaxd);

        //ofs << " Type " << it + 1 << " number_of_atoms " << na[it] << std::endl;

        for (int ia = 0; ia < na[it]; ia++)
        {
            // alpha
            for (int l = 0; l < this->deepks_param.lmaxd + 1; l++)
            {
                for (int n = 0; n < orb.Alpha[0].getNchi(l); n++)
                {
                    this->deepks_param.inl_index[it](ia, l, n) = inl;
                    this->deepks_param.inl2l[inl] = l;
                    inl++;
                }
            }
        } // end ia
    }     // end it
    assert(Total_nchi == inl);
    ofs << " Descriptors per atom " << this->deepks_param.des_per_atom << std::endl;
    ofs << " Total Descriptors " << this->deepks_param.n_descriptor << std::endl;
    return;
}

template <typename T>
void LCAO_Deepks<T>::allocate_V_delta(const int nat, const int nks)
{
    ModuleBase::TITLE("LCAO_Deepks", "allocate_V_delta");
    ModuleBase::timer::start("LCAO_Deepks", "allocate_V_delta");

    // initialize the H matrix V_delta
    V_delta.resize(nks);
    for (int ik = 0; ik < nks; ik++)
    {
        this->V_delta[ik].resize(pv->para_2d().size());
        ModuleBase::GlobalFunc::ZEROS(this->V_delta[ik].data(), pv->para_2d().size());
    }

    // init gedm**
    int pdm_size = 0;
    if (!PARAM.inp.deepks_equiv)
    {
        pdm_size = (this->deepks_param.lmaxd * 2 + 1) * (this->deepks_param.lmaxd * 2 + 1);
    }
    else
    {
        pdm_size = this->deepks_param.des_per_atom;
    }

    this->gedm = new double*[this->deepks_param.inlmax];
    for (int inl = 0; inl < this->deepks_param.inlmax; inl++)
    {
        this->gedm[inl] = new double[pdm_size];
        ModuleBase::GlobalFunc::ZEROS(this->gedm[inl], pdm_size);
    }

    if (PARAM.inp.nspin == 2 && !PARAM.inp.deepks_equiv) // magnetization-channel gedm
    {
        this->gedm_mag = new double*[this->deepks_param.inlmax];
        for (int inl = 0; inl < this->deepks_param.inlmax; inl++)
        {
            this->gedm_mag[inl] = new double[pdm_size];
            ModuleBase::GlobalFunc::ZEROS(this->gedm_mag[inl], pdm_size);
        }
    }

    ModuleBase::timer::end("LCAO_Deepks", "allocate_V_delta");
    return;
}

template <typename T>
void LCAO_Deepks<T>::init_dmr(const UnitCell& ucell,
                              const LCAO_Orbitals& orb,
                              const Parallel_Orbitals& pv,
                              const Grid_Driver& GridD)
{
    this->dm_r = new hamilt::HContainer<double>(&pv);
    DeePKS_domain::iterate_ad2(ucell,
                               GridD,
                               orb,
                               false, // no trace_alpha
                               [&](const int iat,
                                   const ModuleBase::Vector3<double>& tau0,
                                   const int ibt1,
                                   const ModuleBase::Vector3<double>& tau1,
                                   const int start1,
                                   const int nw1_tot,
                                   ModuleBase::Vector3<int> dR1,
                                   const int ibt2,
                                   const ModuleBase::Vector3<double>& tau2,
                                   const int start2,
                                   const int nw2_tot,
                                   ModuleBase::Vector3<int> dR2) {
                                   std::vector<int> row_indexes = pv.get_indexes_row(ibt1);
                                   std::vector<int> col_indexes = pv.get_indexes_col(ibt2);
                                   if (row_indexes.size() * col_indexes.size() == 0)
                                   {
                                       return; // to next loop
                                   }

                                   int dRx = 0;
                                   int dRy = 0;
                                   int dRz = 0;
                                   if (std::is_same<T, std::complex<double>>::value)
                                   {
                                       dRx = (dR1 - dR2).x;
                                       dRy = (dR1 - dR2).y;
                                       dRz = (dR1 - dR2).z;
                                   }
                                   hamilt::AtomPair<double> dm_pair(ibt1, ibt2, dRx, dRy, dRz, &pv);
                                   this->dm_r->insert_pair(dm_pair);
                               });
    this->dm_r->allocate(nullptr, true);

    if (PARAM.inp.nspin == 2 && !PARAM.inp.deepks_equiv) // magnetization-channel real-space DM
    {
        this->dm_r_mag = new hamilt::HContainer<double>(*this->dm_r);
    }
}

template <typename T>
void LCAO_Deepks<T>::dpks_cal_e_delta_band(const std::vector<std::vector<T>>& dm, const int nks)
{
    DeePKS_domain::cal_e_delta_band(dm, this->V_delta, nks, PARAM.inp.nspin, this->pv, this->e_delta_band);
}

template class LCAO_Deepks<double>;
template class LCAO_Deepks<std::complex<double>>;

#endif
