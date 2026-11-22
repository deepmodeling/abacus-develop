#ifdef __MPI
#include "cvcx.h"
#include "source_base/module_external/ddla_linalg.h"
#include "source_base/tool_title.h"
#include "source_lcao/module_lr/utils/lr_util.h"
#include "source_lcao/module_lr/utils/lr_util_print.h"
namespace LR
{
    template <>
    void CVCX_occ_pblas(
        const ModuleBase::DdlaContext* ddla,
        const std::vector<container::Tensor>& V_istate,
        const Parallel_Blkcyclic& pmat,
        const psi::Psi<double, base_device::DEVICE_CPU>& c,
        const Parallel_Blkcyclic& pc,
        const double* const X_istate,
        const Parallel_Blkcyclic& px,
        const int& naos,
        const int& nocc,
        const int& nvirt,
        double* const AX_istate,
        const bool add_on,
        const double factor)
    {
        ModuleBase::TITLE("hamilt_lrtd", "CVCX_occ_pblas");
        assert(pmat.comm() == pc.comm());
        assert(pmat.comm() == px.comm());
        assert(pmat.ictxt() == pc.ictxt());
        assert(pmat.ictxt() == px.ictxt());

        // Empty local blocks still participate in every collective PBLAS call.
        double empty_block(0);
        const double* const X_istate_data = X_istate == nullptr ? &empty_block : X_istate;
        double* const AX_istate_data = AX_istate == nullptr ? &empty_block : AX_istate;

        const int nks = c.get_nk();
        assert(V_istate.size() == nks);

        Parallel_Blkcyclic pcv;
        LR_Util::setup_2d_division(pcv, pmat.nb(), nocc, naos, pmat.ictxt());
        Parallel_Blkcyclic pcx;
        LR_Util::setup_2d_division(pcx, pmat.nb(), naos, nvirt, pmat.ictxt());
        for (int isk = 0;isk < nks;++isk)
        {
            c.fix_k(isk);
            const int start = isk * px.size();

            const int i1 = 1;
            const int ivirt = nocc + 1;
            const char trans = 'T';
            const char notrans = 'N';  //c is col major
            const double one = 1.0;
            const double zero = 0.0;

            // c^TV[nocc*naos]
            container::Tensor cv(DAT::DT_DOUBLE, DEV::CpuDevice, { pcv.ncloc(), pcv.nrloc() });
            ModuleBase::ddla_linalg::gemm(ddla, trans,
                notrans,
                nocc,
                naos,
                naos,
                one,
                c.get_pointer(),
                i1,
                i1,
                pc.desc(),
                V_istate[isk].data<double>(),
                i1,
                i1,
                pmat.desc(),
                zero,
                cv.data<double>(),
                i1,
                i1,
                pcv.desc());

            // cX^T[naos*nvirt]
            container::Tensor cx(DAT::DT_DOUBLE, DEV::CpuDevice, { pcx.ncloc(), pcx.nrloc() });
            ModuleBase::ddla_linalg::gemm(ddla, notrans,
                trans,
                naos,
                nvirt,
                nocc,
                one,
                c.get_pointer(),
                i1,
                i1,
                pc.desc(),
                X_istate_data + start,
                i1,
                i1,
                px.desc(),
                zero,
                cx.data<double>(),
                i1,
                i1,
                pcx.desc());

            //AX_istate=[cX^T]^T[c^TV]^T (nvirt major)
            const double accumulation_beta_10 = add_on ? one : zero;
            ModuleBase::ddla_linalg::gemm(ddla, trans,
                trans,
                nvirt,
                nocc,
                naos,
                factor,
                cx.data<double>(),
                i1,
                i1,
                pcx.desc(),
                cv.data<double>(),
                i1,
                i1,
                pcv.desc(),
                accumulation_beta_10,
                AX_istate_data + start,
                i1,
                i1,
                px.desc());
        }
    }

    template <>
    void CVCX_occ_pblas(
        const ModuleBase::DdlaContext* ddla,
        const std::vector<container::Tensor>& V_istate,
        const Parallel_Blkcyclic& pmat,
        const psi::Psi<std::complex<double>, base_device::DEVICE_CPU>& c,
        const Parallel_Blkcyclic& pc,
        const std::complex<double>* const X_istate,
        const Parallel_Blkcyclic& px,
        const int& naos,
        const int& nocc,
        const int& nvirt,
        std::complex<double>* const AX_istate,
        const bool add_on,
        const std::complex<double> factor)
    {
        ModuleBase::TITLE("hamilt_lrtd", "CVCX_occ_pblas");
        assert(pmat.comm() == pc.comm());
        assert(pmat.comm() == px.comm());
        assert(pmat.ictxt() == pc.ictxt());
        assert(pmat.ictxt() == px.ictxt());

        // Empty local blocks still participate in every collective PBLAS call.
        std::complex<double> empty_block(0);
        const std::complex<double>* const X_istate_data = X_istate == nullptr ? &empty_block : X_istate;
        std::complex<double>* const AX_istate_data = AX_istate == nullptr ? &empty_block : AX_istate;

        int nks = c.get_nk();
        assert(V_istate.size() == nks);

        Parallel_Blkcyclic pcv;
        LR_Util::setup_2d_division(pcv, pmat.nb(), nocc, naos, pmat.ictxt());
        Parallel_Blkcyclic pcx;
        LR_Util::setup_2d_division(pcx, pmat.nb(), naos, nvirt, pmat.ictxt());
        for (int isk = 0;isk < nks;++isk)
        {
            c.fix_k(isk);
            const int start = isk * px.size();

            const int i1 = 1;
            const int ivirt = nocc + 1;
            const char trans = 'T';
            const char dagger = 'C';
            const char notrans = 'N';  //c is col major
            const std::complex<double> one(1.0, 0.0);
            const std::complex<double> zero(0.0, 0.0);

            // c^TV[nocc*naos]
            container::Tensor cv(DAT::DT_COMPLEX_DOUBLE, DEV::CpuDevice, { pcv.ncloc(), pcv.nrloc() });
            ModuleBase::ddla_linalg::gemm(ddla, dagger,
                notrans,
                nocc,
                naos,
                naos,
                one,
                c.get_pointer(),
                i1,
                i1,
                pc.desc(),
                V_istate[isk].data<std::complex<double>>(),
                i1,
                i1,
                pmat.desc(),
                zero,
                cv.data<std::complex<double>>(),
                i1,
                i1,
                pcv.desc());

            // cX^T[naos*nvirt]
            container::Tensor cx(DAT::DT_COMPLEX_DOUBLE, DEV::CpuDevice, { pcx.ncloc(), pcx.nrloc() });
            ModuleBase::ddla_linalg::gemm(ddla, notrans,
                dagger,
                naos,
                nvirt,
                nocc,
                one,
                c.get_pointer(),
                i1,
                i1,
                pc.desc(),
                X_istate_data + start,
                i1,
                i1,
                px.desc(),
                zero,
                cx.data<std::complex<double>>(),
                i1,
                i1,
                pcx.desc());

            //AX_istate=[cX^T]^T[c^TV]^T (nvirt major)
            const std::complex<double> accumulation_beta_7 = add_on ? one : zero;
            ModuleBase::ddla_linalg::gemm(ddla, trans,
                trans,
                nvirt,
                nocc,
                naos,
                factor,
                cx.data<std::complex<double>>(),
                i1,
                i1,
                pcx.desc(),
                cv.data<std::complex<double>>(),
                i1,
                i1,
                pcv.desc(),
                accumulation_beta_7,
                AX_istate_data + start,
                i1,
                i1,
                px.desc());
        }
    }

    template <>
    void CVCX_virt_pblas(
        const ModuleBase::DdlaContext* ddla,
        const std::vector<container::Tensor>& V_istate,
        const Parallel_Blkcyclic& pmat,
        const psi::Psi<double, base_device::DEVICE_CPU>& c,
        const Parallel_Blkcyclic& pc,
        const double* const X_istate,
        const Parallel_Blkcyclic& px,
        const int& naos,
        const int& nocc,
        const int& nvirt,
        double* const AX_istate,
        const bool add_on,
        const double factor)
    {
        ModuleBase::TITLE("hamilt_lrtd", "CVCX_virt_pblas");
        assert(pmat.comm() == pc.comm());
        assert(pmat.comm() == px.comm());
        assert(pmat.ictxt() == pc.ictxt());
        assert(pmat.ictxt() == px.ictxt());

        // Empty local blocks still participate in every collective PBLAS call.
        double empty_block(0);
        const double* const X_istate_data = X_istate == nullptr ? &empty_block : X_istate;
        double* const AX_istate_data = AX_istate == nullptr ? &empty_block : AX_istate;

        const int nks = c.get_nk();
        assert(V_istate.size() == nks);

        Parallel_Blkcyclic pcv;
        LR_Util::setup_2d_division(pcv, pmat.nb(), naos, nvirt, pmat.ictxt());
        Parallel_Blkcyclic pcx;
        LR_Util::setup_2d_division(pcx, pmat.nb(), nocc, naos, pmat.ictxt());
        for (int isk = 0;isk < nks;++isk)
        {
            c.fix_k(isk);
            const int start = isk * px.size();

            const int i1 = 1;
            const int ivirt = nocc + 1;
            const char trans = 'T';
            const char dagger = 'C';
            const char notrans = 'N';  //c is col major
            const double one = 1.0;
            const double zero = 0.0;

            // VC[naos*nvirt]
            container::Tensor cv(DAT::DT_DOUBLE, DEV::CpuDevice, { pcv.ncloc(), pcv.nrloc() });
            ModuleBase::ddla_linalg::gemm(ddla, notrans,
                notrans,
                naos,
                nvirt,
                naos,
                one,
                V_istate[isk].data<double>(),
                i1,
                i1,
                pmat.desc(),
                c.get_pointer(),
                i1,
                ivirt,
                pc.desc(),
                zero,
                cv.data<double>(),
                i1,
                i1,
                pcv.desc());

            // X^TC^T[nocc*naos]
            container::Tensor cx(DAT::DT_DOUBLE, DEV::CpuDevice, { pcx.ncloc(), pcx.nrloc() });
            ModuleBase::ddla_linalg::gemm(ddla, dagger,
                dagger,
                nocc,
                naos,
                nvirt,
                one,
                X_istate_data + start,
                i1,
                i1,
                px.desc(),
                c.get_pointer(),
                i1,
                ivirt,
                pc.desc(),
                zero,
                cx.data<double>(),
                i1,
                i1,
                pcx.desc());

            //AX_istate=[VC]^T[X^TC^T]^T (nvirt major)
            const double accumulation_beta_4 = add_on ? one : zero;
            ModuleBase::ddla_linalg::gemm(ddla, trans,
                trans,
                nvirt,
                nocc,
                naos,
                factor,
                cv.data<double>(),
                i1,
                i1,
                pcv.desc(),
                cx.data<double>(),
                i1,
                i1,
                pcx.desc(),
                accumulation_beta_4,
                AX_istate_data + start,
                i1,
                i1,
                px.desc());
        }
    }

    template <>
    void CVCX_virt_pblas(
        const ModuleBase::DdlaContext* ddla,
        const std::vector<container::Tensor>& V_istate,
        const Parallel_Blkcyclic& pmat,
        const psi::Psi<std::complex<double>, base_device::DEVICE_CPU>& c,
        const Parallel_Blkcyclic& pc,
        const std::complex<double>* const X_istate,
        const Parallel_Blkcyclic& px,
        const int& naos,
        const int& nocc,
        const int& nvirt,
        std::complex<double>* const AX_istate,
        const bool add_on,
        const std::complex<double> factor)
    {
        ModuleBase::TITLE("hamilt_lrtd", "CVCX_virt_pblas");
        assert(pmat.comm() == pc.comm());
        assert(pmat.comm() == px.comm());
        assert(pmat.ictxt() == pc.ictxt());
        assert(pmat.ictxt() == px.ictxt());

        // Empty local blocks still participate in every collective PBLAS call.
        std::complex<double> empty_block(0);
        const std::complex<double>* const X_istate_data = X_istate == nullptr ? &empty_block : X_istate;
        std::complex<double>* const AX_istate_data = AX_istate == nullptr ? &empty_block : AX_istate;

        const int nks = c.get_nk();
        assert(V_istate.size() == nks);

        Parallel_Blkcyclic pcv;
        LR_Util::setup_2d_division(pcv, pmat.nb(), naos, nvirt, pmat.ictxt());
        Parallel_Blkcyclic pcx;
        LR_Util::setup_2d_division(pcx, pmat.nb(), nocc, naos, pmat.ictxt());
        for (int isk = 0;isk < nks;++isk)
        {
            c.fix_k(isk);
            const int start = isk * px.size();

            const int i1 = 1;
            const int ivirt = nocc + 1;
            const char trans = 'T';
            const char dagger = 'C';
            const char notrans = 'N';  //c is col major
            const std::complex<double> one(1.0, 0.0);
            const std::complex<double> zero(0.0, 0.0);

            // VC[naos*nvirt]
            container::Tensor cv(DAT::DT_COMPLEX_DOUBLE, DEV::CpuDevice, { pcv.ncloc(), pcv.nrloc() });
            ModuleBase::ddla_linalg::gemm(ddla, notrans,
                notrans,
                naos,
                nvirt,
                naos,
                one,
                V_istate[isk].data<std::complex<double>>(),
                i1,
                i1,
                pmat.desc(),
                c.get_pointer(),
                i1,
                ivirt,
                pc.desc(),
                zero,
                cv.data<std::complex<double>>(),
                i1,
                i1,
                pcv.desc());

            // X^TC^T[nocc*naos]
            container::Tensor cx(DAT::DT_COMPLEX_DOUBLE, DEV::CpuDevice, { pcx.ncloc(), pcx.nrloc() });
            ModuleBase::ddla_linalg::gemm(ddla, dagger,
                dagger,
                nocc,
                naos,
                nvirt,
                one,
                X_istate_data + start,
                i1,
                i1,
                px.desc(),
                c.get_pointer(),
                i1,
                ivirt,
                pc.desc(),
                zero,
                cx.data<std::complex<double>>(),
                i1,
                i1,
                pcx.desc());

            //AX_istate=[VC]^T[X^TC^T]^T (nvirt major)
            const std::complex<double> accumulation_beta_1 = add_on ? one : zero;
            ModuleBase::ddla_linalg::gemm(ddla, trans,
                trans,
                nvirt,
                nocc,
                naos,
                factor,
                cv.data<std::complex<double>>(),
                i1,
                i1,
                pcv.desc(),
                cx.data<std::complex<double>>(),
                i1,
                i1,
                pcx.desc(),
                accumulation_beta_1,
                AX_istate_data + start,
                i1,
                i1,
                px.desc());
        }
    }
}
#endif