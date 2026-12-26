#ifdef __MLALGO

#include "deepks_spre.h"

#include "source_base/timer.h"
#include "source_base/tool_title.h"

#include <cassert>

// calculates stress of descriptors from gradient of projected density matrices
// gv_epsl:d(d)/d\epsilon_{\alpha\beta}, [6][natom][des_per_atom]
void DeePKS_domain::cal_gvepsl(const int nat,
                               const DeePKS_Param& deepks_param,
                               const std::vector<torch::Tensor>& gevdm,
                               const torch::Tensor& gdmepsl,
                               torch::Tensor& gvepsl,
                               const int rank)
{
    ModuleBase::TITLE("DeePKS_domain", "cal_gvepsl");
    ModuleBase::timer::start("DeePKS_domain", "cal_gvepsl");
    // dD/d\epsilon_{\alpha\beta}, tensor vector form of gdmepsl
    std::vector<torch::Tensor> gdmepsl_vector;
    if (rank == 0)
    {
        // make gdmepsl as tensor
        int nlmax = deepks_param.inlmax / nat;
        for (int nl = 0; nl < nlmax; ++nl)
        {
            int nm = 2 * deepks_param.inl2l[nl] + 1;
            torch::Tensor gdmepsl_sliced
                = gdmepsl.slice(1, nl, deepks_param.inlmax, nlmax).slice(2, 0, nm, 1).slice(3, 0, nm, 1);
            gdmepsl_vector.push_back(gdmepsl_sliced);
        }
        assert(gdmepsl_vector.size() == nlmax);

        // einsum for each inl:
        // gdmepsl_vector : b:npol * a:inl(projector) * m:nm * n:nm
        // gevdm : a:inl * v:nm (descriptor) * m:nm (pdm, dim1) * n:nm
        // (pdm, dim2) gvepsl_vector : b:npol * a:inl(projector) *
        // m:nm(descriptor)
        std::vector<torch::Tensor> gvepsl_vector;
        for (int nl = 0; nl < nlmax; ++nl)
        {
            gvepsl_vector.push_back(at::einsum("bamn, avmn->bav", {gdmepsl_vector[nl], gevdm[nl]}));
        }

        // cat nv-> \sum_nl(nv) = \sum_nl(nm_nl)=des_per_atom
        // concatenate index a(inl) and m(nm)
        gvepsl = torch::cat(gvepsl_vector, -1);
        assert(gvepsl.size(0) == 6);
        assert(gvepsl.size(1) == nat);
        assert(gvepsl.size(2) == deepks_param.des_per_atom);
    }

    ModuleBase::timer::end("DeePKS_domain", "cal_gvepsl");
    return;
}

// For deepks_grad: generate the stress metric A^T A with A = flat(gvepsl).
void DeePKS_domain::cal_gvepsl_square(const torch::Tensor &gvepsl, torch::Tensor &gvepsl_square)
{
    ModuleBase::TITLE("DeePKS_domain", "cal_gvepsl_square");
    ModuleBase::timer::start("DeePKS_domain", "cal_gvepsl_square");

    if (gvepsl.defined())
    {
        const int64_t nrows = gvepsl.size(0);
        const torch::Tensor values = gvepsl.to(torch::kFloat64);
        const torch::Tensor flat = values.reshape({nrows, values.numel() / nrows});
        gvepsl_square = flat.t().mm(flat);
    }

    ModuleBase::timer::end("DeePKS_domain", "cal_gvepsl_square");
}

#endif
