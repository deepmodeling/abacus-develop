#include "deepks_test.h"
#include "source_hamilt/hs_matrix_k.h"
#include "source_io/module_parameter/parameter.h"
#include "source_lcao/module_deepks/deepks_basic.h"
#include "source_lcao/module_deepks/deepks_descriptor.h"
#include "source_lcao/module_deepks/deepks_fpre.h"
#include "source_lcao/module_deepks/deepks_pdm.h"
#include "source_lcao/module_deepks/deepks_phialpha.h"
#include "source_lcao/module_deepks/deepks_spre.h"
#include "source_lcao/module_operator_lcao/deepks_lcao.h"

#include <cerrno>
#include <complex>
#include <cstdlib>
#include <gtest/gtest.h>
#include <string>

namespace
{
bool parse_double_token(const std::string &token, double *value)
{
    char *end = nullptr;
    errno = 0;
    const double parsed = std::strtod(token.c_str(), &end);
    if (end == token.c_str() || *end != '\0' || errno == ERANGE)
    {
        return false;
    }
    *value = parsed;
    return true;
}

bool parse_complex_token(const std::string &token, double *real, double *imag)
{
    if (token.size() < 5 || token[0] != '(' || token[token.size() - 1] != ')')
    {
        return false;
    }

    const std::string value = token.substr(1, token.size() - 2);
    const std::string::size_type comma = value.find(',');
    if (comma == std::string::npos || comma == 0 || comma == value.size() - 1)
    {
        return false;
    }

    return parse_double_token(value.substr(0, comma), real) && parse_double_token(value.substr(comma + 1), imag);
}
} // namespace

namespace Test_Deepks
{
Grid_Driver GridD(false, false);
}

template <typename T>
test_deepks<T>::test_deepks()
{
}

template <typename T>
test_deepks<T>::~test_deepks()
{
    delete this->p_elec_DM;
}

template <typename T>
void test_deepks<T>::assert_file_matches_reference(const std::string &actual_file, const std::string &reference_file)
{
    SCOPED_TRACE("Comparing " + actual_file + " with " + reference_file);
    std::ifstream actual(actual_file.c_str());
    std::ifstream reference(reference_file.c_str());
    const double test_thr = 1e-8;

    ASSERT_TRUE(actual.is_open()) << "Cannot open actual file " << actual_file;
    ASSERT_TRUE(reference.is_open()) << "Cannot open reference file " << reference_file;

    std::string actual_word;
    std::string reference_word;
    int entry = 0;
    while (actual >> actual_word)
    {
        ASSERT_TRUE(reference >> reference_word)
            << reference_file << " has fewer entries than " << actual_file << " at entry " << entry;

        double actual_num = 0.0;
        double reference_num = 0.0;
        const bool actual_is_number = parse_double_token(actual_word, &actual_num);
        const bool reference_is_number = parse_double_token(reference_word, &reference_num);
        double actual_real = 0.0;
        double actual_imag = 0.0;
        double reference_real = 0.0;
        double reference_imag = 0.0;
        const bool actual_is_complex = parse_complex_token(actual_word, &actual_real, &actual_imag);
        const bool reference_is_complex = parse_complex_token(reference_word, &reference_real, &reference_imag);

        if (actual_is_number || reference_is_number)
        {
            ASSERT_TRUE(actual_is_number) << "Cannot parse actual numeric entry " << entry << ": " << actual_word;
            ASSERT_TRUE(reference_is_number)
                << "Cannot parse reference numeric entry " << entry << ": " << reference_word;
            EXPECT_NEAR(actual_num, reference_num, test_thr) << "numeric mismatch at entry " << entry;
        }
        else if (actual_is_complex || reference_is_complex)
        {
            ASSERT_TRUE(actual_is_complex) << "Cannot parse actual complex entry " << entry << ": " << actual_word;
            ASSERT_TRUE(reference_is_complex)
                << "Cannot parse reference complex entry " << entry << ": " << reference_word;
            EXPECT_NEAR(actual_real, reference_real, test_thr) << "complex real mismatch at entry " << entry;
            EXPECT_NEAR(actual_imag, reference_imag, test_thr) << "complex imag mismatch at entry " << entry;
        }
        else
        {
            EXPECT_EQ(actual_word, reference_word) << "text mismatch at entry " << entry;
        }
        ++entry;
    }
    EXPECT_FALSE(reference >> reference_word)
        << reference_file << " has more entries than " << actual_file << " starting with " << reference_word;
}

template <typename T>
void test_deepks<T>::read_dm(const int nks)
{
    dm.resize(nks);
    std::stringstream ss;
    for (int ik = 0; ik < nks; ik++)
    {
        ss.str("");
        if (nks == 1)
        {
            ss << "dm";
        }
        else
        {
            ss << "dm_" << ik;
        }
        std::ifstream ifs(ss.str().c_str());
        ASSERT_TRUE(ifs.is_open()) << "Cannot open density matrix file " << ss.str();
        dm[ik].create(this->nlocal, this->nlocal);

        for (int mu = 0; mu < this->nlocal; mu++)
        {
            for (int nu = 0; nu < this->nlocal; nu++)
            {
                T c;
                ASSERT_TRUE(ifs >> c) << "Failed to read " << ss.str() << " at (" << mu << ", " << nu << ")";
                // The stored fixtures predate P(k) = C W C^H. Convert their
                // transposed AO indices once, before any DeePKS contraction.
                dm[ik](nu, mu) = c;
            }
        }
    }
}

template <typename T>
void test_deepks<T>::set_dm_new()
{
    dm_new.resize(dm.size());
    for (int i = 0; i < dm.size(); i++)
    {
        dm_new[i].resize(dm[i].nr * dm[i].nc);
        dm_new[i].assign(dm[i].c, dm[i].c + dm[i].nr * dm[i].nc);
    }
}

template <typename T>
void test_deepks<T>::set_p_elec_DM()
{
    int nk = 1;
    if (this->gamma_only_local)
    {
        nk = this->nspin;
        this->p_elec_DM = new module_dm::DensityMatrix<T, double>(&ParaO, this->nspin);
    }
    else
    {
        nk = kv.get_nkstot();
        this->p_elec_DM =
            new module_dm::DensityMatrix<T, double>(&ParaO, this->nspin, kv.kvec_d, kv.get_nkstot() / this->nspin);
    }
    p_elec_DM->init_dmr(&Test_Deepks::GridD, &ucell);

    for (int ik = 0; ik < nk; ik++)
    {
        p_elec_DM->set_dmk_ptr(ik, dm_new[ik].data());
    }
    p_elec_DM->cal_dmr(-1);
}

template <typename T>
void test_deepks<T>::prepare_phialpha()
{
    std::vector<int> na;
    na.resize(ucell.ntype);
    for (int it = 0; it < ucell.ntype; it++)
    {
        na[it] = ucell.atoms[it].na;
    }
    this->ld.init(ORB, ucell.nat, ucell.ntype, kv.get_nkstot(), ParaO, na, GlobalV::ofs_running);

    DeePKS_domain::allocate_phialpha(this->cal_force, ucell, ORB, Test_Deepks::GridD, &ParaO, this->ld.phialpha);
    DeePKS_domain::build_phialpha(
        this->cal_force, ucell, ORB, Test_Deepks::GridD, &ParaO, overlap_orb_alpha_, this->ld.phialpha);
}

template <typename T>
void test_deepks<T>::prepare_pdm()
{
    this->read_dm(kv.get_nkstot());
    if (testing::Test::HasFatalFailure())
    {
        return;
    }
    this->set_dm_new();
    this->set_p_elec_DM();
    this->ld.init_dmr(ucell, ORB, ParaO, Test_Deepks::GridD);
    DeePKS_domain::update_dmr(
        kv.kvec_d, p_elec_DM->get_dmk_vec(), ucell, ORB, ParaO, Test_Deepks::GridD, this->ld.dm_r);
    DeePKS_domain::cal_pdm<T>(
        this->ld.init_pdm, this->ld.deepks_param, kv.kvec_d, this->ld.dm_r, this->ld.phialpha, ucell, ORB,
        Test_Deepks::GridD, ParaO, this->ld.pdm);
    // Descriptor derivatives require differentiable PDM inputs.
    for (torch::Tensor &block : this->ld.pdm)
    {
        block.requires_grad_(true);
    }
}

template <typename T>
void test_deepks<T>::prepare_descriptor(std::vector<torch::Tensor> &descriptor)
{
    DeePKS_domain::cal_descriptor(ucell.nat, this->ld.deepks_param, this->ld.pdm, descriptor);
}

template <typename T>
void test_deepks<T>::prepare_gdmx(torch::Tensor &gdmx)
{
    DeePKS_domain::cal_gdmx<T>(
        kv.get_nkstot(), this->ld.deepks_param, kv.kvec_d, this->ld.phialpha, this->ld.dm_r, ucell, ORB, ParaO,
        Test_Deepks::GridD, gdmx);
}

template <typename T>
void test_deepks<T>::prepare_gdmepsl(torch::Tensor &gdmepsl)
{
    DeePKS_domain::cal_gdmepsl<T>(
        kv.get_nkstot(), this->ld.deepks_param, kv.kvec_d, this->ld.phialpha, this->ld.dm_r, ucell, ORB, ParaO,
        Test_Deepks::GridD, gdmepsl);
}

template <typename T>
void test_deepks<T>::prepare_edelta(std::vector<torch::Tensor> &descriptor)
{
    DeePKS_domain::load_model("model.ptg", ld.model_deepks);
    ld.allocate_V_delta(ucell.nat, kv.get_nkstot());
    if (PARAM.inp.deepks_equiv)
    {
        DeePKS_domain::cal_edelta_gedm_equiv(
            ucell.nat, this->ld.deepks_param, descriptor, this->ld.model_deepks, this->ld.gedm, this->ld.E_delta, 0);
    }
    else
    {
        DeePKS_domain::cal_edelta_gedm(
            ucell.nat, this->ld.deepks_param, this->ld.model_deepks, this->ld.E_delta, descriptor, this->ld.pdm,
            this->ld.gedm);
    }
}

template <typename T>
void test_deepks<T>::cal_V_delta()
{
    hamilt::HS_Matrix_K<T> hsk(&ParaO);
    hamilt::HContainer<double> hR(ucell, &ParaO);
    hamilt::DeePKS<hamilt::OperatorLCAO<T, double>> op_deepks(
        &hsk, kv.kvec_d, &hR, &ucell, &Test_Deepks::GridD, &overlap_orb_alpha_, &ORB, kv.get_nkstot(), p_elec_DM,
        &this->ld);
    for (int ik = 0; ik < kv.get_nkstot(); ++ik)
    {
        op_deepks.init(ik);
    }
}

template class test_deepks<double>;
template class test_deepks<std::complex<double>>;
