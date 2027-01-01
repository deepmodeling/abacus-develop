#include "source_cell/qlist.h"

#include "source_base/constants.h"
#include "source_base/vector3.h"
#include "source_cell/atom_spec.h"
#include "source_cell/unitcell.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <gtest/gtest.h>
#include <iostream>
#include <sstream>
#include <string>
#include <unistd.h>
#include <vector>

namespace
{
const int first_q = 0;
const int first_irrep = 0;

class QListTest : public testing::Test
{
  protected:
    Atom carbon;
    UnitCell ucell;
    ModuleCell::QList qlist;
    std::string log_path;
    std::string qfile_path;
    std::ofstream running_log;

    void SetUp() override
    {
        log_path = testing::TempDir() + "/qlist-log-XXXXXX";
        char *log_name = &log_path[0];
        const int log_fd = mkstemp(log_name);
        ASSERT_GE(log_fd, 0);
        close(log_fd);
        running_log.open(log_path);
        ASSERT_TRUE(running_log.good());
        running_log << "Created QList test log " << log_path << std::endl;
        qfile_path = log_path + ".qpt";
    }

    void TearDown() override
    {
        running_log.close();
        const char *qfile_name = qfile_path.c_str();
        const char *log_name = log_path.c_str();
        std::remove(qfile_name);
        std::remove(log_name);
    }

    void cubic_mesh(const int n_axis, const bool use_irreps)
    {
        // One carbon atom at the origin of the unit cube.
        ucell.lat0 = ModuleBase::ANGSTROM_AU;
        ucell.a1 = {1, 0, 0};
        ucell.a2 = {0, 1, 0};
        ucell.a3 = {0, 0, 1};
        ucell.nat = 1;
        ucell.ntype = 1;
        carbon.label = "C";
        carbon.na = ucell.nat;
        carbon.tau.resize(carbon.na);
        carbon.taud.resize(carbon.na);
        ucell.atoms = &carbon;
        ucell.set_iat2itia();

        const int cal_symm_repr[2] = {0, 6};
        const int nspin = 1;
        const double symmetry_prec = 1e-6;
        ucell.symm.analy_sys(
            ucell.lat, ucell.atoms, ucell.nat, ucell.ntype, ucell.iat2it, ucell.iat2ia, ucell.itia2iat, running_log,
            symmetry_prec, nspin, "scf", cal_symm_repr);
        const std::vector<int> q_grid = {n_axis, n_axis, n_axis};
        qlist.generate_mesh(ucell, ucell.symm, q_grid, use_irreps);
    }

    void write_qfile(const std::string &q_text)
    {
        std::ofstream q_file(qfile_path);
        q_file << q_text;
        q_file.close();
        ASSERT_TRUE(q_file.good());
        running_log << "Wrote test QFILE " << qfile_path << std::endl;
    }

    void read_qfile(const std::string &q_text)
    {
        ASSERT_NO_FATAL_FAILURE(write_qfile(q_text));
        qlist.read_from_file(qfile_path, ucell);
    }

    void check_weights() const
    {
        const double weight_tol = 1e-10;
        double weight_sum = 0.0;
        for (const double weight : qlist.wk)
        {
            weight_sum += weight;
        }
        EXPECT_NEAR(weight_sum, 1.0, weight_tol);
    }

    // With unit lattice vectors the two tables must agree exactly, even for tiny components.
    void check_cubic(const std::vector<ModuleBase::Vector3<double>> &q_ref, const double weight) const
    {
        const int nq = static_cast<int>(q_ref.size());
        ASSERT_EQ(qlist.get_nq(), nq);
        EXPECT_EQ(qlist.nkstot_nospin, nq);
        EXPECT_EQ(qlist.nks, nq);
        EXPECT_TRUE(qlist.kd_done);
        EXPECT_TRUE(qlist.kc_done);
        ASSERT_EQ(qlist.kvec_d.size(), q_ref.size());
        ASSERT_EQ(qlist.kvec_c.size(), q_ref.size());
        ASSERT_EQ(qlist.wk.size(), q_ref.size());
        for (int iq = 0; iq < nq; ++iq)
        {
            SCOPED_TRACE(iq);
            EXPECT_EQ(qlist.get_q(iq), q_ref[iq]);
            EXPECT_EQ(qlist.kvec_c[iq], q_ref[iq]);
            EXPECT_DOUBLE_EQ(qlist.wk[iq], weight);
            EXPECT_EQ(qlist.get_nirr(iq), 1);
        }
    }
};

TEST_F(QListTest, GenerateMeshFullSymmetry)
{
    const int n_axis = 8;
    const bool use_irreps = true;
    cubic_mesh(n_axis, use_irreps);
    EXPECT_EQ(qlist.nkstot_nospin, 512);
    ASSERT_EQ(qlist.get_nq(), 35);
    EXPECT_EQ(qlist.get_nq(), qlist.nkstot);
    EXPECT_TRUE(qlist.is_mp);
    check_weights();
    for (int iq = 0; iq < qlist.get_nq(); ++iq)
    {
        for (int jq = iq + 1; jq < qlist.get_nq(); ++jq)
        {
            EXPECT_NE(qlist.get_q(iq), qlist.get_q(jq));
        }
    }
}

TEST_F(QListTest, GenerateMeshSmallGrid)
{
    const int n_axis = 2;
    const bool use_irreps = true;
    cubic_mesh(n_axis, use_irreps);
    // Cubic symmetry reduces the eight points to Gamma, X, M and R.
    EXPECT_EQ(qlist.nkstot_nospin, 8);
    ASSERT_EQ(qlist.get_nq(), 4);
    const ModuleBase::Vector3<double> gamma;
    EXPECT_EQ(qlist.get_q(first_q), gamma);
}

TEST_F(QListTest, GammaOnlyGrid)
{
    const int n_axis = 1;
    const bool use_irreps = true;
    cubic_mesh(n_axis, use_irreps);
    const double weight = 1.0;
    check_cubic({{0, 0, 0}}, weight);
}

TEST_F(QListTest, IrrepPlaceholder)
{
    const int n_axis = 2;
    const bool use_irreps = true;
    cubic_mesh(n_axis, use_irreps);
    const int nq = qlist.get_nq();
    ASSERT_EQ(nq, 4);
    for (int iq = 0; iq < nq; ++iq)
    {
        EXPECT_EQ(qlist.get_nirr(iq), 1);
        EXPECT_TRUE(qlist.get_irrep_modes(iq, first_irrep).empty());
    }
    const int invalid_q = -1;
    const int invalid_irrep = 5;
    EXPECT_TRUE(qlist.get_irrep_modes(invalid_q, first_irrep).empty());
    EXPECT_TRUE(qlist.get_irrep_modes(nq, first_irrep).empty());
    EXPECT_TRUE(qlist.get_irrep_modes(first_q, invalid_irrep).empty());
}

TEST_F(QListTest, CartesianCoordinatesComputed)
{
    const int n_axis = 2;
    const bool use_irreps = true;
    cubic_mesh(n_axis, use_irreps);
    ASSERT_EQ(qlist.get_nq(), 4);
    EXPECT_TRUE(qlist.kc_done);
    EXPECT_EQ(qlist.kvec_c, qlist.kvec_d);
    const ModuleBase::Vector3<double> gamma;
    ASSERT_EQ(qlist.kvec_c.size(), 4u);
    EXPECT_EQ(qlist.kvec_c.front(), gamma);
}

TEST_F(QListTest, UseIrrepsSwitch)
{
    const int n_axis = 2;
    const bool use_irreps = false;
    cubic_mesh(n_axis, use_irreps);
    EXPECT_EQ(qlist.get_nq(), 4);
    EXPECT_EQ(qlist.get_nirr(first_q), 0);
    EXPECT_TRUE(qlist.get_irrep_modes(first_q, first_irrep).empty());
}

TEST_F(QListTest, PrintQlists)
{
    const int n_axis = 1;
    const bool use_irreps = false;
    cubic_mesh(n_axis, use_irreps);
    std::ofstream q_output(qfile_path);
    qlist.print_qlists(q_output);
    q_output.close();
    ASSERT_TRUE(q_output.good());
    running_log << "Wrote q-point tables to " << qfile_path << std::endl;

    std::ifstream q_tables(qfile_path);
    ASSERT_TRUE(q_tables.good());
    std::cout << "Reading q-point tables from " << qfile_path << std::endl;
    running_log << "Reading q-point tables from " << qfile_path << std::endl;
    std::ostringstream tables;
    tables << q_tables.rdbuf();
    const std::string table_text = tables.str();
    EXPECT_NE(table_text.find("Q-POINTS CARTESIAN COORDINATES"), std::string::npos);
    EXPECT_NE(table_text.find("Q-POINTS DIRECT COORDINATES"), std::string::npos);
}

TEST_F(QListTest, ReadFromFileDirect)
{
    read_qfile("Q_POINTS\n2\nDirect\n0 0 0 1\n0.5 0 0 1\n");
    const double weight = 0.5;
    check_cubic({{0, 0, 0}, {0.5, 0, 0}}, weight);
    check_weights();
}

TEST_F(QListTest, ReadFromFileCartesian)
{
    read_qfile("Q_POINTS\n2\nCartesian\n0 0 0 1\n0.5 0 0 1\n");
    const double weight = 0.5;
    check_cubic({{0, 0, 0}, {0.5, 0, 0}}, weight);
    check_weights();
}

TEST_F(QListTest, ReadFromFileLinePath)
{
    read_qfile("Q_POINTS\n2\nLine_Direct\n0 0 0 4\n0.5 0 0 1\n");
    const double weight = 1.0;
    check_cubic({{0, 0, 0}, {0.125, 0, 0}, {0.25, 0, 0}, {0.375, 0, 0}, {0.5, 0, 0}}, weight);
}

TEST_F(QListTest, ReadFromFileLineCartesian)
{
    read_qfile("Q_POINTS\n2\nLine_Cartesian\n0 0 0 4\n0.5 0 0 1\n");
    const double weight = 1.0;
    check_cubic({{0, 0, 0}, {0.125, 0, 0}, {0.25, 0, 0}, {0.375, 0, 0}, {0.5, 0, 0}}, weight);
}

TEST_F(QListTest, ReadFromFileMonkhorstPack)
{
    read_qfile("Q_POINTS\n0\nGamma\n2 2 2 0 0 0\n");
    EXPECT_TRUE(qlist.is_mp);
    const double weight = 0.125;
    const std::vector<ModuleBase::Vector3<double>> q_ref = {
        {0, 0, 0}, {0.5, 0, 0}, {0, 0.5, 0}, {0.5, 0.5, 0}, {0, 0, 0.5}, {0.5, 0, 0.5}, {0, 0.5, 0.5}, {0.5, 0.5, 0.5}};
    check_cubic(q_ref, weight);
    check_weights();
}

TEST_F(QListTest, ReadFromFileNegativeNkstot)
{
    read_qfile("Q_POINTS\n-3\nDirect\n0 0 0 1\n");
    EXPECT_EQ(qlist.get_nq(), 0);
}

TEST_F(QListTest, ReadFromFileLineRejectsZeroCount)
{
    ASSERT_NO_FATAL_FAILURE(write_qfile("Q_POINTS\n2\nLine_Direct\n0 0 0 0\n0.5 0 0 1\n"));
    const int exit_failure = 1;
    EXPECT_EXIT(qlist.read_from_file(qfile_path, ucell), testing::ExitedWithCode(exit_failure), "");
}

TEST_F(QListTest, ReadFromFileMissing)
{
    qlist.read_from_file(qfile_path, ucell);
    EXPECT_EQ(qlist.get_nq(), 0);
    const ModuleBase::Vector3<double> zero_q;
    EXPECT_EQ(qlist.get_q(first_q), zero_q);
}

TEST_F(QListTest, ReadFromFileBadHeader)
{
    read_qfile("not a q-points file\n");
    EXPECT_EQ(qlist.get_nq(), 0);
}
} // namespace
