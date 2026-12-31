#include "gtest/gtest.h"

#include <cstdio>
#include <fstream>
#include <string>

#include "source_cell/atom_pseudo.h"
#include "source_cell/read_pp.h"

class ReadPPUpf201SoTest : public ::testing::Test
{
  protected:
    Pseudopot_upf reader;
    Atom_pseudo pp;
    std::string fixture_path;

    void TearDown() override
    {
        if (!fixture_path.empty())
        {
            std::remove(fixture_path.c_str());
        }
    }

    std::string write_fixture(const std::string& name, const std::string& content)
    {
        fixture_path = testing::TempDir() + name;
        std::ofstream ofs(fixture_path);
        ofs << content;
        ofs.close();
        return fixture_path;
    }

    void prepare_pp(const int nchi, const int nbeta)
    {
        pp.nchi = nchi;
        pp.nbeta = nbeta;
        pp.els.assign(nchi, "");
        pp.lchi.assign(nchi, -1);
        pp.oc.assign(nchi, -1.0);
        pp.lll.assign(nbeta, -1);
    }

    void read_nonlocal(std::ifstream& ifs)
    {
        reader.read_pseudo_upf201_nonlocal(ifs, pp);
    }

    void call_read_pseudo_upf201_so(std::ifstream& ifs, Atom_pseudo& out_pp)
    {
        reader.read_pseudo_upf201_so(ifs, out_pp);
    }

    void call_getnameval(std::ifstream& ifs, int& n, std::string* names, std::string* vals, bool& is_self_closing)
    {
        reader.getnameval(ifs, n, names, vals, is_self_closing);
    }
};

TEST_F(ReadPPUpf201SoTest, SelfClosingRelbetaBeforeRelwfc)
{
    // Exact PseudoDojo / ONCVPSP UPF 2.0.1 layout: PP_RELBETA precedes PP_RELWFC and tags are self-closing.
    const std::string fn = write_fixture(
        "upf201_so_self_closing.upf",
        "<PP_SPIN_ORB>\n"
        "  <PP_RELBETA.1 index=\"1\" lll=\"0\" jjj=\"0.5\"/>\n"
        "  <PP_RELBETA.2 index=\"2\" lll=\"1\" jjj=\"1.5\" />\n"
        "  <PP_RELWFC.1 index=\"1\" els=\"2S\" nn=\"1\" lchi=\"0\" jchi=\"0.5\" oc=\"2.0\"/>\n"
        "  <PP_RELWFC.2 index=\"2\" els=\"2P\" nn=\"2\" lchi=\"1\" jchi=\"1.5\" oc=\"1.0\" />\n"
        "</PP_SPIN_ORB>\n"
        "AFTER_SPIN_ORB\n");
    prepare_pp(2, 2);

    std::ifstream ifs(fn);
    ASSERT_TRUE(ifs.is_open());
    call_read_pseudo_upf201_so(ifs, pp);

    std::string sentinel;
    ifs >> sentinel;
    EXPECT_EQ(sentinel, "AFTER_SPIN_ORB");

    EXPECT_EQ(pp.els[0], "2S");
    EXPECT_EQ(pp.nn[0], 1);
    EXPECT_EQ(pp.lchi[0], 0);
    EXPECT_DOUBLE_EQ(pp.jchi[0], 0.5);
    EXPECT_DOUBLE_EQ(pp.oc[0], 2.0);
    EXPECT_EQ(pp.els[1], "2P");
    EXPECT_EQ(pp.nn[1], 2);
    EXPECT_EQ(pp.lchi[1], 1);
    EXPECT_DOUBLE_EQ(pp.jchi[1], 1.5);
    EXPECT_DOUBLE_EQ(pp.oc[1], 1.0);
    EXPECT_EQ(pp.lll[0], 0);
    EXPECT_DOUBLE_EQ(pp.jjj[0], 0.5);
    EXPECT_EQ(pp.lll[1], 1);
    EXPECT_DOUBLE_EQ(pp.jjj[1], 1.5);
}

TEST_F(ReadPPUpf201SoTest, ExplicitAndMixedClosingWithMultilineAttrs)
{
    const std::string fn = write_fixture(
        "upf201_so_mixed.upf",
        "<PP_SPIN_ORB>\n"
        "<PP_RELWFC.1\n"
        "  index=\"1\" els=\"2S\"\n"
        "  nn=\"1\" lchi=\"0\" jchi=\"0.5\" oc=\"2.0\">\n"
        "</PP_RELWFC.1>\n"
        "<PP_RELWFC.2 index=\"2\" els=\"2P\" nn=\"2\" lchi=\"1\" jchi=\"1.5\" oc=\"1.0\" />\n"
        "<PP_RELBETA.1 index=\"1\" lll=\"0\" jjj=\"0.5\">\n"
        "</PP_RELBETA.1>\n"
        "<PP_RELBETA.2 index=\"2\" lll=\"1\" jjj=\"1.5\"/>\n"
        "</PP_SPIN_ORB>\n"
        "AFTER_MIXED\n");
    prepare_pp(2, 2);

    std::ifstream ifs(fn);
    ASSERT_TRUE(ifs.is_open());
    call_read_pseudo_upf201_so(ifs, pp);

    std::string sentinel;
    ifs >> sentinel;
    EXPECT_EQ(sentinel, "AFTER_MIXED");
    EXPECT_EQ(pp.els[0], "2S");
    EXPECT_EQ(pp.els[1], "2P");
    EXPECT_DOUBLE_EQ(pp.jchi[0], 0.5);
    EXPECT_DOUBLE_EQ(pp.jchi[1], 1.5);
    EXPECT_DOUBLE_EQ(pp.jjj[0], 0.5);
    EXPECT_DOUBLE_EQ(pp.jjj[1], 1.5);
}

TEST_F(ReadPPUpf201SoTest, SingleAttributeSelfClosingPreservesNextToken)
{
    const std::string fn = write_fixture("upf201_single_attr.txt", "index=\"1\"/>\nNEXT_TOKEN\n");
    std::ifstream ifs(fn);
    ASSERT_TRUE(ifs.is_open());
    std::string names[4];
    std::string vals[4];
    int nparam = 0;
    bool is_self_closing = false;
    call_getnameval(ifs, nparam, names, vals, is_self_closing);

    std::string next_tok;
    ifs >> next_tok;
    EXPECT_TRUE(is_self_closing);
    EXPECT_EQ(nparam, 1);
    EXPECT_EQ(names[0], "index");
    EXPECT_EQ(vals[0], "1");
    EXPECT_EQ(next_tok, "NEXT_TOKEN");
}

TEST_F(ReadPPUpf201SoTest, MissingSpinOrbBlockStillAllocatesArrays)
{
    const std::string fn = write_fixture("upf201_no_so_block.upf", "<UPF version=\"2.0.1\">\n</UPF>\n");
    prepare_pp(2, 3);

    std::ifstream ifs(fn);
    ASSERT_TRUE(ifs.is_open());
    call_read_pseudo_upf201_so(ifs, pp);

    EXPECT_EQ(pp.jchi.size(), 2u);
    EXPECT_EQ(pp.nn.size(), 2u);
    EXPECT_EQ(pp.jjj.size(), 3u);
    EXPECT_DOUBLE_EQ(pp.jchi[0], 0.0);
    EXPECT_DOUBLE_EQ(pp.jjj[2], 0.0);
    EXPECT_EQ(pp.nn[1], 0);
}

TEST_F(ReadPPUpf201SoTest, MissingSubElementDoesNotCorruptFollowingEntries)
{
    const std::string fn = write_fixture(
        "upf201_missing_subelem.upf",
        "<PP_SPIN_ORB>\n"
        "  <PP_RELWFC.1 index=\"1\" els=\"2S\" nn=\"1\" lchi=\"0\" jchi=\"0.5\" oc=\"2.0\"/>\n"
        "  <PP_RELBETA.1 index=\"1\" lll=\"0\" jjj=\"0.5\"/>\n"
        "</PP_SPIN_ORB>\n"
        "AFTER_PARTIAL\n");
    prepare_pp(2, 1);

    std::ifstream ifs(fn);
    ASSERT_TRUE(ifs.is_open());
    call_read_pseudo_upf201_so(ifs, pp);

    std::string sentinel;
    ifs >> sentinel;
    EXPECT_EQ(sentinel, "AFTER_PARTIAL");
    EXPECT_EQ(pp.els[0], "2S");
    EXPECT_EQ(pp.els[1], "");
    EXPECT_EQ(pp.nn[1], 0);
    EXPECT_DOUBLE_EQ(pp.jchi[1], 0.0);
    EXPECT_EQ(pp.lll[0], 0);
    EXPECT_DOUBLE_EQ(pp.jjj[0], 0.5);
}

TEST_F(ReadPPUpf201SoTest, TruncatedTagAtEofHandledSafely)
{
    const std::string fn = write_fixture("upf201_truncated.txt", "index=\"1\" els=\"2S\"");
    std::ifstream ifs(fn);
    ASSERT_TRUE(ifs.is_open());
    std::string names[4];
    std::string vals[4];
    int nparam = 99;
    bool is_self_closing = true;
    call_getnameval(ifs, nparam, names, vals, is_self_closing);

    EXPECT_FALSE(is_self_closing);
    EXPECT_EQ(nparam, 0);
}

TEST_F(ReadPPUpf201SoTest, MissingClosingSpinOrbConsumesFollowingToken)
{
    const std::string fn = write_fixture(
        "upf201_missing_end.upf",
        "<PP_SPIN_ORB>\n"
        "  <PP_RELWFC.1 index=\"1\" els=\"2S\" nn=\"1\" lchi=\"0\" jchi=\"0.5\" oc=\"2.0\"/>\n"
        "  <PP_RELBETA.1 index=\"1\" lll=\"0\" jjj=\"0.5\"/>\n"
        "<NEXT_SECTION>\n");
    prepare_pp(1, 1);

    std::ifstream ifs(fn);
    ASSERT_TRUE(ifs.is_open());
    call_read_pseudo_upf201_so(ifs, pp);

    // SCAN_END("</PP_SPIN_ORB>") must still run and attempt to read the closing tag
    // instead of silently skipping validation.
    std::string next_tok;
    EXPECT_FALSE(static_cast<bool>(ifs >> next_tok));
    EXPECT_EQ(pp.els[0], "2S");
    EXPECT_DOUBLE_EQ(pp.jjj[0], 0.5);
}

TEST_F(ReadPPUpf201SoTest, OmittedAugmentationAttributesResetBetweenSpecies)
{
    const std::string content =
        "<PP_NONLOCAL>\n"
        "<PP_BETA.1 angular_momentum=\"0\"> 1 2 3 </PP_BETA.1>\n"
        "<PP_DIJ> 1 </PP_DIJ>\n"
        "<PP_AUGMENTATION nqlc=\"1\">\n"
        "<PP_Q> 1 </PP_Q>\n"
        "<PP_QIJ.1.1 size=\"3\"> 4 5 6 </PP_QIJ.1.1>\n"
        "</PP_AUGMENTATION>\n"
        "</PP_NONLOCAL>\n";
    const std::string fn = write_fixture("upf201_augmentation_defaults.upf", content);
    std::ifstream ifs(fn);
    ASSERT_TRUE(ifs.is_open());
    pp.tvanp = true;
    pp.mesh = 3;
    pp.nbeta = 1;
    pp.lmax = 0;
    reader.q_with_l = true;
    reader.nqf = 2;
    read_nonlocal(ifs);
    ASSERT_FALSE(reader.q_with_l);
    ASSERT_EQ(reader.nqf, 0);
    reader.set_upf_q(pp);
    EXPECT_DOUBLE_EQ(pp.qfuncl(0, 0, 2), 6.0);
}
