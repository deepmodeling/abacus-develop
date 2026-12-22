#ifndef MODULE_IO_INPUT_TEST_FIXTURE_H
#define MODULE_IO_INPUT_TEST_FIXTURE_H

#include "source_base/global_variable.h"
#include "source_io/module_parameter/read_input.h"

#include "gmock/gmock.h"
#include "gtest/gtest.h"
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>

class InputTest : public testing::Test
{
  protected:
    void TearDown() override
    {
        set_nproc(1);
    }

    void set_nproc(const int nproc)
    {
        GlobalV::NPROC = nproc;
    }

    void write_input(const std::string& filename, const std::string& parameters)
    {
        std::ofstream input(filename.c_str());
        input << "INPUT_PARAMETERS\n" << parameters;
    }

    void read_parameters(const std::string& filename, const std::string& parameters, Parameter& param)
    {
        param.set_pal_param(0, GlobalV::NPROC, 1);
        write_input(filename, parameters);
        ModuleIO::ReadInput readinput(0);
        readinput.check_ntype_flag = false;
        try
        {
            readinput.read_parameters(param, filename);
        }
        catch (...)
        {
            std::remove(filename.c_str());
            throw;
        }
        EXPECT_EQ(std::remove(filename.c_str()), 0);
    }

    void expect_invalid_input(const std::string& filename,
                              const std::string& parameters,
                              const std::string& reason)
    {
        Parameter param;
        testing::internal::CaptureStdout();
        EXPECT_THROW(read_parameters(filename, parameters, param), std::runtime_error);
        const std::string output = testing::internal::GetCapturedStdout();
        EXPECT_THAT(output, testing::HasSubstr(reason));
    }
};

#endif
