#ifndef MODULEIO_OUTPUT_CONTEXT_H
#define MODULEIO_OUTPUT_CONTEXT_H

#include <fstream>
#include <string>

namespace ModuleIO
{
// Output destination and parallel identity passed explicitly to file writers.
struct OutputContext
{
    std::string wavefunction_directory;
    std::ofstream& log;
    int rank;
    int pool;
    int band_group;
};
}
#endif
