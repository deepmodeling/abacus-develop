#ifndef MODULEIO_OUTPUT_CONTEXT_H
#define MODULEIO_OUTPUT_CONTEXT_H

#include <fstream>
#include <string>

namespace ModuleIO
{
// Application-owned output destinations and parallel identity, passed explicitly
// to solvers. No workflow state or global lookups are kept in this context.
struct OutputContext
{
    std::string directory;
    std::string wavefunction_directory;
    std::ofstream& log;
    int rank;
    int pool;
    int band_group;
};
}
#endif
