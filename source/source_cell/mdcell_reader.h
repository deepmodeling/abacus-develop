#ifndef MDCELL_READER_H
#define MDCELL_READER_H

#include <iosfwd>
#include <string>
#include <vector>

class MDCell;
class DomainDecomposition;
namespace ModuleBase
{
class CommunicationDomain;
}

class MDCellReader
{
public:
    static MDCell read_stru(const std::string& stru_file,
                            const std::vector<int>& cell_replica,
                            double skin,
                            bool fixed_atoms,
                            const std::string& latname,
                            std::ofstream& running_log,
                            const ModuleBase::CommunicationDomain& comm_domain,
                            DomainDecomposition& decomp);
};

#endif
