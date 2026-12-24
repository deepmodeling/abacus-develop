#ifndef ABACUS_RIRS_TRANSLATED_TRANSFER_H
#define ABACUS_RIRS_TRANSLATED_TRANSFER_H
#include "transfer_batch.h"
#include "translation_data.h"

namespace rirs
{
struct TransferSites
{
    using Values=std::vector<double>;
    struct Projection
    {
        std::vector<Values> phases;
        Values defect_phases;
        std::vector<Values> columns;
    };
    std::vector<Projection> projections;
    std::vector<Values> orbitals;
    int ao=0;
};
using IntegrateSites=void(*)(TransferBatch*,int,cublasHandle_t,int,const TranslationGrid&,const TransferSites&,
                             double*,bool,TransferProfile&,bool);
}
#endif
