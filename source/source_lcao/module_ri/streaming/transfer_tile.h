#ifndef ABACUS_RIRS_TRANSFER_TILE_H
#define ABACUS_RIRS_TRANSFER_TILE_H

#include "transfer_batch.h"
#include "gpu.h"

namespace rirs
{
// Host panels survive the serial fits. Device panels live only for a
// single integration pass, never alongside Cholesky or its adjoint.
struct TransferPanel
{
    int q;
    int parts;
    double weight;
    PotentialData field;
    Row integral;
    double coarse;
    double metric;
    double solve;
    double response;
    double energy;
};

struct TransferTile
{
    std::vector<TransferBatch> transfers;
    std::vector<TransferPanel>& panels;
    std::vector<std::shared_ptr<SitePotential>> sites;
    IntegrateTransfers integrate;
    TransferProfile counters;
    TransferProfile* profile=nullptr;

    explicit TransferTile(std::vector<TransferPanel>& input) : panels(input)
    {
        sites.resize(panels.size());
        if (std::getenv("RIRS_Q_PROFILE")) profile=&counters;
    }

    size_t stride(int rows) const
    {
        size_t fields=0;
        for (const TransferBatch& q:transfers)
            fields+=size_t(rows)*(2+2*q.parts)+size_t(q.aux)*q.parts;
        return fields;
    }

    void prepare(double* scratch,int rows,int s,int active,bool ionic)
    {
        for (size_t k=0;k<transfers.size();++k)
        {
            TransferBatch& q=transfers[k];
            q.scratch=scratch;
            const size_t fields=size_t(rows)*(2+2*q.parts)+size_t(q.aux)*q.parts;
            scratch+=size_t(s)*fields;
            if (!k && ionic) scratch+=size_t(s)*active;
        }
    }

    void run(cublasHandle_t handle,int n,int s,int count,int m,double* points,double* images,
             double* tables,double* phi,double* psi,double* bars,double* map,int active,double* packed,
             bool reverse,Row* forces,int a,const double* origin,int nat)
    {
        std::vector<TransferPotential> potential;
        for (size_t k=0;k<transfers.size();++k)
            potential.push_back({panels[k].field,sites[k],a,origin,forces,nat});
        const int nq=dimension(transfers.size());
        const bool ionic=forces!=nullptr;
        integrate(transfers.data(),nq,handle,n,s,count,m,points,images,tables,phi,psi,bars,map,active,packed,
                  reverse,ionic,potential.data(),profile);
    }
};
} // namespace rirs
#endif
