#ifndef ABACUS_RIRS_BVK_PANEL_H
#define ABACUS_RIRS_BVK_PANEL_H

#include "bloch.h"
#include "gpu.h"
#include <cublas_v2.h>
#include <stdexcept>
#include <vector>

namespace rirs
{
/// Real BvK translations and their real/imaginary q columns for one integration pass.
struct BvkPanel
{
    Buffer phases;
    Buffer dual;
    Buffer translations;
    Buffer projected;
    int columns = 0;
    std::vector<int> order;
    bool sparse = false;

    /// Extract distinct AO images from the packed suffix of the tile map.
    void select(const Mesh& mesh, const std::vector<CellIndex>& images, const std::vector<int>& occupied,
                const Row& mapping, int m, int ao)
    {
        std::vector<CellIndex> local;
        int previous = -1;
        for (size_t j = m; j < mapping.size(); ++j)
        {
            const int image = int(mapping[j]) / ao;
            if (image == previous) continue;
            local.push_back(images.at(image));
            previous = image;
        }
        order = supported_shifts(mesh, local, occupied);
        sparse = order.size() < mesh.cells.size();
    }

    /// Reuse the exact adjoint weights of the per-q transfer kernels.
    template<class Panels, class Batches>
    void prepare(const Mesh& mesh, const Panels& panels, const Batches& transfers, bool reverse, bool ionic)
    {
        Row direct;
        Row weighted;
        columns = 0;
        for (size_t k = 0; k < panels.size(); ++k)
        {
            const size_t first = size_t(panels[k].q) * mesh.count;
            for (int part = 0; part < transfers[k].parts; ++part)
            {
                ++columns;
                for (int l = 0; l < mesh.count; ++l)
                {
                    const Complex phase = mesh.phases[first + l];
                    const double value = part ? -phase.imag() : phase.real();
                    if (!reverse || ionic) direct.push_back(value);
                    if (reverse) weighted.push_back(value * transfers[k].weight);
                }
            }
        }
        phases.load(direct);
        dual.load(weighted);
    }

    /// Project all translations onto q or apply the weighted transpose.
    void mix(cublasHandle_t handle, size_t ns, int cells, bool reverse, double scale)
    {
        const int rows = dimension(ns);
        const double zero = 0.;
        cublasStatus_t status;
        if (reverse)
            status = cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_T, rows, cells, columns, &scale,
                                 projected.data, rows, dual.data, cells, &zero, translations.data, rows);
        else
            status = cublasDgemm(handle, CUBLAS_OP_N, CUBLAS_OP_N, rows, columns, cells, &scale,
                                 translations.data, rows, phases.data, cells, &zero, projected.data, rows);
        if (status != CUBLAS_STATUS_SUCCESS) throw std::runtime_error("RI-RS q transform");
    }
};
} // namespace rirs
#endif
