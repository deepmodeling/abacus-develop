#ifndef ABACUS_SOURCE_LCAO_MODULE_LR_UTILS_LR_UTIL_HPP
#define ABACUS_SOURCE_LCAO_MODULE_LR_UTILS_LR_UTIL_HPP

#include "lr_util.h"
#include "source_cell/unitcell.h"
#include "source_base/constants.h"
#include "source_base/parallel_reduce.h"
#include "source_hamilt/module_xc/xc_functional.h"
#include "source_base/module_external/lapack_connector.h"
#include "source_base/module_external/scalapack_connector.h"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include <string>
namespace LR_Util
{
    /// =================PHYSICS====================

    template <typename TCell>
    int cal_nelec(const TCell& ucell) {
        int nelec = 0;
        for (int it = 0; it < ucell.ntype; ++it) {
            nelec += ucell.atoms[it].ncpp.zv * ucell.atoms[it].na;
        }
        return nelec;
    }

    /// =================ALGORITHM====================
    ///for lack of make_unique in c++11 
    template<typename T, typename... Args>
    std::unique_ptr<T> make_unique(Args &&... args)
    {
        return std::unique_ptr<T>(new T(std::forward<Args>(args)...));
    }

    //====== newers and deleters========
    /// @brief  new 2d pointer
    /// @tparam T
    /// @param size1
    /// @param size2
    template <typename T>
    void _allocate_2order_nested_ptr(T**& p2, size_t size1, size_t size2)
    {
        p2 = new T * [size1];
        for (size_t i = 0; i < size1; ++i)
        {
            p2[i] = new T[size2];
        }
    };

    /// @brief  delete 2d pointer 
    /// @tparam T 
    /// @param p2 
    /// @param size 
    template <typename T>
    void _deallocate_2order_nested_ptr(T** p2, size_t size)
    {
        if (p2 != nullptr)
        {
            for (size_t i = 0; i < size; ++i)
            {
                if (p2[i] != nullptr) { delete[] p2[i]; }
            }
            delete[] p2;
        }
    };

    inline double get_conj(const double& x)
    {
        return x;
    }
    inline std::complex<double> get_conj(const std::complex<double>& x)
    {
        return std::conj(x);
    }
    template <typename T>
    void matsym(const T* in, const int n, T* out)
    {
        for (int i = 0; i < n; ++i) {
            out[i * n + i] = 0.5 * in[i * n + i] + 0.5 * get_conj(in[i * n + i]);
        }
        for (int i = 0;i < n;++i) {
            for (int j = i + 1;j < n;++j)
            {
                out[i * n + j] = 0.5 * (in[i * n + j] + get_conj(in[j * n + i]));
                out[j * n + i] = get_conj(out[i * n + j]);
            }
        }
    }
    template <typename T>
    void matsym(T* inout, const int n)
    {
        for (int i = 0; i < n; ++i) {
            inout[i * n + i] = 0.5 * (inout[i * n + i] + get_conj(inout[i * n + i]));
        }
        for (int i = 0;i < n;++i) {
            for (int j = i + 1;j < n;++j)
            {
                inout[i * n + j] = 0.5 * (inout[i * n + j] + get_conj(inout[j * n + i]));
                inout[j * n + i] = get_conj(inout[i * n + j]);
            }
        }
    }
    template<typename T>
    bool is_hermitian(const T* mat, const Parallel_Blkcyclic& pmat, const double threshold, const int my_rank){
        bool is_herm = true;
        int n = pmat.nrglb();
        assert(n == pmat.ncglb());
        double work_dummy = 0.0;
        const char norm_type = 'F';
        double norm1(0.0), norm2(0.0);
#ifdef __MPI
        const int one = 1;
        T alpha = 1.0;
        T beta = 0.0;
        if (pmat.size() > std::numeric_limits<int>::max())
        {
            std::cerr<< "Warning: pmat in RANK " + std::to_string(my_rank) + " has "
             + std::to_string(pmat.size()) + " elements, which may overflow during `tranc`, please use more mpi." << std::endl;
        }
        std::vector<T> herm_mat(pmat.size());
        ScalapackConnector::tranc(n, n,
                alpha, const_cast<T*>(mat), one, one, pmat.desc(),
                beta, herm_mat.data(), one, one, pmat.desc());
        ModuleBase::TITLE("LR_Util", "is_hermitian: tranc");
        ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, "is_hermitian: tranc");
        T diff;
        for (std::size_t i = 0;i < pmat.size();++i) {
            diff = mat[i] - herm_mat[i];
            if (std::abs(diff) > threshold) { is_herm = false; }
            norm1 += static_cast<double>(std::norm(diff));
            norm2 += static_cast<double>(std::norm(mat[i] + herm_mat[i]));
        }
        MPI_Allreduce(MPI_IN_PLACE, &norm1, 1, MPI_DOUBLE, MPI_SUM, pmat.comm());
        MPI_Allreduce(MPI_IN_PLACE, &norm2, 1, MPI_DOUBLE, MPI_SUM, pmat.comm());
        norm1 = std::sqrt(norm1);
        norm2 = std::sqrt(norm2);
        // We don't use `lange` here because minus_mat and sum_mat are memory-consuming.
        // double norm1 = ScalapackConnector::lange(norm_type, n, n, minus_mat.data(), one, one, pmat.desc, &work_dummy);
        // double norm2 = ScalapackConnector::lange(norm_type, n, n, sum_mat.data(), one, one, pmat.desc, &work_dummy);        
        ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, "Frobenius norm");
        int local_flag = is_herm ? 1 : 0;
        int global_flag = 0;
        MPI_Allreduce(&local_flag, &global_flag, 1, MPI_INT, MPI_LAND, pmat.comm());
        is_herm = (global_flag != 0);
#else
        assert(pmat.is_serial());
        std::vector<T> minus_mat(pmat.size());
        std::vector<T> sum_mat(pmat.size());
        for (std::size_t i = 0;i < n;++i) {
            for (std::size_t j = i;j < n;++j) {
                minus_mat[i * n + j] = mat[i * n + j] - get_conj(mat[j * n + i]);
                minus_mat[j * n + i] = -get_conj(minus_mat[i * n + j]);
                if (std::abs(minus_mat[i * n + j]) > threshold) { is_herm = false; }
                sum_mat[i * n + j] = mat[i * n + j] + get_conj(mat[j * n + i]);
                sum_mat[j * n + i] = get_conj(sum_mat[i * n + j]);
            }
        }
        norm1 = LapackConnector::lange(norm_type, n, n, minus_mat.data(), n, &work_dummy);
        norm2 = LapackConnector::lange(norm_type, n, n, sum_mat.data(), n, &work_dummy);
#endif
        if (my_rank == 0) {
            std::cout << "|  Hermitian check: ||A - A^H||_F = " << norm1 << ", ||A + A^H||_F = " << norm2 << std::endl;
            std::cout << "|   ||A - A^H||_F / ||A + A^H||_F = " << norm1 / norm2 << std::endl;
        }
        return is_herm;
    }

    template<typename T>
    bool is_symmetric(const T* mat, const Parallel_Blkcyclic& pmat, const double threshold, const int my_rank){
        bool is_sym = true;
        int n = pmat.nrglb();
        assert(n == pmat.ncglb());
        double work_dummy = 0.0;
        const char norm_type = 'F';
        double norm1(0.0), norm2(0.0);
#ifdef __MPI
        const int one = 1;
        T alpha = 1.0;
        T beta = 0.0;
        if (pmat.size() > std::numeric_limits<int>::max())
        {
            std::cerr<< "Warning: pmat in RANK " + std::to_string(my_rank) + " has "
             + std::to_string(pmat.size()) + " elements, which may overflow during `tranu`, please use more mpi." << std::endl;
        }
        std::vector<T> trans_mat(pmat.size());
        ScalapackConnector::tranu(n, n,
                alpha, const_cast<T*>(mat), one, one, pmat.desc(),
                beta, trans_mat.data(), one, one, pmat.desc());
        ModuleBase::TITLE("LR_Util", "is_symmetric: tranu");
        ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, "is_hermitian: tranu");
        T diff;
        for (std::size_t i = 0;i < pmat.size();++i) {
            diff = mat[i] - trans_mat[i];
            if (std::abs(diff) > threshold) { is_sym = false; }
            norm1 += static_cast<double>(std::norm(diff));
            norm2 += static_cast<double>(std::norm(mat[i] + trans_mat[i]));
        }
        MPI_Allreduce(MPI_IN_PLACE, &norm1, 1, MPI_DOUBLE, MPI_SUM, pmat.comm());
        MPI_Allreduce(MPI_IN_PLACE, &norm2, 1, MPI_DOUBLE, MPI_SUM, pmat.comm());
        norm1 = std::sqrt(norm1);
        norm2 = std::sqrt(norm2);
        ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, "Frobenius norm");
        int local_flag = is_sym ? 1 : 0;
        int global_flag = 0;
        MPI_Allreduce(&local_flag, &global_flag, 1, MPI_INT, MPI_LAND, pmat.comm());
        is_sym = (global_flag != 0);
#else
        assert(pmat.is_serial());
        std::vector<T> minus_mat(pmat.size());
        std::vector<T> sum_mat(pmat.size());
        for (std::size_t i = 0;i < n;++i) {
            for (std::size_t j = i;j < n;++j) {
                minus_mat[i * n + j] = mat[i * n + j] - mat[j * n + i];
                minus_mat[j * n + i] = -minus_mat[i * n + j];
                if (std::abs(minus_mat[i * n + j]) > threshold) {is_sym = false; }
                sum_mat[i * n + j] = mat[i * n + j] + mat[j * n + i];
                sum_mat[j * n + i] = sum_mat[i * n + j];
            }
        }
        norm1 = LapackConnector::lange(norm_type, n, n, minus_mat.data(), n, &work_dummy);
        norm2 = LapackConnector::lange(norm_type, n, n, sum_mat.data(), n, &work_dummy);
#endif
        if (my_rank == 0) {
            std::cout << "|  Symmetric check: ||B - B^T||_F = " << norm1 << ", ||B + B^T||_F = " << norm2 << std::endl;
            std::cout << "|   ||B - B^T||_F / ||B + B^T||_F = " << norm1 / norm2 << std::endl;
        }
        return is_sym;
    }

    /// get the Psi wrapper of the selected spin from the Psi object
    template<typename T>
    psi::Psi<T> get_psi_spin(const psi::Psi<T>& psi_in, const int& is, const int& nk)
    {
        // Empty coefficient ranks have no (band=0, AO=0) element to address.
        // The pointer is only a view; the PBLAS descriptors retain zero ownership.
        if (psi_in.get_nbands() == 0 || psi_in.get_nbasis() == 0)
        {
            return psi::Psi<T>(psi_in.get_pointer(), nk, psi_in.get_nbands(), psi_in.get_nbasis(), true);
        }
        return psi::Psi<T>(&psi_in(is * nk, 0, 0), 
                           nk, 
                           psi_in.get_nbands(),
                           psi_in.get_nbasis(),
                           true);
    }

    /// psi(nk=1, nbands=nb, nk * nbasis) -> psi(nb, nk, nbasis) without memory copy
    template<typename T, typename Device>
    psi::Psi<T, Device> k1_to_bfirst_wrapper(const psi::Psi<T, Device>& psi_kfirst, int nk_in, int nbasis_in)
    {
        assert(psi_kfirst.get_nk() == 1);
        assert(nk_in * nbasis_in == psi_kfirst.get_nbasis());

        int ib_now = psi_kfirst.get_current_b();
        psi_kfirst.fix_b(0);    // for get_pointer() to get the head pointer
        psi::Psi<T, Device> psi_bfirst(psi_kfirst.get_pointer(), 
                                       nk_in, 
                                       psi_kfirst.get_nbands(), 
                                       nbasis_in, 
                                       nbasis_in, 
                                       false);
        psi_kfirst.fix_b(ib_now);
        return psi_bfirst;
    }

    ///  psi(nb, nk, nbasis) -> psi(nk=1, nbands=nb, nk * nbasis)  without memory copy
    template<typename T, typename Device>
    psi::Psi<T, Device> bfirst_to_k1_wrapper(const psi::Psi<T, Device>& psi_bfirst)
    {
        int ib_now = psi_bfirst.get_current_b();
        int ik_now = psi_bfirst.get_current_k();

        psi_bfirst.fix_kb(0, 0);    // for get_pointer() to get the head pointer
        psi::Psi<T, Device> psi_kfirst(psi_bfirst.get_pointer(), 
                                       1, 
                                       psi_bfirst.get_nbands(), 
                                       psi_bfirst.get_nk() * psi_bfirst.get_nbasis(), 
                                       psi_bfirst.get_nk() * psi_bfirst.get_nbasis(),
                                       true);
        psi_bfirst.fix_kb(ik_now, ib_now);
        return psi_kfirst;
    }
//=================2D-block Parallel===============

    /// @brief assign global X to 2d-matrix, its col is band(excition state), and row is { spin, k-point, occ, virt }
    /// @attention pX is 2d-blocked as {occ, virt}, this assignment is used to calculate transition density matrix c_b X_{bj} c_j
    /// @todo this function is a merge version of HamiltULR::global2local and HamiltLR::global2local, they should be replaced
    template <typename T>
    void global2local_X(T* local_X, const T* global_X, const int nband, const int nk, 
        const std::vector<int>& nocc, const std::vector<int>& nvirt, const std::vector<Parallel_Blkcyclic>& pX,
        const bool openshell)
    {
        const int nspin_X = openshell ? 2 : 1;
        const std::vector<int> npairs = { nocc[0] * nvirt[0], nocc[1] * nvirt[1] };
        const int gdim = openshell ? nk * (npairs[0] + npairs[1] ) : nk * npairs[0];
        const int ldim = openshell ? nk * (pX[0].size() + pX[1].size()) : nk * pX[0].size();
        
        for (int ib = 0;ib < nband;++ib)
        {
            const int loffset_b = ib * ldim;
            const int goffset_b = ib * gdim;
            for (int is = 0;is < nspin_X;++is)
            {
                const int loffset_bs = loffset_b + is * nk * pX[0].size();
                const int goffset_bs = goffset_b + is * nk * npairs[0];                    
                for (int ik = 0;ik < nk;++ik)
                {
                    const int loffset = loffset_bs + ik * pX[is].size();
                    const int goffset = goffset_bs + ik * npairs[is];
                    for (int lo = 0; lo < pX[is].ncloc(); ++lo)
                    {
                        const int go = pX[is].icglb(lo);
                        for (int lv = 0; lv < pX[is].nrloc(); ++lv)
                        {
                            const int gv = pX[is].irglb(lv);
                            local_X[loffset + lo * pX[is].nrloc() + lv] = global_X[goffset + go * nvirt[is] + gv];
                        }
                    }
                }
            }
        }
        ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, "global2local_X");
    }
#ifdef __MPI
    struct BlockHead
    {
        int ivirt;    // {nvirt, nocc} global row
        int iocc;    // {nvirt, nocc} global col
        int ik;
        int src_rank;
        void set(int iv_, int io_, int ik_, int src_rank_)
        {
            ivirt = iv_;
            iocc = io_;
            ik = ik_;
            src_rank = src_rank_;
        }
    };
    inline MPI_Datatype mpi_type_blockhead()
    {
        static MPI_Datatype dt = MPI_DATATYPE_NULL;
        static bool committed = false;
        if (!committed)
        {
            int blen[4] = {1, 1, 1, 1};
            MPI_Aint disp[4];
            MPI_Datatype types[4] = {MPI_INT, MPI_INT, MPI_INT, MPI_INT};
    
            disp[0] = static_cast<MPI_Aint>(offsetof(BlockHead, ivirt));
            disp[1] = static_cast<MPI_Aint>(offsetof(BlockHead, iocc));
            disp[2] = static_cast<MPI_Aint>(offsetof(BlockHead, ik));
            disp[3] = static_cast<MPI_Aint>(offsetof(BlockHead, src_rank));
    
            MPI_Type_create_struct(4, blen, disp, types, &dt);
            MPI_Type_commit(&dt);
            committed = true;
        }
        return dt;
    }

    /// @brief assign X in pA to X in pX
    /// @note if use Cpxgemr2d, the communication time will be much more than MPIAlltoall by hand
    template <typename T>
    void pA2pX(T* X_pX, const T* X_pA, const int nband, const int nk, 
        const std::vector<int>& nocc, const std::vector<int>& nvirt,
        const std::vector<Parallel_Blkcyclic>& pX, const Parallel_Blkcyclic& pA,
        const int row_offset, const int col_offset, const bool openshell,
        const int my_rank, const int nproc)
    {
        ModuleBase::TITLE("LR_Util", "pA2pX");
        ModuleBase::timer::start("LR_Util", "pA2pX");
        const int nspin_X = openshell ? 2 : 1;
        const std::vector<int> npairs = { nocc[0] * nvirt[0], nocc[1] * nvirt[1] };
        const std::size_t gdim = openshell ? nk * (npairs[0] + npairs[1] ) : nk * npairs[0];
        const std::size_t ldim = openshell ? nk * (pX[0].size() + pX[1].size()) : nk * pX[0].size();
        assert(pA.nrglb() == gdim || pA.nrglb() == 2 * gdim);
        assert(pA.ncglb() == gdim || pA.ncglb() == 2 * gdim);
        for (int is = 0;is < nspin_X;++is)
        {
            assert(pX[is].nrglb() == nvirt[is]);
            assert(pX[is].ncglb() == nocc[is]);
        }
        MPI_Datatype mpitype_blockhead = mpi_type_blockhead();

        // 0. outer loop of row, communicate per 64 kpoints
        constexpr int comm_nk = 64;
        std::vector<int> send_head_counts(nproc, 0), recv_head_counts(nproc, 0);
        std::vector<int> send_buffer_counts(nproc, 0), recv_buffer_counts(nproc, 0);
        std::vector<int> shdispls(nproc, 0), rhdispls(nproc, 0); // displacements of block heads
        std::vector<int> sbdispls(nproc, 0), rbdispls(nproc, 0); // displacements of buffer
        std::vector<int> cursor_head(nproc, 0), cursor_buffer(nproc, 0);
        std::vector<BlockHead> send_heads, recv_heads;
        std::vector<T> send_buffers, recv_buffers;
        int max_send_head_total = 0, max_recv_head_total = 0;
        int max_send_buffer_total = 0, max_recv_buffer_total = 0;

        // 1. pre-calculate local bands and global band list on each processor
        const int gb_start = col_offset;
        const int gb_end = col_offset + nband;
        std::vector<int> lnbands(nproc, 0);
        std::vector<std::vector<int>> gblist(nproc);
        const int nbpA = pA.nb();
        for (int gb = gb_start; gb < gb_end; ++gb)
        {
            int proc_col = (gb / nbpA) % pA.ncproc();
            for (int pr = 0; pr < pA.nrproc(); ++pr)
            {
                int ownerA = proc_col + pr * pA.ncproc();
                ++lnbands[ownerA];
                gblist[ownerA].push_back(gb);
            }
        }
        const int lnband = lnbands[my_rank];
        if (lnband == 0)
        {
            throw std::runtime_error("rank" + std::to_string(my_rank) + "lnband = 0, please check the pA and pX distribution!");
        }
        const int lb_start = pA.icloc(gblist[my_rank].front());
        const int lb_end = lb_start + lnband;        

        for (int is = 0; is < nspin_X; ++is)
        {
            const std::size_t gspin_base = is * nk * npairs[0];
            const std::size_t lspin_base = is * nk * pX[0].size();
            const std::size_t nrow = comm_nk * npairs[is];
            const std::size_t grow_start = row_offset + gspin_base;
            const std::size_t grow_end = grow_start + nk * npairs[is];
            for (int irow_start = grow_start; irow_start < grow_end; irow_start += nrow)
            {
                std::fill(send_head_counts.begin(), send_head_counts.end(), 0);
                std::fill(send_buffer_counts.begin(), send_buffer_counts.end(), 0);
                
                // 2. calculate and coummunicate block counts, then calculate block displacements
                int irow_end = std::min(irow_start + nrow, grow_end);
                for (int irow = irow_start; irow < irow_end; ++irow)
                {
                    const int lrpA = pA.irloc(irow);
                    if (lrpA == -1) continue;
                    const int ir = irow - row_offset - gspin_base;
                    const int ik = ir / npairs[is];
                    const int io = (ir-ik*npairs[is]) / nvirt[is];
                    const int iv = ir % nvirt[is];
                    int ownerX = pX[is].owner_processor(iv, io);
                    if (ownerX != my_rank)
                    {
                        ++send_head_counts[ownerX];
                    }
                }
                for (int p = 0; p < nproc; ++p)
                {
                    std::size_t nbuffer = size_t(lnband) * send_head_counts[p];
                    if (nbuffer > std::numeric_limits<int>::max())
                    {
                        throw std::overflow_error("in pA2pX: overflow converting to int!");
                    }
                    send_buffer_counts[p] = static_cast<int>(nbuffer);
                }

                assert(send_head_counts.at(my_rank) == 0);
                assert(send_buffer_counts.at(my_rank) == 0);
                MPI_Alltoall(send_head_counts.data(), 1, MPI_INT, recv_head_counts.data(), 1, MPI_INT, pA.comm());
                MPI_Alltoall(send_buffer_counts.data(), 1, MPI_INT,
                             recv_buffer_counts.data(), 1, MPI_INT, pA.comm());

                int send_head_total = 0, recv_head_total = 0, send_buffer_total = 0, recv_buffer_total = 0;
                for (int p = 0; p < nproc; ++p)
                {
                    shdispls[p] = send_head_total; send_head_total += send_head_counts[p];
                    rhdispls[p] = recv_head_total; recv_head_total += recv_head_counts[p];
                    sbdispls[p] = send_buffer_total; send_buffer_total += send_buffer_counts[p];
                    rbdispls[p] = recv_buffer_total; recv_buffer_total += recv_buffer_counts[p];
                }
                if (send_head_total > max_send_head_total)
                    { max_send_head_total = send_head_total; send_heads.reserve(max_send_head_total); }
                if (recv_head_total > max_recv_head_total)
                    { max_recv_head_total = recv_head_total; recv_heads.reserve(max_recv_head_total); }
                if (send_buffer_total > max_send_buffer_total)
                    { max_send_buffer_total = send_buffer_total; send_buffers.reserve(max_send_buffer_total); }
                if (recv_buffer_total > max_recv_buffer_total)
                    { max_recv_buffer_total = recv_buffer_total; recv_buffers.reserve(max_recv_buffer_total); }
                
                // 3. prepare block heads and buffers
                send_heads.resize(send_head_total);
                recv_heads.resize(recv_head_total);
                send_buffers.resize(send_buffer_total);
                recv_buffers.resize(recv_buffer_total);
                cursor_head = shdispls;
                cursor_buffer = sbdispls;

                for (int irow = irow_start; irow < irow_end; ++irow)
                {
                    const int lr = pA.irloc(irow);
                    if (lr == -1) continue;
                    const std::size_t ir = irow - row_offset - gspin_base;
                    const std::size_t ik = ir / npairs[is];
                    const int io = (ir-ik*npairs[is]) / nvirt[is];
                    const int iv = ir % nvirt[is];
                    const int ownerX = pX[is].owner_processor(iv, io);
                    if (ownerX == my_rank)
                    {
                        for (std::size_t lb = lb_start; lb < lb_end; ++lb)
                        {
                            const int gb = pA.icglb(lb);
                            const std::size_t lb_base = std::size_t(gb - col_offset) * std::size_t(ldim);
                            const std::size_t lrowX = pX[is].irloc(iv);
                            const std::size_t lcolX = pX[is].icloc(io);
                            const std::size_t lX_indx = lrowX + lcolX * pX[is].nrloc() + lb_base
                                                        + lspin_base + ik * pX[is].size();
                            X_pX[lX_indx] = X_pA[static_cast<std::size_t>(lr) + lb * pA.nrloc()];
                        }
                    }
                    else
                    {
                        BlockHead& head = send_heads[cursor_head[ownerX]++];
                        head.set(iv, io, ik, my_rank);
                        for (std::size_t lb = lb_start; lb < lb_end; ++lb)
                        {
                            send_buffers[cursor_buffer[ownerX]++] = X_pA[static_cast<std::size_t>(lr) + lb * pA.nrloc()];
                        }
                    }
                }
                for (int p = 0; p < nproc; ++p)
                {
                    assert(cursor_head[p] == shdispls[p] + send_head_counts[p]);
                    assert(cursor_buffer[p] == sbdispls[p] + send_buffer_counts[p]);
                }
                // 4. communicate block heads and buffers
                MPI_Alltoallv(send_heads.data(), send_head_counts.data(), shdispls.data(), mpitype_blockhead,
                              recv_heads.data(), recv_head_counts.data(), rhdispls.data(), mpitype_blockhead,
                              pA.comm());
                MPI_Alltoallv(send_buffers.data(), send_buffer_counts.data(), sbdispls.data(), LR_Util::MPIType<T>::value(),
                              recv_buffers.data(), recv_buffer_counts.data(), rbdispls.data(), LR_Util::MPIType<T>::value(),
                              pA.comm());

                // 5. unpack received buffers to pX
                for (int src = 0; src < nproc; ++src)
                {
                    const int nh = recv_head_counts[src];
                    if (nh == 0) continue;
                    int buf_cursor = rbdispls[src];
                    const int ib_start = rhdispls[src];
                    const int ib_end = ib_start + nh;
                    for (int iblock = ib_start; iblock < ib_end; ++iblock)
                    {
                        const BlockHead& rh = recv_heads[iblock];
                        assert(rh.src_rank == src);
                        const std::size_t ik = rh.ik;
                        const std::size_t lr = pX[is].irloc(rh.ivirt);
                        const std::size_t lc = pX[is].icloc(rh.iocc);
                        for (int ib = 0; ib < lnbands[src]; ++ib)
                        {
                            const std::size_t lb_base = std::size_t(gblist[src][ib] - col_offset) * std::size_t(ldim);
                            const std::size_t lX_indx = lr + lc * pX[is].nrloc() + lb_base
                                                        + lspin_base + ik * pX[is].size();
                            X_pX[lX_indx] = recv_buffers[ib + buf_cursor];
                        }
                        buf_cursor += lnbands[src];
                    }
                    assert(buf_cursor == rbdispls[src] + recv_buffer_counts[src]);
                }
            } // end of irow_start
        } // end of is
        ModuleBase::GlobalFunc::DONE(GlobalV::ofs_running, "pA2pX");
        ModuleBase::timer::end("LR_Util", "pA2pX");
    }

    template <typename T>
    void gather_2d_to_full(const Parallel_Blkcyclic& pv, const T* submat, T* fullmat,
        const bool row_major, const std::size_t global_nrow, const std::size_t global_ncol)
    {
        assert(pv.nrglb() == global_nrow);
        assert(pv.ncglb() == global_ncol);
        // copy
#ifdef _OPENMP
#pragma omp parallel for collapse(2)
#endif
        for (int j = 0; j < pv.ncloc(); ++j) {
            for (int i = 0; i < pv.nrloc(); ++i) {
                if (row_major) {
                    fullmat[pv.irglb(i) * global_ncol + pv.icglb(j)] = submat[i * pv.ncloc() + j];
                } else {
                    fullmat[pv.icglb(j) * global_nrow + pv.irglb(i)] = submat[j * pv.nrloc() + i];
                }
            }
        }
        MPI_Allreduce(MPI_IN_PLACE, fullmat, global_nrow * global_ncol, LR_Util::MPIType<T>::value(), MPI_SUM, pv.comm());
    };

    template <typename T>
    void scatter_full_to_2d(const Parallel_Blkcyclic& pv, const T* fullmat, T* submat, const bool col_first)
    {
        ModuleBase::TITLE("LR_Util", "scatter_full_to_2d");
        const int global_nrow = pv.nrglb();
        const int global_ncol = pv.ncglb();
        for (int i = 0; i < pv.nrloc(); ++i)
            for (int j = 0; j < pv.ncloc(); ++j)
                if (col_first)
                    submat[i * pv.ncloc() + j] = fullmat[pv.irglb(i) * global_ncol + pv.icglb(j)];
                else
                    submat[j * pv.nrloc() + i] = fullmat[pv.icglb(j) * global_nrow + pv.irglb(i)];
    }
#endif
    // Validate the selected state collectively, even when a rank owns no pairs.
    template <typename T>
    bool select_plot_state(const T *local, const int state, const std::size_t nloc, const T *&selected)
    {
        selected = nloc == 0 ? nullptr : local + state * nloc;
        int invalid = 0;
        for (std::size_t i = 0; i < nloc; ++i)
        {
            const double real = std::real(selected[i]);
            const double imag = std::imag(selected[i]);
            if (!std::isfinite(real) || !std::isfinite(imag))
            {
                invalid = 1;
                break;
            }
        }
        Parallel_Reduce::reduce_all(invalid);
        return invalid == 0;
    }

    // Dense amplitudes are needed only for slices and the serial BLAS path.
    template <typename T>
    void gather_plot_state(const T *selected, const Parallel_Blkcyclic &px, const int nk, std::vector<T> &full)
    {
        const int nvirt = px.nrglb();
        const int nocc = px.ncglb();
        const std::size_t pairs = static_cast<std::size_t>(nvirt) * nocc;
        const std::size_t count = nk * pairs;
        const T zero = T();
        full.assign(count, zero);
#ifdef __MPI
        for (int ik = 0; ik < nk; ++ik)
        {
            const T *src = selected == nullptr ? nullptr : selected + ik * px.size();
            T *dst = full.data() + ik * pairs;
            gather_2d_to_full(px, src, dst, false, nvirt, nocc);
        }
#else
        std::copy_n(selected, count, full.data());
#endif
    }

#ifdef __MPI
    // X and C are k-major arrays of local column-major blocks. Write D(k)^T
    // directly into the AO blocks consumed by DensityMatrix::cal_dmr().
    template <typename T>
    void cal_plot_dmk_pblas(const T *x,
                            const Parallel_Blkcyclic &px,
                            const T *c,
                            const Parallel_Blkcyclic &pc,
                            const Parallel_Blkcyclic &pa,
                            const bool hole,
                            std::vector<std::vector<T>> &dmk)
    {
        assert(px.ictxt() == pc.ictxt());
        assert(pc.ictxt() == pa.ictxt());
        const int naos = pa.nrglb();
        const int nocc = px.ncglb();
        const int nvirt = px.nrglb();
        assert(pc.nrglb() == naos);
        assert(pc.ncglb() >= nocc + nvirt);
        assert(pa.ncglb() == naos);
        const int bands = hole ? nocc : nvirt;
        const int contracted = hole ? nvirt : nocc;
        const int first_band = hole ? 1 : nocc + 1;
        const char left = hole ? 'C' : 'N';
        const char right = hole ? 'N' : 'C';
        const int block_size = pa.nb();
        const int context = pa.ictxt();
        Parallel_Blkcyclic pm;
        Parallel_Blkcyclic pt;
        pm.set(bands, bands, block_size, context);
        pt.set(bands, naos, block_size, context);

        // PBLAS still needs valid addresses on ranks with empty blocks.
        const std::size_t m_size = std::max<std::size_t>(1, pm.size());
        const std::size_t t_size = std::max<std::size_t>(1, pt.size());
        std::vector<T> m(m_size);
        std::vector<T> temp(t_size);
        const T one(1.0);
        const T zero(0.0);
        T empty_output = T();
        for (std::size_t ik = 0; ik < dmk.size(); ++ik)
        {
            assert(dmk[ik].size() == pa.size());
            const T *xk = px.size() == 0 ? &zero : x + ik * px.size();
            const T *ck = pc.size() == 0 ? &zero : c + ik * pc.size();
            T *dk = dmk[ik].empty() ? &empty_output : dmk[ik].data();
            // M = X^H X (hole) or X X^H (electron), then temp = M C_band^H.
            ScalapackConnector::gemm(left, right, bands, bands, contracted, one,
                                     xk, 1, 1, px.desc(), xk, 1, 1, px.desc(),
                                     zero, m.data(), 1, 1, pm.desc());
            ScalapackConnector::gemm('N', 'C', bands, naos, bands, one,
                                     m.data(), 1, 1, pm.desc(), ck, 1, first_band, pc.desc(),
                                     zero, temp.data(), 1, 1, pt.desc());
            // The final transposes are plain transposes, including for complex k points.
            ScalapackConnector::gemm('T', 'T', naos, naos, bands, one,
                                     temp.data(), 1, 1, pt.desc(), ck, 1, first_band, pc.desc(),
                                     zero, dk, 1, 1, pa.desc());
        }
    }
#endif
}

#endif // ABACUS_SOURCE_LCAO_MODULE_LR_UTILS_LR_UTIL_HPP
