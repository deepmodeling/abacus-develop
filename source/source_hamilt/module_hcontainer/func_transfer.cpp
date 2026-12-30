#include "./hcontainer_funcs.h"
#include "./transfer.h"

#ifdef __MPI
#include "source_base/parallel_common.h"
#include <cstddef>
#include <memory>
#include <mpi.h>

// #include <chrono>

namespace hamilt
{
// transfer the HContainer from serial object to parallel object
template <typename TR>
void transferSerial2Parallels(const hamilt::HContainer<TR> &hR_s, hamilt::HContainer<TR> *hR_p, const int serial_rank)
{
    int my_rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    hamilt::HTransSerial<TR> *trans_s = nullptr;
    if (my_rank == serial_rank)
    {
        trans_s = new hamilt::HTransSerial<TR>(size, const_cast<hamilt::HContainer<TR> *>(&hR_s));
    }
    hamilt::HTransPara<TR> trans_p(size, hR_p);
    // plan indexes
    // std::chrono::high_resolution_clock::time_point start_time = std::chrono::high_resolution_clock::now();
    if (my_rank == serial_rank)
    {
        // send indexes to other ranks
        for (int i = 0; i < size; ++i)
        {
            if (i == serial_rank)
            {
                continue;
            }
            trans_s->send_ap_indexes(i);
        }

        { // transfer serial_rank to serial_rank
            std::vector<int> tmp_indexes;
            trans_s->cal_ap_indexes(serial_rank, &tmp_indexes);
            trans_p.receive_ap_indexes(serial_rank, tmp_indexes.data(), tmp_indexes.size());
            trans_p.cal_orb_indexes(serial_rank, &tmp_indexes);
            trans_s->receive_orb_indexes(serial_rank, tmp_indexes.data(), tmp_indexes.size());
        }

        // receive indexes from other ranks
        for (int i = 0; i < size; ++i)
        {
            if (i == serial_rank)
            {
                continue;
            }
            trans_s->receive_orb_indexes(i);
        }
    }
    else // my_rank != serial_rank
    {
        // receive ap_indexes from serial_rank and then send orb_indexes to serial_rank
        trans_p.receive_ap_indexes(serial_rank);
        trans_p.send_orb_indexes(serial_rank);
    }
    std::vector<TR> all_values;
    long max_size = 0;
    if (my_rank == serial_rank)
    {
        // calculate max size of values
        max_size = trans_s->get_max_size();
        all_values.resize(max_size * size);
    }
    MPI_Bcast(&max_size, 1, MPI_LONG, serial_rank, MPI_COMM_WORLD);
    std::vector<TR> receive_values(max_size);
    /*std::chrono::high_resolution_clock::time_point end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed_time0
        = std::chrono::duration_cast<std::chrono::duration<double>>(end_time - start_time);
    start_time = std::chrono::high_resolution_clock::now();*/

    // send data
    if (my_rank == serial_rank)
    {
        for (int i = 0; i < size; ++i)
        {
            trans_s->pack_data(i, (all_values.data() + i * max_size));
        }
    }

    /*end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> pre_scatter_time
        = std::chrono::duration_cast<std::chrono::duration<double>>(end_time - start_time);
    start_time = std::chrono::high_resolution_clock::now();*/

    // MPI_scatter to send values
    MPI_Scatter(
        all_values.data(), max_size, MPITraits<TR>::datatype(), receive_values.data(), max_size,
        MPITraits<TR>::datatype(), serial_rank, MPI_COMM_WORLD);
    /*end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> scatter_time
        = std::chrono::duration_cast<std::chrono::duration<double>>(end_time - start_time);
    start_time = std::chrono::high_resolution_clock::now();*/

    // receive data
    trans_p.receive_data(serial_rank, receive_values.data());

    /*end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> post_scatter_time
        = std::chrono::duration_cast<std::chrono::duration<double>>(end_time - start_time);
    std::cout << " S2P: my_rank = " << my_rank << " indexes_time = " << elapsed_time0.count()
              << " data_trans_time = " << pre_scatter_time.count()<<" "<<scatter_time.count()
              <<" "<<post_scatter_time.count() << std::endl;*/

    if (my_rank == serial_rank)
    {
        delete trans_s;
    }
}

// transfer the HContainer from parallel object to serial object
template <typename TR>
void transferParallels2Serial(const hamilt::HContainer<TR> &hR_p, hamilt::HContainer<TR> *hR_s, const int serial_rank)
{
    int my_rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    hamilt::HTransSerial<TR> *trans_s = nullptr;
    if (my_rank == serial_rank)
    {
        trans_s = new hamilt::HTransSerial<TR>(size, hR_s);
    }
    hamilt::HTransPara<TR> trans_p(size, const_cast<hamilt::HContainer<TR> *>(&hR_p));

    // plan indexes
    // std::chrono::high_resolution_clock::time_point start_time = std::chrono::high_resolution_clock::now();
    if (my_rank == serial_rank)
    {
        { // transfer serial_rank to serial_rank
            std::vector<int> tmp_indexes;
            trans_s->cal_ap_indexes(serial_rank, &tmp_indexes);
            trans_p.receive_ap_indexes(serial_rank, tmp_indexes.data(), tmp_indexes.size());
            trans_p.cal_orb_indexes(serial_rank, &tmp_indexes);
            trans_s->receive_orb_indexes(serial_rank, tmp_indexes.data(), tmp_indexes.size());
        }

        // send indexes to other ranks
        for (int i = 0; i < size; ++i)
        {
            if (i == serial_rank)
            {
                continue;
            }
            trans_s->send_ap_indexes(i);
        }
        // receive indexes from other ranks
        for (int i = 0; i < size; ++i)
        {
            if (i == serial_rank)
            {
                continue;
            }
            trans_s->receive_orb_indexes(i);
        }
    }
    else // my_rank != serial_rank
    {
        trans_p.receive_ap_indexes(serial_rank);
        trans_p.send_orb_indexes(serial_rank);
    }
    /*std::chrono::high_resolution_clock::time_point end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed_time0
        = std::chrono::duration_cast<std::chrono::duration<double>>(end_time - start_time);
    start_time = std::chrono::high_resolution_clock::now();*/

    // send data
    std::vector<TR> receive_values;
    long max_size = 0;
    if (my_rank == serial_rank)
    {
        max_size = trans_s->get_max_size();
        receive_values.resize(max_size * size);
    }
    MPI_Bcast(&max_size, 1, MPI_LONG, serial_rank, MPI_COMM_WORLD);

    // MPI_gather to receive values
    std::vector<TR> send_values;
    send_values.resize(max_size);
    trans_p.pack_data(serial_rank, send_values.data());
    /*end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> pre_gather_time
        = std::chrono::duration_cast<std::chrono::duration<double>>(end_time - start_time);
    start_time = std::chrono::high_resolution_clock::now();*/
    MPI_Gather(
        send_values.data(), max_size, MPITraits<TR>::datatype(), receive_values.data(), max_size,
        MPITraits<TR>::datatype(), serial_rank, MPI_COMM_WORLD);
    /*end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> gather_time
        = std::chrono::duration_cast<std::chrono::duration<double>>(end_time - start_time);
    start_time = std::chrono::high_resolution_clock::now();*/
    if (my_rank == serial_rank)
    {
        for (int i = 0; i < size; ++i)
        {
            trans_s->receive_data(i, &receive_values[i * max_size]);
        }
    }

    /*end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> post_gather_time
        = std::chrono::duration_cast<std::chrono::duration<double>>(end_time - start_time);
    std::cout << " P2S: my_rank = " << my_rank << " elapsed_time0 = " << elapsed_time0.count()
              << " data_trans_time = " << pre_gather_time.count()<<" "<<gather_time.count()
              <<" "<<post_gather_time.count() << std::endl;*/

    if (my_rank == serial_rank)
    {
        delete trans_s;
    }
}

namespace
{
// The two directions share the same handshake. Keep all MPI buffers disjoint
// and send the original ordered list (including signed translations).
std::size_t offsets(const std::vector<int> &counts, std::vector<int> &starts)
{
    std::size_t total = 0;
    for (std::size_t i = 0; i < counts.size(); ++i)
    {
        starts[i] = static_cast<int>(total);
        total += counts[i];
    }
    return total;
}

void exchange_indices(
    const std::vector<int> &outgoing,
    const std::vector<int> &sendcounts,
    const std::vector<int> &sdispls,
    std::vector<int> &incoming,
    std::vector<int> &recvcounts,
    std::vector<int> &rdispls)
{
    MPI_Alltoall(sendcounts.data(), 1, MPI_INT, recvcounts.data(), 1, MPI_INT, MPI_COMM_WORLD);
    incoming.resize(offsets(recvcounts, rdispls));
    MPI_Alltoallv(
        outgoing.data(), sendcounts.data(), sdispls.data(), MPI_INT,
        incoming.data(), recvcounts.data(), rdispls.data(), MPI_INT, MPI_COMM_WORLD);
}

template <typename TR>
void exchange_maps(HTransSerial<TR> &serial, HTransPara<TR> &distributed, int size)
{
    std::vector<int> outgoing;
    std::vector<int> incoming;
    std::vector<int> sendcounts(size);
    std::vector<int> recvcounts(size);
    std::vector<int> sdispls(size);
    std::vector<int> rdispls(size);
    std::vector<int> indices;
    for (int peer = 0; peer < size; ++peer)
    {
        // This map is local to the serial owner, independent of the peer.
        if (peer == 0)
        {
            serial.cal_ap_indexes(peer, &indices);
            outgoing.reserve(indices.size() * static_cast<std::size_t>(size));
        }
        sendcounts[peer] = static_cast<int>(indices.size());
        sdispls[peer] = static_cast<int>(outgoing.size());
        outgoing.insert(outgoing.end(), indices.begin(), indices.end());
    }
    exchange_indices(outgoing, sendcounts, sdispls, incoming, recvcounts, rdispls);

    outgoing.clear();
    for (int peer = 0; peer < size; ++peer)
    {
        // The reverse lists depend on the distribution and on each source.
        const int *recv_ptr = incoming.data() + rdispls[peer];
        distributed.receive_ap_indexes(peer, recv_ptr, recvcounts[peer]);
        distributed.cal_orb_indexes(peer, &indices);
        sendcounts[peer] = static_cast<int>(indices.size());
        sdispls[peer] = static_cast<int>(outgoing.size());
        outgoing.insert(outgoing.end(), indices.begin(), indices.end());
    }
    exchange_indices(outgoing, sendcounts, sdispls, incoming, recvcounts, rdispls);
    for (int peer = 0; peer < size; ++peer)
    {
        const int *recv_ptr = incoming.data() + rdispls[peer];
        serial.receive_orb_indexes(peer, recv_ptr, recvcounts[peer]);
    }
}

template <typename T, typename Source, typename Destination>
void exchange_values(Source &from, Destination &to, int size)
{
    std::vector<int> sendcounts(size);
    std::vector<int> recvcounts(size);
    std::vector<int> sdispls(size);
    std::vector<int> rdispls(size);
    from.get_value_size(sendcounts.data());
    to.get_value_size(recvcounts.data());
    const std::size_t out_total = offsets(sendcounts, sdispls);
    const std::size_t in_total = offsets(recvcounts, rdispls);
    // Scalar entries are fully written before the first read, so default
    // initialization avoids redundant zero-fill while class types still construct.
    std::unique_ptr<T[]> outgoing(new T[out_total]);
    std::unique_ptr<T[]> incoming(new T[in_total]);
    for (int peer = 0; peer < size; ++peer)
    {
        if (sendcounts[peer])
        {
            T *send_ptr = outgoing.get() + sdispls[peer];
            from.pack_data(peer, send_ptr);
        }
    }
    Parallel_Common::alltoallv(
        outgoing.get(), sendcounts.data(), sdispls.data(),
        incoming.get(), recvcounts.data(), rdispls.data(), MPI_COMM_WORLD);

    // Multiple serial owners can add to one distributed image. Preserve
    // sender order, even when the receiver has only a subset of its columns.
    for (int peer = 0; peer < size; ++peer)
    {
        if (recvcounts[peer])
        {
            const T *recv_ptr = incoming.get() + rdispls[peer];
            to.receive_data(peer, recv_ptr);
        }
    }
}
} // namespace

// transferSerials2Parallels
template <typename TR>
void transferSerials2Parallels(const hamilt::HContainer<TR> &hR_s, hamilt::HContainer<TR> *hR_p)
{
    const int size = Parallel_Common::comm_size(MPI_COMM_WORLD);
    HTransSerial<TR> serial(size, const_cast<HContainer<TR> *>(&hR_s));
    HTransPara<TR> distributed(size, hR_p);
    exchange_maps(serial, distributed, size);
    exchange_values<TR>(serial, distributed, size);
}

// transferParallels2Serials
template <typename TR>
void transferParallels2Serials(const hamilt::HContainer<TR> &hR_p, hamilt::HContainer<TR> *hR_s)
{
    const int size = Parallel_Common::comm_size(MPI_COMM_WORLD);
    HTransPara<TR> distributed(size, const_cast<HContainer<TR> *>(&hR_p));
    HTransSerial<TR> serial(size, hR_s);
    exchange_maps(serial, distributed, size);
    exchange_values<TR>(distributed, serial, size);
}

template <typename TR>
void gatherParallels(const hamilt::HContainer<TR> &hR_p, hamilt::HContainer<TR> *hR_s, const int serial_rank)
{
    // gather <IJR>s from all ranks to serial_rank
    int my_rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    std::vector<int> para_ijrs = hR_p.get_ijr_info();
    if (my_rank == serial_rank)
    {
        hR_s->insert_ijrs(&para_ijrs);
        for (int i = 0; i < size; ++i)
        {
            if (i == serial_rank)
            {
                continue;
            }
            std::vector<int> tmp_ijrs;
            MPI_Status status;
            int tmp_size = 0;
            MPI_Recv(&tmp_size, 1, MPI_INT, i, 0, MPI_COMM_WORLD, &status);
            tmp_ijrs.resize(tmp_size);
            MPI_Recv(tmp_ijrs.data(), tmp_ijrs.size(), MPI_INT, i, 0, MPI_COMM_WORLD, &status);
            hR_s->insert_ijrs(&tmp_ijrs);
        }
        hR_s->allocate();
    }
    else
    {
        int tmp_size = para_ijrs.size();
        MPI_Send(&tmp_size, 1, MPI_INT, serial_rank, 0, MPI_COMM_WORLD);
        MPI_Send(para_ijrs.data(), para_ijrs.size(), MPI_INT, serial_rank, 0, MPI_COMM_WORLD);
    }
    // gather values from Parallels to target serial_rank
    transferParallels2Serial(hR_p, hR_s, serial_rank);
}

// specialize for double and std::complex<double>
template void transferSerial2Parallels(
    const hamilt::HContainer<double> &hR_s, hamilt::HContainer<double> *hR_p, const int serial_rank);
template void transferSerial2Parallels(
    const hamilt::HContainer<std::complex<double>> &hR_s, hamilt::HContainer<std::complex<double>> *hR_p,
    const int serial_rank);
template void transferParallels2Serial(
    const hamilt::HContainer<double> &hR_p, hamilt::HContainer<double> *hR_s, const int serial_rank);
template void transferParallels2Serial(
    const hamilt::HContainer<std::complex<double>> &hR_p, hamilt::HContainer<std::complex<double>> *hR_s,
    const int serial_rank);
template void transferSerials2Parallels(const hamilt::HContainer<double> &hR_s, hamilt::HContainer<double> *hR_p);
template void transferSerials2Parallels(
    const hamilt::HContainer<std::complex<double>> &hR_s, hamilt::HContainer<std::complex<double>> *hR_p);

template void transferParallels2Serials(const hamilt::HContainer<double> &hR_p, hamilt::HContainer<double> *hR_s);
template void transferParallels2Serials(
    const hamilt::HContainer<std::complex<double>> &hR_p, hamilt::HContainer<std::complex<double>> *hR_s);
template void gatherParallels(
    const hamilt::HContainer<double> &hR_p, hamilt::HContainer<double> *hR_s, const int serial_rank);
template void gatherParallels(
    const hamilt::HContainer<std::complex<double>> &hR_p, hamilt::HContainer<std::complex<double>> *hR_s,
    const int serial_rank);

} // namespace hamilt

#endif // __MPI