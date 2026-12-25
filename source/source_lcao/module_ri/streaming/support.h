#ifndef ABACUS_RIRS_SUPPORT_H
#define ABACUS_RIRS_SUPPORT_H
#include "sample.h"
#include "matrix_collective.h"
#include "source_base/matrix3.h"
#include <sstream>
#include <sys/socket.h>
#include <sys/un.h>
#include <unistd.h>
#include <cstddef>
#include <cstdlib>
#include <cstring>

namespace rirs
{
// The parent of both MPI launches owns an abstract Linux socket.
// Only rank zero exchanges unwrapped, per-atom Cartesian displacements.
inline void transfer(Points& offsets, bool send_grid)
{
    static_assert(sizeof(Point)==3*sizeof(double),"packed offsets");
    const char* key=std::getenv("RIRS_GRID_SOCKET");
    sockaddr_un addr{};
    addr.sun_family=AF_UNIX;
    if (!key || std::strlen(key)+1>=sizeof(addr.sun_path))
        throw std::runtime_error("invalid grid socket");
    std::memcpy(addr.sun_path+1,key,std::strlen(key));
    int fd=socket(AF_UNIX,SOCK_STREAM,0);
    if (fd<0) throw std::runtime_error("grid socket failed");
    if (connect(fd,reinterpret_cast<sockaddr*>(&addr),
                offsetof(sockaddr_un,sun_path)+1+std::strlen(key))!=0)
    {
        close(fd);
        throw std::runtime_error("grid connection failed");
    }
    char* data=reinterpret_cast<char*>(offsets.data());
    size_t left=offsets.size()*sizeof(Point);
    while (left)
    {
        ssize_t done=send_grid?send(fd,data,left,MSG_NOSIGNAL):recv(fd,data,left,0);
        if (done<=0)
        {
            close(fd);
            throw std::runtime_error("incomplete grid transfer");
        }
        left-=done;
        data+=done;
    }
    close(fd);
}
// An EXX initialization owns one reference. Offsets are Cartesian so
// neither a wrapped centre nor cell strain can stretch an atomic grid.
struct ReferenceGrid
{
    Points offsets;
    std::vector<int> first;
    std::vector<int> species;
    ModuleBase::Matrix3 lattice;

    Points translated(const Points& centers) const
    {
        Points points(offsets.size());
        for (size_t atom=0;atom<centers.size();++atom)
            for (int i=first[atom];i<first[atom+1];++i)
                points[i]=centers[atom]+offsets[i];
        return points;
    }

    template<class Basis>
    Points sample(const Geometry& g,const Basis& basis,int alpha,int lp,double cutoff,
                  int rank,int size,MPI_Comm comm)
    {
        const int nat=g.type.size();
        Points centers(nat);
        std::vector<size_t> origins(nat);
        for (size_t j=0;j<g.images.size();++j)
        {
            const Image& image=g.images[j];
            if (image.second==std::array<int,3>{0,0,0})
            {
                centers[image.first]=g.centers[j];
                origins[image.first]=j;
            }
        }
        std::vector<int> boundaries=g.ao;
        for (int& i:boundaries) i=dimension(size_t(i)*alpha);
        if (first==boundaries && species==g.type) return translated(centers);
        species=g.type;
        first.swap(boundaries);
        offsets.assign(first.back(),Point());
        lattice=g.lattice;
        const bool paired=std::getenv("RIRS_GRID_SOCKET");
        if (paired && !std::getenv("RIRS_IDEAL"))
        {
            if (!rank) transfer(offsets,false);
            double* buffer=reinterpret_cast<double*>(offsets.data());
            const size_t count=size_t(3)*first.back();
            broadcast_matrix(buffer,count,comm);
            // Cross-process strain tests may supply the centre lattice in bohr.
            const char* reference=std::getenv("RIRS_REFERENCE_LATTICE");
            if (reference)
            {
                std::istringstream rows(reference);
                if (!(rows>>lattice.e11>>lattice.e12>>lattice.e13
                          >>lattice.e21>>lattice.e22>>lattice.e23
                          >>lattice.e31>>lattice.e32>>lattice.e33) || !(rows>>std::ws).eof())
                    throw std::invalid_argument("expected nine entries for RIRS_REFERENCE_LATTICE");
            }
        }
        else
        {
            int la=0;
            for (const typename Basis::value_type& orbitals:basis)
            {
                const int l=int(orbitals.size())-1;
                la=std::max(la,l);
            }
            const ImageCells cells(g.centers,cutoff);
            for (size_t a=rank;a<size_t(nat);a+=size)
            {
                const Points samples=g.grid(a,alpha,la,lp,cutoff,basis,cells,origins[a]);
                for (size_t i=0;i<samples.size();++i)
                    offsets[first[a]+i]=samples[i]-centers[a];
            }
            double* buffer=reinterpret_cast<double*>(offsets.data());
            const size_t count=size_t(3)*first.back();
            sum_matrix(buffer,count,comm);
            if (paired && !rank) transfer(offsets,true);
        }
        return translated(centers);
    }
};
} // namespace rirs
#endif
