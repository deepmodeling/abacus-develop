#pragma once
#include "grid.h"
#include <sys/socket.h>
#include <sys/un.h>
#include <unistd.h>
#include <cstring>

namespace rirs
{
inline bool in_sphere(Point x, Point periods, double radius)
{
    x.x=std::remainder(x.x,periods.x);
    x.y=std::remainder(x.y,periods.y);
    x.z=std::remainder(x.z,periods.z);
    return x.norm2() <= radius*radius;
}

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
} // namespace rirs
