#pragma once
#include <RI/physics/Exx.h>
#include <mpi.h>
#include <nvtx3/nvToolsExt.h>
#include <memory>
class UnitCell;
class LCAO_Orbitals;
namespace s2 {
using Blocks=std::map<int,std::map<std::pair<int,std::array<int,3>>,RI::Tensor<double>>>;
struct Plan;
std::shared_ptr<Plan> prepare(const UnitCell&,const LCAO_Orbitals&,MPI_Comm,int);
const std::vector<double>& derivatives(Plan&,bool);
double compute(Plan&,const Blocks&,Blocks&);
}
