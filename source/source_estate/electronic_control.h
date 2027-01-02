#ifndef ABACUS_ELECTRONIC_CONTROL_H
#define ABACUS_ELECTRONIC_CONTROL_H

class UnitCell;
struct Input_para;
namespace elecstate
{
class ElecState;
struct Efermi;

// State owned by ElecState for one evaluation at a requested electron count.
struct ElectronicStep
{
    double requested_nelect = 0.0;
    bool two_fermi = false;
    int axis = -1;
    double min_angstrom = 0.0;
    double max_angstrom = 0.0;

    double occupied_nelect = 0.0;
    double fermi_ry = 0.0;
    double reference_ry = 0.0;
    bool request_applied = false;
    bool result_ready = false;
};

// Non-owning access to the request and feedback for one SCF evaluation.
class ElectronicControl
{
  public:
    explicit ElectronicControl(ElecState *electrons) : electrons_(electrons) {}

    bool available() const { return electrons_ != nullptr; }
    void prepare(const UnitCell &cell, const Input_para &input, const ElectronicStep &request);
    ElectronicStep complete(const UnitCell &cell, const Input_para &input, bool converged);

  private:
    ElecState *electrons_;
};

void update_electron_count(
    ElecState &electrons,
    double nelect,
    int nspin,
    double nupdown,
    bool two_fermi);
double electronic_chemical_potential(const Efermi &fermi, bool two_fermi);
} // namespace elecstate

#endif
