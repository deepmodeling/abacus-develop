#include "source_base/constants.h"
#include "source_relax/socket_constant_potential.h"

#include "gtest/gtest.h"

#include <limits>
#include <locale>
#include <stdexcept>
#include <string>

namespace
{
const std::string metadata = "NELECT:8.25,neutral_electrons:8";
}

TEST(SocketConstantPotentialTest, OrdinaryInitDoesNotEnableElectronControl)
{
    EXPECT_FALSE(SocketCP::parse_init("").enabled);
    EXPECT_FALSE(SocketCP::parse_init("label:ordinary,unused:123").enabled);
    EXPECT_THROW(SocketCP::checked_nelect(SocketCP::Configuration(), 8.0, 1), std::runtime_error);
}

TEST(SocketConstantPotentialTest, FractionalElectronRequestIsPreserved)
{
    const SocketCP::Configuration config = SocketCP::parse_init(metadata);
    const double nelect = SocketCP::checked_nelect(config, 8.3125, 0);
    EXPECT_TRUE(config.enabled);
    EXPECT_DOUBLE_EQ(8.3125, nelect);
}

TEST(SocketConstantPotentialTest, ConstantPotentialInitRequiresCompleteMetadata)
{
    EXPECT_THROW(SocketCP::parse_init("NELECT:8"), std::runtime_error);
    EXPECT_THROW(SocketCP::parse_init("neutral_electrons:8"), std::runtime_error);
    EXPECT_TRUE(SocketCP::parse_init("NELECT:8,neutral_electrons:8").enabled);
    EXPECT_THROW(SocketCP::parse_init(metadata + ",NELECT:9"), std::runtime_error);
    EXPECT_THROW(SocketCP::parse_init(metadata + ",neutral_electrons:8"), std::runtime_error);
}

TEST(SocketConstantPotentialTest, InitRejectsInvalidNumericalValues)
{
    EXPECT_THROW(SocketCP::parse_init("NELECT:8junk,neutral_electrons:8"), std::runtime_error);
    EXPECT_THROW(SocketCP::parse_init("NELECT:0,neutral_electrons:8"), std::runtime_error);
    EXPECT_THROW(SocketCP::parse_init("NELECT:8,neutral_electrons:-1"), std::runtime_error);
}

TEST(SocketConstantPotentialTest, PotentialWindowsSupportEachCartesianAxis)
{
    for (int axis = 0; axis < 3; ++axis)
    {
        const SocketCP::Configuration config = SocketCP::parse_init(
            metadata + ",potential_average_axis:" + std::string(1, 'x' + axis) +
            ",potential_average_min_A:12.5,potential_average_max_A:15");
        EXPECT_EQ(axis, config.axis);
        EXPECT_DOUBLE_EQ(12.5, config.minimum_A);
        EXPECT_DOUBLE_EQ(15.0, config.maximum_A);
    }
}

TEST(SocketConstantPotentialTest, PotentialWindowRejectsInvalidOrMissingBounds)
{
    EXPECT_THROW(SocketCP::parse_init(metadata + ",potential_average_axis:xy"), std::runtime_error);
    EXPECT_THROW(
        SocketCP::parse_init(metadata + ",potential_average_axis:z,potential_average_min_A:1"), std::runtime_error);
    EXPECT_THROW(
        SocketCP::parse_init(
            metadata + ",potential_average_axis:z,potential_average_min_A:2,potential_average_max_A:1"),
        std::runtime_error);
    EXPECT_THROW(
        SocketCP::parse_init(
            metadata + ",potential_average_axis:z,potential_average_min_A:-1,potential_average_max_A:2"),
        std::runtime_error);
}

TEST(SocketConstantPotentialTest, RejectsRemovedStrideEvenForOrdinaryInit)
{
    EXPECT_THROW(SocketCP::parse_init("solvation_update_stride:1"), std::runtime_error);
    EXPECT_THROW(SocketCP::parse_init(metadata + ",solvation_update_stride:5"), std::runtime_error);
}

TEST(SocketConstantPotentialTest, RejectsNeElectrodeAndUnknownFlags)
{
    const SocketCP::Configuration config = SocketCP::parse_init(metadata);
    EXPECT_THROW(SocketCP::checked_nelect(config, 8.0, 1), std::runtime_error);
    EXPECT_THROW(SocketCP::checked_nelect(config, 8.0, 2), std::runtime_error);
    EXPECT_THROW(SocketCP::checked_nelect(config, 8.0, 3), std::runtime_error);
    EXPECT_THROW(SocketCP::checked_nelect(config, 8.0, 4), std::runtime_error);
    EXPECT_THROW(SocketCP::checked_nelect(config, 8.0, -1), std::runtime_error);
}

TEST(SocketConstantPotentialTest, RejectsInvalidElectronRequests)
{
    const SocketCP::Configuration config = SocketCP::parse_init(metadata);
    EXPECT_THROW(SocketCP::checked_nelect(config, 0.0, 0), std::runtime_error);
    EXPECT_THROW(SocketCP::checked_nelect(config, -1.0, 0), std::runtime_error);
    EXPECT_THROW(SocketCP::checked_nelect(config, std::numeric_limits<double>::quiet_NaN(), 0), std::runtime_error);
    EXPECT_THROW(SocketCP::checked_nelect(config, std::numeric_limits<double>::infinity(), 0), std::runtime_error);
}

TEST(SocketConstantPotentialTest, SerializesTheExistingElectronicExtrasKeys)
{
    SocketCP::Observables values;
    values.nelect = 8.125;
    values.fermi_eV = -0.25;
    EXPECT_EQ("{\"fermi_level_eV\":-0.25,\"nelect\":8.125}", SocketCP::serialize_observables(values));
    values.has_workfunction = true;
    values.reference_eV = 4.0;
    values.workfunction_eV = 4.25;
    EXPECT_EQ(
        "{\"fermi_level_eV\":-0.25,\"nelect\":8.125,\"workfunction_eV\":4.25,"
        "\"electrostatic_reference_eV\":4}",
        SocketCP::serialize_observables(values));
}

namespace
{
class DecimalComma : public std::numpunct<char>
{
    char do_decimal_point() const override { return ','; }
};
} // namespace

TEST(SocketConstantPotentialTest, JsonNumbersIgnoreTheGlobalDecimalSeparator)
{
    SocketCP::Observables values;
    values.nelect = 8.125;
    values.fermi_eV = -0.25;
    const std::locale previous = std::locale();
    std::locale::global(std::locale(previous, new DecimalComma));
    const std::string json = SocketCP::serialize_observables(values);
    std::locale::global(previous);
    EXPECT_EQ("{\"fermi_level_eV\":-0.25,\"nelect\":8.125}", json);
}

TEST(SocketElectronicFrameTest, BindingIsScopedAndRejectsNestedRequests)
{
    elecstate::ElectronicSlot slot;
    elecstate::ElectronicStep first;
    elecstate::ElectronicStep second;
    EXPECT_EQ(nullptr, slot.electronic_step);
    {
        SocketCP::ScopedElectronicStep binding(&slot, &first);
        EXPECT_EQ(&first, slot.electronic_step);
        EXPECT_THROW(SocketCP::ScopedElectronicStep nested(&slot, &second), std::runtime_error);
        EXPECT_EQ(&first, slot.electronic_step);
    }
    EXPECT_EQ(nullptr, slot.electronic_step);
    try
    {
        SocketCP::ScopedElectronicStep binding(&slot, &second);
        throw std::runtime_error("evaluation failed");
    }
    catch (const std::runtime_error &)
    {
        EXPECT_EQ(nullptr, slot.electronic_step);
    }
}

TEST(SocketElectronicFrameTest, MissingSlotOnlyAcceptsOrdinaryEvaluation)
{
    elecstate::ElectronicStep step;
    EXPECT_NO_THROW(SocketCP::ScopedElectronicStep ordinary(nullptr, nullptr));
    EXPECT_THROW(SocketCP::ScopedElectronicStep missing(nullptr, &step), std::runtime_error);
}

TEST(SocketElectronicFrameTest, SeparateSolversDoNotShareRequestState)
{
    elecstate::ElectronicSlot first_slot;
    elecstate::ElectronicSlot second_slot;
    elecstate::ElectronicStep first;
    elecstate::ElectronicStep second;
    first.requested_nelect = 8.25;
    second.requested_nelect = 7.75;
    SocketCP::ScopedElectronicStep first_binding(&first_slot, &first);
    {
        SocketCP::ScopedElectronicStep second_binding(&second_slot, &second);
        first_slot.electronic_step->request_applied = true;
        EXPECT_FALSE(second_slot.electronic_step->request_applied);
        EXPECT_DOUBLE_EQ(8.25, first_slot.electronic_step->requested_nelect);
        EXPECT_DOUBLE_EQ(7.75, second_slot.electronic_step->requested_nelect);
    }
    EXPECT_EQ(nullptr, second_slot.electronic_step);
    EXPECT_EQ(&first, first_slot.electronic_step);
}

TEST(SocketElectronicFrameTest, CollectionConvertsPhysicalUnitsAndKeepsZeroFermi)
{
    elecstate::ElectronicStep step;
    step.request_applied = true;
    step.result_ready = true;
    step.occupied_nelect = 8.125;
    step.fermi_ry = 0.0;
    step.reference_ry = 0.25;
    const SocketCP::Configuration config = SocketCP::parse_init(
        "NELECT:8,neutral_electrons:8,potential_average_axis:y,potential_average_min_A:2,potential_average_max_A:3");
    const SocketCP::Observables values = SocketCP::collect_observables(config, step);
    EXPECT_DOUBLE_EQ(0.0, values.fermi_eV);
    EXPECT_DOUBLE_EQ(8.125, values.nelect);
    EXPECT_TRUE(values.has_workfunction);
    EXPECT_DOUBLE_EQ(0.25 * ModuleBase::Ry_to_eV, values.reference_eV);
    EXPECT_DOUBLE_EQ(values.reference_eV, values.workfunction_eV);
}

TEST(SocketElectronicFrameTest, CollectionRejectsMissingOrInvalidPhysicalObservables)
{
    elecstate::ElectronicStep step;
    const SocketCP::Configuration config = SocketCP::parse_init("NELECT:8,neutral_electrons:8");
    const SocketCP::Configuration ordinary;
    EXPECT_THROW(SocketCP::collect_observables(ordinary, step), std::runtime_error);
    EXPECT_THROW(SocketCP::collect_observables(config, step), std::runtime_error);
    step.result_ready = true;
    EXPECT_THROW(SocketCP::collect_observables(config, step), std::runtime_error);
    step.request_applied = true;
    step.occupied_nelect = 0.0;
    EXPECT_THROW(SocketCP::collect_observables(config, step), std::runtime_error);
    step.occupied_nelect = 8.0;
    step.fermi_ry = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(SocketCP::collect_observables(config, step), std::runtime_error);
}
