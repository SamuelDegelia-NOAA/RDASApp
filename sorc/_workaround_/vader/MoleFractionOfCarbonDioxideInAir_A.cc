/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#include <iostream>
#include <string>
#include <vector>

#include "atlas/array.h"
#include "oops/util/Logger.h"
#include "vader/recipes/MoleFractionOfCarbonDioxideInAir.h"

namespace vader
{
// -------------------------------------------------------------------------------------------------

// Static attribute initialization
const char MoleFractionOfCarbonDioxideInAir_A::Name[] = "MoleFractionOfCarbonDioxideInAir_A";
const oops::Variables MoleFractionOfCarbonDioxideInAir_A::Ingredients{
    std::vector<std::string>{"air_temperature"}};

// Register the maker
static RecipeMaker<MoleFractionOfCarbonDioxideInAir_A> makerMoleFractionOfCarbonDioxideInAir_A_(
    MoleFractionOfCarbonDioxideInAir_A::Name);

MoleFractionOfCarbonDioxideInAir_A::MoleFractionOfCarbonDioxideInAir_A(
    const Parameters_ & params, const VaderConfigVars & /*configVariables*/) :
    moleFraction_{params.moleFraction.value()}
{
    oops::Log::trace() <<
      "MoleFractionOfCarbonDioxideInAir_A::MoleFractionOfCarbonDioxideInAir_A(params)"
      << std::endl;
}

std::string MoleFractionOfCarbonDioxideInAir_A::name() const
{
    return MoleFractionOfCarbonDioxideInAir_A::Name;
}

oops::Variable MoleFractionOfCarbonDioxideInAir_A::product() const
{
    return oops::Variable{"mole_fraction_of_carbon_dioxide_in_air"};
}

oops::Variables MoleFractionOfCarbonDioxideInAir_A::ingredients() const
{
    return MoleFractionOfCarbonDioxideInAir_A::Ingredients;
}

size_t MoleFractionOfCarbonDioxideInAir_A::productLevels(
    const atlas::FieldSet & afieldset) const
{
    return afieldset.field("air_temperature").shape(1);
}

atlas::FunctionSpace MoleFractionOfCarbonDioxideInAir_A::productFunctionSpace(
    const atlas::FieldSet & afieldset) const
{
    return afieldset.field("air_temperature").functionspace();
}

// -------------------------------------------------------------------------------------------------

void MoleFractionOfCarbonDioxideInAir_A::executeNL(atlas::FieldSet & afieldset)
{
    oops::Log::trace() << "entering MoleFractionOfCarbonDioxideInAir_A::executeNL" << std::endl;

    auto co2_view = atlas::array::make_view<double, 2>(
        afieldset.field("mole_fraction_of_carbon_dioxide_in_air"));
    co2_view.assign(moleFraction_);

    oops::Log::trace() << "leaving MoleFractionOfCarbonDioxideInAir_A::executeNL" << std::endl;
}

}  // namespace vader
