/*
 * (C) Copyright 2026 UCAR
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 */

#pragma once

#include <string>

#include "atlas/field/FieldSet.h"
#include "atlas/functionspace/FunctionSpace.h"
#include "oops/util/parameters/Parameter.h"
#include "oops/util/parameters/RequiredParameter.h"
#include "vader/RecipeBase.h"

namespace vader {

class MoleFractionOfCarbonDioxideInAir_A_Parameters : public RecipeParametersBase {
  OOPS_CONCRETE_PARAMETERS(MoleFractionOfCarbonDioxideInAir_A_Parameters, RecipeParametersBase)

 public:
  oops::RequiredParameter<std::string> name{
      "recipe name",
      this};

  // Default is the constant used in fv3-jedi
  oops::Parameter<double> moleFraction{
      "mole fraction",
      4.07e-4,
      this};
};

// -------------------------------------------------------------------------------------------------
/*! \brief Sets carbon dioxide mole fraction (mol mol-1) to a constant.
 *
 * air_temperature is an ingredient only to provide the grid and number of levels.
 *
 * This recipe implements the nonlinear transform only.
 */

class MoleFractionOfCarbonDioxideInAir_A : public RecipeBase {
 public:
    static const char Name[];
    static const oops::Variables Ingredients;

    typedef MoleFractionOfCarbonDioxideInAir_A_Parameters Parameters_;

    MoleFractionOfCarbonDioxideInAir_A(const Parameters_ &, const VaderConfigVars &);

    std::string name() const override;
    oops::Variable product() const override;
    oops::Variables ingredients() const override;
    size_t productLevels(const atlas::FieldSet &) const override;
    atlas::FunctionSpace productFunctionSpace(const atlas::FieldSet &) const override;
    void executeNL(atlas::FieldSet &) override;

 private:
    const double moleFraction_;
};

}  // namespace vader
