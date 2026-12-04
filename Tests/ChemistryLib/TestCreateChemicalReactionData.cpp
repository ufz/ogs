// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include <gtest/gtest.h>

#include <stdexcept>

#include "BaseLib/ConfigTree.h"
#include "ChemistryLib/SelfContainedSolverData/ChemicalReaction.h"
#include "ChemistryLib/SelfContainedSolverData/CreateChemicalReactionData.h"
#include "Tests/TestTools.h"

namespace
{
auto createChemicalReactionData(char const xml[])
{
    auto ptree = Tests::readXml(xml);
    BaseLib::ConfigTree const config(std::move(ptree), "",
                                     BaseLib::ConfigTree::onerror,
                                     BaseLib::ConfigTree::onwarning);
    return ChemistryLib::SelfContainedSolverData::createChemicalReactionData(
        config.getConfigSubtree("chemical_reactions"));
}
}  // namespace

TEST(ChemistryLib, CreateChemicalReactionDataFirstOrderReaction)
{
    char const xml[] =
        "<chemical_reactions>"
        "  <chemical_reaction>"
        "    <stoichiometric_coefficients>-1 1</stoichiometric_coefficients>"
        "    <reaction_type>FirstOrderReaction</reaction_type>"
        "    <first_order_rate_constant>0.5</first_order_rate_constant>"
        "  </chemical_reaction>"
        "  <chemical_reaction>"
        "    <stoichiometric_coefficients>0 -1</stoichiometric_coefficients>"
        "    <reaction_type>FirstOrderReaction</reaction_type>"
        "    <first_order_rate_constant>2</first_order_rate_constant>"
        "  </chemical_reaction>"
        "</chemical_reactions>";

    auto const reactions = createChemicalReactionData(xml);

    ASSERT_EQ(2, reactions.size());
    EXPECT_EQ((std::vector<double>{-1, 1}),
              reactions[0]->stoichiometric_vector);
    EXPECT_EQ(0.5, reactions[0]->getKineticPrefactor());
    EXPECT_EQ((std::vector<double>{0, -1}),
              reactions[1]->stoichiometric_vector);
    EXPECT_EQ(2, reactions[1]->getKineticPrefactor());
}

TEST(ChemistryLib, CreateChemicalReactionDataUnknownReactionType)
{
    char const xml[] =
        "<chemical_reactions>"
        "  <chemical_reaction>"
        "    <stoichiometric_coefficients>-1 1</stoichiometric_coefficients>"
        "    <reaction_type>FirstOrderReactio</reaction_type>"
        "    <first_order_rate_constant>0.5</first_order_rate_constant>"
        "  </chemical_reaction>"
        "</chemical_reactions>";

    EXPECT_THROW(createChemicalReactionData(xml), std::runtime_error);
}
