// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include <gtest/gtest.h>

#include <memory>
#include <vector>

#include "MeshLib/Mesh.h"
#include "ProcessLib/Output/Output.h"
#include "ProcessLib/Output/OutputFormat.h"

namespace
{
ProcessLib::Output makeOutputWithFixedTimes(
    std::vector<double>&& fixed_output_times,
    std::vector<std::unique_ptr<MeshLib::Mesh>> const& meshes)
{
    return ProcessLib::Output(
        std::make_unique<ProcessLib::OutputVTKFormat>("", "", "", false, 0),
        false,
        ProcessLib::OutputDataSpecification({}, std::move(fixed_output_times),
                                            {}, false),
        {}, meshes);
}
}  // namespace

// Pins that calculateUniqueFixedTimesForAllOutputs merges the fixed times of
// all outputs into one sorted, duplicate-free list: a "submesh_residuum_output"
// with its own fixed_output_times is just another entry in that list.
TEST(ProcessLibOutput, CalculateUniqueFixedTimesForAllOutputsMergesAllOutputs)
{
    std::vector<std::unique_ptr<MeshLib::Mesh>> const meshes;

    std::vector<ProcessLib::Output> outputs;
    // regular output
    outputs.push_back(makeOutputWithFixedTimes({1.0, 3.0}, meshes));
    // submesh residuum output stand-in
    outputs.push_back(makeOutputWithFixedTimes({2.0, 3.0}, meshes));

    auto const fixed_times =
        ProcessLib::calculateUniqueFixedTimesForAllOutputs(outputs);

    std::vector<double> const expected = {1.0, 2.0, 3.0};
    ASSERT_EQ(expected, fixed_times);
}
