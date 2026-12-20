// SPDX-FileCopyrightText: Copyright (c) OpenGeoSys Community (opengeosys.org)
// SPDX-License-Identifier: BSD-3-Clause

#include <gtest/gtest.h>

#include <memory>
#include <vector>

#include "Applications/FileIO/Legacy/createSurface.h"
#include "GeoLib/EarClippingTriangulation.h"
#include "GeoLib/GEOObjects.h"
#include "GeoLib/IO/XmlIO/Boost/BoostXmlGmlInterface.h"
#include "GeoLib/Polyline.h"
#include "InfoLib/TestInfo.h"

TEST(TestEarClipping, TestEarClippingPolygons)
{
    std::string const name =
        TestInfoLib::TestInfo::data_path + "/MeshGeoToolsLib/buildings.gml";
    GeoLib::GEOObjects geo_objects;
    GeoLib::IO::BoostXmlGmlInterface xml(geo_objects);
    ASSERT_TRUE(xml.readFile(name));
    auto const geo_name = geo_objects.getGeometryNames()[0];
    auto const polygons = *geo_objects.getPolylineVec(geo_name);
    ASSERT_EQ(4, polygons.size());
    for (auto polygon : polygons)
    {
        auto sfc = FileIO::createSurfaceWithEarClipping(*polygon);
        ASSERT_TRUE(sfc != nullptr);
        ASSERT_EQ(sfc->getNumberOfTriangles(),
                  polygon->getNumberOfPoints() - 3);
    }
}
