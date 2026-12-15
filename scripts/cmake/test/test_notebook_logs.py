"""Check notebook log names in an isolated CMake project."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[3]
CMAKE = sys.argv.pop(1) if len(sys.argv) > 1 else "cmake"
CTEST = sys.argv.pop(1) if len(sys.argv) > 1 else "ctest"

PROJECT = r"""
cmake_minimum_required(VERSION 3.31)
project(NotebookLogNames NONE)
enable_testing()
set(PROJECT_SOURCE_DIR "@SOURCE@")
set(Data_SOURCE_DIR "${CMAKE_CURRENT_SOURCE_DIR}")
set(Data_BINARY_DIR "${CMAKE_BINARY_DIR}/data")
set(OGS_BUILD_CLI ON)
set(OGS_BUILD_TESTING ON)
set(ogs.ctest.large_runtime 100)
add_executable(ogs IMPORTED GLOBAL)
set_property(TARGET ogs PROPERTY IMPORTED_LOCATION "${CMAKE_COMMAND}")
function(current_dir_as_list base output)
  set(${output} HeatConduction PARENT_SCOPE)
endfunction()
include("@SOURCE@/scripts/cmake/test/AddTest.cmake")
include("@SOURCE@/scripts/cmake/test/NotebookTest.cmake")
set(OGS_USE_PIP ON)
set(UV_TOOL_PATH "${CMAKE_COMMAND}")
NotebookTest(NOTEBOOKFILE first/heatpipe.py)
NotebookTest(NOTEBOOKFILE second/heatpipe.py)
"""


class TestNotebookLogs(unittest.TestCase):
    def test_log_names(self):
        with tempfile.TemporaryDirectory() as temp:
            source = Path(temp) / "source"
            source.mkdir()
            (source / "CMakeLists.txt").write_text(
                PROJECT.replace("@SOURCE@", SOURCE.as_posix()), encoding="utf-8"
            )
            build = Path(temp) / "build"
            subprocess.run(
                [CMAKE, "-S", str(source), "-B", str(build)],
                check=True,
                capture_output=True,
                text=True,
            )
            data = json.loads(
                subprocess.check_output(
                    [CTEST, "-C", "Release", "--show-only=json-v1"],
                    cwd=build,
                    text=True,
                )
            )
            nb_data = [test for test in data["tests"] if test["name"].startswith("nb-")]
            nb_tests = {test["name"]: test["command"] for test in nb_data}
            notebook_logs = [
                arg
                for command in nb_tests.values()
                for arg in command
                if arg.startswith("-DLOG_FILE_BASENAME=")
            ]
            # Report names and commands so a failure shows whether the
            # notebook tests are missing or their arguments differ.
            assert (
                len(notebook_logs) == 2
            ), f"expected 2 nb-* tests, got {sorted(nb_tests)}: {nb_tests}"
            assert (
                len(set(notebook_logs)) == 2
            ), f"duplicate LOG_FILE_BASENAME {notebook_logs} for {nb_tests}"
            # The default skip pattern needs the log relayed to CTest.
            for test in nb_data:
                assert (
                    "-DECHO_LOG=ON" in test["command"]
                ), f"{test['name']}: {test['command']}"
                skip_properties = [
                    prop["value"]
                    for prop in test["properties"]
                    if prop["name"] == "SKIP_REGULAR_EXPRESSION"
                ]
                assert skip_properties == [
                    ["ZMQError: Address already in use"]
                ], f"{test['name']}: {test['properties']}"


if __name__ == "__main__":
    unittest.main()
