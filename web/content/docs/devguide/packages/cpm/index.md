+++
date = "2021-02-11T10:46:00"
title = "CMake dependency management"
author = "Lars Bilke"
weight = 1041

aliases = ["/docs/devguide/advanced/cpm"]

[menu]
  [menu.devguide]
    parent = "packages"
+++

## Choosing dependencies

Start with a clean build directory when changing compilers or switching between
system and bundled libraries. For example, to prefer an existing installation
and share downloaded sources between builds, run

```bash
export CPM_SOURCE_CACHE="$HOME/.cache/CPM"
cmake --preset release -DCMAKE_PREFIX_PATH=/path/to/install
```

[Dependencies.cmake](https://gitlab.opengeosys.org/ogs/ogs/-/blob/master/scripts/cmake/Dependencies.cmake)
uses [CPM](https://github.com/cpm-cmake/CPM.cmake#options) to build libraries
alongside OGS. `CPMFindPackage` tries an installed package before downloading
sources. `CPM_DOWNLOAD_ALL=ON` skips that search for CPM packages. Other
dependencies use pinned sources directly. The build products live in `_deps`
in the build directory.

[DependenciesExternalProject.cmake](https://gitlab.opengeosys.org/ogs/ogs/-/blob/master/scripts/cmake/DependenciesExternalProject.cmake)
handles libraries that need a separate build, including HDF5, VTK and PETSc.
CMake builds them during configuration when no suitable installation is found.
Use `-DOGS_BUILD_VTK=ON`, for example, to request a local build. A matching
source archive in `OGS_EXTERNAL_DEPENDENCIES_CACHE` also requests a local build.
VTK archives must already contain the platform patches. OGS applies the patches
in `scripts/cmake` to Git checkouts automatically.

## Reusing builds

External builds normally live under `_ext` in the build directory. With a
shared `CPM_SOURCE_CACHE` outside that directory, they live under
`$CPM_SOURCE_CACHE/_ext/<package>/<hash>`. The key includes the generator,
build type, compiler paths and versions, and external project arguments.
For example, serial and MPI builds can share downloaded sources while keeping
their compiled libraries separate. Without a shared cache, CPM keeps patched
sources in `_deps/sources` under the build directory.

After an interrupted build, run the same configure command again. CMake records
a successful installation only after the external build completes.

## Distribution builds

The `wheel` preset configures the native build for pip. The source distribution
includes the version manifest and the VTK patches. The Guix manifests select
CMake 4 from the pinned channel and supply libraries from the Guix store.
See the [Guix instructions](https://gitlab.opengeosys.org/ogs/ogs/-/blob/master/scripts/guix/README.md)
for development shells and tests.
