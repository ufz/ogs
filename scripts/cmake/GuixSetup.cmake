cmake_path(CONVERT "$ENV{PATH}" TO_CMAKE_PATH_LIST _guix_paths)
list(FILTER _guix_paths INCLUDE REGEX
     "^/gnu/store/[a-z0-9]+-profile/(bin|sbin)$"
)

if(NOT DEFINED ENV{GUIX_ENVIRONMENT} AND NOT DEFINED ENV{NIX_BUILD_TOP}
   AND NOT _guix_paths
)
    return()
endif()

if(DEFINED ENV{GUIX_ENVIRONMENT})
    message(STATUS "Guix environment detected: $ENV{GUIX_ENVIRONMENT}")
endif()
if(DEFINED ENV{NIX_BUILD_TOP})
    message(STATUS "Guix build detected: $ENV{NIX_BUILD_TOP}")
    string(REGEX MATCH
                 "^/gnu/store/([a-z0-9]+)-(.+)-([0-9]+\\.[0-9]+\\.[0-9]+)$"
                 _guix_version_match "${CMAKE_INSTALL_PREFIX}"
    )
    if(_guix_version_match AND OGS_VERSION STREQUAL "NO_VERSION")
        set(OGS_VERSION "${CMAKE_MATCH_3}-guix-${CMAKE_MATCH_1}")
        message(STATUS "Using guix-provided OGS_VERSION=${OGS_VERSION}.")
    endif()
endif()

set(GUIX_BUILD ON CACHE BOOL "" FORCE)
if(NOT _guix_paths)
    set(OGS_BUILD_TESTING OFF CACHE BOOL "" FORCE)
endif()
set(OGS_INSTALL_DEPENDENCIES OFF CACHE BOOL "" FORCE) # handled by guix
set(OGS_CPU_ARCHITECTURE OFF CACHE BOOL "" FORCE) # enables guix --tune
