# Load the version manifest shared with the website and container builds.
function(ogs_read_versions)
    set(versions_file "${PROJECT_SOURCE_DIR}/web/data/versions.json")
    set_property(
        DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${versions_file}"
    )
    file(READ "${versions_file}" ogs)

    # Keep the dotted keys used by OGS_DEPENDENCY_VERSIONS. Array entries use
    # zero-based suffixes (e.g. libraries.vtk.options_0.cmake_1).
    set(groups ogs)
    while(groups)
        list(POP_BACK groups prefix)
        set(json "${${prefix}}")
        unset(${prefix})
        string(JSON type TYPE "${json}")
        string(JSON count LENGTH "${json}")
        if(NOT count)
            continue()
        endif()
        math(EXPR last "${count} - 1")
        foreach(index RANGE 0 ${last} 1)
            if(type STREQUAL "ARRAY")
                list(APPEND ${prefix} ${index})
                set(key ${index})
                set(name "${prefix}_${index}")
            else()
                string(JSON key MEMBER "${json}" ${index})
                set(name "${prefix}.${key}")
            endif()
            string(JSON ${name} GET "${json}" "${key}")
            string(JSON kind TYPE "${json}" "${key}")
            if(kind MATCHES "^(OBJECT|ARRAY)$")
                list(APPEND groups "${name}")
            else()
                set(${name} "${${name}}" PARENT_SCOPE)
            endif()
        endforeach()
        if(type STREQUAL "ARRAY")
            set(${prefix} "${${prefix}}" PARENT_SCOPE)
        endif()
    endwhile()
endfunction()

ogs_read_versions()

# cmake-lint: disable=W0106,C0103
set(CACHE{OGS_DEPENDENCY_VERSIONS}
    TYPE STRING HELP "Overwrite versions.json; syntax: 'key=value;key=value'"
    VALUE ""
)
foreach(version IN LISTS OGS_DEPENDENCY_VERSIONS)
    if("${version}" MATCHES "^([^=]+)=(.*)$")
        message(
            STATUS
                "Overwriting versions.json: ogs.${CMAKE_MATCH_1} = ${CMAKE_MATCH_2} (default ${ogs.${CMAKE_MATCH_1}})"
        )
        set(ogs.${CMAKE_MATCH_1} "${CMAKE_MATCH_2}")
    endif()
endforeach()
