# From https://crascit.com/professional-cmake/
function(useCompilerCache)
    if(NOT PROJECT_IS_TOP_LEVEL)
        return()
    endif()
    find_program(CCACHE_EXECUTABLE ccache)
    if(NOT CCACHE_EXECUTABLE)
        return()
    endif()
    if(MSVC AND NOT DEFINED CMAKE_MSVC_DEBUG_INFORMATION_FORMAT)
        # ccache needs debug information embedded in the object files.
        set(CMAKE_MSVC_DEBUG_INFORMATION_FORMAT
            "$<$<CONFIG:Debug,RelWithDebInfo>:Embedded>" PARENT_SCOPE
        )
    endif()
    set(CCACHE_ENV CCACHE_SLOPPINESS=pch_defines,time_macros
        CACHE STRING
              "List of environment variables for ccache, each in key=value form"
    )
    if(CMAKE_GENERATOR MATCHES "Ninja|Makefiles")
        foreach(lang IN ITEMS C CXX OBJC OBJCXX CUDA)
            if(DEFINED CMAKE_${lang}_COMPILER_LAUNCHER)
                continue()
            endif()
            set(CMAKE_${lang}_COMPILER_LAUNCHER
                ${CMAKE_COMMAND} -E env ${CCACHE_ENV} ${CCACHE_EXECUTABLE}
                PARENT_SCOPE
            )
        endforeach()
    elseif(CMAKE_GENERATOR STREQUAL Xcode)
        list(JOIN CCACHE_ENV "\nexport " setEnv)
        if(NOT setEnv STREQUAL "")
            string(PREPEND setEnv "export ")
        endif()
        foreach(lang IN ITEMS C CXX)
            set(launch${lang} ${CMAKE_BINARY_DIR}/launch-${lang})
            file(
                GENERATE
                OUTPUT "${launch${lang}}"
                CONTENT
                    "#!/bin/bash\n${setEnv}\nexec \"${CCACHE_EXECUTABLE}\" \"${CMAKE_${lang}_COMPILER}\" \"$@\"\n"
                    FILE_PERMISSIONS
                    OWNER_READ
                    OWNER_WRITE
                    OWNER_EXECUTE
            )
        endforeach()
        set(CMAKE_XCODE_ATTRIBUTE_CC ${launchC} PARENT_SCOPE)
        set(CMAKE_XCODE_ATTRIBUTE_CXX ${launchCXX} PARENT_SCOPE)
        set(CMAKE_XCODE_ATTRIBUTE_LD ${launchC} PARENT_SCOPE)
        set(CMAKE_XCODE_ATTRIBUTE_LDPLUSPLUS ${launchCXX} PARENT_SCOPE)

    elseif(CMAKE_GENERATOR MATCHES "Visual Studio")
        cmake_path(NATIVE_PATH CCACHE_EXECUTABLE ccacheExe)
        list(JOIN CCACHE_ENV "\nset " setEnv)
        if(NOT setEnv STREQUAL "")
            string(PREPEND setEnv "set ")
        endif()
        file(WRITE ${CMAKE_BINARY_DIR}/launch-cl.cmd
             "@echo off\n" "${setEnv}\n"
             "\"${ccacheExe}\" \"${CMAKE_C_COMPILER}\" %*\n"
        )
        list(FILTER CMAKE_VS_GLOBALS EXCLUDE REGEX
             "^(CLTool(Path|Exe)|TrackFileAccess)=.*$"
        )
        list(APPEND CMAKE_VS_GLOBALS CLToolPath=${CMAKE_BINARY_DIR}
             CLToolExe=launch-cl.cmd TrackFileAccess=false
        )
        set(CMAKE_VS_GLOBALS "${CMAKE_VS_GLOBALS}" PARENT_SCOPE)
    endif()

    message(STATUS "Using ccache (${CCACHE_EXECUTABLE}).")

    if(NOT CMAKE_BUILD_TYPE STREQUAL "Debug")
        set(CMAKE_DISABLE_PRECOMPILE_HEADERS ON PARENT_SCOPE)
        message(STATUS "Precompiled headers disabled because of non-Debug "
                       "build with ccache."
        )
    endif()
endfunction()
