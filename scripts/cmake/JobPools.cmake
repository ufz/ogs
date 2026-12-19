# Job pools are only supported by Ninja generators.
if(NOT CMAKE_GENERATOR MATCHES "Ninja")
    return()
endif()

# From https://www.youtube.com/watch?v=8y7UuAG3Z0g (minute 52)
cmake_host_system_information(RESULT _memfree QUERY AVAILABLE_PHYSICAL_MEMORY)
cmake_host_system_information(RESULT _cores QUERY NUMBER_OF_PHYSICAL_CORES)
message(
    STATUS "Number of physical cores: ${_cores}, Free memory: ${_memfree} MB"
)
# An empty CMAKE_BUILD_PARALLEL_LEVEL requests the generator default.
if("$ENV{CMAKE_BUILD_PARALLEL_LEVEL}" MATCHES "^[1-9][0-9]*$"
   AND _cores GREATER "$ENV{CMAKE_BUILD_PARALLEL_LEVEL}"
)
    set(_cores "$ENV{CMAKE_BUILD_PARALLEL_LEVEL}")
endif()

# Bound concurrent jobs by available memory and CPU capacity.
function(setup_job_pool name mem_per_task)
    math(EXPR res "${_memfree} / ${mem_per_task}")
    if(res LESS 1)
        set(res 1)
    elseif(res GREATER _cores AND _cores GREATER 0)
        set(res ${_cores})
    endif()
    message(STATUS "  Job pool ${name} using ${res} cores.")
    set_property(GLOBAL APPEND PROPERTY JOB_POOLS ${name}=${res})
endfunction()

# Default job pool
setup_job_pool(light_tasks 800) # MB per task
set(CMAKE_JOB_POOL_COMPILE light_tasks)
set(CMAKE_JOB_POOL_LINK light_tasks)

if(APPLE_ARM)
    setup_job_pool(heavy_tasks 3000)
else()
    setup_job_pool(heavy_tasks 8000)
endif()
