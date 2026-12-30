cmake_minimum_required(VERSION 3.24)
project(holdmydewar_embree LANGUAGES C CXX)
include(FetchContent)

# Build only the CPU user-geometry kernels. No TBB, ISPC or GPU runtime.
set(EMBREE_STATIC_LIB ON CACHE BOOL "")
set(EMBREE_TASKING_SYSTEM INTERNAL CACHE STRING "")
set(EMBREE_GEOMETRY_USER ON CACHE BOOL "")
set(EMBREE_STACK_PROTECTOR ON CACHE BOOL "")
foreach(option TUTORIALS ISPC_SUPPORT SYCL_SUPPORT RAY_PACKETS FILTER_FUNCTION RAY_MASK
               GEOMETRY_TRIANGLE GEOMETRY_QUAD GEOMETRY_CURVE GEOMETRY_SUBDIVISION
               GEOMETRY_INSTANCE GEOMETRY_INSTANCE_ARRAY GEOMETRY_GRID GEOMETRY_POINT)
    set(EMBREE_${option} OFF CACHE BOOL "")
endforeach()
if(NOT HMD_ARM)
    # Static libraries on Intel Macs can contain only one instruction set.
    set(EMBREE_MAX_ISA SSE2 CACHE STRING "")
    # -msse2 alone leaves AVX enabled on x86-64-v3 toolchains. Embree
    # then instantiates the wrong BVH width for its baseline kernels.
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|amd64|AMD64)$" AND NOT MSVC)
        add_compile_options(-march=x86-64)
    endif()
endif()

# Verify the same archive for online and offline builds.
if(NOT EMBREE_ARCHIVE)
    set(EMBREE_ARCHIVE "https://codeload.github.com/RenderKit/embree/tar.gz/refs/tags/v4.5.0")
endif()
FetchContent_Declare(embree
    URL "${EMBREE_ARCHIVE}"
    URL_HASH SHA256=6692fdf2b55831ac58732459443336d709974051d7ec642b3e1fcf06271b5eea
    TLS_VERIFY ON
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE
    SOURCE_DIR "${CMAKE_BINARY_DIR}/e"
    BINARY_DIR "${CMAKE_BINARY_DIR}/b")
FetchContent_MakeAvailable(embree)

add_library(hmd_bridge STATIC bridge.cpp)
target_compile_features(hmd_bridge PRIVATE cxx_std_11)
target_include_directories(hmd_bridge PRIVATE "${embree_SOURCE_DIR}/include")
target_link_libraries(hmd_bridge PRIVATE embree)

# Keep a flat, configuration-independent link directory for Cargo.
set(libraries "")
foreach(lib hmd_bridge embree embree_avx2 sys math simd lexers tasking)
    if(TARGET ${lib})
        set_target_properties(${lib} PROPERTIES ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib$<0:>")
        string(APPEND libraries "$<TARGET_FILE_BASE_NAME:${lib}>\n")
    endif()
endforeach()
file(GENERATE OUTPUT "${CMAKE_BINARY_DIR}/libraries-$<CONFIG>.txt" CONTENT "${libraries}")
