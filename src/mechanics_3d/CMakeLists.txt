cmake_minimum_required(VERSION 3.24)
# GPU architecture: 120 = RTX 50-series. Override with -DCMAKE_CUDA_ARCHITECTURES=89 (RTX 40), 86 (RTX 30), ...
set(CMAKE_CUDA_ARCHITECTURES 120 CACHE STRING "CUDA architectures")
project(fibrin_clot_sim LANGUAGES CXX CUDA)
option(CLOT_ARCHIVED_PAIR_CONTACT "Use the historical platelet-pair force zero (2.034 um at default radius)" OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)  # -O3; no fast-math
endif()
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CUDA_STANDARD 14)
set(CMAKE_CUDA_STANDARD_REQUIRED ON)
find_package(CUDAToolkit 12 REQUIRED)

set(SRC ${CMAKE_CURRENT_SOURCE_DIR}/src)
set(PUGI ${SRC}/src_ext_lib/pugixml/src)
# System_Builder.cpp passes Thrust containers between translation units; compile it
# with nvcc too so Thrust's architecture-dependent inline namespace matches.
set_source_files_properties(${SRC}/System_Builder.cpp PROPERTIES LANGUAGE CUDA)

add_executable(bend-model
    ${SRC}/main.cu
    ${SRC}/System.cu
    ${SRC}/Storage.cu
    ${SRC}/System_Builder.cpp
    ${SRC}/src_bucket_scheme/Bucket_Net.cu
    ${SRC}/src_bucket_scheme/Bucket_Plt.cu
    ${SRC}/src_fibrin/Advance_Positions_Fibrin.cu
    ${SRC}/src_fibrin/Link_Nodes.cu
    ${SRC}/src_fibrin/WLC_Force.cu
    ${SRC}/src_fibrin/Torsion_Force.cu
    ${SRC}/src_fibrin/Params_Calc.cu
    ${SRC}/src_plt/Advance_Positions_Plt.cu
    ${SRC}/src_plt/Plt_Vol_Exc_Force.cu
    ${SRC}/src_plt/Plt_Field_Plt_Force.cu
    ${SRC}/src_plt/Plt_Field_Node_Force.cu
    ${SRC}/src_plt/Plt_Arm_Plt_Force.cu
    ${SRC}/src_plt/Plt_Arm_Node_Force.cu
    ${SRC}/src_plt/Plt_Arm_Node_Force_Time.cu
    ${PUGI}/pugixml.cpp
)
target_include_directories(bend-model PRIVATE
    ${SRC}
    ${SRC}/src_bucket_scheme
    ${SRC}/src_fibrin
    ${SRC}/src_plt
    ${SRC}/src_ext_lib/glm
    ${PUGI}
)
target_link_libraries(bend-model PRIVATE CUDA::cudart CUDA::curand)
if(CLOT_ARCHIVED_PAIR_CONTACT)
    target_compile_definitions(bend-model PRIVATE CLOT_ARCHIVED_PAIR_CONTACT=1)
endif()
target_compile_options(bend-model PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:--expt-relaxed-constexpr>)

option(CLOT_BUILD_PAIR_TESTS "Build isolated GPU contact checks for both force laws" OFF)
if(CLOT_BUILD_PAIR_TESTS)
    enable_testing()
    foreach(law published archived)
        add_executable(check_pair_${law} tests/test_pair_contact.cu)
        target_include_directories(check_pair_${law} PRIVATE ${SRC})
        target_compile_options(check_pair_${law} PRIVATE --expt-relaxed-constexpr)
        if(law STREQUAL "archived")
            target_compile_definitions(check_pair_${law} PRIVATE CLOT_ARCHIVED_PAIR_CONTACT=1)
        endif()
        add_test(NAME pair_${law} COMMAND check_pair_${law})
    endforeach()
endif()
