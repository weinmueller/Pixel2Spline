cmake_minimum_required(VERSION 3.16)
project(Pixel2Spline LANGUAGES CXX)

# Locate G+Smo (pass -Dgismo_DIR=/path/to/gismo/build)
find_package(gismo REQUIRED)

# Pipeline modules, shared by the executable and the tests
add_library(p2s STATIC
    src/image.cpp
    src/skeleton.cpp
    src/trace.cpp
    src/fit.cpp
    src/boundary.cpp
    src/multipatch.cpp
    src/triangulate.cpp
    src/quadlayout.cpp
    src/matching.cpp
    src/blocks.cpp
    src/classify.cpp
    src/pipeline.cpp)
target_compile_features(p2s PUBLIC cxx_std_17)
target_include_directories(p2s PUBLIC src)
target_include_directories(p2s SYSTEM PUBLIC ${GISMO_INCLUDE_DIRS})
target_include_directories(p2s SYSTEM PRIVATE external/stb external/CDT)

# G+Smo defines no imported target, so the library path must be set explicitly
target_link_directories(p2s PUBLIC ${GISMO_LIBRARY_DIR})
target_link_libraries(p2s PUBLIC ${GISMO_LIBRARIES})

add_executable(pixel2spline src/main.cpp)
target_link_libraries(pixel2spline PRIVATE p2s)

# Find libgismo.so at runtime
set_target_properties(pixel2spline PROPERTIES BUILD_RPATH ${GISMO_LIBRARY_DIR})

# Optional Python module pixel2spline (plan 013):
# -DP2S_PYTHON=ON -DPython_EXECUTABLE=... -Dpybind11_DIR=$(python3 -m pybind11 --cmakedir)
option(P2S_PYTHON "Build the Python module pixel2spline (needs pybind11)" OFF)
if(P2S_PYTHON)
    set_target_properties(p2s PROPERTIES POSITION_INDEPENDENT_CODE ON)
    find_package(Python 3 COMPONENTS Interpreter Development.Module REQUIRED)
    find_package(pybind11 CONFIG REQUIRED)
    pybind11_add_module(p2s_python python/module.cpp)
    target_link_libraries(p2s_python PRIVATE p2s)
    set_target_properties(p2s_python PROPERTIES
        OUTPUT_NAME pixel2spline
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/python
        BUILD_RPATH ${GISMO_LIBRARY_DIR})
endif()

# Module tests: ctest --test-dir build
enable_testing()
foreach(t image classify boundary fitting triangulate matching quadlayout blocks multipatch pipeline)
    add_executable(test_${t} tests/test_${t}.cpp)
    target_link_libraries(test_${t} PRIVATE p2s)
    target_compile_definitions(test_${t} PRIVATE P2S_DATA_DIR="${CMAKE_SOURCE_DIR}/data")
    set_target_properties(test_${t} PROPERTIES BUILD_RPATH ${GISMO_LIBRARY_DIR})
    add_test(NAME ${t} COMMAND test_${t})
endforeach()
if(P2S_PYTHON)
    add_test(NAME python COMMAND ${Python_EXECUTABLE} -m unittest discover -s ${CMAKE_SOURCE_DIR}/tests/python -v)
    set_tests_properties(python PROPERTIES
        ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python;P2S_DATA_DIR=${CMAKE_SOURCE_DIR}/data")
endif()
