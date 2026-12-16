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
    src/blocks.cpp)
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

# Module tests: ctest --test-dir build
enable_testing()
foreach(t image boundary fitting triangulate matching quadlayout blocks multipatch)
    add_executable(test_${t} tests/test_${t}.cpp)
    target_link_libraries(test_${t} PRIVATE p2s)
    target_compile_definitions(test_${t} PRIVATE P2S_DATA_DIR="${CMAKE_SOURCE_DIR}/data")
    set_target_properties(test_${t} PROPERTIES BUILD_RPATH ${GISMO_LIBRARY_DIR})
    add_test(NAME ${t} COMMAND test_${t})
endforeach()
