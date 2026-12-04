cmake_minimum_required(VERSION 3.16)
project(Pixel2Spline LANGUAGES CXX)

# Locate G+Smo (pass -Dgismo_DIR=/path/to/gismo/build)
find_package(gismo REQUIRED)

add_executable(pixel2spline src/main.cpp)
target_include_directories(pixel2spline PRIVATE ${GISMO_INCLUDE_DIRS})

# G+Smo defines no imported target, so the library path must be set explicitly
target_link_directories(pixel2spline PRIVATE ${GISMO_LIBRARY_DIR})
target_link_libraries(pixel2spline PRIVATE ${GISMO_LIBRARIES})

# Find libgismo.so at runtime
set_target_properties(pixel2spline PROPERTIES BUILD_RPATH ${GISMO_LIBRARY_DIR})
