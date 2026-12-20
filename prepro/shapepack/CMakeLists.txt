# shapepack: geometric assembly of R-shapes in contact (no mechanics). It only
# uses the geometry of Rockable_core, not the Rockable class.
add_executable(shapepack shapepack.cpp ShapePacker.cpp ContactModel.cpp)
target_include_directories(shapepack PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(shapepack PRIVATE Rockable_core)
install(TARGETS shapepack)

# What can be reached, and its prediction by the neural network of toofus
add_executable(shapepack_study shapepack_study.cpp ShapePacker.cpp ContactModel.cpp)
target_include_directories(shapepack_study PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(shapepack_study PRIVATE Rockable_core)
