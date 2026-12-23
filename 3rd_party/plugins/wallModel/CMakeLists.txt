# The code is in the header and is compiled with the case .udf (any dfloat).
# nekRS links every external plugin's lib<name>.so into the udf, so we
# still build a small library.
set(PLUGIN_DIR ${CMAKE_INSTALL_PREFIX}/3rd_party/wallModel)

add_library(wallModel SHARED src/wallModel.cpp)
target_include_directories(wallModel PRIVATE include)

install(TARGETS wallModel LIBRARY DESTINATION ${PLUGIN_DIR}/lib)
install(FILES include/wallModel.hpp DESTINATION ${PLUGIN_DIR}/include)
install(FILES kernels/wallModel.okl DESTINATION ${PLUGIN_DIR}/kernels)
