# The code is in the header and is compiled with the case .udf (any dfloat).
# nekRS links every external plugin's lib<name>.so into the udf, so we
# still build a small library.
set(PLUGIN_DIR ${CMAKE_INSTALL_PREFIX}/3rd_party/sgsModel)

add_library(sgsModel SHARED src/sgsModel.cpp)
target_include_directories(sgsModel PRIVATE include)

install(TARGETS sgsModel LIBRARY DESTINATION ${PLUGIN_DIR}/lib)
install(FILES include/sgsModel.hpp DESTINATION ${PLUGIN_DIR}/include)
install(FILES kernels/sgsModel.okl DESTINATION ${PLUGIN_DIR}/kernels)
