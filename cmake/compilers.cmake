#include(CheckIPOSupported)
#check_ipo_supported(RESULT lto_supported)
#if(lto_supported)
#  set(CMAKE_INTERPROCEDURAL_OPTIMIZATION TRUE)
#endif()


# add_compile_options(
# "$<$<COMPILE_LANG_AND_ID:Fortran,IntelLLVM>:-warn:declarations>"
# "$<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-fimplicit-none>"
# )

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND CMAKE_Fortran_COMPILER_VERSION VERSION_GREATER_EQUAL 10)
  set(gcc10opts -fallow-argument-mismatch)
endif()
