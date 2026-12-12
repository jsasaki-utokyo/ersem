# Minimal ERSEM library for FABM's 0-D Python driver.
set(src "${CMAKE_CURRENT_SOURCE_DIR}/../../src")
set(B1_SOURCE "${src}/bacteria_docdyn.F90" CACHE FILEPATH "B1 implementation under test")
add_library(fabm_models_ersem OBJECT
    ${src}/shared.F90
    ${src}/pelagic_base.F90
    ${src}/benthos_shared_laws.F90
    ${src}/organic_kernel.F90
    ${B1_SOURCE}
    factory.F90)
target_link_libraries(fabm_models_ersem PRIVATE fabm_base)
