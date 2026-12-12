# Minimal ERSEM library for FABM's 0-D Python driver.
set(src "${CMAKE_CURRENT_SOURCE_DIR}/../../src")
set(PRODUCER_SOURCE "${src}/primary_producer.F90" CACHE FILEPATH "Producer implementation under test")
add_library(fabm_models_ersem OBJECT
    ${src}/shared.F90
    ${src}/pelagic_base.F90
    ${src}/benthos_shared_laws.F90
    ${PRODUCER_SOURCE}
    factory.F90)
target_link_libraries(fabm_models_ersem PRIVATE fabm_base)
