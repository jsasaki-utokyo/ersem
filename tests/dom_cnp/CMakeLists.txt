# Build the same subset of ERSEM from the working tree and the comparison revision.
add_library(fabm_models_ersem OBJECT
    ${ERSEM_SRC}/shared.F90
    ${ERSEM_SRC}/pelagic_base.F90
    ${ERSEM_SRC}/benthos_shared_laws.F90
    ${ERSEM_SRC}/organic_kernel.F90
    ${ERSEM_SRC}/bacteria_docdyn.F90
    ${ERSEM_SRC}/primary_producer.F90
    ${ERSEM_SRC}/microzooplankton.F90
    ${ERSEM_SRC}/mesozooplankton.F90
    ${ERSEM_SRC}/pom_decay.F90
    factory.F90)
target_link_libraries(fabm_models_ersem PRIVATE fabm_base)
