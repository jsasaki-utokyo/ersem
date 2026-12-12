option(ERSEM_USE_IRON "Include support for iron in ERSEM" OFF)
if(ERSEM_USE_IRON)
  add_definitions(-DIRON)
endif()

# Generate placeholder "ersem_version" module (versions all set to "unknown" - updated at build time if FABM_EMBED_VERSION is set)
configure_file(${CMAKE_CURRENT_SOURCE_DIR}/version.F90.in ${CMAKE_CURRENT_BINARY_DIR}/version.F90)

add_library(fabm_models_ersem OBJECT
            ersem_model_library.F90
            ${CMAKE_CURRENT_BINARY_DIR}/version.F90
            shared.F90
            organic_kernel.F90
            benthos_shared_laws.F90   # jsasaki 2026-10-07: unification family C (identical copy in muse/src)
            benthos_iron_laws.F90     # jsasaki 2026-10-07: unification family D wave 2 part 2 (identical copy in muse/src)
            pelagic_base.F90
            benthic_base.F90
# jsasaki 2026-11-13: rev50 BEGIN registered single-source endpoint light law / rollback / float64 receipts
            light_endpoint50.F90
            light50.F90
# jsasaki 2026-11-13: rev50 END registered single-source endpoint light law / rollback / float64 receipts
            light.F90
            light_iop.F90
            light_iop_ady.F90
            primary_producer.F90
            microzooplankton.F90
            mesozooplankton.F90
            bacteria.F90
            bacteria_docdyn.F90
            calcification.F90
            carbonate.F90
            carbonate_engine.F90
            oxygen.F90
            nitrification.F90
            nitrous_oxide.F90
            benthic_column.F90
            benthic_column_dissolved_matter.F90
            benthic_column_particulate_matter.F90
            benthic_pom_class_split.F90   # jsasaki 2026-10-07: unification family C wave 2 (Q6 class split)
            benthic_nitrogen_cycle.F90
            benthic_bacteria.F90
            benthic_fauna.F90
            benthic_carbonate.F90
            benthic_calcite.F90
            benthic_cao.F90
            seagrass.F90
            benthic_erosion.F90
            fluff.F90
            phyto_bed.F90
            zenith_angle.F90
            sulfur_laws.F90
            sulfur_cycle.F90
            benthic_sulfur_cycle.F90
            nutrient_relaxation.F90
            spm_optics.F90
            pom_decay.F90
            pom_gclass.F90
            dom_decay.F90
            phyto_migration.F90       # jsasaki 2026-11-22: box-ersem PFT redesign: phytoplankton diel vertical migration
            phyto_aggregation.F90     # jsasaki 2026-11-28: box-ersem aggregation sinking: shear coagulation transfer P1 <-> P1A
           )

target_link_libraries(fabm_models_ersem PRIVATE fabm_base)

if(FABM_EMBED_VERSION)
  # Dynamically generate "ersem_version" module with git commit/branch information at every build.
  add_custom_target(fabm_models_ersem_version
     ${CMAKE_COMMAND} -DINFILE=${CMAKE_CURRENT_SOURCE_DIR}/version.F90.in -DOUTFILE=${CMAKE_CURRENT_BINARY_DIR}/version.F90 -P ${GET_GIT_INFO_SCRIPT}
     WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
     COMMENT "Retrieving description of last ERSEM commit..."
     SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/version.F90.in ${GET_GIT_INFO_SCRIPT}
     VERBATIM
  )
  add_dependencies(fabm_models_ersem fabm_models_ersem_version)
endif()

#-----------------------------------------------------------------------
# Copyright (C) 2015 - PML
#-----------------------------------------------------------------------
# jsasaki 2026-11-13: rev50 BEGIN registered single-source endpoint light law / rollback / float64 receipts

# jsasaki 2026-11-13: rev50 table reader include
target_include_directories(fabm_models_ersem PRIVATE "$ENV{NETCDF_F}/include")
# jsasaki 2026-11-13: rev50 END registered single-source endpoint light law / rollback / float64 receipts
