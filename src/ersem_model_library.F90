module ersem_model_library

   use fabm_types, only: type_base_model_factory,type_base_model

   use ersem_shared
   use ersem_version
   use ersem_pelagic_base
   use ersem_benthic_base
   use ersem_oxygen
   use ersem_carbonate
   use ersem_primary_producer
   use ersem_microzooplankton
   use ersem_mesozooplankton
   use ersem_bacteria
   use ersem_bacteria_docdyn
   use ersem_nitrification
   use ersem_nitrous_oxide
! jsasaki 2026-11-13: rev50 BEGIN registered single-source endpoint light law / rollback / float64 receipts
   use ersem_light50, only: type_ersem_light50
! jsasaki 2026-11-13: rev50 END registered single-source endpoint light law / rollback / float64 receipts
   use ersem_light
   use ersem_light_iop
   use ersem_light_iop_ady
   use ersem_calcification
   use ersem_benthic_column
   use ersem_benthic_column_dissolved_matter
   use ersem_benthic_column_particulate_matter
   use ersem_benthic_pom_class_split   ! jsasaki 2026-10-07: unification family C wave 2 (Q6 class split)
   use ersem_benthic_nitrogen_cycle
   use ersem_benthic_bacteria
   use ersem_benthic_fauna
   use ersem_benthic_carbonate
   use ersem_benthic_calcite
   use ersem_benthic_erosion
   use ersem_benthic_cao
   use ersem_seagrass
   use ersem_fluff
   use ersem_phyto_bed   ! jsasaki 2026-12-12: live phytoplankton on the bed
   use ersem_zenith_angle
   use ersem_sulfur_cycle
   use ersem_benthic_sulfur_cycle
   use ersem_nutrient_relaxation
   use ersem_spm_optics
   use ersem_pom_decay       ! jsasaki 2026-03-19: POM hydrolysis + direct oxidation
   use ersem_pom_gclass
   use ersem_dom_decay       ! jsasaki 2026-03-20: bacteria-independent DOM oxidation
   use ersem_phyto_migration ! jsasaki 2026-11-22: box-ersem PFT redesign: phytoplankton diel vertical migration
   use ersem_phyto_aggregation ! jsasaki 2026-11-28: box-ersem aggregation sinking: shear coagulation transfer P1 <-> P1A

   implicit none

   private

   type,extends(type_base_model_factory) :: type_factory
      contains
      procedure :: initialize
      procedure :: create
   end type

   type (type_factory),save,target,public :: ersem_model_factory

contains

   subroutine initialize(self)
      class (type_factory), intent(inout) :: self
      call self%register_version('ERSEM',git_commit_id//' ('//git_branch_name//' branch)')
   end subroutine initialize

   subroutine create(self,name,model)
      class (type_factory),intent(in) :: self
      character(*),        intent(in) :: name
      class (type_base_model),pointer :: model

      select case (name)
         case ('pelagic_base');                            allocate(type_ersem_pelagic_base::model)
         case ('benthic_base');                            allocate(type_ersem_benthic_base::model)
         case ('oxygen');                                  allocate(type_ersem_oxygen::model)
         case ('carbonate');                               allocate(type_ersem_carbonate::model)
         case ('primary_producer');                        allocate(type_ersem_primary_producer::model)
         case ('microzooplankton');                        allocate(type_ersem_microzooplankton::model)
         case ('mesozooplankton');                         allocate(type_ersem_mesozooplankton::model)
         case ('bacteria');                                allocate(type_ersem_bacteria::model)
         case ('bacteria_docdyn');                         allocate(type_ersem_bacteria_docdyn::model)
         case ('nitrification');                           allocate(type_ersem_nitrification::model)
         case ('nitrous_oxide');                           allocate(type_ersem_nitrous_oxide::model)
! jsasaki 2026-11-13: rev50 BEGIN registered single-source endpoint light law / rollback / float64 receipts
         case ('light50'); allocate(type_ersem_light50::model)
! jsasaki 2026-11-13: rev50 END registered single-source endpoint light law / rollback / float64 receipts
         case ('light');                                   allocate(type_ersem_light::model)
         case ('light_iop');                               allocate(type_ersem_light_iop::model)
         case ('light_iop_ady');                           allocate(type_ersem_light_iop_ady::model)
         case ('calcification');                           allocate(type_ersem_calcification::model)
         case ('benthic_column');                          allocate(type_ersem_benthic_column::model)
         case ('benthic_column_dissolved_matter');         allocate(type_ersem_benthic_column_dissolved_matter::model)
         case ('benthic_column_particulate_matter');       allocate(type_ersem_benthic_column_particulate_matter::model)
         case ('benthic_nitrogen_cycle');                  allocate(type_ersem_benthic_nitrogen_cycle::model)
         case ('benthic_bacteria');                        allocate(type_ersem_benthic_bacteria::model)
         case ('benthic_column_particulate_matter_layer'); allocate(type_ersem_benthic_pom_layer::model)
         case ('benthic_fauna');                           allocate(type_ersem_benthic_fauna::model)
         case ('benthic_carbonate');                       allocate(type_ersem_benthic_carbonate::model)
         case ('benthic_calcite');                         allocate(type_ersem_benthic_calcite::model)
         case ('benthic_erosion');                         allocate(type_ersem_benthic_erosion::model)
         case ('benthic_cao');                             allocate(type_ersem_benthic_cao::model)
         case ('seagrass');                                allocate(type_ersem_seagrass::model)
         case ('fluff');                                   allocate(type_ersem_fluff::model)
         case ('phyto_bed');                               allocate(type_ersem_phyto_bed::model)   ! jsasaki 2026-12-12
         case ('zenith_angle');                            allocate(type_ersem_zenith_angle::model)
         case ('sulfur_cycle');                            allocate(type_ersem_sulfur_cycle::model)
         case ('benthic_sulfur_cycle');                    allocate(type_ersem_benthic_sulfur_cycle::model)
         case ('nutrient_relaxation');                     allocate(type_ersem_nutrient_relaxation::model)
         case ('spm_optics');                              allocate(type_ersem_spm_optics::model)
         case ('pom_decay');                               allocate(type_ersem_pom_decay::model)  ! jsasaki 2026-03-19
         case ('pom_hydrolysis');                          allocate(type_ersem_pom_hydrolysis::model)
         case ('pom_router');                              allocate(type_ersem_pom_router::model)
         case ('dom_decay');                               allocate(type_ersem_dom_decay::model)  ! jsasaki 2026-03-20
         case ('benthic_pom_class_split');                 allocate(type_ersem_benthic_pom_class_split::model)  ! jsasaki 2026-10-07: unification family C wave 2
         !---> jsasaki 2026-11-22: box-ersem PFT redesign: phytoplankton diel vertical migration (phyto_migration.F90)
         case ('phyto_migration_target');                  allocate(type_ersem_phyto_migration_target::model)
         case ('phyto_migration_move');                    allocate(type_ersem_phyto_migration_move::model)
         case ('phyto_aggregation');                       allocate(type_ersem_phyto_aggregation::model)  ! jsasaki 2026-11-28: box-ersem aggregation sinking
         !<--- jsasaki 2026-11-22
         ! Add new models here
         case default
            call self%type_base_model_factory%create(name,model)
      end select
   end subroutine create

end module
