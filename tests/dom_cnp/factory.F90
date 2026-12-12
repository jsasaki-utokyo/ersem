module ersem_model_library
   use fabm_types, only: type_base_model_factory, type_base_model
   use ersem_bacteria_docdyn
   use ersem_pelagic_base
   use ersem_pom_decay
   use ersem_primary_producer
   use ersem_microzooplankton
   use ersem_mesozooplankton
   implicit none
   private
   public :: ersem_model_factory

   type, extends(type_base_model_factory) :: type_factory
   contains
      procedure :: create
   end type
   type(type_factory), save, target :: ersem_model_factory

contains

   subroutine create(self, name, model)
      class(type_factory), intent(in) :: self
      character(*), intent(in) :: name
      class(type_base_model), pointer :: model

      select case (name)
      case ('bacteria_docdyn')
         allocate(type_ersem_bacteria_docdyn::model)
      case ('pelagic_base')
         allocate(type_ersem_pelagic_base::model)
      case ('pom_decay')
         allocate(type_ersem_pom_decay::model)
      case ('primary_producer')
         allocate(type_ersem_primary_producer::model)
      case ('microzooplankton')
         allocate(type_ersem_microzooplankton::model)
      case ('mesozooplankton')
         allocate(type_ersem_mesozooplankton::model)
      end select
   end subroutine
end module
