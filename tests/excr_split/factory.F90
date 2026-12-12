module ersem_model_library
   use fabm_types, only: type_base_model_factory, type_base_model
   use ersem_primary_producer
   use ersem_pelagic_base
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
      case ('primary_producer')
         allocate(type_ersem_primary_producer::model)
      case ('pelagic_base')
         allocate(type_ersem_pelagic_base::model)
      end select
   end subroutine
end module
