module ersem_shared

   use fabm_types
   use fabm_standard_variables

   implicit none

   public
!---> jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch
   type(type_bulk_standard_variable),parameter :: rev49_phototroph_extinction = &
      type_bulk_standard_variable(name='rev49_phototroph_extinction',units='1/m',aggregate_variable=.true.)
!<--- jsasaki 2026-11-13: rev49 conservative surface/reserve and attached-law branch

   ! Parameter to reproduce pre-SSB-v1 ERSEM behaviour, including several obvious flaws/inconsistencies.
   logical, parameter :: legacy_ersem_compatibility = .false.

   real(rk),parameter :: CMass   = 12.011_rk
   real(rk),parameter :: qnRPIcX = 1.26E-02_rk
   real(rk),parameter :: qpRPIcX = 7.86E-04_rk
   real(rk),parameter :: qsRPIcX = 15._rk/106._rk/CMass
   real(rk),parameter :: ZeroX   = 1e-8_rk
   real(rk),parameter :: pi=acos(-1._rk)
   real(rk),parameter :: deg2rad=pi/180._rk

#ifdef IRON
   logical,parameter :: use_iron = .true.
#else
   logical,parameter :: use_iron = .false.
#endif

   ! Aggregate diagnostics for e.g., carbon budgets.
   type (type_bulk_standard_variable),parameter :: total_chlorophyll = type_bulk_standard_variable(name='total_chlorophyll',units='mg/m^3',aggregate_variable=.true.)
   type (type_bulk_standard_variable),parameter :: total_h = type_bulk_standard_variable(name='total_h',units='mmol/m^3',aggregate_variable=.true.)
   type (type_bulk_standard_variable),parameter :: total_e = type_bulk_standard_variable(name='total_e',units='mmol/m^3',aggregate_variable=.true.)
   type (type_bulk_standard_variable),parameter :: total_calcite_in_biota = type_bulk_standard_variable(name='total_calcite_in_biota',units='mg C/m^3',aggregate_variable=.true.)
   type (type_bulk_standard_variable),parameter :: secchi_depth = type_bulk_standard_variable(name='secchi_depth',units='m')

   ! Aggregate variables for benthic bioturbation and bioirrigation (summed over all fauna).
   type (type_bulk_standard_variable),parameter :: total_bioturbation_activity = type_bulk_standard_variable(name='total_bioturbation_activity',units='mg C/m^2/d',aggregate_variable=.true.)
   type (type_bulk_standard_variable),parameter :: total_bioirrigation_activity = type_bulk_standard_variable(name='total_bioirrigation_activity',units='mg C/m^2/d',aggregate_variable=.true.)
   ! jsasaki 2026-10-07: family B wave 2 (review round 1 #2): sum of the O2 supply shares of all fauna groups (isw_osupply = 1)
   type (type_bulk_standard_variable),parameter :: total_osup_share = type_bulk_standard_variable(name='total_osup_share',units='-',aggregate_variable=.true.)

   ! Standard benthic variables used to make implicit based on matching standard names coupling possible.
   type (type_horizontal_standard_variable),parameter :: depth_of_sediment_column = type_horizontal_standard_variable(name='depth_of_sediment_column',units='m')
   type (type_horizontal_standard_variable),parameter :: diffusivity_in_sediment_layer_1 = type_horizontal_standard_variable(name='diffusivity_in_sediment_layer_1',units='m^2/d')
   type (type_horizontal_standard_variable),parameter :: diffusivity_in_sediment_layer_2 = type_horizontal_standard_variable(name='diffusivity_in_sediment_layer_2',units='m^2/d')
   type (type_horizontal_standard_variable),parameter :: diffusivity_in_sediment_layer_3 = type_horizontal_standard_variable(name='diffusivity_in_sediment_layer_3',units='m^2/d')
   type (type_horizontal_standard_variable),parameter :: particulate_diffusivity_due_to_bioturbation = type_horizontal_standard_variable(name='particulate_diffusivity_due_to_bioturbation',units='m^2/d')
   type (type_horizontal_standard_variable),parameter :: bioturbation_depth = type_horizontal_standard_variable(name='bioturbation_depth',units='m')
   type (type_horizontal_standard_variable),parameter :: sediment_porosity = type_horizontal_standard_variable(name='sediment_porosity',units='-')
   type (type_horizontal_standard_variable),parameter :: depth_of_bottom_interface_of_layer_1 = type_horizontal_standard_variable(name='depth_of_bottom_interface_of_layer_1',units='m')
   ! jsasaki 2026-12-03: owner: O2 limitation is the default
   type (type_horizontal_standard_variable), parameter :: sediment_layer_1_oxygen_inventory = &
      type_horizontal_standard_variable(name='sediment_layer_1_oxygen_inventory',units='mmol O_2/m^2')
   ! jsasaki 2026-12-03: T48 reaction rates and residual bottom-water supply for the O2 exchange.
   type(type_global_standard_variable), parameter :: box_step_length = &
      type_global_standard_variable(name='box_step_length',units='s')
   type(type_bulk_standard_variable), parameter :: pel_sulfur_o2_demand = &
      type_bulk_standard_variable(name='pel_sulfur_oxygen_demand',units='mmol O_2/m^3/d')
   type(type_bulk_standard_variable), parameter :: pel_sulfur_h2s_demand = &
      type_bulk_standard_variable(name='pel_sulfur_sulfide_demand',units='mmol S/m^3/d')
   type(type_horizontal_standard_variable), parameter :: bed_reoxidation_o2_demand = &
      type_horizontal_standard_variable(name='bed_reoxidation_oxygen_demand',units='mmol O_2/m^2/d')
   type(type_horizontal_standard_variable), parameter :: remaining_bottom_o2_supply = &
      type_horizontal_standard_variable(name='remaining_bottom_oxygen_supply',units='mmol O_2/m^2/d')

   ! jsasaki 2026-12-03: T49 budget for the starting G2 stock and realized positive oxygen debits.
   real(rk), parameter :: bed_o2_stock_fraction = 0.9_rk
   type(type_horizontal_standard_variable), parameter :: bed_o2_budget = &
      type_horizontal_standard_variable(name='bed_oxygen_budget',units='mmol O_2/m^2/d')
   ! jsasaki 2026-12-03: astra review t49 #1: collect kinetic demands before evaluating the scale.
   type(type_bulk_standard_variable), parameter :: bed_kinetic_o2_demand = &
      type_bulk_standard_variable(name='bed_kinetic_oxygen_demand', &
                                  units='mmol O_2/m^2/d',aggregate_variable=.true.)
   type(type_horizontal_standard_variable), parameter :: bed_o2_scale = &
      type_horizontal_standard_variable(name='bed_oxygen_scale',units='-')
   type(type_bulk_standard_variable), parameter :: bed_respiration_o2_demand = &
      type_bulk_standard_variable(name='bed_respiration_oxygen_demand', &
                                  units='mmol O_2/m^2/d',aggregate_variable=.true.)
   type(type_horizontal_standard_variable), parameter :: bed_nitrification_o2_demand = &
      type_horizontal_standard_variable(name='bed_nitrification_oxygen_demand',units='mmol O_2/m^2/d')

   ! jsasaki 2026-12-03: native-bed redox weights (NO3, Fe(III), SO4) in sediment layers 1 and 2.
   integer, parameter :: redox_no3 = 1, redox_fe = 2, redox_so4 = 3
   character(len=3), parameter :: redox_acceptor(3) = [character(len=3) :: "NO3", "Fe3", "SO4"]
   type(type_horizontal_standard_variable), parameter :: sediment_redox_weight(3,2) = reshape([ &
      type_horizontal_standard_variable(name='sediment_redox_no3_1', units='-'), &
      type_horizontal_standard_variable(name='sediment_redox_fe3_1', units='-'), &
      type_horizontal_standard_variable(name='sediment_redox_so4_1', units='-'), &
      type_horizontal_standard_variable(name='sediment_redox_no3_2', units='-'), &
      type_horizontal_standard_variable(name='sediment_redox_fe3_2', units='-'), &
      type_horizontal_standard_variable(name='sediment_redox_so4_2', units='-')], [3,2])
   type(type_horizontal_standard_variable), parameter :: sediment_redox_no3_c(2) = [ &
      type_horizontal_standard_variable(name='sediment_redox_no3_carbon_1', units='mmol C/m^2/d'), &
      type_horizontal_standard_variable(name='sediment_redox_no3_carbon_2', units='mmol C/m^2/d')]
   type (type_horizontal_standard_variable),parameter :: depth_of_bottom_interface_of_layer_2 = type_horizontal_standard_variable(name='depth_of_bottom_interface_of_layer_2',units='m')
   type (type_horizontal_standard_variable),parameter :: pelagic_benthic_transfer_constant = type_horizontal_standard_variable(name='pelagic_benthic_transfer_constant',units='d/m')
   type (type_horizontal_standard_variable),parameter :: partial_pressure_of_n2o = type_horizontal_standard_variable(name='partial_pressure_of_n2o',units='natm')
   type (type_horizontal_standard_variable),parameter :: sediment_erosion = type_horizontal_standard_variable(name='sediment_erosion',units='m/d')

   ! Aggregate absorption and backscatter.
   type (type_bulk_standard_variable),parameter :: particulate_organic_absorption_coefficient = type_bulk_standard_variable(name='particulate_organic_absorption_coefficient',units='1/m',aggregate_variable=.true.)
   type (type_bulk_standard_variable),parameter :: particulate_organic_backscatter_coefficient = type_bulk_standard_variable(name='particulate_organic_backscatter_coefficient',units='1/m',aggregate_variable=.true.)

   ! Gelbstoff absorption.
   type (type_horizontal_standard_variable),parameter :: gelbstoff_absorption_from_satellite = type_horizontal_standard_variable(name='gelbstoff_absorption_from_satellite',units='1/m')

   ! Zenith angle.
   type (type_horizontal_standard_variable),parameter :: zenith_angle = type_horizontal_standard_variable(name='zenith_angle',units='degrees')

contains

   ! jsasaki 2026-12-03: astra review t46 #1: project the independently relaxed interfaces onto the column.
   ! Keep the oxic interface when the nitrate interface crosses it, so the middle layer collapses.
   pure function ordered_sediment_interfaces(d1, d2, depth) result(interfaces)
      real(rk), intent(in) :: d1, d2, depth
      real(rk) :: interfaces(3)

      interfaces(1) = min(depth, max(0.0_rk, d1))
      interfaces(2) = min(depth, max(interfaces(1), d2))
      interfaces(3) = depth
   end function ordered_sediment_interfaces

end module
