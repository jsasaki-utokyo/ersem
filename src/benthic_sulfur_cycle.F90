#include "fabm_driver.h"

!-----------------------------------------------------------------------
! Benthic sulfur cycle module for ERSEM
!
! Handles sulfate reduction in Layer 3 and sulfide oxidation in Layers 1-2.
! Simplified implementation (Option B): H2S + S0 only, no explicit SO4.
!
! Reactions:
!   Layer 3 (anoxic): OM -> H2S (sulfate reduction, coupled to H2 bacteria)
!   Layer 2 (suboxic): H2S + 0.4 NO3 -> S0 + 0.2 N2 (chemolithotrophic oxidation)
!   Layer 1 (oxic):   H2S + 0.5 O2 -> S0
!                     S0 + 1.5 O2 -> SO4 (removed from system)
!                     S0 -> burial (settling into deeper sediment)
!   All layers:       H2S + Fe(II) -> FeS (burial, irreversible)
!
! jsasaki 2026-12-03: the default organic-carbon cascade uses layer-1 O2 and layer-1/2
! nitrate. These sulfur reactions receive the realized Fe(III) and sulfate extents.
!
! H2S-NO3 Oxidation (Layer 2 - Suboxic Zone):
!   H2S diffusing from Layer 3 through Layer 2 is oxidized by nitrate
!   through chemolithotrophic sulfur oxidation coupled to nitrate reduction.
!   The nitrogen product is partitioned by f_DNRA (0-1):
!     Denitrification: 5 H2S + 2 NO3- -> 5 S0 + N2 + 4 H2O
!     DNRA:            4 H2S + NO3- + 2H+ -> 4 S0 + NH4+ + 3 H2O
!     Mixed:           r_NO3 = 2/(5+3*f_DNRA) mol NO3 per mol H2S
!   This prevents H2S from reaching Layer 1 and the pelagic when
!   a thick suboxic zone exists (as in winter).
!
! FeS Precipitation (Iron Sulfide Burial):
!   Free sulfide is buffered by reactive iron, forming FeS which is buried.
!   This is the primary irreversible sink for H2S in marine sediments.
!   Without this sink, H2S accumulates unrealistically.
!   Implemented as first-order removal: R_FeS = k_FeS * H2S
!   where k_FeS represents effective iron availability and reaction rate.
!
! Oxic Barrier Mechanism:
!   When an oxic layer (Layer 1) exists, H2S diffusing upward from deeper
!   layers is chemically oxidized before reaching the pelagic. This is
!   modeled as a "barrier" that suppresses the H2S flux to the pelagic:
!     flux_suppression = 1 - exp(-K_barrier * D1m * f_O2)
!   where K_barrier controls barrier effectiveness, D1m is oxic layer depth,
!   and f_O2 is oxygen availability. Any H2S that would have escaped is
!   oxidized to S0 within the benthic system.
!
! References:
!   - BROM model (Yakushev et al. 2017)
!   - ERSEM benthic_nitrogen_cycle.F90 for patterns
!   - Luther et al. (2011) Thermodynamics and Kinetics of Sulfide Oxidation
!   - Rickard & Luther (2007) Chemistry of Iron Sulfides
!   - Brunet & Garcia-Gil (1996) Sulfide-induced dissimilatory nitrate reduction
!-----------------------------------------------------------------------

module ersem_benthic_sulfur_cycle

   use fabm_types
   use ersem_shared
   ! jsasaki 2026-10-07: unification family D wave 2 part 2: shared Fe/FeS/FeS2 laws (identical copy in muse/src)
   use benthos_iron_laws

   implicit none
   private

   ! jsasaki 2026-12-03: evaluate the cascade from inventories before bacterial respiration.
   type, extends(type_base_model) :: type_om_redox_weights
      type(iron_params) :: fep
      logical :: fe_reduction
      real(rk) :: K_NO3, SO4_ref
      type(type_horizontal_dependency_id) :: id_o2, id_no3(2), id_fe3, id_D1m, id_D2m, id_Dtot, id_poro
      type(type_dependency_id) :: id_SO4a, id_salt
      type(type_horizontal_diagnostic_variable_id) :: id_weight(3,2)
   contains
      procedure :: do_bottom => redox_weights_do_bottom
   end type

   ! SR3 fixed grid (jsasaki 2026-09-23; nippon-steel docs/127 s9, review round 40): the bed sulfide as dynamic
   ! pore-water inventories on a grid FIXED in absolute depth (isw_h2s_layers = 2), replacing the homogeneous G2_H2S
   ! column. Cells: top width h2s_grid_top growing by h2s_grid_growth up to h2s_grid_cap, then equal cells no wider
   ! than the cap down to the column base (tools/sr3_grid_reference.py mesh(), the frozen instrument). A cell cut by an
   ! ERSEM interface takes each layer's first-order sink constant and sulfate-reduction placement in proportion to
   ! the length of the cell inside that layer; the conductance between cell centres is 1/int(dz/diff) (ERSEM's
   ! convention: areal flux = diff * dc/dz with pore-water c = m/(poro*dz)); the surface exchange is
   ! J = (c_1 - c_pel)/(cmix + int_0^{zc_1} dz/diff) with the uptake limiter h_supply_h2s. Three callbacks keep FABM's
   ! graph acyclic: the parent's reactions read states and interface depths only; a summary child reports the bed
   ! total (read by the H2 bacteria's H2S_col) and the ERSEM-layer totals; a transport child computes the fluxes.
   ! The moving-sub-box variant (isw_h2s_layers = 1, SR3-B) failed its registered transport gate (docs/127 s8.3)
   ! and is retired.
   type, extends(type_base_model) :: type_h2s_bed_summary
      integer :: n = 0
      real(rk), allocatable :: z(:)
      type(type_bottom_state_variable_id), allocatable :: id_m(:)
      type(type_horizontal_dependency_id) :: id_D1m, id_D2m, id_Dtot
      type(type_horizontal_diagnostic_variable_id) :: id_total
      type(type_horizontal_diagnostic_variable_id) :: id_layer(3)
   contains
      procedure :: do_bottom => summary_do_bottom
   end type

   type, extends(type_base_model) :: type_h2s_bed_transport
      integer  :: n = 0
      real(rk), allocatable :: z(:)
      real(rk) :: h_supply = 0.0_rk, minD = 0.0_rk, dtot = 0.0_rk
      real(rk) :: cmix_scale = 1.0_rk   ! jsasaki 2026-10-07: unification family C wave 2: sulfide interface resistance relative to the O2 value
      type(type_bottom_state_variable_id), allocatable :: id_m(:)
      type(type_state_variable_id) :: id_H2S_pel
      type(type_horizontal_dependency_id) :: id_D1m, id_D2m, id_Dtot, id_poro, id_cmix
      type(type_horizontal_dependency_id) :: id_diff(3)
      type(type_horizontal_diagnostic_variable_id) :: id_J_req, id_J_app
      type(type_bottom_state_variable_id) :: id_cumJ, id_guard      ! accepted-step counters (docs/127 s10)
      logical  :: test = .false.
      real(rk) :: t_D1 = 0.0_rk, t_D2 = 0.0_rk, t_diff(3) = 0.0_rk, t_cpel = 0.0_rk
      ! prescribed interface motion in the operator test (ramp <= 0: static, the legacy behaviour)
      real(rk) :: t_D1e = 0.0_rk, t_D2e = 0.0_rk, t_ramp = 0.0_rk, t_yday0 = 0.0_rk
      type(type_global_dependency_id) :: id_yday
   contains
      procedure :: do_bottom => transport_do_bottom
   end type

   type, extends(type_base_model), public :: type_ersem_benthic_sulfur_cycle
      integer  :: isw_h2s_layers = 0   ! 0: legacy homogeneous G2_H2S column; 2: fixed grid (1, SR3-B, retired)
      integer  :: n_h2s = 0            ! fixed-grid cells
      real(rk), allocatable :: z_h2s(:)   ! fixed-grid edges (m), 0 = sediment surface
      real(rk) :: minD_h2s = 0.0_rk, dtot_h2s = 0.0_rk
      type(type_bottom_state_variable_id), allocatable :: id_h2s(:)
      type(type_bottom_state_variable_id) :: id_cumP, id_cumS, id_cumJ, id_guard   ! accepted-step counters (docs/127 s10)
      logical  :: h2s_test = .false.                                      ! frozen-coefficient operator test
      real(rk) :: t_D1 = 0.0_rk, t_D2 = 0.0_rk, t_k(3) = 0.0_rk, t_P1 = 0.0_rk, t_P3 = 0.0_rk
      real(rk) :: t_D1e = 0.0_rk, t_D2e = 0.0_rk, t_ramp = 0.0_rk, t_yday0 = 0.0_rk
      type(type_global_dependency_id) :: id_yday_test
      type(type_horizontal_diagnostic_variable_id) :: id_k_h2s(3), id_P_h2s_1, id_P_h2s_3
      ! State variable dependencies (layer-specific via benthic_column_dissolved_matter)
      type(type_bottom_state_variable_id) :: id_H2S_1, id_H2S_2, id_H2S_3
      type(type_bottom_state_variable_id) :: id_S0_1
      type(type_bottom_state_variable_id) :: id_S0s    ! layer-1 S0 as a SOLID (isw_S0_solid = 1)
      type(type_bottom_state_variable_id) :: id_S0_2   ! S0 in Layer 2 (H2S-NO3 product)
      type(type_bottom_state_variable_id) :: id_G2o  ! Oxygen in Layer 1
      type(type_bottom_state_variable_id) :: id_NO3_2  ! NO3 in Layer 2 for H2S-NO3 oxidation
      type(type_bottom_state_variable_id) :: id_G4n    ! Dinitrogen gas (N2 product)
      type(type_bottom_state_variable_id) :: id_K4n2   ! Ammonium in Layer 2 (DNRA product)

      ! Pelagic H2S at bottom for oxic barrier mechanism
      type(type_state_variable_id) :: id_H2S_pel
      type(type_state_variable_id) :: id_S0_pel
      type(type_state_variable_id) :: id_O2_pel

      ! Bottom cell thickness for pelagic exchange dimension conversion
      type(type_dependency_id) :: id_h_bottom

      ! Bottom PAR for light-driven interface oxidation (jsasaki 2026-08-15)
      type(type_dependency_id) :: id_par
      type (type_horizontal_dependency_id) :: id_par_bot   ! jsasaki 2026-10-11: Stage Z bed light
      integer :: isw_par_bot = 0   ! jsasaki 2026-10-11: Stage Z bed light
      ! jsasaki 2026-10-07: unification family D: bottom temperature for the optional per-reaction Q10 factors
      type(type_dependency_id) :: id_ETW_s

      ! Alkalinity coupling
      type(type_bottom_state_variable_id) :: id_benTA   ! Alkalinity in Layer 1
      type(type_bottom_state_variable_id) :: id_benTA2  ! Alkalinity in Layer 2
      type(type_bottom_state_variable_id) :: id_benTA3  ! Alkalinity in Layer 3

      ! Layer depth dependencies
      type(type_horizontal_dependency_id) :: id_D1m, id_D2m, id_Dtot

      ! Organic matter remineralization rate from H2 bacteria
      type(type_horizontal_dependency_id) :: id_remin_rate

      ! jsasaki 2026-12-03: rates from H1/H2, and optional exchange with prognostic water sulfate.
      integer :: isw_bed_redox
      type(type_horizontal_dependency_id) :: id_redox_c_fe(2), id_redox_c_so4(2)
      type(type_state_variable_id) :: id_SO4a_pel
      type(type_horizontal_diagnostic_variable_id) :: id_SO4_exchange

      ! Diagnostic variables
      type(type_horizontal_diagnostic_variable_id) :: id_R_sulfate_red
      type(type_horizontal_diagnostic_variable_id) :: id_R_H2S_ox_ben
      type(type_horizontal_diagnostic_variable_id) :: id_R_H2S_NO3_ox  ! H2S oxidation by NO3 in Layer 2
      type(type_horizontal_diagnostic_variable_id) :: id_R_S0_NO3_ox   ! S0 oxidation to SULFATE by NO3 in Layer 2
      type(type_horizontal_diagnostic_variable_id) :: id_R_S0_ox_ben
      type(type_horizontal_diagnostic_variable_id) :: id_R_S0_burial
      type(type_horizontal_diagnostic_variable_id) :: id_R_barrier_ox
      type(type_horizontal_diagnostic_variable_id) :: id_R_FeS_ben
      type(type_horizontal_diagnostic_variable_id) :: id_R_FeS_pel
      type(type_horizontal_diagnostic_variable_id) :: id_f_barrier

      ! ledger counters (isw_ledger = 1 only; nippon-steel docs/119 FC1)
      integer  :: isw_ledger
      type(type_horizontal_diagnostic_variable_id) :: id_ledger_srfes_H2S_3, id_ledger_no3fes_H2S_2
      type(type_horizontal_diagnostic_variable_id) :: id_ledger_thio_NO3_2, id_ledger_thio_S0_2
      type(type_horizontal_diagnostic_variable_id) :: id_ledger_thio_G4n, id_ledger_thio_K4n2, id_ledger_thio_benTA2
      type(type_horizontal_diagnostic_variable_id) :: id_ledger_srox_H2S_1, id_ledger_oxbur_S0s, id_ledger_oxbur_S0_1
      type(type_horizontal_diagnostic_variable_id) :: id_ledger_ox1_G2o, id_ledger_srox_benTA, id_ledger_sr3_benTA3
      ! jsasaki 2026-10-17: carbonate Step 2 CARB_METER: counters of the isw_fe block (alkalinity, sulfide, oxygen)
      type(type_horizontal_diagnostic_variable_id) :: id_ledger_fe_benTA(3), id_ledger_fe_H2S(3), id_ledger_fe_G2o
      ! layer-1 acid production diagnostic for reoxidation-driven carbonate dissolution (nippon-steel docs/129, C2)
      integer :: isw_acid_diag = 0
      type(type_horizontal_diagnostic_variable_id) :: id_acid_1
      type(type_horizontal_diagnostic_variable_id) :: id_ledger_barfes_H2S_pel, id_ledger_barrier_S0s
      type(type_horizontal_diagnostic_variable_id) :: id_ledger_barrier_S0_1, id_ledger_barrier_S0_pel
      type(type_horizontal_diagnostic_variable_id) :: id_ledger_barrier_O2_pel
      ! The fixed grid applies its H2S source terms per CELL, so the legacy per-ERSEM-layer H2S ledger entries
      ! describe expressions that are NOT applied under isw_h2s_layers = 2. They are registered only for the
      ! legacy column; the grid gets its own, which are the applied terms summed over each layer's coverage
      ! (nippon-steel docs/127 s13, round 42 item a5).
      type(type_horizontal_diagnostic_variable_id) :: id_ledger_grid_H2S(3)

      ! Parameters
      real(rk) :: K_H2S_prod     ! H2S production rate per unit remineralization (mol S/mol C)
      real(rk) :: K_H2S_ox       ! H2S oxidation rate constant (1/d)
      real(rk) :: f_ox_direct    ! fraction of interface H2S oxidation completed to SO4 in place (0 = legacy, all via S0)
      real(rk) :: K_H2S_NO3_ox   ! H2S oxidation by NO3 rate constant (1/d)
      real(rk) :: K_S0_NO3_ox    ! S0 -> SO4 oxidation by NO3 rate constant (1/d); 0 = off (legacy)
      real(rk) :: K_NO3_half     ! Half-saturation for NO3 (mmol/m3)
      real(rk) :: K_S0_ox        ! S0 oxidation rate constant (1/d)
      real(rk) :: K_S0_burial    ! S0 burial rate (1/d)
      real(rk) :: K_O2_half      ! Half-saturation for oxygen (mmol/m3)
      real(rk) :: K_barrier      ! Oxic barrier effectiveness (1/m)
      real(rk) :: K_barrier_rate ! Rate at which barrier oxidizes H2S (1/d)
      real(rk) :: K_FeS_ben      ! FeS precipitation rate in benthic layers (1/d)
      ! jsasaki 2026-10-07: unification family D (docs/UNIFY_D_SPEC_20261007.md in muse): per-reaction Q10 of the sulfur
      ! chemistry, as MUSE sed_network_c q10(); isw_temp_s = 0 (default) leaves every rate untouched (bit-identical)
      integer  :: isw_temp_s
      real(rk) :: q10_hs, q10_s0ox, Tref_s
      integer  :: isw_barrier_dest  ! 0: barrier S0 to the water (legacy), 1: to bed layer 1
      integer  :: isw_S0_solid      ! 0: layer-1 S0 in the dissolved column (legacy), 1: own solid pool
      ! jsasaki 2026-12-03: T48 step budgets for aerobic sulfur and iron oxidation.
      integer :: isw_o2_inventory_limit
      type(type_global_dependency_id) :: id_hstep
      ! jsasaki 2026-12-03: use the G2 budget remaining after the realized biological draws.
      type(type_horizontal_dependency_id) :: id_o2_budget, id_o2_scale, id_respiration_o2, id_nitrification_o2
      type(type_horizontal_diagnostic_variable_id) :: id_kinetic_o2
      type(type_horizontal_diagnostic_variable_id) :: id_bed_o2_excess
      type(type_dependency_id) :: id_pel_o2_demand, id_pel_h2s_demand
      type(type_horizontal_diagnostic_variable_id) :: id_bed_o2_demand, id_water_o2_remaining
      real(rk) :: K_FeS_pel      ! FeS precipitation rate in pelagic (1/d)
      real(rk) :: p_sr_1         ! fraction of sulfate reduction delivered at the interface / layer 1 (jsasaki 2026-08-15, docs/14)
      ! jsasaki 2026-10-18: carbonate Step 4c B (review round 4: astra #1, Fable #5): per-reaction layer allocation (0: legacy)
      integer  :: isw_alloc = 0
      real(rk) :: K_O2_half_pel  ! bottom-water O2 half-saturation (cubic Hill) for interface oxidation; 0 = legacy layer-1 Monod (jsasaki 2026-08-15, docs/14)
      real(rk) :: K_par_ox       ! PAR half-saturation for light-driven interface oxidation (mat photosynthesis O2); 0 = off (jsasaki 2026-08-15, docs/14)
      ! SR2 (nippon-steel docs/127 s7.2, s8 item 5): interface sulfate reduction excluded where an oxidant is available
      real(rk) :: O2_thr_sr      ! O2 threshold (bottom water AND layer-1 pore water, mmol O2/m3); 0 = factor off
      real(rk) :: NO3_thr_sr     ! layer-1 pore-water NO3 threshold (mmol N/m3); 0 = factor off
      real(rk) :: PAR_thr_sr     ! light threshold (W/m2); 0 = factor off
      logical  :: sr2_on         ! any threshold > 0
      type(type_bottom_state_variable_id) :: id_NO3_1
      type(type_horizontal_dependency_id) :: id_poro
      type(type_horizontal_diagnostic_variable_id) :: id_sr_share_1
      real(rk) :: f_DNRA         ! Fraction of H2S-NO3 N going to NH4 (0-1)

      !---> jsasaki 2026-10-07: unification family D wave 2 part 2 (muse docs/UNIFY_D_SPEC_20261007.md section 9): Fe2/Fe3/FeS/FeS2
      ! states and the MUSE iron laws (benthos_iron_laws) behind isw_fe; 0 (default) leaves every line above untouched.
      integer  :: isw_fe = 0, isw_fe3red = 1
      type(iron_params) :: fep
      real(rk) :: k_hs_tot = 1.0_rk, k_s0ox = 0.02_rk, SO4_ref = 28000.0_rk
      type(type_bottom_state_variable_id) :: id_Fe2, id_Fe3, id_FeS, id_FeS2
      type(type_bottom_state_variable_id) :: id_S0f(2:3)   ! solid S0 of layers 2 and 3 (made by H2S + Fe(III), eaten by pyritisation)
      type(type_horizontal_diagnostic_variable_id) :: id_Rfe(nfe), id_Fe_total, id_S_in_Fe
      type(type_horizontal_diagnostic_variable_id) :: id_fe_qO2_1, id_fe_qNO3_1, id_fe_qNO3_2, id_fe_share(2), id_fe_qH2S(3)
      type(type_horizontal_diagnostic_variable_id) :: id_fe_qFe3, id_fe_qFe2, id_fe_S0(3), id_fe_app(10), id_fe_Rdirect
      !<--- jsasaki 2026-10-07

   contains
      procedure :: initialize
      procedure :: do_bottom
      procedure :: do_horizontal
   end type

contains

   subroutine initialize(self, configunit)
      class(type_ersem_benthic_sulfur_cycle), intent(inout), target :: self
      integer, intent(in) :: configunit
      integer :: ilay, acceptor
      character(len=16) :: lab
      character(len=1) :: layer
      type(type_om_redox_weights), pointer :: redox

      ! Set time unit to d-1 (ERSEM convention)
      self%dt = 86400._rk

      ! Get parameters
      call self%get_parameter(self%K_H2S_prod, 'K_H2S_prod', 'mol S/mol C', &
           'H2S production per C remineralized (stoichiometry)', default=0.5_rk)
      call self%get_parameter(self%K_H2S_ox, 'K_H2S_ox', '1/d', &
           'H2S oxidation rate constant', default=0.5_rk)
      ! COMPLETE interface oxidation (2026-09-11, nippon-steel docs/114 EP).
      ! The column's dissolved pools are spread UNIFORMLY over the column
      ! (benthic_column_dissolved_matter per_layer), so S0 made at the oxic
      ! interface is diluted at once to the whole column depth: with a 5 mm
      ! oxic layer over an 11 cm column only ~4 % of it stays where it can be
      ! oxidised, and the S0 -> SO4 step that returns the sulfate-reduction
      ! alkalinity barely runs (0.01-0.03 mmol S/m2/d against 2-3 produced).
      ! Coastal sediments reoxidise 70-92 % of their sulfide, mostly to
      ! sulfate at the interface. f_ox_direct completes that fraction of the
      ! layer-1 H2S oxidation in place: H2S + 2 O2 -> SO4(2-), -2 TA per S,
      ! no S0 released. 0 = legacy two-step chain, bit-identical.
      call self%get_parameter(self%f_ox_direct, 'f_ox_direct', '-', &
           'fraction of interface H2S oxidation completed to SO4 in place (0 = legacy)', &
           default=0.0_rk, minimum=0.0_rk, maximum=1.0_rk)
      call self%get_parameter(self%K_S0_ox, 'K_S0_ox', '1/d', &
           'S0 oxidation rate constant', default=0.02_rk)
      call self%get_parameter(self%K_S0_burial, 'K_S0_burial', '1/d', &
           'S0 burial rate (settling into deeper sediment)', default=0.5_rk)
      call self%get_parameter(self%K_O2_half, 'K_O2_half', 'mmol/m^3', &
           'half-saturation O2 for oxidation', default=1.0_rk)

      ! H2S-NO3 oxidation parameters (Layer 2 - denitrification zone)
      ! Chemolithotrophic sulfur oxidation coupled to denitrification:
      !   5 H2S + 2 NO3- -> 5 S0 + N2 + 4 H2O
      ! This is the key mechanism that prevents H2S from reaching Layer 1
      ! when a thick denitrification zone (Layer 2) exists.
      ! Typical rate: 10-100 1/d (fast reaction when both substrates present)
      call self%get_parameter(self%K_H2S_NO3_ox, 'K_H2S_NO3_ox', '1/d', &
           'H2S oxidation rate by NO3 in Layer 2', default=50.0_rk)
      ! SECOND STEP of thiodenitrification (jsasaki 2026-08-19, docs/18 §17).
      ! The H2S -> S0 step above is real and is what the large sulfur bacteria
      ! (Beggiatoa, Thioploca, Thiomargarita) do: they store the S0 in
      ! intracellular globules. What was missing is its FATE -- the same
      ! organisms oxidise the stored S0 on to SULFATE with nitrate when
      ! sulfide runs short. Without it S0_2 has production and no consumption
      ! at all (doc/sulfur_process_review.md item 7), and, because only
      ! oxidation BACK TO SULFATE regenerates the SO4^2- that sulfate
      ! reduction removed, the alkalinity layer 2 carries can never be given
      ! back. The model therefore retained 99.98 % of the sulfate-reduction
      ! alkalinity where coastal sediments reoxidise 70-92 % of their sulfide.
      ! 0 = off, so every run before this reproduces unchanged.
      call self%get_parameter(self%K_S0_NO3_ox, 'K_S0_NO3_ox', '1/d', &
           'S0 oxidation to sulfate by NO3 in Layer 2 (0 = off)', &
           default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%K_NO3_half, 'K_NO3_half', 'mmol/m^3', &
           'half-saturation NO3 for H2S-NO3 oxidation', default=10.0_rk)

      ! DNRA (Dissimilatory Nitrate Reduction to Ammonium) parameter
      ! Fraction of nitrogen from H2S-NO3 oxidation going to NH4 instead of N2.
      ! Default 0.0 preserves current behavior (all N to N2).
      call self%get_parameter(self%f_DNRA, 'f_DNRA', '-', &
           'fraction of H2S-NO3 nitrogen routed to NH4 (DNRA)', default=0.0_rk, &
           minimum=0.0_rk, maximum=1.0_rk)

      ! Oxic barrier parameters
      ! K_barrier: controls how effective the oxic layer is at blocking H2S
      ! Physical basis: exp(-K_barrier * D1m) represents the fraction of H2S
      ! that can pass through an oxic layer of depth D1m without being oxidized.
      ! Typical value: 500-2000 1/m (very effective barrier even for thin layers)
      call self%get_parameter(self%K_barrier, 'K_barrier', '1/m', &
           'oxic barrier effectiveness (higher = stronger barrier)', default=1000.0_rk)
      call self%get_parameter(self%K_barrier_rate, 'K_barrier_rate', '1/d', &
           'rate of barrier H2S oxidation in bottom water', default=100.0_rk)

      ! FeS precipitation parameters (iron sulfide burial)
      ! This is the key irreversible sink that prevents runaway H2S accumulation.
      ! In real sediments, reactive iron (Fe(II) from Fe(III) reduction) rapidly
      ! precipitates with H2S to form FeS, which is then buried or further
      ! converted to pyrite (FeS2). This effectively removes sulfide from the
      ! active biogeochemical cycle.
      ! K_FeS_ben: rate constant for FeS precipitation in benthic layers
      ! Typical values: 0.1-1.0 1/d (represents effective Fe availability)
      call self%get_parameter(self%K_FeS_ben, 'K_FeS_ben', '1/d', &
           'FeS precipitation rate in benthic layers (iron sulfide burial)', default=0.5_rk)
      ! Where the oxic barrier's product goes (nippon-steel docs/114, 2026-09-12).
      ! The barrier oxidises sulfide AT THE SEDIMENT INTERFACE, but the legacy
      ! code puts the S0 it makes into the WATER (id_S0_pel), so elemental
      ! sulphur accumulates in the water column and its later oxidation charges
      ! the water's alkalinity. isw_barrier_dest = 1 puts the product in the
      ! bed's layer-1 S0 pool instead, where it is subject to the bed's own
      ! oxidation, burial and nitrate pathways. Default 0 = the former model.
      call self%get_parameter(self%isw_barrier_dest, 'isw_barrier_dest', '', &
           'barrier S0 destination (0: pelagic, 1: benthic layer 1)', default=0)

      ! Elemental sulphur is a SOLID (nippon-steel docs/114 CY, owner decision
      ! 2026-09-12). Layer-1 S0 has been a constituent of
      ! benthic_column_dissolved_matter, whose equilibrium stock is 36-55x the
      ! actual one for this species, so the bed returns to the water whatever is
      ! put in it -- measured. At isw_S0_solid = 1 layer-1 S0 lives in this
      ! module's own bottom state variable: same production, oxidation, burial
      ! and alkalinity terms, but it stays where it is made. The variable is
      ! registered only when the switch is on, so the default build is unchanged
      ! and gains no output variable.
      call self%get_parameter(self%isw_S0_solid, 'isw_S0_solid', '', &
           'layer-1 elemental sulphur (0: dissolved column, 1: own solid pool)', default=0)
      if (self%isw_S0_solid == 1) &
         call self%register_state_variable(self%id_S0s, 'S0s', 'mmol S/m^2', &
              'elemental sulfur, solid, layer 1', minimum=0.0_rk)
      ! K_FeS_pel: rate constant for FeS precipitation in pelagic bottom water
      ! Usually lower than benthic because less reactive Fe available in water column
      call self%get_parameter(self%K_FeS_pel, 'K_FeS_pel', '1/d', &
           'FeS precipitation rate in pelagic (scavenging)', default=0.1_rk)
      ! Vertical placement of sulfate reduction (jsasaki 2026-08-15; design:
      ! nippon-steel/docs/14-anaerobic-pathway.md section 4). The original
      ! wiring put ALL SR products (H2S + alkalinity) in Layer 3, whose
      ! exchange timescale is far longer than the tank's 72-h closures: the
      ! SR alkalinity accumulated at depth while the observed water-column
      ! dark TA rise (+79..+112 umol/kg/72 h) never appeared. In a thin,
      ! organic-rich sediment SR runs just below the interface, so a
      ! fraction p_sr_1 of the production (H2S and its +2 TA/S) is delivered
      ! to Layer 1, where the existing O2-dependent oxidation chain also
      ! yields the observed dark-light TA sign flip (lit: prompt reoxidation
      ! retracts the TA; dark: it survives). Default 0 = legacy layer-3-only
      ! behaviour (bit-identical).
      call self%get_parameter(self%p_sr_1, 'p_sr_1', '-', &
           'fraction of sulfate reduction delivered at the interface (Layer 1)', &
           default=0.0_rk, minimum=0.0_rk, maximum=1.0_rk)
      !---> jsasaki 2026-10-18: carbonate Step 4c B (review round 4: astra #1, Fable #5). isw_alloc = 1 moves the deep share
      ! (1 - share_1) of the sulfate reduction (its H2S and +2 TA per S) and of the Fe(III)-reduction branch (its TA and the H2S
      ! it displaces) from layer 3 into LAYER 2, where the anaerobic bacteria oxidise the carbon; no anaerobic mineralisation
      ! term then reaches layer 3 directly (layer 3 holds what diffuses into it; the local layer-3 iron reactions, which read
      ! and write layer 3, are unchanged). Applied as a transfer added after the legacy terms (layer 3 -x, layer 2 +x), so the
      ! legacy code path is untouched. The carbon side (the anaerobic bacteria's DIC, NH4, PO4 and their TA) is split with the
      ! same share_1 by benthic_bacteria f_top = p_sr_1 (set together by the driver; constant share only, no SR2 thresholds).
      ! 0 (default) = legacy allocation, bit-identical.
      call self%get_parameter(self%isw_alloc, 'isw_alloc', '', &
           'anaerobic mineralisation allocation (0: legacy, deep share of SR and Fe(III) reduction in layer 3; 1: in layer 2)', &
           default=0, minimum=0, maximum=1)
      !<--- jsasaki 2026-10-18
      ! O2 control of the interface oxidation (jsasaki 2026-08-15, docs/14
      ! section 5). The legacy Monod uses the layer-1 CONCENTRATION
      ! G2o/D1m, which in the tank runs sits at a supersaturated
      ! 2900-3300 mmol/m^3 in lit AND dark alike (a pool/thickness
      ! bookkeeping artefact) - it carries no light/dark information, so
      ! sulfide oxidation cannot discriminate the regimes and the observed
      ! dark-light TA sign flip cannot be expressed. Physically the
      ! near-interface oxidation is supplied by O2 from the overlying
      ! water; with K_O2_half_pel > 0 the layer-1 H2S/S0 oxidation uses a
      ! cubic-Hill response to BOTTOM-WATER O2 instead (lit ~200-230 vs
      ! dark ~80-200 mmol/m^3 gives the contrast). Default 0 = legacy
      ! (bit-identical).
      call self%get_parameter(self%K_O2_half_pel, 'K_O2_half_pel', 'mmol/m^3', &
           'bottom-water O2 half-saturation (cubic Hill) for interface oxidation (0: legacy layer-1 Monod)', &
           default=0.0_rk, minimum=0.0_rk)
      ! Light-driven interface oxidation (jsasaki 2026-08-15, docs/14
      ! section 6). Even with the bottom-water O2 response, lit and dark
      ! regimes barely separate: the gated tank (like the real one) keeps
      ! dark bottom water at 110-200 mmol/m^3. The controlling physics is
      ! the MAT MICROENVIRONMENT: benthic-producer photosynthesis
      ! super-oxygenates the top millimetres in the light, while in
      ! darkness the mat goes anoxic within minutes regardless of the
      ! overlying water (classic microsensor observation). With
      ! K_par_ox > 0 the interface H2S/S0 oxidation factor becomes
      ! max(f_O2, PAR/(PAR + K_par_ox)) - light guarantees oxidation, and
      ! in the dark the O2 term takes over. Default 0 = off (bit-identical).
      call self%get_parameter(self%K_par_ox, 'K_par_ox', 'W/m^2', &
           'PAR half-saturation for light-driven interface oxidation (0: off)', &
           default=0.0_rk, minimum=0.0_rk)

      ! jsasaki 2026-12-03: one switch supplies or removes the bacterial cascade weights.
      call self%get_parameter(self%isw_bed_redox,'isw_bed_redox','-', &
           'organic-matter redox cascade (0: legacy; 1: O2, NO3, Fe, SO4)',default=1,minimum=0,maximum=1)

      !---> jsasaki 2026-10-07: unification family D wave 2 part 2: the MUSE iron cycle (annex D rows 16-19)
      ! isw_fe = 1 adds four bed-column states (Fe2 total, Fe3, FeS, FeS2, mmol Fe/m2, mixed over the column depth) and the laws of
      ! muse/src/sed_network_c.F90 (shared module benthos_iron_laws): Fe2 + O2, FeS precipitation and dissolution
      ! (saturation, K_c), FeS + O2, pyritisation, FeS2 + O2, H2S + Fe(III), and the Fe(III) branch of the anaerobic
      ! respiration (4 Fe(III) per C, partition against sulfate by the MUSE cascade). It REPLACES the irreversible K_FeS_ben
      ! sink (switched off in the benthos), and it replaces the bottom-water-O2 Hill (K_O2_half_pel), the PAR gate (K_par_ox)
      ! and the layer-1 Monod on G2o/D1m of the sulfide and S0 oxidation by the MUSE bimolecular laws on pore-water O2 per
      ! layer (k_hs_tot, k_s0ox, f_ox_direct = 1 - f_s0), with the per-reaction Q10 of the temperature table. 0 = legacy.
      ! Not supported with the fixed H2S grid (isw_h2s_layers 2) or the ledger counters.
      call self%get_parameter(self%isw_fe, 'isw_fe', '', &
           'MUSE iron cycle: Fe2/Fe3/FeS/FeS2 states and laws replace K_FeS_ben and the O2/PAR gates (0: legacy, 1: on)', &
           default=0, minimum=0, maximum=1)
      if (self%isw_fe == 1) then
         call self%get_parameter(self%isw_fe3red, 'isw_fe3red', '', &
              'Fe(III) reduction branch of the anaerobic respiration (0: off, 1: on; MUSE R3)', default=1, minimum=0, maximum=1)
         call self%get_parameter(self%k_hs_tot, 'k_hs_tot', '(mmol/m^3)^-1/d', &
              'aerobic sulfide oxidation constant on pore-water H2S and O2 (MUSE k_hs_tot)', default=1.0_rk, minimum=0.0_rk)
         call self%get_parameter(self%k_s0ox, 'k_s0ox', '(mmol/m^3)^-1/d', &
              'S0 oxidation constant on solid S0 and pore-water O2 (MUSE k_s0ox)', default=0.02_rk, minimum=0.0_rk)
         call self%get_parameter(self%fep%k_feox, 'k_feox', '(mmol/m^3)^-1/d', 'Fe2 oxidation by O2 (MUSE k_feox)', &
              default=3.5_rk, minimum=0.0_rk)
         call self%get_parameter(self%fep%k_isp, 'k_isp', 'mmol/m^3 solid/d', 'FeS precipitation (MUSE k_isp)', &
              default=2.74e4_rk, minimum=0.0_rk)
         call self%get_parameter(self%fep%k_isd, 'k_isd', '1/d', 'FeS dissolution (MUSE k_isd)', default=8.21e-3_rk, minimum=0.0_rk)
         call self%get_parameter(self%fep%K_c, 'K_c', '(mmol/m^3)^2', 'conditional FeS solubility product at the declared pH 7.5 (MUSE K_c)', &
              default=130.0_rk, minimum=1.0e-12_rk)
         call self%get_parameter(self%fep%k_fesox, 'k_fesox', '(mmol/m^3)^-1/d', 'FeS oxidation by O2 (MUSE k_fesox)', &
              default=2.2e-3_rk, minimum=0.0_rk)
         call self%get_parameter(self%fep%k_pyr0, 'k_pyr0', '(mmol/m^3)^-1/d', 'pyritisation FeS + S0 (MUSE k_pyr0)', &
              default=1.73e-4_rk, minimum=0.0_rk)
         call self%get_parameter(self%fep%k_pyox, 'k_pyox', '(mmol/m^3)^-1/d', 'pyrite oxidation by O2 (MUSE k_pyox)', &
              default=3.0e-4_rk, minimum=0.0_rk)
         call self%get_parameter(self%fep%k_sfe, 'k_sfe', '(mmol/m^3)^-1/d', 'H2S + Fe(III) (MUSE k_sfe)', &
              default=1.2e-4_rk, minimum=0.0_rk)
         call self%get_parameter(self%fep%Ks_Fe2, 'Ks_Fe2', '-', 'Fe2 sorption, rho_s K_D per solid volume (MUSE Ks_Fe2)', &
              default=2.65_rk * 268.0_rk, minimum=0.0_rk)
         call self%get_parameter(self%fep%q10(1), 'q10_fe2', '-', 'Q10 of Fe2 oxidation (temperature table Q10_fe2)', &
              default=4.4_rk, minimum=1.0_rk)
         call self%get_parameter(self%fep%q10(2), 'q10_isp', '-', 'Q10 of FeS precipitation (Q10_isp)', default=1.0_rk, minimum=1.0_rk)
         call self%get_parameter(self%fep%q10(3), 'q10_fes', '-', 'Q10 of FeS oxidation (Q10_fes)', default=2.0_rk, minimum=1.0_rk)
         call self%get_parameter(self%fep%q10(4), 'q10_pyr', '-', 'Q10 of pyritisation (Q10_pyr)', default=2.8_rk, minimum=1.0_rk)
         call self%get_parameter(self%fep%q10(5), 'q10_pyox', '-', 'Q10 of pyrite oxidation (Q10_pyox)', default=2.3_rk, minimum=1.0_rk)
         call self%get_parameter(self%fep%q10(6), 'q10_sfe', '-', 'Q10 of H2S + Fe(III) (Q10_sfe)', default=1.0_rk, minimum=1.0_rk)
         call self%get_parameter(self%fep%q10(7), 'q10_isd', '-', 'Q10 of FeS dissolution (Q10_isd)', default=1.0_rk, minimum=1.0_rk)
      end if
      if (self%isw_fe == 1 .or. self%isw_bed_redox == 1) then
         call self%get_parameter(self%fep%K_Fe3, 'K_Fe3', 'mmol/m^3 solid', 'Fe(III) half-saturation of its reduction (MUSE K_Fe3)', &
              default=5.0e4_rk, minimum=1.0e-12_rk)
         call self%get_parameter(self%fep%K_SO4, 'K_SO4', 'mmol/m^3', 'sulfate half-saturation of its reduction (MUSE K_SO4)', &
              default=1600.0_rk, minimum=1.0e-12_rk)
         call self%get_parameter(self%fep%Kin_O2, 'Kin_O2', 'mmol/m^3', 'O2 inhibition constant of the anaerobic paths (MUSE Kin_O2)', &
              default=5.0_rk, minimum=1.0e-12_rk)
         call self%get_parameter(self%fep%Kin_NO3, 'Kin_NO3', 'mmol/m^3', 'NO3 inhibition constant of the anaerobic paths (MUSE Kin_NO3)', &
              default=5.0_rk, minimum=1.0e-12_rk)
         call self%get_parameter(self%fep%Kin_Fe3, 'Kin_Fe3', 'mmol/m^3 solid', 'Fe(III) inhibition constant of sulfate reduction (MUSE Kin_Fe3)', &
              default=5.0e4_rk, minimum=1.0e-12_rk)
         call self%get_parameter(self%SO4_ref, 'SO4_ref', 'mmol/m^3', 'pore-water sulfate when there is no coupled water sulfate anomaly', &
              default=28000.0_rk, minimum=1.0e-6_rk)
      end if
      if (self%isw_fe == 1) then
         call self%register_state_variable(self%id_Fe2, 'Fe2', 'mmol Fe/m^2', 'Fe(II), dissolved + sorbed total, column mean', &
              initial_value=0.0_rk, minimum=0.0_rk)
         call self%register_state_variable(self%id_Fe3, 'Fe3', 'mmol Fe/m^2', 'reactive Fe(III), solid, column mean', &
              initial_value=0.0_rk, minimum=0.0_rk)
         call self%register_state_variable(self%id_FeS, 'FeS', 'mmol Fe/m^2', 'iron monosulfide (acid volatile), solid', &
              initial_value=0.0_rk, minimum=0.0_rk)
         call self%register_state_variable(self%id_FeS2, 'FeS2', 'mmol Fe/m^2', 'pyrite, solid', &
              initial_value=0.0_rk, minimum=0.0_rk)
         ! S0 of layers 2 and 3 is a SOLID pool of its own: the dissolved-matter column G2_S0 exports every production to the
         ! water at once (it has no relaxation time for last_layer 3), which would draw or push S0 across the interface
         call self%register_state_variable(self%id_S0f(2), 'S0f2', 'mmol S/m^2', 'solid elemental sulfur, layer 2 (Fe laws)', &
              initial_value=0.0_rk, minimum=0.0_rk)
         call self%register_state_variable(self%id_S0f(3), 'S0f3', 'mmol S/m^2', 'solid elemental sulfur, layer 3 (Fe laws)', &
              initial_value=0.0_rk, minimum=0.0_rk)
         call self%register_diagnostic_variable(self%id_Rfe(jFEOX), 'R_Fe2_ox', 'mmol Fe/m^2/d', 'Fe2 oxidation by O2 (R9)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_Rfe(jISP), 'R_FeS_form', 'mmol S/m^2/d', 'FeS precipitation (R10)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_Rfe(jFESOX), 'R_FeS_ox', 'mmol S/m^2/d', 'FeS oxidation by O2 (R11)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_Rfe(jPYR), 'R_FeS2_form', 'mmol S/m^2/d', 'pyritisation FeS + S0 (R12)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_Rfe(jPYOX), 'R_FeS2_ox', 'mmol FeS2/m^2/d', 'pyrite oxidation (R13; reaction extent, 2 S per unit)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_Rfe(jSFE), 'R_H2S_Fe3', 'mmol S/m^2/d', 'H2S + Fe(III) (R14)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_Rfe(jISD), 'R_FeS_diss', 'mmol S/m^2/d', 'FeS dissolution (R16)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_Rfe(jFE3RED), 'R_Fe3_red', 'mmol C/m^2/d', &
              'organic carbon oxidised by Fe(III) (R3; 4 Fe(III) per C)', domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_Fe_total, 'Fe_total', 'mmol Fe/m^2', 'Fe2 + Fe3 + FeS + FeS2 (conserved)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_S_in_Fe, 'S_in_Fe', 'mmol S/m^2', 'sulfur held as FeS + 2 FeS2', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_fe_qO2_1, 'fe_qO2_1', 'mmol/m^3', 'pore-water O2, layer 1 (law input)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_fe_qNO3_1, 'fe_qNO3_1', 'mmol/m^3', 'pore-water NO3, layer 1 (law input)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_fe_qNO3_2, 'fe_qNO3_2', 'mmol/m^3', 'pore-water NO3, layer 2 (law input)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_fe_share(1), 'fe_share_1', '-', 'Fe(III) share of the layer-1 anaerobic carbon flux', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_fe_share(2), 'fe_share_3', '-', 'Fe(III) share of the layer-3 anaerobic carbon flux', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_fe_qH2S(1), 'fe_qH2S_1', 'mmol/m^3', 'pore-water sulfide, layer 1 (law input)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_fe_qH2S(2), 'fe_qH2S_2', 'mmol/m^3', 'pore-water sulfide, layer 2 (law input)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_fe_qH2S(3), 'fe_qH2S_3', 'mmol/m^3', 'pore-water sulfide, layer 3 (law input)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_fe_S0(1), 'fe_S0_1', 'mmol S/m^2', 'S0 inventory, layer 1 (law input)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_fe_S0(2), 'fe_S0_2', 'mmol S/m^2', 'S0 inventory, layer 2 (law input)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_fe_S0(3), 'fe_S0_3', 'mmol S/m^2', 'S0 inventory, layer 3 (law input)', &
              domain=domain_bottom, source=source_do_bottom)
         do ilay = 1, 10
            write (lab, '(i0)') ilay
            call self%register_diagnostic_variable(self%id_fe_app(ilay), 'fe_app_'//trim(lab), 'mmol/m^2/d', &
                 'applied Fe-block source (1 O2 layer 1, 2-4 H2S, 5-7 S0, 8-10 TA of layers 1-3)', &
                 domain=domain_bottom, source=source_do_bottom)
         end do
         call self%register_diagnostic_variable(self%id_fe_Rdirect, 'fe_R_ox_direct', 'mmol S/m^2/d', &
              'layer-1 H2S oxidation completed to SO4 in place (applied; the rest goes to S0)', domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_fe_qFe3, 'fe_qFe3', 'mmol/m^3 solid', 'solid Fe(III), column mean (law input)', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_fe_qFe2, 'fe_qFe2', 'mmol/m^3', 'dissolved Fe2, column mean (law input)', &
              domain=domain_bottom, source=source_do_bottom)
      end if
      !<--- jsasaki 2026-10-07

      ! SR2 (jsasaki 2026-09-22; nippon-steel docs/127 s7.2 and s8 item 5, review rounds 38-39). The layer-1 share of
      ! sulfate reduction becomes p_sr_1 * product of linear exclusion ramps, each exactly zero at or above its
      ! threshold: bottom-water O2, layer-1 PORE-WATER O2 (G2o/(poro*D1m)), layer-1 PORE-WATER NO3 (NO3_1/(poro*D1m))
      ! and light. A threshold of 0 switches its factor off; all 0 = legacy (share = p_sr_1; bit-identical, no new
      ! coupling, no new output). The same share is used for H2S, its +2 TA/S and every ledger counter; the remainder
      ! goes to layer 3, so total sulfate reduction is unchanged.
      call self%get_parameter(self%O2_thr_sr, 'O2_thr_sr', 'mmol O_2/m^3', &
           'SR2: O2 availability threshold for interface sulfate reduction (0: off)', default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%NO3_thr_sr, 'NO3_thr_sr', 'mmol N/m^3', &
           'SR2: layer-1 pore-water NO3 availability threshold (0: off)', default=0.0_rk, minimum=0.0_rk)
      call self%get_parameter(self%PAR_thr_sr, 'PAR_thr_sr', 'W/m^2', &
           'SR2: light threshold excluding interface sulfate reduction (0: off)', default=0.0_rk, minimum=0.0_rk)
      self%sr2_on = self%O2_thr_sr > 0.0_rk .or. self%NO3_thr_sr > 0.0_rk .or. self%PAR_thr_sr > 0.0_rk
      ! jsasaki 2026-10-07: unification family D wave 2 part 2: layer-1 nitrate and the porosity are also needed by the Fe laws
      if (self%NO3_thr_sr > 0.0_rk .or. self%isw_fe == 1 .or. self%isw_bed_redox == 1) then
         call self%register_state_dependency(self%id_NO3_1,'NO3_1','mmol N/m^2','nitrate in layer 1 (SR2 and redox)')
         ! jsasaki 2026-12-03: allow the usual native nitrate column to supply layer 1 automatically.
         if (self%isw_bed_redox == 1) call self%request_coupling(self%id_NO3_1,'K3/per_layer/n1')
      end if
      if (self%O2_thr_sr > 0.0_rk .or. self%NO3_thr_sr > 0.0_rk .or. self%isw_fe == 1) &
           call self%register_dependency(self%id_poro, sediment_porosity)
      if (self%sr2_on) call self%register_diagnostic_variable(self%id_sr_share_1, 'sr_share_1', '-', &
           'SR2: share of sulfate reduction placed in layer 1', domain=domain_bottom, source=source_do_bottom)

      ! LEDGER COUNTERS (2026-09-16, nippon-steel docs/119 §4.1 and §4.3 FC1).
      ! isw_ledger = 1 registers one diagnostic per source term this module
      ! writes to a ledger target (DIC, TA, O2, NO3, NH4, N2, PO4, Si, H2S, S0,
      ! CaCO3; organic matter only where it crosses between the water and the
      ! bed). Each value is the expression passed to the _SET_ODE_ /
      ! _SET_BOTTOM_ODE_ / _SET_BOTTOM_EXCHANGE_ call beside it, in this
      ! module's time unit (per day), with the sign applied to the target, so
      ! post-run gates can compare what the code applies against independently
      ! specified stoichiometry and against the state changes. Diagnostics only:
      ! never read by any reaction. isw_ledger = 0 (default) registers and
      ! computes nothing, bit-identical to the legacy build.
      ! Counters whose SET call depends on isw_S0_solid, isw_barrier_dest or
      ! legacy_ersem_compatibility are registered under the same condition.
      ! read here, not below: the H2S entries of the ledger depend on which bed representation applies
      call self%get_parameter(self%isw_h2s_layers, 'isw_h2s_layers', '', &
           'bed sulfide: 0 homogeneous G2_H2S column (legacy), 2 fixed grid (1: retired SR3-B)', default=0, minimum=0, maximum=2)
      ! nippon-steel docs/129 C2: export the layer-1 acid production of sulfur reoxidation (2 H+ per S0 or directly
      ! oxidised H2S), read by bL2's reoxidation-driven dissolution. 0 (default) registers nothing: bit-identical.
      call self%get_parameter(self%isw_acid_diag, 'isw_acid_diag', '', &
           'export the layer-1 sulfur-reoxidation acid production (docs/129 C2; 0: off, 1: on)', &
           default=0, minimum=0, maximum=1)
      if (self%isw_acid_diag == 1) call self%register_diagnostic_variable(self%id_acid_1, 'acid_1', 'mmol eq/m^2/d', &
           'layer-1 acid production by sulfur reoxidation (2 per S0 oxidised or H2S directly oxidised)', &
           source=source_do_bottom)
      call self%get_parameter(self%isw_ledger, 'isw_ledger', '', &
           'ledger counters: diagnostics of the source terms applied (0: off, 1: on)', &
           default=0, minimum=0, maximum=1)
      ! jsasaki 2026-10-07: unification family D wave 2 part 2: what isw_fe does not extend
      !---> jsasaki 2026-10-17: carbonate Step 2 CARB_METER: isw_fe = 1 now carries its own counters (the source terms of the
      ! iron block exactly as applied, added to the legacy counters, which keep meaning the legacy SET calls), so isw_ledger = 1 is
      ! accepted with it (it was refused). Diagnostics only.
      if (self%isw_fe == 1 .and. self%isw_ledger == 1) then
         call self%register_diagnostic_variable(self%id_ledger_fe_benTA(1), 'ledger_fe_benTA', 'mmol eq/m^2/d', &
              'ledger: iron block (Fe(III) reduction, Fe2+/FeS/FeS2 oxidation, FeS/FeS2 formation) -> benthic alkalinity layer 1', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_fe_benTA(2), 'ledger_fe_benTA2', 'mmol eq/m^2/d', &
              'ledger: iron block -> benthic alkalinity layer 2', domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_fe_benTA(3), 'ledger_fe_benTA3', 'mmol eq/m^2/d', &
              'ledger: iron block -> benthic alkalinity layer 3', domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_fe_H2S(1), 'ledger_fe_H2S_1', 'mmol S/m^2/d', &
              'ledger: iron block -> H2S layer 1', domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_fe_H2S(2), 'ledger_fe_H2S_2', 'mmol S/m^2/d', &
              'ledger: iron block -> H2S layer 2', domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_fe_H2S(3), 'ledger_fe_H2S_3', 'mmol S/m^2/d', &
              'ledger: iron block -> H2S layer 3', domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_fe_G2o, 'ledger_fe_G2o', 'mmol O_2/m^2/d', &
              'ledger: iron block -> benthic oxygen layer 1', domain=domain_bottom, source=source_do_bottom)
      end if
      !<--- jsasaki 2026-10-17
      ! jsasaki 2026-10-18: Step 4c B: the per-reaction allocation is implemented for the three-layer H2S column only
      if (self%isw_alloc == 1 .and. (self%isw_h2s_layers /= 0 .or. self%sr2_on .or. legacy_ersem_compatibility)) &
         call self%fatal_error('initialize', 'isw_alloc = 1 needs isw_h2s_layers = 0, a constant p_sr_1 share (no SR2) and the benthic alkalinity')
      if (self%isw_fe == 1 .and. self%isw_h2s_layers /= 0) call self%fatal_error('initialize', &
           'isw_fe = 1 is implemented for the three-layer H2S column only (isw_h2s_layers = 0)')
      ! jsasaki 2026-10-07: review round 1 #3, #13: the Fe laws treat layer-1 S0 as a solid and use the 20 degC reference of the shared laws
      if (self%isw_fe == 1 .and. self%isw_S0_solid /= 1) call self%fatal_error('initialize', &
           'isw_fe = 1 requires isw_S0_solid = 1 (the Fe laws act on solid S0)')
      if (self%isw_ledger == 1) then
       if (self%isw_h2s_layers == 0) then
         call self%register_diagnostic_variable(self%id_ledger_srfes_H2S_3, 'ledger_srfes_H2S_3', 'mmol S/m^2/d', &
              'ledger: sulfate reduction (layer-3 share) and FeS precipitation -> H2S layer 3', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_no3fes_H2S_2, 'ledger_no3fes_H2S_2', 'mmol S/m^2/d', &
              'ledger: H2S oxidation by NO3 and FeS precipitation -> H2S layer 2', &
              domain=domain_bottom, source=source_do_bottom)
       end if
         call self%register_diagnostic_variable(self%id_ledger_thio_NO3_2, 'ledger_thio_NO3_2', 'mmol N/m^2/d', &
              'ledger: thiodenitrification (H2S -> S0 and S0 -> SO4 by NO3) -> nitrate layer 2', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_thio_S0_2, 'ledger_thio_S0_2', 'mmol S/m^2/d', &
              'ledger: thiodenitrification (H2S -> S0 and S0 -> SO4 by NO3) -> S0 layer 2', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_thio_G4n, 'ledger_thio_G4n', 'mmol N/m^2/d', &
              'ledger: thiodenitrification (H2S -> S0 and S0 -> SO4 by NO3) -> dinitrogen gas', &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_ledger_thio_K4n2, 'ledger_thio_K4n2', 'mmol N/m^2/d', &
              'ledger: thiodenitrification DNRA share -> ammonium layer 2', &
              domain=domain_bottom, source=source_do_bottom)
         if (self%isw_h2s_layers == 0) then
            call self%register_diagnostic_variable(self%id_ledger_srox_H2S_1, 'ledger_srox_H2S_1', 'mmol S/m^2/d', &
                 'ledger: sulfate reduction (layer-1 share), H2S oxidation and FeS precipitation -> H2S layer 1', &
                 domain=domain_bottom, source=source_do_bottom)
         else if (self%isw_h2s_layers == 2) then
            ! What the FIXED GRID applies, summed over each ERSEM layer's coverage of the cells: production placed
            ! in that layer minus the first-order removal its own constant takes from the cells it covers. The sum
            ! over the three equals the total source the cell ODEs apply, so dM = sum(ledger) - J_applied closes.
            do ilay = 1, 3
               write (lab, '(i0)') ilay
               call self%register_diagnostic_variable(self%id_ledger_grid_H2S(ilay), &
                    'ledger_grid_H2S_'//trim(lab), 'mmol S/m^2/d', &
                    'ledger: fixed grid, net H2S source applied within ERSEM layer '//trim(lab), &
                    domain=domain_bottom, source=source_do_bottom)
            end do
         end if
         if (self%isw_S0_solid == 1) then
            call self%register_diagnostic_variable(self%id_ledger_oxbur_S0s, 'ledger_oxbur_S0s', 'mmol S/m^2/d', &
                 'ledger: H2S oxidation to S0, S0 oxidation and S0 burial -> solid S0 layer 1', &
                 domain=domain_bottom, source=source_do_bottom)
         else
            call self%register_diagnostic_variable(self%id_ledger_oxbur_S0_1, 'ledger_oxbur_S0_1', 'mmol S/m^2/d', &
                 'ledger: H2S oxidation to S0, S0 oxidation and S0 burial -> S0 layer 1', &
                 domain=domain_bottom, source=source_do_bottom)
         end if
         call self%register_diagnostic_variable(self%id_ledger_ox1_G2o, 'ledger_ox1_G2o', 'mmol O_2/m^2/d', &
              'ledger: H2S oxidation (to S0 and direct to SO4) and S0 oxidation -> benthic oxygen layer 1', &
              domain=domain_bottom, source=source_do_bottom)
         if (.not.legacy_ersem_compatibility) then
            call self%register_diagnostic_variable(self%id_ledger_thio_benTA2, 'ledger_thio_benTA2', 'mmol eq/m^2/d', &
                 'ledger: thiodenitrification (H2S -> S0 and S0 -> SO4 by NO3) -> benthic alkalinity layer 2', &
                 domain=domain_bottom, source=source_do_bottom)
            call self%register_diagnostic_variable(self%id_ledger_srox_benTA, 'ledger_srox_benTA', 'mmol eq/m^2/d', &
                 'ledger: sulfate reduction (layer-1 share), S0 oxidation and direct H2S oxidation -> benthic alkalinity layer 1', &
                 domain=domain_bottom, source=source_do_bottom)
            call self%register_diagnostic_variable(self%id_ledger_sr3_benTA3, 'ledger_sr3_benTA3', 'mmol eq/m^2/d', &
                 'ledger: sulfate reduction (layer-3 share) -> benthic alkalinity layer 3', &
                 domain=domain_bottom, source=source_do_bottom)
         end if
         call self%register_diagnostic_variable(self%id_ledger_barfes_H2S_pel, 'ledger_barfes_H2S_pel', 'mmol S/m^2/d', &
              'ledger: oxic barrier oxidation and pelagic FeS scavenging -> pelagic H2S (exchange)', &
              domain=domain_bottom, source=source_do_bottom)
         if (self%isw_barrier_dest == 1) then
            if (self%isw_S0_solid == 1) then
               call self%register_diagnostic_variable(self%id_ledger_barrier_S0s, 'ledger_barrier_S0s', 'mmol S/m^2/d', &
                    'ledger: oxic barrier oxidation -> solid S0 layer 1', &
                    domain=domain_bottom, source=source_do_bottom)
            else
               call self%register_diagnostic_variable(self%id_ledger_barrier_S0_1, 'ledger_barrier_S0_1', 'mmol S/m^2/d', &
                    'ledger: oxic barrier oxidation -> S0 layer 1', &
                    domain=domain_bottom, source=source_do_bottom)
            end if
         else
            call self%register_diagnostic_variable(self%id_ledger_barrier_S0_pel, 'ledger_barrier_S0_pel', 'mmol S/m^2/d', &
                 'ledger: oxic barrier oxidation -> pelagic S0 (exchange)', &
                 domain=domain_bottom, source=source_do_bottom)
         end if
         call self%register_diagnostic_variable(self%id_ledger_barrier_O2_pel, 'ledger_barrier_O2_pel', 'mmol O_2/m^2/d', &
              'ledger: oxic barrier oxidation -> pelagic oxygen (exchange)', &
              domain=domain_bottom, source=source_do_bottom)
      end if

      call self%register_dependency(self%id_par, standard_variables%downwelling_photosynthetic_radiative_flux)
      ! jsasaki 2026-10-11: Stage Z bed light: optional bottom PAR (default 0 = off, bit-identical)
      call self%get_parameter(self%isw_par_bot, 'isw_par_bot', '', 'bed light: 0 = bottom-layer mean PAR, 1 = PAR at the bottom of the column (light/parEIR_bot)', default=0, minimum=0, maximum=1)
      if (self%isw_par_bot == 1) call self%register_dependency(self%id_par_bot, type_horizontal_standard_variable(name='ersem_bottom_downwelling_photosynthetic_radiative_flux'))

      !---> jsasaki 2026-10-07: unification family D: temperature factors of the sulfur reactions
      ! isw_temp_s = 1: the H2S oxidation (interface, layer-1 sink and oxic barrier)
      ! x q10_hs^(.), the S0 oxidation x q10_s0ox^(.). Defaults are MUSE's Q10 (sed_network_c.F90 q10 array: H2S+O2 2.3,
      ! S0+O2 2.0). Sulfate reduction gets NO factor here (review round 1 #2): it is K_H2S_prod x the anaerobic bacteria's
      ! respiration remin_rate, which already carries the bacterial Q10 (benthic_bacteria eT), and scaling only the sulfur
      ! product would break the electron balance between the carbon respiration and its H2S, TA and oxygen-debt bookkeeping.
      call self%get_parameter(self%isw_temp_s, 'isw_temp_s', '', &
           'Q10 temperature factors of H2S and S0 oxidation by O2 (0: none, legacy); sulfate reduction keeps its bacterial Q10', default=0, &
           minimum=0, maximum=1)
      call self%get_parameter(self%Tref_s, 'Tref_s', 'degrees_Celsius', 'reference temperature of the sulfur Q10 factors', &
           default=20.0_rk)
      call self%get_parameter(self%q10_hs, 'q10_hs', '-', 'Q10 of H2S oxidation by O2 (Millero 1987; MUSE q10(10:11))', &
           default=2.3_rk, minimum=1.0_rk)
      call self%get_parameter(self%q10_s0ox, 'q10_s0ox', '-', 'Q10 of S0 oxidation by O2 (MUSE q10(12))', &
           default=2.0_rk, minimum=1.0_rk)
      if (self%isw_fe == 1 .and. self%Tref_s /= 20.0_rk) call self%fatal_error('initialize', &
           'isw_fe = 1 requires Tref_s = 20 (the shared Fe and sulfur laws use the 20 degC reference)')   ! jsasaki 2026-10-07: review round 1 #13
      ! jsasaki 2026-10-07: unification family D wave 2 part 2: the Fe laws and the MUSE sulfur laws need the temperature too
      if (self%isw_temp_s == 1 .or. self%isw_fe == 1) call self%register_dependency(self%id_ETW_s, standard_variables%temperature)
      !<--- jsasaki 2026-10-07

      ! Register dependencies for layer-specific sulfur variables
      ! These link to variables created by benthic_column_dissolved_matter with composition 'h' and 'e'
      if (self%isw_h2s_layers == 1) call self%fatal_error('initialize', &
           'isw_h2s_layers = 1 (SR3-B moving sub-boxes) failed its transport gate and is retired (nippon-steel docs/127 s8.3); use 2')
      if (self%isw_h2s_layers == 2) then
         call register_h2s_grid(self)
      else
         call self%register_state_dependency(self%id_H2S_1, 'H2S_1', 'mmol S/m^2', &
              'hydrogen sulfide in layer 1')
         call self%register_state_dependency(self%id_H2S_2, 'H2S_2', 'mmol S/m^2', &
              'hydrogen sulfide in layer 2')
         call self%register_state_dependency(self%id_H2S_3, 'H2S_3', 'mmol S/m^2', &
              'hydrogen sulfide in layer 3')
      end if
      call self%register_state_dependency(self%id_S0_1, 'S0_1', 'mmol S/m^2', &
           'elemental sulfur in layer 1')
      call self%register_state_dependency(self%id_S0_2, 'S0_2', 'mmol S/m^2', &
           'elemental sulfur in layer 2')

      ! jsasaki 2026-12-03: share the O2 budget and expose the direct bed debit to the exchange profile.
      call self%get_parameter(self%isw_o2_inventory_limit, 'isw_o2_inventory_limit', '-', &
           'inventory limits for sulfur and iron oxidation (0: original rates, 1: limit by available stocks)', &
           default=1, minimum=0, maximum=1)
      if (self%isw_o2_inventory_limit == 1) then
         call self%register_global_dependency(self%id_hstep, box_step_length, required=.false.)
         ! jsasaki 2026-12-03: diagnostics of oxygen actually charged to the G2 reaction budget.
         call self%register_dependency(self%id_o2_budget,bed_o2_budget,required=.false.)
         call self%register_dependency(self%id_respiration_o2,bed_respiration_o2_demand,domain=domain_bottom)
         call self%register_dependency(self%id_nitrification_o2,bed_nitrification_o2_demand,required=.false.)
         ! jsasaki 2026-12-03: astra review t49 #1: publish demand before any G2 allocation.
         call self%register_dependency(self%id_o2_scale,bed_o2_scale,required=.false.)
         call set_dependency_flag(self%id_o2_scale%link%original,source_do_horizontal,dependency_flag_stale)
         call set_dependency_flag(self%id_respiration_o2%link%original,source_do_horizontal,dependency_flag_stale)
         call set_dependency_flag(self%id_nitrification_o2%link%original,source_do_horizontal,dependency_flag_stale)
         call self%register_diagnostic_variable(self%id_kinetic_o2,'kinetic_o2_demand','mmol O_2/m^2/d', &
              'sulfur and iron reoxidation demand before G2 allocation', &
              domain=domain_bottom,source=source_do_horizontal)
         call self%add_to_aggregate_variable(bed_kinetic_o2_demand,self%id_kinetic_o2)
         call self%register_diagnostic_variable(self%id_bed_o2_excess,'bed_O2_budget_excess','mmol O_2/m^2/d', &
              'realized aerobic bed reactions above the G2 budget',source=source_do_bottom)
         call self%register_dependency(self%id_pel_o2_demand, pel_sulfur_o2_demand, required=.false.)
         call self%register_dependency(self%id_pel_h2s_demand, pel_sulfur_h2s_demand, required=.false.)
         call self%register_diagnostic_variable(self%id_bed_o2_demand, 'reoxidation_O2_demand', 'mmol O_2/m^2/d', &
              'applied oxygen demand of bed sulfur and iron reoxidation', standard_variable=bed_reoxidation_o2_demand, &
              domain=domain_bottom, source=source_do_bottom)
         call self%register_diagnostic_variable(self%id_water_o2_remaining, 'bottom_O2_supply_remaining', 'mmol O_2/m^2/d', &
              'bottom-water oxygen budget for G2 after sulfur oxidation', standard_variable=remaining_bottom_o2_supply, &
              domain=domain_bottom, output=output_none, source=source_do_bottom)
      end if

      ! Oxygen in Layer 1 for oxidation reactions
      call self%register_state_dependency(self%id_G2o, 'G2o', 'mmol O_2/m^2', &
           'oxygen in layer 1')

      ! NO3 in Layer 2 for H2S-NO3 oxidation (chemolithotrophic denitrification)
      call self%register_state_dependency(self%id_NO3_2, 'NO3_2', 'mmol N/m^2', &
           'nitrate in layer 2')

      ! Dinitrogen gas - couples to benthic_nitrogen_cycle's G4n
      call self%register_state_dependency(self%id_G4n, 'G4n', 'mmol N/m^2', &
           'dinitrogen gas')

      ! Ammonium in Layer 2 for DNRA pathway
      call self%register_state_dependency(self%id_K4n2, 'K4n2', 'mmol N/m^2', &
           'ammonium in layer 2')

      ! Pelagic variables at bottom for oxic barrier mechanism
      call self%register_state_dependency(self%id_H2S_pel, 'H2S_pel', 'mmol S/m^3', &
           'pelagic hydrogen sulfide')
      call self%register_state_dependency(self%id_S0_pel, 'S0_pel', 'mmol S/m^3', &
           'pelagic elemental sulfur')
      call self%register_state_dependency(self%id_O2_pel, 'O2_pel', 'mmol O_2/m^3', &
           'pelagic oxygen')

      ! Layer depths
      call self%register_dependency(self%id_D1m, depth_of_bottom_interface_of_layer_1)
      call self%register_dependency(self%id_D2m, depth_of_bottom_interface_of_layer_2)
      call self%register_dependency(self%id_Dtot, depth_of_sediment_column)

      ! Bottom cell thickness for converting volumetric rates to areal fluxes
      call self%register_dependency(self%id_h_bottom, standard_variables%cell_thickness)

      ! Alkalinity coupling for sulfur redox reactions
      ! Following benthic_nitrogen_cycle.F90 pattern
      if (.not.legacy_ersem_compatibility) then
         call self%register_state_dependency(self%id_benTA, 'benTA', 'mEq/m^2', &
              'benthic alkalinity in aerobic layer')
         call self%register_state_dependency(self%id_benTA2, 'benTA2', 'mEq/m^2', &
              'benthic alkalinity in anaerobic layer')
         call self%register_state_dependency(self%id_benTA3, 'benTA3', 'mEq/m^2', &
              'benthic alkalinity in layer 3')
      end if

      ! jsasaki 2026-12-03: astra review t46 #2: keep the sulfate coupling and ledger in both modes.
      call self%register_state_dependency(self%id_SO4a_pel,'SO4a_pel','mmol S/m^3', &
           'sulfate anomaly in bottom water',required=.false.)
      call self%register_diagnostic_variable(self%id_SO4_exchange,'redox_SO4_pb_flux','mmol S/m^2/d', &
           'net sulfate return to the external reservoir (positive towards water)',source=source_do_bottom)

      ! jsasaki 2026-12-03: in cascade mode the child sees only states and the parent sees the realized rates.
      if (self%isw_bed_redox == 1) then
         allocate(redox)
         call self%add_child(redox,'om_redox',configunit=-1)
         redox%fep = self%fep
         redox%fe_reduction = self%isw_fe == 1 .and. self%isw_fe3red == 1
         redox%SO4_ref = self%SO4_ref
         call self%get_parameter(redox%K_NO3,'K_NO3_redox','mmol N/m^3', &
              'OM nitrate respiration half-saturation (MUSE K_NO3)',default=30.0_rk,minimum=1.0e-12_rk)
         call redox%register_dependency(redox%id_o2,'oxygen_stock','mmol O_2/m^2','bed oxygen inventory')
         call redox%request_coupling(redox%id_o2,self%id_G2o%link)
         call redox%register_dependency(redox%id_D1m,depth_of_bottom_interface_of_layer_1)
         call redox%register_dependency(redox%id_D2m,depth_of_bottom_interface_of_layer_2)
         call redox%register_dependency(redox%id_Dtot,depth_of_sediment_column)
         call redox%register_dependency(redox%id_poro,sediment_porosity)
         if (redox%fe_reduction) then
            call redox%register_dependency(redox%id_fe3,'iron_stock','mmol Fe/m^2','column reactive Fe(III)')
            call redox%request_coupling(redox%id_fe3,self%id_Fe3%link)
         end if
         call redox%register_dependency(redox%id_SO4a,'sulfate_anomaly','mmol S/m^3','sulfate anomaly',required=.false.)
         call redox%request_coupling(redox%id_SO4a,self%id_SO4a_pel%link)
         call redox%register_dependency(redox%id_salt,standard_variables%practical_salinity)
         do ilay = 1, 2
            write(layer,'(i1)') ilay
            call redox%register_dependency(redox%id_no3(ilay),'nitrate_stock_'//layer,'mmol N/m^2','layer nitrate inventory')
            if (ilay == 1) then
               call redox%request_coupling(redox%id_no3(ilay),self%id_NO3_1%link)
            else
               call redox%request_coupling(redox%id_no3(ilay),self%id_NO3_2%link)
            end if
            call self%register_dependency(self%id_redox_c_fe(ilay),'redox_Fe_C_'//layer,'mmol C/m^2/d', &
                 'organic carbon respired on Fe(III)')
            call self%request_coupling(self%id_redox_c_fe(ilay),'H'//layer//'/redox_C_Fe3')
            call self%register_dependency(self%id_redox_c_so4(ilay),'redox_SO4_C_'//layer,'mmol C/m^2/d', &
                 'organic carbon respired on sulfate')
            call self%request_coupling(self%id_redox_c_so4(ilay),'H'//layer//'/redox_C_SO4')
            call set_dependency_flag(self%id_redox_c_fe(ilay)%link%original, &
                 source_do_horizontal,dependency_flag_stale)
            call set_dependency_flag(self%id_redox_c_so4(ilay)%link%original, &
                 source_do_horizontal,dependency_flag_stale)
            do acceptor = 1, 3
               call redox%register_diagnostic_variable(redox%id_weight(acceptor,ilay), &
                    redox_acceptor(acceptor)//'_'//layer,'-','anaerobic respiration weight', &
                    standard_variable=sediment_redox_weight(acceptor,ilay),domain=domain_bottom,source=source_do_bottom)
            end do
         end do
      end if
      call self%register_dependency(self%id_remin_rate,'remin_rate','mg C/m^2/d','legacy anaerobic remineralization', &
           required=self%isw_bed_redox == 0)
      call set_dependency_flag(self%id_remin_rate%link%original,source_do_horizontal,dependency_flag_stale)

      ! Diagnostic variables
      call self%register_diagnostic_variable(self%id_R_sulfate_red, 'R_sulfate_red', &
           'mmol S/m^2/d', 'sulfate reduction rate (H2S production)', &
           domain=domain_bottom, source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_R_H2S_ox_ben, 'R_H2S_ox_ben', &
           'mmol S/m^2/d', 'benthic H2S oxidation rate (O2)', &
           domain=domain_bottom, source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_R_H2S_NO3_ox, 'R_H2S_NO3_ox', &
           'mmol S/m^2/d', 'H2S oxidation by NO3 in Layer 2', &
           domain=domain_bottom, source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_R_S0_NO3_ox, 'R_S0_NO3_ox', &
           'mmol S/m^2/d', 'S0 oxidation to sulfate by NO3 in Layer 2', &
           domain=domain_bottom, source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_R_S0_ox_ben, 'R_S0_ox_ben', &
           'mmol S/m^2/d', 'benthic S0 oxidation rate', &
           domain=domain_bottom, source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_R_S0_burial, 'R_S0_burial', &
           'mmol S/m^2/d', 'benthic S0 burial rate', &
           domain=domain_bottom, source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_R_barrier_ox, 'R_barrier_ox', &
           'mmol S/m^2/d', 'H2S oxidation by oxic barrier', &
           domain=domain_bottom, source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_R_FeS_ben, 'R_FeS_ben', &
           'mmol S/m^2/d', 'FeS precipitation in benthic (H2S removal)', &
           domain=domain_bottom, source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_R_FeS_pel, 'R_FeS_pel', &
           'mmol S/m^2/d', 'FeS precipitation in pelagic (H2S scavenging)', &
           domain=domain_bottom, source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_f_barrier, 'f_barrier', &
           '-', 'oxic barrier suppression factor (0=no barrier, 1=complete)', &
           domain=domain_bottom, source=source_do_bottom)

   end subroutine initialize

   subroutine do_bottom(self, _ARGUMENTS_DO_BOTTOM_)
      class(type_ersem_benthic_sulfur_cycle), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_
      call evaluate_bottom(self,_ARGUMENTS_DO_BOTTOM_,.false.)
   end subroutine do_bottom

   subroutine do_horizontal(self,_ARGUMENTS_HORIZONTAL_)
      class(type_ersem_benthic_sulfur_cycle), intent(in) :: self
      _DECLARE_ARGUMENTS_HORIZONTAL_
      call evaluate_bottom(self,_ARGUMENTS_HORIZONTAL_,.true.)
   end subroutine do_horizontal

   subroutine evaluate_bottom(self,_ARGUMENTS_DO_BOTTOM_,kinetics_only)
      class(type_ersem_benthic_sulfur_cycle), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_
      logical, intent(in) :: kinetics_only

      real(rk) :: H2S_1, H2S_2, H2S_3, S0_1, S0_2, G2o, NO3_2
      real(rk) :: H2S_pel, S0_pel, O2_pel
      real(rk) :: D1m, D2m, remin_rate, h_bottom, interfaces(3), d1_state, d2_state
      real(rk) :: O2_conc_1, NO3_conc_2, f_O2, f_O2_pel, f_NO3
      real(rk) :: R_sulfate_red, R_H2S_ox_1, R_H2S_NO3_ox, R_S0_NO3_ox, R_S0_ox_1, R_S0_burial
      real(rk) :: R_ox_direct, R_ox_to_S0
      real(rk) :: r_no3_S0, r_ta_S0
      real(rk) :: r_no3, r_ta
      real(rk) :: f_barrier, R_barrier_ox
      ! jsasaki 2026-12-03: budget at most 90% of the starting stock, leaving room for other host tendencies.
      real(rk), parameter :: stock_fraction = 0.9_rk
      real(rk) :: hd, pel_o2_demand, pel_h2s_demand, water_o2_remaining, bed_o2_demand, bed_o2_factor
      real(rk) :: o2_budget, respiration_o2, nitrification_o2, o2_excess
      real(rk) :: par, f_par
      real(rk) :: ETW_s, fT_hs, fT_s0   ! jsasaki 2026-10-07: unification family D
      real(rk) :: share_1, poro, NO3_1, f_ex
      ! jsasaki 2026-12-03: realized sulfate rates and net sulfate exchange with water.
      real(rk) :: sulfate_c(2), sr_1, sr_deep, sulfate_exchange
      real(rk), allocatable :: mh(:), fr(:, :), ov(:, :)
      integer  :: kbox
      real(rk) :: Dtot, hl(3), kl(3), Slay(3), Pl1, Pl3, Sj, sumS, tD1, tD2, yday
      real(rk) :: R_FeS_1, R_FeS_2, R_FeS_3, R_FeS_ben, R_FeS_pel
      !---> jsasaki 2026-10-07: unification family D wave 2 part 2 (isw_fe = 1)
      real(rk) :: Dtot_fe, hl_fe(3), hc_fe(3), Fe2_t, Fe3_t, FeS_t, FeS2_t, S0_2f, S0_3, Fe2_b, Fe3_b, FeS_b, FeS2_b, S0b(3), S0_l(3)
      real(rk) :: qH2S_l(3), qO2_l(3), qNO3_l(3), rl(nfe, 3), rx(nfe), sm(nsp_fe, nfe), sh_fe(2), xC1, xC3, Cflux
      real(rk) :: r10_fe, r11_fe, r12_fe, dH2S(3), dS0(3), dTA(3), dFe2, dFe3, dFeS, dFeS2, dO2, qFe3_s
      integer  :: ilay_fe
      !<--- jsasaki 2026-10-07
      real(rk) :: x_alloc   ! jsasaki 2026-10-18: Step 4c B: deep-share transfer (layer 3 -> layer 2)

      ! jsasaki 2026-12-03: the optional host trial length is zero for instantaneous diagnostics.
      hd = 0.0_rk
      if (self%isw_o2_inventory_limit == 1) then
         if (self%id_hstep%global_index /= -1) then
            _GET_GLOBAL_(self%id_hstep, hd)
            hd = hd / 86400.0_rk
         end if
      end if

      _HORIZONTAL_LOOP_BEGIN_
      cell: block

         ! Get state variables
         if (self%isw_h2s_layers == 2) then
            if (.not. allocated(mh)) allocate(mh(self%n_h2s), fr(3, self%n_h2s), ov(3, self%n_h2s))
            _GET_HORIZONTAL_(self%id_D1m, D1m)
            _GET_HORIZONTAL_(self%id_D2m, D2m)
            _GET_HORIZONTAL_(self%id_Dtot, Dtot)
            call h2s_check_geometry(self, D1m, D2m, Dtot, self%minD_h2s, self%dtot_h2s)
            hl = (/ D1m, D2m - D1m, Dtot - D2m /)
            call h2s_coverage(self%z_h2s, D1m, D2m, Dtot, ov)
            do kbox = 1, self%n_h2s
               _GET_HORIZONTAL_(self%id_h2s(kbox), mh(kbox))
               fr(:, kbox) = ov(:, kbox) / (self%z_h2s(kbox + 1) - self%z_h2s(kbox))
            end do
            ! the ERSEM-layer inventories the kinetics act on (each cell weighted by its length in the layer), clipped
            ! per CELL so that the cell sinks below and the layer rates driving the products are the same sums
            H2S_1 = sum(fr(1, :) * max(0.0_rk, mh))
            H2S_2 = sum(fr(2, :) * max(0.0_rk, mh))
            H2S_3 = sum(fr(3, :) * max(0.0_rk, mh))
         else
            _GET_HORIZONTAL_(self%id_H2S_1, H2S_1)
            _GET_HORIZONTAL_(self%id_H2S_2, H2S_2)
            _GET_HORIZONTAL_(self%id_H2S_3, H2S_3)
         end if
         _GET_HORIZONTAL_(self%id_S0_2, S0_2)   ! only WRITTEN before K_S0_NO3_ox
         if (self%isw_S0_solid == 1) then
            _GET_HORIZONTAL_(self%id_S0s, S0_1)
         else
            _GET_HORIZONTAL_(self%id_S0_1, S0_1)
         end if
         _GET_HORIZONTAL_(self%id_G2o, G2o)
         _GET_HORIZONTAL_(self%id_NO3_2, NO3_2)

         ! Get pelagic variables at bottom
         _GET_(self%id_H2S_pel, H2S_pel)
         _GET_(self%id_S0_pel, S0_pel)
         _GET_(self%id_O2_pel, O2_pel)

         ! jsasaki 2026-12-03: astra review t46 #1: use the same effective layers as the nitrate profile.
         _GET_HORIZONTAL_(self%id_D1m, d1_state)
         _GET_HORIZONTAL_(self%id_D2m, d2_state)
         _GET_HORIZONTAL_(self%id_Dtot, Dtot)
         interfaces = ordered_sediment_interfaces(d1_state,d2_state,Dtot)
         D1m = interfaces(1)
         D2m = interfaces(2)

         ! Get bottom cell thickness for pelagic exchange conversion (m)
         _GET_(self%id_h_bottom, h_bottom)

         ! Ensure non-negative
         H2S_1 = max(0.0_rk, H2S_1)
         H2S_2 = max(0.0_rk, H2S_2)
         S0_2 = max(0.0_rk, S0_2)
         H2S_3 = max(0.0_rk, H2S_3)
         S0_1 = max(0.0_rk, S0_1)
         G2o = max(0.0_rk, G2o)
         NO3_2 = max(0.0_rk, NO3_2)
         H2S_pel = max(0.0_rk, H2S_pel)
         S0_pel = max(0.0_rk, S0_pel)
         O2_pel = max(0.0_rk, O2_pel)

         !---> jsasaki 2026-10-07: unification family D: Q10 factors (all exactly 1 and not evaluated when isw_temp_s = 0)
         fT_hs = 1.0_rk; fT_s0 = 1.0_rk
         if (self%isw_temp_s == 1 .or. self%isw_fe == 1) then   ! jsasaki 2026-10-07: family D wave 2 part 2: isw_fe needs the factors too
            _GET_(self%id_ETW_s, ETW_s)
            fT_hs = self%q10_hs**((ETW_s - self%Tref_s) / 10.0_rk)
            fT_s0 = self%q10_s0ox**((ETW_s - self%Tref_s) / 10.0_rk)
         end if
         !<--- jsasaki 2026-10-07

         ! ============================================================
         ! LAYER 1: H2S and S0 oxidation (limited by O2 availability)
         ! ============================================================
         ! Convert depth-integrated O2 to concentration
         ! Guard against division by very small D1m (layer collapse)
         O2_conc_1 = G2o / max(D1m, 0.0001_rk)

         ! Oxygen limitation: cubic-Hill on bottom-water O2 when
         ! K_O2_half_pel > 0 (docs/14 section 5), else legacy Monod on the
         ! layer-1 concentration.
         if (self%K_O2_half_pel > 0.0_rk) then
            f_O2 = max(0.0_rk, O2_pel)**3 &
                 / (max(0.0_rk, O2_pel)**3 + self%K_O2_half_pel**3)
         else
            f_O2 = O2_conc_1 / (O2_conc_1 + self%K_O2_half)
         end if
         if (self%K_par_ox > 0.0_rk) then
            ! Mat-photosynthesis oxygenation: light guarantees interface
            ! oxidation regardless of the water-column O2 (docs/14 sec. 6)
            ! jsasaki 2026-10-11: Stage Z bed light switch
            if (self%isw_par_bot == 1) then
               _GET_HORIZONTAL_(self%id_par_bot, par)
            else
               _GET_(self%id_par, par)
            end if
            f_par = max(0.0_rk, par) / (max(0.0_rk, par) + self%K_par_ox)
            f_O2 = max(f_O2, f_par)
         end if

         ! jsasaki 2026-12-03: Hill and PAR can favour oxidation, but G2 supplies its oxygen.
         if (self%isw_o2_inventory_limit == 1) &
            f_O2 = min(f_O2, O2_conc_1 / (O2_conc_1 + self%K_O2_half))

         ! H2S + 0.5 O2 -> S0
         ! jsasaki 2026-10-07: unification family D: fT_hs = 1 unless isw_temp_s = 1
         R_H2S_ox_1 = self%K_H2S_ox * H2S_1 * f_O2 * fT_hs
         R_ox_direct = self%f_ox_direct * R_H2S_ox_1      ! completed to SO4 in place
         R_ox_to_S0  = R_H2S_ox_1 - R_ox_direct            ! legacy route via S0

         ! S0 + 1.5 O2 -> SO4 (removed from system)
         ! jsasaki 2026-10-07: unification family D: fT_s0 = 1 unless isw_temp_s = 1
         R_S0_ox_1 = self%K_S0_ox * S0_1 * f_O2 * fT_s0

         !---> jsasaki 2026-10-07: unification family D wave 2 part 2 (isw_fe = 1): the MUSE iron cycle (benthos_iron_laws)
         ! on the three ERSEM layers. Layer thicknesses D1m, D2m-D1m, Dtot-D2m; pore-water concentrations are the layer
         ! inventories over poro x thickness (G2o: oxygen exists in layer 1 only, ERSEM's last_layer 1; nitrate in layers
         ! 1-2); Fe pools are column means (inventory/Dtot, no vertical Fe resolution). The extents are per bulk volume and are
         ! multiplied by the layer thickness. K_FeS_ben is switched off (the FeS pool and its saturation law replace it) and
         ! the interface H2S and S0 oxidation use MUSE's bimolecular laws on the layer-1 pore-water O2 instead of the
         ! bottom-water-O2 Hill, the PAR gate and the G2o/D1m Monod.
         if (self%isw_fe == 1) then
            _GET_HORIZONTAL_(self%id_poro, poro)
            Dtot_fe = interfaces(3)
            if (.not. (poro > 0.0_rk .and. poro < 1.0_rk .and. Dtot_fe > 0.0_rk .and. Dtot_fe < huge(1.0_rk) &
                       .and. abs(d1_state) < huge(1.0_rk) .and. abs(d2_state) < huge(1.0_rk))) &
               call self%fatal_error('do_bottom', 'isw_fe: porosity must be in (0,1), the column depth and interfaces finite and positive')
            _GET_HORIZONTAL_(self%id_Fe2, Fe2_t)
            _GET_HORIZONTAL_(self%id_Fe3, Fe3_t)
            _GET_HORIZONTAL_(self%id_FeS, FeS_t)
            _GET_HORIZONTAL_(self%id_FeS2, FeS2_t)
            _GET_HORIZONTAL_(self%id_S0f(2), S0_2f)
            _GET_HORIZONTAL_(self%id_S0f(3), S0_3)
            _GET_HORIZONTAL_(self%id_NO3_1, NO3_1)
            S0_2f = max(0.0_rk, S0_2f)
            S0_3 = max(0.0_rk, S0_3)
            NO3_1 = max(0.0_rk, NO3_1)
            Fe2_b = max(0.0_rk, Fe2_t) / Dtot_fe
            Fe3_b = max(0.0_rk, Fe3_t) / Dtot_fe
            FeS_b = max(0.0_rk, FeS_t) / Dtot_fe
            FeS2_b = max(0.0_rk, FeS2_t) / Dtot_fe
            ! review round 1 #1, #2: the layer thicknesses are the true ones (they sum to Dtot); only the DENOMINATOR of a
            ! concentration is floored (hc, as the legacy code floors D1m at 0.1 mm), the reaction volume is not enlarged
            ! jsasaki 2026-12-03: astra review t46 #1: use ordered reaction volumes in both modes.
            hl_fe = [D1m,D2m-D1m,Dtot_fe-D2m]
            hc_fe = max(hl_fe, 0.0001_rk)
            S0_l = (/ S0_1, S0_2f, S0_3 /)
            qH2S_l = 0.0_rk; qO2_l = 0.0_rk; qNO3_l = 0.0_rk; S0b = 0.0_rk
            do ilay_fe = 1, 3
               if (hl_fe(ilay_fe) > 0.0_rk) S0b(ilay_fe) = S0_l(ilay_fe) / hc_fe(ilay_fe)
            end do
            if (hl_fe(1) > 0.0_rk) then
               qH2S_l(1) = H2S_1 / (poro * hc_fe(1))
               qO2_l(1) = G2o / (poro * hc_fe(1))
               qNO3_l(1) = NO3_1 / (poro * hc_fe(1))
            end if
            if (hl_fe(2) > 0.0_rk) then
               qH2S_l(2) = H2S_2 / (poro * hc_fe(2))
               qNO3_l(2) = NO3_2 / (poro * hc_fe(2))
            end if
            if (hl_fe(3) > 0.0_rk) qH2S_l(3) = H2S_3 / (poro * hc_fe(3))
            rl = 0.0_rk
            do ilay_fe = 1, 3
               if (hl_fe(ilay_fe) > 0.0_rk) then
                  call iron_extents(self%fep, ETW_s, poro, Fe2_b, Fe3_b, FeS_b, FeS2_b, S0b(ilay_fe), &
                                    qH2S_l(ilay_fe), qO2_l(ilay_fe), rx)
                  rl(:, ilay_fe) = rx * hl_fe(ilay_fe)
               end if
            end do
            ! the sulfur oxidation laws of MUSE (R6, R7, R8) in place of the O2 / PAR gate
            call sulfur_ox_extents(self%k_hs_tot, 1.0_rk - self%f_ox_direct, self%k_s0ox, self%q10_hs, self%q10_s0ox, &
                                   ETW_s, poro, S0b(1), qH2S_l(1), qO2_l(1), r10_fe, r11_fe, r12_fe)
            R_H2S_ox_1 = (r10_fe + r11_fe) * hl_fe(1)
            R_ox_direct = self%f_ox_direct * R_H2S_ox_1
            R_ox_to_S0 = R_H2S_ox_1 - R_ox_direct
            R_S0_ox_1 = r12_fe * hl_fe(1)
         end if
         !<--- jsasaki 2026-10-07

         ! jsasaki 2026-12-03: astra review t49 #1: use only starting-state aerobic extents.
         if (self%isw_fe == 1) call iron_stoich(sm)
         if (self%isw_o2_inventory_limit == 1) then
            bed_o2_demand = 0.5_rk * R_ox_to_S0 + 2.0_rk * R_ox_direct + 1.5_rk * R_S0_ox_1
            if (self%isw_fe == 1) bed_o2_demand = bed_o2_demand - sum(sm(sO2,1:7) * rl(1:7,1))
            if (kinetics_only) then
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_kinetic_o2,bed_o2_demand)
               exit cell
            end if

            o2_budget = -1.0_rk
            if (_AVAILABLE_HORIZONTAL_(self%id_o2_budget)) _GET_HORIZONTAL_(self%id_o2_budget,o2_budget)
            bed_o2_factor = 1.0_rk
            if (_AVAILABLE_HORIZONTAL_(self%id_o2_scale)) then
               _GET_HORIZONTAL_(self%id_o2_scale,bed_o2_factor)
            else if (hd > 0.0_rk .and. bed_o2_demand > 0.0_rk) then
               bed_o2_factor = min(1.0_rk, (bed_o2_stock_fraction * G2o / hd) / bed_o2_demand)
            end if
            f_O2 = f_O2 * bed_o2_factor
            R_H2S_ox_1 = R_H2S_ox_1 * bed_o2_factor
            R_ox_direct = R_ox_direct * bed_o2_factor
            R_ox_to_S0 = R_ox_to_S0 * bed_o2_factor
            R_S0_ox_1 = R_S0_ox_1 * bed_o2_factor
            if (self%isw_fe == 1) then
               rl(jFEOX,1) = rl(jFEOX,1) * bed_o2_factor
               rl(jFESOX,1) = rl(jFESOX,1) * bed_o2_factor
               rl(jPYOX,1) = rl(jPYOX,1) * bed_o2_factor
            end if
            bed_o2_demand = bed_o2_demand * bed_o2_factor

            o2_excess = 0.0_rk
            if (o2_budget >= 0.0_rk) then
               _GET_HORIZONTAL_(self%id_respiration_o2,respiration_o2)
               nitrification_o2 = 0.0_rk
               if (_AVAILABLE_HORIZONTAL_(self%id_nitrification_o2)) then
                  _GET_HORIZONTAL_(self%id_nitrification_o2,nitrification_o2)
               end if
               o2_excess = max(0.0_rk,respiration_o2 + nitrification_o2 + bed_o2_demand - o2_budget)
            end if
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_bed_o2_excess,o2_excess)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_bed_o2_demand,bed_o2_demand)
         end if

         ! Get remineralization rate from H2 bacteria
         remin_rate = 0.0_rk
         if (self%isw_bed_redox == 0) then
            _GET_HORIZONTAL_(self%id_remin_rate, remin_rate)
         end if

         remin_rate = max(0.0_rk, remin_rate)

         ! ============================================================
         ! LAYER 3: Sulfate reduction (always active - Layer 3 is anoxic)
         ! ============================================================
         ! H2S production is proportional to anaerobic OM remineralization
         ! Stoichiometry: 53 SO4 per 106 C -> 0.5 mol S per mol C
         ! remin_rate is in mg C/m^2/d (from H2/fHG3c); convert to mmol C via CMass
         R_sulfate_red = self%K_H2S_prod * remin_rate / CMass
         ! SR2: the layer-1 share (legacy: the constant p_sr_1)
         share_1 = self%p_sr_1
         if (self%sr2_on .and. self%isw_bed_redox == 0) then
            f_ex = 1.0_rk
            if (self%O2_thr_sr > 0.0_rk .or. self%NO3_thr_sr > 0.0_rk) then
               _GET_HORIZONTAL_(self%id_poro, poro)
               if (.not. (poro > 0.0_rk) .or. .not. (D1m > 0.0_rk)) &
                  call self%fatal_error('do_bottom', 'SR2: porosity and D1m must be positive')
            end if
            if (self%O2_thr_sr > 0.0_rk) f_ex = f_ex * max(0.0_rk, 1.0_rk - max(0.0_rk, O2_pel) / self%O2_thr_sr) &
                                                    * max(0.0_rk, 1.0_rk - max(0.0_rk, G2o) / (poro * D1m) / self%O2_thr_sr)
            if (self%NO3_thr_sr > 0.0_rk) then
               _GET_HORIZONTAL_(self%id_NO3_1, NO3_1)
               f_ex = f_ex * max(0.0_rk, 1.0_rk - max(0.0_rk, NO3_1) / (poro * D1m) / self%NO3_thr_sr)
            end if
            if (self%PAR_thr_sr > 0.0_rk) then
               ! jsasaki 2026-10-11: Stage Z bed light switch
               if (self%isw_par_bot == 1) then
                  _GET_HORIZONTAL_(self%id_par_bot, par)
               else
                  _GET_(self%id_par, par)
               end if
               f_ex = f_ex * max(0.0_rk, 1.0_rk - max(0.0_rk, par) / self%PAR_thr_sr)
            end if
            share_1 = self%p_sr_1 * min(1.0_rk, max(0.0_rk, f_ex))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_sr_share_1, share_1)
         end if

         ! jsasaki 2026-12-03: H1 produces sulfide in layer 1; H2 uses the native deep source.
         sr_1 = share_1 * R_sulfate_red
         sr_deep = (1.0_rk - share_1) * R_sulfate_red
         if (self%isw_bed_redox == 1) then
            _GET_HORIZONTAL_(self%id_redox_c_so4(1),sulfate_c(1))
            _GET_HORIZONTAL_(self%id_redox_c_so4(2),sulfate_c(2))
            sr_1 = 0.5_rk*sulfate_c(1)
            sr_deep = 0.5_rk*sulfate_c(2)
            R_sulfate_red = sr_1 + sr_deep
            if (self%sr2_on) then
               share_1 = 0.0_rk
               if (R_sulfate_red > 0.0_rk) share_1 = sr_1/R_sulfate_red
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_sr_share_1,share_1)
            end if
         end if

         ! S0 burial (settling into deeper sediment, irreversible removal)
         ! Elemental sulfur settles/buries into anoxic layers where it may
         ! undergo disproportionation or further reactions
         R_S0_burial = self%K_S0_burial * S0_1

         ! ============================================================
         ! LAYER 2: H2S oxidation by NO3 (chemolithotrophic nitrate reduction)
         ! ============================================================
         ! H2S diffusing from Layer 3 through Layer 2 is oxidized by nitrate.
         ! This is the key mechanism that prevents H2S from reaching Layer 1
         ! (and the pelagic) when a thick suboxic zone exists.
         !
         ! N product is partitioned by f_DNRA between N2 and NH4.
         ! r_NO3 = 2/(5+3*f_DNRA) adjusts for the different electron demands.
         !
         ! The presence of NO3 in Layer 2 indicates H2S cannot coexist.
         !
         ! Convert depth-integrated NO3 to concentration
         ! Layer 2 thickness = D2m - D1m
         NO3_conc_2 = NO3_2 / max(D2m - D1m, 0.0001_rk)

         ! NO3 limitation (Michaelis-Menten)
         f_NO3 = NO3_conc_2 / (NO3_conc_2 + self%K_NO3_half)

         ! H2S oxidation by NO3 in Layer 2
         ! This is a fast reaction when both substrates are present
         R_H2S_NO3_ox = self%K_H2S_NO3_ox * H2S_2 * f_NO3

         ! S0 oxidation to SULFATE by NO3, the second step (see K_S0_NO3_ox)
         R_S0_NO3_ox = self%K_S0_NO3_ox * S0_2 * f_NO3

         ! ============================================================
         ! OXIC BARRIER MECHANISM
         ! ============================================================
         ! When an oxic layer exists (D1m > 0) and O2 is available, the
         ! oxic layer acts as a chemical barrier that oxidizes H2S before
         ! it can escape to the pelagic. This is implemented as an
         ! additional oxidation term for bottom-water H2S.
         !
         ! The barrier factor represents what fraction of H2S would be
         ! oxidized while diffusing through the oxic layer:
         !   f_barrier = 1 - exp(-K_barrier * D1m * f_O2_pel)
         !
         ! When f_barrier ~ 1 (thick oxic layer with high O2), nearly all
         ! H2S entering the bottom water is immediately oxidized.
         ! When f_barrier ~ 0 (no oxic layer or no O2), H2S passes freely.
         !
         ! Physical basis: The oxidation rate of H2S with metal catalysis
         ! (Fe, Mn) is very fast (half-life of minutes to hours). With
         ! K_barrier = 1000 1/m, even a 2mm oxic layer gives:
         !   f_barrier = 1 - exp(-1000 * 0.002 * 1) = 0.86 (86% blocked)
         ! and a 5mm layer gives 99.3% blocking.

         ! Oxygen limitation for barrier (based on bottom water O2)
         f_O2_pel = O2_pel / (O2_pel + self%K_O2_half)

         ! Barrier suppression factor
         ! Use effective D1m with minimum of 1mm (0.001m) to account for:
         ! 1. Diffusive boundary layer at sediment-water interface
         ! 2. The fact that H2S oxidation occurs at the interface even when
         !    sediment oxic layer is thin, as long as bottom water O2 is present
         ! This prevents barrier failure when D1m collapses during anoxic events
         ! but bottom water O2 has recovered.
         f_barrier = 1.0_rk - exp(-self%K_barrier * max(D1m, 0.001_rk) * f_O2_pel)

         ! H2S oxidation rate by barrier (removes H2S from bottom water)
         ! This is proportional to H2S concentration and barrier strength
         ! jsasaki 2026-10-07: unification family D: the barrier is H2S oxidation, same Q10 (fT_hs = 1 unless isw_temp_s = 1)
         R_barrier_ox = self%K_barrier_rate * H2S_pel * f_barrier * h_bottom * fT_hs

         ! ============================================================
         ! FeS PRECIPITATION (IRON SULFIDE BURIAL)
         ! ============================================================
         ! This is the key irreversible sink for H2S that prevents runaway
         ! accumulation. In real sediments, reactive iron (from Fe(III)
         ! reduction in anoxic zones) rapidly precipitates with H2S to form
         ! iron sulfides (FeS, eventually pyrite FeS2).
         !
         ! The reaction: H2S + Fe(II) -> FeS(s) + 2H+
         !
         ! Since we don't explicitly track benthic Fe(II), we use a first-order
         ! parameterization where the rate constant K_FeS represents effective
         ! reactive iron availability times the intrinsic reaction rate.
         !
         ! FeS precipitation in benthic Layer 1 (oxic layer)
         ! Lower rate because Fe is mostly in oxidized form (Fe(III))
         R_FeS_1 = self%K_FeS_ben * 0.1_rk * H2S_1  ! Reduced rate in oxic layer

         ! FeS precipitation in benthic Layer 2 (suboxic layer)
         ! Intermediate rate - some Fe(II) available from reduction
         R_FeS_2 = self%K_FeS_ben * 0.5_rk * H2S_2

         ! FeS precipitation in benthic Layer 3 (anoxic layer)
         ! Higher rate because Fe(II) is abundant from Fe(III) reduction
         R_FeS_3 = self%K_FeS_ben * H2S_3

         ! Total benthic FeS precipitation
         R_FeS_ben = R_FeS_1 + R_FeS_2 + R_FeS_3

         ! FeS precipitation (scavenging) in pelagic bottom water
         ! Removes H2S through reaction with particulate Fe or settling FeS
         R_FeS_pel = self%K_FeS_pel * H2S_pel * h_bottom

         ! jsasaki 2026-12-03: water-column sulfur spends first, then the barrier and G2 use the balance.
         if (self%isw_o2_inventory_limit == 1) then
            water_o2_remaining = huge(1.0_rk)
            if (hd > 0.0_rk) then
               pel_o2_demand = 0.0_rk
               pel_h2s_demand = 0.0_rk
               if (_AVAILABLE_(self%id_pel_o2_demand)) then
                  _GET_(self%id_pel_o2_demand, pel_o2_demand)
               end if
               if (_AVAILABLE_(self%id_pel_h2s_demand)) then
                  _GET_(self%id_pel_h2s_demand, pel_h2s_demand)
               end if
               water_o2_remaining = h_bottom * max(0.0_rk, stock_fraction * O2_pel / hd - pel_o2_demand)
               R_barrier_ox = min(R_barrier_ox, 2.0_rk * water_o2_remaining, &
                    max(0.0_rk, h_bottom * (stock_fraction * H2S_pel / hd - max(0.0_rk,pel_h2s_demand)) - R_FeS_pel))
               water_o2_remaining = water_o2_remaining - 0.5_rk * R_barrier_ox
            end if
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_water_o2_remaining, water_o2_remaining)
         end if

         if (self%isw_fe == 1) then
            R_FeS_1 = 0.0_rk; R_FeS_2 = 0.0_rk; R_FeS_3 = 0.0_rk; R_FeS_ben = 0.0_rk
            ! jsasaki 2026-12-03: in cascade mode these extents have already been partitioned upstream.
            if (self%isw_bed_redox == 1) then
               _GET_HORIZONTAL_(self%id_redox_c_fe(1),xC1)
               _GET_HORIZONTAL_(self%id_redox_c_fe(2),xC3)
               qFe3_s = Fe3_b / (1.0_rk - poro)
               sh_fe = 0.0_rk
               if (xC1 + sulfate_c(1) > 0.0_rk) sh_fe(1) = xC1/(xC1 + sulfate_c(1))
               if (xC3 + sulfate_c(2) > 0.0_rk) sh_fe(2) = xC3/(xC3 + sulfate_c(2))
            else
               ! the Fe(III) branch of the anaerobic carbon flux (sulfate reduction placements: layer-1 share and layer 3)
               Cflux = remin_rate / CMass
               qFe3_s = Fe3_b / (1.0_rk - poro)
               sh_fe = 0.0_rk
               if (self%isw_fe3red == 1) then
                  sh_fe(1) = fe3_share(self%fep, qFe3_s, self%SO4_ref, qO2_l(1), qNO3_l(1))
                  sh_fe(2) = fe3_share(self%fep, qFe3_s, self%SO4_ref, 0.0_rk, 0.0_rk)
               end if
               xC1 = share_1 * Cflux * sh_fe(1)
               xC3 = (1.0_rk - share_1) * Cflux * sh_fe(2)
               if (.not. hl_fe(1) > 0.0_rk) xC1 = 0.0_rk     ! a collapsed layer carries no Fe(III) reduction
               if (.not. hl_fe(3) > 0.0_rk) xC3 = 0.0_rk
            end if
         end if

         ! jsasaki 2026-12-03: negative sulfate uptake; oxidation returns sulfate to the same reservoir.
         ! jsasaki 2026-12-03: astra review t46 #2: legacy mode reports zero sulfate exchange.
         sulfate_exchange = 0.0_rk
         if (self%isw_bed_redox == 1) &
            sulfate_exchange = R_ox_direct + R_S0_ox_1 + R_S0_NO3_ox - R_sulfate_red
         ! Layer 3: H2S production from sulfate reduction, loss from FeS burial.
         ! A p_sr_1 fraction of the production is delivered at the interface
         ! (Layer 1) instead - see the p_sr_1 parameter note (docs/14).
         if (self%isw_h2s_layers == 2) then
            ! fixed grid: sulfate reduction placed by each cell's length in layers 1 and 3; the layers' first-order sink
            ! constants weighted by the cell's fractions (their cell sums are R_H2S_ox_1 + R_FeS_1, R_H2S_NO3_ox + R_FeS_2
            ! and R_FeS_3 above)
            ! jsasaki 2026-10-07: unification family D: H2S oxidation sink constant carries fT_hs
            kl = (/ self%K_H2S_ox * f_O2 * fT_hs + self%K_FeS_ben * 0.1_rk, self%K_H2S_NO3_ox * f_NO3 + self%K_FeS_ben * 0.5_rk, &
                    self%K_FeS_ben /)
            Pl1 = sr_1
            Pl3 = sr_deep
            if (self%h2s_test) then          ! frozen-coefficient operator test: the cell ODE only
               kl = self%t_k
               Pl1 = self%t_P1
               Pl3 = self%t_P3
               tD1 = self%t_D1
               tD2 = self%t_D2
               if (self%t_ramp > 0.0_rk) then
                  _GET_GLOBAL_(self%id_yday_test, yday)
                  call h2s_test_interfaces(self%t_D1, self%t_D1e, self%t_D2, self%t_D2e, self%t_ramp, &
                                           self%t_yday0, yday, tD1, tD2)
               end if
               hl = (/ tD1, tD2 - tD1, Dtot - tD2 /)
               call h2s_coverage(self%z_h2s, tD1, tD2, Dtot, ov)
               do kbox = 1, self%n_h2s
                  fr(:, kbox) = ov(:, kbox) / (self%z_h2s(kbox + 1) - self%z_h2s(kbox))
               end do
            end if
            sumS = 0.0_rk
            Slay = 0.0_rk
            do kbox = 1, self%n_h2s
               Sj = sum(kl * fr(:, kbox)) * max(0.0_rk, mh(kbox))
               sumS = sumS + Sj
               Slay = Slay + kl * fr(:, kbox) * max(0.0_rk, mh(kbox))
               _SET_BOTTOM_ODE_(self%id_h2s(kbox), Pl1 * ov(1, kbox) / hl(1) + Pl3 * ov(3, kbox) / hl(3) - Sj)
            end do
            if (self%isw_ledger == 1) then
               ! the applied terms, summed over each layer's coverage of the cells (docs/127 s13)
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_grid_H2S(1), Pl1 - Slay(1))
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_grid_H2S(2), -Slay(2))
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_grid_H2S(3), Pl3 - Slay(3))
            end if
            _SET_BOTTOM_ODE_(self%id_cumP, Pl1 + Pl3)
            _SET_BOTTOM_ODE_(self%id_cumS, sumS)
            _SET_BOTTOM_ODE_(self%id_guard, real(count(mh < 0.0_rk), rk))
            ! first-order constants and production, for the per-closure steady initialisation (docs/127 s9)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_k_h2s(1), kl(1))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_k_h2s(2), kl(2))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_k_h2s(3), kl(3))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_P_h2s_1, sr_1)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_P_h2s_3, sr_deep)
         else
            _SET_BOTTOM_ODE_(self%id_H2S_3, sr_deep - R_FeS_3)
         end if
         if (self%isw_ledger == 1 .and. self%isw_h2s_layers == 0) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_srfes_H2S_3, sr_deep - R_FeS_3)
         end if

         ! Layer 2: H2S consumption by NO3 oxidation and FeS precipitation
         ! Electron-balanced stoichiometry for H2S-NO3 coupling:
         !   H2S -> S0 + 2e- (2 electrons per H2S)
         !   Denitrification: NO3 + 5e- -> 0.5 N2 (5 e-/mol NO3)
         !   DNRA:            NO3 + 8e- -> NH4     (8 e-/mol NO3)
         !   Mixed: (5+3*f_DNRA) e-/mol NO3 -> r_NO3 = 2/(5+3*f_DNRA)
         r_no3 = 2.0_rk / (5.0_rk + 3.0_rk * self%f_DNRA)

         ! S0 -> SO4 needs 6 e-/mol S against H2S -> S0's 2, so the same
         ! electron balance gives exactly THREE times the nitrate per sulfur:
         !   N2 route:   5 S0 + 6 NO3- + 2 H2O -> 5 SO4^2- + 3 N2 + 4 H+
         !   DNRA route: 4 S0 + 3 NO3- + 7 H2O -> 4 SO4^2- + 3 NH4+ + 2 H+
         r_no3_S0 = 6.0_rk / (5.0_rk + 3.0_rk * self%f_DNRA)

         if (self%isw_h2s_layers == 0) _SET_BOTTOM_ODE_(self%id_H2S_2, -R_H2S_NO3_ox - R_FeS_2)
         _SET_BOTTOM_ODE_(self%id_NO3_2, -r_no3 * R_H2S_NO3_ox &
                                         - r_no3_S0 * R_S0_NO3_ox)
         if (self%isw_ledger == 1) then
            if (self%isw_h2s_layers == 0) &
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_no3fes_H2S_2, -R_H2S_NO3_ox - R_FeS_2)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_thio_NO3_2, -r_no3 * R_H2S_NO3_ox &
                                         - r_no3_S0 * R_S0_NO3_ox)
         end if
         ! S0 produced 1:1 with H2S consumed, and consumed by the second step
         _SET_BOTTOM_ODE_(self%id_S0_2,   R_H2S_NO3_ox - R_S0_NO3_ox)
         if (self%isw_ledger == 1) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_thio_S0_2, R_H2S_NO3_ox - R_S0_NO3_ox)
         end if

         ! Partition N between N2 (denitrification) and NH4 (DNRA)
         _SET_BOTTOM_ODE_(self%id_G4n,  (1.0_rk - self%f_DNRA) &
                                        * (r_no3 * R_H2S_NO3_ox &
                                           + r_no3_S0 * R_S0_NO3_ox))
         _SET_BOTTOM_ODE_(self%id_K4n2, self%f_DNRA &
                                        * (r_no3 * R_H2S_NO3_ox &
                                           + r_no3_S0 * R_S0_NO3_ox))
         if (self%isw_ledger == 1) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_thio_G4n, (1.0_rk - self%f_DNRA) &
                                        * (r_no3 * R_H2S_NO3_ox &
                                           + r_no3_S0 * R_S0_NO3_ox))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_thio_K4n2, self%f_DNRA &
                                        * (r_no3 * R_H2S_NO3_ox &
                                           + r_no3_S0 * R_S0_NO3_ox))
         end if

         ! Alkalinity: denitrification +1 TA/mol NO3, DNRA +2 TA/mol NO3
         ! r_TA = (1+f_DNRA) * r_NO3 = 2*(1+f_DNRA)/(5+3*f_DNRA)
         r_ta = (1.0_rk + self%f_DNRA) * r_no3
         ! The second step ALSO regenerates the SO4^2- that sulfate reduction
         ! removed, which is -2 eq per S and is the whole point of it: at
         ! f_DNRA = 0 the net is -2 + 1.2 = -0.8 eq per S0 (a RETRACTION),
         ! and at f_DNRA = 1 it is -2 + 2 x 0.75 = -0.5.
         r_ta_S0 = -2.0_rk + (1.0_rk + self%f_DNRA) * r_no3_S0
         if (.not.legacy_ersem_compatibility) &
            _SET_BOTTOM_ODE_(self%id_benTA2, r_ta * R_H2S_NO3_ox &
                                             + r_ta_S0 * R_S0_NO3_ox)
         if (self%isw_ledger == 1 .and. .not.legacy_ersem_compatibility) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_thio_benTA2, r_ta * R_H2S_NO3_ox &
                                             + r_ta_S0 * R_S0_NO3_ox)
         end if

         ! Layer 1: H2S delivery from interface sulfate reduction (p_sr_1),
         !          consumption by oxidation and FeS precipitation,
         !          S0 production from H2S oxidation, loss from oxidation and burial
         if (self%isw_h2s_layers == 0) _SET_BOTTOM_ODE_(self%id_H2S_1, sr_1 - R_H2S_ox_1 - R_FeS_1)
         if (self%isw_ledger == 1 .and. self%isw_h2s_layers == 0) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_srox_H2S_1, sr_1 - R_H2S_ox_1 - R_FeS_1)
         end if
         if (self%isw_S0_solid == 1) then
            _SET_BOTTOM_ODE_(self%id_S0s,  R_ox_to_S0 - R_S0_ox_1 - R_S0_burial)
            if (self%isw_ledger == 1) then
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_oxbur_S0s, R_ox_to_S0 - R_S0_ox_1 - R_S0_burial)
            end if
         else
            _SET_BOTTOM_ODE_(self%id_S0_1, R_ox_to_S0 - R_S0_ox_1 - R_S0_burial)
            if (self%isw_ledger == 1) then
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_oxbur_S0_1, R_ox_to_S0 - R_S0_ox_1 - R_S0_burial)
            end if
         end if
         _SET_BOTTOM_ODE_(self%id_G2o,   -0.5_rk * R_ox_to_S0 - 2.0_rk * R_ox_direct - 1.5_rk * R_S0_ox_1)
         if (self%isw_ledger == 1) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_ox1_G2o, -0.5_rk * R_ox_to_S0 - 2.0_rk * R_ox_direct - 1.5_rk * R_S0_ox_1)
         end if

         ! Alkalinity, layer 1: interface sulfate reduction +2 TA per mol H2S;
         ! S0 + 1.5 O2 + H2O -> SO4^2- + 2H+ => -2 TA per mol S0
         if (.not.legacy_ersem_compatibility) &
            _SET_BOTTOM_ODE_(self%id_benTA, 2.0_rk * sr_1 - 2.0_rk * R_S0_ox_1 - 2.0_rk * R_ox_direct)
         if (self%isw_ledger == 1 .and. .not.legacy_ersem_compatibility) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_srox_benTA, 2.0_rk * sr_1 - 2.0_rk * R_S0_ox_1 - 2.0_rk * R_ox_direct)
         end if
         if (self%isw_acid_diag == 1) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_acid_1, 2.0_rk * R_S0_ox_1 + 2.0_rk * R_ox_direct)
         end if

         ! Layer 3: sulfate reduction produces +2 TA per mol H2S
         ! SO4^2- + 2C_org -> H2S + 2HCO3- (net +2 mEq per mol H2S)
         if (.not.legacy_ersem_compatibility) &
            _SET_BOTTOM_ODE_(self%id_benTA3, 2.0_rk * sr_deep)
         if (self%isw_ledger == 1 .and. .not.legacy_ersem_compatibility) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_sr3_benTA3, 2.0_rk * sr_deep)
         end if

         ! Pelagic: H2S removal by oxic barrier oxidation and FeS scavenging
         ! Barrier oxidation produces S0, FeS scavenging is irreversible removal
         ! Note: Using _SET_BOTTOM_EXCHANGE_ applies flux to bottom cell only
         _SET_BOTTOM_EXCHANGE_(self%id_H2S_pel, -R_barrier_ox - R_FeS_pel)
         if (self%isw_ledger == 1) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_barfes_H2S_pel, -R_barrier_ox - R_FeS_pel)
         end if
         if (self%isw_barrier_dest == 1) then
            ! the interface keeps the S0 it makes
            if (self%isw_S0_solid == 1) then
               _SET_BOTTOM_ODE_(self%id_S0s,  R_barrier_ox)
               if (self%isw_ledger == 1) then
                  _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_barrier_S0s, R_barrier_ox)
               end if
            else
               _SET_BOTTOM_ODE_(self%id_S0_1, R_barrier_ox)
               if (self%isw_ledger == 1) then
                  _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_barrier_S0_1, R_barrier_ox)
               end if
            end if
         else
            _SET_BOTTOM_EXCHANGE_(self%id_S0_pel, R_barrier_ox)
            if (self%isw_ledger == 1) then
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_barrier_S0_pel, R_barrier_ox)
            end if
         end if
         _SET_BOTTOM_EXCHANGE_(self%id_O2_pel,  -0.5_rk * R_barrier_ox)
         if (self%isw_ledger == 1) then
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_barrier_O2_pel, -0.5_rk * R_barrier_ox)
         end if

         !---> jsasaki 2026-10-07: unification family D wave 2 part 2 (isw_fe = 1): sources of the iron cycle, from the SAME
         ! stoichiometry matrix as the equivalence test (iron_stoich), added to the legacy terms above. The Fe(III) branch takes
         ! its carbon out of sulfate reduction: H2S -K_H2S_prod per C and the sulfate-reduction alkalinity -2 per S are removed
         ! from the legacy terms, +8 TA per C and Fe3 -> Fe2 added.
         if (self%isw_fe == 1) then
            dH2S = 0.0_rk; dS0 = 0.0_rk; dTA = 0.0_rk; dFe2 = 0.0_rk; dFe3 = 0.0_rk; dFeS = 0.0_rk; dFeS2 = 0.0_rk; dO2 = 0.0_rk
            do ilay_fe = 1, 3
               dO2 = dO2 + sum(sm(sO2, 1:7) * rl(1:7, ilay_fe))
               dH2S(ilay_fe) = sum(sm(sH2S, 1:7) * rl(1:7, ilay_fe))
               dS0(ilay_fe) = sum(sm(sS0, 1:7) * rl(1:7, ilay_fe))
               dTA(ilay_fe) = sum(sm(sTA, 1:7) * rl(1:7, ilay_fe))
               dFe2 = dFe2 + sum(sm(sFe2, 1:7) * rl(1:7, ilay_fe))
               dFe3 = dFe3 + sum(sm(sFe3, 1:7) * rl(1:7, ilay_fe))
               dFeS = dFeS + sum(sm(sFeS, 1:7) * rl(1:7, ilay_fe))
               dFeS2 = dFeS2 + sum(sm(sFeS2, 1:7) * rl(1:7, ilay_fe))
            end do
            ! jsasaki 2026-12-03: the explicit sulfate extent already excludes carbon respired on Fe(III).
            if (self%isw_bed_redox == 1) then
               dTA(1) = dTA(1) + sm(sTA,jFE3RED)*xC1
               dTA(3) = dTA(3) + sm(sTA,jFE3RED)*xC3
               sulfate_exchange = sulfate_exchange + sum(rl(jFESOX,:)) + 2.0_rk*sum(rl(jPYOX,:))
            else
               dH2S(1) = dH2S(1) - self%K_H2S_prod*xC1
               dH2S(3) = dH2S(3) - self%K_H2S_prod*xC3
               dTA(1) = dTA(1) + (sm(sTA,jFE3RED) - 2.0_rk*self%K_H2S_prod)*xC1
               dTA(3) = dTA(3) + (sm(sTA,jFE3RED) - 2.0_rk*self%K_H2S_prod)*xC3
               R_sulfate_red = R_sulfate_red - self%K_H2S_prod*(xC1 + xC3)
            end if
            dFe3 = dFe3 + sm(sFe3, jFE3RED) * (xC1 + xC3)
            dFe2 = dFe2 + sm(sFe2, jFE3RED) * (xC1 + xC3)
            _SET_BOTTOM_ODE_(self%id_Fe2, dFe2)
            _SET_BOTTOM_ODE_(self%id_Fe3, dFe3)
            _SET_BOTTOM_ODE_(self%id_FeS, dFeS)
            _SET_BOTTOM_ODE_(self%id_FeS2, dFeS2)
            _SET_BOTTOM_ODE_(self%id_G2o, dO2)
            _SET_BOTTOM_ODE_(self%id_H2S_1, dH2S(1))
            _SET_BOTTOM_ODE_(self%id_H2S_2, dH2S(2))
            _SET_BOTTOM_ODE_(self%id_H2S_3, dH2S(3))
            if (self%isw_S0_solid == 1) then
               _SET_BOTTOM_ODE_(self%id_S0s, dS0(1))
            else
               _SET_BOTTOM_ODE_(self%id_S0_1, dS0(1))
            end if
            _SET_BOTTOM_ODE_(self%id_S0f(2), dS0(2))
            _SET_BOTTOM_ODE_(self%id_S0f(3), dS0(3))
            if (.not.legacy_ersem_compatibility) then
               _SET_BOTTOM_ODE_(self%id_benTA, dTA(1))
               _SET_BOTTOM_ODE_(self%id_benTA2, dTA(2))
               _SET_BOTTOM_ODE_(self%id_benTA3, dTA(3))
            end if
            !---> jsasaki 2026-10-17: carbonate Step 2 CARB_METER: the iron block's terms as applied
            if (self%isw_ledger == 1) then
               if (.not.legacy_ersem_compatibility) then
                  _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_fe_benTA(1), dTA(1))
                  _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_fe_benTA(2), dTA(2))
                  _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_fe_benTA(3), dTA(3))
               else
                  _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_fe_benTA(1), 0.0_rk)
                  _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_fe_benTA(2), 0.0_rk)
                  _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_fe_benTA(3), 0.0_rk)
               end if
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_fe_H2S(1), dH2S(1))
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_fe_H2S(2), dH2S(2))
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_fe_H2S(3), dH2S(3))
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_ledger_fe_G2o, dO2)
            end if
            !<--- jsasaki 2026-10-17
            do ilay_fe = 1, 7
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_Rfe(ilay_fe), sum(rl(ilay_fe, :)))
            end do
            ! the source terms of this block exactly as applied (review round 1 #6), for the independent check
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_app(1), dO2)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_app(2), dH2S(1))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_app(3), dH2S(2))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_app(4), dH2S(3))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_app(5), dS0(1))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_app(6), dS0(2))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_app(7), dS0(3))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_app(8), dTA(1))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_app(9), dTA(2))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_app(10), dTA(3))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_Rdirect, R_ox_direct)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_Rfe(jFE3RED), xC1 + xC3)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_Fe_total, max(0.0_rk, Fe2_t) + max(0.0_rk, Fe3_t) + max(0.0_rk, FeS_t) + max(0.0_rk, FeS2_t))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_S_in_Fe, max(0.0_rk, FeS_t) + 2.0_rk * max(0.0_rk, FeS2_t))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_qO2_1, qO2_l(1))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_qNO3_1, qNO3_l(1))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_qNO3_2, qNO3_l(2))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_share(1), sh_fe(1))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_share(2), sh_fe(2))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_qH2S(1), qH2S_l(1))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_qH2S(2), qH2S_l(2))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_qH2S(3), qH2S_l(3))
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_qFe3, qFe3_s)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_S0(1), S0_1)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_S0(2), S0_2f)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_S0(3), S0_3)
            _SET_HORIZONTAL_DIAGNOSTIC_(self%id_fe_qFe2, Fe2_b / fe2_capacity(self%fep, poro))
         end if
         !<--- jsasaki 2026-10-07

         if (self%isw_bed_redox == 1) then
            if (_AVAILABLE_(self%id_SO4a_pel)) _SET_BOTTOM_EXCHANGE_(self%id_SO4a_pel,sulfate_exchange)
         end if
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_SO4_exchange,sulfate_exchange)

         ! Set diagnostics
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_R_sulfate_red, R_sulfate_red)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_R_H2S_ox_ben, R_H2S_ox_1)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_R_H2S_NO3_ox, R_H2S_NO3_ox)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_R_S0_NO3_ox, R_S0_NO3_ox)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_R_S0_ox_ben, R_S0_ox_1)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_R_S0_burial, R_S0_burial)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_R_barrier_ox, R_barrier_ox)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_R_FeS_ben, R_FeS_ben)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_R_FeS_pel, R_FeS_pel)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_f_barrier, f_barrier)

         !---> jsasaki 2026-10-18: Step 4c B: isw_alloc = 1 moves the deep share of the sulfate reduction (H2S, +2 TA per S) and of
         ! the Fe(III)-reduction branch (its TA, minus the H2S it displaces) from layer 3 to layer 2 (the same expressions the legacy
         ! code wrote to layer 3; R_sulfate_red recomputed from remin_rate because the diagnostic above is the net value)
         if (self%isw_alloc == 1) then
            x_alloc = (1.0_rk - share_1) * self%K_H2S_prod * remin_rate / CMass
            if (self%isw_bed_redox == 1) x_alloc = sr_deep
            _SET_BOTTOM_ODE_(self%id_H2S_3, -x_alloc)
            _SET_BOTTOM_ODE_(self%id_H2S_2, x_alloc)
            _SET_BOTTOM_ODE_(self%id_benTA3, -2.0_rk * x_alloc)
            _SET_BOTTOM_ODE_(self%id_benTA2, 2.0_rk * x_alloc)
            if (self%isw_fe == 1 .and. self%isw_bed_redox == 1) then
               _SET_BOTTOM_ODE_(self%id_benTA3,-sm(sTA,jFE3RED)*xC3)
               _SET_BOTTOM_ODE_(self%id_benTA2, sm(sTA,jFE3RED)*xC3)
            else if (self%isw_fe == 1) then
               _SET_BOTTOM_ODE_(self%id_H2S_3, self%K_H2S_prod * xC3)
               _SET_BOTTOM_ODE_(self%id_H2S_2, -self%K_H2S_prod * xC3)
               _SET_BOTTOM_ODE_(self%id_benTA3, -(sm(sTA, jFE3RED) - 2.0_rk * self%K_H2S_prod) * xC3)
               _SET_BOTTOM_ODE_(self%id_benTA2, (sm(sTA, jFE3RED) - 2.0_rk * self%K_H2S_prod) * xC3)
            end if
         end if
         !<--- jsasaki 2026-10-18

      end block cell
      _HORIZONTAL_LOOP_END_

   end subroutine evaluate_bottom

   ! jsasaki 2026-12-03: MUSE anaerobic weights, normalized only when their sum exceeds one.
   subroutine redox_weights_do_bottom(self, _ARGUMENTS_DO_BOTTOM_)
      class(type_om_redox_weights), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_
      real(rk) :: d1, d2, depth, poro, o2, no3, fe3, so4, salt, anomaly
      real(rk) :: interfaces(3), h(2), qO2(2), inO2, inNO3, inFe, fSO4, fFeS, fe_share, weight(3)
      integer :: layer, acceptor

      _HORIZONTAL_LOOP_BEGIN_
         _GET_HORIZONTAL_(self%id_D1m,d1)
         _GET_HORIZONTAL_(self%id_D2m,d2)
         _GET_HORIZONTAL_(self%id_Dtot,depth)
         _GET_HORIZONTAL_(self%id_poro,poro)
         _GET_HORIZONTAL_(self%id_o2,o2)
         ! jsasaki 2026-12-03: astra review t46 #1: use effective depths for the concentration denominators.
         interfaces = ordered_sediment_interfaces(d1,d2,depth)
         h = max([interfaces(1),interfaces(2)-interfaces(1)],0.0001_rk)
         qO2 = [max(o2,0.0_rk)/(poro*h(1)),0.0_rk]
         fe3 = 0.0_rk
         if (self%fe_reduction) then
            _GET_HORIZONTAL_(self%id_fe3,fe3)
            fe3 = max(fe3,0.0_rk)/((1.0_rk-poro)*depth)
         end if
         so4 = self%SO4_ref
         if (_AVAILABLE_(self%id_SO4a)) then
            _GET_(self%id_SO4a,anomaly)
            _GET_(self%id_salt,salt)
            so4 = max(0.0_rk,28240.0_rk*salt/35.0_rk*1.025_rk + anomaly)
         end if
         fSO4 = so4/(self%fep%K_SO4 + so4)
         inFe = self%fep%Kin_Fe3/(self%fep%Kin_Fe3 + fe3)
         do layer = 1, 2
            _GET_HORIZONTAL_(self%id_no3(layer),no3)
            no3 = max(no3,0.0_rk)/(poro*h(layer))
            inO2 = self%fep%Kin_O2/(self%fep%Kin_O2 + qO2(layer))
            inNO3 = self%fep%Kin_NO3/(self%fep%Kin_NO3 + no3)
            weight(redox_no3) = no3/(self%K_NO3 + no3)*inO2
            ! Use the shared MUSE Fe:sulfate partition on their combined available weight.
            fFeS = (fe3/(self%fep%K_Fe3 + fe3) + fSO4*inFe)*inO2*inNO3
            fe_share = fe3_share(self%fep,fe3,so4,qO2(layer),no3)
            weight(redox_fe) = fFeS*fe_share
            weight(redox_so4) = fFeS*(1.0_rk - fe_share)
            weight = weight/max(1.0_rk,sum(weight))
            do acceptor = 1, 3
               _SET_HORIZONTAL_DIAGNOSTIC_(self%id_weight(acceptor,layer),weight(acceptor))
            end do
         end do
      _HORIZONTAL_LOOP_END_
   end subroutine redox_weights_do_bottom

   subroutine register_h2s_grid(self)
      class(type_ersem_benthic_sulfur_cycle), intent(inout), target :: self
      class(type_h2s_bed_summary),   pointer :: summ
      class(type_h2s_bed_transport), pointer :: tran
      integer :: ilay, k, n
      character(len=16) :: nm
      real(rk) :: h_supply, top, cap, growth
      real(rk), allocatable :: ovp(:, :)

      call self%get_parameter(top, 'h2s_grid_top', 'm', 'fixed grid: width of the top cell', default=1.0e-3_rk, &
           minimum=1.0e-5_rk)
      call self%get_parameter(cap, 'h2s_grid_cap', 'm', 'fixed grid: largest cell width', default=5.0e-3_rk, &
           minimum=1.0e-5_rk)
      call self%get_parameter(growth, 'h2s_grid_growth', '-', 'fixed grid: width ratio of successive cells up to the cap', &
           default=1.25_rk, minimum=1.0_rk)
      call self%get_parameter(self%dtot_h2s, 'h2s_grid_dtot', 'm', &
           'fixed grid: sediment column depth (must equal the column''s depth_of_sediment_column)', default=0.0_rk)
      call self%get_parameter(self%minD_h2s, 'minD_h2s', 'm', &
           'fixed grid: smallest admissible ERSEM layer thickness (fatal below; > 0)', default=1.0e-4_rk, minimum=0.0_rk)
      if (.not. (self%minD_h2s > 0.0_rk)) call self%fatal_error('register_h2s_grid', 'minD_h2s must be > 0')
      call self%get_parameter(h_supply, 'h_supply_h2s', 'mmol S/m^3', &
           'uptake limiter c_pel/(c_pel + h) on water-to-bed sulfide exchange (0: off)', default=0.0_rk, minimum=0.0_rk)
      if (.not. (self%dtot_h2s > 0.0_rk)) call self%fatal_error('register_h2s_grid', 'h2s_grid_dtot must be set (> 0)')
      if (cap < top) call self%fatal_error('register_h2s_grid', 'h2s_grid_cap must be >= h2s_grid_top')
      call h2s_mesh(top, cap, growth, self%dtot_h2s, self%z_h2s)
      n = size(self%z_h2s) - 1
      self%n_h2s = n
      allocate(self%id_h2s(n))
      do k = 1, n
         write(nm, '(a,i0)') 'h2s_c', k
         call self%register_state_variable(self%id_h2s(k), trim(nm), 'mmol S/m^2', &
              'bed sulfide, fixed-grid cell (pore water)', 0.0_rk, minimum=0.0_rk)
      end do
      do ilay = 1, 3
         write(nm, '(a,i1)') 'k_h2s_', ilay
         call self%register_diagnostic_variable(self%id_k_h2s(ilay), trim(nm), '1/d', &
              'first-order sulfide sink constant of the ERSEM layer', domain=domain_bottom, source=source_do_bottom)
      end do
      call self%register_diagnostic_variable(self%id_P_h2s_1, 'P_h2s_1', 'mmol S/m^2/d', &
           'sulfate reduction placed in layer 1', domain=domain_bottom, source=source_do_bottom)
      call self%register_diagnostic_variable(self%id_P_h2s_3, 'P_h2s_3', 'mmol S/m^2/d', &
           'sulfate reduction placed in layer 3', domain=domain_bottom, source=source_do_bottom)
      ! accepted-step counters: integrated by the driver with the same stages as the cells, restored with them on a
      ! rejected attempt, so the cell balance and any guard activation are exact records (docs/127 s10, round 41)
      call self%register_state_variable(self%id_cumP, 'h2s_cum_P', 'mmol S/m^2', &
           'fixed grid: cumulative sulfate reduction placed in the cells', 0.0_rk)
      call self%register_state_variable(self%id_cumS, 'h2s_cum_S', 'mmol S/m^2', &
           'fixed grid: cumulative first-order removal from the cells', 0.0_rk)
      call self%register_state_variable(self%id_cumJ, 'h2s_cum_J', 'mmol S/m^2', &
           'fixed grid: cumulative bed-to-water sulfide exchange applied (set by the transport child)', 0.0_rk)
      call self%register_state_variable(self%id_guard, 'h2s_guard', 'd', &
           'fixed grid: cell-days with a negative cell (or negative water sulfide) at a stage evaluation; 0 = the &
           &max(0, .) guards never acted', 0.0_rk)
      ! frozen-coefficient operator test (default off): the cell ODE uses these constants instead of the model's
      call self%get_parameter(self%h2s_test, 'h2s_test', '', 'fixed grid: frozen-coefficient operator test', default=.false.)
      if (self%h2s_test) then
         call self%get_parameter(self%t_D1, 'h2s_test_D1', 'm', 'test: depth of interface 1')
         call self%get_parameter(self%t_D2, 'h2s_test_D2', 'm', 'test: depth of interface 2')
         call self%get_parameter(self%t_k(1), 'h2s_test_k1', '1/d', 'test: sink constant, layer 1')
         call self%get_parameter(self%t_k(2), 'h2s_test_k2', '1/d', 'test: sink constant, layer 2')
         call self%get_parameter(self%t_k(3), 'h2s_test_k3', '1/d', 'test: sink constant, layer 3')
         call self%get_parameter(self%t_P1, 'h2s_test_P1', 'mmol S/m^2/d', 'test: production in layer 1')
         call self%get_parameter(self%t_P3, 'h2s_test_P3', 'mmol S/m^2/d', 'test: production in layer 3')
         ! PRESCRIBED INTERFACE MOTION (round 42 item a3). The fixed grid has no swept-mass transfer: its only
         ! response to a moving interface is the coverage recomputation, and a static test cannot show that it
         ! happens. D1 and D2 ramp linearly from their static values to the *_end values over h2s_test_ramp_d days
         ! from h2s_test_t0_yday, then hold. ramp <= 0 (the default) is the static test, unchanged.
         call self%get_parameter(self%t_D1e, 'h2s_test_D1_end', 'm', 'test: depth of interface 1 after the ramp', &
              default=self%t_D1)
         call self%get_parameter(self%t_D2e, 'h2s_test_D2_end', 'm', 'test: depth of interface 2 after the ramp', &
              default=self%t_D2)
         call self%get_parameter(self%t_ramp, 'h2s_test_ramp_d', 'd', &
              'test: duration of the prescribed interface ramp (0: static)', default=0.0_rk, minimum=0.0_rk)
         call self%get_parameter(self%t_yday0, 'h2s_test_t0_yday', 'd', &
              'test: day of year at which the ramp starts', default=0.0_rk)
         if (self%t_ramp > 0.0_rk) call self%register_global_dependency(self%id_yday_test, &
              standard_variables%number_of_days_since_start_of_the_year)
         ! The COMPILED grid, written once. Round 42 item a3: the operator test compared trajectories but never
         ! the edges and coverage the model actually uses -- only the mirror's own recomputation of the same rule.
         ! Test runs only, so it adds nothing to a production log.
         allocate(ovp(3, self%n_h2s))
         write (*, '(a,i0)') 'h2s_grid_cells ', self%n_h2s
         do k = 1, self%n_h2s + 1
            write (*, '(a,i0,1x,es24.17)') 'h2s_grid_edge ', k, self%z_h2s(k)
         end do
         call h2s_coverage(self%z_h2s, self%t_D1, self%t_D2, self%dtot_h2s, ovp)
         do k = 1, self%n_h2s
            write (*, '(a,i0,3(1x,es24.17))') 'h2s_grid_cov0 ', k, ovp(1, k), ovp(2, k), ovp(3, k)
         end do
         if (self%t_ramp > 0.0_rk) then
            call h2s_coverage(self%z_h2s, self%t_D1e, self%t_D2e, self%dtot_h2s, ovp)
            do k = 1, self%n_h2s
               write (*, '(a,i0,3(1x,es24.17))') 'h2s_grid_cov1 ', k, ovp(1, k), ovp(2, k), ovp(3, k)
            end do
         end if
         deallocate(ovp)
      end if

      allocate(summ)
      summ%dt = 86400._rk
      summ%n = n
      summ%z = self%z_h2s
      call self%add_child(summ, 'h2s_summary', configunit=-1)
      allocate(summ%id_m(n))
      do k = 1, n
         write(nm, '(a,i0)') 'm', k
         call summ%register_state_dependency(summ%id_m(k), trim(nm), 'mmol S/m^2', 'bed sulfide cell')
      end do
      call summ%register_dependency(summ%id_D1m, depth_of_bottom_interface_of_layer_1)
      call summ%register_dependency(summ%id_D2m, depth_of_bottom_interface_of_layer_2)
      call summ%register_dependency(summ%id_Dtot, depth_of_sediment_column)
      call summ%register_diagnostic_variable(summ%id_total, 'total', 'mmol S/m^2', 'bed sulfide, total', &
           domain=domain_bottom, source=source_do_bottom)
      do ilay = 1, 3
         write(nm, '(a,i1)') 'layer', ilay
         call summ%register_diagnostic_variable(summ%id_layer(ilay), trim(nm), 'mmol S/m^2', 'bed sulfide, ERSEM layer', &
              domain=domain_bottom, source=source_do_bottom)
      end do

      allocate(tran)
      tran%dt = 86400._rk
      tran%n = n
      tran%z = self%z_h2s
      tran%h_supply = h_supply
      ! jsasaki 2026-10-07: unification family C wave 2 (plan 2a item 6): R_H2S/R_O2 = (D_O2/D_H2S)^(2/3); 1 = one resistance for all solutes (main)
      call self%get_parameter(tran%cmix_scale, 'cmix_scale_h2s', '-', 'sulfide interface resistance relative to the O2 value (R_i/R_O2); 1: shares EDZ_mix', default=1.0_rk, minimum=0.0_rk)
      if (.not.(tran%cmix_scale >= 0.0_rk .and. tran%cmix_scale < huge(1.0_rk))) call self%fatal_error('initialize', 'cmix_scale_h2s must be finite and non-negative')
      tran%minD = self%minD_h2s
      tran%dtot = self%dtot_h2s
      tran%test = self%h2s_test
      if (self%h2s_test) then
         tran%t_D1 = self%t_D1
         tran%t_D2 = self%t_D2
         tran%t_D1e = self%t_D1e
         tran%t_D2e = self%t_D2e
         tran%t_ramp = self%t_ramp
         tran%t_yday0 = self%t_yday0
         if (tran%t_ramp > 0.0_rk) call tran%register_global_dependency(tran%id_yday, &
              standard_variables%number_of_days_since_start_of_the_year)
         call self%get_parameter(tran%t_diff(1), 'h2s_test_diff1', 'm^2/d', 'test: diffusivity, layer 1')
         call self%get_parameter(tran%t_diff(2), 'h2s_test_diff2', 'm^2/d', 'test: diffusivity, layer 2')
         call self%get_parameter(tran%t_diff(3), 'h2s_test_diff3', 'm^2/d', 'test: diffusivity, layer 3')
         call self%get_parameter(tran%t_cpel, 'h2s_test_cpel', 'mmol S/m^3', 'test: water sulfide seen by the exchange')
      end if
      call self%add_child(tran, 'h2s_transport', configunit=-1)
      allocate(tran%id_m(n))
      do k = 1, n
         write(nm, '(a,i0)') 'm', k
         call tran%register_state_dependency(tran%id_m(k), trim(nm), 'mmol S/m^2', 'bed sulfide cell')
      end do
      call tran%register_state_dependency(tran%id_H2S_pel, 'H2S_pel', 'mmol S/m^3', 'pelagic hydrogen sulfide')
      call tran%register_dependency(tran%id_D1m, depth_of_bottom_interface_of_layer_1)
      call tran%register_dependency(tran%id_D2m, depth_of_bottom_interface_of_layer_2)
      call tran%register_dependency(tran%id_Dtot, depth_of_sediment_column)
      call tran%register_dependency(tran%id_poro, sediment_porosity)
      call tran%register_dependency(tran%id_cmix, pelagic_benthic_transfer_constant)
      call tran%register_dependency(tran%id_diff(1), diffusivity_in_sediment_layer_1)
      call tran%register_dependency(tran%id_diff(2), diffusivity_in_sediment_layer_2)
      call tran%register_dependency(tran%id_diff(3), diffusivity_in_sediment_layer_3)
      call tran%register_diagnostic_variable(tran%id_J_req, 'J_requested', 'mmol S/m^2/d', &
           'bed-to-water sulfide exchange before the uptake limiter', domain=domain_bottom, source=source_do_bottom)
      call tran%register_diagnostic_variable(tran%id_J_app, 'J_applied', 'mmol S/m^2/d', &
           'bed-to-water sulfide exchange applied', domain=domain_bottom, source=source_do_bottom)
      call tran%register_state_dependency(tran%id_cumJ, 'cum_J', 'mmol S/m^2', 'cumulative exchange counter')
      call tran%register_state_dependency(tran%id_guard, 'guard', 'd', 'guard counter')
      do k = 1, n
         write(nm, '(a,i0)') 'h2s_c', k
         call summ%request_coupling(summ%id_m(k), '../'//trim(nm))
         call tran%request_coupling(tran%id_m(k), '../'//trim(nm))
      end do
      call tran%request_coupling(tran%id_H2S_pel, '../H2S_pel')
      call tran%request_coupling(tran%id_cumJ, '../h2s_cum_J')
      call tran%request_coupling(tran%id_guard, '../h2s_guard')
   end subroutine register_h2s_grid

   subroutine h2s_mesh(top, cap, growth, dtot, z)
      ! the frozen mesh rule of tools/sr3_grid_reference.py mesh(): widths top, top*growth, ... while below the cap
      ! and inside the column, then the remaining depth in equal cells no wider than the cap
      real(rk), intent(in) :: top, cap, growth, dtot
      real(rk), allocatable, intent(out) :: z(:)
      real(rk) :: w, e, step
      integer :: ng, nr, i
      ng = 0
      w = top
      e = 0.0_rk
      do while (w < cap .and. e + w < dtot)
         e = e + w
         w = w * growth
         ng = ng + 1
      end do
      nr = ceiling((dtot - e) / cap - 1.0e-12_rk)
      allocate(z(ng + nr + 1))
      z(1) = 0.0_rk
      w = top
      do i = 1, ng
         z(i + 1) = z(i) + w
         w = w * growth
      end do
      step = (dtot - z(ng + 1)) / nr
      do i = 1, nr - 1
         z(ng + 1 + i) = z(ng + 1) + i * step
      end do
      z(ng + nr + 1) = dtot
   end subroutine h2s_mesh

   pure real(rk) function h2s_overlap(a, b, lo, hi)
      real(rk), intent(in) :: a, b, lo, hi
      h2s_overlap = max(0.0_rk, min(b, hi) - max(a, lo))
   end function h2s_overlap

   pure subroutine h2s_test_interfaces(D1_0, D1_1, D2_0, D2_1, ramp, yday0, yday, D1, D2)
      ! The prescribed interface positions of the operator test: linear from (D1_0, D2_0) to (D1_1, D2_1) over
      ! `ramp` days from `yday0`, held afterwards. ramp <= 0 keeps the static positions (docs/127 s13).
      real(rk), intent(in)  :: D1_0, D1_1, D2_0, D2_1, ramp, yday0, yday
      real(rk), intent(out) :: D1, D2
      real(rk) :: f
      if (ramp <= 0.0_rk) then
         D1 = D1_0
         D2 = D2_0
         return
      end if
      f = min(1.0_rk, max(0.0_rk, (yday - yday0) / ramp))
      D1 = D1_0 + f * (D1_1 - D1_0)
      D2 = D2_0 + f * (D2_1 - D2_0)
   end subroutine h2s_test_interfaces


   pure subroutine h2s_coverage(z, D1m, D2m, Dtot, ov)
      ! ov(l, j): length of cell j inside ERSEM layer l
      real(rk), intent(in) :: z(:), D1m, D2m, Dtot
      real(rk), intent(out) :: ov(:, :)
      real(rk) :: cuts(4)
      integer :: j, l
      cuts = (/ 0.0_rk, D1m, D2m, Dtot /)
      do j = 1, size(z) - 1
         do l = 1, 3
            ov(l, j) = h2s_overlap(z(j), z(j + 1), cuts(l), cuts(l + 1))
         end do
      end do
   end subroutine h2s_coverage

   subroutine h2s_check_geometry(model, D1m, D2m, Dtot, minD, dtot_grid)
      ! fail fast (docs/127 s8 item 6, s9): ordered interfaces, every ERSEM layer at least minD thick, and the grid
      ! built for this column depth
      class(type_base_model), intent(in) :: model
      real(rk), intent(in) :: D1m, D2m, Dtot, minD, dtot_grid
      if (abs(Dtot - dtot_grid) > 1.0e-9_rk * dtot_grid) &
         call model%fatal_error('h2s_check_geometry', 'fixed grid: h2s_grid_dtot differs from depth_of_sediment_column')
      if (.not. (D1m >= minD .and. D2m - D1m >= minD .and. Dtot - D2m >= minD)) &
         call model%fatal_error('h2s_check_geometry', 'fixed grid: an ERSEM layer is thinner than minD_h2s or unordered')
   end subroutine h2s_check_geometry

   subroutine summary_do_bottom(self, _ARGUMENTS_DO_BOTTOM_)
      class(type_h2s_bed_summary), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_
      integer :: k
      real(rk) :: m, tot, lay(3), D1m, D2m, Dtot, ov(3, self%n)

      _HORIZONTAL_LOOP_BEGIN_
         _GET_HORIZONTAL_(self%id_D1m, D1m)
         _GET_HORIZONTAL_(self%id_D2m, D2m)
         _GET_HORIZONTAL_(self%id_Dtot, Dtot)
         call h2s_coverage(self%z, D1m, D2m, Dtot, ov)
         tot = 0.0_rk
         lay = 0.0_rk
         do k = 1, self%n
            _GET_HORIZONTAL_(self%id_m(k), m)
            lay = lay + ov(:, k) / (self%z(k + 1) - self%z(k)) * m
            tot = tot + m
         end do
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_total, tot)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_layer(1), lay(1))
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_layer(2), lay(2))
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_layer(3), lay(3))
      _HORIZONTAL_LOOP_END_
   end subroutine summary_do_bottom

   subroutine transport_do_bottom(self, _ARGUMENTS_DO_BOTTOM_)
      class(type_h2s_bed_transport), intent(in) :: self
      _DECLARE_ARGUMENTS_DO_BOTTOM_
      integer :: k, l
      real(rk) :: D1m, D2m, Dtot, poro, cmix, H2S_pel, diff(3), cuts(4), yday
      real(rk) :: m(self%n), c(self%n), r(self%n), zc(self%n)
      real(rk) :: F, J, Jreq, cp, Rc, Rs
      integer  :: nneg

      _HORIZONTAL_LOOP_BEGIN_
         _GET_HORIZONTAL_(self%id_D1m, D1m)
         _GET_HORIZONTAL_(self%id_D2m, D2m)
         _GET_HORIZONTAL_(self%id_Dtot, Dtot)
         _GET_HORIZONTAL_(self%id_poro, poro)
         _GET_HORIZONTAL_(self%id_cmix, cmix)
         _GET_HORIZONTAL_(self%id_diff(1), diff(1))
         _GET_HORIZONTAL_(self%id_diff(2), diff(2))
         _GET_HORIZONTAL_(self%id_diff(3), diff(3))
         _GET_(self%id_H2S_pel, H2S_pel)
         nneg = 0
         if (H2S_pel < 0.0_rk) nneg = 1
         if (self%test) then                 ! frozen-coefficient operator test
            D1m = self%t_D1
            D2m = self%t_D2
            if (self%t_ramp > 0.0_rk) then
               _GET_GLOBAL_(self%id_yday, yday)
               call h2s_test_interfaces(self%t_D1, self%t_D1e, self%t_D2, self%t_D2e, self%t_ramp, &
                                        self%t_yday0, yday, D1m, D2m)
            end if
            diff = self%t_diff
            H2S_pel = self%t_cpel
         end if
         call h2s_check_geometry(self, D1m, D2m, Dtot, self%minD, self%dtot)
         if (.not. (poro > 0.0_rk .and. minval(diff) > 0.0_rk .and. cmix >= 0.0_rk)) &
            call self%fatal_error('transport_do_bottom', 'fixed grid: porosity, diffusivities or cmix invalid')
         cuts = (/ 0.0_rk, D1m, D2m, Dtot /)
         do k = 1, self%n
            _GET_HORIZONTAL_(self%id_m(k), m(k))
            if (m(k) < 0.0_rk) nneg = nneg + 1
            c(k) = max(0.0_rk, m(k)) / (poro * (self%z(k + 1) - self%z(k)))
            zc(k) = 0.5_rk * (self%z(k) + self%z(k + 1))
         end do
         r = 0.0_rk
         do k = 1, self%n - 1
            Rc = 0.0_rk             ! resistance between the two centres, int dz/diff over the layers it crosses
            do l = 1, 3
               Rc = Rc + h2s_overlap(zc(k), zc(k + 1), cuts(l), cuts(l + 1)) / diff(l)
            end do
            F = (c(k + 1) - c(k)) / Rc                    ! upward flux from cell k+1 into cell k
            r(k) = r(k) + F
            r(k + 1) = r(k + 1) - F
         end do
         Rs = cmix*self%cmix_scale   ! jsasaki 2026-10-07: unification family C wave 2: per-solute interface resistance (1.0: unchanged)
         do l = 1, 3
            Rs = Rs + h2s_overlap(0.0_rk, zc(1), cuts(l), cuts(l + 1)) / diff(l)
         end do
         cp = max(0.0_rk, H2S_pel)
         Jreq = (c(1) - cp) / Rs
         J = Jreq
         if (J < 0.0_rk .and. self%h_supply > 0.0_rk) J = J * cp / (cp + self%h_supply)
         r(1) = r(1) - J
         do k = 1, self%n
            _SET_BOTTOM_ODE_(self%id_m(k), r(k))
         end do
         ! in the frozen-coefficient test the water sulfide is prescribed, so the exchange is NOT applied to the
         ! pelagic pool (it would drain a pool that does not hold what the test assumes); the cells still lose it
         if (.not. self%test) then
            _SET_BOTTOM_EXCHANGE_(self%id_H2S_pel, J)
         end if
         _SET_BOTTOM_ODE_(self%id_cumJ, J)
         _SET_BOTTOM_ODE_(self%id_guard, real(nneg, rk))
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_J_req, Jreq)
         _SET_HORIZONTAL_DIAGNOSTIC_(self%id_J_app, J)
      _HORIZONTAL_LOOP_END_
   end subroutine transport_do_bottom

end module ersem_benthic_sulfur_cycle
