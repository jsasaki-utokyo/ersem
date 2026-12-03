# Benthic oxygen limitation and the bed redox cascade (2026-12-03, living record)

Status: part 1 (oxygen limitation) committed `6c0acc6`, ON by default. Part 2 (redox cascade O2 -> NO3 -> Fe(III) ->
SO4) in preparation (TB-FVCOM box-ersem T46); this file is updated when it lands. Entry point:
`doc/MODIFICATION_HISTORY.md`.

## Why

ERSEM's steady-state benthos has oxygen sinks that stay finite when oxygen is zero. With ERSEM's own benthos the
Tokyo Bay box model (January-May 2023, 20 boxes x 30 layers) clipped negative oxygen 273,766 times and created
1.6e12 mmol O2 in the bed (`G2`) and 1.1e11 mmol in the water (boxes 1-12, bottom cells), about 15 % of the reference
O2 sources; bottom DO in April-May was 2.0-2.5 mg/L below observations. The defect analysis (every sink, its source
line, and why no positivity-preserving time scheme can fix it) is TB-FVCOM `box-ersem/docs/o2_negativity.md`; the T41
evidence is `box-ersem/docs/ersem_benthic_screen_t41.md` and `scratch/runs/t41/score/2023/`.

The owner decided (2026-12-03) that the fix is a model correction, not an option: it is ON by default and the legacy
behaviour is kept only behind explicit keys.

## Part 1: oxygen limitation of the O2 sinks (commit 6c0acc6)

| module | keys (default) | law | where the unmet demand goes |
|---|---|---|---|
| `benthic_nitrogen_cycle` | `isw_bed_o2lim` (1), `o2_bed_half` (1.0 mmol O2/m3), coupling `o2_bed` (bed layer-1 O2, e.g. `G2/o`) | nitrification x O2/(o2_bed_half + O2) on the bed layer-1 concentration | the NH4 not nitrified stays NH4 |
| `benthic_bacteria` (H1 aerobic) | same | respiration x the same factor | the carbon not respired stays in the organic pools (no DIC, no O2 debt); part 2 routes it to the other acceptors |
| `benthic_fauna` (Y2-Y4) | same | respiration x the same factor | not respired |
| `benthic_column_dissolved_matter` (`G2`) | `isw_o2_supply` (1), `o2_supply_half` (1.0) | the water-side O2 draw vanishes smoothly as bottom-water O2 -> 0; water and bed receive equal and opposite transfers | demand not met by the supply is not drawn |
| `primary_producer`, `microzooplankton`, `mesozooplankton` | `isw_o2lim` (1; switch from 2026-11-22) | rest respiration (zooplankton also feeding and mortality) limited by water O2 | producers: unmet part to lysis; zooplankton: see the module notes |

Scoped defaults (astra review t45, 2026-12-03): `isw_o2_supply` defaults to 1 only for the layer-1 oxygen column
(`composition: o`, `last_layer: 1`, i.e. G2) and to 0 for every other dissolved column; `isw_bed_o2lim` of
`benthic_bacteria` defaults to 1 only for aerobic bacteria (`hO2` or `hO2resp` > 0, i.e. H1) and to 0 for H2.

Legacy (FABM rejects unused YAML entries, so a rollback removes what the off branch no longer reads):
- pre-`6c0acc6` bed equations: set `isw_bed_o2lim: 0` (nitrification, H1, fauna) and `isw_o2_supply: 0` (G2), remove
  `o2_bed_half`, `o2_supply_half` and the `o2_bed` couplings, keep G2 `h_supply` as before (0.01 in the box yaml), and
  keep the plankton `isw_o2lim` settings and the H2 `p_sulf` value of the run being compared;
- legacy plankton as well: set each plankton `isw_o2lim: 0` and remove that instance's `o2lim_*` entries. With the defaults ON a configuration must supply the `o2_bed` coupling of
nitrification, H1 and fauna and the zooplankton `o2lim_*` parameters (no defaults).

Review (gpt-astra, `TB-FVCOM/box-ersem/reviews/ersem_o2/t45_astra_final.md`): the equations conserve mass (nitrification
NH4 -J, NO3 +J, O2 -2J; H1/fauna C, DIC and O2 from one realized rate; G2 exchange equal and opposite) and each sink
vanishes at zero O2; two default-scoping defects (G3/K columns and H2 inheriting the switch) were fixed as above; the
rollback note was added. Round 2 (`reviews/ersem_o2/t45r2_astra_final.md`, commit 0343a5b): PASS for the equations and
defaults; the rollback text was split into the bed and plankton cases. Recorded outside the commit: Z4 overwintering
releases DIC without an O2 debit (an obvious bug, to be fixed).

Items recorded after T45: mesozooplankton overwintering produced DIC without an O2 debit (fixed by part 4); explicit
time stepping could still clip transiently; H2 `p_sulf: 1` (sulfate respiration instead of the K6 debt) removes the double O2 debit but also stops
K6-driven benthic denitrification (fixed by part 2).

## Part 2: bed redox cascade (T46, implemented 2026-12-03, ON by default)

Implemented (patch `TB-FVCOM/box-ersem/scratch/fabm_build/muse25/t46_bed_redox.patch`, build muse25): switch
`benthic_sulfur_cycle/isw_bed_redox` (default 1; 0 restores the T45 pathways with the configured H2 `p_sulf` and
`remin_rate`). With potential respiration R and the T45 aerobic fraction A (H1; A = 0 for H2), using
M_X = q_X/(K_X + q_X) and I_X = Kin_X/(Kin_X + q_X): w_N = M_N I_O, w_F = M_F I_O I_N, w_S = M_S I_O I_N I_F;
C_O = R A and C_j = R (1 - A) w_j / max(1, w_N + w_F + w_S). Per mol C: 1 mol O2, 4/[5p + 8(1 - p)] mol nitrate-N
(p = `pdenit`, or 1 - `f_DNRA`), 4 mol Fe(III), or 0.5 mol sulfate-S (0.5 mol sulfide returned). The cascade writes no K6
debt; unmet demand stays organic carbon. Fe(III) reduction needs `isw_fe: 1` (MUSE iron laws). Sulfate can couple to the
water `SO4a` anomaly. Since T46 the bed O2 coupling of H1 and the zooplankton `o2lim_*` parameters have defaults. Box
check: 69 h Release run, reaction ledgers closed within 2.5e-13 mmol/m2, K6 O2 debit exactly 0; 108 bed O2 clippings
(6.4e6 mmol, none in the water). Equations, stocks and run gate: TB-FVCOM `box-ersem/docs/bed_redox_t46.md`.

Design target (as planned):

Target: bed organic-matter remineralisation follows O2 -> NO3 -> Fe(III) -> SO4 with the MUSE law
(`muse/src/sed_network_c.F90`, `rates`): f1 = O2/(K_O2 + O2); f2 = NO3/(K_NO3 + NO3) x inO2; f3 = Fe3/(K_Fe3 + Fe3) x
inO2 x inNO3; f4 = SO4/(K_SO4 + SO4) x inO2 x inNO3 x inFe3, with in_X = Kin_X/(Kin_X + X) and the four factors scaled
down only when their sum exceeds 1 (MUSE constants K_O2 3, K_NO3 30, K_Fe3 5e4, K_SO4 1600 mmol/m3). It applies to the
H1 share that O2 cannot meet and to H2. Fe(III) acts through the MUSE iron laws already in `benthic_sulfur_cycle`
(`isw_fe = 1`, ported 2026-10-07). ERSEM's bed has three layers (oxic, oxidised, reduced) instead of MUSE's resolved
column, so the same laws act on layer means and the results are not identical to MUSE. Manganese is in neither model.

### T46b review fixes (2026-12-03)

<!-- jsasaki 2026-12-03: astra review t46 #1/#2. -->

ERSEM already relaxed the oxygen and nitrate interfaces independently before T46. The T46 Tokyo Bay check
recorded `D2m < D1m` in 61 of 480 saved box/time records. T46b keeps the prognostic states and orders the
effective interfaces used by H2 habitat, dissolved profiles and Fe reactions. The effective oxic interface
is `min(Dtot, max(0, D1m))`. The effective nitrate interface is `min(Dtot, max(D1eff, D2m))`.
When the interfaces cross, layer 2 has zero thickness, nitrate inventory and H2 feeding. The nitrate
profile partitions the column inventory `K3_n` between layers 1 and 2.

The REDOX configuration can select the legacy pathways by changing only `isw_bed_redox` to 0. Both modes
accept the optional `SO4a_pel` coupling and publish `redox_SO4_pb_flux`. Legacy mode reports zero exchange.
See TB-FVCOM `box-ersem/reviews/ersem_o2/t46_astra_final.md` for the review and
`box-ersem/scratch/fabm_build/muse26/t46b_fix.patch` for the fixes.

Review round 2 (gpt-astra, `TB-FVCOM/box-ersem/reviews/ersem_o2/t46r2_astra_final.md`, commits e7c26c5 + e9c73dd):
**PASS** on the Tokyo Bay REDOX2 configuration. Per mol C: aerobic 1 O2 (alkalinity 0); nitrate 0.509554 NO3-N at
pdenit 0.05 (0.025478 N2-N + 0.484076 NH4-N, +0.993631 eq); iron 4 Fe(III) -> 4 Fe(II) (+8 eq); sulfate 0.5 SO4-S -> 0.5
sulfide-S (+1 eq). 69-hour residuals of C, N-electron, Fe and S below 2e-13 mmol/m2; bacterial O2 debit equals aerobic C;
K6 debit zero; MUSE weights reproduced within 2.8e-16 over 480 records; in all 64 crossed-interface records layer-2
nitrate and H2 uptake are zero. Remaining qualifications: the box configuration routes bed alkalinity to `zero_hz`
(no prognostic bed alkalinity budget), and the host clipped G2 O2 69 times (2.98e6 mmol) in the 69-hour check.

## Part 3 — inventory-limited reoxidation and bottom exchange (T48)

<!-- jsasaki 2026-12-03: budget aerobic reoxidation against the oxygen reservoir that pays for it. -->

With the T46 cascade, Tokyo Bay REDOX2 restored 1.76e10 mmol of bottom-water O2 and 6.03e9 mmol of
layer-1 bed O2 by clipping over January–May 2023. The bed sulfide barrier had a very steep water-side
O2 response in May. The largest bed-side oxygen demand added by the cascade was Fe(II) oxidation.
Its mass-action rate already vanished at zero O2, but could consume the layer inventory in less than a
37.5 s explicit step. The sulfur module debited G2 directly, so the G2 profile and exchange calculation
previously included only the other reactions routed through the oxygen column.

`benthic_sulfur_cycle/isw_o2_inventory_limit` defaults to 1. The non-Fe bed sulfur law also limits its
Hill/PAR factor by layer-1 oxygen. Where the Euler host supplies `box_step_length`, a single
factor constrains combined layer-1 oxidation of sulfide, S0, Fe(II), FeS and pyrite to 90% of G2 at the
start of the trial. Apply it to reaction extents before computing any reactant loss, product gain or
diagnostic. Unreacted reduced sulfur and iron stay in their respective forms. The resulting direct G2
debit is visible to the T45 oxygen profile and exchange as a layer-1 demand. The debit is applied once.

The water-column sulfur operator publishes its realized O2 and net sulfide use. The barrier uses what
remains within 90% of the starting bottom-cell inventories, accounting for competing pelagic FeS
scavenging in the sulfide cap. G2 uptake uses the remaining water O2 after pelagic sulfur and the barrier.
The reserve allows for other simultaneous water tendencies. As in T45, the same realized exchange is
applied with opposite signs to the water and bed. Where there is no host trial length, the instantaneous
reaction laws and T45 water-side Monod apply. An explicit 0 restores the previous sulfur reaction and
exchange wiring. The pelagic sulfur integrator is unchanged.

For particulate profiles, net removal takes the mean depth of the existing material in the layer.
A uniform removal at the layer midpoint can otherwise drive shallow profiles below zero, even
when the layer still contains mass. The nonlegacy update uses the surface limit at zero depth
and bounds thinning near zero by 24 times the current depth per day per layer contribution.
Mass tendencies and source/sink stoichiometry are preserved.

Tokyo Bay diagnosis and verification are in TB-FVCOM `box-ersem/docs/bed_o2_repairs_t48.md`.

Review of part 3 (gpt-astra, `TB-FVCOM/box-ersem/reviews/ersem_o2/t48_astra_final.md`, commit 51e6110): **PASS** for the
named sinks on the Tokyo Bay REDOX3 configuration. Bottom-water O2 is spent in order: pelagic sulfur, the sulfide
barrier, then G2 uptake (May 13 A1Eb 37.5 s trial: 4.82 %, 85.18 %, 0; the uncapped barrier would have demanded 632 times
the stock). One factor caps the combined aerobic bed reactions at 90 % of G2 before substrate losses, so curtailed
oxidation leaves S and Fe reduced; 36-hour ledgers close within 3.3e-15 mmol O2/m2 and 7.0e-14 mmol S/m2; Q6 mass fluxes
preserved. Recorded outside the target: benthic nitrification spends G2 outside the shared cap (a reconstructed 150 s
trial needed 149 % of G2; adaptive halving avoided any repair in the run). A whole-step fix would allocate one G2 budget
across nitrification, respiration and reoxidation.

## Part 4 — shared bed oxygen budget and overwintering respiration (T49)

<!-- jsasaki 2026-12-03: close the G2 trial budget and charge oxygen for overwintering respiration. -->

Upstream benthic nitrification used temperature and nitrate inhibition with optional pH dependence.
T45 added a layer-1 oxygen dependence, but a finite Euler step could still exhaust G2 when the
nitrification and respiration draws were added to T48 reoxidation.

<!-- jsasaki 2026-12-03: astra review t49 #1. -->

For each Euler trial, the layer-1 oxygen column (`G2`) provides a rate budget
`B = 0.9 * max(G2, 0) / step_days`. Fauna, H1 aerobic respiration, nitrification, and sulfur
and iron reoxidation compute their kinetic oxygen demands from the same starting state.
If their sum exceeds `B`, every aerobic extent is multiplied by `B / sum(D_i)`.
Otherwise the kinetic extents are used in full. This is a numerical rule for competition
over one inventory. The allocation has no separate fauna share ceiling. The optional
`isw_osupply` fauna kinetics still use `osup_share` when enabled. The budget credits the
starting G2 stock and the T48 sediment–water exchange transfers its realized flux on both sides.

The same limited nitrification extent supplies nitrate and consumes ammonium, oxygen and alkalinity.
Fauna and H1 use the limited respiration in their existing carbon and nutrient allocation. Carbon
withheld from the aerobic reaction stays organic. H1's T46 anaerobic rates retain their kinetic
weights. The existing common reoxidation factor acts on sulfur and iron extents before transferring
reactants and products. The box host provides the Euler trial length, including on retries. Hosts
without a positive trial length evaluate the instantaneous kinetics. Set
`G2/parameters/isw_shared_o2_budget: 0` to restore the T48 allocation with the other T48 settings.

ERSEM's mesozooplankton overwintering branch (activated upstream in 2013) releases DIC, ammonium and
phosphate. It now charges `urB1_O2` mmol O2 per mg of respired carbon, as in feeding respiration.
With `isw_o2lim: 1`, the rest-respiration oxygen factor multiplies `repw * biomass` before the
rate is used for biomass loss, dissolved releases and oxygen consumption. Set
`isw_winter_o2: 0` on the mesozooplankton instance to restore the old overwintering branch.
<!-- jsasaki 2026-12-03: astra review t49 #2. -->

The winter threshold is exercised in saved output only where the overwintering branch is active
and water O2 is at or below its configured threshold. The REDOX4 May smoke archive has zero such
cell-time records. Both T49 keys default to 1. See TB-FVCOM `box-ersem/docs/o2_remaining_bugs_t49.md` for the Tokyo Bay
configuration and verification.

Review of part 4, round 2 (gpt-astra, `TB-FVCOM/box-ersem/reviews/ersem_o2/t49r2_astra_final.md`, commits a4d5df9 +
a7d201d): **PASS**. The demand-proportional G2 allocation (one factor on all six aerobic extents when their sum exceeds
the budget) matched the reconstructed first May step in all 20 boxes within 6.5e-19 mmol O2/m2; reoxidation receives O2
in every box (A5Ea: 0 under the fixed priority, 8.723 mmol O2/m2 over 36 h with sharing). G2 stock residuals <= 4.1e-14;
nitrification and alkalinity identities exact; curtailed oxidation keeps S and Fe reduced; Z4 winter respiration uses
urB1_O2 like feeding and cuts off at O2 <= 7 mmol/m3 (no qualifying winter record in the checks). Open item: timestep
sensitivity of the coupled box run. From 600 s to 37.5 s on the May restart, bay nitrification O2 +38.5 %, total G2 use
+14.6 %, reoxidation -7.7 %, A1Wa bottom-water O2 91.1 vs 74.8 mmol/m3; 75 -> 37.5 s still changes nitrification by
2.9 %. Quantitative May fluxes need a step chosen against an explicit flux and bottom-O2 tolerance.
