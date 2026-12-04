# Modification history of this ERSEM fork (entry point)

This file is the entry point for users of this fork (other projects, other sessions): what was changed, why, how
it is switched, and what a configuration must set to use it. The newest entry is first. Per-module notes stay in
`doc/*.md`; this file links them.

---

## 2026-12-03 — one ERSEM for box-ersem and nippon-steel: the MUSE rev54 snapshot ported into main

<!-- jsasaki 2026-12-03: owner: ERSEM, MUSE, FABM are used only from each repository's main; no snapshot copies. -->

nippon-steel (MUSE tank, binary fix54-v2) built from a copy of ERSEM kept inside the muse repository
(`muse docs/carb_s10m/rev54/source/ersem`, muse 3a144259), which had diverged from main since d85513a
(2026-11-05, the best-matching base; no commit had been recorded). Its changes are merged into main by a
three-way merge (base d85513a, ours main, theirs the snapshot). Conflicts were comment-only or code main
already held (isw_o2lim of 41cfcee, isw_no3red of a9bc3af, carbonate_engine_kw of a7ae58a, the CMass fix of
82d67a2, dom_decay isw_law); main's version was kept. After the merge every module the tank uses has the
snapshot's code, apart from main's own later additions: switches and defaults (restorable by setting them), the
`rm` bug fix (not restorable) and diagnostics main registers in addition, listed below. Older main options
(documented in their own entries further down, not repeated here) also stay available, e.g. `iswTemp = 3`,
`isw_agg_pool` (primary_producer) and `sulfur_cycle` `isw_law = 1`; the ported `common47` expressions run in the
`isw_law = 0` branch. Restoring the snapshot
settings restores the snapshot's switch-controlled equations; it can still leave additional outputs (the
mesozooplankton ledger, when enabled), and it does not restore the double sinking of a
producer with `rm > 0` (fixed in main, see the `rm` row).

New in main, all default off (former behaviour):
- `light50` (one new model, selected by name `ersem/light50`) with its helper module `light_endpoint50`: MUSE's
  single-source endpoint light law with conservative photon diagnostics. Enabled by `light50.nml`
  (`lightbudget50 = .true.`) together with `closure49: true` on the `light50` instance and its geometry parameters
  (the endpoint law uses the closure49 absorption); the rev54 options are read from `light54.nml`. Complete gated
  configuration: the whole directory nippon-steel `case/carb_s10m/docs/carb_s10m/rev54/records/best9/inputs/arm0/`
  (`fabm.yaml` holds the FABM settings; the companion namelists `light50.nml`, `light51.nml` (e.g. `return51 = 0.4`,
  default 0) and `light54.nml`, and the endpoint files hashed by `light_endpoint50`, including `endpoint_tables50.nc`).
- `light`: rev49 conservative surface/reserve and attached-law branch (`closure49`, `closure49_*`).
- `primary_producer`: `receipts51` (accepted-extent counters in a child model `counters51`), `closure49`
  photon allocation, `o2lim_rainr` diagnostic (only with `isw_o2lim = 1` and calcify).
- `bacteria_docdyn`: `o2law_mask` (bits 1 Q10 law, 2 uptake limiter after the substrate cap, 4 yield, 8 withheld
  rest respiration to mortality) with `o2law_K`, `o2law_n`; mask 0 registers nothing.
- `nitrification`: `common47` (shared water bimolecular law, `k20_water47`); `nit51` (default off) replaces the
  nitrification rate by the rev51 law `nitrification51(T, NH4, O2, activity51)` with parameter `activity51`, and
  accumulates that rate in the `extent51` counter.
- `sulfur_cycle`: `common47` expressions with `k_hs47`, `k_s047`, `k_disp47`.
- `benthos_shared_laws`, `shared`, `ersem_model_library`, `CMakeLists.txt`: the support for the above.

Main-only differences from the snapshot, by kind (astra review r3 #9). Configurable defaults: set them explicitly to
get the snapshot behaviour (first three rows). Arithmetic change: the `rm` row cannot be undone by a setting.
Internal registrations without output: `sulfur_cycle` registers `oxic_sulfur_O2_demand` and `sulfur_H2S_demand`
(`output_none`, for the shared bottom-water O2 budget of 2026-12-03); they add no output variable. Output added by
main: `mesozooplankton` with `isw_ledger = 1` registers `ledger_winter_O2o` and `ledger_winter_biomass` (also with
`isw_winter_o2 = 0`), absent from the snapshot.

| instance type | parameter | main default | snapshot | note |
|---|---|---|---|---|
| primary_producer, microzooplankton, mesozooplankton | `isw_o2lim` | 1 | 0 | owner 2026-12-03 |
| mesozooplankton | `isw_winter_o2` | 1 | (absent = 0) | box-ersem T49 |
| microzooplankton, mesozooplankton | `o2lim_Kresp`, `o2lim_Kfeed`, `o2lim_Kmort`, `o2lim_sdm` | defaults given | required | only read with `isw_o2lim = 1` |
| primary_producer | `rm` > 0 | applied once | applied twice in the water | c07bbac (a bug fix, not a default: no setting restores it); producers with `rm = 0` unchanged |

The rev49 photon cap (`closure49`) sits next to the other optional cap of the gross rate (`isw_o2inh`),
with its own copy of the CO2 enhancement factor: in the snapshot's position it changed the compiled
arithmetic of the default path (gross production `fO3PIc` drifted by 1e-14 from the first output record).

Gates: box-ersem REDOX5 inputs, 2023-01-01 03:00 to 01-08 00:00 (990 steps), binaries built straight from the ersem and fabm mains
(TB-FVCOM `box-ersem/jobs/genkai/unify_gate.pjsub`, job 7782490): muse29 run twice is bit identical
(repeatability floor); the main binary before the port and after it are bit identical to muse29 in all
1077 shared variables. Only in the new binary: `P2_o2lim_rainr` (new diagnostic). Only in muse29:
10 `total_*_bed_exchange` driver outputs of the MUSE-enabled box build (the gate builds have MUSE off).
nippon-steel gate PASS (GENKAI, 2026-12-03): the rev54 MUSE host built against ERSEM 8c52760 (FABM and GOTM
kept at the fix54-v2 trees) replays all 8 best9 arms bit identical to fix54-v2 (output.nc sha256, all 430
variables, every muse_out file), closure49 included; record nippon-steel 55345368
`case/carb_s10m/docs/carb_s10m/rev54/records/unify/gate_ersem8c52760.md`.

---

## 2026-12-03 — share bed oxygen in proportion to kinetic demand (box-ersem T49b)

<!-- jsasaki 2026-12-03: astra review t49 #1/#2. -->

The shared G2 budget now scales fauna, H1 aerobic respiration, nitrification and sulfur/iron
reoxidation by the same factor when their starting-state demand exceeds the budget. H1's
anaerobic extents retain their kinetic values. Part 4 of `doc/benthic_oxygen_redox.md` describes
the numerical competition rule and the joint branch and oxygen test for overwintering.

---

## 2026-12-03 — close the bed oxygen budget and charge overwintering respiration (box-ersem T49)

<!-- jsasaki 2026-12-03: apply oxygen allocations to reaction extents. -->

The layer-1 oxygen stock now funds fauna and H1 aerobic respiration, nitrification and reoxidation
through one budget per Euler trial. Mesozooplankton overwintering uses the same O2:C ratio and
rest-respiration oxygen dependence as its feeding branch. The defaults apply both fixes. Set
`G2/parameters/isw_shared_o2_budget: 0` and the mesozooplankton parameter `isw_winter_o2: 0` to select
the respective T48 equations. See part 4 of `doc/benthic_oxygen_redox.md`.

---

## 2026-12-03 — limit aerobic reoxidation by the supplying O2 inventories (box-ersem T48)

<!-- jsasaki 2026-12-03: constrain realized sulfur and iron oxidation and stabilize shallow particulate profiles. -->

The native bed sulfur cycle limits layer-1 sulfide, S0, Fe(II), FeS and pyrite oxidation by G2 and makes
their realized oxygen debit available to the G2 equilibrium profile. With the box Euler trial length,
bottom-water sulfide barrier oxidation and G2 uptake share the remaining oxygen after pelagic sulfur
oxidation. Unreacted compounds stay in their original pools and exchange transfers are conservative.
The sulfur switch `isw_o2_inventory_limit` defaults to 1. The nonlegacy particulate depth update
also locates net withdrawals within the existing profile and limits thinning near zero while
retaining the constituent mass tendencies.
See part 3 of `doc/benthic_oxygen_redox.md`.

---

## 2026-12-03 — order native bed interfaces and keep the legacy REDOX configuration runnable (box-ersem T46b)

<!-- jsasaki 2026-12-03: astra review t46 #1/#2. -->

The native oxygen and nitrate interfaces already relaxed independently before T46 and can cross. H2 habitat,
dissolved profiles and Fe reaction volumes now use the same ordered effective interfaces. When `D2m < D1m`,
layer 2 collapses, H2 feeding stops and the reconstructed nitrate remains in layer 1. The reconstruction
conserves `K3_n` and the prognostic interfaces retain their independent relaxation.

Both values of `isw_bed_redox` register the optional `SO4a_pel` coupling and the `redox_SO4_pb_flux`
diagnostic. The legacy pathways publish zero sulfate exchange, so the REDOX YAML can select them with
only the switch changed. See part 2 of `doc/benthic_oxygen_redox.md`.

---

## 2026-12-03: native bed organic-matter redox cascade, ON by default (box-ersem T46)

<!-- jsasaki 2026-12-03: route H1 and H2 respiration through the available electron acceptors. -->

The native bed keeps the T45 O2 limit for H1's aerobic share and routes the remaining H1 demand and all H2
demand through nitrate, reactive Fe(III), and sulfate. Layer-specific Monod factors and higher-acceptor
inhibition use the MUSE weights and the shared Fe:sulfate partition. Unmet demand remains organic carbon.
Nitrate reduction uses the resolved nitrate inventory and the nitrogen cycle's effective `pdenit`
(`1 - f_DNRA` when overridden). Fe reduction uses `isw_fe: 1` and `isw_fe3red: 1`. Sulfate takes
0.5 mol S per mol C and returns 0.5 mol sulfide. `SO4a_pel` can couple to the water sulfate anomaly for
equal sulfur transfer, otherwise the bed uses the configured `SO4_ref` reservoir. Respiration in the
cascade writes no K6 debt. Reoxidation charges O2 at its own reaction extent.

`benthic_sulfur_cycle/isw_bed_redox` defaults to 1. Set it to 0 to restore the previous pathways and the
configured H2 `p_sulf` and sulfur `remin_rate`. The usual H1, H2 and K3 names supply default couplings. The nitrate equilibrium fit
keeps the interface concentration nonnegative when uptake would otherwise exhaust the upper layer.
The T45 compatibility edits scope the defaults to their applicable instances, automatically couple bed
O2, and supply defaults for the zooplankton O2-limitation parameters. Manganese has no pool in either
native ERSEM or MUSE. See TB-FVCOM `box-ersem/docs/bed_redox_t46.md` for the equations, restart and run gate.

---

## 2026-12-03: oxygen limitation of the remaining O2 sinks, ON by default (box-ersem T45)

Why: with ERSEM's own benthos (no MUSE) the January-May 2023 Tokyo Bay box run clipped O2 273,766 times and created
1.6e12 mmol O2 in `G2` and 1.1e11 mmol in the water: several O2 sinks stay finite at O2 = 0 (TB-FVCOM
`box-ersem/docs/o2_negativity.md`, `docs/o2_limitation_t45.md`). The owner decided the fix is the default.

| module | key (new default) | effect | legacy |
|---|---|---|---|
| `benthic_nitrogen_cycle` (nitrification) | `isw_bed_o2lim: 1`, `o2_bed_half` 1.0, coupling `o2_bed` (layer-1 O2, e.g. `G2/o`) | nitrification stops as bed O2 -> 0; unreacted N stays NH4 | `isw_bed_o2lim: 0` |
| `benthic_bacteria` (H1) | same keys | aerobic respiration stops as bed O2 -> 0; carbon stays in organic pools, no O2 debt | `0` |
| `benthic_fauna` (Y2-Y4) | same keys | respiration stops as bed O2 -> 0 | `0` |
| `benthic_column_dissolved_matter` (G2) | `isw_o2_supply: 1`, `o2_supply_half` 1.0 | the water-side O2 draw vanishes smoothly as bottom-water O2 -> 0; equal and opposite transfers | `0` |
| `primary_producer`, `microzooplankton`, `mesozooplankton` | `isw_o2lim: 1` (existing switch, 2026-11-22) | rest respiration (and zooplankton feeding/mortality) limited by O2 | `0` |

A configuration that must reproduce pre-2026-12-03 results sets the legacy values explicitly. The bed O2 stock is coupled automatically and zooplankton
`o2lim_*` parameters have defaults after the T45 compatibility edits. H2 `p_sulf: 1` (sulfate
respiration instead of the K6 debt) is recommended with these switches but stays a per-configuration choice (it stops
K6-driven benthic denitrification). Not affected: MUSE-coupled configurations, which do not use these benthic modules.

Details and the bed redox cascade that completes this fix: `doc/benthic_oxygen_redox.md`.

---

## 2026-12-01: oxygen saturation, use `iswO2: 2` (Weiss 1970) (configuration correction, no source change)

<!-- jsasaki 2026-12-01: record the O2 saturation setting corrected in TB-FVCOM box-ersem. -->

**No ERSEM source was changed.** `oxygen` already offers both formulations: `iswO2` 1 (legacy ERSEM, `31.25 (475 - 2.65 S)/(33.5 + T)`) and 2 (Weiss 1970). The TB-FVCOM box-ersem configuration used 1, which is about 2.4 % below Weiss (10 degC, S 32: 280.32 against 287.32 mmol/m3; 25 degC, S 28: 214.10 against 219.45). Its reference now sets `O2/iswO2: 2`; the gain in skill was not the reason.

| Module | Switch | What it reaches | Record |
|---|---|---|---|
| `oxygen` | `iswO2` (no default in the source; 1 or 2 must be given) | `O2_osat`, `O2_AOU`, the relative saturation `O2_eO2mO2` (FABM `fractional_saturation_of_oxygen`) and the air-sea flux `k (O2_osat - O2_o)`. The relative saturation is also read by `bacteria_docdyn` and `bacteria` (substrate uptake and respiration yield) and by `mesozooplankton` and `microzooplankton` (mortality, only with `isw_o2lim` 0) | TB-FVCOM `box-ersem/docs/o2_saturation_t29.md` |

Test (2020, first pass, binary `muse23`, the yaml differs in this one line): no repairs, C/N/P/Si closure at most 6.9e-14 relative, replay of Weiss, saturation, AOU and Wanninkhof 2014 flux passed. Weighted annual DO (4 MPOS stations), 1 -> 2: surface r 0.604 -> 0.604, RMSE 1.61 -> 1.55, bias -0.63 -> -0.47 mg/L; bottom r 0.898 -> 0.899, RMSE 1.34 -> 1.30, bias -0.53 -> -0.40 mg/L. Losses: the August-September surface DO excess grows, and annual DO RMSE rises at Urayasu; per-station tables are in the record.

**For other users: check `iswO2` in your yaml.** Configurations with `iswO2: 1` keep the low saturation, including the FVCOM-ERSEM yaml files in TB-FVCOM `ersem/`, which were not changed. A change alters DO and B1 activity, so re-evaluate (and re-tune where needed). MUSE has its own oxygen fit (Garcia-Gordon form, factor 1.025), inactive in the box-ersem coupling.

---

## 2026-12-01: primary_producer background sinking applied once (defect fix, changes results for producers with rm > 0)

<!-- jsasaki 2026-12-01: record the doubled-velocity fix and its gate. -->

`pelagic_base` registers each constituent with `vertical_movement = -rm/dt`, and `primary_producer.get_vertical_movement` added `rm` again (`_SET_VERTICAL_MOVEMENT_` is an add in this FABM). A producer with `rm > 0` sank at 2 x `rm` in the water while deposition at the bed used `rm` once. Registration of a producer with `rm > 0` now uses a zero background. `rm = 0` is bit identical (24 h box run); one-step face ledger 8.42392 m/d before and 4.21196 m/d after for `rm` 4.21196. **No switch: configurations with producer `rm > 0` change.** Re-tune `rm`. `pelagic_base` models (R4, R6, R8) were and are applied once. Record: TB-FVCOM `box-ersem/docs/sinking_fix_t26.md`, `docs/pitfalls.md`.

---

## 2026-11-30: TB-FVCOM box-ersem water-column opal dissolution (T17)

<!-- jsasaki 2026-11-30: record the opt-in opal kinetics and their test. -->

| Module | Switch (default) | Process | Record |
|---|---|---|---|
| `pom_decay` | `si_separate` (false, original Si expressions) | Transfers particulate opal from `RPs` to `N5s` with a Si-specific rate, a pure Q10 temperature response and optional dissolved Si inhibition. The enabled diagnostic `rate_si` gives the transfer in mmol Si/m³/d. | [Parameters and Si pathways](pom_decay_module.md#water-column-opal-dissolution) |

The [PyFABM regression test](../tests/pom_decay/test_opal.py) covers flux units, Si closure,
coupling errors and byte comparisons with a pre-change library.

---

## 2026-11-28: TB-FVCOM box-ersem aggregation sinking of diatoms (new default-off module, one default-off producer option)

Made by the box-ersem work (`~/Github/TB-FVCOM/box-ersem`) from its registered design `docs/aggregation_sinking.md` (gpt-6.2-sol review, PASS in round 6; section 5.1). Nothing changes unless a configuration declares the new instances or sets the new key; with the module compiled in and no instance declared the model is bit identical to the previous build (gate I-G1, box-ersem `analysis/results/aggsink/gates/`).

| Item | Switch (default) | What | Record (`~/Github/TB-FVCOM/box-ersem/docs/`) |
|---|---|---|---|
| new module `phyto_aggregation` (`src/phyto_aggregation.F90`, model name `ersem/phyto_aggregation`) | opt-in: only a configuration that declares an instance uses it | shear coagulation and break-up as a mass transfer between two pools of one functional type (single cells P1 and aggregates P1A) on c, n, p, s and chlorophyll: `k_agg = k0 + (8/pi) alpha_c gamma_c phi1` (single-cell volume fraction `phi1 = v_C C`), `k_dis = min(k_d <eps>/nu / gamma_b^2, k_dis_max)`; donor and receiver sources are equal and opposite, so every conserved quantity is unchanged. Turbulence input: the dissipation moments `box_shear_sqrt_dissipation`, `box_shear_dissipation` (`shear_source` 1) or one constant `box_shear_rate` (`shear_source` 2), linked by the host by standard variable name; `c_star` > 0 replaces the single-cell carbon of the collision term by a fixed value. Needs a host that supplies those variables (the TB-FVCOM box driver does; FVCOM-FABM and fabm0d do not) | `aggregation_sinking.md` sections 4.3, 5.1; gates I-G3, I-G4 |
| `primary_producer` | `isw_agg_pool` (0 = off: nothing read, nothing registered, former arithmetic) | 1 = zero-stock-safe producer for the aggregate pool: no background carbon (`c0` forced to 0), the empty-stock ratios (p/c, n/c, Chl/c, Fe/c, also in `get_sinking_rate`) guarded so that an empty pool has exactly zero biological sources and keeps the prescribed sinking velocity `rm`; the arithmetic of a stock above zero is unchanged | `aggregation_sinking.md` 5.1; gates I-G1, I-G2 |

Commit 98d8a59 (both rows). Host: TB-FVCOM box driver (fabm 57ee32ab and 24dbda27: `shear_file`, `box_shear_*` variables, accepted-stage ledger); build `muse21` (box-ersem `scratch/fabm_build/muse21`, binary md5 3ccf34793030a854906f62c615afd0a2 = muse20 + these commits). Gates and records: box-ersem `analysis/results/aggsink/gates/` (I-G0..I-G2: 30-day off identity against muse20 bit for bit, repeatability floors, zero-stock wiring; I-G3, I-G4: transfer arithmetic to 2e-16 and first-order convergence to the nonlinear ODE; I-G5: real shear file readback); review `reviews/codex_aggsink_impl` (gpt-6.2-sol: round 1 one blocker (driver, fixed), round 2 one minor message item recorded).

Not changed: grazers do not eat the aggregate pool (the configuration generator adds no prey coupling); the configuration generator is box-ersem `analysis/aggsink/make_agg_yaml.py`.

---

## 2026-11-28: MUSE rev53 ERSEM text in the MUSE source copies (not in this repository)

Made by the nippon-steel / muse rev53 work (`~/Github/muse/docs/carb_s10m/rev53/`; tank closures, adopted state s53, binary `fix53-v5a`); records `design.md`, `design_b.md`, `stage3.md`. The ERSEM modules are edited ONLY in the MUSE source copies
`~/Github/muse/docs/carb_s10m/rev53/source/ersem/src/`; nothing was added to this repository by rev53 and the box-ersem build does not contain them. Every switch defaults to the former behaviour (all off: byte identical to the pinned rev52 binary).

| Module (MUSE copy) | Switch / key (default) | What | Relation to this repository |
|---|---|---|---|
| `primary_producer`, `microzooplankton`, `mesozooplankton`, `benthos_shared_laws` | `isw_o2lim` (0) and its `o2lim_*` keys | O2 limitation of rest respiration and feeding, unmet part to lysis / mortality | the port of ersem 41cfcee (box-ersem), re-marked `jsasaki 2026-11-26: rev53 E1/E2` |
| `primary_producer`, `pom_decay` | none | light-response guard (E4, ersem bf61176 + da38386) and shared `CMass` (E7, ersem 82d67a2) | ports of the commits named |
| `bacteria_docdyn` | `o2law_mask` (0; bits 1 Q10 law, 2 uptake limiter, 4 saturation-dependent yield, 8 rest respiration with withheld maintenance), `o2law_K` (3.0), `o2law_n` (1.0); diagnostics `o2law_bits`, `o2law_F`, `o2law_rest_unl` and others | pelagic bacteria B1 O2 law (rev53 part B) | ported into this fork 2026-12-03 (8c52760, default 0, see the top entry); gates: muse `docs/carb_s10m/rev53/stage2_merged.md` |

Adoption evidence: `~/Github/muse/docs/carb_s10m/rev53/stage3.md` (audited PASS), `~/Github/muse/docs/MODIFICATION_HISTORY.md` (2026-11-28 entry).

---

## 2026-11-22 to 2026-11-23: TB-FVCOM box-ersem changes (FABM box driver, Tokyo Bay)

Made by the box-ersem work (`~/Github/TB-FVCOM/box-ersem`); records in its `docs/`. One line each: switch and default.

| Commit | Module | Switch (default) | What | Record (`~/Github/TB-FVCOM/box-ersem/docs/`) |
|---|---|---|---|---|
| 41cfcee | `primary_producer`, `microzooplankton`, `mesozooplankton`, `benthos_shared_laws` | `isw_o2lim` (0 = off: nothing read, nothing registered) | O2 limitation of plankton aerobic metabolism (P1-P6, Z4-Z6): thresholded Hill factor `o2_limit` shared with the MUSE benthos; the withheld rest respiration goes to lysis / mortality | `plankton_o2_limitation.md` (review rounds 1-3 PASS) |
| 13a6a05 | new `phyto_migration` (models `phyto_migration_target`, `phyto_migration_move`) | opt-in: only a configuration that declares the instances uses it | phytoplankton diel vertical migration by swimming; production yaml unchanged with the module compiled in (771 / 771 variables identical, job 7653670) | `phytoplankton_types.md` 11.3 |
| bf61176, da38386 | `primary_producer` | `iswTemp` 3 = Rosso CTMI (default 1 unchanged; 2 unchanged apart from a logged warning); the light-response guard `sum /= 0` is a defect fix without switch | iswTemp 3 (valid for Topt > (Tmin + Tmax)/2); the guard removes NaN / division by zero at a zero gross rate (sum = -0 at a root of the iswTemp 2 cubic) and keeps every finite result, bit identical in the Q10 gate | `ersem_issues.md` section 1; `doc/phytoplankton_temperature_ctmi.md` |
| ea83637 | `sulfur_cycle`, new `sulfur_laws` | `isw_law` (0 = legacy, untouched) | 1 = the shared water / bed sulfur laws of MUSE (mass action, per-reaction Q10), 32 Strang sub-passes of exact extents, sulfate anomaly SO4a, conserved total_reactive_sulfur; needs a host that supplies the step length AND integrates with Euler (`ode_method = 1`), as the TB-FVCOM box driver does; FVCOM-FABM (3-D) does not supply the step length (box-ersem `sulfur_unification.md`, "Host dependence"; corrected 2026-11-25 at box-ersem's request; fabm0d not verified). **Never enable it together with the rev47 `common47` sulfur of the MUSE ERSEM copies**: they are two implementations of the same law (muse `docs/carb_s10m/rev52/box_ersem_intake.md` E6) | `sulfur_unification.md` |
| 82d67a2 | `pom_decay` | none (defect fix; changes results of configurations that use `pom_decay`) | DIC of direct oxidation uses `ersem_shared` CMass 12.011 instead of a local 12.0 (12.0 created carbon) | `m1_deposition.md` section 6.1 |

---

## 2026-11-25: MUSE rev52 model-consistency fixes (tank closures, Nippon Steel mesocosm paper)

**Why it matters to every ERSEM configuration of this fork.** An equation inventory of the coupled MUSE (bed) +
ERSEM (water) model found inconsistencies, several of which sit in ERSEM defaults and therefore affect any
configuration that keeps them (e.g. TB-FVCOM box-ersem). The full record is in the muse repository:
`~/Github/muse/docs/carb_s10m/rev52/triage.md` (25 candidates, 12 defects), `design.md` (fixes, sources, gates;
Stage 1 review PASS), `stage2.md` (gates and start-state audit PASS). Every code change is behind a switch whose
default reproduces the former behaviour bit for bit (verified: gate c0, muse rev52).

### 1. Code changes and their switches

| Module | Switch (default) | `1` means | Status in this repository | Record |
|---|---|---|---|---|
| `src/dom_decay.F90` | `isw_law` (0 = former) | pure Q10 temperature law `th_q10(T, q10, Tref)` (no heat cut; the law the MUSE bed uses for DOC decay) and DIC produced with `ersem_shared` CMass 12.011 instead of the local 12.0 (which lost 0.09 % of the oxidised carbon) | **in this repository** (e5282f5, ad03fc7) | rev52 triage T01, T02 |
| `src/primary_producer.F90` | `isw_no3red` (0 = former) | nitrate assimilated by P1-P4 returns 2 O2 per N (nitrate to amine is 8 e-): closes the electron balance of the producers under the CH2O convention (section 2); carbon, N and TA untouched; diagnostic `ledger_no3red_O2o` registered only when on | **in this repository** (a9bc3af; ported from the muse rev52 source copy that the s52 binary executed, merged into this fork's current file) | rev52 design 2.4, M2/M3 |
| `src/carbonate_engine.F90` | none (new public function) | `carbonate_engine_kw(T, S, Pbar, opt_pH_scale, opt_k_carbonic, opt_total_borate)`: K_W on the pH scale of the solve (used by the MUSE bed; fixes K_W on the SWS scale used with a total-scale pH) | **in this repository** (a7ae58a; identical to the muse rev52 copy apart from the edit marks) | rev52 triage T06 |

**Port gate (2026-11-25, after the adoption of s52).** `tests/isw_no3red_gate/` (`gate.pjsub`, `gate_check.py`;
decision of the passing run in `tests/isw_no3red_gate/gate_result_g15.txt`): the FABM 0-D driver built twice from
one frozen FABM (f1c4ac1b) / GOTM (4a4754bd) copy with this repository at fc61123 (before the port) and a7ae58a (after),
ifx Release, test case `testcases/fabm-ersem-15.06-L4-noben-docdyn-iop.yaml` on `ersem-setups/0d-aquarium` (one year,
RK4, every variable in double precision; the benthic 15.06 test cases no longer initialise with this fork). Results
(job 7685855): floor (base twice) identical; switch absent and `isw_no3red: 0` both **bit identical** to the base
(365 / 365 variables, 2929 records); `isw_no3red: 1`: `ledger_no3red_O2o` = 2 x `fN3PIn` exactly at every record of
P1-P4, the term active (year-mean 0.06-0.17 mmol O2 m-3 d-1 per producer); one Euler step from the same state (the
year-run state of 2008-09-27 15:00, where all of P1-P4 take up nitrate) under constant forcing: only the state O2_o
differs, and **O2 gained = dt x 2 x nitrate uptake** to round-off (0.0478846870129 mmol O2 m-3, difference 4.6e-15,
round-off bound 2.3e-13).
gpt-6.2-sol review of the port: `doc/port52-review-20261125.md`, 7 rounds, **PASS** in round 7 (job 7686024); the
port itself matched the executed rev52 code in every round; the findings concerned the gate (P3 not exercised, wind,
commit guard, documentation) and were fixed, gate rerun PASS (job 7685855, `tests/isw_no3red_gate/gate_result_g15.txt`).

Not ported, muse-only (exist only in the muse source copies since rev47-rev51, not in this repository): the photon
cap of gross production and its accepted-extent counters (`receipts51`, `accepted_gross51`, `accepted_resp51`, in
rev52 moved to a child model `counters51` so that grazing no longer scales them). Whether they belong in this fork
is an open decision.

### 2. Configuration conventions every user should check (no code change needed)

The defaults below are ERSEM 15.06 values. They are inconsistent with the CH2O convention (one O2 per C for every
aerobic oxidation of organic carbon and for photosynthesis), which the MUSE bed uses; mixing them gives a water column
that consumes 20 % more O2 per C than the bed for the same reaction, and producers whose O2 balance does not close.

| Module / key (units mmol O2 per mg C) | ERSEM default | mol O2 : mol C | CH2O value used in MUSE rev52 |
|---|---|---|---|
| `dom_decay` `ur_O2` | 0.1 | 1.201 | 1/12.011 = 0.0832570144 |
| `bacteria*` `ur_O2` (B1) | 0.1 | 1.201 | 0.0832570144 |
| `primary_producer` `uB1c_O2`, `urB1_O2` (P1) | 0.1 | 1.201 | 0.0832570144 |
| same, P2 | 0.08 | 0.961 | 0.0832570144 |
| same, P3, P4 | 0.11 | 1.321 | 0.0832570144 |
| `microzooplankton` / `mesozooplankton` `urB1_O2` (Z4-Z6) | 0.1 | 1.201 | 0.0832570144 |

Also changed in the MUSE tank configuration (configuration-specific, check your own basis before copying):
`dom_decay` `isw_law: 1` and `K_O2: 3` mmol m-3 (one O2 half-saturation for DOC oxidation in water and bed; OMEXDIA,
Soetaert et al. 1996); `primary_producer` `isw_no3red: 1`; P1, P2 `q10: 2.0` (3.2 had no documented basis; 2.0 is the
ERSEM reference configuration value, Eppley 1972, Bissinger et al. 2008).

### 3. Effect seen in the MUSE tank closures (for orientation only)

With the fixes and the former fitted conditions (no refit), the objective of the eight closures changed by +0.1 % to
+12.6 % (dark closures most, through more O2 left in the water and less re-oxidation); after the refit seven of eight
closures reproduce the observations better than before (refit audit pending). Numbers: muse `rev52/stage2.md`,
`rev52/refit.md`.
