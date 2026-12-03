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

Known remaining items: mesozooplankton overwintering produces DIC without an O2 debit; explicit time stepping can still
clip transiently; H2 `p_sulf: 1` (sulfate respiration instead of the K6 debt) removes the double O2 debit but also stops
K6-driven benthic denitrification (fixed by part 2).

## Part 2: bed redox cascade (in preparation, T46)

Target: bed organic-matter remineralisation follows O2 -> NO3 -> Fe(III) -> SO4 with the MUSE law
(`muse/src/sed_network_c.F90`, `rates`): f1 = O2/(K_O2 + O2); f2 = NO3/(K_NO3 + NO3) x inO2; f3 = Fe3/(K_Fe3 + Fe3) x
inO2 x inNO3; f4 = SO4/(K_SO4 + SO4) x inO2 x inNO3 x inFe3, with in_X = Kin_X/(Kin_X + X) and the four factors scaled
down only when their sum exceeds 1 (MUSE constants K_O2 3, K_NO3 30, K_Fe3 5e4, K_SO4 1600 mmol/m3). It applies to the
H1 share that O2 cannot meet and to H2. Fe(III) acts through the MUSE iron laws already in `benthic_sulfur_cycle`
(`isw_fe = 1`, ported 2026-10-07). ERSEM's bed has three layers (oxic, oxidised, reduced) instead of MUSE's resolved
column, so the same laws act on layer means and the results are not identical to MUSE. Manganese is in neither model.

Review: the implementation is reviewed by gpt-astra (owner request, 2026-12-03); the verdict is recorded here.
