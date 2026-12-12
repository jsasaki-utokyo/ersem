# Particulate G-classes in the water column

Step 5 is opt-in by FABM instance. Existing setups keep their size classes and
`pom_decay`. The examples implement the hybrid model in
[the unified design](../../TB-FVCOM/box-ersem/docs/organic_classes_unified_design.md)
§§1–3, 5, 9 and 11.9 with the
[MUSE bed](../../muse/docs/gclass_bed.md) at `72c6afff`.

## Configure the water

[The FABM fragment](pom_gclass.yaml) can be loaded by itself. It uses four
`ersem/pelagic_base` particles, four `ersem/pom_hydrolysis` processes and
four empty `ersem/benthic_base` deposition receivers. It includes R1/R2/R3
and N5 for a stand-alone test. When merging, keep the site's existing DOM and
silicate instances, optical coefficients, background conventions and initial
conditions as appropriate. Use full CNP for the three DOM classes in this
example. The fragment covers C, N, P and opal with iron disabled.

| Class | k20 (day⁻¹) | Q10 | Example rm (m/day) | Bed pool | MUSE C/N/P |
|---|---:|---:|---:|---|---|
| G1 | 0.066 | 2.6 | 5 | Q_G1 | OMf / ONf / OPf |
| G2 | 0.0018 | 4 | 2 | Q_G2 | OMm / ONm / OPm |
| G3 | 0.000063 | 3 | 1 | Q_G3 | OMs / ONs / OPs |
| G4 | 0 | 1 (unused) | 0.5 | Q_G4 | OMr / ONr / OPr |

The rates are MUSE defaults. The sinking speeds are illustrative, with no
calibration implied. Set `rm` per particle. FABM uses negative vertical movement
for downward transport and ERSEM uses positive `rm`. With `ndeposition: 1`
the existing stress-dependent deposition goes entirely to the paired Q pool.

### Hydrolysis

Set `gclass` to 1–4. Couple `RP`, `R1` and `R3` to whole instances. For each
element X in c, n, p the daily loss is

    H_X = k20 * ok_theta(T, q10) * max(X, 0)
    ok_theta(T, q10) = q10 ** ((T - 20) / 10)

Carbon remains in mg C and nutrients in mmol per m³. Each stock is processed
independently, including N or P remaining at zero C. FABM receives rates per
second through the model's 86400 s time unit. The `rate` diagnostic is
hydrolysed carbon in mg C m⁻³ day⁻¹. There is no oxygen dependency, high
temperature cut-off, respiration, nutrient mineralisation or alkalinity flux.
Nonzero `k_oxidation` and nonzero G4 `k20` are errors. Optional overrides
`k20` and `q10` must match the bed's `pp%k_g` and `pp%q10_g`. The G1
sensitivity values are 0.01 and 0.035 day⁻¹.

The by-product fraction `b` defaults to zero. R3 receives `b * H_X` and R1
receives the remainder for C and, with `isw_dom_cnp: 1`, also N and P.
With the default `isw_dom_cnp: 0`, R3 carries C only and all N/P go to R1.
R2 receives no hydrolysate. This split accounts for the entire loss. Keep
B1's respiration-linked persistent product separate (`frR3` stays at the
step-5 staging value 0.01). Use the same `b` across classes and `pp%b_g`
in coupled experiments. Positive bed `b_g` requires `MUSE_DOM_CNP`.

For opal, link `RPs` to the same particle's s and `N5s` to dissolved Si.
Omit both on particles without opal. By default Si follows the organic rate
and goes only to N5. As in `pom_decay`, `si_separate: true` selects the
independent law with `k_dis_si` (default 0 day⁻¹), `q10_si` (2), `Tref_si`
(20 °C) and multiplier `max(0, 1 - N5s/si_sat)` when `si_sat > 0` (default
0, disabled). This allows opal dissolution even on inert organic G4.

### Route production once

1. Replace the R4, R6 and R8 **instances** with `ersem/pom_router` as in the
   fragment. Existing interior writers can retain `RP: R6`, `RP: R4`,
   `RPs: R6/s` or other corresponding links. Use `composition: cnp` (default)
   or `cnps` to match those links. Each router needs four distinct real
   targets G1–G4. Several producers can share one router.
2. Remove the old POM decay instances. Leave particle `k1` at zero. Set
   B1 `nRP: 0` and remove its RP substrate couplings and sRP rates. Move
   stock readers such as a zooplankton `prey9: R6` to actual POM classes
   according to the food web, for example `prey9: POM_G1` for fresh detritus
   alone. Review any grazing of G4 separately. Hydrolytic inertness does
   not prevent a configured grazer from consuming it.
3. Merge [the phytoplankton patch](pom_gclass_phyto.yaml) into each sinking
   primary producer. Omit qxs entries on non-siliceous producers. Remove the
   old Q6/Q1/Q7 targets and shares. Target 1 gets the remainder, 0.65.
   Direct deposition bypasses the water routers. In-water lysis still
   supplies the router via RP.
4. Initialize and transport only the actual POM states. For setups requiring
   explicit initialization, supply all constituents and initialize every
   Q receiver to zero. Replace old restart, boundary and loading fields
   before using the new state layout. Split a known source's C, N, P and
   associated Si once using the same row for every element.

| Source | f_G1 | f_G2 | f_G3 | f_G4 |
|---|---:|---:|---:|---:|
| Fresh phytodetritus and local detrital production (default) | 0.65 | 0.20 | 0.10 | 0.05 |
| Land | 0.15 | 0.35 | 0.25 | 0.25 |
| STP | 0.75 | 0.20 | 0.03 | 0.02 |

The four fractions are validated per router. FABM sums each zero-content
collector's interior sources in `X_sms_tot` per second. In the same derivative
evaluation the router credits each class its share. The sum of those credits
equals the producer loss. There is no extra tracked mass, integration delay,
legacy sinking or assumption about the solver step. This interface is for
**interior source terms only**. It cannot supply a prey stock, receive
transport or intercept surface or bed fluxes. For river and STP files write
the weighted inputs directly to POM_G1…POM_G4. For distinct interior source
models use separate routers with the corresponding rows. Do not split inputs
already classified by their source. A mixed legacy initial stock needs an
explicit choice of provenance or a documented mixture.

## Box and MUSE

The box driver at FABM `ad265898` already accepts explicit names. No driver
edit is needed. In a fresh build use `-DFABM_BOX_MUSE=ON -DMUSE_DOM_CNP=ON`
and append `-DMUSE_GCLASS` to **CMAKE_Fortran_FLAGS** for the engine and both
clients. It is a preprocessor definition, and even defining it as zero
enables the new layout. Omit the definition for legacy builds. With both
features the bed has 59 fields. Follow the bed restart and §7a instructions
in the MUSE document. For shared kinetics use `pp%g_direct=.false.`,
`pp%k_r=0`, `cpar%k_aut=0` and matched rates and split.

Merge [the namelist entries](pom_gclass.nml) into the existing `&box_muse`
group, replacing its old deposition lists. The reference pattern is
`box-ersem/config/fabm_pft5_muse.yaml` and `config/muse_bay.nml`.
Retain unrelated entries such as bL2 → CaCO3 if active, appending their
indices after 16. Do not leave old second or third targets in those columns.
The example keeps fresh-solid resuspension directed to G1. All particulate
Si goes to the one bed bSi pool, so resuspended Si loses provenance and is
assigned to G1 here.

The box harvests the Q states and zeros them at each bed step. It converts
mg C to mmol C once with `dep_scale = 1/12.011`. N, P and Si use 1. The server
looks up `dep_species` by name and adds each amount times its unit fraction
divided by the bed step in days. No second phytodetritus split is applied.
The map is explicit because the box bypasses the tank's automatic defaults.

## Serial gates

On the site with `WORK_DIR` set and sibling FABM, GOTM and MUSE checkouts, run

```bash
module load BaseCPU netcdf-fortran hdf5
PYTHON="$WORK_DIR/miniforge3/envs/xfvcom/bin/python" tests/pom_gclass/run.sh
```

The script uses ifx for the full PyFABM factories at `0873ebf` and in the
working tree. It builds the box and replay clients serially with mpiifx.
The serial reference program reads the example with the box namelist reader,
checks actual MUSE solid names and one-to-one targets, and calls MUSE
`gclass_rates` for comparison with water tendencies. No MPI run is launched.
Pytest covers the shipped water-only configurations, legacy source and
diagnostic bytes, a sealed community, individual class rates, temperature,
split and opal cases, routing, vertical movement, deposition and injected
faults. These are process and mapping tests. A coupled bay run still needs
site inputs and the converted initial and boundary fields.

### Verification against 0873ebf

With FABM `ad265898`, MUSE `72c6afff`, ifx 2025.3.2 and the xfvcom Python,
65 step-5 tests passed. The PyFABM tutorial also passed with the new library.
The sealed P1/Z4/Z5/B1 community ran for 100 steps of 0.001 day with
`b = 0.2` and deposition suppressed by stress.

| Check | Result |
|---|---|
| Absolute relative inventory change, C / N / P | 2.98 × 10⁻¹⁶ / 2.03 × 10⁻¹⁶ / 1.75 × 10⁻¹⁶ |
| Maximum relative water vs bed rate difference at 0, 10, 20, 27, 35 and 40 °C | 2.16 × 10⁻¹⁶ or less for G1–G3, G4 loss exactly zero |
| Interior routing | All three source rows and multiple simultaneous writers closed to roundoff |
| Deposition | Four individual sinking speeds, paired Q pools, direct diatom fractions and 16 map entries verified |
| Fault injections | Swapped water classes and misdirected OMm detected, invalid parameters and receivers rejected |
| Legacy identity | All ten existing YAML/YML files unchanged, both shipped water-only L4 cases and six synthetic legacy configurations byte-identical on the tested outputs |

Four additional L4 benthic examples fail at initialization in both revisions
on the same write-only H1/H2 `redox_C_NO3` coupling. No numerical comparison
was possible for those cases. GNU Fortran 11.5 compiled the new unit alone
but failed on a pre-existing continued macro in `benthic_bacteria.F90` when
building the full reference library.
