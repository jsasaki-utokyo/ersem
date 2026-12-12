# Shared organic matter kernel

jsasaki 2026-12-12: G-class step 1

`src/organic_kernel.F90` contains pure Fortran 2008 procedures. Its local
`rk = selected_real_kind(13)` matches FABM precision without importing FABM.
The module is built with ERSEM and has no model callers yet.

## Rates and units

Convert ERSEM organic carbon with `ok_mg_to_mmol_c` on entry, dividing mg C by
12.011 mg C per mmol (`ersem_shared`, `src/shared.F90:17`). Multiply organic
tendencies by 12.011 on return. DIC stays in mmol C. Time is in days.

- `ok_theta` returns `Q10^((T − Tref)/10)`, defaulting to 2.03933 and 20 °C.
- `ok_pathway_factors` takes nonnegative phase concentrations in mmol m⁻³
  (dissolved O₂, NO₃ and SO₄, solid-phase Fe³⁺). Negative inputs are clipped to
  zero. In that order, multiply Fe³⁺ by `fe3_red` and set disabled entries to zero.
  Water sets `par%enabled(3) = .false.`, eliminating Fe reduction and Fe inhibition.
- For effective concentrations `q`, let `Aᵢ = qᵢ/(Kᵢ + qᵢ)` and
  `Iᵢ = Kinᵢ/(Kinᵢ + qᵢ)`. The competing factors are
  `F = (A₁, A₂ I₁, A₃ I₁ I₂, A₄ I₁ I₂ I₃)` and `f = F/max(1, sum(F))`.
  `ok_extents` gives `rᵢ = k C θ fᵢ acc_facᵢ` in mmol C m⁻³ d⁻¹ on the donor's
  volume basis (bulk for sediment). A sum below one leaves carbon in the donor.

## Accounting for a step

`ok_product_split` partitions processing U into growth `G = Y U`, respiration
`R = (1 − Y) U/(1 + b)` and persistent products `P = b R` split as `α P` and
`(1 − α) P` to SL and R classes. Set Y to zero for 5b. With b also zero, all
processed C goes to DIC as in MUSE D2.

Apply `ok_stoich` to respired C only. Each column gives signed changes per mmol C,
including one DIC and the donor's N and P as NH₄ and PO₄. For DNRA fraction d,
nitrate use is `n = 1/(2d + 1.25(1 − d))`, giving `dn` extra NH₄ and `(1 − d)n`
N₂ in mmol N. TA in meq is `ΔNH₄ − ΔPO₄ − ΔNO₃ − 2ΔSO₄ + 2ΔFe²⁺`.

Sum acceptor demand rates over donors using `-matmul(s(ok_acceptors,:), R)` for
each donor's four respiration rates. Pass these totals, stocks on the same volume
basis and dt in days to `ok_acceptor_scale`. For positive demand over the step,
the scale is `min(1, stock/(dt demand))` with eight machine epsilons of stock
reserved for rounding. Zero demand gives one. Apply the same pathway scale to
every donor and its associated products. Debit only realised processing.
In water use total sulfate `28240 × salinity / 35 × 1.025 + SO4a` for availability
and kinetics. Book sulfate changes to SO4a and sulfide to H2S
(`src/sulfur_cycle.F90:227–239,305–316`).

## Sources and later callers

- MUSE `docs/MODEL_BASIS.md` §4.13a D2 and `src/sed_network_c.F90` lines 27–55,
  140–158, 189–198 and 213–240 define the reference.
- The s51c6 snapshot in `muse/docs/carb_s10m/rev51/source/src/sed_network_x.F90`
  calls its bundled C routine for OM and DOC (1129, 1230–1232, 3515, 3616–3618).
  The form and constants match current C. Both use K = (3, 30, 50000, 1600),
  Kin = (5, 5, 50000), unit multipliers and `fe3_red = 1`.
  The box file `TB-FVCOM/box-ersem/scratch/t52/t58m1i/2019/muse.nml` uses
  Q10 = 2.03933, DNRA ≈ 0.15, and fast, slow and DOC rates of 0.066,
  0.0000629943 and 0.90379525 d⁻¹ respectively. Its `k_no3_hs` concerns sulfide oxidation.
- `TB-FVCOM/box-ersem/docs/organic_classes_unified_design.md` §§9–11.8 assigns
  the shared laws to `bacteria_docdyn.F90` (5c and the 5a comparison),
  `dom_decay.F90` (5b), and later the temperature law to O₂-independent G1–G4
  hydrolysis in water (`pom_decay.F90`) and bed (step 5).

Run `tests/organic_kernel/run.sh` with gfortran. It compiles a temporary copy of
`$MUSE_ROOT/src/sed_network_c.F90` under the ignored test build directory.
`MUSE_ROOT` defaults to the sibling `muse` checkout.
