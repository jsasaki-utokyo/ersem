# Explicit water-column DON and DOP in R2 and R3

Set integer `isw_dom_cnp` to **1** on every active model in the table together.
Omission or **0** keeps the legacy water configuration. The switch is local to
each model. The box generator and preflight enforce consistency across models.

| Box instances | ERSEM model | Additional required links |
| --- | --- | --- |
| B1 | bacteria_docdyn | R2n, R2p, R3n, R3p |
| R4_decay, R6_decay, R8_decay | pom_decay | R2n, R2p, R3n, R3p |
| P1, P2, P4, P5, P6, P1A | primary_producer | R2n, R2p |
| Z4 | mesozooplankton | R2n, R2p |
| Z5, Z6 | microzooplankton | R2n, R2p |

The t58m1i box has 13 switches and 34 added links. If another configuration
includes P3 as a primary producer, give it the same edits as P1.
Keep R1 as `cnp` and change R2 and R3 together from `c` to `cnp` in
`ersem/pelagic_base`. Keep the carbon backgrounds. Leave `k1` and deposition
off in all three DOM pools, with no implicit quotas or kinetic products.
The interior/bottom/surface counts go from 67/12/0 to 71/12/0 with the same
five conserved quantities. Use explicit IC, river, sewer and OBC fields for
R2_n, R2_p, R3_n and R3_p. Units are mg C m⁻³ and mmol N or P m⁻³.
The existing 50-species bed exchanges only R1. Keep alternative bacteria,
seagrass and independent dom_decay out of this configuration.

## B1

Both oxygen paths use the realised carbon processing rate for each donor's
prognostic N and P. With `isw_dom_proc: 0` (5a) the multipliers are
`sugB1`, `sugB1*rR2` and `sugB1*rR3`. A nonpositive turnover cap disables
both DOM and cap-normalized POM uptake in CNP mode. With
[`isw_dom_proc: 1` (5c)](b1_5c.md) each positive DOC stock uses its own
`k_L`, `k_SL` or `k_R` times the temperature and aerobic factors. Empty DOC
classes have zero processing in 5c. Neither calculation divides by DOC.
For inert R3 use `rR3: 0.0` in 5a and `k_R: 0.0` in 5c. Keep `denit: 0`
with any nonzero `o2law_mask` or with 5c. The latter also requires zero POM uptake.

* Mortality, including mask-8 withheld maintenance, goes to R1 at cell
  composition. Independent `sR1N1` and `sR1N4` remineralization stays in R1.
* Persistent carbon is `frR3 * rraB1` in 5a and the existing kernel product
  in 5c. Keep `frR3: 0.01` for staging. The R2 fraction `alpha_SL` is in
  [0, 1]. Its untuned CNP default is 0.5 (provisional, no source). Use 0 for
  all-R3, also the original 5c default with CNP disabled.
* Quota-stress overflow goes entirely to R2. Its independent
  `overflow_qn` and `overflow_qp` use the nutrient-poor exudate values below
  as a provisional proxy for B1 (provisional, no source). Set both to zero
  for carbon-only overflow. This leaves persistent production enabled.

| Persistent receiver | Molar C:N:P | N and P quotas in mmol per mg C | Proxy |
| --- | --- | --- | --- |
| R2 | 209:19:1 | (19, 1) / (209 × 12.011) | [Liang et al. 2023, Table 6](https://doi.org/10.1029/2023GB007788) |
| R3 | 759:45:1 | (45, 1) / (759 × 12.011) | [Foreman et al. 2019, Fig. 5](https://doi.org/10.1002/lom3.10312) |

Applying ocean class compositions to bacterial products is provisional, no source.
For each element separately, budget one day of current B1 stock after mortality
and positive inorganic release. Exclude background and anticipated uptake.
If persistent demand exceeds this nonnegative budget, multiply both class
requests by available/demand. Overflow receives at most the remainder. Keep
the carbon fluxes unchanged. Debit B1 for exactly the nutrients credited to DOM.

Gross diagnostics are `fR2B1n`, `fR2B1p`, `fR3B1n`, `fR3B1p` for uptake and
`fB1R2n`, `fB1R2p`, `fB1R3n`, `fB1R3p` for release. Subtract `overflow_c`,
`overflow_n`, `overflow_p` from the corresponding R2 release to isolate
persistent production. Flux diagnostics use the stock units per day.

## Producers, grazers and particles

For phytoplankton the gross exudate carbon is `(seo + sea) * cP`.
Each nonnegative quota below multiplies that same carbon flux.

| Parameter | Default in mmol per mg C | Molar proxy |
| --- | --- | --- |
| `exud_qn` | 1 / (21.6 × 12.011) | C:N 21.6, high molecular weight DOM, [Biddanda & Benner 1997, Table 5](https://doi.org/10.4319/lo.1997.42.3.0506) |
| `exud_qp` | 1 / (300 × 12.011) | C:P approximately 300, diatom treatments, [Conan et al. 2007, Fig. 5](https://doi.org/10.4319/lo.2007.52.2.0753) |

The pairing is provisional, no source. Set both to zero for carbon-only excretion.
For each element X the maximum additional debit in mmol m⁻³ d⁻¹ is

```text
max(0, (X - q_min * cP) / 1 day - sdo * X - max(0, -net_inorganic_uptake_X))
```

Use prognostic stocks and `qnlc` or `qplc`. The floor reserves nutrients for
current biomass and existing losses. Neither positive uptake nor background
funds excretion. This is a rate guard on the additional flux. It cannot enforce
a minimum quota against all other processes or arbitrary integration steps.
Diagnostics `exud_cut_n` and `exud_cut_p` record requested minus realized
release. Carbon excretion is unchanged.

With `docdyn: true`, dissolved lysis stays in R1. The `exc_R1` share of
excretion takes the same realized exudate quotas as the remainder going to R2.
With `docdyn: false`, `R1R2` partitions combined dissolved lysis and excretion
for all three elements. Read the actual deliveries in `fPIR1c/n/p` and
`fPIR2c/n/p` (e.g. `fPIR2n`). Both zooplankton models partition their existing
dissolved N and P totals by the carbon split `R1R2`, even when that fraction is 1.

POM autolysis transfers `f_Gi * k_aut_eff * RP_X` for each element. The
existing 0.65/0.25/0.10 split is a modeling assumption adapted from sediment
G classes. Fractions must be nonnegative and sum to one. Keep the reference
`k_autolysis: 0.15` and `k_oxidation: 0.01` per day. Each decay instance needs
its own RPc/RPn/RPp, all nine DOM links and O2o, O3c, N4n and N1p. Direct
oxidation still returns DIC, ammonium and phosphate with the same alkalinity
effect. Retain RPs and N5s on R6_decay and R8_decay.

## Box YAML fragment

Merge these fields into the existing t58m1i instance mappings. Retain all other
keys, including R1c/R1n/R1p → R1/c, R1/n, R1/p, R2c → R2/c and, for B1 and
the three decay instances, R3c → R3/c. The example uses inert R3 in 5a.
Initial N and P illustrate the class ratios at 12 mg C m⁻³. Supply the matching
spatial fields separately. The box tool `analysis.gclass.make_cnp_yaml` with
`--enable --initial initial.yaml --zero-rr3` generates these links and switches
from the legacy configuration.

```yaml
instances:
  R2:
    parameters:
      composition: cnp
    initialization:
      n: 0.0908258339
      p: 0.00478030705
  R3:
    parameters:
      composition: cnp
    initialization:
      n: 0.0592342395
      p: 0.00131631643
  B1:
    parameters:
      isw_dom_cnp: 1
      alpha_SL: 0.5
      frR3: 0.01
      rR3: 0.0
    coupling:
      R2n: R2/n
      R2p: R2/p
      R3n: R3/n
      R3p: R3/p
  P1:
    parameters:
      isw_dom_cnp: 1
    coupling:
      R2n: R2/n
      R2p: R2/p
  P2:
    parameters:
      isw_dom_cnp: 1
    coupling:
      R2n: R2/n
      R2p: R2/p
  P4:
    parameters:
      isw_dom_cnp: 1
    coupling:
      R2n: R2/n
      R2p: R2/p
  P5:
    parameters:
      isw_dom_cnp: 1
    coupling:
      R2n: R2/n
      R2p: R2/p
  P6:
    parameters:
      isw_dom_cnp: 1
    coupling:
      R2n: R2/n
      R2p: R2/p
  P1A:
    parameters:
      isw_dom_cnp: 1
    coupling:
      R2n: R2/n
      R2p: R2/p
  Z4:
    parameters:
      isw_dom_cnp: 1
    coupling:
      R2n: R2/n
      R2p: R2/p
  Z5:
    parameters:
      isw_dom_cnp: 1
    coupling:
      R2n: R2/n
      R2p: R2/p
  Z6:
    parameters:
      isw_dom_cnp: 1
    coupling:
      R2n: R2/n
      R2p: R2/p
  R4_decay:
    parameters:
      isw_dom_cnp: 1
    coupling:
      R2n: R2/n
      R2p: R2/p
      R3n: R3/n
      R3p: R3/p
  R6_decay:
    parameters:
      isw_dom_cnp: 1
    coupling:
      R2n: R2/n
      R2p: R2/p
      R3n: R3/n
      R3p: R3/p
  R8_decay:
    parameters:
      isw_dom_cnp: 1
    coupling:
      R2n: R2/n
      R2p: R2/p
      R3n: R3/n
      R3p: R3/p
```

## Verification

Run `PYTHON=/path/to/xfvcom/bin/python tests/dom_cnp/run.sh` with FABM in
`../fabm` or set `FABM_ROOT`. Both PyFABM builds are serial. Set
`DOM_BASE_REF=849da03` to pin the baseline after HEAD changes.
The tests compare source and diagnostic bytes against HEAD, integrate a sealed
cell with independent elemental totals, check gross and net routing, and swap
nutrient links to exercise failures that a total budget alone misses.
