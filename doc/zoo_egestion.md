# Nutrient limits on zooplankton egestion

By owner decision, **`1` has been the default for `isw_egest_quota` since
2026-12-13** for both microzooplankton and mesozooplankton. This correctness
fix limits feeding losses of N and P to intake. Omitting the key selects the
corrected law, just like setting it to `1`. The switch accepts only 0 and 1.

To reproduce pre-2026-12-13 results that used the old default, explicitly
set `isw_egest_quota: 0` under **parameters of each feeding instance**.
Merge this example into existing entries.

```yaml
instances:
  Z6:
    model: ersem/microzooplankton
    parameters:
      isw_egest_quota: 0
  Z4:
    model: ersem/mesozooplankton
    parameters:
      isw_egest_quota: 0
```

Set the same key on Z5 if present. No new couplings or diagnostics are needed.

## Reproduction on 8600b1a

The W23 report describes rapid DOC processing that made B1 rich in C relative
to N. The test isolates the grazer by prescribing passive B1 with N/C = 0.002993
(the reported R2 diet) and P/C = 0.0001 (a deliberately P-poor diet).
It uses 10 mg C m⁻³ of B1, 20 °C, oxygen saturation 1, `isw_o2lim=0`,
`c0=0.0033`, `pu=0.4` and `pu_ea=0.5`. This is a one-cell rate experiment.
It does not replay the coupled DOC, sediment or host trajectory.

All source line numbers below refer to **8600b1a**. In
`src/microzooplankton.F90`, lines 142–144 and 311–333 distinguish tracked
stocks from concentrations with background. The ratios use background N/C
0.0126 and P/C 0.000786 from `src/shared.F90:18–19`. Feeding uses
`c = cP + c0` (366–372), even when tracked carbon is zero. Line 401 sets
`ret = (1-pu) * rug * pu_ea`, here 30% of ingested C. The report's lines
460 and 490 correspond to these lines in this fork.

```fortran
fZIRIp = ret*qpc + sd*pP   ! 470
fZIRIn = ret*qnc + sd*nP   ! 505
```

For example, `qnc = (nP + 0.0126*c0)/(cP + c0)`. At zero tracked biomass
the feeding demand per mg C eaten is 0.00378 mmol N and 0.0002358 mmol P.
Both exceed supply. The split returns are debited at 478 and 513.
Even the legacy budget closes because the excess comes out of the animal.

| Tracked stock | Tendency per day, legacy | Tendency per day, switch 1 |
| --- | ---: | ---: |
| Z6 N = 0 | −1.21133e−7 | 0 |
| Z6 P = 0 | −2.09021e−8 | 0 |
| Z6 N = 5.533e−12 | −1.20994e−7 | −2.76650e−13 |
| Z6 P = 1e−13 | −2.08974e−8 | −5.00000e−15 |
| Z4 C = 0 | −2.65929e−5 | 0 |

Stocks are mmol N or P m⁻³ and mg C m⁻³. The two tiny Z6 stocks are
simultaneous with 1e−6 mg C m⁻³. The zero rows start completely empty.
A 10 s Euler step from the tiny stocks crosses both bounds in legacy mode.
With the switch on, only the 0.05 d⁻¹ mortality remains in these two rates.

## Conservative law

For X = N and P separately, let I be total ingestion of X from all prey
(`sum(sprey*preyXP)`), X the tracked stock and q the grazer quota. All
fluxes below are per day. Compute the feeding return E and organic loss L
before allocating either recipient.

```text
E = min(ret * q, I)
M = sd * X
L = E + M
D = L * min(1, pe_R1 * xR1X)
POM = L - D
```

The two sources have separate limits. The gut can pass through at most
what just arrived. It draws **zero** from stored X, even if q includes
background. Mortality uses only the tracked stock. Thus at zero X a nonzero
return is possible only from simultaneous intake. Comparing a daily flux
directly with a stock would silently assume a one-day integration step.
Subtracting L once avoids a negative roundoff remainder when E equals I.
The same D and POM go to `fZIRD{n,p}`, `fZIRP{n,p}` and the receiving pools.
D goes to R1, or to R1 and R2 in proportions `R1R2` and `1-R1R2` with
`isw_dom_cnp=1`. Inorganic returns go to NH₄ and PO₄ and `fZINI{n,p}`.

* **Microzooplankton** retain variable quotas. When both C and background
  are zero, feeding and quota demand are zero. Excess excretion A is still
  `stempX * max(0, X - qmax*C)` (475, 510). The grazer gains `I-L-A`,
  bounded below by `-(sd+stempX)*X`. Prey lose I, organic pools gain L and
  inorganic pools gain A. Other predation, including self-grazing, debits
  the prey's tracked stock proportionally. The law imposes no new minimum
  nutrient quota for C assimilation. A very poor diet can therefore sustain
  C gain while all ingested N or P passes through.
* **Mesozooplankton** have fixed quotas and track only C (161). Feeding uses
  background C (390, 432–471). The old returns at 535–561 could exceed
  intake, making the quota adjustment at 599–606 drive even empty Z4
  negative. Here `X = q*C`, so M is `rd*q`. Let `S_X = I-L` and U be
  net C before quota adjustment. Retain `G = min(U, S_N/qnc, S_P/qpc)`.
  Return `U-G` to particulate C and `S_X-G*q` to inorganic X. Computing G
  directly preserves tiny net rates when almost all C is returned. At
  zero C all three candidates are nonnegative. The winter branch (629–695)
  uses tracked C for respiration, excretion and mortality and is unchanged.

Both models evaluate U directly as `pu*rug - rd - rrs` in corrected mode.
This is the original C balance after cancelling feeding returns and activity
respiration. It avoids roundoff losses at zero assimilation. Prey removal,
C partition and respiration laws are unchanged. These bounds assume physical
fractions, nonnegative inputs and positive fixed quotas. They protect the
continuous rate at zero. Finite steps still have to resolve stock-dependent
losses. No state repair, clipping or timestep change is applied.

## Other paths reviewed

| Path in src | Finding on 8600b1a |
| --- | --- |
| `benthic_fauna.F90` Y2, Y3 and Y4 | All three use this module. Background C scales feeding (421–452). Gross food N/P times `pudil*pue` gives faecal N/P for each food (505–514, 601–626), including detritus with `pueQ`. Both waste routes use gross minus net. For fractions in [0,1], intake covers faeces. Mortality uses tracked C (649–667). Excess excretion follows fixed-quota growth and is split between layers (671–702). |
| `seagrass.F90` optional grazing | Plant N/C and P/C come from tracked above-ground stocks (980–981). The same ratios apply to plant removal, respiration returns and faeces (1349–1383). |
| `bacteria.F90`, `bacteria_docdyn.F90` | Background ratios regulate exchange. Excess release uses tracked C and mortality uses tracked N/P (285–332, 665–728, 1003–1066, 1177–1206). Explicit DOM products have their own stock budget (379–393). |
| `benthic_bacteria.F90` | Food losses use food nutrients (555–557, 628–664, 783–784). Quota times gross C determines inorganic uptake demand (566–569). Mortality uses tracked C and excess follows assimilation (704–729). |
| `primary_producer.F90` | Background quotas regulate production (646–686). Nutrient lysis uses tracked stocks and explicit exudation is limited by surplus (1036–1041, 1111–1116, 1183–1198). There is no ingestion-driven grazer loss. |

## Verification

Run from the repository root with sibling FABM (tested at `ad26589`).
The runner builds PyFABM libraries serially under `tests/zoo_egestion/build/`
and runs pytest. Debug builds use ifx with bounds checking. Release builds
use mpiifx with the box host's vectorized depth dimension.

```bash
module load BaseCPU netcdf-fortran hdf5
PYTHON=/octfs/work/G16445/v61021/miniforge3/envs/xfvcom/bin/python tests/zoo_egestion/run.sh
```

With explicit `0` on the current build, the tests compare all interior source
rates and saved grazer diagnostics against 8600b1a byte for byte. The Release
tests compare tendencies and states over 24 steps, checking explicit `0`
against 8600b1a and the omitted key against explicit `1`.

The flux tests check the corrected law with the key omitted and with explicit
`1`. Other tests check C/N/P closure including DIC and implicit Z4 nutrients
and run 12 successive 10 s steps without repair. Cases include single-element
shortages, mixed prey, self-grazing, detritus, rich diets, no food, no
background, zero assimilation, both DOM routes and overwintering.
Fault tests swap R1 and R2 nutrient links. Total mass still closes, so the
independent recipient checks must detect the swap. Invalid switches must
fail at initialization.

As an additional fault check, an isolated build replaced the Z6 N minimum
with `ret*qnc` and the Z4 P minimum with `ret*self%qpc`. Both empty-stock,
poor-diet tests failed in both DOM modes. After one 10 s step the injected
faults gave −1.40201e−11 mmol N m⁻³ in Z6 and −3.07789e−9 mg C m⁻³ in Z4.
