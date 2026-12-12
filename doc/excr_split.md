# Primary producer excretion under dynamic DOC routing

Set `exc_R1` in the `parameters` of each `ersem/primary_producer` instance.
It is a dimensionless fraction in [0, 1] and defaults to zero. For example,

```yaml
docdyn: true
exc_R1: 0.5
```

With `docdyn: true`, let `E = (seo + sea) * cP` be the combined stress and
activity excretion flux. The destination diagnostics (mg C m⁻³ d⁻¹) are

- `fPIR1c = (1 - pe_RP) * sdo * cP + exc_R1 * E`
- `fPIR2c = (1 - exc_R1) * E`

Dissolved lysis stays in R1. Excretion carries carbon only, so changing
the split leaves R1 nitrogen and phosphorus fluxes unchanged. Total carbon
loss from the producer is calculated before the split. With a nonzero
fraction, `fPIR2c` measures only the excretion reaching R2.

Omitting `exc_R1` or setting it to zero preserves the legacy calculation.
With `docdyn: false`, `R1R2` partitions the combined dissolved production
and a nonzero `exc_R1` is rejected.

## Sealed cell regression

From the ERSEM root, run `PYTHON=/path/to/python tests/excr_split/run.sh`.
The script builds two serial PyFABM libraries using the sibling FABM checkout
(override with `FABM_ROOT`). It compares the working producer against the
one in `HEAD` (override with `EXCR_BASE_REF`), checks source and diagnostic
bytes at zero, and tests carbon closure, routing and invalid parameters.
