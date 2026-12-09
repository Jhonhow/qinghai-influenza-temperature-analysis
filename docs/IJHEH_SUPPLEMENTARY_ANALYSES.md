# Supplementary analyses for the IJHEH submission

The code in [`03_robustness_validation/97_ijheh_supplementary_analyses.R`](../03_robustness_validation/97_ijheh_supplementary_analyses.R) documents additional analyses of ambient temperature, altitude and influenza test positivity in Qinghai. These analyses supplement the original models; they do not replace the primary absolute-temperature model.

This script is a code-only release addition. It does not contain influenza surveillance records, the county-week analysis panel, or fitted model objects. Some fitted objects retain the data used to fit them and are not distributable with the code. Contact the corresponding author identified in the manuscript for information about authorised access. Access is subject to the applicable approvals and data-use conditions.

## Software and paths

The supplementary analysis environment recorded R 4.5.1 on Windows x64, with `dplyr` 1.1.4, `dlnm` 2.4.10, `glmmTMB` 1.1.14 and `geepack` 1.3.13. The `lopo` mode additionally calls `reformulas` and `readr`. The recorded environment included `reformulas` 0.4.4; that session did not record a `readr` version.

Run the commands from the root of the code repository. Set `QH_IJHEH_MODEL_DIR` to the **authorised model directory**, not to the repository or to the parent of `reanalysis_v4_t2m_20260825`. If unset, the script looks in `model_outputs/reanalysis_v4_t2m_20260825` relative to the working directory. Set `QH_IJHEH_OUTPUT_DIR` to a separate, writable local output directory. The default is `outputs/ijheh_supplementary_analyses`. Use the same input and output directories for `core` and `lopo`.

| Input path relative to the model directory | Required for | Upstream code and role |
| --- | --- | --- |
| `county_week_panel_v4_t2m_2016_2025.rds` | All modes | `01_data_preparation/04_build_county_week_panel_v4.R`; county-week inputs and weather coverage for reconstruction of exposure histories |
| `confirmatory_anomaly_shape_20260831/confirmatory_anomaly_bundle.rds` | All modes | `02_primary_models/82_confirmatory_anomaly_shape.R`; archived analysis frame, exposure–lag basis, fitted anomaly model and contrasts |
| `result5_temporal_supplement_20260902/conditional_future_interaction.rds` | `time_wald` | `03_robustness_validation/93_temporal_sensitivity.R`; archived future-anomaly model under the original temporal specification |
| `result5_robustness_20260901/lopo_city_01_alt.rds` through `lopo_city_08_alt.rds` | `lopo` | `03_robustness_validation/92_robustness.R`; archived models fitted after omission of each prefecture |

The upstream references identify where the corresponding files were generated. Earlier scripts have additional input requirements and may source other stages. The outputs above are not supplied, and a fresh checkout alone is not sufficient for numerical reproduction. The updated script was checked for syntax and its input-path checks; the models were not refitted for this release preparation.

## Workflow

```sh
Rscript --vanilla 03_robustness_validation/97_ijheh_supplementary_analyses.R --help
Rscript --vanilla 03_robustness_validation/97_ijheh_supplementary_analyses.R --check-inputs core
Rscript --vanilla 03_robustness_validation/97_ijheh_supplementary_analyses.R core
Rscript --vanilla 03_robustness_validation/97_ijheh_supplementary_analyses.R lopo
```

`--check-inputs <mode>` checks that expected input paths exist and are readable. It does not load data, check the contents or fit a model. The analysis itself performs the relevant consistency checks. Run `core` before `lopo`; the latter checks its full-sample contrast against `core_anomaly_contrasts.csv` in the same output directory.

| Mode | Analysis and principal output |
| --- | --- |
| `audit` | Reproduces the archived signed anomaly contrasts at the three altitude anchors without refitting; writes `contrast_reproduction_qa.csv`. |
| `core` | Compares absolute temperatures and anomalies on the same county-weeks under matched specifications; writes `core_*_interaction.csv`, `core_*_contrasts.csv`, `sample_flow.csv` and `common_support.csv`. The fixed contrasts differ by scale and should not be ranked as a direct test of which representation is stronger. |
| `lopo` | Estimates the fixed anomaly contrast after each prefecture is omitted; verifies the archived training fits before using them and writes `leave_one_prefecture/lopo_fixed_contrast_ror.csv` and associated checks. This analysis evaluates sensitivity to omission, not prediction in the omitted prefecture. |
| `gee`, `gee_ar1` | Check convergence of the full-sample two-way fixed-effects GEE under working independence and AR(1), respectively; write `gee_*` diagnostics. Failed fits do not support inference. |
| `fe_logit`, `fe_anchor` | Compare grouped-binomial fixed-effects and hierarchical anomaly estimates on the same informative subset; write the respective `fe_*` contrasts and diagnostics. |
| `time_wald` | Compares observed and future-anomaly interactions under the original temporal specification and under year fixed effects, using Wald tests on the same complete panel; writes `time_wald_tests.csv` and diagnostics. |
| `time` | Alternative likelihood-ratio workflow. This is not the source of the manuscript's year-fixed-effects Wald result. |

Outputs are written locally. Do not add input files, fitted objects or unchecked generated output files to a public repository.
