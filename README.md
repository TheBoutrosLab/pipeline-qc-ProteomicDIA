# pipeline-qc-ProteomicDIA

![DIA QC workflow schematic](img/flow-diagram.svg?raw=true)

This Nextflow DSL2 pipeline collects quality-control metrics from a completed `metapipeline-ProteomicDIA` cohort. It summarizes each sample's mzML or original Bruker `.d` acquisition, unfiltered MSFragger search idXML, and final filtered idXML; the selected protein-inference route; the cohort EasyPQP library; and the final DIA-NN or OpenSWATH report. It also writes an interactive 3D MS1 peak map for each acquisition.

## How to run

1. Initialize Git submodules with `git submodule update --init --recursive`.
2. Copy [config/template.config](config/template.config) to a run-specific config and set all input paths, `inference_route`, `quantitation_method`, `dataset_id`, and `output_dir`.
3. Run with Nextflow 24.10.6 and the v1 syntax parser:

   ```bash
   export NXF_VER=24.10.6
   export NXF_SYNTAX_PARSER=v1
   nextflow run . -c /path/to/qc.config -profile apptainer
   ```

The `standard` and `docker` profiles use Docker. The `apptainer` profile uses Apptainer. All OpenMS processes use `ghcr.io/theboutroslab/pyopenms:3.7.0`, including those that read original Bruker `.d` acquisitions. The HTML plot uses `multiqc/multiqc:v1.35`, which provides Plotly. Set `work_dir` to scratch storage when processing large acquisitions.

## Inputs

Three CSV manifests identify the same set of samples. The mzML manifest has one row per acquisition, keyed by `(sample_name, fraction_id)`; search and filtered idXML manifests have one row per sample. Fraction IDs are nonempty strings; numeric labels such as `1` and `2` are typical. Paths may be absolute or relative to the CSV directory.

**mzML CSV** (`mzml_csv`):

```csv
sample_name,fraction_id,path
sample_01,1,/data/sample_01_fraction_1.mzML
sample_01,2,/data/sample_01_fraction_2.mzML
sample_02,1,/data/sample_02_fraction_1.mzML
sample_02,2,/data/sample_02_fraction_2.mzML
```

For Bruker data, keep `path` pointed at the reconstructed mzML used for search and DIA-NN run-name matching, and add `acquisition_path` for the original `.d` directory:

```csv
sample_name,fraction_id,path,acquisition_path
hela_01,1,/data/hela_01_reconstructed.mzML,/data/hela_01.d
```

Acquisition and MS1 QC use `acquisition_path` when present; otherwise they use `path`. The `.d` directory must be accessible in the container.

**Unfiltered search idXML CSV** (`search_idxml_csv`):

```csv
sample_name,search_engine,idXML
sample_01,MSFragger,/data/sample_01_MSFragger.idXML
sample_02,MSFragger,/data/sample_02_MSFragger.idXML
```

**Final filtered idXML CSV** (`filtered_idxml_csv`):

```csv
sample_name,idXML
sample_01,/data/sample_01_MSFragger_filter.idXML
sample_02,/data/sample_02_MSFragger_filter.idXML
```

**Optional PSM feature CSV** (`psm_features_csv`):

```csv
sample_name,search_engine,route,fraction_id,path
sample_01,MSFragger,MSBooster,1,/data/validation/sample_01/MSBooster/output/engine_MSFragger/run_01-fraction_1_edited.pin
sample_02,MSFragger,PSMFeatureExtractor,,/data/validation/sample_02/OpenMS-3.5.0/output/sample_02_MSFragger_featureExtracted.idXML
```

`route` is `MSBooster` or `PSMFeatureExtractor`. The manifest is optional; omit the parameter or use a header-only CSV when the validation run did not publish feature files. List one row per published file. The `fraction_id` is required to distinguish fraction-level MSBooster PIN files and may be blank for a sample-level PSMFeatureExtractor idXML. Feature samples must appear in the mzML manifest. Paths may be absolute or relative to the feature CSV.

The search CSV can be the metapipeline's `validation.csv`. Create the filtered CSV from the final validation outputs; the metapipeline does not currently publish it. Sample names must be unique in the search and filtered CSVs and cover exactly the samples in the mzML CSV. Duplicate `(sample_name, fraction_id)` pairs are rejected.

| Parameter | Description |
| --- | --- |
| `dataset_id` | Cohort identifier used in the output path and metric filenames. |
| `mzml_csv` | Per-sample reconstructed mzML path and optional original acquisition path. |
| `search_idxml_csv` | Unfiltered MSFragger search idXML manifest. |
| `filtered_idxml_csv` | Final filtered validation idXML manifest. |
| `psm_features_csv` | Optional published MSBooster PIN or PSMFeatureExtractor idXML manifest. |
| `inference_route` | `ProteinProphet`, `Fido`, `Epifany`, or `ProtLoom`. |
| `protein_groups` | Cohort ProteinProphet or Epifany idXML; cohort Fido groups JSON; or a ProtLoom CSV described below. |
| `library_tsv` | Published cohort EasyPQP library TSV. |
| `export_summary_tsv` | Validation EasyPQP export summary TSV with `metric,count` columns. |
| `quantitation_method` | `DIA-NN` or `OpenSWATH`; identifies the method in `source_process` and the output path. |
| `quantitation_report` | Final aggregated report TSV from the selected quantitation method. |
| `output_dir` | Root directory for QC results. |
| `work_dir` | Optional Nextflow work directory. |
| `pyopenms_version` | Lab pyOpenMS image tag. Defaults to `3.7.0`. |
| `max_scans` | Maximum MS1 scans per figure. Defaults to `350`. Set to `0` to use all scans. |
| `docker_image_plotly` | Plotly image; default `multiqc/multiqc:v1.35`. |
| `base_resource_update` | Optional process CPU and memory overrides. |

ProteinProphet and Epifany use their cohort idXML outputs. Fido uses its cohort `*-Fido-groups.json`. For ProtLoom, set `protein_groups` to a CSV that points to the per-sample `*_groups.tsv` files produced by the cohort inference run:

```csv
sample_name,groups_tsv
sample_01,/data/validation/sample_01/ProtLoom-0.2.3/output/sample_01_groups.tsv
sample_02,/data/validation/sample_02/ProtLoom-0.2.3/output/sample_02_groups.tsv
```

For an existing DIA-NN run, replace `diann_report` in its QC config with `quantitation_report` and set `quantitation_method = 'DIA-NN'`. For OpenSWATH, set `quantitation_method = 'OpenSWATH'` and point `quantitation_report` to the published `output/OpenSWATH/<dataset_id>-report.tsv`.

## Pipeline steps

| Process | Input | Result |
| --- | --- | --- |
| `summarize_mzML` | One mzML or Bruker `.d` acquisition per sample/fraction | Acquisition duration, scan counts and rates, MS1 intervals, MS2 scans per interval, and TIC. |
| `extract_MS1_matrix` | One mzML or Bruker `.d` acquisition per sample/fraction | Bounded RT, m/z, and intensity matrix plus selection metadata. |
| `plot_MS1_landscape` | MS1 matrix and metadata | Offline interactive 3D stick spectrum in HTML. |
| `summarize_search_idXML` | One unfiltered search idXML per sample | Candidate counts; one finite-score top hit per identification record; search scores, precursor charges, and precursor mass error. |
| `summarize_filtered_idXML` | One final filtered idXML per sample | Counts, scores, and distinct peptide sequences across all retained PSMs. |
| `summarize_PSMFeatures` | One published MSBooster PIN or PSMFeatureExtractor idXML | Target/decoy feature counts and distributions, with mass-error and RT-deviation summaries when available. |
| `summarize_ProteinGroups_*` | One selected inference route | Cohort protein-group counts, sizes, and probabilities when available. |
| `summarize_EasyPQP_library` | Library and export summary | Cohort transition, precursor, peptide, and export counts. |
| `summarize_quantitation_report` | Final aggregated DIA-NN or OpenSWATH report | Quantified precursor and protein-group counts and log10 quantity distributions at the report's measurement level. |
| `collect_QCMetrics` | All stage metric TSVs | Combined QC metric table. |

The MS1 matrix contains up to 120 of the strongest positive peaks per selected MS1 scan within m/z 300–1200. By default the figure uses up to 350 scans spaced evenly across the acquisition. When sampling, it includes both endpoints unless `max_scans` is 1, which selects the middle scan. Set `max_scans = 0` to use all MS1 scans. All scans can produce a larger, slower HTML figure. Acquisition QC always uses the full set of spectra. The HTML embeds Plotly and works offline. The plot colors encode within-sample log-intensity percentiles: yellow (0–25), orange (25–50), red (50–75), purple (75–95), and blue (95–100). Colors therefore do not represent the same absolute intensity across samples. Continuous-value metric summaries include nonmissing and missing counts and the 5th, 25th, 50th, 75th, and 95th percentiles. PSM feature summaries use actual PIN columns or OpenMS `extra_features` metadata: `deltamass`, `dm`, `absdm`, RT delta/difference fields, and spectral angle, entropy, correlation, or cosine fields when present. The original feature name is retained in `metric_name`. `deltamass` is an m/z difference; when `CalcMass` is present, the pipeline also reports signed and absolute error in ppm. Other source feature units are left blank unless established by the source. An absent optional RT or spectral feature produces no metric rows. Target and decoy are summarized separately alongside all PSMs. Feature-derived mass error is labeled by `source_process` and remains distinct from the raw-search precursor mass error.

The merged table uses `group=all` for acquisition, protein inference, library, and quantification metrics. Identification and PSM-feature distributions also use `target`, `decoy`, and `unknown`; raw precursor-charge categories use `all:zN`, `target:zN`, `decoy:zN`, or `unknown:zN`. DIA-NN contributes sample-level precursor and protein-group rows with a blank `fraction_id`, even for fractionated acquisitions. OpenSWATH uses `Fraction.ID` for precursor counts and quantity distributions, while protein-group counts and quantities are deduplicated per sample and have a blank `fraction_id`. The `source_process` column records `DIA-NN` or `OpenSWATH`. TIC is the sum of recorded intensities in each nonempty spectrum; empty spectra contribute to `total_ion_current_missing_count`, and percentile rows use `unit=intensity`. A required distribution whose source field is absent has seven `status=unavailable` rows; absent optional source features produce no rows.

Bruker MS1 extraction selects frames from instrument metadata before decoding peaks. Acquisition QC visits every spectrum emitted by OpenMS, including each MS2 isolation window, and keeps only retention time, MS level and TIC. The default image includes `BrukerTimsFile.transform()` and the `load_ms2`, `frame_id_min` and `frame_id_max` configuration fields. The reader uses `transform()` when available and otherwise reads bounded frame ranges. The two processes log their read mode and report an error if required bindings are missing.

If either acquisition process exits with code 137, its retry requests up to twice the previous memory allocation, subject to the effective memory ceiling and retry budget. The log reports when either limit prevents another attempt.

## Outputs

Results are published under `<output_dir>/qc-ProteomicDIA-<version>/<dataset_id>/`:

| Output | Description |
| --- | --- |
| `output/<dataset_id>_QC_metrics.tsv` | Combined long-form QC table. |
| `output/mzML/<sample_name>/<fraction_id>/<sample_name>_<fraction_id>_mzML_metrics.tsv` | Per-fraction acquisition metrics. |
| `output/mzML/<sample_name>/<fraction_id>/<sample_name>_<fraction_id>_MS1_matrix.tsv` and `.json` | Selected MS1 peaks and selection metadata. |
| `output/mzML/<sample_name>/<fraction_id>/<sample_name>_<fraction_id>_MS1_landscape.html` | Interactive MS1 figure. |
| `output/search_idXML/<sample_name>_search_idXML_metrics.tsv` | Unfiltered search metrics. |
| `output/filtered_idXML/<sample_name>_filtered_idXML_metrics.tsv` | Final filtered identification metrics. |
| `output/PSMFeatures/<sample_name>/<fraction_id-or-all>/<sample_name>_<search_engine>_<route>_<fraction_id-or-all>_PSMFeatures_metrics.tsv` | Optional feature metrics for one published file. |
| `output/ProteinGroups/<dataset_id>_ProteinGroups_metrics.tsv` | Cohort inference metrics. |
| `output/EasyPQP/<dataset_id>_EasyPQP_metrics.tsv` | Library and export metrics. |
| `output/DIA-NN/<dataset_id>_DIANN_metrics.tsv` | DIA-NN quantitation metrics. |
| `output/OpenSWATH/<dataset_id>_OpenSWATH_metrics.tsv` | OpenSWATH quantitation metrics. |
| `log-*/nextflow-log/` | Nextflow trace, timeline, report, and effective parameters. |

Each metric row records `dataset_id`, `layer`, `source_process`, `sample_name` (empty for cohort metrics), `search_engine`, `fraction_id`, `metric_name`, `group`, `value`, `unit`, `status`, and `source_file`. The stable `layer` values are `acquisition`, `raw_identification`, `psm_features`, `validated_identification`, `protein_inference`, `spectral_library`, and `quantification`. `source_process` identifies the feature extractor or quantitation method where applicable; absent feature values use `status=unavailable` rather than zero. Programmed LC gradient duration is not derived from these inputs.

## Testing

The UCLA nf-test suite has integration cases for ProteinProphet (multi-fraction), Fido, Epifany, ProtLoom, and HeLa dia-PASEF. The ProteinProphet case uses six fractionated *E. coli* mzML files; Fido, Epifany, and ProtLoom use two unfractionated files and their route-specific outputs. Set `TEST_DATA_DIR` in a local `.env` file using [`.env-template`](.env-template), then run a case inside a Slurm job:

```bash
bash test/run-nftest.sh test-integration-ProteinProphet
```

See [test/README.md](test/README.md) for the other case names and test-data layout. These tests require the lab's external metapipeline outputs; they are not self-contained fixtures. The ProteinProphet case uses the final aggregated DIA-NN report, so its quantification metrics are sample-level.

The self-contained quantitation reader check covers DIA-NN and both unfractionated and fractionated OpenSWATH reports:

```bash
bash test/test-quantitation-report.sh
```

## License

The code in pipeline-qc-ProteomicDIA is licensed under the
BSD 3-Clause License (`BSD-3-Clause`). See [LICENSE](LICENSE) for the terms.

Shared code and third-party tools retain their respective licenses.

Copyright (C) 2026 Sanford Burnham Prebys Medical Discovery Institute ("Boutros Lab")
