# DIA QC integration tests

The seven UCLA nf-test cases in `nftest.yml` use shared files under `$TEST_DATA_DIR`.
Set this variable to the directory containing `ecoli_dia/` and `hela_diapasef/`.
The CSVs in each test directory expand it before Nextflow reads the inputs.

| Cases (without `test-integration-`) | Dataset | Mode | Acquisitions |
| --- | --- | --- | --- |
| Fido, OpenSWATH-Fido, Epifany, ProtLoom | `ecoli_dia` | `unfractionated` | Two samples, one file each |
| ProteinProphet, OpenSWATH-fractionated-ProteinProphet | `ecoli_dia` | `fractionated` | Two samples, F1–F3 each |
| HeLa-ProteinProphet | `hela_diapasef` | `unfractionated` | One Bruker acquisition |

Within each dataset, the tests read search results from `idXML/search/<mode>/`.
Unfractionated E. coli search files have an additional inference algorithm subdirectory
because the original runs recorded different metadata. Filtered IDs are under
`idXML/filtered/<mode>/<algorithm>/`. MSBooster PIN files are under
`MSBooster/<mode>/<sample>/` because their filenames repeat across samples.

The algorithm directories hold cohort inputs. ProtLoom's `groups.csv` lists both
sample group TSVs in `ecoli_dia/ProtLoom/`. Epifany uses the shared
`ecoli_dia/ecoli_dia_library.tsv` library. The migration record
`$TEST_DATA_DIR/dia-qc-fixtures.tsv` lists the original paths, shared paths and SHA-256
checksums. The tests read the shared files directly.

Load the lab's `nftest` and Nextflow environment, then run inside a Slurm job:

```bash
bash test/run-nftest.sh test-integration-Fido
bash test/run-nftest.sh test-integration-ProteinProphet
bash test/run-nftest.sh test-integration-Epifany
bash test/run-nftest.sh test-integration-ProtLoom
bash test/run-nftest.sh test-integration-HeLa-ProteinProphet
bash test/run-nftest.sh test-integration-OpenSWATH-Fido
bash test/run-nftest.sh test-integration-OpenSWATH-fractionated-ProteinProphet
```

The runner reads a Git-ignored `.env` file with `TEST_DATA_DIR` for these cases. `.env-template` pins
Nextflow 24.10.6 and the v1 syntax parser. It writes work and output to
`/scratch/$SLURM_JOB_ID/<test-case>` and retains them for inspection.
These tests use the pipeline's configured container profile on the cluster.

The `test-integration-HeLa-ProteinProphet` case uses the original Bruker `.d`
directory in `hela_diapasef/Raw/` for acquisition and MS1 QC. Its `mzml.csv` keeps
the diaTracer mzML in `hela_diapasef/reconstructed_mzML/` for sample mapping.
The DIA-NN report's `Run` value is the original Bruker `.d` stem, which the QC reader
maps to `hela_50ng_5_6min` through `acquisition_path`. The default lab image
`ghcr.io/theboutroslab/pyopenms:3.7.0` provides the streaming bindings. For a reader comparison, use the same
OpenMS build and reader settings for streaming and full-load references. Compare scan
IDs and order, levels, window TIC, cycle membership, and selected frame positions.
Use absolute tolerances of 1e-6 s for retention time and 1e-6 Da for m/z and relative
tolerance of 1e-6 for positive intensities and TIC. Check exact zero handling and
repeat with frame ranges that split a cycle.

The local HeLa check used pyOpenMS `3.7.0.dev20261213`. Streaming matched
full load for all 8,822 spectra, including their peak arrays and window TIC.
Compared with pyOpenMS 3.6.0, the acquisition metrics, selected frames,
retention times and intensities matched. The newer OpenMS build uses the
instrument's [`MzCalibration` table](https://github.com/OpenMS/OpenMS/commit/ed96c61ba7a9409869920dfc1dccf965c00523aa).
The plotted m/z values differed by up to 0.00743 Da on this acquisition.

The `test-integration-ProteinProphet` case reads one combined DIA-NN report
from `ecoli_dia/ProteinProphet/` for sample-level quantification metrics.

The `test-integration-OpenSWATH-Fido` and
`test-integration-OpenSWATH-fractionated-ProteinProphet` cases reuse the
corresponding E. coli acquisition, identification, and inference inputs with
small OpenSWATH-format report fixtures. They exercise the full Nextflow route
without requiring a separate OpenSWATH metapipeline run. Run them with
`bash test/run-nftest.sh <test-case>` inside a Slurm job. The local
`bash test/test-quantitation-report.sh` check verifies report metric values,
fraction scope, protein-group deduplication, and existing DIA-NN behavior.
