# Transcription Factor Co-binding Analysis with SMTrackR

An R workflow that extends **SMTrackR** to study transcription factor (TF) co-binding at single-molecule resolution using Single-Molecule Footprinting (SMF) data, with an exploratory analysis of Fiber-seq data.

## Project Information

| | |
|---|---|
| **Author** | Shubhankar Rawat, National Institute of Technology, Warangal |
| **Carried out at** | Department of Biosciences and Bioengineering, Indian Institute of Technology Roorkee |
| **Supervisor** | Prof. Satyanarayan Rao |
| **Programme** | SPARK Internship |
| **Duration** | 19 May 2026 to 5 July 2026 |

## Overview

The project began with a study of the existing SMTrackR workflow for single-TF binding, to identify the changes needed for co-binding analysis. The pipeline was then extended to process **pairs of TF binding sites**. The new functions were developed and validated on processed SMF data and incorporated into SMTrackR.

The co-binding scripts process **dSMF BEDPE read data** and assign states from methylation patterns. They identify binding events, such as transcription factor binding and nucleosome occupancy, and encode the relationship between a **primary** and a **secondary** peak on the same molecule.

## Poster

[![Project poster: Revealing protein-DNA binding dynamics on chromatin using Single-Molecule Footprinting data](poster.png)](Poster_final.pdf)

*Click the poster to open the [PDF version](Poster_final.pdf).*

## Features

- Fragment extension around paired binding sites
- Per-molecule co-binding state assignment
- Molecule ordering by binding state
- Footprint and methylation heatmaps
- Handles large gzip-compressed BEDPE datasets
- Robust to missing values and boundary conditions
- R implementation that reproduces the structured output of the original Python pipeline

## Workflow

```
Processed SMF molecules + paired binding sites
        |
        v
1. Extend fragments
2. Assign co-binding states
3. Order molecules
4. Plot footprints and methylation
```

## Binding States

Each molecule is assigned a state at each of the two sites:

| Code | State |
|---|---|
| 0 | Naked (accessible) DNA |
| 1 | Transcription factor bound |
| 2 | Nucleosome bound |
| 3 | Discarded |

The pair `(primary_state, secondary_state)` is then encoded as a single integer co-binding label.

### Co-binding combinations

| Primary site / Secondary site | Naked | TF | Nucleosome |
|---|---|---|---|
| **Naked** | Naked / Naked | Naked / TF | Naked / Nucleosome |
| **TF** | TF / Naked | TF / TF | TF / Nucleosome |
| **Nucleosome** | Nucleosome / Naked | Nucleosome / TF | Nucleosome / Nucleosome |

- **TF / TF:** both sites are bound by transcription factors on the same molecule.
- **Naked / Naked:** both sites are accessible.
- **Nucleosome / Nucleosome:** both sites are covered by nucleosomes.
- **Mixed:** the two sites are in different states.

## Input Files

Both inputs are gzip-compressed, BEDPE-like files (`.bedpe.gz`).

| File | Contents |
|---|---|
| Main input | Genomic coordinates and read information |
| Verbose input | Per-read details: `mvec` (M/F methylation string) and `bs_seq` (base sequence) |

In `mvec`, **M** marks methylated (accessible) positions and **F** marks footprinted (protected) positions.

## Parameters

| Parameter | Description |
|---|---|
| `lflank` | Left flank size (bp) |
| `rflank` | Right flank size (bp) |
| `lextend` | Left extension (bp) |
| `rextend` | Right extension (bp) |

## Scripts

| Script or function | Purpose |
|---|---|
| `R/extended_fragments_for_cobinding.R` | Extends fragments around the paired sites |
| `R/assign_cobinding_states.R` | Assigns co-binding states to each molecule |
| `R/order_footprints_cobinding.R` | Orders molecules by co-binding state |
| `R/plot_footprint_and_methylation.R` | Plots footprint and methylation heatmaps |
| `plotCobindingFootprints()` | Runs the co-binding analysis through SMTrackR |

## Usage

Run the commands in RStudio from the repository root.

### Step 1: Extend fragments

Extends each fragment so that enough sequence is available around both sites.

Arguments, in order: input BEDPE, `lflank`, `rflank`, `lextend`, `rextend`, extended output, verbose output.

```r
args <- c(
  "input_bed/suppressed_merged_demo_S2_to_example_cobinding_spanning_lf_15_rf_15.bedpe.gz",
  "15", "15", "300", "300",
  "ExtendedOutput/extended_fragments.bed.gz",
  "ExtendedOutput/extended_fragments.verbose.bed.gz"
)
commandArgs <- function(trailingOnly = TRUE) args
source("R/extended_fragments_for_cobinding.R")
```

### Step 2: Assign co-binding states

Classifies each molecule at the primary and secondary sites.

Arguments, in order: main input, verbose input, `lflank`, `rflank`, `lextend`, `rextend`, state output, verbose output, 150 bp output.

```r
args <- c(
  "data/suppressed_merged_demo_S2_to_example_cobinding_spanning_lf_15_rf_15_extended_left_300_right_300.bedpe.gz",
  "data/suppressed_merged_demo_S2_to_example_cobinding_spanning_lf_15_rf_15_extended_left_300_right_300_verbose.bedpe.gz",
  "15", "15", "300", "300",
  "output/output_states.bedpe.gz",
  "output/output_verbose.bedpe.gz",
  "output/output_150bp.bedpe.gz"
)
commandArgs <- function(trailingOnly = TRUE) args
source("R/assign_cobinding_states.R")
```

### Step 3: Order footprints

Groups molecules by co-binding state for the selected region of interest (`roi_id`) and writes the ordered footprint (`out_fp`) and methylation (`out_meth`) tables.

```r
# Remove earlier commandArgs overrides
rm(list = intersect(c("commandArgs", "args"), ls()))

source("R/order_footprints_cobinding.R")

order_footprints_cobinding(
  bedpe_gz = "output/output_150bp.bedpe.gz",
  roi_id   = "peak_110_4_and_peak_110_6",
  out_fp   = "output2/final_ordered_footprints.tsv",
  out_meth = "output2/final_ordered_methylation.tsv"
)
```

### Step 4: Plot footprints and methylation

The plotting script reads an uncompressed `output/output_150bp.bedpe`, so decompress the Step 2 output first.

```r
rm(list = intersect(c("commandArgs", "args"), ls()))

# Requires the R.utils package
R.utils::gunzip("output/output_150bp.bedpe.gz", remove = FALSE, overwrite = TRUE)

commandArgs <- function(trailingOnly = TRUE) {
  c(
    "output2/final_ordered_footprints.tsv",
    "output2/final_ordered_methylation.tsv",
    "mnase_peaks/peak_229.tsv",
    "dummy4", "dummy5",
    "plots/footprints110.pdf",
    "plots/methylation110.pdf",
    "dummy8", "dummy9",
    "150", "150", "35", "35",
    "dummy14", "dummy15", "dummy16",
    "peak_110_4_and_peak_110_6",
    "output/output_150bp.bedpe"
  )
}
source("R/plot_footprint_and_methylation.R")
```

### Integrated run through SMTrackR

Runs the analysis for a pair of sites with a single function call. `start1`/`end1` and `start2`/`end2` give the two sites, `label` names the pair, and `target_dir` sets where results are saved. `mnase_file` is optional here (`NULL`).

```r
# If an installed copy of SMTrackR is already loaded, detach it first
if ("package:SMTrackR" %in% search()) detach("package:SMTrackR", unload = TRUE)

# Load the package from source, including the co-binding functions
devtools::load_all(".")
exists("plotCobindingFootprints")  # should return TRUE

# peak_110_4: chr2L:19155173-19155251
# peak_110_6: chr2L:19155251-19155329
result <- plotCobindingFootprints(
  chromosome = "chr2L",
  start1     = 19155173,
  end1       = 19155188,
  start2     = 19155251,
  end2       = 19155266,
  lflank     = 15L,
  rflank     = 15L,
  lextend    = 150L,
  rextend    = 150L,
  mnase_file = NULL,
  label      = "peak_110_4_and_peak_110_6",
  target_dir = "results/cobinding"
)
```

## Fiber-seq Exploration

Fiber-seq data were explored to understand how footprints arise from **m6A methylation** patterns. FIMO was used to identify CTCF motif occurrences in the human K562 genome, and molecules overlapping these predicted sites were extracted to examine their footprint patterns.

## Future Work

- Test the workflow on additional datasets
- Validate co-binding patterns against known binding sites
- Improve visualization features and analysis options

## References

- **SMTrackR (Bioconductor):** https://bioconductor.org/packages/SMTrackR
- **SMTrackR web server:** https://smtrackr.iitr.ac.in
- **SMTrackR preprint:** *SMTrackR: a R/Bioconductor package for mapping protein binding at individual DNA molecules.* bioRxiv (2025). https://doi.org/10.1101/2025.09.09.674732
- **Fiber-seq:** Stergachis AB, et al. *Single-molecule regulatory architectures captured by chromatin fiber sequencing.* Science 368, 1449-1454 (2020). https://doi.org/10.1126/science.aaz1646

## Acknowledgements

I thank Prof. Satyanarayan Rao for his guidance and mentorship, the members of the Rao Lab for their support, and the SPARK team for the opportunity and research environment.

## Contact

Shubhankar Rawat: shubhankarr101@gmail.com
