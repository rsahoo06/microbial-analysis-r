# Microbial analysis in R

Two point-and-click R Markdown reports for routine microbiology data:

| Report | Input | Output |
|---|---|---|
| [`metagenome_composition/`](metagenome_composition/) | Per-sample taxonomic reports from Illumina WGS (Kraken2, Bracken or MetaPhlAn) | Stacked bar charts of community composition at any taxonomic level, read-classification summary, heatmap, CSV tables |
| [`growth_curves/`](growth_curves/) | Plate reader OD time series (e.g. OD600 every 15 min) | Smoothed, blank-corrected, normalized growth curves labeled by sample, plus growth rate, lag time, max OD and AUC |

Both are built for people who don't write code: **edit one block at the top, click Knit.**
Every figure is saved as PNG (300 dpi) and PDF, and every table as CSV, in an `output/` folder.

## Setup (once)

1. Install [R](https://cran.r-project.org/) and [RStudio](https://posit.co/download/rstudio-desktop/).
2. Open either `.Rmd` file in RStudio and click **Knit**. Missing packages
   (`ggplot2`, `dplyr`, `tidyr`, `scales`, `knitr`, `rmarkdown`) are installed automatically.

Both reports ship with example data, so they knit out of the box.

---

## 1 · Metagenome community composition

`metagenome_composition/metagenome_composition.Rmd`

### Settings (Step 1 of the file)

```r
DATA_DIR      <- "example_data/kraken_reports"  # folder with one report per sample
TAXA_LEVEL    <- 7      # 1 Domain, 2 Phylum, 3 Class, 4 Order, 5 Family, 6 Genus, 7 Species
METADATA_FILE <- "example_data/metadata.csv"    # optional: labels, groups, order (or NA)
KEEP_DOMAINS  <- "Bacteria"                     # or c("Bacteria", "Archaea"), or NA for all
TOP_N         <- 8      # taxa named on the chart; the rest become "Other"
MIN_PERCENT   <- 0.5    # taxa never above this % in any sample go to "Other"
PLOT_ALL_LEVELS <- TRUE # also draw an overview chart for every level
```

### Sample sheet (optional)

A CSV whose `sample` column matches the report file names (without extension):

```csv
sample,label,group,order
R1_D0,Reactor 1,Day 0,1
R1_D7,Reactor 1,Day 7,4
```

`label` is printed under each bar, `group` splits the chart into panels, `order` sets
left-to-right order. When a sample sheet is given, only the samples listed in it are plotted.

### What it makes

1. **Composition at your chosen level**: stacked bars, top taxa named, the rest grouped as Other.
2. **Read classification summary**: how many reads were assigned at that level, unresolved, other domains (host, viral) or unclassified.
3. **Read counts**: the same chart in raw reads, so you can see sequencing depth.
4. **Heatmap** of the 20 most abundant taxa.
5. **Overview at every level**, from Domain to Species.

Charts 2 and 3 need read counts, so they are drawn for Kraken2/Bracken input only.

### From FASTQ to reports

R doesn't classify raw reads. Run [`upstream/classify_reads.sh`](metagenome_composition/upstream/classify_reads.sh)
(fastp → Kraken2 → Bracken) on your paired-end FASTQs, then point `DATA_DIR` at the `reports/`
or `bracken/` folder it creates.

```bash
bash metagenome_composition/upstream/classify_reads.sh fastq/ /path/to/kraken2_db results/ 16 150
```

---

## 2 · Growth curves

`growth_curves/growth_curves.Rmd`

### Settings (Step 1 of the file)

```r
OD_FILE        <- "example_data/plate_reader_OD600.csv"
TIME_COLUMN    <- "Time"
TIME_FORMAT    <- "auto"        # "hh:mm:ss", "seconds", "minutes" or "hours"
PLATE_MAP_FILE <- "example_data/plate_map.csv"   # or NA to type wells in PLATE_MAP
BLANK_NAME     <- "Blank"       # media-only wells, subtracted at each time point
SMOOTH_K       <- 5             # moving-average window (1 = no smoothing)
NORMALIZATION  <- "subtract_initial"   # "none", "subtract_initial" or "max"
PLOT_TITLE     <- "Bacterial growth curves"
Y_AXIS_LABEL   <- "OD600"
```

### Labeling samples

Use whichever is easier:

- **Plate map file**: a CSV shaped like the plate (row letters down the side, 1–12 across the
  top, sample names in the cells). See [`plate_map.csv`](growth_curves/example_data/plate_map.csv).
  A two-column `well,sample` list also works.
- **Typed in the file**: set `PLATE_MAP_FILE <- NA` and fill in

  ```r
  PLATE_MAP <- list(
    "E. coli WT"    = c("A1:A3"),
    "E. coli ΔlacZ" = c("B1:B3"),
    "Blank"         = c("H1:H3")
  )
  ```

Replicate wells with the same sample name are averaged; the band around each curve is ± 1 SD.

### The input file

Export the plate reader run as CSV/TSV with a time column and one column per well
(`A1`…`H12`). Instrument header lines above the table are skipped, and temperature columns
are ignored. Times like `0:15:00`, `1.02:30:00` (over 24 h), or plain seconds/minutes/hours all work.

### Processing

1. **Blank subtraction**: the mean of the blank wells at each time point is subtracted from every well.
2. **Smoothing**: a centered moving average over `SMOOTH_K` readings.
3. **Normalization**: `subtract_initial` starts every curve at 0; `max` scales each curve to a maximum of 1.

### What it makes

1. Mean growth curve per sample with SD band.
2. One panel per sample showing each replicate well.
3. Growth parameters per well and per sample: µmax (from the steepest ln(OD) slope), doubling time, lag time, max OD, AUC.
4. QC: each processing step side by side, and the raw reading of every well laid out like the plate.

---

## Example data

The files in each `example_data/` folder are synthetic. Regenerate them from the repo root with:

```bash
Rscript tools/make_example_data.R
```
