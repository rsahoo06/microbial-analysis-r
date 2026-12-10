# Generates the synthetic example data used by both reports.
# Run from the repository root:  Rscript tools/make_example_data.R
set.seed(42)

# ---------------------------------------------------------------------------
# 1. Kraken2-style reports for a defined bacterial consortium
# ---------------------------------------------------------------------------
lineages <- read.table(text = "
Bacteria|Pseudomonadota|Gammaproteobacteria|Enterobacterales|Enterobacteriaceae|Escherichia|Escherichia coli
Bacteria|Pseudomonadota|Gammaproteobacteria|Pseudomonadales|Pseudomonadaceae|Pseudomonas|Pseudomonas putida
Bacteria|Pseudomonadota|Gammaproteobacteria|Pseudomonadales|Pseudomonadaceae|Pseudomonas|Pseudomonas fluorescens
Bacteria|Pseudomonadota|Betaproteobacteria|Burkholderiales|Burkholderiaceae|Cupriavidus|Cupriavidus necator
Bacteria|Pseudomonadota|Alphaproteobacteria|Hyphomicrobiales|Rhizobiaceae|Rhizobium|Rhizobium leguminosarum
Bacteria|Bacillota|Bacilli|Bacillales|Bacillaceae|Bacillus|Bacillus subtilis
Bacteria|Bacillota|Bacilli|Lactobacillales|Lactobacillaceae|Lactiplantibacillus|Lactiplantibacillus plantarum
Bacteria|Bacillota|Clostridia|Eubacteriales|Clostridiaceae|Clostridium|Clostridium ljungdahlii
Bacteria|Bacillota|Clostridia|Eubacteriales|Clostridiaceae|Clostridium|Clostridium autoethanogenum
Bacteria|Bacillota|Clostridia|Eubacteriales|Eubacteriaceae|Acetobacterium|Acetobacterium woodii
Bacteria|Actinomycetota|Actinomycetes|Mycobacteriales|Corynebacteriaceae|Corynebacterium|Corynebacterium glutamicum
Bacteria|Bacteroidota|Bacteroidia|Bacteroidales|Bacteroidaceae|Bacteroides|Bacteroides thetaiotaomicron
Archaea|Euryarchaeota|Methanobacteria|Methanobacteriales|Methanobacteriaceae|Methanobacterium|Methanobacterium formicicum
Archaea|Euryarchaeota|Methanomicrobia|Methanosarcinales|Methanosarcinaceae|Methanosarcina|Methanosarcina barkeri
Eukaryota|Chordata|Mammalia|Primates|Hominidae|Homo|Homo sapiens
", sep = "|", stringsAsFactors = FALSE, col.names = c("D", "P", "C", "O", "F", "G", "S"))

ranks <- c("D", "P", "C", "O", "F", "G", "S")

# Baseline community (weights) and how each sample shifts it.
base <- c(18, 10, 6, 8, 3, 7, 4, 14, 9, 6, 5, 3, 0.8, 0.4, 0.3)
samples <- data.frame(
  sample = c("R1_D0", "R2_D0", "R3_D0", "R1_D7", "R2_D7", "R3_D7"),
  shift  = c(0, 0, 0, 1, 1, 1),
  depth  = c(2.1e6, 1.8e6, 2.4e6, 1.9e6, 2.6e6, 2.0e6)
)
# By day 7 the acetogens/Clostridia take over and E. coli declines.
day7 <- c(0.3, 0.6, 0.8, 1.1, 0.7, 0.5, 0.6, 2.4, 2.0, 2.2, 0.8, 0.5, 1.8, 2.5, 1.0)

write_kreport <- function(counts, genus_only, unclassified, path) {
  # counts: reads assigned directly to each species; genus_only: reads stopping at genus.
  nodes <- list()   # key -> list(name, rank, depth, direct, parent)
  add <- function(key, name, rank, depth, parent) {
    if (is.null(nodes[[key]])) nodes[[key]] <<- list(name = name, rank = rank, depth = depth,
                                                      direct = 0, parent = parent)
  }
  add("root", "root", "R", 0, NA)
  for (i in seq_len(nrow(lineages))) {
    parent <- "root"
    for (j in seq_along(ranks)) {
      key <- paste(unlist(lineages[i, 1:j]), collapse = "|")
      add(key, lineages[i, j], ranks[j], j, parent)
      parent <- key
    }
    nodes[[parent]]$direct <- nodes[[parent]]$direct + counts[i]
    gkey <- paste(unlist(lineages[i, 1:6]), collapse = "|")
    nodes[[gkey]]$direct <- nodes[[gkey]]$direct + genus_only[i]
  }
  keys  <- names(nodes)
  clade <- setNames(sapply(keys, function(k) nodes[[k]]$direct), keys)
  for (k in rev(keys)) {                      # children were added after parents
    p <- nodes[[k]]$parent
    if (!is.na(p)) clade[p] <- clade[p] + clade[k]
  }
  total <- clade["root"] + unclassified
  children <- split(keys[-1], sapply(keys[-1], function(k) nodes[[k]]$parent))

  out <- sprintf("%6.2f\t%d\t%d\t%s\t%d\t%s", 100 * unclassified / total, unclassified,
                 unclassified, "U", 0, "unclassified")
  taxid <- 1
  walk <- function(k) {
    n <- nodes[[k]]
    out <<- c(out, sprintf("%6.2f\t%d\t%d\t%s\t%d\t%s%s", 100 * clade[k] / total, clade[k],
                           n$direct, n$rank, taxid, strrep("  ", n$depth), n$name))
    taxid <<- taxid + 1
    kids <- children[[k]]
    if (length(kids)) for (c in kids[order(-clade[kids])]) walk(c)
  }
  walk("root")
  writeLines(out, path)
}

dir.create("metagenome_composition/example_data/kraken_reports", recursive = TRUE, showWarnings = FALSE)
for (i in seq_len(nrow(samples))) {
  w <- base * if (samples$shift[i] == 1) day7 else 1
  w <- w * exp(rnorm(length(w), 0, 0.2))
  classified <- samples$depth[i] * runif(1, 0.82, 0.9)
  reads <- round(classified * w / sum(w))
  genus_only <- round(reads * runif(length(reads), 0.05, 0.15))
  species <- reads - genus_only
  unclassified <- round(samples$depth[i] - sum(reads))
  write_kreport(species, genus_only, unclassified,
                file.path("metagenome_composition/example_data/kraken_reports",
                          paste0(samples$sample[i], ".kreport")))
}

write.csv(data.frame(
  sample = samples$sample,
  label  = c("Reactor 1", "Reactor 2", "Reactor 3", "Reactor 1", "Reactor 2", "Reactor 3"),
  group  = rep(c("Day 0", "Day 7"), each = 3),
  order  = 1:6
), "metagenome_composition/example_data/metadata.csv", row.names = FALSE)

# ---------------------------------------------------------------------------
# 2. Plate reader OD600 time series (96-well, every 15 min for 24 h)
# ---------------------------------------------------------------------------
times_min <- seq(0, 24 * 60, by = 15)
fmt_time  <- sprintf("%d:%02d:%02d", times_min %/% 60, times_min %% 60, 0)

strains <- list(
  "Strain A" = list(rows = "A", K = 1.20, mu = 0.85, lag = 2.0),
  "Strain B" = list(rows = "B", K = 0.90, mu = 0.60, lag = 3.5),
  "Strain C" = list(rows = "C", K = 1.45, mu = 1.10, lag = 1.5),
  "Strain D" = list(rows = "D", K = 0.55, mu = 0.40, lag = 5.0)
)
# Zwietering-modified Gompertz curve
gompertz <- function(t, K, mu, lag) K * exp(-exp(mu * exp(1) / K * (lag - t) + 1))

blank_od <- 0.085 + 0.004 * sin(times_min / 300)
plate <- data.frame(Time = fmt_time, `T° 600` = round(37 + rnorm(length(times_min), 0, 0.05), 1),
                    check.names = FALSE)
grid <- matrix("", nrow = 8, ncol = 12, dimnames = list(LETTERS[1:8], 1:12))
for (s in names(strains)) {
  p <- strains[[s]]
  for (col in 1:3) {
    well <- paste0(p$rows, col)
    th <- times_min / 60
    od <- blank_od + 0.01 + gompertz(th, p$K * runif(1, 0.93, 1.07), p$mu * runif(1, 0.9, 1.1), p$lag) +
      rnorm(length(th), 0, 0.004)
    plate[[well]] <- round(od, 4)
    grid[p$rows, col] <- s
  }
}
for (col in 1:3) {
  plate[[paste0("H", col)]] <- round(blank_od + rnorm(length(times_min), 0, 0.003), 4)
  grid["H", col] <- "Blank"
}

header <- c("Software Version,3.12.08", "Experiment File Path:,example.xpt",
            "Plate Type,96 WELL PLATE", "Read,OD:600", "")
tmp <- tempfile(fileext = ".csv")
write.csv(plate, tmp, row.names = FALSE)
dir.create("growth_curves/example_data", recursive = TRUE, showWarnings = FALSE)
writeLines(c(header, gsub("\"", "", readLines(tmp))), "growth_curves/example_data/plate_reader_OD600.csv")

grid_df <- data.frame(Row = LETTERS[1:8], grid, check.names = FALSE)
names(grid_df) <- c("Row", 1:12)
write.csv(grid_df, "growth_curves/example_data/plate_map.csv", row.names = FALSE, na = "")

cat("Example data written.\n")
