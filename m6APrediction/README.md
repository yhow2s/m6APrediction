# m6APrediction

An R package for predicting m6A RNA modification sites using machine learning.

## Installation

You can install the development version from GitHub:

```r
# Install from GitHub
devtools::install_github("YourGitHubUsername/m6APrediction")

# Or using remotes
remotes::install_github("YourGitHubUsername/m6APrediction")
```

## Usage

### Load the package and data
```r
library(m6APrediction)

# Load the pre-trained model
model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))

# Load example data
example_data <- read.csv(system.file("extdata", "m6A_input_example.csv", package = "m6APrediction"))
```

### Multiple sample prediction
```r
results <- prediction_multiple(model, example_data, positive_threshold = 0.5)
head(results)
```

### Single sample prediction
```r
prediction_single(model,
                  gc_content = 0.6,
                  RNA_type = "mRNA",
                  RNA_region = "CDS",
                  exon_length = 12,
                  distance_to_junction = 5,
                  evolutionary_conservation = 0.8,
                  DNA_5mer = "GGACA",
                  positive_threshold = 0.5)
```

## Model Performance

The package uses a high-performance random forest model trained on comprehensive m6A data.
