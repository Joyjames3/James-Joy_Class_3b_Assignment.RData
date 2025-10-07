# STEP 1: Set writable user library path
user_lib <- "C:/Users/USER/Documents/R/win-library/4.5"
if (!dir.exists(user_lib)) dir.create(user_lib, recursive = TRUE)
.libPaths(user_lib)

# STEP 2: Set CRAN mirror
chooseCRANmirror(graphics = FALSE, ind = 1)
options(repos = c(CRAN = "https://cloud.r-project.org"))

# STEP 3: Ensure Rtools path is configured (for building packages)
writeLines('PATH="${RTOOLS40_HOME}\\usr\\bin;${PATH}"', con = "~/.Renviron")

# STEP 4: Install BiocManager (stable version)
install.packages("BiocManager")

# STEP 5: Load BiocManager
library(BiocManager)

# STEP 6: Install necessary Bioconductor packages
BiocManager::install(
  c("GEOquery", "affy", "arrayQualityMetrics"),
  ask = FALSE,
  force = TRUE
)

# STEP 7: Check and fix 'systemfonts' installation
# Install a precompiled binary (instead of source)
install.packages("systemfonts", type = "binary")

# STEP 8: Verify R build tools are available
install.packages("pkgbuild")
pkgbuild::has_build_tools(debug = TRUE)

# STEP 9: Load and test packages
library(GEOquery)
library(affy)
library(arrayQualityMetrics)

gse_data <- getGEO("GSE79973", GSEMatrix = TRUE)

expression_data <- exprs(gse_data$GSE79973_series_matrix.txt.gz)

feature_data <-  fData(gse_data$GSE79973_series_matrix.txt.gz)

phenotype_data <-  pData(gse_data$GSE79973_series_matrix.txt.gz)

# Check missing values in sample annotation
sum(is.na(phenotype_data$source_name_ch1))

getGEOSuppFiles("GSE79973", baseDir = "Raw_Data", makeDirectory = TRUE)

raw_data <- ReadAffy(celfile.path = "Raw_Data/CEL_Files")


#### Quality Control (QC) Before Pre-processing ####
arrayQualityMetrics(expressionset = raw_data,
                    outdir = "Results/QC_Raw_Data",
                    force = TRUE,
                    do.logtransform = TRUE)

#### RMA (Robust Multi-array Average) Normalization ####
normalized_data <- rma(raw_data)

# QC after data normalization 
arrayQualityMetrics(expressionset = normalized_data[, c(1, 8, 9, 11, 20)],
                    outdir = "Results/QC_Normalized_Data",
                    force = TRUE)

# Extract normalized expression values into a data frame
processed_data <- as.data.frame(exprs(normalized_data))

dim(processed_data)   # Dimensions: number of probes × number of samples

#### Filter Low-Variance Transcripts (“soft” intensity based filtering) ####

# Calculate median intensity per probe across samples
row_median <- rowMedians(as.matrix(processed_data))
row_median 

# Visualize distribution of probe median intensities
hist(row_median,
     breaks = 100,
     freq = FALSE,
     main = "Median Intensity Distribution")

# Set a threshold to remove low variance probes (dataset-specific, adjust accordingly)
threshold <- 3.5 
abline(v = threshold, col = "black", lwd = 2) 

# Select probes above threshold
indx <- row_median > threshold 
filtered_data <- processed_data[indx, ] 

# Rename filtered expression data with sample metadata
colnames(filtered_data) <- rownames(phenotype_data)

# Overwrite processed data with filtered dataset
processed_data <- filtered_data

#### Phenotype Data Preparation ####
class(phenotype_data$source_name_ch1)
# Define experimental groups (normal vs cancer)
groups <- factor(phenotype_data$source_name_ch1,
                 levels = c("gastric mucosa", "gastric adenocarcinoma"),
                 label = c("normal", "cancer"))
class(groups)
levels(groups)
groups
