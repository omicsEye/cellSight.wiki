# Detailed outline to use the individual function of cellSight on available data:

In this vignette, we highlight the detailed steps of using the individual functions available in cellSight. The data used for this example is taken from NCBI genome expression omnibus([GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130973)). A total of five samples were examined in this analysis. Two samples were obtained from young subjects, serving as replicates (y1=25y, y2=27y), and three samples were obtained from older subjects, also serving as replicates (o1=53y, o2=70y, o3=69y). The hypothesis in this study was to show fibroblasts play a crucial role in maintaining the structure and functionality of human skin, with distinct variations observed in different dermal layers. Despite their diverse functions, a comprehensive analysis of these variations is lacking.

## Install and load packages 
Install Bioconductor packages before installing cellSight on the R console:
```R
# Install Bioconductor Manager and required packages
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("DelayedMatrixStats", "glmGamPoi", "metap", "multtest"))

```

To install cellSight using devtools:

```R
# Install devtools if you haven't already
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}

# Install cellSight from GitHub
devtools::install_github("omicsEye/cellSight")
```
```R
#Load cellSight
library(cellSight)

```

## Loading the data from NCBI GEO:

```
#Downloading from the GEO servers the desired files.
# Define the URL and filename
url <- "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130973/GSE130973_seurat_analysis_lyko.rds.gz"
filename <- "GSE130973_seurat_analysis_lyko.rds.gz"

# Define the destination directory
destination_dir <- "C:/Users/ranoj/Desktop/test/"

# Create the destination path
destination_path <- file.path(destination_dir, filename)

# Download the file
download.file(url, destfile = destination_path, mode = "wb")

# Unzip the file
unzip(destination_path, exdir = destination_dir)

# Optional: Remove the original compressed file
file.remove(destination_path)
# Define the path to the unzipped RDS file
unzipped_file <- "C:/Users/ranoj/Desktop/test/GSE130973_seurat_analysis_lyko.rds"

# Read the RDS file
seurat_data <- readRDS(unzipped_file)

# Now, 'seurat_data' contains the contents of the unzipped RDS file
# You can work with the Seurat object or data as needed
```
![image](https://github.com/omicsEye/cellSight/assets/50858727/e88f1d97-00b7-49c4-9d12-a637e2936afd)

```{r}
integrated_seurat_object <-UpdateSeuratObject(seurat_data)
# Assuming you have a Seurat object named integrated_seurat_object

# Assuming 'integrated_seurat_object' is your integrated Seurat object

# Assuming 'integrated_seurat_object' is your integrated Seurat object

# Get unique sample IDs
subjects <- unique(integrated_seurat_object$subj)

# Create a list to store individual Seurat objects
individual_seurat_objects <- list()

# Loop through each sample ID and extract the data
for (subject in subjects) {
  # Subsetting the integrated Seurat object for each sample
   subset_seurat_object <- SplitObject(integrated_seurat_object, split.by = "subj")[[subject]]

  # Store the subset Seurat object in the list
  individual_seurat_objects[[subject]] <- subset_seurat_object

}

# Access individual Seurat objects by sample ID
# For example, individual_seurat_objects[["Sample1"]], individual_seurat_objects[["Sample2"]], etc.

```
![image](https://github.com/omicsEye/cellSight/assets/50858727/5a64a4d0-33c1-442b-b0e8-488c523ab807)
![image](https://github.com/omicsEye/cellSight/assets/50858727/4bd23b81-181d-45c2-99d7-2b5b2381c009)

```{r}
library(cellSight)
qc_plots<- qc_plots(individual_seurat_objects,"C:/Users/ranoj/Desktop/second_example/")

```









