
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
![image](https://github.com/omicsEye/cellSight/assets/50858727/286eb456-16c8-471c-a85c-31d439ed767d)

Quality Control (QC) Plots in single-cell
QC plots are essential to assess the quality of your scRNA-seq experiment and identify potential issues that may impact downstream analyses.

Overview of QC Plots
cellSight offers several QC plots to help you evaluate different aspects of your single-cell dataset:

1. Gene Expression Metrics
Violin Plots: Display the distribution of gene expression across cells, aiding in the identification of highly variable genes.
Box Plots: Show the spread and central tendency of gene expression, highlighting potential outliers.
2. Cell-Level Metrics
Scatter Plots: Visualize relationships between important metrics like the number of detected genes and total counts per cell.
Feature Plots: Display expression levels of specific genes across all cells, allowing identification of potential outliers.
3. Mitochondrial Content
Mitochondrial Content Plots: Evaluate the percentage of mitochondrial genes in individual cells, identifying potential stress or low-quality cells.

<img src="https://github.com/omicsEye/cellSight/assets/50858727/0e437d66-9cc9-4f9d-8993-3ce5f856f03e" alt="Image 1" width="210"/>
<img src="https://github.com/omicsEye/cellSight/assets/50858727/8d4c3d95-fd2d-467b-9d5a-97180b951b89" alt="Image 2" width="210"/>
<img src="https://github.com/omicsEye/cellSight/assets/50858727/ae84f449-2a7e-48b3-b13a-46453ff07500" alt="Image 3" width="210"/>
<img src="https://github.com/omicsEye/cellSight/assets/50858727/2e37a14f-5685-4dbe-9a7c-cbfa084ae64e" alt="Image 4" width="210"/>
<img src="https://github.com/omicsEye/cellSight/assets/50858727/6629004d-8fc9-412b-959c-82636dad5d23" alt="Image 5" width="210"/>

<img src="https://github.com/omicsEye/cellSight/assets/50858727/f803cbb2-4129-4ec0-abf8-1bbba9f8d74a" alt="Image 1" width="210"/>
<img src="https://github.com/omicsEye/cellSight/assets/50858727/f9463422-6a69-4694-9a8d-1abf1e7ff3fc" alt="Image 2" width="210"/>
<img src="https://github.com/omicsEye/cellSight/assets/50858727/7d647ade-a9c8-4674-aafa-7aac9ba05039" alt="Image 3" width="210"/>
<img src="https://github.com/omicsEye/cellSight/assets/50858727/5e0f6525-df07-40c9-a034-d2c8af8d8acf" alt="Image 4" width="210"/>
<img src="https://github.com/omicsEye/cellSight/assets/50858727/fb409dab-66b2-4818-ab34-f98666200568" alt="Image 5" width="210"/>

<img src="https://github.com/omicsEye/cellSight/assets/50858727/4511d77b-6605-44c4-84fd-0a931c1a40cf" alt="Image 1" width="210"/>
<img src="https://github.com/omicsEye/cellSight/assets/50858727/bfd648de-eed3-492f-aa82-fb8ab5f17bbc" alt="Image 2" width="210"/>
<img src="https://github.com/omicsEye/cellSight/assets/50858727/036e686c-c0b8-4e1c-8a8e-ad3b0ccc3a66" alt="Image 3" width="210"/>
<img src="https://github.com/omicsEye/cellSight/assets/50858727/083ab0b6-b696-4b81-946a-280d595e1e1c" alt="Image 4" width="210"/>
<img src="https://github.com/omicsEye/cellSight/assets/50858727/028d1791-f83f-4c00-922e-cdde8d5216b1" alt="Image 5" width="210"/>

```{r}

filtered_data <-filtering(individual_seurat_objects,"C:/Users/ranoj/Desktop/second_example/")

```
![image](https://github.com/omicsEye/cellSight/assets/50858727/29dd567e-166c-40e8-b388-d197edc446d5)

The filtering step typically involves the following criteria:

Cell Quality Metrics: Cells may be filtered based on metrics such as total number of genes detected per cell, total counts per cell, and the percentage of mitochondrial genes. Cells with unusually high or low values for these metrics may be indicative of poor quality or technical issues.

Gene Expression Thresholds: Cells expressing an insufficient number of genes may be excluded. This helps remove potential ambient RNA contamination or low-quality cells with minimal transcriptional activity.

Mitochondrial Gene Content: Cells with high percentages of mitochondrial genes may indicate stress or damage. Filtering out such cells helps improve the overall quality of the dataset.


```
sctransformed_data <- sctransform_integration(filtered_data,"C:/Users/ranoj/Desktop/second_example/")
```
![image](https://github.com/omicsEye/cellSight/assets/50858727/67cb8ad5-c89e-4f11-a9b8-50905b59cfce)
![image](https://github.com/omicsEye/cellSight/assets/50858727/6f0791d1-176f-481e-a3b8-8d52ebe7e325)
![image](https://github.com/omicsEye/cellSight/assets/50858727/bac64a9c-51cb-40fb-9eb3-bdeb4411e445)
![image](https://github.com/omicsEye/cellSight/assets/50858727/9255de2e-7a31-4f37-8817-9d932e2d5afb)
![image](https://github.com/omicsEye/cellSight/assets/50858727/7718e90b-4301-458c-8350-5145bcd4e722)
![image](https://github.com/omicsEye/cellSight/assets/50858727/3f02faa4-62b6-4b4a-a831-433f4443e054)
![image](https://github.com/omicsEye/cellSight/assets/50858727/0343ac83-ea45-49e1-ab71-918077ae148a)
![image](https://github.com/omicsEye/cellSight/assets/50858727/d3d7e3eb-4924-4c26-ae9a-8a1c90d2f4fb)











