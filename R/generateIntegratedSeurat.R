library(Seurat,
        tidyverse)

dataCollectSCT <- function(file, context) {
  message(file)
  # Grabs all files with naming convention found from Davis DNA Technologies Core
  sampleID <- gsub(".*/|S.*","",file)
  setwd(file.path(file,"Solo.out", "Gene", "filtered"))
  # Utilizes SCTobj function to create Seurat obj from filtered reads
  assign(paste(sampleID, ".data", sep = ""), SCTObj(sampleID, context))
}

# ### Normalization using SCTransform due to differences in cell population
SCTObj <- function(sampleID, context) {
  data <- Read10X(data.dir = getwd(), strip.suffix = T)
  data <- CreateSeuratObject(counts = data, project = sampleID, min.cells = 3, min.features = 200)
  # Assigns the context of each condition
  data$stim <- context
  # store mitochondrial percentage in object meta data
  data[["percent.mt"]] <- PercentageFeatureSet(data, pattern = "^MT-")
  data <- subset(data, subset = percent.mt < 10)
  # Performs IN SAMPLE normalization and scaling
  data <- SCTransform(data, method = 'glmGamPoi', vars.to.regress = "percent.mt", vst.flavor = "v2")
  # Dimensional reduction based on the features deemed most variable
  data <- RunPCA(data, features = VariableFeatures(object = data))
  data <- RunUMAP(data, dims = 1:10)
  data <- FindNeighbors(data, dims = 1:10, reduction = "pca")
  data <- FindClusters(data, resolution = 0.5)
}

mergeDataSCT <- function(res) {
  combined <- merge(x = res[[1]], y = res[2:length(res)], add.cell.ids = conditions)
  combined <- SCTransform(combined, method = 'glmGamPoi')
  combined <- RunPCA(combined)
  # Integration using Harmony for all data sets to create one large Seurat obj
  combined <- IntegrateLayers(object = combined, method = HarmonyIntegration,
                              orig.reduction = "pca", new.reduction = 'harmony',
                              assay = "SCT")
  combined <- FindNeighbors(combined, reduction = "harmony", dims = 1:30)
  combined <- FindClusters(combined, resolution = 0.6)
  combined <- PrepSCTFindMarkers(combined)
  combined <- RunUMAP(combined, dims = 1:30, reduction = "harmony")
}

#Set conditions for each sample ordered by file appearance
conditions <- c("Upk2", "UK5", "UK5", "Upk2", "Upk2", "UK5")

# List the directories of datasets
dirs <- list.dirs(path= tempdr,full.names=TRUE, recursive=FALSE) 

# Create Seurat objs of each dataset
res <- mapply(dataCollectSCT, dirs, conditions)

# Merge datasets into integrated Seurat obj
inter <- mergeDataSCT(res)