library(Seurat,
        tidyverse)

epithelial <- subset(inter, idents = c(0, 1, 2, 3, 4, 6, 7, 8, 12, 13, 17))

epithelial <- SplitObject(epithelial, split.by = "orig.ident")
epithelial <- mergeDataSCT(epithelial)

tumor_sub <- subset(epithelial, idents = c("Type IIa", 
                                           "Type IIb", 
                                           "Type IIc", 
                                           "Type I", 
                                           "Basal Aggressive", 
                                           "Luminal Aggressive"))

tumor_sub <- SplitObject(tumor_sub, split.by = "orig.ident")
tumor_sub <- mergeDataSCT(tumor_sub)