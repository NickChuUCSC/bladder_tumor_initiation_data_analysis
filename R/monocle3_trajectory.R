#monocle3----
library(tidyverse)
library(SeuratWrappers)
library(monocle3)
library(dplyr)
library(patchwork)

epithelial_list <- SplitObject(epithelial, split.by = "stim")
epithelial_list[["Upk2"]]

uk5 <- as.cell_data_set(epithelial)
upk2 <- as.cell_data_set(epithelial_list$Upk2)

cds <- cluster_cells(uk5, resolution=1e-3)
cds <- cluster_cells(upk2, resolution=1e-3)

root_node <- NULL
cds <- order_cells(cds)

p1 <- plot_cells(cds, color_cells_by = "cluster", show_trajectory_graph = FALSE)
p2 <- plot_cells(cds, color_cells_by = "partition", show_trajectory_graph = FALSE)
wrap_plots(p1, p2)

integrated.sub <- subset(as.Seurat(cds, assay = NULL), monocle3_partitions == 1)
cds <- as.cell_data_set(integrated.sub)

colData(cds)$cell_type <- as.character(clusters(cds))
colData(cds)$cell_type <- dplyr::recode(colData(cds)$cell_type, 
                                        "1"="Basal",
                                        "2"="Intermediate",
                                        "3"="SCC",
                                        "4"="Type II",
                                        "5"="Umbrella",
                                        "6"="Type I",
                                        "7"="Type II",
                                        "8"="Intermediate",
                                        "9"="Transitional",
                                        "10"="Type I",
                                        "11"="Intermediate",
                                        "12"="Proliferative Basal",
                                        "13"="Type II",
                                        "14"="Umbrella",
                                        "15"="EMT-like",
                                        "16"="Basal",
                                        "17"="EMT-like",
                                        "18"="Umbrella",
                                        "19"="EMT-like")

cds <- learn_graph(cds, use_partition = TRUE, verbose = T)
plot_cells(cds,
           color_cells_by = "cluster",
           label_groups_by_cluster=F,
           label_leaves=TRUE,
           label_branch_points=TRUE,
           label_cell_groups = T, group_label_size = 10)

cds <- order_cells(cds)
p <- plot_cells(cds,
           color_cells_by = "pseudotime",
           group_cells_by = "cell_type",
           label_cell_groups = TRUE,
           label_groups_by_cluster=TRUE,
           label_leaves=T,
           label_branch_points=F,
           label_roots = F,
           trajectory_graph_color = "#262625", 
           trajectory_graph_segment_size = 1,
           cell_size = 0.75, cell_stroke = 0.1,
           graph_label_size = 0)

p

umap_coords <- as.data.frame(SingleCellExperiment::reducedDims(cds)$UMAP)
colnames(umap_coords) <- c("UMAP_1", "UMAP_2")
umap_coords$cell_type <- colData(cds)$cell_type

centroids <- umap_coords %>%
  group_by(cell_type) %>%
  summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2))

# add labels on top
p + geom_text(data = centroids,
              aes(x = UMAP_1, y = UMAP_2, label = cell_type),
              color = "black", size = 4, fontface = "bold")


# a helper function to identify the root principal points:
get_earliest_principal_node <- function(cds, clusters){
  cell_ids <- which(colData(cds)[, cell_phenotype] == root_type)
  
  closest_vertex <-
    cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ])
  root_pr_nodes <-
    igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names(which.max(table(closest_vertex[cell_ids,]))))] 
  root_pr_nodes
}

MPP_node_ids = get_correct_root_state(cds,
                                      cell_phenotype =
                                        'cell_type2', "Multipotent progenitors")
cds <- orderCells(cds, root_pr_nodes = MPP_node_ids)
plot_cell_trajectory(cds)
