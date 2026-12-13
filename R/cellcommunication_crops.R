################################################################################
## RGraphSpace - Construction of colorectal cancer VisiumHD ROIs
################################################################################
# Load packages
library("RGraphSpaceExperiment")
library("SpatialExperiment")
#BiocManager::install("OSTA.data")
library("OSTA.data")
#BiocManager::install("VisiumIO")
library("VisiumIO")
library("patchwork")
#BiocManager::install("scrapper")
library("scrapper")
#BiocManager::install("SingleR")
library("SingleR")
library("sf")

# Set original directory
orig_dir <- getwd()

# Set a temporary directory for download
id <- "VisiumHD_HumanColon_Oliveira"
dir.create(td <- tempfile())

# Retrieve data from OSF repo
unzip(OSTA.data_load(id), exdir = td)

# Read into 'SpatialExperiment'
fpath <- file.path(td, "segmented_outputs")
spe <- TENxVisiumHD(
  segmented_outputs = fpath,
  format = "h5",
  images = "hires") |>
  import()

# Assign unique symbols to rownames
rownames(spe) <- make.unique(rowData(spe)$Symbol)

# Optionally, keep the counts in memory for faster processing
counts(spe) <- as(counts(spe), "dgCMatrix")

# Optionally, load the physical scale of node coordinates
# directly from Space Ranger, to set the physical unit below
fpath <- file.path(fpath, "spatial", "scalefactors_json.json")
metadata(spe)$scalefactors <- jsonlite::fromJSON(fpath)

# Cell outlines, stored in metadata
cellseg <- metadata(spe)$cellseg
# One outline per cell, in column order
cellseg <- cellseg$geometry[match(colnames(spe), cellseg$cell_id)]
# Repair invalid outlines
cellseg <- sf::st_make_valid(cellseg)
# Add to colData()
spe$cellseg <- cellseg

# Create a GraphSpaceExperiment from the SpatialExperiment
gse <- GraphSpaceExperiment(spe)

# gs_image(gse) <- SpatialExperiment::imgRaster(spe, image_id = "hires")
# gs_scale_factor(gse) <- scaleFactors(spe, image_id = "hires")

# For this dataset, one coordinate unit is one full-resolution pixel
gs_coords_unit(gse) <- c(um = metadata(spe)$scalefactors$microns_per_pixel)

######################################################
# Annotate and cluster cells
######################################################
# Quality control: remove cells with outlying metrics
qc <- computeRnaQcMetrics(counts(gse), 
                          subsets = list(mito = grepl("^MT-", rownames(gse))))
keep <- filterRnaQcMetrics(suggestRnaQcThresholds(qc), qc)
gse <- gse[, keep]

# Log-normalize the dataset
size.factors <- centerSizeFactors(Matrix::colSums(counts(gse)))
logcounts(gse) <- normalizeCounts(counts(gse), size.factors)

# Retrieve annotation dataset from OSF repo
id <- "Chromium_HumanColon_Oliveira"
pa <- OSTA.data_load(id)
dir.create(td <- tempfile())
unzip(pa, exdir=td)

# Read into 'SingleCellExperiment'
fs <- list.files(td, full.names=TRUE)
h5 <- grep("h5$", fs, value=TRUE)
sce_ref <- DropletUtils::read10xCounts(h5, col.names=TRUE)

# Use gene symbols as feature names
rownames(sce_ref) <- make.unique(rowData(sce_ref)$Symbol)

# Add cell metadata
csv <- grep("csv$", fs, value=TRUE)
cd <- read.csv(csv, row.names=1)
colData(sce_ref)[names(cd)] <- cd[colnames(sce_ref), ]

# Exclude cells deemed to be of low-quality
sce_ref <- sce_ref[, sce_ref$QCFilter == "Keep"]

# Keep cells from same patient ("P2" sample)
sce_ref <- sce_ref[, grepl("P2", sce_ref$Patient)]

# Optionally, keep the counts in memory for faster processing
counts(sce_ref) <- as(counts(sce_ref), "dgCMatrix")

# Log-normalize the reference
size.factors <- centerSizeFactors(Matrix::colSums(counts(sce_ref)))
logcounts(sce_ref) <- normalizeCounts(counts(sce_ref), size.factors)

# Coarse cell types (Level1)
pred_level1 <- SingleR::SingleR(test = gse, 
                                ref = sce_ref, labels = sce_ref$Level1, 
                                de.method = "wilcox", aggr.ref = TRUE,
                                aggr.args = list(ncenters = 20))
pred_level1$pruned.labels[is.na(pred_level1$pruned.labels)] <- "Unassigned"
gse$celltype <- factor(pred_level1$pruned.labels)

# Detailed cell types (Level2)
pred_level2 <- SingleR::SingleR(test = gse, 
                                ref = sce_ref, labels = sce_ref$Level2, 
                                de.method = "wilcox", aggr.ref = TRUE,
                                aggr.args = list(ncenters = 20))
pred_level2$pruned.labels[is.na(pred_level2$pruned.labels)] <- "Unassigned"
gse$celltype_detailed <- factor(pred_level2$pruned.labels)

table(gse$celltype)
######################################################
# Normalize node coordinates
######################################################
# Remove out-of-bounds nodes
gse <- gs_subset_nodes(gse, y >= 1)

# Normalize node coordinates to the image space, cropping 
# the image tightly around the nodes (no margin)
gse <- normalizeGraphSpace(gse, mar = 0, equal.mar = TRUE)

# Set a reusable theme
my_theme <- theme_gspace_coords(theme = "th3", is_norm = TRUE, 
                                xlab = "Tissue coordinates 1", 
                                ylab = "Tissue coordinates 2")

# Set cell type colors
types <- c("Tumor", "Endothelial", "Fibroblast", "Myeloid", 
           "B cells", "T cells", "Intestinal Epithelial", "Smooth Muscle",
           "Neuronal", "Unassigned")
ct_pal <- c(palette.colors(9, "Paired"), "grey")
ct_pal <- setNames(ct_pal, types)

# Plot each node at its position in the tissue
p <- ggplot(gse) + 
  geom_nodespace(mapping = aes(color = celltype), size = 0.1, pch = 19) +
  scale_color_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE) +
  my_theme + theme_gspace_legend(discrete_colour = TRUE)

p

#-------------------------------------------------------------------- CROPS ----
# Establishing roi areas:
roi <- data.frame(
  label = c(2,1,4,3),
  xmin = c(0.05, 0.65, 0.80, 0.55),
  xmax = c(0.20, 0.80, 0.95, 0.70),
  ymin = c(0.30, 0.65, 0.20, 0.30),
  ymax = c(0.45, 0.80, 0.35, 0.45)
)

roi$xcenter <- (roi$xmin + roi$xmax) / 2
roi$ycenter <- (roi$ymin + roi$ymax) / 2

# Plot the cropped region; a second box marks a smaller region for a closer crop
# Plot each node at its position in the tissue

p <- ggplot(gse) +
  annotation_gspace_image(gse, opacity = 0.5) +
  geom_nodespace(mapping = aes(color = celltype), size = 0.1, pch = 19) +
  scale_color_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
  geom_rect(data = roi,
    aes(xmin = xmin, xmax = xmax,ymin = ymin, ymax = ymax),
    inherit.aes = FALSE,fill = NA,colour = "white",
    linetype = "21",linewidth = 1) +
  geom_text(data = roi,
            aes(x = xcenter, y = ycenter, label = label),
    inherit.aes = FALSE,size = 8,fontface = "bold",colour = "white")+
  my_theme+
  guides(color = guide_legend(override.aes = list(size = 4)))

p
## Mixed crops (tumor + non tumor)
# Crop the selected region and re-normalize coordinates
gse_roi1 <- cropGraphSpace(gse,
                           xmin = 0.65, xmax = 0.8,
                           ymin = 0.65, ymax = 0.8)
gse_roi1 <- normalizeGraphSpace(gse_roi1, mar = 0, norm.geometry = TRUE)
counts(gse_roi1) <- as(counts(gse_roi1), "dgCMatrix")
logcounts(gse_roi1) <- as(logcounts(gse_roi1), "dgCMatrix")

# Crop the selected region and re-normalize coordinates
gse_roi2 <- cropGraphSpace(gse,
                           xmin = 0.05, xmax = 0.2, 
                           ymin = 0.3, ymax = 0.45)
gse_roi2 <- normalizeGraphSpace(gse_roi2, mar = 0, norm.geometry = TRUE)
counts(gse_roi2) <- as(counts(gse_roi2), "dgCMatrix")
logcounts(gse_roi2) <- as(logcounts(gse_roi2), "dgCMatrix")

## Non tumor crop
# Crop the selected region and re-normalize coordinates
gse_roi3 <- cropGraphSpace(gse,
                           xmin = 0.55, xmax = 0.7, 
                           ymin = 0.3, ymax = 0.45)
gse_roi3 <- normalizeGraphSpace(gse_roi3, mar = 0, norm.geometry = TRUE)
counts(gse_roi3) <- as(counts(gse_roi3), "dgCMatrix")
logcounts(gse_roi3) <- as(logcounts(gse_roi3), "dgCMatrix")

## Tumor crop (mostly tumor cells)
# Crop the selected region and re-normalize coordinates
gse_roi4 <- cropGraphSpace(gse,
                           xmin = 0.8, xmax = 0.95, 
                           ymin = 0.2, ymax = 0.35)
gse_roi4 <- normalizeGraphSpace(gse_roi4, mar = 0, norm.geometry = TRUE)
counts(gse_roi4) <- as(counts(gse_roi4), "dgCMatrix")
logcounts(gse_roi4) <- as(logcounts(gse_roi4), "dgCMatrix")
####################################################################
# Saving GSE objects

# Return to the original directory
setwd(orig_dir)
####################################################################
# Assays as in-memory matrices, so the saved file is self-contained
counts(gse) <- as(counts(gse), "dgCMatrix")
logcounts(gse) <- as(logcounts(gse), "dgCMatrix")

# Save the region of interest
save(gse, file = "data/HD_CCC/gse_spatial_global.RData")
#####
# Assays as in-memory matrices, so the saved file is self-contained
counts(gse_roi1) <- as(counts(gse_roi1), "dgCMatrix")
logcounts(gse_roi1) <- as(logcounts(gse_roi1), "dgCMatrix")

# Save the region of interest
save(gse_roi1, file = "data/HD_CCC/gs_spatial_roi1.RData")
#####
# Assays as in-memory matrices, so the saved file is self-contained
counts(gse_roi2) <- as(counts(gse_roi2), "dgCMatrix")
logcounts(gse_roi2) <- as(logcounts(gse_roi2), "dgCMatrix")

# Save the region of interest
save(gse_roi2, file = "data/HD_CCC/gs_spatial_roi2.RData")
#####
# Assays as in-memory matrices, so the saved file is self-contained
counts(gse_roi3) <- as(counts(gse_roi3), "dgCMatrix")
logcounts(gse_roi3) <- as(logcounts(gse_roi3), "dgCMatrix")

# Save the region of interest
save(gse_roi3, file = "data/HD_CCC/gs_spatial_roi3.RData")
#####
# Assays as in-memory matrices, so the saved file is self-contained
counts(gse_roi4) <- as(counts(gse_roi4), "dgCMatrix")
logcounts(gse_roi4) <- as(logcounts(gse_roi4), "dgCMatrix")

# Save the region of interest
save(gse_roi4, file = "data/HD_CCC/gs_spatial_roi4.RData")