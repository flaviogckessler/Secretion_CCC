# Reference tutorial: https://sysbiolab.github.io/RGraphSpace/articles/spatial-roi-analysis.html

#BiocManager::install("OSTA.data")
#BiocManager::install("VisiumIO")
#BiocManager::install("scrapper")
#BiocManager::install("SingleR")

# Load packages
library("RGraphSpaceExperiment")
library("SingleCellExperiment")
library("scater")
library("SpatialExperiment")
library("OSTA.data")
library("VisiumIO")
library("patchwork")
library("scrapper")
library("SingleR")
library("sf")
##############################################################
# Set original directory
orig_dir <- getwd()
##############################################################
# Load objects
load("data/HD_CCC/gse_spatial_global.RData")

load("data/HD_CCC/gs_spatial_roi1.RData")
load("data/HD_CCC/gs_spatial_roi2.RData")
load("data/HD_CCC/gs_spatial_roi3.RData")
load("data/HD_CCC/gs_spatial_roi4.RData")
##############################################################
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

##########
tag_figure <- function(figure, tag) {
  wrap_elements(full = figure) +
    labs(tag = tag) +
    theme(
      plot.tag = element_text(
        size = 20,
        face = "bold",
        colour = "black"
      ),
      plot.tag.position = "topleft"
    )
}
############################################################
# CROPS
############################################################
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
  geom_sf(aes(geometry = cellseg, fill = celltype), 
          colour = "white",show.legend = TRUE) +
  scale_color_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
  geom_rect(data = roi,
            aes(xmin = xmin, xmax = xmax,ymin = ymin, ymax = ymax),
            inherit.aes = FALSE,fill = NA,colour = "white",
            linetype = "21",linewidth = 1) +
  geom_text(data = roi,
            aes(x = xcenter, y = ycenter, label = label),
            inherit.aes = FALSE,size = 8,fontface = "bold",colour = "white")+
  my_theme

p
##############################################################
q1 <- ggplot(gse_roi1) +
  geom_sf(aes(geometry = cellseg, fill = celltype), colour = "white") +
  #scale_fill_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
  geom_label(data = data.frame(x = 0.03, y = 0.97, label = 1),
             aes(x = x, y = y, label = label),inherit.aes = FALSE,
             colour = "white",fill="grey65",size = 8,fontface = "bold",
             hjust = 0,vjust = 1,label.size = 0,label.padding = unit(0.15, "lines"))+
  my_theme

q2 <- ggplot(gse_roi2) +
  geom_sf(aes(geometry = cellseg, fill = celltype), colour = "white") +
  #scale_fill_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
  geom_label(data = data.frame(x = 0.03, y = 0.97, label = 2),
             aes(x = x, y = y, label = label),inherit.aes = FALSE,
             colour = "white",fill="grey65",size = 8,fontface = "bold",
             hjust = 0,vjust = 1,label.size = 0,label.padding = unit(0.15, "lines"))+
  my_theme

q3 <- ggplot(gse_roi3) +
  geom_sf(aes(geometry = cellseg, fill = celltype), colour = "white") +
  #scale_fill_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
  geom_label(data = data.frame(x = 0.03, y = 0.97, label = 3),
             aes(x = x, y = y, label = label),inherit.aes = FALSE,
             colour = "white",fill="grey65",size = 8,fontface = "bold",
             hjust = 0,vjust = 1,label.size = 0,label.padding = unit(0.15, "lines"))+
  my_theme

q4 <- ggplot(gse_roi4) +
  geom_sf(aes(geometry = cellseg, fill = celltype), colour = "white") +
  #scale_fill_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
  geom_label(data = data.frame(x = 0.03, y = 0.97, label = 4),
             aes(x = x, y = y, label = label),inherit.aes = FALSE,
             colour = "white",fill="grey65",size = 8,fontface = "bold",
             hjust = 0,vjust = 1,label.size = 0,label.padding = unit(0.15, "lines"))+
  my_theme

design <- "AABC 
AADE"

figureA <- (
  (p  + guides(colour = "none")) +
    (q1 + guides(fill = "none")) +
    (q2 + guides(fill = "none")) +
    (q3 + guides(fill = "none")) +
    (q4 + guides(fill = "none")) +
    plot_layout(design = design, guides = "collect")
) &
  scale_fill_manual(
    values = ct_pal,
    limits = names(ct_pal),
    breaks = names(ct_pal),
    name = "Cell type",
    drop = FALSE
  ) &
  theme(
    legend.position = "bottom",
    legend.justification = "center"
  )

figureA
saveRDS(figureA, file = "images/CCC/figureA_1.rds",compress = FALSE)

ggsave("images/CCC/VisiumHD_CRC_crops.png",figureA,
       height = 10,width = 20,units = "in",dpi = 120)
ggsave("images/CCC/VisiumHD_CRC_crops.tiff",figureA,
       height = 11,width = 20,units = "in",dpi = 320,compression = "lzw")
rm(p,q1,q2,q3,q4)
gc()
############################################################
# Cell-cell communication 
############################################################
# Load reticulate, the R <-> Python bridge
library("reticulate")
library("anndataR")

# Stop early if Python was already started in this session with another environment
if (py_available(initialize = FALSE)) {
  stop("Python is already running in this session. Restart R and run this chunk first.")
}

# Set the python environment
# Use reticulate's managed environment
Sys.setenv(RETICULATE_PYTHON = "managed")

# Declare Python and packages: COMMOT and NumPy 1.x (COMMOT breaks on NumPy 2)
py_require(c("commot", "numpy<2"), python_version = "3.10")

# Load LR database
# Check Python is in use
py_config()

# Check that commot is importable (should print TRUE)
print(py_module_available("commot"))

# Import COMMOT into R (used to retrieve LR interactions from CellChatDB)
ct <- reticulate::import("commot")

# Retrieve LR interactions from CellChatDB
db <- ct$pp$ligand_receptor_database(
  species = "human", 
  database = "CellChat", 
  signaling_type = NULL)

names(db) <- c("ligand", "receptor", "pathway", "type")

nrow(db)
head(db)
db |> 
  dplyr::filter(type == "Secreted Signaling") |> 
  dplyr::pull(pathway) |> 
  unique() |>
  sort()

# Select a pathway
# Share of cells expressing the ligand and the receptor of each LR pair,
# overall and per cell type (a cell expresses a gene with at least 1 count)
lr_stats <- lrExpression(gse, lr = db, group = "celltype", min_count = 1)

# Secreted signaling pathways only
lr_stats_secreted <- lr_stats[lr_stats$type == "Secreted Signaling", ]

# Pathways: share of all cells expressing the ligand and the receptor
p1 <- lrExpressionPlot(lr_stats_secreted, level = "pathway") +
  theme(legend.position = "bottom",legend.direction = "horizontal")
# Pathways: share of each cell type expressing the ligands and receptors
p2 <- lrExpressionPlot(lr_stats_secreted, level = "pathway", view = "group")+
  theme(legend.position = "bottom",legend.direction = "horizontal")

# Highlighting the chosen pathways
library(ggplot2)
library(grid)
library(gtable)
highlight_row <- function(p, ymin, ymax,
                          colour = "red",
                          lwd = 2,
                          lty = "21",
                          radius = 2,
                          width = 1,
                          padding = 2) {
  
  # Validate input coordinates
  stopifnot(length(ymin) == length(ymax))
  stopifnot(all(ymin < ymax))
  
  # Retrieve the y-axis limits
  yrange <- ggplot_build(p)$layout$panel_params[[1]]$y.range
  
  # Convert ggplot into a graphical table
  g <- ggplotGrob(p)
  
  # Identify all plotting panels and left axes
  panels <- g$layout[grepl("^panel($|-)", g$layout$name), ]
  axes <- g$layout[grepl("^axis-l($|-)", g$layout$name), ]
  
  # Determine the overall boundaries
  left   <- min(c(panels$l, axes$l))
  right  <- max(panels$r)
  top    <- min(panels$t)
  bottom <- max(panels$b)
  
  # Insert one rectangle for each pair of coordinates
  for (i in seq_along(ymin)) {
    
    ycenter <- (mean(c(ymin[i], ymax[i])) - yrange[1]) /
      diff(yrange)
    
    height <- (ymax[i] - ymin[i]) / diff(yrange)
    
    rectangle <- grid::roundrectGrob(
      x = grid::unit(0.5, "npc"),
      y = grid::unit(ycenter, "npc"),
      width = grid::unit(width, "npc") -
        grid::unit(padding, "mm"),
      height = grid::unit(height, "npc"),
      r = grid::unit(radius, "mm"),
      gp = grid::gpar(
        fill = NA,
        col = colour,
        lwd = lwd,
        lty = lty
      )
    )
    
    g <- gtable::gtable_add_grob(
      g,
      grobs = rectangle,
      t = top,
      b = bottom,
      l = left,
      r = right,
      z = Inf,
      clip = "off",
      name = paste0("highlight_row_", i)
    )
  }
  
  return(g)
}

p1_highlighted <- highlight_row(
  p1,ymin = c(8.5, 10.5),ymax = c(9.5, 11.5),
  colour = "firebrick2",lwd = 1.5,lty = "solid",radius = 1.5,width = 1,padding = 2)

p2_highlighted <- highlight_row(
  p2,ymin = c(8.5, 10.5),ymax = c(9.5, 11.5),
  colour = "firebrick2",lwd = 1.5,lty = "solid",radius = 1.5,width = 1,padding = 2)

figureB <- wrap_elements(full = p1_highlighted) +
  wrap_elements(full = p2_highlighted) +
  plot_layout(widths = c(1, 2))
figureB
# Save figureB
saveRDS(figureB, file = "images/CCC/figureB_1.rds",compress = FALSE)

ggsave("images/CCC/VisiumHD_CRC_pathways.png",figureB,
       height = 9,width = 16,units = "in",dpi = 120)
ggsave("images/CCC/VisiumHD_CRC_pathways.tiff",figureB,
       height = 9,width = 16,units = "in",dpi = 320,compression = "lzw")
rm(p1,p2,p1_highlighted,p2_highlighted)
gc()
#####################
# Which cell types produce and receive TGFb signals in this ROI?
pathway1 <- "SPP1"
pathway2 <- "VEGF"
#####################
# SPP1
db_question <- db[db$pathway==pathway1,]
nrow(db_question)
# Parse ligand and receptor genes
parse_genes <- function(x, genes) {
  intersect(unique(unlist(strsplit(x, "_"))), genes)
}
ligands <- parse_genes(db_question$ligand, rownames(gse))
receptors <- parse_genes(db_question$receptor, rownames(gse))

# Check ligand expression
p1 <- plotDots(gse, features = ligands, group = "celltype") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(y = "Ligands")

# Check receptor expression
p2 <- plotDots(gse, features = receptors, group = "celltype") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(y = "Receptors")

#p1 + p2
#####################
# VEGF
db_question <- db[db$pathway==pathway2,]
nrow(db_question)
# Parse ligand and receptor genes
parse_genes <- function(x, genes) {
  intersect(unique(unlist(strsplit(x, "_"))), genes)
}
ligands <- parse_genes(db_question$ligand, rownames(gse))
receptors <- parse_genes(db_question$receptor, rownames(gse))

# Check ligand expression
p3 <- plotDots(gse, features = ligands, group = "celltype") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(y = "Ligands")

# Check receptor expression
p4 <- plotDots(gse, features = receptors, group = "celltype") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(y = "Receptors")

#(p1 + p2) / (p3 + p4)
######################
# Figure C
plots <- list(p1, p2, p3, p4)

max_average <- max(
  sapply(plots, function(p) max(p$data$Average, na.rm = TRUE))
)

max_detected <- max(
  sapply(plots, function(p) max(p$data$NumDetected, na.rm = TRUE))
)

row_label <- function(label, size = 14) {
  wrap_elements(
    panel = textGrob(
      label,
      rot = 90,
      gp = gpar(
        fontsize = size,
        fontface = "bold",
        col = "black")))
}

common_scales <- list(
  scale_colour_viridis_c(
    name = "Average expression",
    limits = c(0, max_average)
  ),
  scale_size_continuous(
    name = "Cells expressing",
    limits = c(0, max_detected),
    labels = scales::label_percent(accuracy = 1),
    range = c(1, 6)
  ),
  guides(
    colour = guide_colourbar(order = 1),
    size = guide_legend(order = 2)))

design <- "
ABC
DEF
"

figureC <- (
  row_label("SPP1 pathway") +
    (p1 + common_scales) +
    (p2 + common_scales) +
    row_label("VEGF pathway") +
    (p3 + common_scales) +
    (p4 + common_scales) +
    plot_layout(
      design = design,
      widths = c(0.08, 1, 1),
      guides = "collect"
    )
) &
  theme(
    legend.position = "right",
    legend.box = "vertical"
  )

figureC
# saving figure C
ggsave("images/CCC/VisiumHD_CRC_figureC_1.png",figureC,
       height = 8,width = 8,units = "in",dpi = 120)
ggsave("images/CCC/VisiumHD_CRC_figureC_1.tiff",figureC,
       height = 8,width = 8,units = "in",dpi = 320,compression = "lzw")
rm(p1,p2,p3,p4)
gc()
######################
figureA <- tag_figure(figureA, "A")
figureB <- tag_figure(figureB, "B")
figureC <- tag_figure(figureC, "C")

bottom_row <- (figureB | figureC) +
  plot_layout(widths = c(0.72, 0.36))

figure1 <- (figureA / bottom_row) +
  plot_layout(heights = c(0.62, 0.38))

#figure1
# Save figureC
saveRDS(figureC, file = "images/CCC/figureC_1.rds",compress = FALSE)

ggsave("images/CCC/VisiumHD_CRC_figure1.png",figure1,
       height = 25,width = 25,units = "in",dpi = 120)
ggsave("images/CCC/VisiumHD_CRC_figure1.tiff",figure1,
       height = 25,width = 25,units = "in",dpi = 320,compression = "lzw")
