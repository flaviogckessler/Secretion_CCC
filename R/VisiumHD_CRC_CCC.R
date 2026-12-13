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
  #geom_label(data = roi,
  #           aes(x = xcenter, y = ycenter, label = label),
  #           inherit.aes = FALSE,
  #           colour = "white",fill="grey65",size = 8,fontface = "bold",
  #           hjust = 0,vjust = 1,label.size = 0,label.padding = unit(0.15, "lines"))+
  my_theme

p
##############################################################
q1 <- ggplot(gse_roi1) +
  geom_sf(aes(geometry = cellseg, fill = celltype), colour = "white") +
  #scale_fill_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
  geom_label(data = data.frame(x = 0.03, y = 0.97, label = 3),
             aes(x = x, y = y, label = label),inherit.aes = FALSE,
             colour = "white",fill="grey65",size = 8,fontface = "bold",
             hjust = 0,vjust = 1,label.size = 0,label.padding = unit(0.15, "lines"))+
  my_theme

q2 <- ggplot(gse_roi2) +
  geom_sf(aes(geometry = cellseg, fill = celltype), colour = "white") +
  #scale_fill_manual(values = ct_pal, name = "Cell type") +
  annotation_gspace_scalebar(box = TRUE,position = "bottomleft") +
  geom_label(data = data.frame(x = 0.03, y = 0.97, label = 3),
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
  geom_label(data = data.frame(x = 0.03, y = 0.97, label = 3),
             aes(x = x, y = y, label = label),inherit.aes = FALSE,
             colour = "white",fill="grey65",size = 8,fontface = "bold",
             hjust = 0,vjust = 1,label.size = 0,label.padding = unit(0.15, "lines"))+
  my_theme

design <- "AABC 
AADE"
figure <- p + q1 + q2 + q3 + q4 +
  plot_layout(design = design, guides = "collect") &
  theme(legend.position = "bottom")

figure

figure <- (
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

figure
