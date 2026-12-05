# install the package
#install.packages('wallace')#skip. pre-installed from github due to R version
issues
# load the package
library(wallace)
# run the app
run_wallace()


library(raster)
r <- raster("I:/Final_rasters/Truly_final")
# an example for the common CRS called WGS84 (a latitude / longitude projection)
# the text format for these CRS's is called proj4
crs(r) <- crs("+proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs")
# save the raster with defined CRS to file
writeRaster(r, path_to_new_projected_raster_file)



library(webshot)
webshot::install_phantomjs()


#Convert CRS for Occurrences

library(sf)

# 1. Read the CSV
df <- read.csv("I:/Occurence/Birds/HawaiianCoot_Occurance_Finalx.csv")

# 2. Convert to spatial points, declaring the ORIGINAL CRS (WGS84 lat/long)
pts <- st_as_sf(df, coords = c("longitude", "latitude"), crs = 4326)

# 3. Reproject to NAD83 / UTM Zone 4N
pts_utm <- st_transform(pts, crs = 26904)

# Confirm
st_crs(pts_utm)

# 4. Add projected X/Y columns (meters) and save as CSV
coords <- st_coordinates(pts_utm)
out <- cbind(st_drop_geometry(pts_utm), x_utm = coords[, 1], y_utm = coords[, 2])
write.csv(out, "coot_occurrences_utm4N.csv", row.names = FALSE)
write.csv(out, file.path("I:/Final_rasters", "coot_occurrences_utm4N.csv"), row.names = FALSE)
# Or save as a spatial file
st_write(pts_utm, "coot_occurrences_utm4N.gpkg")





#Mallard and Duck map
library(terra)
library(ecospat)
library(ade4)
library(ggplot2)

r <- rast("I:/Final_rasters/Truly_final/dist_null_final2.tif")
s <- rast("I:/Final_rasters/Truly_final/elevation_null.tif")
m <- rast("I:/Final_rasters/Truly_final/land_WGS.tif")
q <- rast("I:/Final_rasters/Truly_final/soil_finalz.tif")

# Layers must share the same extent and resolution before stacking.
# Use the elevation raster as the template (change if you prefer another).
r <- resample(r, s, method = "bilinear")   # continuous -> bilinear
m <- resample(m, s, method = "near")       # categorical (land cover) -> near
q <- resample(q, s, method = "near")       # use "bilinear" if soil is continuous

env <- c(r, s, m, q)                       # stack: 4 layers
names(env) <- c("dist", "elev", "land", "soil")
env                                        # check: should say nlyr = 4

# Background extent (shapefile -> vect)
bg_ext <- vect("I:/Final_rasters/WGS/extent_CRS.shp")
env <- crop(env, bg_ext)
env <- mask(env, bg_ext)
plot(env)                                  # sanity check

# Occurrences
mallard <- read.csv("I:/Occurence/Birds/Mallard_Occurance_Finalx.csv")
duck    <- read.csv("I:/Occurence/Birds/HawaiianDuck_Occurance_Finalx.csv")
names(mallard); names(duck)                # find your coordinate column names

x_col <- "longitude"   # <- change to match the names printed above
y_col <- "latitude"
env_names <- names(env)

n_bg_mallard <- 255
n_bg_duck    <- 235

duck <- read.csv("I:/Occurence/Birds/HawaiianDuck_Occurance_Finalx.csv")
mallard   <- read.csv("I:/Occurence/Birds/Mallard_Occurance_Finalx.csv")

get_env <- function(pts) {
  xy  <- pts[, c(x_col, y_col)]
  val <- terra::extract(env, xy, ID = FALSE)
  out <- cbind(x = xy[, 1], y = xy[, 2], val)
  out[complete.cases(out), ]              # drop points falling on NA cells
}
occ_mallard <- get_env(mallard)
occ_duck    <- get_env(duck)
cat("Mallard occurrences with env data:", nrow(occ_mallard), "\n")
cat("Duck occurrences with env data:   ", nrow(occ_duck), "\n")


set.seed(123)   # reproducible
sample_bg <- function(n) {
  bg <- spatSample(env, size = n * 2, method = "random",
                   na.rm = TRUE, xy = TRUE, values = TRUE)
  bg <- bg[complete.cases(bg), ]
  bg[sample(nrow(bg), n), ]               # exactly n points
}
bg_mallard <- sample_bg(n_bg_mallard)
bg_duck    <- sample_bg(n_bg_duck)

# Optional: save background points
write.csv(bg_mallard, "background_mallard_255.csv", row.names = FALSE)
write.csv(bg_duck,    "background_nene_235.csv",    row.names = FALSE)


#PCA 

clim_all <- rbind(bg_mallard[, env_names], bg_duck[, env_names])

pca_env <- dudi.pca(clim_all, center = TRUE, scale = TRUE,
                    scannf = FALSE, nf = 2)

# Variance explained
var_exp <- round(100 * pca_env$eig / sum(pca_env$eig), 1)
cat("PC1:", var_exp[1], "%  PC2:", var_exp[2], "%\n")
print(pca_env$co)   # variable loadings on PC1/PC2

# Project everything into the PCA space
scores_clim   <- pca_env$li                                         # global
scores_bg_mal <- suprow(pca_env, bg_mallard[, env_names])$li
scores_bg_duck <- suprow(pca_env, bg_duck[,    env_names])$li
scores_mal    <- suprow(pca_env, occ_mallard[, env_names])$li
scores_duck    <- suprow(pca_env, occ_duck[,    env_names])$li


#PCA Scatterplot 

pca_df <- rbind(
  data.frame(scores_bg_mal, group = "Mallard background"),
  data.frame(scores_bg_duck, group = "Duck background"),
  data.frame(scores_mal,    group = "Mallard occurrences"),
  data.frame(scores_duck,    group = "Duck occurrences")
)
colnames(pca_df)[1:2] <- c("PC1", "PC2")
pca_df$group <- factor(pca_df$group, levels = c("Mallard background",
                                                "Duck background", "Mallard occurrences", "Duck occurrences"))

# Variable arrows (scaled to fit plot)
arrows <- pca_env$co
colnames(arrows) <- c("PC1", "PC2")
arrows$var <- rownames(arrows)
k <- 0.8 * max(abs(pca_df[, 1:2])) / max(abs(arrows[, 1:2]))

p_pca <- ggplot(pca_df, aes(PC1, PC2, colour = group, shape = group)) +
  geom_hline(yintercept = 0, colour = "grey80") +
  geom_vline(xintercept = 0, colour = "grey80") +
  geom_point(alpha = 0.6, size = 2) +
  stat_ellipse(data = subset(pca_df, grepl("occurrences", group)),
               level = 0.95, linewidth = 0.8) +
  geom_segment(data = arrows, inherit.aes = FALSE,
               aes(x = 0, y = 0, xend = PC1 * k, yend = PC2 * k),
               arrow = arrow(length = unit(0.2, "cm"))) +
  geom_text(data = arrows, inherit.aes = FALSE,
            aes(x = PC1 * k * 1.1, y = PC2 * k * 1.1, label = var)) +
  scale_colour_manual(values = c("grey70", "tan", "darkgreen", "firebrick")) +
  scale_shape_manual(values = c(1, 1, 16, 17)) +
  labs(x = paste0("PC1 (", var_exp[1], "%)"),
       y = paste0("PC2 (", var_exp[2], "%)"),
       colour = NULL, shape = NULL,
       title = "Environmental PCA: Mallard vs Hawaiian duck") +
  theme_bw()
print(p_pca)
ggsave("PCA_scatter.png", p_pca, width = 8, height = 6, dpi = 300)


#Kernal-smoothed niche densities 
# Add occurrences to the environmental space so no occurrence falls off the grid
scores_bg_mal  <- rbind(scores_bg_mal,  scores_mal)
scores_bg_duck <- rbind(scores_bg_duck, scores_duck)
scores_clim    <- rbind(scores_bg_mal,  scores_bg_duck)

R <- 100   # grid resolution
z_mal <- ecospat.grid.clim.dyn(glob = scores_clim, glob1 = scores_bg_mal,
                               sp = scores_mal, R = R, th.sp = 0)
z_duck <- ecospat.grid.clim.dyn(glob = scores_clim, glob1 = scores_bg_duck,
                               sp = scores_duck, R = R, th.sp = 0)
# ---- 8. Niche overlap (Schoener's D and Hellinger's I) ----------------------
overlap <- ecospat.niche.overlap(z_mal, z_duck, cor = TRUE)
cat("Schoener's D =", round(overlap$D, 3),
    " | Hellinger's I =", round(overlap$I, 3), "\n")

eq_test  <- ecospat.niche.equivalency.test(z_mal, z_duck, rep = 100)
sim_test <- ecospat.niche.similarity.test(z_mal, z_duck, rep = 100,
                                          rand.type = 2)

par(mfrow = c(1, 2))
ecospat.plot.overlap.test(eq_test,  "D", "Equivalency")
ecospat.plot.overlap.test(sim_test, "D", "Similarity")
par(mfrow = c(1, 1))

#final niche overlap plot 

png("Niche_overlap.png", width = 2400, height = 2000, res = 300)
ecospat.plot.niche.dyn(z_mal, z_duck, quant = 0.25, interest = 2,
                       title = paste0("Niche overlap  (D = ",
                                      round(overlap$D, 3), ")"),
                       name.axis1 = paste0("PC1 (", var_exp[1], "%)"),
                       name.axis2 = paste0("PC2 (", var_exp[2], "%)"),
                       colZ1 = "darkgreen", colZ2 = "firebrick")
ecospat.shift.centroids(scores_mal, scores_duck, scores_bg_mal, scores_bg_duck)
dev.off()

# Also show it on screen
ecospat.plot.niche.dyn(z_mal, z_duck, quant = 0.25, interest = 2,
                       title = "Niche overlap: Mallard (green) vs Hawaiian Duck (red)",
                       name.axis1 = "PC1", name.axis2 = "PC2",
                       colZ1 = "darkgreen", colZ2 = "firebrick")
ecospat.shift.centroids(scores_mal, scores_duck, scores_bg_mal, scores_bg_duck)


dyn <- ecospat.niche.dyn.index(z_mal, z_duck, intersection = 0.1)
print(round(dyn$dynamic.index.w, 3))

#summary 
summary_tab <- data.frame(
  D = overlap$D, I = overlap$I,
  p_equivalency_D = eq_test$p.D,
  p_similarity_D  = sim_test$p.D,
  PC1_var = var_exp[1], PC2_var = var_exp[2]
)
write.csv(summary_tab, "niche_overlap_summary.csv", row.names = FALSE)
print(summary_tab)


#Map comparing Hybridization Risk 

env_df <- as.data.frame(env, xy = TRUE, cells = TRUE, na.rm = TRUE)
cell_scores <- suprow(pca_env, env_df[, names(env)])$li

# Helper: read a niche density grid (z.uncor) at a set of PCA scores
get_dens <- function(z, scores) {
  ex <- terra::extract(z$z.uncor, as.matrix(scores[, 1:2]))
  ex[, ncol(ex)]
}

# ---- 13b. Continuous niche suitability rasters -----------------------------
template <- rast(env[[1]])                 # empty raster, same grid as env

mal_r  <- template; mal_r[env_df$cell]  <- get_dens(z_mal, cell_scores)
duck_r <- template; duck_r[env_df$cell] <- get_dens(z_duck, cell_scores)
names(mal_r)  <- "mallard"
names(duck_r) <- "hawaiian_duck"

# ---- 13c. Binary maps (threshold = 10th percentile at occurrences) ---------
# Cells at least as suitable as 90% of each species' own occurrences
th_mal  <- quantile(get_dens(z_mal, scores_mal),  0.10, na.rm = TRUE)
th_duck <- quantile(get_dens(z_duck, scores_duck), 0.10, na.rm = TRUE)

mal_bin  <- mal_r  >= th_mal
duck_bin <- duck_r >= th_duck

# ---- 13d. Overlap classes ---------------------------------------------------
# 0 = neither, 1 = mallard only, 2 = duck only, 3 = both (hybridization risk)
overlap <- mal_bin * 1 + duck_bin * 2
levels(overlap) <- data.frame(value = 0:3,
                              class = c("Neither", "Mallard only",
                                        "Hawaiian duck only",
                                        "Both (hybridization risk)"))

# ---- 13e. Continuous hybridization risk ------------------------------------
# Geometric mean of the two suitabilities: high only where BOTH are high
risk <- sqrt(mal_r * duck_r)
risk <- risk / max(values(risk), na.rm = TRUE)   # rescale 0-1
names(risk) <- "hybridization_risk"

# ---- 13f. Plots -------------------------------------------------------------
overlap_cols <- c("grey90", "darkgreen", "firebrick", "purple")

png("Hybridization_overlap_map.png", width = 3000, height = 2400, res = 300)
plot(overlap, col = overlap_cols,
     main = "Niche overlap in geographic space")
lines(bg_ext, col = "grey40")
points(occ_mallard$x, occ_mallard$y, pch = 16, cex = 0.6, col = "black")
points(occ_duck$x,    occ_duck$y,    pch = 17, cex = 0.6, col = "white")
legend("bottomleft", legend = c("Mallard occurrence", "Hawaiian duck occurrence"),
       pch = c(16, 17), col = c("black", "white"), pt.bg = "grey",
       bg = "grey60", cex = 0.8)
dev.off()

png("Hybridization_risk_map.png", width = 3000, height = 2400, res = 300)
plot(risk, col = hcl.colors(100, "YlOrRd", rev = TRUE),
     main = "Relative hybridization risk (mallard x Hawaiian duck)")
lines(bg_ext, col = "grey40")
dev.off()

# On-screen versions
plot(overlap, col = overlap_cols, main = "Niche overlap in geographic space")
lines(bg_ext, col = "grey40")
plot(risk, col = hcl.colors(100, "Inferno", rev = TRUE),
     main = "Relative hybridization risk")
lines(bg_ext, col = "grey40")

# ---- 13g. Area of each class (km^2) ----------------------------------------
area_tab <- zonal(cellSize(overlap, unit = "km"), overlap, fun = "sum", na.rm = TRUE)
names(area_tab) <- c("class", "area_km2")
area_tab$percent <- round(100 * area_tab$area_km2 / sum(area_tab$area_km2), 1)
print(area_tab)
write.csv(area_tab, "overlap_area_by_class.csv", row.names = FALSE)

# ---- 13h. Save rasters for GIS ---------------------------------------------
writeRaster(overlap, "overlap_classes.tif", overwrite = TRUE)
writeRaster(risk,    "hybridization_risk.tif", overwrite = TRUE)
