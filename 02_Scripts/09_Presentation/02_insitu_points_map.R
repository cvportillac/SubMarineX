# =============================================================================
# Presentation figure for the "Datos" slide: location of the in situ profiles
# (Argo floats = PR_PF, CTD casts = PR_CT) used to validate GLORYS12V1,
# 1993-2022, inside the four EEZs. Same frame as the study-area map.
# Input : 05_Results/02_Validation/02_Matchups/matchups_YYYY.csv.gz (profiles actually
#         compared with GLORYS; validation uses Argo = PR_PF and CTD = PR_CT_CTD only)
#         03_Data/03_EEZ/eez_southeast_pacific.gpkg
# Output: 05_Results/09_Presentation_figures/Fig_insitu_profiles_map.png (+ counts csv)
# Run from the repository root:  Rscript 02_Scripts/09_Presentation/02_insitu_points_map.R
# =============================================================================
suppressPackageStartupMessages({ library(sf); library(ggplot2) })
sf_use_s2(FALSE)
OUT <- "05_Results/09_Presentation_figures"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

fs  <- list.files("05_Results/02_Validation/02_Matchups", pattern = "^matchups_\\d{4}\\.csv\\.gz$", full.names = TRUE)
pr  <- do.call(rbind, lapply(fs, function(f) {
  d <- read.csv(gzfile(f))[, c("profile_id", "category", "lat", "lon")]
  d[!duplicated(d$profile_id), ]
}))
pr  <- pr[pr$category %in% c("PR_PF", "PR_CT_CTD") & !duplicated(pr$profile_id), ]
pr$fuente <- ifelse(pr$category == "PR_PF", "Argo", "CTD")

EEZ <- "03_Data/03_EEZ/eez_southeast_pacific.gpkg"
eez <- do.call(rbind, lapply(st_layers(EEZ)$name, function(l) st_read(EEZ, layer = l, quiet = TRUE)[, "country"]))
eez <- st_make_valid(eez)
pts <- st_as_sf(pr, coords = c("lon", "lat"), crs = 4326)
pts <- pts[lengths(st_intersects(pts, eez)) > 0, ]               # inside an EEZ
pts <- pts[order(pts$fuente == "CTD"), ]                         # CTD drawn on top
n   <- table(pts$fuente)
write.csv(as.data.frame(n), file.path(OUT, "insitu_profiles_counts.csv"), row.names = FALSE)
print(n); cat("Total:", sum(n), "\n")

g <- ggplot()
if (requireNamespace("rnaturalearth", quietly = TRUE))
  g <- g + geom_sf(data = rnaturalearth::ne_countries(scale = 50, returnclass = "sf"), fill = "grey85", colour = "white", linewidth = 0.2)
g <- g + geom_sf(data = eez, fill = "#F1ECF5", colour = "grey45", linewidth = 0.25) +
  geom_sf(data = pts, aes(colour = fuente), size = 0.15, alpha = 0.6, shape = 16) +
  scale_colour_manual(values = c(Argo = "#1F7A80", CTD = "#C8641E"), name = NULL,
                      labels = c(Argo = sprintf("Argo (%s)", format(n["Argo"], big.mark = " ")),
                                 CTD  = sprintf("CTD (%s)",  format(n["CTD"],  big.mark = " ")))) +
  guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 1))) +
  coord_sf(xlim = c(-95, -66), ylim = c(-58, 13), expand = FALSE) +
  theme_minimal(base_size = 7) +
  theme(legend.position = c(0.30, 0.10), legend.background = element_rect(fill = "white", colour = NA),
        panel.grid = element_line(colour = "grey92"))
ggsave(file.path(OUT, "Fig_insitu_profiles_map.png"), g, width = 2.2, height = 4.0, dpi = 300, bg = "white")
cat("Figure in", OUT, "\n")
