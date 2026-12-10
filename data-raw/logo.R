## Code to draw the package hex sticker (man/figures/logo.png).
##
## The artwork is made with ihydro itself: the example DEM is processed with
## process_hydrology(), and the largest catchment in it is drawn as shaded
## relief with its stream network on top (line width by Strahler order).
## The line chart shows what fasttrib_points() extracts along the main stem:
## the share of the upstream catchment under two land cover classes, from a
## point in the upper watershed (left, pale marker) to the outlet (right,
## orange marker). The same two markers are on the map.
##
## Run from the package root:
##   source("data-raw/logo.R")
##
## Needs (besides ihydro and its dependencies): hexSticker, ggplot2, and the
## WhiteboxTools binary (whitebox::install_whitebox()).
## After changing the logo, refresh the pkgdown favicons with
##   pkgdown::build_favicons(overwrite = TRUE)

library(ihydro)
library(ggplot2)
library(hexSticker)

# Settings -------------------------------------------------------------------

out_file <- file.path("man", "figures", "logo.png")
out_dpi <- 300 # 300 dpi gives the usual 518 x 600 px sticker

col_bg <- "#0B2239" # hexagon fill
col_border <- "#4FB3D9" # hexagon border
col_name <- "#FFFFFF" # package name
col_terrain <- c("#12414D", "#1F6A6B", "#4E9A82", "#9CC79A") # low -> high
col_stream <- c("#BFE9FF", "#FFFFFF") # headwaters -> main stem
col_casing <- "#0B2239" # dark outline under the streams
col_ends <- c("#FFE9A3", "#FF8A1F") # upstream and downstream end of the chart
col_cover <- c("#F2D7A0", "#7FB8E6") # lines of the chart, one per land cover class

# The chart covers the main stem from this fraction of its length (0 is the
# headwater) down to the outlet
chart_from <- 0.2
# Land cover classes drawn, by rank (1 is the most common class, which is
# left out because it dwarfs the others)
cover_ranks <- c(2, 3)
col_axis <- "#6F8BA6" # axes of the chart

# Package name font: Montserrat from Google Fonts, or the font shipped with
# hexSticker when it cannot be downloaded.
name_font <- tryCatch(
  {
    sysfonts::font_add_google("Montserrat", "logo_font", regular.wt = 600)
    "logo_font"
  },
  error = function(e) "Aller_Rg"
)

# Hydrology ------------------------------------------------------------------

work_dir <- file.path(tempdir(), "ihydro_logo")
dir.create(work_dir, showWarnings = FALSE)

dem <- ex_data("elev_ned_30m.tif")

hydro <- process_hydrology(
  dem = dem,
  output_filename = file.path(work_dir, "hydrology.gpkg"),
  burn_streams = ex_data("streams.shp"),
  burn_depth = 5,
  burn_slope_dist = 500,
  burn_slope_depth = 5,
  min_length = 10,
  depression_corr = "breach",
  threshold = 100L,
  pwise_dist = FALSE
)

attrs <- read_ihydro(hydro, "stream_links_attr")
streams <- read_ihydro(hydro, "stream_lines") |>
  dplyr::left_join(
    dplyr::select(attrs, link_id, trib_id, StOrd_Str, USChnLn_Fr),
    by = "link_id"
  )

# The catchment drawn is the largest one that is whole, i.e. that does not
# run into the edge of the DEM. It is searched for among the links with the
# most channel upstream.
candidates <- attrs$link_id[order(-attrs$USChnLn_Fr)][1:150]
catchments <- get_catchment(hydro, link_id = candidates)
dem_edge <- read_ihydro(hydro, "DEM_Extent") |>
  sf::st_geometry() |>
  sf::st_cast("MULTILINESTRING")
whole <- lengths(sf::st_is_within_distance(catchments, dem_edge, 1)) == 0
catchments <- catchments[whole, ]
catchment <- catchments[which.max(sf::st_area(catchments)), ]

# Streams of that catchment (a stream line ends up to one DEM cell outside
# its subbasin), drawn from the headwaters down so that the larger streams
# end up on top
streams <- streams |>
  sf::st_filter(
    sf::st_buffer(catchment, terra::res(dem)[1]),
    .predicate = sf::st_within
  ) |>
  dplyr::arrange(StOrd_Str)

# Main stem ------------------------------------------------------------------

# The main stem is made of the links of the outlet's tributary, here in
# downstream order and without its upper end. The two ends of what is left
# are marked on the map and on the chart.
main_stem <- streams |>
  dplyr::filter(trib_id == trib_id[link_id == catchment$link_id]) |>
  dplyr::filter(USChnLn_Fr >= chart_from * max(USChnLn_Fr)) |>
  dplyr::arrange(USChnLn_Fr)

ends <- main_stem[c(1, nrow(main_stem)), ]
sf::st_geometry(ends) <- sf::st_line_sample(ends, sample = c(0, 1)) |>
  sf::st_cast("POINT") |>
  _[c(1, 4)] # start of the first link, end of the last one

# Land cover upstream of the main stem ---------------------------------------

land_cover_file <- file.path(work_dir, "LC.tif")
ex_data("landuse_r.tif") |>
  setNames("LC") |>
  terra::writeRaster(land_cover_file, overwrite = TRUE)

loi <- process_loi(
  dem = dem,
  cat_inputs = list(landcover = land_cover_file),
  output_filename = file.path(work_dir, "loi.gpkg")
)

link_attrs <- fasttrib_points(
  input = hydro,
  out_filename = file.path(work_dir, "link_attributes.csv"),
  loi_file = loi$outfile,
  link_id = main_stem$link_id,
  weighting_scheme = "lumped"
)

# One row per link and land cover class, for the classes drawn, with the
# distance of the link along the main stem
cover <- link_attrs |>
  tidyr::pivot_longer(-link_id, names_to = "class", values_to = "prop") |>
  dplyr::mutate(
    dist = main_stem$USChnLn_Fr[match(link_id, main_stem$link_id)]
  )
class_rank <- names(sort(tapply(cover$prop, cover$class, sum), decreasing = TRUE))
cover <- cover |>
  dplyr::filter(class %in% class_rank[cover_ranks]) |>
  dplyr::mutate(class = factor(class, levels = class_rank[cover_ranks]))

# Shaded relief --------------------------------------------------------------

# Hillshade of an exaggerated DEM (the terrain is nearly flat), lit from the
# north-west
dem_exag <- dem * 6
shade <- terra::shade(
  terra::terrain(dem_exag, "slope", unit = "radians"),
  terra::terrain(dem_exag, "aspect", unit = "radians"),
  angle = 40,
  direction = 315
)

relief <- c(dem, shade) |>
  terra::crop(terra::vect(catchment), mask = TRUE) |>
  terra::disagg(fact = 3, method = "bilinear") |>
  terra::mask(terra::vect(catchment)) |>
  as.data.frame(xy = TRUE, na.rm = TRUE)
names(relief) <- c("x", "y", "elev", "shade")

# Colour = elevation tint, darkened or lightened by the hillshade
rescale01 <- function(x) (x - min(x)) / (max(x) - min(x))
tint <- grDevices::colorRamp(col_terrain)(rescale01(relief$elev))
light <- 0.55 + 0.75 * rescale01(pmax(relief$shade, 0))
relief$fill <- grDevices::rgb(pmin(tint * light, 255), maxColorValue = 255)

# Artwork --------------------------------------------------------------------

# Line widths by Strahler order, for the streams and their dark casing
lw_range <- c(0.12, 0.85)

artwork <- ggplot() +
  geom_raster(data = relief, aes(x, y, fill = I(fill))) +
  geom_sf(
    data = streams,
    aes(linewidth = StOrd_Str + 2),
    colour = col_casing,
    alpha = 0.45,
    lineend = "round"
  ) +
  geom_sf(
    data = streams,
    aes(linewidth = StOrd_Str, colour = StOrd_Str),
    lineend = "round"
  ) +
  geom_sf(
    data = ends,
    aes(fill = I(col_ends)),
    shape = 21,
    size = 1.1,
    stroke = 0.35,
    colour = col_bg
  ) +
  scale_linewidth(range = lw_range, limits = c(1, max(streams$StOrd_Str) + 2)) +
  scale_colour_gradientn(colours = col_stream) +
  coord_sf(datum = NA, expand = FALSE, clip = "off") +
  theme_void() +
  theme(legend.position = "none")

# Chart ----------------------------------------------------------------------

# Land cover of the upstream catchment against the distance along the main
# stem, with the markers of the two ends of the main stem under the axis
dist_range <- range(cover$dist)

chart <- ggplot() +
  annotate(
    "segment",
    x = dist_range[1],
    xend = c(dist_range[2], dist_range[1]),
    y = 0,
    yend = c(0, max(cover$prop)),
    colour = col_axis,
    linewidth = 0.25,
    lineend = "round"
  ) +
  geom_line(
    data = cover,
    aes(dist, prop, colour = class),
    linewidth = 0.6,
    lineend = "round",
    linejoin = "round"
  ) +
  annotate(
    "point",
    x = dist_range,
    y = -0.13 * max(cover$prop),
    colour = col_ends,
    size = 0.8
  ) +
  scale_colour_manual(values = setNames(col_cover, class_rank[cover_ranks])) +
  coord_cartesian(clip = "off") +
  theme_void() +
  theme(legend.position = "none")

# Sticker --------------------------------------------------------------------

logo <- sticker(
  subplot = artwork,
  s_x = 1,
  s_y = 0.87,
  s_width = 1.4,
  s_height = 1.4,
  package = "ihydro",
  p_x = 1.2,
  p_y = 1.48,
  p_size = 20,
  p_color = col_name,
  p_family = name_font,
  h_fill = col_bg,
  h_color = col_border,
  h_size = 1.4,
  filename = out_file,
  dpi = out_dpi
)

# The chart goes in the empty corner under the catchment
logo <- logo +
  geom_subview(subview = chart, x = 0.74, y = 0.45, width = 0.5, height = 0.34)

save_sticker(out_file, logo, dpi = out_dpi)
