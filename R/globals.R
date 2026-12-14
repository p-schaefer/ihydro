# Column names used unquoted in dplyr, tidyr and sf code (data masking).
# Declaring them stops R CMD check from reporting "no visible binding for
# global variable". Add a name here when new code uses a new column this way.
utils::globalVariables(c(
  "ID", "STRM_VAL", "USChnLn_Fr", "catchment_area", "data2", "data_group",
  "data_type", "destination", "destination_catchment",
  "destination_link_id", "destination_point", "directed_path_length",
  "dist_below", "ds_path", "dslink_id", "dslink_id1", "dstrib_id",
  "dstrib_id1", "from_cell", "from_link", "from_trib", "geom", "geometry",
  "join_id", "layer_name", "leg_length", "leg_length_p1", "leg_length_p2",
  "link_class", "link_id", "link_id_new", "link_lngth", "link_type",
  "loi_var_nms", "midpoint", "name", "nth", "origin", "origin_catchment",
  "origin_id", "origin_link_id", "origin_p1", "origin_p2", "origin_point",
  "point_dist", "pointid", "pour_point_id", "sbbsn_area", "table_name",
  "target", "to_cell", "to_link", "to_trib", "top_dist", "trib_id",
  "trib_id2", "unn_group", "uslink_id", "uslink_id1", "ustrib_id",
  "ustrib_id1", "value", "virtual", "weight", "weighted_sum"
))
