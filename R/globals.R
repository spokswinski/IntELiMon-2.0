# Column names used unquoted inside data.table and lidR expressions, so R CMD check and lintr do not report them as undefined
utils::globalVariables(c(
  ".", "Classification", "TreeID", "X", "Y", "Z", "crosses_ground", "entering", "hag", "hits", "p", "pad", "status",
  "treeID", "volume"
))
