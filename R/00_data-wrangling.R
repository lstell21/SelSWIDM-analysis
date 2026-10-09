# CONSTANTS ----
MERGE_ROOT_DIR        <- "./data/split"
SS_DATA_COMPLETE_PATH <- "./data/simulation-summary-complete.csv"
SS_DATA_FILTERED_PATH <- "./data/simulation-summary-filtered.csv"
RS_DATA_COMPLETE_PATH <- "./data/round-summary-complete.csv"
RS_DATA_FILTERED_PATH <- "./data/round-summary-filtered.csv"


# DESIGNS ----
# Each simulation batch is a separate design with its own split directory and
# its own merge cache. The pipeline previously handled one batch at a time,
# which meant hot-swapping data/split and renaming the outputs by hand.
# Registering designs here lets them live side by side; add a row to run a
# further batch (a restricted-prior design, say) without touching anything else.
DESIGNS <- list(
  main = list(split = "./data/split",       prefix = "./data/"),
  w0   = list(split = "./data/runB/merged", prefix = "./data/runB/")
)

# Merge-cache path for one design. Deliberately consistent with the constants
# above, so the "main" design reuses a merge that already exists.
design_cache_path <- function(design, type = c("simulation", "round"), filter) {
  type <- match.arg(type)
  d <- DESIGNS[[design]]
  if (is.null(d)) stop("unknown design: ", design, call. = FALSE)
  paste0(d$prefix, type, "-summary-",
         if (filter) "filtered" else "complete", ".csv")
}


# LOCAL HELPER FUNCTIONS ----

# Guard against batches with nb.ep.structure = both (or static). The analysis
# functions assume ONE dynamic epidemic per simulation: net.dynamic.* is the
# outcome, and the round-summary helpers take "the last active-epidemic round
# per sim.cnt". With ep.structure = both the generator runs a static epidemic
# and then a dynamic one on the same pre-epidemic network, so every sim.cnt has
# two active-epidemic phases in the round summary and net.static.* carries the
# paired outcome. Reading such a batch here would silently analyse the dynamic
# phase only. A BOTH-aware reader needs (1) a phase index per sim.cnt in the
# round summary, (2) both net.static.pct.rec and net.dynamic.pct.rec as
# outcomes, and (3) design registration in DESIGNS with the structure named.
assert_dynamic_only <- function(data, what = "data") {
  if ("nb.ep.structure" %in% names(data)) {
    structs <- unique(as.character(data$nb.ep.structure))
    if (!identical(structs, "dynamic")) {
      stop(what, " contains nb.ep.structure = ", paste(structs, collapse = ", "),
           "; the pipeline only handles 'dynamic' (see assert_dynamic_only()).",
           call. = FALSE)
    }
  }
  invisible(data)
}



# Recursively reads and merges all CSVs
# filename        - the filename of the CSVs to read
# merge_root_dir  - the root directory to read the CSVs from
read_and_merge_csvs <- function(filename, merge_root_dir = MERGE_ROOT_DIR) {
  merged <- NULL
  dirs <- list.dirs(merge_root_dir, recursive = FALSE)
  for (d in dirs) {
    csvFilepath <- paste(d, "/data/nunnerbuskens/", filename, sep = "")
    csvContent <- read.csv(csvFilepath, sep = ";")
    
    # add nb.N from config.properties
    cfgFilepath <- paste(d, "/config.properties", sep = "")
    configFile <- readLines(cfgFilepath)
    # Anchor the match: an unanchored "nb.N=" also matches nb.N.random.min,
    # commented-out settings, and any comment quoting the key -- and strsplit()
    # then takes whichever matched first, silently yielding NA for every row.
    nbNLine <- grep("^nb\\.N=", configFile, value = TRUE)
    if (length(nbNLine) > 0) {
      nbN <- as.numeric(sub("^nb\\.N=", "", nbNLine[1]))
      if (is.na(nbN)) {
        stop("could not parse nb.N from ", cfgFilepath, ": '", nbNLine[1], "'")
      }
      csvContent$nb.N <- nbN
    } else {
      stop("no nb.N= setting found in ", cfgFilepath)
    } 
    
    if (is.null(merged)) {
      merged <- csvContent
    } else {
      merged <- rbind(merged, csvContent)
    }
  }
  return(merged)
}

# Extends the data with unique IDs and flags whether agents reduced contacts selectively or randomly
extend_data <- function(data, type = "ss") {
  
  if (type == "ss") {
    data <- data %>% 
      mutate(sim.cnt = 1:nrow(data)) 
  } else if (type == "rs") {
    data <- data %>% 
      mutate(sim.cnt = cumsum(sim.round == 1))
  } else {
    stop("Unknown type: ", type)
  }
  
  data <- data %>% 
    mutate(
      sim.uid = paste("1#", data$sim.cnt, "#1", sep = ""),
      nb.selective   = factor(if_else(nb.selective == "true", "selective", "random"))
    )
  data <- data %>% 
    mutate(
      nb.isselective = if_else(nb.selective == "selective", 1, 0)
    )
  
  return(data)
}

# Merges simulation summary data, if no such data already exists
merge_ss_data <- function(ss_data_path, filter, merge_root = MERGE_ROOT_DIR) {

  # read
  ss_data <- read_and_merge_csvs(gsub("-(complete|filtered)", "", basename(ss_data_path)),
                                 merge_root_dir = merge_root)
  
  # extend
  ss_data <- extend_data(ss_data, type = "ss")
  
  # filter 
  if (filter) {
    ss_data <- ss_data %>% 
      filter(
        net.pathlength.pre.epidemic.av < 100
      )
  } 
  
  # write
  write.csv(ss_data, ss_data_path)
  
  # return
  return(ss_data)
}

# Merges round summary data, if no such data already exists
merge_rs_data <- function(rs_data_path, filter, merge_root = MERGE_ROOT_DIR,
                          ss_filtered_path = SS_DATA_FILTERED_PATH) {

  # read
  rs_data <- read_and_merge_csvs(gsub("-(complete|filtered)", "", basename(rs_data_path)),
                                 merge_root_dir = merge_root)
  
  # extend
  rs_data <- extend_data(rs_data, type = "rs")
  
  # filter
  if (filter) {
    rs_data <- rs_data %>% 
      filter(sim.cnt %in% unique(read_ss_data(ss_filtered_path, TRUE, merge_root)$sim.cnt))
  }
  
  # write
  write.csv(rs_data, rs_data_path)
  
  # return
  return(rs_data)
}

# Reads the simulation summary data
# ss_data_path  - path to the simulation summary CSV file to be imported
# filter        - flag indicating whether to filter out negligible data, consisting of
#                   1. disconnected networks
read_ss_data <- function(ss_data_path, filter, merge_root = MERGE_ROOT_DIR) {

  # read
  if (!file.exists(ss_data_path)) {
    message(ss_data_path, " not yet merged. Starting to merge ...")
    ss_data <- merge_ss_data(ss_data_path, filter, merge_root)
    message("Merge complete.")
  } else {
    message("Starting to read already merged ", ss_data_path, " ...")
    ss_data <- read.csv(ss_data_path)
    message("Read complete.")
  }
  
  assert_dynamic_only(ss_data, basename(ss_data_path))
  # return
  return(ss_data)
}

# Reads the round summary data for 
# rs_data_path  - path to the round summary CSV file to be imported
# filter        - flag indicating whether to filter out negligible data, consisting of
#                   1. disconnected networks -- realized via simulation IDs (sim.cnt) taken from filtered simulation summary data
read_rs_data <- function(rs_data_path, filter, merge_root = MERGE_ROOT_DIR,
                         ss_filtered_path = SS_DATA_FILTERED_PATH) {

  # read
  if (!file.exists(rs_data_path)) {
    message(rs_data_path, " not yet merged. Starting to merge ...")
    rs_data <- merge_rs_data(rs_data_path, filter, merge_root, ss_filtered_path)
    message("Merge complete.")
  } else {
    message("Starting to read already merged ", rs_data_path, " ...")
    rs_data <- read.csv(rs_data_path)
    message("Read complete.")
  }
  
  assert_dynamic_only(rs_data, basename(rs_data_path))
  # return  
  return(rs_data)
}



# TARGETS ----

# Reads complete simulation summary data
read_ss_data_complete <- function() {
  return(read_ss_data(SS_DATA_COMPLETE_PATH, filter = FALSE))
}

# Reads filtered simulation summary data
read_ss_data_filtered <- function() {
  return(read_ss_data(SS_DATA_FILTERED_PATH, filter = TRUE))
}

# Reads complete round summary data
read_rs_data_complete <- function() {
  return(read_rs_data(RS_DATA_COMPLETE_PATH, filter = FALSE))
}

# Reads filtered round summary data
read_rs_data_filtered <- function() {
  return(read_rs_data(RS_DATA_FILTERED_PATH, filter = TRUE))
}


# Reads simulation summary data for a registered design
read_ss_data_design <- function(design, filter) {
  read_ss_data(design_cache_path(design, "simulation", filter),
               filter,
               DESIGNS[[design]]$split)
}

# Reads round summary data for a registered design
read_rs_data_design <- function(design, filter) {
  read_rs_data(design_cache_path(design, "round", filter),
               filter,
               DESIGNS[[design]]$split,
               design_cache_path(design, "simulation", TRUE))
}
