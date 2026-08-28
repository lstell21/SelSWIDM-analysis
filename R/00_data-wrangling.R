# CONSTANTS ----
MERGE_ROOT_DIR        <- "./data/split"
SS_DATA_COMPLETE_PATH <- "./data/simulation-summary-complete.csv"
SS_DATA_FILTERED_PATH <- "./data/simulation-summary-filtered.csv"
RS_DATA_COMPLETE_PATH <- "./data/round-summary-complete.csv"
RS_DATA_FILTERED_PATH <- "./data/round-summary-filtered.csv"


# LOCAL HELPER FUNCTIONS ----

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
merge_ss_data <- function(ss_data_path, filter) {
  
  # read
  ss_data <- read_and_merge_csvs(gsub("-(complete|filtered)", "", basename(ss_data_path)))
  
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
merge_rs_data <- function(rs_data_path, filter) {
  
  # read
  rs_data <- read_and_merge_csvs(gsub("-(complete|filtered)", "", basename(rs_data_path)))
  
  # extend
  rs_data <- extend_data(rs_data, type = "rs")
  
  # filter
  if (filter) {
    rs_data <- rs_data %>% 
      filter(sim.cnt %in% unique(read_ss_data_filtered()$sim.cnt))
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
read_ss_data <- function(ss_data_path, filter) {
  
  # read
  if (!file.exists(ss_data_path)) {
    message(ss_data_path, " not yet merged. Starting to merge ...")
    ss_data <- merge_ss_data(ss_data_path, filter)
    message("Merge complete.")
  } else {
    message("Starting to read already merged ", ss_data_path, " ...")
    ss_data <- read.csv(ss_data_path)
    message("Read complete.")
  }
  
  # return
  return(ss_data)
}

# Reads the round summary data for 
# rs_data_path  - path to the round summary CSV file to be imported
# filter        - flag indicating whether to filter out negligible data, consisting of
#                   1. disconnected networks -- realized via simulation IDs (sim.cnt) taken from filtered simulation summary data
read_rs_data <- function(rs_data_path, filter) {
  
  # read
  if (!file.exists(rs_data_path)) {
    message(rs_data_path, " not yet merged. Starting to merge ...")
    rs_data <- merge_rs_data(rs_data_path, filter)
    message("Merge complete.")
  } else {
    message("Starting to read already merged ", rs_data_path, " ...")
    rs_data <- read.csv(rs_data_path)
    message("Read complete.")
  }
  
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
