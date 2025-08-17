#!/usr/bin/env Rscript
#' @title DoriC Database Integration for MAGE Organisms
#' @description Integrates experimental replication origin data from DoriC database
#'              with MAGE organism databases for enhanced genome engineering accuracy
#' @details Downloads and processes DoriC experimental data to replace estimated
#'          oriC positions with laboratory-validated coordinates from literature
#' @author Stephen Trigg
#' @date 2025-08-17
#' @version 1.0.0
#' @license MIT
#' @references Luo H, Gao F. DoriC 12.0: an updated database of bacterial 
#'             replication origins with expanded functionality. 
#'             Nucleic Acids Research. 2023;51(D1):D117-D120.

# ==============================================================================
# PACKAGE DEPENDENCIES  
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(httr)
  library(stringr)
})

# ==============================================================================
# GLOBAL CONSTANTS
# ==============================================================================

#' DoriC database configuration
DORIC_CONFIG <- list(
  version = "12.1",
  download_url = "http://tubic.org/doric/data/DoriC12.1_bacteria.csv",
  citation = "Luo H, Gao F. DoriC 12.0: an updated database of bacterial replication origins. Nucleic Acids Research. 2023;51(D1):D117-D120."
)

#' Database file paths
DATABASE_FILES <- list(
  metadata = "organism_metadata.csv",
  oric_terminus = "oric_terminus_database.csv",
  doric_raw = "DoriC12.1_bacteria.csv"
)

#' Validation thresholds
VALIDATION_PARAMS <- list(
  min_oric_length = 50,    # Minimum reasonable oriC length (bp)
  max_oric_length = 2000,  # Maximum reasonable oriC length (bp)
  min_genome_size = 100000 # Minimum bacterial genome size (bp)
)

# ==============================================================================
# UTILITY FUNCTIONS
# ==============================================================================

#' Log messages with timestamp and level
#' @param message Character string to log
#' @param level Log level (INFO, WARNING, ERROR, SUCCESS)
log_message <- function(message, level = "INFO") {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  level_colors <- list(
    "INFO" = "\033[0m",      # Default
    "WARNING" = "\033[33m",   # Yellow  
    "ERROR" = "\033[31m",     # Red
    "SUCCESS" = "\033[32m"    # Green
  )
  
  color_code <- level_colors[[level]] %||% "\033[0m"
  reset_code <- "\033[0m"
  
  cat(sprintf("%s[%s] %s: %s%s\n", color_code, timestamp, level, message, reset_code))
}

#' Validate input files and dependencies
#' @param required_files Vector of required file paths
#' @return Logical indicating if validation passed
validate_environment <- function(required_files) {
  log_message("Validating environment and dependencies")
  
  # Check required files
  missing_files <- required_files[!file.exists(required_files)]
  if (length(missing_files) > 0) {
    log_message(paste("Missing required files:", paste(missing_files, collapse = ", ")), "ERROR")
    return(FALSE)
  }
  
  # Check package dependencies  
  required_packages <- c("dplyr", "readr", "httr", "stringr")
  missing_packages <- required_packages[!sapply(required_packages, requireNamespace, quietly = TRUE)]
  if (length(missing_packages) > 0) {
    log_message(paste("Missing R packages:", paste(missing_packages, collapse = ", ")), "ERROR")
    return(FALSE)
  }
  
  log_message("Environment validation passed", "SUCCESS")
  return(TRUE)
}

#' Download DoriC database if not present
#' @param force_download Logical, whether to re-download if file exists
#' @return Logical indicating success
download_doric_database <- function(force_download = FALSE) {
  if (file.exists(DATABASE_FILES$doric_raw) && !force_download) {
    log_message("DoriC database file already exists")
    return(TRUE)
  }
  
  log_message(sprintf("Downloading DoriC %s database", DORIC_CONFIG$version))
  
  tryCatch({
    response <- GET(DORIC_CONFIG$download_url, timeout(60))
    
    if (status_code(response) != 200) {
      log_message(sprintf("Failed to download DoriC database: HTTP %d", status_code(response)), "ERROR")
      return(FALSE)
    }
    
    # Write content to file
    writeBin(content(response, "raw"), DATABASE_FILES$doric_raw)
    
    # Verify file was written correctly
    if (!file.exists(DATABASE_FILES$doric_raw)) {
      log_message("Failed to write DoriC database file", "ERROR")
      return(FALSE)
    }
    
    file_size <- file.info(DATABASE_FILES$doric_raw)$size
    log_message(sprintf("Successfully downloaded DoriC database (%s bytes)", scales::comma(file_size)), "SUCCESS")
    return(TRUE)
    
  }, error = function(e) {
    log_message(sprintf("Error downloading DoriC database: %s", e$message), "ERROR")
    return(FALSE)
  })
}

# ==============================================================================
# ORGANISM MATCHING FUNCTIONS
# ==============================================================================

#' Create comprehensive search patterns for organism matching
#' @param metadata_df Data frame with organism metadata
#' @return Named list of search patterns for each organism
create_organism_search_patterns <- function(metadata_df) {
  log_message("Creating organism-specific search patterns")
  
  patterns <- list()
  
  for (i in 1:nrow(metadata_df)) {
    org <- metadata_df[i, ]
    org_id <- org$organism_id
    
    # Extract key identifiers from species name and common name
    species_parts <- str_split(org$species_name, " ")[[1]]
    common_parts <- str_split(org$common_name, " ")[[1]]
    
    # Build search patterns with increasing specificity
    organism_patterns <- c()
    
    # Pattern 1: Strain-specific identifiers
    strain_identifiers <- extract_strain_identifiers(org$species_name, org$common_name)
    if (length(strain_identifiers) > 0) {
      organism_patterns <- c(organism_patterns, strain_identifiers)
    }
    
    # Pattern 2: Species + strain combinations
    if (length(species_parts) >= 2) {
      genus <- species_parts[1]
      species <- species_parts[2]
      
      # Add genus species combinations
      organism_patterns <- c(organism_patterns, 
                             paste(genus, species),
                             paste0(genus, ".*", species))
    }
    
    # Pattern 3: Common name variations
    organism_patterns <- c(organism_patterns, org$common_name)
    
    # Remove duplicates and empty patterns
    organism_patterns <- unique(organism_patterns[nchar(organism_patterns) > 0])
    
    patterns[[org_id]] <- organism_patterns
    log_message(sprintf("Created %d search patterns for %s", length(organism_patterns), org_id))
  }
  
  return(patterns)
}

#' Extract strain identifiers from organism names
#' @param species_name Full species name
#' @param common_name Common name
#' @return Vector of strain identifiers
extract_strain_identifiers <- function(species_name, common_name) {
  identifiers <- c()
  
  # Common strain patterns
  strain_patterns <- c(
    "ATCC \\d+", "ATCC\\d+",           # ATCC collection numbers
    "DSM \\d+", "DSM\\d+",             # DSMZ collection numbers  
    "LMG \\d+", "LMG\\d+",             # LMG collection numbers
    "NBRC \\d+", "NBRC\\d+",           # NBRC collection numbers
    "str\\. [A-Za-z0-9-]+",            # Strain designations
    "substr\\. [A-Za-z0-9-]+",         # Substrain designations
    "[A-Z]{2,}\\d+",                   # Alphanumeric strain codes
    "MGH \\d+", "MGH\\d+",             # MGH strain numbers
    "BL21\\(DE3\\)", "BL21-DE3", "BL21", # BL21 variants
    "K-12", "K12",                     # K-12 variants
    "PAO1", "PA14",                    # Pseudomonas strains
    "CFT073",                          # E. coli CFT073
    "LT2",                             # Salmonella LT2
    "DC3000",                          # P. syringae DC3000
    "WCFS1"                            # L. plantarum WCFS1
  )
  
  # Search for patterns in both names
  search_text <- paste(species_name, common_name, collapse = " ")
  
  for (pattern in strain_patterns) {
    matches <- str_extract_all(search_text, pattern, ignore.case = TRUE)[[1]]
    if (length(matches) > 0) {
      identifiers <- c(identifiers, matches)
    }
  }
  
  return(unique(identifiers))
}

#' Search DoriC database for organism matches
#' @param doric_data DoriC database data frame
#' @param search_patterns Named list of search patterns
#' @return Data frame with matched organisms and their DoriC data
search_doric_matches <- function(doric_data, search_patterns) {
  log_message("Searching DoriC database for organism matches")
  
  matches <- list()
  
  for (org_id in names(search_patterns)) {
    patterns <- search_patterns[[org_id]]
    org_matches <- data.frame()
    
    log_message(sprintf("Searching for %s with %d patterns", org_id, length(patterns)))
    
    # Search each pattern
    for (pattern in patterns) {
      pattern_matches <- doric_data[grepl(pattern, doric_data$Organism, ignore.case = TRUE), ]
      
      if (nrow(pattern_matches) > 0) {
        log_message(sprintf("  Found %d matches for pattern: %s", nrow(pattern_matches), pattern))
        
        # Show sample matches
        for (j in 1:min(3, nrow(pattern_matches))) {
          log_message(sprintf("    - %s", pattern_matches$Organism[j]))
        }
        
        # Take first match if we don't have one yet
        if (nrow(org_matches) == 0) {
          org_matches <- pattern_matches[1, ]
          org_matches$search_pattern <- pattern
          org_matches$organism_id <- org_id
        }
      }
    }
    
    if (nrow(org_matches) > 0) {
      matches[[org_id]] <- org_matches
      log_message(sprintf("  ✓ SELECTED: %s", org_matches$Organism), "SUCCESS")
    } else {
      log_message(sprintf("  - No matches found for %s", org_id), "WARNING")
    }
  }
  
  log_message(sprintf("Found DoriC matches for %d organisms", length(matches)), "SUCCESS")
  return(do.call(rbind, matches))
}

# ==============================================================================
# DATA VALIDATION FUNCTIONS
# ==============================================================================

#' Validate DoriC experimental data quality
#' @param doric_matches Data frame with DoriC matches
#' @return Data frame with validation results
validate_doric_data <- function(doric_matches) {
  log_message("Validating DoriC experimental data quality")
  
  if (nrow(doric_matches) == 0) {
    log_message("No DoriC matches to validate", "WARNING")
    return(data.frame())
  }
  
  validation_results <- doric_matches
  validation_results$validation_status <- "PASS"
  validation_results$validation_notes <- ""
  
  for (i in 1:nrow(validation_results)) {
    notes <- c()
    status <- "PASS"
    
    # Check oriC coordinates
    oric_start <- as.numeric(validation_results$OriC.start[i])
    oric_end <- as.numeric(validation_results$OriC.end[i])
    oric_length <- as.numeric(validation_results$OriC.length[i])
    
    # Validate oriC length
    if (is.na(oric_length) || oric_length < VALIDATION_PARAMS$min_oric_length) {
      notes <- c(notes, "oriC length too short")
      status <- "WARNING"
    }
    
    if (!is.na(oric_length) && oric_length > VALIDATION_PARAMS$max_oric_length) {
      notes <- c(notes, "oriC length unusually long")
      status <- "WARNING"
    }
    
    # Validate coordinate consistency
    if (!is.na(oric_start) && !is.na(oric_end)) {
      calculated_length <- abs(oric_end - oric_start) + 1
      if (abs(calculated_length - oric_length) > 5) {
        notes <- c(notes, "coordinate length mismatch")
        status <- "WARNING"
      }
    }
    
    # Check for suspicious coordinates
    if (!is.na(oric_start) && (oric_start < 1)) {
      notes <- c(notes, "invalid start coordinate")
      status <- "FAIL"
    }
    
    validation_results$validation_status[i] <- status
    validation_results$validation_notes[i] <- paste(notes, collapse = "; ")
    
    if (status == "FAIL") {
      log_message(sprintf("VALIDATION FAILED for %s: %s", 
                          validation_results$organism_id[i], 
                          validation_results$validation_notes[i]), "ERROR")
    }
  }
  
  passed <- sum(validation_results$validation_status == "PASS")
  warned <- sum(validation_results$validation_status == "WARNING") 
  failed <- sum(validation_results$validation_status == "FAIL")
  
  log_message(sprintf("Validation results: %d passed, %d warnings, %d failed", passed, warned, failed))
  
  return(validation_results)
}

# ==============================================================================
# DATABASE UPDATE FUNCTIONS
# ==============================================================================

#' Update oric_terminus_database with experimental DoriC data
#' @param validated_matches Data frame with validated DoriC matches
#' @param backup Logical, whether to create backup before update
#' @return Logical indicating success
update_oric_database <- function(validated_matches, backup = TRUE) {
  log_message("Updating oric_terminus_database with experimental data")
  
  if (nrow(validated_matches) == 0) {
    log_message("No validated matches to update", "WARNING")
    return(FALSE)
  }
  
  # Load current database
  if (!file.exists(DATABASE_FILES$oric_terminus)) {
    log_message("oric_terminus_database.csv not found", "ERROR")
    return(FALSE)
  }
  
  oric_db <- read.csv(DATABASE_FILES$oric_terminus, stringsAsFactors = FALSE)
  log_message(sprintf("Loaded oric_terminus_database with %d organisms", nrow(oric_db)))
  
  # Create backup if requested
  if (backup) {
    backup_file <- paste0("oric_terminus_database_backup_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".csv")
    file.copy(DATABASE_FILES$oric_terminus, backup_file)
    log_message(sprintf("Created backup: %s", backup_file))
  }
  
  # Apply updates
  updates_applied <- 0
  
  for (i in 1:nrow(validated_matches)) {
    match_data <- validated_matches[i, ]
    
    # Skip failed validations
    if (match_data$validation_status == "FAIL") {
      next
    }
    
    # Find organism in database
    org_idx <- which(oric_db$organism_id == match_data$organism_id)
    
    if (length(org_idx) == 0) {
      log_message(sprintf("Organism %s not found in database", match_data$organism_id), "WARNING")
      next
    }
    
    # Extract experimental data
    experimental_oric <- as.numeric(match_data$OriC.start)
    oric_length <- as.numeric(match_data$OriC.length)
    genome_size <- oric_db$genome_size[org_idx]
    
    # Calculate terminus position (opposite side of circular chromosome)
    terminus_pos <- (experimental_oric + genome_size/2) %% genome_size
    
    # Update database record
    oric_db$oric_position[org_idx] <- experimental_oric
    oric_db$terminus_start[org_idx] <- round(terminus_pos)
    oric_db$terminus_end[org_idx] <- round(terminus_pos)
    
    # Create comprehensive notes
    notes <- sprintf("DoriC experimental: oriC %d-%d (%d bp) - RefSeq: %s - DoriC ID: %s", 
                     experimental_oric, 
                     as.numeric(match_data$OriC.end),
                     oric_length,
                     match_data$Refseq,
                     match_data$doricAC)
    
    oric_db$notes[org_idx] <- notes
    
    updates_applied <- updates_applied + 1
    log_message(sprintf("✓ Updated %s with experimental oriC %d", 
                        match_data$organism_id, experimental_oric), "SUCCESS")
  }
  
  # Write updated database
  write.csv(oric_db, DATABASE_FILES$oric_terminus, row.names = FALSE)
  
  log_message(sprintf("Database update complete: %d organisms updated", updates_applied), "SUCCESS")
  return(TRUE)
}

# ==============================================================================
# REPORTING FUNCTIONS
# ==============================================================================

#' Generate integration summary report
#' @param search_results List with search and validation results
#' @param output_file Optional file path for saving report
#' @return Character vector with report content
generate_integration_report <- function(search_results, output_file = NULL) {
  log_message("Generating DoriC integration report")
  
  report_lines <- c(
    "=============================================================================",
    "DoriC DATABASE INTEGRATION REPORT",
    "=============================================================================",
    paste("Generated:", Sys.time()),
    paste("DoriC Version:", DORIC_CONFIG$version),
    paste("Citation:", DORIC_CONFIG$citation),
    "",
    "SUMMARY STATISTICS",
    "-----------------------------------------------------------------------------",
    paste("Total organisms processed:", length(search_results$search_patterns)),
    paste("DoriC matches found:", nrow(search_results$matches)),
    paste("Validation passed:", sum(search_results$validated$validation_status == "PASS")),
    paste("Validation warnings:", sum(search_results$validated$validation_status == "WARNING")),
    paste("Validation failed:", sum(search_results$validated$validation_status == "FAIL")),
    paste("Database updates applied:", search_results$updates_applied),
    "",
    "MATCHED ORGANISMS",
    "-----------------------------------------------------------------------------"
  )
  
  if (nrow(search_results$validated) > 0) {
    for (i in 1:nrow(search_results$validated)) {
      match_data <- search_results$validated[i, ]
      report_lines <- c(report_lines,
                        sprintf("Organism: %s", match_data$organism_id),
                        sprintf("  DoriC Name: %s", match_data$Organism),
                        sprintf("  OriC Position: %s-%s (%s bp)", 
                                match_data$OriC.start, match_data$OriC.end, match_data$OriC.length),
                        sprintf("  RefSeq: %s", match_data$Refseq),
                        sprintf("  DoriC ID: %s", match_data$doricAC),
                        sprintf("  Validation: %s", match_data$validation_status),
                        if (nchar(match_data$validation_notes) > 0) sprintf("  Notes: %s", match_data$validation_notes) else NULL,
                        ""
      )
    }
  }
  
  # Add missing organisms section
  missing_orgs <- setdiff(names(search_results$search_patterns), search_results$matches$organism_id)
  if (length(missing_orgs) > 0) {
    report_lines <- c(report_lines,
                      "",
                      "ORGANISMS NOT FOUND IN DORIC",
                      "-----------------------------------------------------------------------------"
    )
    
    for (org in missing_orgs) {
      report_lines <- c(report_lines, paste("-", org))
    }
  }
  
  report_lines <- c(report_lines,
                    "",
                    "=============================================================================",
                    "END OF REPORT",
                    "============================================================================="
  )
  
  # Save to file if specified
  if (!is.null(output_file)) {
    writeLines(report_lines, output_file)
    log_message(sprintf("Report saved to: %s", output_file))
  }
  
  return(report_lines)
}

# ==============================================================================
# MAIN INTEGRATION WORKFLOW
# ==============================================================================

#' Main DoriC integration workflow
#' @param force_download Logical, whether to re-download DoriC database
#' @param create_backup Logical, whether to backup databases before update  
#' @param report_file Optional path for saving integration report
#' @return List with integration results and statistics
integrate_doric_data <- function(force_download = FALSE, create_backup = TRUE, report_file = "doric_integration_report.txt") {
  log_message("=== Starting DoriC Database Integration ===")
  
  # Step 1: Environment validation
  required_files <- c(DATABASE_FILES$metadata, DATABASE_FILES$oric_terminus)
  if (!validate_environment(required_files)) {
    stop("Environment validation failed")
  }
  
  # Step 2: Download DoriC database
  if (!download_doric_database(force_download)) {
    stop("Failed to download DoriC database")
  }
  
  # Step 3: Load data
  log_message("Loading databases")
  metadata <- read.csv(DATABASE_FILES$metadata, stringsAsFactors = FALSE)
  doric_data <- read.csv(DATABASE_FILES$doric_raw, stringsAsFactors = FALSE)
  
  log_message(sprintf("Loaded %d organisms from metadata", nrow(metadata)))
  log_message(sprintf("Loaded %d entries from DoriC database", nrow(doric_data)))
  
  # Step 4: Create search patterns
  search_patterns <- create_organism_search_patterns(metadata)
  
  # Step 5: Search for matches
  doric_matches <- search_doric_matches(doric_data, search_patterns)
  
  # Step 6: Validate experimental data
  validated_matches <- validate_doric_data(doric_matches)
  
  # Step 7: Update database
  updates_applied <- 0
  if (nrow(validated_matches) > 0) {
    if (update_oric_database(validated_matches, create_backup)) {
      updates_applied <- sum(validated_matches$validation_status != "FAIL")
    }
  }
  
  # Step 8: Generate report
  results <- list(
    search_patterns = search_patterns,
    matches = doric_matches,
    validated = validated_matches,
    updates_applied = updates_applied
  )
  
  if (!is.null(report_file)) {
    generate_integration_report(results, report_file)
  }
  
  log_message("=== DoriC Integration Complete ===", "SUCCESS")
  log_message(sprintf("Successfully integrated experimental data for %d organisms", updates_applied), "SUCCESS")
  
  return(results)
}

# ==============================================================================
# COMMAND LINE INTERFACE
# ==============================================================================

#' Main entry point for command line usage
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  
  # Parse command line arguments
  force_download <- "--force-download" %in% args
  no_backup <- "--no-backup" %in% args
  
  # Extract report file if specified
  report_file <- NULL
  report_arg <- args[grepl("^--report=", args)]
  if (length(report_arg) > 0) {
    report_file <- sub("^--report=", "", report_arg[1])
  } else {
    report_file <- "doric_integration_report.txt"
  }
  
  # Run integration
  tryCatch({
    results <- integrate_doric_data(
      force_download = force_download,
      create_backup = !no_backup,
      report_file = report_file
    )
    
    # Print summary
    cat("\n")
    log_message("INTEGRATION SUMMARY:", "SUCCESS")
    log_message(sprintf("- Organisms processed: %d", length(results$search_patterns)), "INFO")
    log_message(sprintf("- DoriC matches found: %d", nrow(results$matches)), "INFO") 
    log_message(sprintf("- Database updates: %d", results$updates_applied), "INFO")
    
    if (!is.null(report_file)) {
      log_message(sprintf("- Report saved: %s", report_file), "INFO")
    }
    
  }, error = function(e) {
    log_message(sprintf("Integration failed: %s", e$message), "ERROR")
    quit(status = 1)
  })
}

# Execute main function if script is run directly
if (!i