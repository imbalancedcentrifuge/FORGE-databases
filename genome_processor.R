#!/usr/bin/env Rscript
#' @title MAGE Organism Database Processor
#' @description Automated processing of bacterial genomes for MAGE applications
#' @details Downloads NCBI genomes, calculates codon usage, and updates organism databases
#'          with high-quality genomic data for multiplex automated genome engineering.
#' @author Stephen Trigg
#' @date 2025-08-17
#' @version 1.0.0
#' @license MIT

# ==============================================================================
# PACKAGE DEPENDENCIES
# ==============================================================================

suppressPackageStartupMessages({
  library(httr)
  library(readr)
  library(dplyr)
  library(jsonlite)
})

# ==============================================================================
# GLOBAL CONSTANTS
# ==============================================================================

#' NCBI API configuration
NCBI_BASE_URL <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
NCBI_API_KEY <- "345d4858ffac68638a917cfecc4acf721509"
REQUEST_DELAY <- 0.2  # Seconds between requests (NCBI best practices)

#' Database file paths
DATABASE_FILES <- list(
  metadata = "organism_metadata.csv",
  oric_terminus = "oric_terminus_database.csv", 
  codon_usage = "codon_usage_database.csv"
)

#' Standard genetic code table (NCBI translation table 11)
GENETIC_CODE <- list(
  "TTT" = "F", "TTC" = "F", "TTA" = "L", "TTG" = "L",
  "TCT" = "S", "TCC" = "S", "TCA" = "S", "TCG" = "S",
  "TAT" = "Y", "TAC" = "Y", "TAA" = "*", "TAG" = "*",
  "TGT" = "C", "TGC" = "C", "TGA" = "*", "TGG" = "W",
  "CTT" = "L", "CTC" = "L", "CTA" = "L", "CTG" = "L",
  "CCT" = "P", "CCC" = "P", "CCA" = "P", "CCG" = "P",
  "CAT" = "H", "CAC" = "H", "CAA" = "Q", "CAG" = "Q",
  "CGT" = "R", "CGC" = "R", "CGA" = "R", "CGG" = "R",
  "ATT" = "I", "ATC" = "I", "ATA" = "I", "ATG" = "M",
  "ACT" = "T", "ACC" = "T", "ACA" = "T", "ACG" = "T",
  "AAT" = "N", "AAC" = "N", "AAA" = "K", "AAG" = "K",
  "AGT" = "S", "AGC" = "S", "AGA" = "R", "AGG" = "R",
  "GTT" = "V", "GTC" = "V", "GTA" = "V", "GTG" = "V",
  "GCT" = "A", "GCC" = "A", "GCA" = "A", "GCG" = "A",
  "GAT" = "D", "GAC" = "D", "GAA" = "E", "GAG" = "E",
  "GGT" = "G", "GGC" = "G", "GGA" = "G", "GGG" = "G"
)

# ==============================================================================
# UTILITY FUNCTIONS
# ==============================================================================

#' Log messages with timestamp
#' @param message Character string to log
#' @param level Log level (INFO, WARNING, ERROR)
log_message <- function(message, level = "INFO") {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] %s: %s\n", timestamp, level, message))
}

#' Validate required files exist
#' @param files Vector of file paths to check
#' @return Logical indicating if all files exist
validate_input_files <- function(files) {
  missing_files <- files[!file.exists(files)]
  if (length(missing_files) > 0) {
    log_message(paste("Missing required files:", paste(missing_files, collapse = ", ")), "ERROR")
    return(FALSE)
  }
  return(TRUE)
}

#' Safe HTTP GET with error handling and retries
#' @param url URL to fetch
#' @param max_retries Maximum number of retry attempts
#' @return HTTP response object or NULL if failed
safe_http_get <- function(url, max_retries = 3) {
  for (attempt in 1:max_retries) {
    tryCatch({
      response <- GET(url, timeout(30))
      if (status_code(response) == 200) {
        return(response)
      } else {
        log_message(sprintf("HTTP %d for URL: %s", status_code(response), url), "WARNING")
      }
    }, error = function(e) {
      log_message(sprintf("Attempt %d failed for URL: %s - %s", attempt, url, e$message), "WARNING")
    })
    
    if (attempt < max_retries) {
      Sys.sleep(REQUEST_DELAY * attempt)  # Exponential backoff
    }
  }
  
  log_message(sprintf("Failed to fetch URL after %d attempts: %s", max_retries, url), "ERROR")
  return(NULL)
}

# ==============================================================================
# NCBI DATA RETRIEVAL FUNCTIONS
# ==============================================================================

#' Fetch genome sequence from NCBI
#' @param accession NCBI accession number (e.g., "NC_000913")
#' @return Named list with sequence data and metadata
fetch_genome_sequence <- function(accession) {
  log_message(sprintf("Fetching genome sequence for %s", accession))
  
  # Construct NCBI EFetch URL
  efetch_url <- paste0(
    NCBI_BASE_URL, "efetch.fcgi?",
    "db=nuccore&id=", accession,
    "&rettype=fasta&retmode=text",
    "&api_key=", NCBI_API_KEY
  )
  
  response <- safe_http_get(efetch_url)
  if (is.null(response)) {
    stop(sprintf("Failed to fetch genome sequence for %s", accession))
  }
  
  # Parse FASTA content
  fasta_content <- content(response, as = "text", encoding = "UTF-8")
  fasta_lines <- strsplit(fasta_content, "\n")[[1]]
  
  # Extract header and sequence
  header_line <- fasta_lines[1]
  sequence_lines <- fasta_lines[-1]
  sequence <- paste(sequence_lines, collapse = "")
  sequence <- gsub("[^ATCGNatcgn]", "", toupper(sequence))  # Clean sequence
  
  # Calculate basic statistics
  gc_content <- round((nchar(gsub("[^GC]", "", sequence)) / nchar(sequence)) * 100, 1)
  
  Sys.sleep(REQUEST_DELAY)  # Rate limiting
  
  return(list(
    accession = accession,
    header = header_line,
    sequence = sequence,
    length = nchar(sequence),
    gc_content = gc_content
  ))
}

#' Fetch genome annotation from NCBI
#' @param accession NCBI accession number
#' @return Named list with CDS features and metadata
fetch_genome_annotation <- function(accession) {
  log_message(sprintf("Fetching genome annotation for %s", accession))
  
  # Construct NCBI EFetch URL for GenBank format
  efetch_url <- paste0(
    NCBI_BASE_URL, "efetch.fcgi?",
    "db=nuccore&id=", accession,
    "&rettype=gbwithparts&retmode=text",
    "&api_key=", NCBI_API_KEY
  )
  
  response <- safe_http_get(efetch_url)
  if (is.null(response)) {
    stop(sprintf("Failed to fetch genome annotation for %s", accession))
  }
  
  # Parse GenBank content
  genbank_content <- content(response, as = "text", encoding = "UTF-8")
  cds_features <- extract_cds_features(genbank_content)
  
  Sys.sleep(REQUEST_DELAY)  # Rate limiting
  
  return(list(
    accession = accession,
    cds_count = length(cds_features),
    cds_features = cds_features
  ))
}

#' Extract CDS features from GenBank format
#' @param genbank_content GenBank file content as character string
#' @return List of CDS features with coordinates and sequences
extract_cds_features <- function(genbank_content) {
  lines <- strsplit(genbank_content, "\n")[[1]]
  cds_features <- list()
  
  # Enhanced CDS parsing with better error handling
  in_cds <- FALSE
  current_cds <- NULL
  
  for (i in seq_along(lines)) {
    line <- lines[i]
    
    # Detect CDS feature start
    if (grepl("^\\s+CDS\\s+", line)) {
      in_cds <- TRUE
      current_cds <- list(
        type = "CDS",
        location = gsub("^\\s+CDS\\s+", "", line),
        qualifiers = list()
      )
    }
    
    # Detect feature end (next feature or ORIGIN)
    else if (in_cds && (grepl("^\\s+\\w+\\s+", line) || grepl("^ORIGIN", line))) {
      if (!is.null(current_cds)) {
        cds_features[[length(cds_features) + 1]] <- current_cds
      }
      in_cds <- FALSE
      current_cds <- NULL
    }
    
    # Parse qualifiers within CDS
    else if (in_cds && grepl("^\\s+/", line)) {
      qualifier_match <- regexpr("/([^=]+)=(.*)$", line)
      if (qualifier_match > 0) {
        qualifier_text <- substr(line, qualifier_match, nchar(line))
        qualifier_parts <- strsplit(qualifier_text, "=", fixed = TRUE)[[1]]
        if (length(qualifier_parts) >= 2) {
          key <- gsub("^/", "", qualifier_parts[1])
          value <- paste(qualifier_parts[-1], collapse = "=")
          value <- gsub('^"|"$', '', value)  # Remove quotes
          current_cds$qualifiers[[key]] <- value
        }
      }
    }
  }
  
  log_message(sprintf("Extracted %d CDS features", length(cds_features)))
  return(cds_features)
}

# ==============================================================================
# CODON USAGE CALCULATION
# ==============================================================================

#' Calculate organism-specific codon usage from CDS sequences
#' @param genome_sequence Complete genome sequence
#' @param cds_features List of CDS features with coordinates
#' @param organism_id Organism identifier for the database
#' @return Data frame with codon usage statistics
calculate_codon_usage <- function(genome_sequence, cds_features, organism_id) {
  log_message(sprintf("Calculating codon usage for %s", organism_id))
  
  codon_counts <- setNames(rep(0, 64), names(GENETIC_CODE))
  total_codons <- 0
  processed_cds <- 0
  
  for (cds in cds_features) {
    tryCatch({
      # Parse CDS coordinates
      coords <- parse_cds_coordinates(cds$location)
      if (is.null(coords)) next
      
      # Extract CDS sequence
      cds_sequence <- extract_cds_sequence(genome_sequence, coords)
      if (is.null(cds_sequence) || nchar(cds_sequence) < 3) next
      
      # Count codons in this CDS
      cds_codons <- count_codons_in_sequence(cds_sequence)
      codon_counts <- codon_counts + cds_codons
      total_codons <- total_codons + sum(cds_codons)
      processed_cds <- processed_cds + 1
      
    }, error = function(e) {
      # Log error but continue processing
      log_message(sprintf("Error processing CDS: %s", e$message), "WARNING")
    })
  }
  
  log_message(sprintf("Processed %d/%d CDS features, total codons: %d", 
                      processed_cds, length(cds_features), total_codons))
  
  if (total_codons == 0) {
    stop("No valid codons found in CDS sequences")
  }
  
  # Calculate statistics
  codon_usage_df <- data.frame(
    organism_id = organism_id,
    codon = names(codon_counts),
    amino_acid = unlist(GENETIC_CODE[names(codon_counts)]),
    count = as.numeric(codon_counts),
    frequency = as.numeric(codon_counts) / total_codons,
    per_thousand = (as.numeric(codon_counts) / total_codons) * 1000,
    stringsAsFactors = FALSE
  )
  
  # Calculate RSCU (Relative Synonymous Codon Usage)
  codon_usage_df$rscu <- calculate_rscu(codon_usage_df)
  
  # Add metadata
  codon_usage_df$data_source <- "ncbi_genbank"
  codon_usage_df$collection_date <- Sys.Date()
  
  return(codon_usage_df)
}

#' Parse CDS coordinate string into numeric ranges
#' @param location_string CDS location string from GenBank
#' @return List with start, end, and strand information
parse_cds_coordinates <- function(location_string) {
  # Handle various GenBank location formats
  location_string <- gsub("complement\\(|\\)", "", location_string)
  location_string <- gsub("join\\(|\\)", "", location_string)
  
  # Extract first coordinate pair for simple cases
  coord_match <- regexpr("(\\d+)\\.\\.(\\d+)", location_string)
  if (coord_match > 0) {
    coord_text <- substr(location_string, coord_match, coord_match + attr(coord_match, "match.length") - 1)
    coords <- as.numeric(unlist(strsplit(coord_text, "\\.\\.")))
    
    return(list(
      start = coords[1],
      end = coords[2],
      strand = if (grepl("complement", location_string)) "-" else "+"
    ))
  }
  
  return(NULL)
}

#' Extract CDS sequence from genome using coordinates
#' @param genome_sequence Complete genome sequence
#' @param coords Coordinate list with start, end, strand
#' @return CDS sequence string
extract_cds_sequence <- function(genome_sequence, coords) {
  if (coords$start < 1 || coords$end > nchar(genome_sequence) || coords$start > coords$end) {
    return(NULL)
  }
  
  sequence <- substr(genome_sequence, coords$start, coords$end)
  
  # Reverse complement for minus strand
  if (coords$strand == "-") {
    sequence <- reverse_complement(sequence)
  }
  
  return(sequence)
}

#' Calculate reverse complement of DNA sequence
#' @param sequence DNA sequence string
#' @return Reverse complement sequence
reverse_complement <- function(sequence) {
  complement_map <- c("A" = "T", "T" = "A", "C" = "G", "G" = "C", "N" = "N")
  sequence_chars <- unlist(strsplit(sequence, ""))
  complement_chars <- complement_map[sequence_chars]
  reverse_complement_seq <- paste(rev(complement_chars), collapse = "")
  return(reverse_complement_seq)
}

#' Count codons in a DNA sequence
#' @param sequence DNA sequence (should be multiple of 3)
#' @return Named vector of codon counts
count_codons_in_sequence <- function(sequence) {
  codon_counts <- setNames(rep(0, 64), names(GENETIC_CODE))
  
  # Ensure sequence length is multiple of 3
  sequence_length <- nchar(sequence)
  if (sequence_length %% 3 != 0) {
    sequence <- substr(sequence, 1, sequence_length - (sequence_length %% 3))
  }
  
  # Count codons
  for (i in seq(1, nchar(sequence) - 2, by = 3)) {
    codon <- substr(sequence, i, i + 2)
    if (codon %in% names(GENETIC_CODE)) {
      codon_counts[codon] <- codon_counts[codon] + 1
    }
  }
  
  return(codon_counts)
}

#' Calculate Relative Synonymous Codon Usage (RSCU)
#' @param codon_usage_df Data frame with codon usage data
#' @return Vector of RSCU values
calculate_rscu <- function(codon_usage_df) {
  rscu_values <- numeric(nrow(codon_usage_df))
  
  for (aa in unique(codon_usage_df$amino_acid)) {
    aa_codons <- codon_usage_df[codon_usage_df$amino_acid == aa, ]
    aa_total <- sum(aa_codons$count)
    aa_count <- nrow(aa_codons)
    
    if (aa_total > 0 && aa_count > 0) {
      expected_freq <- aa_total / aa_count
      for (i in which(codon_usage_df$amino_acid == aa)) {
        rscu_values[i] <- if (expected_freq > 0) codon_usage_df$count[i] / expected_freq else 0
      }
    }
  }
  
  return(rscu_values)
}

# ==============================================================================
# DATABASE MANAGEMENT
# ==============================================================================

#' Update codon usage database with new organism data
#' @param new_codon_data Data frame with new codon usage data
#' @return Logical indicating success
update_codon_database <- function(new_codon_data) {
  log_message(sprintf("Updating codon database for organism: %s", new_codon_data$organism_id[1]))
  
  if (!file.exists(DATABASE_FILES$codon_usage)) {
    # Create new database
    write.csv(new_codon_data, DATABASE_FILES$codon_usage, row.names = FALSE)
    log_message("Created new codon usage database")
    return(TRUE)
  }
  
  # Load existing database
  current_data <- read.csv(DATABASE_FILES$codon_usage, stringsAsFactors = FALSE)
  
  # Remove existing data for this organism
  current_data <- current_data[current_data$organism_id != new_codon_data$organism_id[1], ]
  
  # Add new data
  updated_data <- rbind(current_data, new_codon_data)
  
  # Write updated database
  write.csv(updated_data, DATABASE_FILES$codon_usage, row.names = FALSE)
  
  log_message(sprintf("Updated codon database: %d total organisms, %d total entries", 
                      length(unique(updated_data$organism_id)), nrow(updated_data)))
  
  return(TRUE)
}

# ==============================================================================
# MAIN PROCESSING FUNCTIONS
# ==============================================================================

#' Process a single organism
#' @param organism_id Organism identifier from metadata
#' @param accession NCBI accession number
#' @return Logical indicating success
process_single_organism <- function(organism_id, accession) {
  log_message(sprintf("=== Processing organism: %s (%s) ===", organism_id, accession))
  
  tryCatch({
    # Step 1: Fetch genome sequence
    genome_data <- fetch_genome_sequence(accession)
    log_message(sprintf("Retrieved genome: %s bp, GC content: %s%%", 
                        scales::comma(genome_data$length), genome_data$gc_content))
    
    # Step 2: Fetch annotation
    annotation_data <- fetch_genome_annotation(accession)
    log_message(sprintf("Retrieved annotation: %d CDS features", annotation_data$cds_count))
    
    # Step 3: Calculate codon usage
    codon_usage <- calculate_codon_usage(genome_data$sequence, 
                                         annotation_data$cds_features, 
                                         organism_id)
    
    # Step 4: Update database
    update_codon_database(codon_usage)
    
    log_message(sprintf("✓ Successfully processed %s", organism_id))
    return(TRUE)
    
  }, error = function(e) {
    log_message(sprintf("✗ Failed to process %s: %s", organism_id, e$message), "ERROR")
    return(FALSE)
  })
}

#' Batch process all organisms from metadata
#' @param metadata_file Path to organism metadata CSV file
#' @return Named vector with processing results
batch_process_organisms <- function(metadata_file = DATABASE_FILES$metadata) {
  log_message("=== Starting Batch Processing ===")
  
  if (!validate_input_files(metadata_file)) {
    stop("Required input files are missing")
  }
  
  metadata <- read.csv(metadata_file, stringsAsFactors = FALSE)
  log_message(sprintf("Found %d organisms to process", nrow(metadata)))
  
  results <- setNames(logical(nrow(metadata)), metadata$organism_id)
  
  for (i in 1:nrow(metadata)) {
    organism <- metadata[i, ]
    log_message(sprintf("[%d/%d] Processing: %s", i, nrow(metadata), organism$organism_id))
    
    results[organism$organism_id] <- process_single_organism(
      organism$organism_id, 
      organism$ncbi_accession
    )
    
    # Progress indicator
    if (i %% 5 == 0) {
      success_rate <- mean(results[1:i]) * 100
      log_message(sprintf("Progress: %d/%d completed (%.1f%% success rate)", 
                          i, nrow(metadata), success_rate))
    }
  }
  
  # Final summary
  successful <- sum(results)
  failed <- length(results) - successful
  success_rate <- (successful / length(results)) * 100
  
  log_message("=== Batch Processing Complete ===")
  log_message(sprintf("Successful: %d", successful))
  log_message(sprintf("Failed: %d", failed))
  log_message(sprintf("Success rate: %.1f%%", success_rate))
  
  return(results)
}

# ==============================================================================
# COMMAND LINE INTERFACE
# ==============================================================================

#' Main entry point for command line usage
main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  
  if (length(args) == 0) {
    # Batch process all organisms
    log_message("Starting batch processing of all organisms")
    results <- batch_process_organisms()
    
  } else if (length(args) == 1) {
    # Process specific organism
    organism_id <- args[1]
    log_message(sprintf("Processing specific organism: %s", organism_id))
    
    # Load metadata to get accession
    if (!file.exists(DATABASE_FILES$metadata)) {
      stop("Organism metadata file not found")
    }
    
    metadata <- read.csv(DATABASE_FILES$metadata, stringsAsFactors = FALSE)
    organism_row <- metadata[metadata$organism_id == organism_id, ]
    
    if (nrow(organism_row) == 0) {
      stop(sprintf("Organism %s not found in metadata", organism_id))
    }
    
    result <- process_single_organism(organism_id, organism_row$ncbi_accession)
    
  } else {
    stop("Usage: Rscript genome_processor.R [organism_id]")
  }
}

# Execute main function if script is run directly
if (!interactive()) {
  main()
}