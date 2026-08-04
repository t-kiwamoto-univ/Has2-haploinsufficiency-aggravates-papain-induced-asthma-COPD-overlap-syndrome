# ==============================================================================
# Master Code M: Expanded Pan-Cancer, Immune, Cardio & Bone Scanner (Publication Ready)
# ==============================================================================

# Increase global timeout from 60 seconds (default) to 600 seconds (10 minutes)
options(timeout = 600)

library(ieugwasr)
library(dplyr)
library(stringr)
library(readr)

# 1. Path settings (Universal relative path)
dir_path <- "./data/screening"
if(!dir.exists(dir_path)) {
  message("Warning: Output directory not found. Creating path...")
  dir.create(dir_path, recursive = TRUE)
}
setwd(dir_path)

DATA_FILE <- "rs34048318_rs10505411_GWAS_Checkpoint.csv"
LOG_FILE  <- "GWAS_Done_IDs.txt"

# 2. Environment API Token
# [SECURITY] Replace [YOUR_API_TOKEN_HERE] with your actual OpenGWAS JWT token.
API_TOKEN <- "[YOUR_API_TOKEN_HERE]"
Sys.setenv(OPENGWAS_JWT = API_TOKEN)

TARGET_VARIANTS <- c("rs34048318", "rs10505411") 

# 3. Expanded Regex Keywords
lung_inf_keywords <- "(?i)(lung|respirat|pneumonia|asthma|copd|bronch|pulmonary|infect|sepsis|covid|influenza|flu|tuberculosis|tb|ntm|mycobacteri|aspergill|cytomegalo|cmv|cryptococc|ards|acute lung injury|ali|respiratory failure|mesothelio)"
immune_keywords   <- "(?i)(allergy|allergic|eczema|dermatitis|rheumatoid|arthritis|autoimmune|lupus|psoriasis)"
cancer_keywords   <- "(?i)(cancer|carcinoma|melanoma|tumor|malignan|squamous|adenocarc|neoplasm)"
cardio_stroke_keywords <- "(?i)(cardio|cardiovascular|heart|myocardial|coronary|stroke|infarction|ischemia|atrial|ventricular|cerebral)"
bone_keywords     <- "(?i)(osteoporosis|fracture|bone)"

# Fetching metadata with Retry Mechanism
meta_df <- NULL
attempt <- 1
max_attempts <- 3

while(is.null(meta_df) && attempt <= max_attempts) {
    message(sprintf(">> Fetching metadata (gwasinfo)... Attempt %d of %d", attempt, max_attempts))
    meta_df <- tryCatch({
        gwasinfo()
    }, error = function(e) {
        message("   [!] Timeout or API Error. Waiting 15 seconds before retrying...")
        Sys.sleep(15)
        return(NULL)
    })
    attempt <- attempt + 1
}

if(is.null(meta_df)) {
    stop("CRITICAL ERROR: Could not fetch gwasinfo after 3 attempts. Server overloaded. Try again later.")
}

target_datasets <- meta_df %>%
    filter(
        str_detect(trait, lung_inf_keywords) | 
        str_detect(trait, immune_keywords) | 
        str_detect(trait, cancer_keywords) | 
        str_detect(trait, cardio_stroke_keywords) |
        str_detect(trait, bone_keywords)
    ) %>%
    filter(!is.na(sample_size) & sample_size >= 10000) %>% 
    arrange(desc(sample_size)) 

message(sprintf(">> Total target datasets identified: %d", nrow(target_datasets)))

# 4. Auto-Resume System & Dynamic Chunking
CHUNK_SIZE_MAIN <- 40
CHUNK_SIZE_SUB  <- 10

if (file.exists(DATA_FILE) && !file.exists(LOG_FILE)) {
    tmp_data <- read_csv(DATA_FILE, show_col_types = FALSE)
    writeLines(unique(tmp_data$id), LOG_FILE)
    message(">> Reconstructed LOG_FILE from existing CSV.")
}

if (file.exists(LOG_FILE)) {
    done_ids <- readLines(LOG_FILE)
    message(sprintf(">> Loaded LOG_FILE. Skipping %d already processed IDs.", length(done_ids)))
} else {
    done_ids <- character(0)
    message(">> Starting fresh extraction.")
}

remaining_ids <- setdiff(target_datasets$id, done_ids)

# Helper function
save_and_log <- function(res_df, ids_list) {
    if (nrow(res_df) > 0) {
        tryCatch({
            write_csv(res_df, DATA_FILE, append = file.exists(DATA_FILE))
            message(sprintf("    Success: Appended %d rows to CSV.", nrow(res_df)))
        }, error = function(e) {
            message("    Error: Could not write to CSV. Is it currently locked?")
        })
    } else {
        message("    Info: No matching variants found in this chunk.")
    }
    write(ids_list, LOG_FILE, append = TRUE)
}

# Main Extraction Loop
if (length(remaining_ids) == 0) {
    message(">> All extractions are already complete!")
} else {
    message(sprintf(">> Starting extraction for remaining %d datasets...", length(remaining_ids)))
    
    chunks <- split(remaining_ids, ceiling(seq_along(remaining_ids) / CHUNK_SIZE_MAIN))
    
    for (i in seq_along(chunks)) {
        current_chunk_ids <- chunks[[i]]
        message(sprintf("   Processing Chunk %d / %d (%d IDs)...", i, length(chunks), length(current_chunk_ids)))
        
        res <- tryCatch({
            associations(
                variants = TARGET_VARIANTS, 
                id = current_chunk_ids
            )
        }, error = function(e) {
            return(NULL)
        })
        
        if (!is.null(res)) {
            save_and_log(res, current_chunk_ids)
        } else {
            message(sprintf("   Warning: Network timeout on chunk %d. Falling back to sub-chunks of 10...", i))
            
            sub_chunks <- split(current_chunk_ids, ceiling(seq_along(current_chunk_ids) / CHUNK_SIZE_SUB))
            
            for (j in seq_along(sub_chunks)) {
                sub_chunk_ids <- sub_chunks[[j]]
                message(sprintf("      Sub-chunk %d / %d (%d IDs)...", j, length(sub_chunks), length(sub_chunk_ids)))
                
                res_sub <- tryCatch({
                    associations(
                        variants = TARGET_VARIANTS, 
                        id = sub_chunk_ids
                    )
                }, error = function(e) {
                    return(NULL)
                })
                
                if (!is.null(res_sub)) {
                    save_and_log(res_sub, sub_chunk_ids)
                } else {
                    message("      Error: Sub-chunk failed. Skipping these IDs.")
                }
                Sys.sleep(2) 
            }
        }
        Sys.sleep(5) 
    }
    message(">> Extraction process fully completed! Data is ready.")
}