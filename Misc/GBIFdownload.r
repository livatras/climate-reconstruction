    #################################
    ##   DOWNLOAD DATA FROM GBIF   ##
    #################################


library(rgbif) # to acess GBIF
#library(dplyr) # to manipulate with result_search columns

# For 'GBIF_USER', 'GBIF_PWD', 'GBIF_EMAIL' check .Reviron file


# exit function -- always useful
exit <- function() { invokeRestart("abort") }

hehe <- function() { print("hehe") }

exit()
# SET WHAT TO DO
get_taxonKeys <- FALSE
download_data <- TRUE # requires taxonKeys

##################   GET taxonKey FOR ALL NEEDED TAXA
if (get_taxonKeys == TRUE) {
    cat("\n\n", strrep(" ", 5), strrep("=", 44), "\n", strrep(" ", 5), strrep("=", 5), strrep(" ", 4), "Initiating backbone search", strrep(" ", 4), strrep("=", 5), "\n", strrep(" ", 5), strrep("=", 44), "\n", sep="")
    # should taxonKey search file be saved? (doesn't save if all search levels done and still have missing taxa)
    save_search <- TRUE
    
    needed_taxa <- read.csv("All_needed_species_NE_DNA_Cluster.csv")

    # create a list of taxa names that should be downloaded
    taxa_list <- as.vector(unlist(needed_taxa))
    
    cat("\nSearching for exact matches\n")
    cat("    ...matchType=EXACT, status=ACCEPTED...")
    # find all taxonkeys that match the taxa list names (verbose=TRUE, which means one taxa might have multiple entries)
    first_search <- name_backbone_checklist(taxa_list, verbose=TRUE)
    # filter out taxonkeys that are not plants
    first_search <- subset(first_search, first_search$kingdom == "Plantae")
    # filter out taxonkeys that have no exact names
    first_search <- subset(first_search, first_search$matchType == "EXACT")
    # filter out taxonkeys that do not have accepted status
    first_search <- subset(first_search, first_search$status == "ACCEPTED")
    
    # There likely are missing taxonkeys for some taxa.
    
    # compare taxa_list with found taxa names
    missing_taxa <- setdiff(taxa_list, first_search$canonicalName)
    if (length(missing_taxa)==0) {
        cat("...all taxa found. Yay!\n")
    } else {
        cat("\n\n ")
        cat(paste("        Can't find: ", missing_taxa, "\n", sep=""))
        
        cat("\nIncreasing search range\n")
        second_search <- name_backbone_checklist(missing_taxa, verbose=TRUE)
        # filter out taxonkeys that are not plants
        second_search <- subset(second_search, second_search$kingdom == "Plantae")
        
        # allow matchType EXACT or HIGHERRANK
        cat("   ...allow matchType = HIGHERRANK (usually finds missing genus)...")        
        second_search <- subset(second_search, second_search$matchType %in% c("EXACT", "HIGHERRANK"))
        second_search <- subset(second_search, second_search$status == "ACCEPTED")

        # compare taxa_list with found taxa names AGAIN
        still_missing_taxa <- setdiff(missing_taxa, second_search$canonicalName)
        if (length(still_missing_taxa)==0) {
            cat("...now all taxa found. Yay!\n")
        } else {
            cat("\n\n")
            cat(paste("        Can't find: ", still_missing_taxa, "\n"), sep="")
            cat("\nIncreasing search range\n")
            third_search <- name_backbone_checklist(still_missing_taxa, verbose=TRUE)
            # filter out taxonkeys that are not plants
            third_search <- subset(third_search, third_search$kingdom == "Plantae")
            
            # allow matchType EXACT or HIGHERRANK and status ACCEPTED or SYNONYM
            cat("   ...allow status=SYNONYM...")        
            third_search <- subset(third_search, third_search$matchType %in% c("EXACT"))#, "HIGHERRANK"))
            third_search <- subset(third_search, third_search$status %in% c("ACCEPTED", "SYNONYM"))            
        
            still_still_missing_taxa <- setdiff(still_missing_taxa, third_search$canonicalName)
            if (length(still_still_missing_taxa)==0) {
                cat("...now all taxa found. Yay!\n")
            } else {
                cat("\n\n")
                cat(paste("        Can't find: ", still_still_missing_taxa, "\n", sep=""))
                cat("no more search options... :(\n\n")
                save <- FALSE
            }
        }
    }
    
    # GRR: FOLLOWING CODE ASSUMES THERE ARE THREE SEARCHES
    # GRR: FOLLOWING CODE ASSUMES THERE ARE THREE SEARCHES
    if (save_search==TRUE) {
        cat("\nSaving detailed backbone searches\n")
        search_location <- "./detailed_backbone_searches/"
        if (file.exists(search_location)==FALSE) {
            dir.create(search_location)
        }
        write.csv(first_search, paste(search_location, "backbone_mtEXACT_stACCEPTED.csv", sep=""))
        write.csv(second_search, paste(search_location, "backbone_mtEXACT_HIGHERRANK_stACCEPTED.csv", sep=""))
        write.csv(third_search, paste(search_location, "backbone_mtEXACT_EXACT_stACCEPTED_SYNONYM.csv", sep=""))
        
        
        cat("Saving combined and cleaned backbone file\n")
        
        # saving only scientificName, canonicalName, rank, status, matchtype, genusKey, speciesKey columns of each search 
        result_columns <- c("scientificName", "canonicalName", "genusKey", "speciesKey")
        first_search.filtCols <- first_search[, result_columns]
        second_search.filtCols <- second_search[, result_columns]
        third_search.filtCols <- third_search[, result_columns]
        
        # combine all searches together
        result_search <- rbind(first_search.filtCols, second_search.filtCols)
        result_search <- rbind(result_search, third_search.filtCols)
        
        # !!!!!!! GBIF gives more Keys than necessary !!!!!!!
        # e.g., if "Betula" is in canonical name, GBIF also gives both rank=species and rank=genus taxonKeys, which I don't need
        # To be 100% sure, I need to check if the canonical name is species or no, and I don't trust "rank"
        result_search <- result_search %>%
            mutate(rank = if_else(grepl(" ", canonicalName), "species", "genus"))
        
        # now, create a new column "taxonKey", where values are either "genusKey" or "speciesKey" depending on the rank
        result_search <- result_search %>%
            mutate(taxonKey = if_else(rank == "species", speciesKey, genusKey))
        
        write.csv(result_search, "./backbone_taxonKey.csv")
    }
}

#################   DOWNLOAD GBIF DATA FROM TAXONKEYS

if (download_data == TRUE) {
    cat("\n\n", strrep(" ", 5), strrep("=", 44), "\n", strrep(" ", 5), strrep("=", 5), strrep(" ", 5), "Initiating GBIF download", strrep(" ", 5), strrep("=", 5), "\n", strrep(" ", 5), strrep("=", 44), "\n", sep="")
    # import backbone file
    backbone <- read.csv("./backbone_taxonKey.csv")
    taxonKey_list <- as.vector(unlist(backbone$taxonKey))

    # It is possible the taxonKeys repeat. Remove the repeats.
    taxonKey_list <- unique(taxonKey_list)
        
    ##################   DOWNLOAD (BASED ON taxonKey)
    gbif_data <- occ_download(
        pred("hasGeospatialIssue", FALSE),
        pred("hasCoordinate", TRUE),
        pred("occurrenceStatus","PRESENT"),
        pred_not(pred_in("basisOfRecord",c("FOSSIL_SPECIMEN"))),
        pred_gte("year", 1961),
        pred_lte("year", 1990),
        pred_in("taxonKey", taxonKey_list),
        # pred_in("taxonKey", 2684241),
        format = "SIMPLE_CSV"
        )
    
    print(gbif_data)

    # check the status of download
    print(occ_download_wait(gbif_data))

    # DOWNLOAD STATUS INFO
    #    PREPARING: just submitted by user and awaiting processing (typically only a few seconds)
    #    RUNNING: being created (takes typically 1-15 minutes)
    #    FAILED: something unexpected went wrong
    #    KILLED: user decided to abort the job while it was in PREPARING or RUNNING phase
    #    SUCCEEDED: The download was created and the user was informed
    #    FILE_ERASED: The download was deleted according to the retention policy, see https://www.gbif.org/faq?question=for-how-long-will-does-gbif-store-downloads

    # do final download to the computer
    FIN_data <- occ_download_get(gbif_data)

    # get citation
    cat("\n =============== CITATIONS: =============== \n")
    print(citation())
    cat("\n")
    print(citation(package = "rgbif"))
    cat("\n")
    print(gbif_data)
    cat("\n !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! \n")
    cat("\n !!!!!!!!    SAVE THESE CITATIONS IN A SAFE FILE    !!!!!!!! \n")
    cat("\n !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! \n")
    cat("\n\n Done! :) \n")
}

