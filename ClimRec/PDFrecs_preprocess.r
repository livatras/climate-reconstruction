library(raster) # for extracting climate data
library(data.table) # for grouping function: merging tables


# Raw GBIF download data has separate columns for genus and species, 
# thus code combines both columns as "ProxyName"
# Also, through this code, I remove all other unneccessary columns
# The returned data frame already works with GBIF.CLIM.extract()
GBIF.reformat <- function(path) {
    cat(" === REFORMATTING GBIF DOWNLOAD\n")
    # import GBIF downloaded data
    cat(" > Importing GBIF data...")
    df <- read.csv(path, sep="\t")#, check.names=FALSE, header=TRUE, row.names=NULL)
    cat(strrep(".", 30), "DONE\n")
    # For extraction, taxa in both genus and species level needs to be in one column. Following lines combine those files. And removes unnecessary columns

    cat(" > Combining taxa columns...")
    gbif.data.species <- df[, c("taxonKey", "species", "decimalLongitude", "decimalLatitude")]
    gbif.data.genus <- df[, c("taxonKey", "genus", "decimalLongitude", "decimalLatitude")]

    # prepare new column names and rename subsets
    gbif.colnames <- c("taxonid", "ProxyName", "longitude", "latitude")
    names(gbif.data.species) <- gbif.colnames
    names(gbif.data.genus) <- gbif.colnames

    # now that the colnames are the same, we can merge both subsets
    gbif.data <- rbind(gbif.data.species, gbif.data.genus)
    cat(strrep(".", 27), "DONE\n")
    
    cat(" > Delete empty rows...")
    # delete row if ProxyName is empty
    gbif.data <- gbif.data[gbif.data$ProxyName != "", ]
    cat(strrep(".", 32), "DONE\n")

    cat(" > Formatting columns...")
    # replace taxonid column with ProxyName values, otherwise reconstructions might crash
    gbif.data$taxonid <- gbif.data$ProxyName
    
    cat(strrep(".", 31), "DONE\n\n")
    
    # In GBIF data, coordinate type is 'character' but for extraction 'double' is needed
    # Convert to numeric
    gbif.data$longitude <- as.numeric(as.character(gbif.data$longitude))
    gbif.data$latitude <- as.numeric(as.character(gbif.data$latitude))
    
    return(gbif.data)
}


# This function takes GBIF data (.csv) and reference file (.csv) to 
# group the occurrences according to Group data (for, e.g., sedaDNA). 
# Based on the occurrence coordinates, code exports climate data from 
# the given GeoTiffs. The result is a .csv file with species, 
# coordinates and extracted values that can later be used as the 
# calibration data for PDF-based recs.

# path must lead to a format:
# Groups    GBIF_taxa
# group1    a,b,c
# group2    d
# ...
GBIF.grouping <- function(gbif.data, path) {
    cat(" === GROUPING TAXA \n")
    # read in reference file
    ref.data <- read.csv(path, sep="\t")
    cat(" > Grouping...")
    # create list where groups will be added
    l <- list()
    #colnames(gbif.grouped) <- c("taxonid", "ProxyName", "longitude", "latitude")
    not.found <- c()
    
    # take each group from reference file
    for (i in 1:nrow(ref.data)) {
        cat("\r > Grouping... ", i, "/", nrow(ref.data), sep="")
        # define group name
        group.name <- ref.data[, 1][i]
        
        # define taxa within each group
        group.content <- unlist(strsplit(ref.data[, 2][i], ", "))

        # subset the taxa from the gbif download data frame
        group.taxa.gbif <- gbif.data[gbif.data$ProxyName %in% group.content,]
        
        # check if taxa is indeed found (sometimes issues arise from gbif synonyms; this also helps with identifying that)
        if (nrow(group.taxa.gbif) == 0) {
             not.found <- c(not.found, group.name)
        } else {
            # rename the group taxonid to the group name used in fossil data
            # ProxyName stays the same for now(?)
            group.taxa.gbif$taxonid <- group.name
            # add the new subset to final data frame: gbif.grouped
            l[[i]] <- group.taxa.gbif
        }
    }
    gbif.grouped <- rbindlist(l)
    cat("\r > Grouping", strrep(".", 45), "DONE\n", sep="")
    if (length(not.found) > 0) {
        cat("GRR: Missing group", not.found, "\n")}
    cat("\n")
    
    return(gbif.grouped)
}

########################################################################
#####################       Climate extraction      ####################
########################################################################


GBIF.CLIM.extract <- function(gbif.data, c.path, c.var) {
    cat(" === EXTRACTING CLIMATE \n")
    
    cat(" > Importing climate data...")
    bio <- stack(c.path)
    names(bio) <- c.var
    cat(strrep(".", 27), "DONE\n")
    
    cat(" > Extracting climate data...")
    extract <- raster::extract(bio, cbind(gbif.data$longitude, gbif.data$latitude), cellnumbers=F)
    gbif.clim <- cbind(gbif.data, extract)
    cat(strrep(".", 26), "DONE Occ. count:", nrow(gbif.clim), "\n")

    # it is almost certain that multiple rows will have NA clim values because the coord are outside CR range
    # Remove those rows
    cat(" > Removing NA climate values...")
    gbif.clim <- na.omit(gbif.clim)
    cat(strrep(".", 23), "DONE Occ. count:", nrow(gbif.clim), "\n")

    cat(" > Saving file in preprocess folder...")
    write.csv(gbif.clim, paste("./Preprocess/", analysis.title, "_", climate.extent, "_", 'GBIF_CalibrationData.csv', sep=""), sep="\t", row.names = FALSE)
    cat(strrep(".", 12), "DONE\n\n")
}
