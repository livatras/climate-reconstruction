library(crestr)
library(dplyr)
library(data.table) # for combining reconstruction iterations

########################################################################
####                            PROCESS                             ####
########################################################################

import.reconstruction.data <- function(min.occ=20) {    
    cat(" === IMPORTING RECONSTRUCTION DATA\n")

    cat(" > Importing calibration data...")
    cr.data <- read.csv(paste("./Preprocess/", analysis.title, "_", climate.extent, "_", 'GBIF_CalibrationData.csv', sep=""), sep=",")
    cat(strrep(".", 23), "DONE\n")
    
    # Fossil data should follow columns (in this order): SampleCode, Site, yearBP, Alnus, Betula,..,zz plant
    # For reconstructions, Site and yrBP will be dropped, but will be used later to combine iterations and format reconstructions
    cat(" > Importing fossil data...")
    f.data <- read.csv(paste("./Preprocess/", analysis.title, "_fossil.csv", sep=""))
    cat(strrep(".", 28), "DONE\n")
    
    cat(" > Cleaning up data...")    
    # remove "cells" column if there is one
    cr.data <- cr.data[, !(names(cr.data) %in% c("cells"))]
    
    # remove unnecessary taxa from the calibration data. Just in case.
    f.taxa <- colnames(f.data[, -1])
    cr.data <- cr.data[cr.data$ProxyName %in% f.taxa, ]
    
    # remove species with not enough occurrences
    # get how many times each ProxyName appears in dataset
    taxa.counts <- summarise(group_by(cr.data, ProxyName), repeats = n())

    # get taxa that is with less than minimum required occurrences 
    taxa.counts.less <- taxa.counts[taxa.counts$repeats<min.occ, ]
    # remove those rows that have taxa with not enough occurences
    cr.data <- cr.data[!cr.data$ProxyName %in% c(taxa.counts.less$ProxyName), ]
    
    cat("   (Removed taxa with less than", min.occ, "occurrences...)\n\n")        
    
    return(list(cr.data, f.data))
    
}


combine.iterations <- function(iteration.location, 
                                f.title, 
                                site.age.data,
                                method="unknownMethod") {
    cat(" > combining iterations...")
    
    # take each iteration, add iteration nr, Site and yrBP data
    site.age.data <- site.age.data[, names(fossil.data.all) %in% c("SampleCode", "Site", "yrBP")] 
    
    # put all iterations together (requires iteration nr column)
    # create a list for iterations
    l <- list()
    
    # find each iteration (FOR NOW, ASSUMING IT WILL ALWAYS BE SAVED AS 'Reconstruction.csv')
    found.reconstructions <- list.files(path=iteration.location, pattern="Reconstruction.csv", full.names=TRUE, recursive=TRUE)
    i <- 0
    
    for (fr in found.reconstructions) {
        # read reconstruction
        rec <- read.csv(fr)
        
        # add the metadata columns
        rec <- merge(rec,site.age.data, by=c("SampleCode"))
        
        # setting iteration number
        i <- i+1
        # and adding it to an iteration column
        rec$iteration <- i 
        
        # delete NA rows
        rec <- na.omit(rec)

        # add to list
        l[[i]] <- rec
        }
    
    recs.grouped <- rbindlist(l)
    # save (bins will be used in post processing)
    write.csv(recs.grouped, paste("./Reconstructions/", f.title, "_", method, ".csv", sep=""))
    
    cat(strrep(".", 29), "DONE\n\n")
}


subsample.modern.data <- function() {}


run.crest <- function(min.occ=20,
                      sample.size, 
                      iterations.done=0, 
                      iterations) {
    
    cat(" === RUNNING CREST ANALYSIS\n")
    
    # remove Site and yrBP columns from fossil data
    fossil.data <- fossil.data.all[, !(names(fossil.data.all) %in% c("Site", "yrBP"))]
    
    # create a directory for results. If it exists, overwrite
    result.dir <- "./Reconstructions/CREST_reconstructions/each_iteration"
    
    if (dir.exists(result.dir)) {
        unlink(result.dir, recursive = TRUE)  # delete directory and contents
    }
    dir.create(result.dir, recursive = TRUE)
    
    while (iterations.done < iterations) {
        iterations.done <- iterations.done+1
        
        # report iteration
        cat(paste("\r > Running reconstruction ", iterations.done, "/", iterations, sep=""))
        
        # Bootstrap each taxon to have same amount of occurrences
        calib.data.subset <- calib.data %>% group_by(ProxyName) %>% sample_n(size=sample.size, replace=TRUE)

        # later on crest.set_modern_data() requires in distributions:
        # first column to be taxonid
        # second column to be ProxyName
        # third column to be longitude
        # fourth column to be latitude
        # check if that is correct:
        if (all(c("taxonid", "ProxyName", "longitude", "latitude") != names(calib.data.subset)[1:4])) {
            cat("\nGRR: calibration .csv should have columns (in this order): 'taxonid','ProxyName','longitude','latitude', '[clim_par]'")
            exit()
        }
        # subset modern climate data (aka climate_space) as
        # "the first two columns containing longitudes and latitudes
        # and the subsequent columns the climate variables to reconstruct"
        #cat("   Get modern climate data...")
        climate.data <- calib.data.subset[, -c(1,2)]


        # later on crest.set_modern_data() requires in climate_space:
        # first column to be longitude
        # second column to be latitude
        # check if that is correct:
        if (all(c("longitude", "latitude") != names(climate.data)[1:2])) {
            cat("\nGRR: climate_space should have first two column names in this order: 'longitude','latitude'")
            exit()
        }
        
        # get climate variable names
        climate.variable.names <- names(climate.data[, -c(1,2)])
        #Trying wrapper function
        
        cat(paste("\r > Running reconstruction ", iterations.done, "/", iterations, "    Reconstructing", sep=""))
        crest.recs <- crest(df=fossil.data,
                            climate = climate.variable.names,
                            pse = NA, 
                            distributions = calib.data.subset,
                            site_name = full.title,
                            minGridCells = min.occ,
                            bin_width = rep(1, length(climate.variable.names)),
                            shape = rep("normal", length(climate.variable.names)),
                            npoints = 500,
                            geoWeighting = TRUE,
                            climateSpaceWeighting = TRUE,
                            climateSpaceWeighting.type = 'linear',
                            presenceThreshold = 0,
                            taxWeight = "presence/absence",
                            uncertainties = c(0.5, 0.95),
                            leave_one_out = TRUE,
                            verbose=FALSE)
        
        
        cat(paste("\r > Running reconstruction ", iterations.done, "/", iterations, "    Exporting     ", sep=""))
        
        
        # Go to location where reconstructions will be saved
        setwd(result.dir)
        
        # export reconstructions
        export(crest.recs,
                climate = climate.variable.names,
                dataname = paste(full.title, "CREST", iterations.done, sep="_"),
                as.csv = TRUE,
                fullUncertainties = TRUE,
                loo = TRUE,
                weights = TRUE,
                pdfs = TRUE
                )
        
        # get back to original location
        setwd("../../../")
        }
    }

    cat(paste("\r > Running reconstructions", strrep(".", 29), " DONE\n", sep=""))
    combine.iterations(iteration.location = result.dir, 
                        f.title = full.title,
                        site.age.data = fossil.data.all,
                        method="crest")
    
}


run.cracle <- function(min.occ=20,
                      sample.size, 
                      iterations.done=0, 
                      iterations) {}
                      
