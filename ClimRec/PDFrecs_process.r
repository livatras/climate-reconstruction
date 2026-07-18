library(crestr)
library(cRacle)
library(dplyr)
library(raster)     # for CRACLE dens_obj() bio import
library(data.table) # for combining reconstruction iterations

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

# this is to make site,species dataframe CRACLE needs
restructure.fossil <- function(data) {
    new.data <- data.frame(
        SampleCode = data$SampleCode,
        species = apply(data[-1], 1, function(row) {
        paste(names(data)[-1][row > 1], collapse = ",")
        }),
        stringsAsFactors = FALSE
    )
    return(new.data)
}

#subsample.modern.data <- function() {}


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

    cat(paste("\r > Running reconstructions", strrep(".", 29), " DONE\n", sep=""))
    combine.iterations(iteration.location = result.dir, 
                        f.title = full.title,
                        site.age.data = fossil.data.all,
                        method="crest")
    
}


run.cracle <- function(min.occ=20,
                      sample.size, 
                      iterations) {
    
    cat(" === RUNNING CRACLE ANALYSIS\n")
    
    # remove Site and yrBP columns from fossil data
    fossil.data <- fossil.data.all[, !(names(fossil.data.all) %in% c("Site", "yrBP"))]
    
    # format fossil data to site, species structure
    fossil.data <- restructure.fossil(fossil.data)
    
    ### Reformat calibration data to cracle-compatible
    # CRACLE requires 'lat', 'lon' colnames, rename
    colnames(calib.data)[colnames(calib.data)=="longitude"] <- "lon" 
    colnames(calib.data)[colnames(calib.data)=="latitude"] <- "lat"
    
    ### create a directory for results. If it exists, overwrite
    result.dir <- "./Reconstructions/CRACLE_reconstructions/each_iteration"
    if (dir.exists(result.dir)) {
        unlink(result.dir, recursive = TRUE)  # delete directory and contents
    }
    dir.create(result.dir, recursive = TRUE)
    
    # start reconstructing
    iterations.done <- 0
    while (iterations.done < iterations) {
        iterations.done <- iterations.done+1
        
        if (iterations.done > 1) {
            # Move cursor up to overwrite the cat()s
            cat("\033[5A")      
        }
        # report iteration. Line 1
        cat(paste("\r > Running reconstruction ", iterations.done, "/", iterations, sep=""))
        
        # Bootstrap each taxon to have same amount of occurrences
        calib.data.subset <- calib.data %>% group_by(ProxyName) %>% sample_n(size=sample.size, replace=TRUE)

        ## dens_obj() requires climate raster...
        # import climate raster
        bio <- stack(climate.path)
        names(bio) <- climate.variable
        
        # Get PDF for each taxon/variable pair. Line 2
        # BEWARE: this function takes a lot of time
        cat("\n     Calculating PDFs...")
        pdfs <- dens_obj(calib.data.subset, clim=bio, manip="condi", bw="nrd0", kern="optcosine", clip="95conf") 
        

        # forget climate raster
        rm(bio)

        # Get density objects for each sample
        samples_ands <- c()
        samples_ors <- c()
        samples_names <- c()
        samples_sp_count <- c()
        
        # Calculating joint PDFs. Line 3
        cat("\n     Assigning PDFs to samples...")
        for (sample in levels(fossil.data$SampleCode)) {            
            sample_species <- fossil.data[fossil.data$SampleCode==site, 2]
            sample_pdfs <- c()
            for (i in 1:length(pdfs)) {
                if (pdfs[[i]]$name %in% sample_species) {
                    sample_pdfs <- c(sample_pdfs, TRUE)
                }
                else {
                    sample_pdfs <- c(sample_pdfs, FALSE)
                }
            }
            if (sum(sample_pdfs) > 1) {
                ands <- and_fun(pdfs[sample_pdfs])
                ors <- or_fun(pdfs[sample_pdfs])
                samples_ands <- c(samples_ands, list(ands))
                samples_ors <- c(samples_ors, list(ors))
                samples_names <- c(samples_names, sample)
                samples_sp_count <- c(samples_sp_count, length(pdfs[sample_pdfs]))
            }
        }
        names(samples_ands) <- samples_names
        names(samples_ors) <- samples_names
        names(samples_sp_count) <- samples_names
        
        # Get optima for each site. Line 4
        cat("\n     Calculating optimal values...")
        samples_optimas_and <- c()
        for (ands in samples_ands) {
            samples_optimas_and <- c(samples_optimas_and, list(get_optim(ands)))
        }
        names(samples_optimas_and) <- names(samples_ands)

        samples_optimas_or <- c()
        for (ors in samples_ors) {
            samples_optimas_or <- c(samples_optimas_or, list(get_optim(ors)))
        }
        names(samples_optimas_or) <- names(samples_ors)
        
        
        # export reconstructions. Line 5
        cat("\n     Exporting results...")
        
        # create folder for each iteration
        iteration.folder.name <- paste(result.dir, "/", full.title, "_", iterations.done, sep="")
        dir.create(iteration.folder.name)
        
        setwd(iteration.folder.name)
        save(file="samples_optimas.rd", list=c("samples_optimas_and", "samples_optimas_or", "samples_ands", "samples_ors", "samples_sp_count"))

        # Exporting CRACLE files
        for (bnr in 1:length(climate.variable)) {
            o_names <- c()
            o_min <- c()
            o_max <- c()
            o_avg <- c()
            o_count <- c()
            for (sample in names(samples_optimas_and)) { 
                o_names <- c(o_names, sample)
                o_min <- c(o_min, samples_optimas_and[[sample]][["conintgauss"]][[bnr]][[1]])
                o_max <- c(o_max, samples_optimas_and[[sample]][["conintgauss"]][[bnr]][[2]])
                o_avg <- c(o_avg, mean(samples_optimas_and[[sample]][["conintgauss"]][[bnr]]))
                o_count <- c(o_count, samples_sp_count[sample])
            }
            out_frame <- data.frame(o_names, o_min, o_max, o_avg, o_count)
            names(out_frame) <- c("SampleCode", "0.95_inf", "0.95_sup", "optima", "sp_count")
            write.csv(out_frame, file="Reconstruction_pCRACLE.csv")
        }

        for (bnr in 1:length(names(climate.variable))) {
            o_names <- c()
            o_min <- c()
            o_max <- c()
            o_avg <- c()
            o_count <- c()
            for (sample in names(samples_optimas_and)) { 
                o_names <- c(o_names, sample)
                o_min <- c(o_min, samples_optimas_and[[sample]][["conintkde"]][[bnr]][[1]])
                o_max <- c(o_max, samples_optimas_and[[sample]][["conintkde"]][[bnr]][[2]])
                o_avg <- c(o_avg, mean(samples_optimas_and[[sample]][["conintkde"]][[bnr]]))
                o_count <- c(o_count, samples_sp_count[sample])
            }
            out_frame <- data.frame(o_names, o_min, o_max, o_avg, o_count)
            names(out_frame) <- c("SampleCode", "95_inf", "0.95_sup", "optima", "sp_count")
            write.csv(out_frame, file="Reconstruction_nCRACLE.csv")
        }
        
        # get back to original location
        setwd("../../../../")
    }
}
 
