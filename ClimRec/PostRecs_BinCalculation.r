library(plyr) # to round the age points
library(readxl) # to read excel files

########################################################################

# The expected data frame given to the functions are: 
# SampleCode, SiteName, yrBP, [climate value/s]

########################################################################

# Bootstrap function, called from binmean()
# It calculates the mean n times, and returns to 2.5% and 97.5% values
# d: a vector containing samples for bootstrap
# n: bootstrap iteration amount, default is 1000
bootstrap <- function(d, n=1000) {
    sample_size <- length(d)
    boot.mean <- c() 
    
    # bootstrap sample and calculate mean
    
    for (i in 1:n) {
        b.mean <- sample(d, size=sample_size, replace=TRUE)
        boot.mean <- append(boot.mean, b.mean)
    }
    
    # return the 2.5% and 97.5% percentiles
    return(quantile(boot.mean, probs = c(.025, .975)))
}

create.binmeans <- function(bs, 
                            bootn = bootn,
                            bin.mid = NA,
                            s.name = NA) {
    # take only the climate reconstruction values.
    # This means always removing first two columns.
    bs.clim <- bs[, -c(1,2,3)]

    # convert data to vector
    clim.vector <- as.vector(as.matrix(bs.clim))

    # means can be calculated only if there is more than one value within bin (one appears in case only one method is used)
    if (length(clim.vector) > 1) {
        # calculate mean of the data
        clim.mean <- mean(clim.vector)

        # calculate bootstrap min max values of each parameter
        clim.conf <- bootstrap(clim.vector, n=bootn)

        # prepare result row
        bin.row <- list(s.name, bin.mid, 
                     clim.mean, clim.conf[1], clim.conf[2])
        
        return(bin.row)
    }
}     


# Function that calculates mean (bootstrapped or no) values of a given bin.
# df: given data frame with structure CalAgeBP,col1,col2,col3... 
#      where CalAgeBP is in regular years
# bin: the size of the bin. Default is 50. It calcualtes bin limits as
#      e.g., bin 0–49; mean 25 || bin 50–99; mean 75 etc.
# sites.separate: TRUE if bins should be done for different sites/records separately. Default is FALSE
#      this requires the colname "SiteName"
# boot: whether to do bootstrapping or not: TRUE or FALSE; default is TRUE
#       if set as FALSE, then result will simply be a mean of all given values
# bootn: parameter for bootstrap(): iterations. Default is 1000
binmean <- function(df, bin, sites.separate=FALSE, bootn=1000) {
    cat("\n=== CALCULATING BIN MEANS...")
    # check if first two columns are correct
    if (any(c(colnames(df[1]), colnames(df[2]), colnames(df[3])) != c("SampleCode", "SiteName", "yrBP"))) { 
        cat("GRR: first three columns of a given data should be\n        'SampleCode', 'SiteName', and 'yrBP'\n     with the rest being the climate values\n\n")
        exit()
    }
    if (sites.separate) {cat("separate sites...")
    } else if (sites.separate == FALSE) {cat("combined sites...")}
        
    # define bin steps
    age.end <- round_any(min(df$yrBP), bin, floor)
    age.start <- round_any(max(df$yrBP), bin, ceiling)
    age.points <- seq(age.end, age.start, bin)
    
    # create empty df where bins will be saved
    # df will always have five colums:
    # SiteName*, yrBP, optima, min95, max95
    # *in case site.separate=FALSE, then SiteName objects will be "AllSites"
    bin.df <- data.frame(matrix(nrow = 0, ncol = 5))

    # Take each bin
    for (i in 1:length(age.points)) {

        # set bin age limits
        min.limit <- age.points[i]
        max.limit <- age.points[i+1]

        # subset data and get age windows
        bin.subset <- df[df$yrBP >= min.limit & df$yrBP < max.limit, ]
        # remove NA values
        bin.subset <- na.omit(bin.subset)

        # if there are values within the data
        if (nrow(bin.subset) > 0) {
            if (sites.separate == TRUE) {
                site <- unique(bin.subset$SiteName)
                for (s in site) {
                    bin.subset.site <- bin.subset[bin.subset$SiteName == s, ] 
                    bin.row <- create.binmeans(bin.subset.site, bootn, bin.mid=age.points[i]+bin/2, s.name = s)
                    bin.df <- rbind(bin.df, bin.row)
                }

            } else if (sites.separate == FALSE) {
                bin.row <- create.binmeans(bin.subset, bootn, bin.mid=age.points[i]+bin/2, s.name = "all")
                bin.df <- rbind(bin.df, bin.row)
            } else {
                cat("GRR: sites.separate must be either TRUE (work with each site separately) or FALSE (combine all sites)\n\n")
                exit()
            }
        }
    }
    colnames(bin.df) <- c("SiteName", "yrBP", "optim", "min", "max")
    cat(" DONE\n")
    return(bin.df)

}
