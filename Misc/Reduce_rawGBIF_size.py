import pandas as pd

# This code is necessary if the GBIF raw data is way too heavy. 
# just keep the needed cols and save the file again

df = pd.read_csv("./GBIF_Rijal_cluster_RAW.csv", usecols = ["taxonKey", "genus", "species", "decimalLongitude", "decimalLatitude"], low_memory = True, sep="\t")
df.to_csv("./GBIF_Rijal_cluster_RAWcleaned.csv", index=False, sep="\t")
