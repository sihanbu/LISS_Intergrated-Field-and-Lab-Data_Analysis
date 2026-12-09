require(biomformat)


table<-read_qza("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/PICRUST/Lab/table-filtered-decontam-gut.qza")

class(table$data)
dim(table$data)

guttable<-table[["data"]]
guttable<-t(guttable)

guttable<-as.data.frame(guttable)
guttable<-rownames_to_column(guttable, var="sampleID")


#Data transformation I did
#For duplicates - rowsum and pick the one with higher sum
#change the sampleID name that match my metadata from R analysis

# Sum all original columns except the first (sampleID)
row_total <- rowSums(guttable[, -1, drop = FALSE], na.rm = TRUE)

# Capture the sample number and the optional suffix after "_"
id_parts <- stringr::str_match(
  guttable$sampleID,
  "^LISSLabGutsWater([0-9]+)(?:_([0-9]+))?$"
)
stopifnot(!anyNA(id_parts[, 2]))

counts_with_ids <- guttable %>%
  dplyr::ungroup() %>%
  dplyr::mutate(
    row_sum = row_total,
    newID = id_parts[, 2],
    duplicate = dplyr::coalesce(id_parts[, 3], "")
  )

counts_kept <- counts_with_ids %>%
  dplyr::group_by(newID) %>%
  dplyr::slice_max(order_by = row_sum, n = 1, with_ties = FALSE) %>%
  dplyr::ungroup()

counts_kept <-counts_kept[,-c(1,1754,1752)]
#write.csv(counts_kept, "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/PICRUST/Lab/guttableID_Original.csv",row.names = F)
 
guttable_new<-read.csv("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/PICRUST/Lab/guttableID_Original.csv", header=T,check.names = FALSE)

#make sure rowname is taxa, colname is sampleID
guttable_new<-column_to_rownames(guttable_new,var="newID") 
gut_matrix <- as.matrix(guttable_new)
guttable_new <- base::t(gut_matrix)



#convert to biom file
otu_table(guttable_new,taxa_are_rows = TRUE) %>% 
  as("matrix") %>%
  make_biom() %>%
  write_biom("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/PICRUST/Lab/table_gut.biom")
