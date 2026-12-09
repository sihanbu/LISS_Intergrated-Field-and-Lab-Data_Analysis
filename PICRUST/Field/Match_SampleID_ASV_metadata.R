require(biomformat)

table<-read_qza("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/Field\ Water\ and\ Guts\ Analysis/picrust2/table-filtered-decontam-gut.qza")

table
class(table$data)
dim(table$data)

guttable<-table[["data"]]
guttable<-t(guttable)

guttable<-as.data.frame(guttable)
guttable<-rownames_to_column(guttable, var="sampleID")

#write.csv(guttable, "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/Field\ Water\ and\ Guts\ Analysis/picrust2/guttableID_Original.csv",row.names = F)

guttable_new<-read.csv("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/Field\ Water\ and\ Guts\ Analysis/picrust2/guttableID_updateID.csv", header=T,check.names = FALSE)

#Data transformation I did
#For duplicates - rowsum and pick the one with higher sum
#change the sampleID name that match my metadata from R analysis

#make sure rowname is taxa, colname is sampleID
guttable_new<-column_to_rownames(guttable_new,var="sampleID") 
guttable_new<-t(guttable_new)
 



otu_table(guttable_new,taxa_are_rows = TRUE) %>% 
  as("matrix") %>%
  make_biom() %>%
  write_biom("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/Field\ Water\ and\ Guts\ Analysis/picrust2/table_gut.biom")




write.table(guts, "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/Field\ Water\ and\ Guts\ Analysis/picrust2/guts.tsv", sep = "\t", quote = FALSE, row.names = FALSE)