#!/usr/bin/env Rscript
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# Check_counts.R
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#
# Check counts
# Author: Mischa Steketee (m.f.b.steketee@amsterdamumc.nl)
#
# Usage:
# Rscript Check_counts.R -i<input> -i2<old_counts>   -o{output_plot}
#
# TODO:
# 1) 
# History:
# 29-3-2024: Creation
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
  # 0.1  Import Libraries
  #-------------------------------------------------------------------------------
suppressMessages(library(optparse))
suppressMessages(library(dplyr))
library(data.table)
suppressMessages(library(stringr))
library(readr)
library(readxl)
library(umap)
library(ggplot2)

#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 1.0  Parse commandline arguments
#-------------------------------------------------------------------------------
option_list = list(
  make_option(c("-i", "--input"), action = "store", default = NA, type = 'character', help = "Provide path to input dir"),
  make_option(c("-o", "--output"), action = "store", default = NA, type = 'character', help = "Provide path to output file")
)

input= (parse_args(OptionParser(option_list = option_list)))$input
output_plot= (parse_args(OptionParser(option_list = option_list)))$output

#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 1.1  Load in data
#-------------------------------------------------------------------------------
new_counts = read_delim("/run/user/1003/gvfs/sftp:host=ares/net/beegfs/cfg/tgac/m.steketee/DLBCL_EV-mRNAseq/result/mRNA_DLBCL_round2.txt", 
                                                 delim = " ", escape_double = FALSE, trim_ws = TRUE)

## remove unneccessary columns
new_counts = new_counts[,c(1,7:165)]
new_annotation_italy = read_excel('/run/user/1003/gvfs/sftp:host=ares/net/beegfs/cfg/tgac/m.steketee/DLBCL_BLADE/data/raw_counts/bulk/third_run/Filippo_EVmRNA_MAR2024.xlsx')
new_annotation_DLBCL = read_excel('/run/user/1003/gvfs/sftp:host=ares/net/beegfs/cfg/tgac/m.steketee/DLBCL_BLADE/data/raw_counts/bulk/third_run/DLBCL_EVmRNA_Annotation_MAR2024.xlsx')

#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 1.2 Merge data
#-------------------------------------------------------------------------------
## only new _counts
new_counts_t = as.data.frame(t(new_counts[,-1]))
colnames(new_counts_t) = new_counts$Geneid

## Italy
new_counts_t_italy = merge(new_counts_t, new_annotation_italy, by.x = 'row.names', by.y = 'erg_id')
rownames(new_counts_t_italy) = new_counts_t_italy$Row.names
new_counts_t_italy = new_counts_t_italy[,-1]
# Filter out healthy
new_counts_healthy = as.data.frame(t(new_counts_t_italy %>% filter(eot_response...8 == 'healthy') %>%
  select(!(seq_run:eot_response...8))))
new_counts_healthy$Geneid = rownames(new_counts_healthy)
new_counts_healthy = new_counts_healthy %>% select(Geneid, everything()) ## Move gene ID to first

# Filter out Italy and split on small/large
new_counts_italy_20K= as.data.frame(t(new_counts_t_italy %>% filter(eot_response...6 == 'UC 20K' & cohort == 'BioLymph') %>%
                                       select(!(seq_run:eot_response...8))))
new_counts_italy_20K$Geneid = rownames(new_counts_italy_20K)
new_counts_italy_20K= new_counts_italy_20K %>% select(Geneid, everything())

new_counts_italy_100K= as.data.frame(t(new_counts_t_italy%>% filter(eot_response...6 == 'UC 100K'& cohort == 'BioLymph') %>%
                                        select(!(seq_run:eot_response...8))))
new_counts_italy_100K$Geneid = rownames(new_counts_italy_100K)
new_counts_italy_100K= new_counts_italy_100K %>% select(Geneid, everything())


## DLBCL
new_counts_DLBCL = merge(new_counts_t, new_annotation_DLBCL, by.x = 'row.names', by.y = 'sample_id')
new_counts_DLBCL = as.data.frame(t(new_counts_DLBCL%>% filter(eot_response != 'Healthy') %>%
                  select(!(seq_run:eot_response))))
colnames(new_counts_DLBCL) = new_counts_DLBCL[1,]
new_counts_DLBCL = new_counts_DLBCL[-1,]
new_counts_DLBCL$Geneid = rownames(new_counts_DLBCL)
new_counts_DLBCL= new_counts_DLBCL %>% select(Geneid, everything())
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 2.1  Create UMAP
#-------------------------------------------------------------------------------
italy = cbind(new_counts_italy_100K, new_counts_italy_20K[,-1])
new_counts_t_normalized = italy %>% mutate_at(vars(-Geneid),funs(./sum(.)*10000))

custom.config = umap.defaults
custom.config$n_neighbors = 15
#UMAP_single = umap(new_counts_t[1:28278], config = custom.config)
UMAP_single = umap(t(italy[,-1]), config = custom.config)

plot = data.frame(UMAP_single$layout)
size = rep('100k', 24)
size[13:24] = '20K'
plot = cbind(plot,size)
ggplot(plot, aes(x=X1, y=X2, color= size)) + geom_point()

#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 2.2  Save data
#-------------------------------------------------------------------------------
outfile = '/run/user/1003/gvfs/sftp:host=ares/net/beegfs/cfg/tgac/m.steketee/DLBCL_EV-mRNAseq/result/'
## Italy
write.table(new_counts_italy_20K, paste0(outfile, 'mRNA_DLBCL_20K.txt'), row.names = FALSE, sep = '\t')
write.table(new_counts_italy_100K, paste0(outfile, 'mRNA_DLBCL_100K.txt'), row.names = FALSE, sep = '\t')
# Healthy
write.table(new_counts_healthy, paste0(outfile, 'mRNA_DLBCL_healthy_2.txt'), row.names = FALSE, sep = '\t')
# DLBCL
write.table(new_counts_DLBCL, paste0(outfile, 'mRNA_DLBCL_mix_3.txt'), row.names = FALSE, sep = '\t')
