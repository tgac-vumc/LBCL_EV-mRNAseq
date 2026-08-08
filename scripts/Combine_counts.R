#!/usr/bin/env Rscript
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# Combine_counts.R
#+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
#
# Combine counts into one count table and rename
# Author: Mischa Steketee (m.f.b.steketee@amsterdamumc.nl)
#
# Usage:
# Rscript Combine_counts.R -i<input_dir> -i2<renaning_table>   -o{output_file}
#
# TODO:
# 1) 
# History:
# 15-3-2024: Creation
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 0.1  Import Libraries
#-------------------------------------------------------------------------------
suppressMessages(library(optparse))
suppressMessages(library(dplyr))
suppressMessages(library(stringr))

#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 1.0  Parse commandline arguments
#-------------------------------------------------------------------------------
option_list = list(
    make_option(c("-i", "--input"), action = "store", default = NA, type = 'character', help = "Provide path to input dir"),
    make_option(c("-r", "--rename"), action = "store", default = NA, type = 'character', help = "Provide path to renaming file"),
    make_option(c("-o", "--output"), action = "store", default = NA, type = 'character', help = "Provide path to output file")
)

input_dir = (parse_args(OptionParser(option_list = option_list)))$input
renaming_file = (parse_args(OptionParser(option_list = option_list)))$rename
output_file = (parse_args(OptionParser(option_list = option_list)))$output

#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 1.1  Loop over files and combine counts of sample into one matrix
#-------------------------------------------------------------------------------
files = list.files(input_dir)
for (file in files){
    ## Only loop over .counts files
    if (endsWith(file, '.counts')){
        if(!exists('count_matrix')){
            count_matrix = read.table(paste0(input_dir,'/', file), sep = '\t', skip = 1, header = TRUE)
            colnames(count_matrix)[7] = file
        }
        else{
        temp_counts = read.table(paste0(input_dir,'/', file), sep = '\t', skip = 1, header = TRUE)
        ## Add new counts to count_matrix
        count_matrix = cbind(count_matrix, temp_counts[,7])
        colnames(count_matrix)[ncol(count_matrix)] = file
        }
        }
}
#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 1.2  Rename samples
#-------------------------------------------------------------------------------
## Load renaming file
naming_file = read.csv(renaming_file)
run = strsplit(input_dir, '/')[[1]][2]
if (run == 'run1' | run == 'run2'){
  ## Rename count matrix cols
  colnames(count_matrix)[7:ncol(count_matrix)] = sapply(strsplit(colnames(count_matrix)[7:ncol(count_matrix)],'_'), '[',1)
  colnames(count_matrix)[7:ncol(count_matrix)] = naming_file$Customer_ID[match(colnames(count_matrix)[7:ncol(count_matrix)], naming_file$GS_ID)]
}else if (run == 'run3'){
  ## Remove whitespace and \n (newline) in ids
  naming_file$GS_ID = gsub('[[:space:]]', '',naming_file$GS_ID)
  naming_file$Customer_ID = gsub('[[:space:]]', '', naming_file$Customer_ID)
  ## Rename count matrix cols
  colnames(count_matrix)[7:ncol(count_matrix)] = sapply(strsplit(colnames(count_matrix)[7:ncol(count_matrix)],'_'), '[',1)
  colnames(count_matrix)[7:ncol(count_matrix)] = naming_file$Customer_ID[match(colnames(count_matrix)[7:ncol(count_matrix)], naming_file$GS_ID)]
  }else if (run == 'run4'){
  ## Change naming of count matrix to match naming file
  colnames(count_matrix)[7:ncol(count_matrix)] = sapply(strsplit(colnames(count_matrix)[7:ncol(count_matrix)],'_'), '[',1)
  colnames(count_matrix)[7:ncol(count_matrix)] = gsub('-', '.', colnames(count_matrix)[7:ncol(count_matrix)])
  
}

#++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
# 2.0 Write data to output_file
#-------------------------------------------------------------------------------
## Write count matrix
write.table(count_matrix, output_file, row.names=F)
