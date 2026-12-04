#!/bin/bash

Rscript code/03a_Mapping_final.R > output_mapping.txt &
Rscript code/03b_Mapping_final_populations.R > output_mapping_populations.txt &

Rscript code/04a_Mapping_final_pruned.R > output_mapping_pruned.txt &
Rscript code/04b_Mapping_final_pruned_populations.R > output_mapping_pruned_populations.txt &

Rscript code/06a_Mapping_combined.R > output_mapping_combined.txt &
Rscript code/06b_Mapping_combined_pruned.R > output_mapping_combined_pruned.txt


