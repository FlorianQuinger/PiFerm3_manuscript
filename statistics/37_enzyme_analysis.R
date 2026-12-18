
set.seed(1112)
library(here)

source(here("30_enzyme_functions.R"))
source("E:/R/source/ggplot2_theme_bw.R")

# saveswitch
save = FALSE
#save = TRUE

# load data

meta <- readRDS("clean/meta1.RDS")
#meta <- meta %>% filter(!(period == "3" & (diet == "3" | diet == "4"))) #exclude bad ferment

enzymes <- readRDS("clean/36_enzymes_dm.RDS")

# combine

enz <- meta %>%
  inner_join(enzymes, by = "sampleid")


# for cara in faeces

cara_fa <- combined_comparison_and_results(enz[,], selected_response = "cara_dm", selected_matrix = "faeces", 
                                           transformation = "test", type = "h", response_name = "Carboxypeptidase A", 
                                           y_axis = "enzyme activity [U/g DM]", save_name= "cara_fa", save = save)


# for carb in faeces

carb_fa <- combined_comparison_and_results(enz, selected_response = "carb_dm", selected_matrix = "faeces", 
                                           transformation = "test", type = "hh", response_name = "Carboxypeptidase B", 
                                           y_axis = "enzyme activity [U/g DM]", save_name= "carb_fa", save = save)



# for try in faeces

try_fa <- combined_comparison_and_results(enz, selected_response = "try_dm", selected_matrix = "faeces", 
                                           transformation = "test", type = "hh", response_name = "Trypsin", 
                                           y_axis = "enzyme activity [U/g DM]", save_name= "try_fa", save = save)


# for chy in faeces

chy_fa <- combined_comparison_and_results(enz, selected_response = "chy_dm", selected_matrix = "faeces", 
                                          transformation = "test", type = "hh", response_name = "Chymotrypsin", 
                                          y_axis = "enzyme activity [U/g DM]", save_name= "chy_fa", save = save) # significant if excluding observation 301


# for amy in faeces

amy_fa <- combined_comparison_and_results(enz[,], selected_response = "amy_dm", selected_matrix = "faeces", 
                                          transformation = "test", type = "hh", response_name = "Amylase", 
                                          y_axis = "enzyme activity [U/g DM]", save_name= "amy_fa", save = save)


# for cara in ileal digesta

cara_il <- combined_comparison_and_results(enz, selected_response = "cara_dm", selected_matrix = "ileal digesta", 
                                           transformation = "test", type = "s", response_name = "Carboxypeptidase A", 
                                           y_axis = "enzyme activity [U/g DM]", save_name = "cara_il", save = save)

# for carb in ileal digesta

carb_il <- combined_comparison_and_results(enz, selected_response = "carb_dm", selected_matrix = "ileal digesta", 
                                           transformation = "none", type = "s", response_name = "Carboxypeptidase B", 
                                           y_axis = "enzyme activity [U/g DM]", save_name = "carb_il", save = save) # sig


# for try in ileal digesta

try_il <- combined_comparison_and_results(enz, selected_response = "try_dm", selected_matrix = "ileal digesta", 
                                           transformation = "gauss", type = "hh", response_name = "Trypsin", 
                                           y_axis = "enzyme activity [U/g DM]", save_name = "try_il", save = save)


# for chy in ileal digesta

chy_il <- combined_comparison_and_results(enz, selected_response = "chy_dm", selected_matrix = "ileal digesta", 
                                          transformation = "none", type = "s", response_name = "Chymotrypsin", 
                                          y_axis = "enzyme activity [U/g DM]", save_name = "chy_il", save = save)


# for amy in ileal digesta

amy_il <- combined_comparison_and_results(enz, selected_response = "amy_dm", selected_matrix = "ileal digesta", 
                                          transformation = "test", type = "hh", response_name = "Amylase",  
                                          y_axis = "enzyme activity [U/g DM]", save_name = "amy_il", save = save) #sig


# combine tables

table_il <- cbind(cara_il, carb_il[2], try_il[2], chy_il[2], amy_il[2])
table_fa <- cbind(cara_fa, carb_fa[2], try_fa[2], chy_fa[2], amy_fa[2])
print(table_il)
print(table_fa)
write_tsv(table_il, "tables/37_enzymes_ileum.txt")
write_tsv(table_fa, "tables/37_enzymes_faeces.txt")
save_results_table(table_il, title = "Ileal digesta", name = "37_enzymes_table_il")
save_results_table(table_fa, title = "Faeces", name = "37_enzymes_table_fa")

#save_output()