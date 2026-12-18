library(here)

source(here("40_nutrition_functions.R"))
source("E:/R/source/ggplot2_theme.R")

# load data

performance <- read_in_nutrition(here("data/nutrition_performance.txt")) 

pcd_post <- read_in_nutrition(here("data/nutrition_pcd_post.txt"))

pcd_g_post <- read_in_nutrition(here("data/nutrition_pcd_g_post.txt"))

ttd_post <- read_in_nutrition(here("data/nutrition_ttd_post.txt")) 

ttd_g_post <- read_in_nutrition(here("data/nutrition_ttd_g_post.txt"))

hindgut <- read_in_nutrition(here("data/nutrition_hindgut.txt")) 

hindgut_g_post <- read_in_nutrition(here("data/nutrition_hindgut_g_post.txt"))

# retention / excretion

retention_post <- read_in_nutrition("data/retention_post.txt")

excretion_post <- read_in_nutrition("data/excreted_post.txt")

# saveswitch

save = FALSE
# save = TRUE


# precaecal digestibility post fermentation

pcd_post_dm <- combined_comparison_and_results(pcd_post, selected_response = "dm", 
                                                  transformation = "test", type = "s", response_name = "DM",
                                                  y_axis = "digestibility [%]", save_name = "pcd_post_dm", save = save)

pcd_post_starch <- combined_comparison_and_results(pcd_post, selected_response = "total_starch", 
                                                  transformation = "none", type = "s", response_name = "starch",
                                                  y_axis = "digestibility [%]", save_name = "pcd_post_starch", save = save)

pcd_post_tdf <- combined_comparison_and_results(pcd_post, selected_response = "tdf",
                                           transformation = "test", type = "s", response_name = "TDF",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_tdf", save = save)

pcd_post_cp <- combined_comparison_and_results(pcd_post, selected_response = "cp", 
                                              transformation = "test", type = "hh", response_name = "CP",
                                              y_axis = "digestibility [%]", save_name = "pcd_post_cp", save = save)

pcd_post_n <- combined_comparison_and_results(pcd_post, selected_response = "n", 
                                             transformation = "test", type = "hh", response_name = "N",
                                             y_axis = "digestibility [%]", save_name = "pcd_post_n", save = save)

pcd_post_insp6 <- combined_comparison_and_results(pcd_post, selected_response = "insp6", 
                                                 transformation = "none", type = "s", response_name = "InsP6",
                                                 y_axis = "digestibility [%]", save_name = "pcd_post_insp6", save = save)

pcd_post_insp6_p <- combined_comparison_and_results(pcd_post, selected_response = "insp6_p", 
                                                 transformation = "none", type = "s", response_name = "InsP6-P",
                                                 y_axis = "digestibility [%]", save_name = "pcd_post_insp6_p", save = save)

pcd_post_p <- combined_comparison_and_results(pcd_post, selected_response = "p", 
                                             transformation = "test", type = "hh", response_name = "P",
                                             y_axis = "digestibility [%]", save_name = "pcd_post_p", save = save)

pcd_post_ca <- combined_comparison_and_results(pcd_post, selected_response = "ca", 
                                              transformation = "none", type = "s", response_name = "Ca",
                                              y_axis = "digestibility [%]", save_name = "pcd_post_ca", save = save)

pcd_post_ge <- combined_comparison_and_results(pcd_post, selected_response = "ge", 
                                              transformation = "test", type = "hh", response_name = "GE",
                                              y_axis = "digestibility [%]", save_name = "pcd_post_ge", save = save)

pcd_post_arg <- combined_comparison_and_results(pcd_post, selected_response = "arg",
                                           transformation = "none", type = "s", response_name = "Arg",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_arg", save = save)

pcd_post_his <- combined_comparison_and_results(pcd_post, selected_response = "his",
                                           transformation = "test", type = "s", response_name = "His",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_his", save = save)

pcd_post_ile <- combined_comparison_and_results(pcd_post, selected_response = "ile",
                                           transformation = "none", type = "s", response_name = "Ile",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_ile", save = save)

pcd_post_leu <- combined_comparison_and_results(pcd_post, selected_response = "leu",
                                           transformation = "none", type = "s", response_name = "Leu",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_leu", save = save)

pcd_post_lys <- combined_comparison_and_results(pcd_post, selected_response = "lys",
                                           transformation = "test", type = "s", response_name = "Lys",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_lys", save = save)

pcd_post_met <- combined_comparison_and_results(pcd_post, selected_response = "met",
                                           transformation = "gauss", type = "hh", response_name = "Met",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_met", save = save)

pcd_post_phe <- combined_comparison_and_results(pcd_post, selected_response = "phe",
                                           transformation = "none", type = "s", response_name = "Phe",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_phe", save = save)

pcd_post_thr <- combined_comparison_and_results(pcd_post, selected_response = "thr",
                                           transformation = "test", type = "s", response_name = "Thr",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_thr", save = save)

pcd_post_val <- combined_comparison_and_results(pcd_post, selected_response = "val",
                                           transformation = "test", type = "s", response_name = "Val",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_val", save = save)

pcd_post_ala <- combined_comparison_and_results(pcd_post, selected_response = "ala",
                                           transformation = "test", type = "s", response_name = "Ala",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_ala", save = save)

pcd_post_asp <- combined_comparison_and_results(pcd_post, selected_response = "asp",
                                           transformation = "test", type = "s", response_name = "Asp",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_asp", save = save)

pcd_post_cys <- combined_comparison_and_results(pcd_post, selected_response = "cys",
                                           transformation = "test", type = "s", response_name = "Cys",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_cys", save = save)

pcd_post_glu <- combined_comparison_and_results(pcd_post, selected_response = "glu",
                                           transformation = "test", type = "s", response_name = "Glu",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_glu", save = save)

pcd_post_gly <- combined_comparison_and_results(pcd_post, selected_response = "gly",
                                           transformation = "test", type = "s", response_name = "Gly",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_gly", save = save)

pcd_post_pro <- combined_comparison_and_results(pcd_post, selected_response = "pro",
                                           transformation = "gauss", type = "s", response_name = "Pro",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_pro", save = save)

pcd_post_ser <- combined_comparison_and_results(pcd_post, selected_response = "ser",
                                           transformation = "test", type = "s", response_name = "Ser",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_ser", save = save)

pcd_post_tyr <- combined_comparison_and_results(pcd_post, selected_response = "tyr",
                                           transformation = "tukey", type = "s", response_name = "Tyr",
                                           y_axis = "digestibility [%]", save_name = "pcd_post_tyr", save = save)


# precaecal digestibility g/kg post fermentation


pcd_g_post_dm <- combined_comparison_and_results(pcd_g_post, selected_response = "dm", 
                                                transformation = "test", type = "s", response_name = "DM",
                                                y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_dm", save = save)

pcd_g_post_starch <- combined_comparison_and_results(pcd_g_post, selected_response = "total_starch", 
                                                    transformation = "none", type = "s", response_name = "starch",
                                                    y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_starch", save = save)

pcd_g_post_tdf <- combined_comparison_and_results(pcd_g_post, selected_response = "tdf",
                                           transformation = "test", type = "s", response_name = "TDF",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_tdf", save = save)

pcd_g_post_cp <- combined_comparison_and_results(pcd_g_post, selected_response = "cp", 
                                                transformation = "none", type = "hh", response_name = "CP",
                                                y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_cp", save = save)

pcd_g_post_n <- combined_comparison_and_results(pcd_g_post, selected_response = "n", 
                                               transformation = "test", type = "hh", response_name = "N",
                                               y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_n", save = save)

pcd_g_post_insp6 <- combined_comparison_and_results(pcd_g_post, selected_response = "insp6", 
                                                   transformation = "test", type = "s", response_name = "InsP6",
                                                   y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_insp6", save = save)

pcd_g_post_insp6_p <- combined_comparison_and_results(pcd_g_post, selected_response = "insp6_p", 
                                                     transformation = "test", type = "s", response_name = "InsP6-P",
                                                     y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_insp6_p", save = save)

pcd_g_post_p <- combined_comparison_and_results(pcd_g_post, selected_response = "p", 
                                               transformation = "test", type = "s", response_name = "P",
                                               y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_p", save = save)

pcd_g_post_ca <- combined_comparison_and_results(pcd_g_post, selected_response = "ca", 
                                                transformation = "none", type = "s", response_name = "Ca",
                                                y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_ca", save = save)

pcd_g_post_ge <- combined_comparison_and_results(pcd_g_post, selected_response = "ge", 
                                                transformation = "test", type = "hh", response_name = "GE",
                                                y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_ge", save = save)

pcd_g_post_arg <- combined_comparison_and_results(pcd_g_post, selected_response = "arg",
                                           transformation = "none", type = "s", response_name = "Arg",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_arg", save = save)

pcd_g_post_his <- combined_comparison_and_results(pcd_g_post, selected_response = "his",
                                           transformation = "test", type = "s", response_name = "His",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_his", save = save)

pcd_g_post_ile <- combined_comparison_and_results(pcd_g_post, selected_response = "ile",
                                           transformation = "none", type = "s", response_name = "Ile",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_ile", save = save)

pcd_g_post_leu <- combined_comparison_and_results(pcd_g_post, selected_response = "leu",
                                           transformation = "test", type = "s", response_name = "Leu",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_leu", save = save)

pcd_g_post_lys <- combined_comparison_and_results(pcd_g_post, selected_response = "lys",
                                           transformation = "none", type = "s", response_name = "Lys",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_lys", save = save)

pcd_g_post_met <- combined_comparison_and_results(pcd_g_post, selected_response = "met",
                                           transformation = "test", type = "s", response_name = "Met",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_met", save = save)

pcd_g_post_phe <- combined_comparison_and_results(pcd_g_post, selected_response = "phe",
                                           transformation = "none", type = "s", response_name = "Phe",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_phe", save = save)

pcd_g_post_thr <- combined_comparison_and_results(pcd_g_post, selected_response = "thr",
                                           transformation = "none", type = "s", response_name = "Thr",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_thr", save = save)

pcd_g_post_val <- combined_comparison_and_results(pcd_g_post, selected_response = "val",
                                           transformation = "none", type = "s", response_name = "Val",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_val", save = save)

pcd_g_post_ala <- combined_comparison_and_results(pcd_g_post, selected_response = "ala",
                                           transformation = "test", type = "s", response_name = "Ala",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_ala", save = save)

pcd_g_post_asp <- combined_comparison_and_results(pcd_g_post, selected_response = "asp",
                                           transformation = "none", type = "s", response_name = "Asp",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_asp", save = save)

pcd_g_post_cys <- combined_comparison_and_results(pcd_g_post, selected_response = "cys",
                                           transformation = "none", type = "s", response_name = "Cys",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_cys", save = save)

pcd_g_post_glu <- combined_comparison_and_results(pcd_g_post, selected_response = "glu",
                                           transformation = "none", type = "s", response_name = "Glu",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_glu", save = save)

pcd_g_post_gly <- combined_comparison_and_results(pcd_g_post, selected_response = "gly",
                                           transformation = "none", type = "s", response_name = "Gly",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_gly", save = save)

pcd_g_post_pro <- combined_comparison_and_results(pcd_g_post, selected_response = "pro",
                                           transformation = "gauss", type = "s", response_name = "Pro",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_pro", save = save)

pcd_g_post_ser <- combined_comparison_and_results(pcd_g_post, selected_response = "ser",
                                           transformation = "test", type = "s", response_name = "Ser",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_ser", save = save)

pcd_g_post_tyr <- combined_comparison_and_results(pcd_g_post, selected_response = "tyr",
                                           transformation = "test", type = "s", response_name = "Tyr",
                                           y_axis = "digested [g/kg DM]", save_name = "pcd_g_post_tyr", save = save)


# total tract digestibility post fermentation

ttd_post_dm <- combined_comparison_and_results(ttd_post, selected_response = "dm", 
                                              transformation = "test", type = "s", response_name = "DM",
                                              y_axis = "digestibility [%]", save_name = "ttd_post_dm", save = save)

ttd_post_starch <- combined_comparison_and_results(ttd_post, selected_response = "total_starch", 
                                               transformation = "test", type = "s", response_name = "starch",
                                               y_axis = "digestibility [%]", save_name = "ttd_post_starch", save = save)

ttd_post_tdf <- combined_comparison_and_results(ttd_post, selected_response = "tdf",
                                           transformation = "test", type = "s", response_name = "TDF",
                                           y_axis = "digestibility [%]", save_name = "ttd_post_tdf", save = save)

ttd_post_cp <- combined_comparison_and_results(ttd_post, selected_response = "cp", 
                                              transformation = "test", type = "hh", response_name = "CP",
                                              y_axis = "digestibility [%]", save_name = "ttd_post_cp", save = save)

ttd_post_n <- combined_comparison_and_results(ttd_post, selected_response = "n", 
                                             transformation = "test", type = "hh", response_name = "N",
                                             y_axis = "digestibility [%]", save_name = "ttd_post_n", save = save)

ttd_post_insp6 <- combined_comparison_and_results(ttd_post, selected_response = "insp6", 
                                                 transformation = "test", type = "s", response_name = "InsP6",
                                                 y_axis = "digestibility [%]", save_name = "ttd_post_insp6", save = save)

ttd_post_insp6_p <- combined_comparison_and_results(ttd_post, selected_response = "insp6_p", 
                                                   transformation = "test", type = "s", response_name = "InsP6-P",
                                                   y_axis = "digestibility [%]", save_name = "ttd_post_insp6_p", save = save)

ttd_post_p <- combined_comparison_and_results(ttd_post, selected_response = "p", 
                                             transformation = "test", type = "s", response_name = "P",
                                             y_axis = "digestibility [%]", save_name = "ttd_post_p", save = save)

ttd_post_ca <- combined_comparison_and_results(ttd_post, selected_response = "ca", 
                                              transformation = "none", type = "s", response_name = "Ca",
                                              y_axis = "digestibility [%]", save_name = "ttd_post_ca", save = save)

ttd_post_k <- combined_comparison_and_results(ttd_post, selected_response = "k", 
                                             transformation = "none", type = "s", response_name = "K",
                                             y_axis = "digestibility [%]", save_name = "ttd_post_k", save = save)

ttd_post_ge <- combined_comparison_and_results(ttd_post, selected_response = "ge", 
                                              transformation = "test", type = "s", response_name = "GE",
                                              y_axis = "digestibility [%]", save_name = "ttd_post_ge", save = save)


# total tract digestibility in g/kg post fermentation

ttd_g_post_dm <- combined_comparison_and_results(ttd_g_post, selected_response = "dm", 
                                               transformation = "test", type = "s", response_name = "DM",
                                               y_axis = "digested [g/kg DM]", save_name = "ttd_g_post_dm", save = save)

ttd_g_post_starch <- combined_comparison_and_results(ttd_g_post, selected_response = "total_starch", 
                                                 transformation = "test", type = "s", response_name = "starch",
                                                 y_axis = "digested [g/kg DM]", save_name = "ttd_g_post_starch", save = save)

ttd_g_post_tdf <- combined_comparison_and_results(ttd_g_post, selected_response = "tdf",
                                           transformation = "test", type = "s", response_name = "TDF",
                                           y_axis = "digested [g/kg DM]", save_name = "ttd_g_post_tdf", save = save)

ttd_g_post_cp <- combined_comparison_and_results(ttd_g_post, selected_response = "cp", 
                                               transformation = "none", type = "hh", response_name = "CP",
                                               y_axis = "digested [g/kg DM]", save_name = "ttd_g_post_cp", save = save)

ttd_g_post_n <- combined_comparison_and_results(ttd_g_post, selected_response = "n", 
                                              transformation = "none", type = "hh", response_name = "N",
                                              y_axis = "digested [g/kg DM]", save_name = "ttd_g_post_n", save = save)

ttd_g_post_insp6 <- combined_comparison_and_results(ttd_g_post, selected_response = "insp6", 
                                                  transformation = "test", type = "s", response_name = "InsP6",
                                                  y_axis = "digested [g/kg DM]", save_name = "ttd_g_post_insp6", save = save)

ttd_g_post_insp6_p <- combined_comparison_and_results(ttd_g_post, selected_response = "insp6_p", 
                                                    transformation = "test", type = "s", response_name = "InsP6-P",
                                                    y_axis = "digested [g/kg DM]", save_name = "ttd_g_post_insp6_p", save = save)

ttd_g_post_p <- combined_comparison_and_results(ttd_g_post, selected_response = "p", 
                                              transformation = "test", type = "s", response_name = "P",
                                              y_axis = "digested [g/kg DM]", save_name = "ttd_g_post_p", save = save)

ttd_g_post_ca <- combined_comparison_and_results(ttd_g_post, selected_response = "ca", 
                                               transformation = "none", type = "s", response_name = "Ca",
                                               y_axis = "digested [g/kg DM]", save_name = "ttd_g_post_ca", save = save)

ttd_g_post_k <- combined_comparison_and_results(ttd_g_post, selected_response = "k", 
                                              transformation = "test", type = "s", response_name = "K",
                                              y_axis = "digested [g/kg DM]", save_name = "ttd_g_post_k", save = save)

ttd_g_post_ge <- combined_comparison_and_results(ttd_g_post, selected_response = "ge", 
                                               transformation = "test", type = "s", response_name = "GE",
                                               y_axis = "digested [g/kg DM]", save_name = "ttd_g_post_ge", save = save)

# hindgut

hindgut_dm <- combined_comparison_and_results(hindgut, selected_response = "dm", 
                                              transformation = "none", type = "s", response_name = "DM",
                                              y_axis = "disappearance [%]", save_name = "hindgut_dm", save = save)

hindgut_starch <- combined_comparison_and_results(hindgut, selected_response = "total_starch", 
                                              transformation = "none", type = "s", response_name = "starch",
                                              y_axis = "disappearance [%]", save_name = "hindgut_starch", save = save)

hindgut_tdf <- combined_comparison_and_results(hindgut, selected_response = "tdf",
                                               transformation = "test", type = "s", response_name = "TDF",
                                               y_axis = "disappearance [%]", save_name = "hindgut_tdf", save = save)

hindgut_cp <- combined_comparison_and_results(hindgut, selected_response = "cp", 
                                              transformation = "none", type = "s", response_name = "CP",
                                              y_axis = "disappearance [%]", save_name = "hindgut_cp", save = save)

hindgut_n <- combined_comparison_and_results(hindgut, selected_response = "n", 
                                             transformation = "none", type = "s", response_name = "N",
                                             y_axis = "disappearance [%]", save_name = "hindgut_n", save = save)

hindgut_insp6 <- combined_comparison_and_results(hindgut, selected_response = "insp6", 
                                                 transformation = "test", type = "s", response_name = "InsP6",
                                                 y_axis = "disappearance [%]", save_name = "hindgut_insp6", save = save)

hindgut_insp6_p <- combined_comparison_and_results(hindgut, selected_response = "insp6_p", 
                                                 transformation = "test", type = "s", response_name = "InsP6-P",
                                                 y_axis = "disappearance [%]", save_name = "hindgut_insp6_p", save = save)

hindgut_p <- combined_comparison_and_results(hindgut, selected_response = "p", 
                                             transformation = "test", type = "s", response_name = "P",
                                             y_axis = "disappearance [%]", save_name = "hindgut_p", save = save)

hindgut_ca <- combined_comparison_and_results(hindgut, selected_response = "ca", 
                                              transformation = "none", type = "s", response_name = "Ca",
                                              y_axis = "disappearance [%]", save_name = "hindgut_ca", save = save)

hindgut_ge <- combined_comparison_and_results(hindgut, selected_response = "ge", 
                                              transformation = "test", type = "s", response_name = "GE",
                                              y_axis = "disappearance [%]", save_name = "hindgut_ge", save = save)


# hindgut g/kg DM post fermentation

hindgut_g_post_dm <- combined_comparison_and_results(hindgut_g_post, selected_response = "dm", 
                                                    transformation = "test", type = "s", response_name = "DM",
                                                    y_axis = "disappearance [g/kg DM]", save_name = "hindgut_g_post_dm", save = save)

hindgut_g_post_starch <- combined_comparison_and_results(hindgut_g_post, selected_response = "total_starch", 
                                                        transformation = "test", type = "s", response_name = "starch",
                                                        y_axis = "disappearance [g/kg DM]", save_name = "hindgut_g_post_starch", save = save)

hindgut_g_post_tdf <- combined_comparison_and_results(hindgut_g_post, selected_response = "tdf",
                                                 transformation = "test", type = "s", response_name = "TDF",
                                                 y_axis = "disappearance [g/kg DM]", save_name = "hindgut_g_post_tdf", save = save)

hindgut_g_post_cp <- combined_comparison_and_results(hindgut_g_post, selected_response = "cp", 
                                                    transformation = "none", type = "s", response_name = "CP",
                                                    y_axis = "disappearance [g/kg DM]", save_name = "hindgut_g_post_cp", save = save)

hindgut_g_post_n <- combined_comparison_and_results(hindgut_g_post, selected_response = "n", 
                                                   transformation = "none", type = "s", response_name = "N",
                                                   y_axis = "disappearance [g/kg DM]", save_name = "hindgut_g_post_n", save = save)

hindgut_g_post_insp6 <- combined_comparison_and_results(hindgut_g_post, selected_response = "insp6", 
                                                       transformation = "none", type = "s", response_name = "InsP6",
                                                       y_axis = "disappearance [g/kg DM]", save_name = "hindgut_g_post_insp6", save = save)

hindgut_g_post_insp6_p <- combined_comparison_and_results(hindgut_g_post, selected_response = "insp6_p", 
                                                         transformation = "none", type = "s", response_name = "InsP6-P",
                                                         y_axis = "disappearance [g/kg DM]", save_name = "hindgut_g_post_insp6_p", save = save)

hindgut_g_post_p <- combined_comparison_and_results(hindgut_g_post, selected_response = "p", 
                                                   transformation = "test", type = "s", response_name = "P",
                                                   y_axis = "disappearance [g/kg DM]", save_name = "hindgut_g_post_p", save = save)

hindgut_g_post_ca <- combined_comparison_and_results(hindgut_g_post, selected_response = "ca", 
                                                    transformation = "test", type = "s", response_name = "Ca",
                                                    y_axis = "disappearance [g/kg DM]", save_name = "hindgut_g_post_ca", save = save)

hindgut_g_post_ge <- combined_comparison_and_results(hindgut_g_post, selected_response = "ge", 
                                                    transformation = "none", type = "s", response_name = "GE",
                                                    y_axis = "disappearance [MJ/kg DM]", save_name = "hindgut_g_post_ge", save = save)



# retention post

retention_post_p_g_d <- combined_comparison_and_results(retention_post, selected_response = "p_g_d", 
                                                       transformation = "test", type = "s", response_name = "P g/d",
                                                       y_axis = "retention_post [g/d]", save_name = "retention_post_p_g_d", save = save)

retention_post_p <- combined_comparison_and_results(retention_post, selected_response = "p_%", 
                                                   transformation = "test", type = "s", response_name = "P",
                                                   y_axis = "retention_post [%]", save_name = "retention_post_p", save = save)

retention_post_p_g_kg <- combined_comparison_and_results(retention_post, selected_response = "p_g_kg", 
                                                        transformation = "test", type = "s", response_name = "P g/kg",
                                                        y_axis = "retention_post [g/kg DM]", save_name = "retention_post_p_g_kg", save = save)

retention_post_ca_g_d <- combined_comparison_and_results(retention_post, selected_response = "ca_g_d", 
                                                        transformation = "test", type = "s", response_name = "Ca g/d",
                                                        y_axis = "retention_post [g/d]", save_name = "retention_post_ca_g_d", save = save)

retention_post_ca <- combined_comparison_and_results(retention_post, selected_response = "ca_%", 
                                                    transformation = "test", type = "s", response_name = "Ca",
                                                    y_axis = "retention_post [%]", save_name = "retention_post_ca", save = save)

retention_post_ca_g_kg <- combined_comparison_and_results(retention_post, selected_response = "ca_g_kg", 
                                                         transformation = "test", type = "s", response_name = "Ca g/kg",
                                                         y_axis = "retention_post [g/kg DM]", save_name = "retention_post_ca_g_kg", save = save)

retention_post_n_g_d <- combined_comparison_and_results(retention_post, selected_response = "n_g_d", 
                                                       transformation = "test", type = "s", response_name = "N g/d",
                                                       y_axis = "retention_post [g/d]", save_name = "retention_post_n_g_d", save = save)

retention_post_n_percent <- combined_comparison_and_results(retention_post, selected_response = "n_%", 
                                                           transformation = "test", type = "s", response_name = "N %",
                                                           y_axis = "retention_post [%]", save_name = "retention_post_n_percent", save = save)

retention_post_n_g_kg <- combined_comparison_and_results(retention_post, selected_response = "n_g_kg", 
                                                        transformation = "test", type = "s", response_name = "N g/kg",
                                                        y_axis = "retention_post [g/kg DM]", save_name = "retention_post_n_g_kg", save = save)


# excretion post

excretion_post_p_mg_d <- combined_comparison_and_results(excretion_post, selected_response = "p_mg_d", 
                                                        transformation = "test", type = "none", response_name = "P mg/d",
                                                        y_axis = "excretion_post [mg/d]", save_name = "excretion_post_p_mg_d", save = save)

excretion_post_p_mg_kg_bw_d <- combined_comparison_and_results(excretion_post, selected_response = "p_mg_kg_bw_d", 
                                                              transformation = "test", type = "none", response_name = "P mg/kg BW/d",
                                                              y_axis = "excretion_post [mg/kg BW/d]", save_name = "excretion_post_p_mg_kg_bw_d", save = save)

excretion_post_ca_mg_d <- combined_comparison_and_results(excretion_post, selected_response = "ca_mg_d", 
                                                         transformation = "test", type = "none", response_name = "Ca mg/d",
                                                         y_axis = "excretion_post [mg/d]", save_name = "excretion_post_ca_mg_d", save = save)

excretion_post_ca_mg_kg_bw_d <- combined_comparison_and_results(excretion_post, selected_response = "ca_mg_kg_bw_d", 
                                                               transformation = "test", type = "none", response_name = "Ca mg/kg BW/d",
                                                               y_axis = "excretion_post [mg/kg BW/d]", save_name = "excretion_post_ca_mg_kg_bw_d", save = save)

excretion_post_n_g_d <- combined_comparison_and_results(excretion_post, selected_response = "n_g_d", 
                                                       transformation = "test", type = "none", response_name = "N g/d",
                                                       y_axis = "excretion_post [g/d]", save_name = "excretion_post_n_g_d", save = save)

excretion_post_urea_g_d <- combined_comparison_and_results(excretion_post, selected_response = "urea_g_d", 
                                                          transformation = "test", type = "none", response_name = "Urea g/d",
                                                          y_axis = "excretion_post [g/d]", save_name = "excretion_post_urea_g_d", save = save)

excretion_post_urea_n_g_d <- combined_comparison_and_results(excretion_post, selected_response = "urea_n_g_d", 
                                                            transformation = "test", type = "none", response_name = "Urea-N g/d",
                                                            y_axis = "excretion_post [g/d]", save_name = "excretion_post_urea_n_g_d", save = save)

excretion_post_urea_of_total_n <- combined_comparison_and_results(excretion_post, selected_response = "urea_of_total_n", 
                                                                 transformation = "test", type = "none", response_name = "Urea % of total N",
                                                                 y_axis = "excretion_post [%]", save_name = "excretion_post_urea_of_total_n", save = save)

excretion_post_myo_inositol_mg_d <- combined_comparison_and_results(excretion_post, selected_response = "myo_inositol_mg_d", 
                                                                   transformation = "test", type = "none", response_name = "myo-Inositol mg/d",
                                                                   y_axis = "excretion_post [mg/d]", save_name = "excretion_post_myo_inositol_mg_d", save = save)

excretion_post_myo_inositol_mg_kg_bw_d <- combined_comparison_and_results(excretion_post, selected_response = "myo_inositol_mg_kg_bw_d", 
                                                                         transformation = "test", type = "none", response_name = "myo-Inositol mg/kg BW/d",
                                                                         y_axis = "excretion_post [mg/kg BW/d]", save_name = "excretion_post_myo_inositol_mg_kg_bw_d", save = save)


# combine tables

pcd_post_table <- cbind(pcd_post_dm, pcd_post_starch[2], pcd_post_tdf[2], pcd_post_cp[2], pcd_post_n[2], pcd_post_insp6[2], 
                       pcd_post_insp6_p[2], pcd_post_p[2], pcd_post_ca[2], pcd_post_ge[2],
                       pcd_post_arg[2], pcd_post_his[2], pcd_post_ile[2], pcd_post_leu[2], pcd_post_lys[2], 
                       pcd_post_met[2], pcd_post_phe[2], pcd_post_thr[2], pcd_post_val[2],
                       pcd_post_ala[2], pcd_post_asp[2], pcd_post_cys[2], pcd_post_glu[2], 
                       pcd_post_gly[2], pcd_post_pro[2], pcd_post_ser[2], pcd_post_tyr[2])
write_tsv(pcd_post_table, "tables/41_pcd_post.txt")
save_results_table(pcd_post_table, title = "pcd digestibility post fermentation", name = "41_table_pcd_post")

pcd_g_post_table <- cbind(pcd_g_post_dm, pcd_g_post_starch[2], pcd_g_post_tdf[2], pcd_g_post_cp[2], pcd_g_post_n[2], pcd_g_post_insp6[2], 
                        pcd_g_post_insp6_p[2], pcd_g_post_p[2], pcd_g_post_ca[2], pcd_g_post_ge[2],
                        pcd_g_post_arg[2], pcd_g_post_his[2], pcd_g_post_ile[2], pcd_g_post_leu[2], pcd_g_post_lys[2], 
                        pcd_g_post_met[2], pcd_g_post_phe[2], pcd_g_post_thr[2], pcd_g_post_val[2],
                        pcd_g_post_ala[2], pcd_g_post_asp[2], pcd_g_post_cys[2], pcd_g_post_glu[2], 
                        pcd_g_post_gly[2], pcd_g_post_pro[2], pcd_g_post_ser[2], pcd_g_post_tyr[2])
write_tsv(pcd_g_post_table, "tables/41_pcd_g_post.txt")
save_results_table(pcd_g_post_table, title = "pcd digestibility post fermentation", name = "41_table_pcd_g_post")

ttd_post_table <- cbind(ttd_post_dm, ttd_post_starch[2], ttd_post_tdf[2], ttd_post_cp[2], ttd_post_n[2], ttd_post_insp6[2], 
                        ttd_post_insp6_p[2], ttd_post_p[2], ttd_post_ca[2], ttd_post_k[2], ttd_post_ge[2])
write_tsv(ttd_post_table, "tables/41_ttd_post.txt")
save_results_table(ttd_post_table, title = "TTD digestibility post fermentation", name = "41_table_ttd_post")


ttd_g_post_table <- cbind(ttd_g_post_dm, ttd_g_post_starch[2], ttd_g_post_tdf[2], ttd_g_post_cp[2], ttd_g_post_n[2], ttd_g_post_insp6[2], 
                        ttd_g_post_insp6_p[2], ttd_g_post_p[2], ttd_g_post_ca[2], ttd_g_post_k[2], ttd_g_post_ge[2])
write_tsv(ttd_g_post_table, "tables/41_ttd_g_post.txt")
save_results_table(ttd_g_post_table, title = "TTD digestibility post fermentation", name = "41_table_ttd_g_post")

hindgut_table <- cbind(hindgut_dm, hindgut_starch[2], hindgut_tdf[2], hindgut_cp[2], hindgut_n[2], hindgut_insp6[2], 
                       hindgut_insp6_p[2], hindgut_p[2], hindgut_ca[2], hindgut_ge[2])
write_tsv(hindgut_table, "tables/41_hindgut.txt")
save_results_table(hindgut_table, title = "Hindgut disappearance", name = "41_table_hindgut")


hindgut_g_post_table <- cbind(hindgut_g_post_dm, hindgut_g_post_starch[2], hindgut_g_post_tdf[2], hindgut_g_post_cp[2], hindgut_g_post_n[2],
                              hindgut_g_post_insp6[2], hindgut_g_post_insp6_p[2], hindgut_g_post_p[2],
                              hindgut_g_post_ca[2], hindgut_g_post_ge[2])
write_tsv(hindgut_g_post_table, "tables/41_hindgut_g_post.txt")
save_results_table(hindgut_g_post_table, title = "Hindgut disappearance post fermentation", name = "41_table_hindgut_g_post")


retention_post_table <- cbind(retention_post_p_g_d, retention_post_p[2], retention_post_p_g_kg[2], 
                             retention_post_ca_g_d[2], retention_post_ca[2], retention_post_ca_g_kg[2],
                             retention_post_n_g_d[2], retention_post_n_percent[2], retention_post_n_g_kg[2])
write_tsv(retention_post_table, "tables/41_retention_post.txt")
save_results_table(retention_post_table, title = "Retention post fermentation", 
                   name = "41_table_retention_post")

excretion_post_table <- cbind(excretion_post_p_mg_d, excretion_post_p_mg_kg_bw_d[2], excretion_post_ca_mg_d[2], excretion_post_ca_mg_kg_bw_d[2], excretion_post_n_g_d[2], excretion_post_urea_g_d[2], excretion_post_urea_n_g_d[2], excretion_post_urea_of_total_n[2], excretion_post_myo_inositol_mg_d[2], excretion_post_myo_inositol_mg_kg_bw_d[2])
write_tsv(excretion_post_table, "tables/41_excretion_post.txt")
save_results_table(excretion_post_table, title = "Excretion post fermentation", 
                   name = "41_table_excretion_post")