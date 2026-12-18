
library(here)
library(tidyverse)

source(here("0_general_functions.R"))


# select enzyme from combined frame

select_response <- function(df, selected_response, selected_matrix) {
  filtered_df <- df %>%
    dplyr::select(sampleid, matrix, square, animal, period, diet, description, #sampling_time, # dont know why sampling time was there
                  response = !!sym(selected_response)) %>%
    filter(matrix == selected_matrix)
}

# plotting function

plot_pairwise <- function(filtered_df, output, selected_response, selected_matrix, save = F) { #, correction_filter
  cld <- output$cld
  P <- output$ano[which(rownames(output$ano) == "diet"), which(colnames(output$ano) == "Pr(>F)")]
  Print <- ifelse(P < 0.001, paste("< 0.001"), paste("=", round(P,3)))
  p <- ggplot(cld, aes(x = diet)) +
    geom_boxplot(data = filtered_df, aes(y = response), width = 0.2, position = position_nudge(x = -0.1), outliers = F) +
    geom_point(data = filtered_df, aes(y = response, shape = animal, color = period), 
               size = 2, position = position_nudge(x = -0.1), stroke = 2) +
    #geom_point(aes(y = emmean), size = 2, position = position_nudge(x = 0)) +
    #geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0, lwd = 1, position = position_nudge(x = 0)) +
    {if(P < 0.05)geom_text(aes(y = emmean, label = str_trim(.group)), size = 5, position = position_nudge(x = 0.2))}+
    labs(x = "diet", y = "enzyme activity (U/g)", title = paste(selected_response, selected_matrix)) + #, correction_filter
    annotate("label", label = paste("diet\n P", Print), x = 4.25, y = max(filtered_df$response), size = 5) +
    scale_color_manual(values = c("black", "grey20", "grey40", "grey60")) +
    scale_color_manual(values = c("yellow", "red", "blue", "green")) +
    scale_shape_manual(values = c(16,17,15,18,21,24,22,23))
  print(p)
}

# function combining everything for enzymes

combined_comparison_enzyme <- function(df, selected_response, selected_matrix, transformation = "none", 
                                type = c("h", "hh", "s"), model_style = "klein") { #, correction_filter
  filtered_df <- select_response(df, selected_response = selected_response, selected_matrix = selected_matrix) #, correction_filter
  
  out <- combined_comparison(df = filtered_df, transformation = transformation, type = type, model_style = model_style)
  
  plot_pairwise(filtered_df, out, selected_response, selected_matrix, save = save) #, correction_filter
  
  return(out)
}

combined_comparison_and_results <- function(df, selected_response, selected_matrix, transformation = "none",
                                            type = c("h", "hh", "s"), response_name, y_axis,
                                            save_name, save) {
  script_path <- rstudioapi::getSourceEditorContext()$path
  script_name <- basename(script_path)
  number <- str_extract(script_name, "[0-9]+")
  
  out <- combined_comparison_enzyme(df = df, selected_response = selected_response, selected_matrix=selected_matrix, 
                                       transformation = transformation, type = type)
  if (isTRUE(save)) {
    save_big(paste0(number, "_", save_name))
  }
  
  table <- create_results_table(input_df = df, comparison_object = out, response_name = response_name)
  
  create_results_plot(input_df = df, comparison_object = out, response_name = response_name, 
                      y_axis = y_axis)
  if (isTRUE(save)) {
    save_big(paste0(number, "_result_", save_name))
  }
  return(table)
}
