rm(list = ls())

library(tidyverse)

source("0_general_functions.R")

# capture output

######################### randomizing the latin square design

latinsquare = matrix(data = c("diet1", "diet2", "diet3", "diet4", "diet1", "diet2", "diet3", "diet4",
                              "diet4", "diet1", "diet2", "diet3", "diet4", "diet1", "diet2", "diet3",
                              "diet3", "diet4", "diet1", "diet2", "diet3", "diet4", "diet1", "diet2", 
                              "diet2", "diet3", "diet4", "diet1", "diet2", "diet3", "diet4", "diet1"), 
                     nrow = 4, ncol = 8, byrow = T)
latinsquare

set.seed(2024006)
random_col_rep1 <- sample(ncol(latinsquare)/2)
random_col_rep2 <- sample(c(5:8))

random_row_rep1 <- sample(nrow(latinsquare))
random_row_rep2 <- sample(nrow(latinsquare)) # dummy since random_row_rep1 and 2 were identical
random_row_rep2 <- sample(nrow(latinsquare))

latinsquare_random_square1 <- latinsquare[random_row_rep1, random_col_rep1]
latinsquare_random_square1
latinsquare_random_square2 <- latinsquare[random_row_rep2, random_col_rep2]
latinsquare_random_square2

latinsquare_random <- cbind(latinsquare_random_square1, latinsquare_random_square2)
latinsquare_random

# capture output

#save_output()
