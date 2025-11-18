#' DNA Sequence One-Hot Encoding
#'
#' Converts DNA sequences into one-hot encoded features
#'
#' @param dna_strings A character vector of DNA sequences
#' @return A data.frame with one-hot encoded nucleotide positions
#' @export
dna_encoding <- function(dna_strings){
  nn <- nchar(dna_strings[1])
  seq_m <- matrix(unlist(strsplit(dna_strings, "")), ncol = nn, byrow = TRUE)
  colnames(seq_m) <- paste0("nt_pos", 1:nn)
  seq_df <- as.data.frame(seq_m)
  seq_df[] <- lapply(seq_df, factor, levels = c("A", "T", "C", "G"))
  return(seq_df)
}

#' Multiple Sample m6A Prediction
#'
#' Predicts m6A probabilities and statuses for multiple samples
#'
#' @param ml_fit A trained machine learning model
#' @param feature_df Data.frame with input features
#' @param positive_threshold Decision threshold for positive class (default: 0.5)
#' @return Data.frame with original features plus predicted probabilities and statuses
#' @examples
#' model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
#' example_data <- read.csv(system.file("extdata", "m6A_input_example.csv", package = "m6APrediction"))
#' results <- prediction_multiple(model, example_data, positive_threshold = 0.5)
#' @export
#' @import randomForest
#' @importFrom stats predict
prediction_multiple <- function(ml_fit, feature_df, positive_threshold = 0.5){
  stopifnot(all(c("gc_content", "RNA_type", "RNA_region", "exon_length",
                  "distance_to_junction", "evolutionary_conservation", "DNA_5mer")
                %in% colnames(feature_df)))

  feature_df$RNA_type <- factor(feature_df$RNA_type,
                                levels = c("mRNA", "lincRNA", "lncRNA", "pseudogene"))
  feature_df$RNA_region <- factor(feature_df$RNA_region,
                                  levels = c("CDS", "intron", "3'UTR", "5'UTR"))
  dna_df <- dna_encoding(feature_df$DNA_5mer)
  input_df <- cbind(feature_df[, -which(colnames(feature_df) == "DNA_5mer")], dna_df)
  pred_prob <- predict(ml_fit, input_df, type = "prob")[, "Positive"]
  pred_status <- ifelse(pred_prob > positive_threshold, "Positive", "Negative")
  feature_df$predicted_m6A_prob <- round(pred_prob, 3)
  feature_df$predicted_m6A_status <- pred_status
  return(feature_df)
}
#' Single Sample m6A Prediction
#'
#' Predicts m6A probability and status for a single sample
#'
#' @param ml_fit A trained machine learning model
#' @param gc_content Numeric GC content value
#' @param RNA_type Character RNA type
#' @param RNA_region Character RNA region
#' @param exon_length Numeric exon length
#' @param distance_to_junction Numeric distance to junction
#' @param evolutionary_conservation Numeric conservation score
#' @param DNA_5mer Character DNA 5-mer sequence
#' @param positive_threshold Decision threshold for positive class (default: 0.5)
#' @return Named vector with predicted probability and status
#' @examples
#' model <- readRDS(system.file("extdata", "rf_fit.rds", package = "m6APrediction"))
#' prediction_single(model, gc_content = 0.6, RNA_type = "mRNA", RNA_region = "CDS",
#'                   exon_length = 12, distance_to_junction = 5,
#'                   evolutionary_conservation = 0.8, DNA_5mer = "GGACA")
#' @export
prediction_single <- function(ml_fit, gc_content, RNA_type, RNA_region, exon_length,
                              distance_to_junction, evolutionary_conservation, DNA_5mer,
                              positive_threshold = 0.5){
  input_df <- data.frame(gc_content = gc_content,
                         RNA_type = RNA_type,
                         RNA_region = RNA_region,
                         exon_length = exon_length,
                         distance_to_junction = distance_to_junction,
                         evolutionary_conservation = evolutionary_conservation,
                         DNA_5mer = DNA_5mer,
                         stringsAsFactors = FALSE)
  result_df <- prediction_multiple(ml_fit, input_df, positive_threshold)
  returned_vector <- c(predicted_m6A_prob = as.character(result_df$predicted_m6A_prob[1]),
                       predicted_m6A_status = as.character(result_df$predicted_m6A_status[1]))
  return(returned_vector)
}
