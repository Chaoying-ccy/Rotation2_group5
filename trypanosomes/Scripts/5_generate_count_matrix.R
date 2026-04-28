input_dir <- "Results/htseq"
output_dir <- "Data/count_matrix"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

files <- c(
  "Fat1_output.txt",
  "Fat2_output.txt",
  "Fat3_output.txt",
  "In_vitro1_output.txt",
  "In_vitro2_output.txt",
  "In_vitro3_output.txt",
  "In_vitro4_output.txt",
  "In_vitro5_output.txt"
)

sample_names <- c(
  "Fat1", "Fat2", "Fat3",
  "In_vitro1", "In_vitro2", "In_vitro3", "In_vitro4", "In_vitro5"
)

first_file <- read.delim(
  file.path(input_dir, files[1]),
  header = FALSE,
  stringsAsFactors = FALSE
)

gene_ids <- first_file[, 1]

count_list <- lapply(files, function(f) {
  dat <- read.delim(
    file.path(input_dir, f),
    header = FALSE,
    stringsAsFactors = FALSE
  )
  dat[, 2]
})

count_matrix <- do.call(cbind, count_list)

rownames(count_matrix) <- gene_ids
colnames(count_matrix) <- sample_names

count_matrix <- count_matrix[!grepl("^__", rownames(count_matrix)), ]

write.csv(
  count_matrix,
  file = file.path(output_dir, "trypanosomes_count_matrix.csv"),
  row.names = TRUE
)

cat("Count matrix generated successfully.\n")
cat("Total number of genes:", nrow(count_matrix), "\n")
