library(RAStools)

# Statistic per chromosome and frequency range
f_blocks <- get_blockf(
  base_dir = "/home/josefina/PycharmProjects/PythonProject/RAS_exploration",
  frequency_files_list = "data/proportion_out/frequency_files_list.txt",
  pop_def_file = "data/proportion_out/pop_def.txt",
  # How much A,B,T share rare alleles with R1, R2, R3, R4
  pop_left1 = "A,B,T",
  pop_right1 = "R1,R2,R3,R4",
  asc_outgroup = "OUTGROUP",
  # Each chromosome = one jackknife block
  jackknife = "CHR",
  # Select rare variants using their frequency in REF1
  is_ascertained = TRUE,
  asc_refpop = "REF1",
  asc_freq_table = "data/proportion_out/asc_freq_table.txt",
  refpop_max_miss = 0.75,
  refpop_remove_homo = TRUE,
  outgroup_max_hetero = 0
)

proportion_summary <- get_f_from_fblock(f_blocks, return_result = TRUE)
proportion_summary

write.csv(proportion_summary, "data/proportion_out/results_proportion_testing.csv",
          row.names = FALSE)
write.csv(f_blocks, "data/proportion_out/f_blocks.csv", row.names = FALSE)