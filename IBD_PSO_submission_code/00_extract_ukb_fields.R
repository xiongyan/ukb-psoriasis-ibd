# Stage 00: extract study fields from the original UK Biobank export.
extract_ukb <- function(raw_file, output_file = file.path(dirname(raw_file), "ukb_all_LJJ.txt")) {
  # Store participant IDs as row names. Column positions refer to the export after removal of its ID column.
  ukb <- as.data.frame(data.table::fread(raw_file))
  rownames(ukb) <- ukb[, 1]
  ukb <- ukb[, -1]
  columns <- c(
    26, 12198, 27, 96, 12144, 12147:12150, 80:83, 11063:11066,
    11067:11070, 754:757, 6980:7003, 12506, 17753:17757, 17798:17802, 941:944, 945:948,
    949:952, 953:956, 957:960, 961:964, 965:968, 969:972, 973:976, 977:980,
    981:984, 477, 7052:7079, 101:104, 97:100, 12155:12158, 12428:12467, 12419,
    18555, 18612, 18594, 18595, 22631:22632, 479, 23884:24126, 24334:24576,
    24127:24173, 24577:24623, 27903, 27904, 27905, 27906, 28019, 28020,
    8693:8828, 146:281, 9198:9333, 9334:9469, 22685:22706, 22777:22791, 22818:22839, 22794:22815,
    22731, 22663:22684, 22709:22730, 22733:22754, 22755:22776, 8669:8692, 122:145, 9174:9197,
    9150:9173, 8829:9020, 473:476, 24822, 24823, 24824
  )
  ukb_all <- ukb[, columns]
  write.table(ukb_all, output_file, row.names = TRUE, quote = FALSE, sep = "\t")
  invisible(output_file)
}
