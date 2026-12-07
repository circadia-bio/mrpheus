# tests/testthat/helper-edfplus.R
#
# A writer for tiny synthetic EDF / EDF+ files, shared by the test files that need
# a real file on disk. No participant data.

.fld <- function(x, n) sprintf(paste0("%-", n, "s"), substr(as.character(x), 1, n))

# A minimal EDF+ file: one ordinary signal and one "EDF Annotations" signal.
# `tals` has one string per data record; "~" stands for the NUL that ends a TAL.
.write_edfplus <- function(path, tals, record_s = 30, ann_samples = 60, plus = TRUE) {
  nrec <- length(tals)
  ns   <- 2L
  hdr <- paste0(
    .fld("0", 8), .fld("X X X X", 80), .fld("Startdate 01-JAN-2026 X X X", 80),
    .fld("01.01.26", 8), .fld("00.00.00", 8), .fld(256 + ns * 256, 8),
    .fld(if (plus) "EDF+C" else "", 44), .fld(nrec, 8), .fld(record_s, 8), .fld(ns, 4)
  )
  sh <- paste0(
    .fld("EEG C3", 16), .fld(if (plus) "EDF Annotations" else "EEG C4", 16),
    .fld("", 80), .fld("", 80), .fld("uV", 8), .fld("", 8),
    .fld("-100", 8), .fld("-1", 8), .fld("100", 8), .fld("1", 8),
    .fld("-32768", 8), .fld("-32768", 8), .fld("32767", 8), .fld("32767", 8),
    .fld("", 80), .fld("", 80), .fld("4", 8), .fld(ann_samples, 8),
    .fld("", 32), .fld("", 32)
  )
  con <- file(path, "wb"); on.exit(close(con))
  writeBin(charToRaw(hdr), con); writeBin(charToRaw(sh), con)
  for (i in seq_len(nrec)) {
    writeBin(as.integer(c(0, 100, -100, 0)), con, size = 2, endian = "little")
    ann <- charToRaw(tals[[i]]); ann[ann == charToRaw("~")] <- as.raw(0)
    writeBin(c(ann, raw(ann_samples * 2 - length(ann))), con)
  }
  invisible(path)
}
