# tests/testthat/test-read_annotations.R
#
# read_annotations(): NSRR XML and EDF+ annotations to a tibble of onset_s,
# duration_s and type. Small synthetic files written here; no participant data.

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

.xml_file <- function(body, root = "PSGAnnotation", ext = ".xml") {
  f <- tempfile(fileext = ext)
  writeLines(c('<?xml version="1.0" encoding="UTF-8" standalone="no"?>',
               sprintf("<%s>", root), body, sprintf("</%s>", root)), f)
  f
}

.nsrr_body <- c(
  "<EpochLength>30</EpochLength>",
  "<ScoredEvents>",
  "<ScoredEvent><EventType/><EventConcept>Recording Start Time</EventConcept><ClockTime>01.01.85 20.29.59</ClockTime></ScoredEvent>",
  "<ScoredEvent>",
  "  <EventType>Stages|Stages</EventType>",
  "  <EventConcept>Wake|0</EventConcept>",
  "  <Start>0.0</Start>",
  "  <Duration>30.0</Duration>",
  "</ScoredEvent>",
  "<ScoredEvent>",
  "  <EventType>Respiratory|Respiratory</EventType>",
  "  <EventConcept>Obstructive apnea|Obstructive Apnea</EventConcept>",
  "  <Start>1234.5</Start>",
  "  <Duration>12.25</Duration>",
  "  <SignalLocation>Airflow</SignalLocation>",
  "</ScoredEvent>",
  "<ScoredEvent>",
  "  <EventType>Arousals|Arousals</EventType>",
  "  <EventConcept>Arousal|Arousal ()</EventConcept>",
  "  <Start>2000</Start>",
  "</ScoredEvent>",
  "</ScoredEvents>"
)

# ── NSRR XML ──────────────────────────────────────────────────────────────

test_that("NSRR XML events come back as onset_s, duration_s and the verbatim concept", {
  ev <- read_annotations(.xml_file(.nsrr_body), format = "nsrr_xml") |> suppressMessages()
  expect_s3_class(ev, "tbl_df")
  expect_named(ev, c("onset_s", "duration_s", "type"))
  expect_type(ev$onset_s, "double"); expect_type(ev$duration_s, "double"); expect_type(ev$type, "character")
  expect_equal(ev$onset_s, c(0, 1234.5, 2000))
  expect_equal(ev$duration_s, c(30, 12.25, NA))
  expect_equal(ev$type, c("Wake|0", "Obstructive apnea|Obstructive Apnea", "Arousal|Arousal ()"))
})

test_that("an event without a numeric start is skipped, with a note", {
  expect_message(ev <- read_annotations(.xml_file(.nsrr_body), format = "nsrr_xml"), "Skipped 1 event")
  expect_false("Recording Start Time" %in% ev$type)
})

test_that("Profusion-style events use <Name> when there is no <EventConcept>", {
  f <- .xml_file(c(
    "<ScoredEvents>",
    "<ScoredEvent><Name>Central Apnea</Name><Start>10.5</Start><Duration>11</Duration><Input>Flow</Input></ScoredEvent>",
    "<ScoredEvent><Name>SpO2 desaturation</Name><Start>40</Start><Duration>20</Duration></ScoredEvent>",
    "</ScoredEvents>"), root = "CMPStudyConfig")
  ev <- read_annotations(f)
  expect_equal(ev$type, c("Central Apnea", "SpO2 desaturation"))
  expect_equal(ev$onset_s, c(10.5, 40))
})

test_that("<EventConcept> wins over <Name> when both are present", {
  f <- .xml_file("<ScoredEvents><ScoredEvent><Name>n</Name><EventConcept>c</EventConcept><Start>1</Start><Duration>2</Duration></ScoredEvent></ScoredEvents>")
  expect_equal(read_annotations(f)$type, "c")
})

test_that("entities, numeric references, CDATA and comments are handled", {
  f <- .xml_file(c(
    "<ScoredEvents>",
    "<!-- <ScoredEvent><EventConcept>hidden</EventConcept><Start>1</Start></ScoredEvent> -->",
    "<ScoredEvent><EventConcept>A &amp; B &lt;x&gt; &quot;q&quot; &apos;s&apos;</EventConcept><Start>1</Start><Duration>2</Duration></ScoredEvent>",
    "<ScoredEvent><EventConcept>&#955; &#x3bb; &amp;lt;</EventConcept><Start>3</Start><Duration>4</Duration></ScoredEvent>",
    "<ScoredEvent><EventConcept><![CDATA[C & D]]></EventConcept><Start>5</Start><Duration>6</Duration></ScoredEvent>",
    "</ScoredEvents>"))
  ev <- read_annotations(f)
  expect_equal(ev$type, c("A & B <x> \"q\" 's'", "\u03bb \u03bb &lt;", "C & D"))
  expect_equal(ev$onset_s, c(1, 3, 5))
})

test_that("a file with no events gives an empty tibble with the right columns", {
  ev <- read_annotations(.xml_file("<ScoredEvents></ScoredEvents>"))
  expect_equal(nrow(ev), 0L)
  expect_named(ev, c("onset_s", "duration_s", "type"))
  expect_type(ev$onset_s, "double"); expect_type(ev$type, "character")
})

test_that("padding around values is trimmed", {
  f <- .xml_file(c("<ScoredEvents>",
    "<ScoredEvent><EventConcept>\n   Hypopnea  \n</EventConcept><Start> 12.5 </Start><Duration>\n 8 \n</Duration></ScoredEvent>",
    "</ScoredEvents>"))
  ev <- read_annotations(f)
  expect_equal(ev$type, "Hypopnea"); expect_equal(ev$onset_s, 12.5); expect_equal(ev$duration_s, 8)
})

test_that("events keep file order, not time order", {
  f <- .xml_file(c("<ScoredEvents>",
    "<ScoredEvent><EventConcept>b</EventConcept><Start>50</Start><Duration>1</Duration></ScoredEvent>",
    "<ScoredEvent><EventConcept>a</EventConcept><Start>5</Start><Duration>1</Duration></ScoredEvent>",
    "</ScoredEvents>"))
  expect_equal(read_annotations(f)$type, c("b", "a"))
})

# ── EDF+ ──────────────────────────────────────────────────────────────────

.k <- "\x14"; .e <- "\x15"
.tals <- list(
  paste0("+0", .k, .k, "~", "+5.5", .e, "12.5", .k, "Obstructive apnea", .k, "~",
         "+20", .k, "Arousal", .k, "Lights off", .k, "~"),
  paste0("+30", .k, .k, "~", "+41", .k, "Marker", .k, "~")
)

test_that("EDF+ annotations come back as onset_s, duration_s and text", {
  f  <- .write_edfplus(tempfile(fileext = ".edf"), .tals)
  ev <- read_annotations(f)
  expect_named(ev, c("onset_s", "duration_s", "type"))
  expect_equal(ev$onset_s, c(5.5, 20, 20, 41))
  expect_equal(ev$duration_s, c(12.5, NA, NA, NA))
  expect_equal(ev$type, c("Obstructive apnea", "Arousal", "Lights off", "Marker"))
})

test_that("padding around EDF+ annotation text is trimmed", {
  f <- .write_edfplus(tempfile(fileext = ".edf"), list(paste0("+0", .k, .k, "~", "+5", .k, "  Spaced out  ", .k, "~")))
  expect_equal(read_annotations(f)$type, "Spaced out")
})

test_that("the time-keeping annotation of each record is not an event", {
  f <- .write_edfplus(tempfile(fileext = ".edf"), list(paste0("+0", .k, .k, "~"), paste0("+30", .k, .k, "~")))
  expect_equal(nrow(read_annotations(f)), 0L)
})

test_that("an EDF file that is not EDF+ is refused", {
  f <- .write_edfplus(tempfile(fileext = ".edf"), list(""), plus = FALSE)
  expect_error(read_annotations(f), "not an EDF\\+")
})

# ── format and input ──────────────────────────────────────────────────────

test_that("format = 'auto' follows the extension, and an unknown one needs `format`", {
  x <- .xml_file(.nsrr_body)
  e <- .write_edfplus(tempfile(fileext = ".edf"), .tals)
  expect_equal(suppressMessages(read_annotations(x)), suppressMessages(read_annotations(x, "nsrr_xml")))
  expect_equal(read_annotations(e), read_annotations(e, "edf_plus"))
  upper <- tempfile(fileext = ".XML"); file.copy(x, upper)
  expect_equal(nrow(suppressMessages(read_annotations(upper))), 3L)
  odd <- tempfile(fileext = ".dat"); file.copy(x, odd)
  expect_error(read_annotations(odd), "format")
  expect_equal(nrow(suppressMessages(read_annotations(odd, "nsrr_xml"))), 3L)
})

test_that("bad input is refused with a message", {
  expect_error(read_annotations("no/such/file.xml"), "not found")
  expect_error(read_annotations(c("a", "b")), "single file path")
  expect_error(read_annotations(.xml_file(.nsrr_body), format = "csv"))
})
