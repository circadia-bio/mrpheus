#' Read scored events from NSRR XML or EDF+ annotations
#'
#' Reads the event annotations that accompany a polysomnography recording and
#' returns them as one tibble, whatever the file format: an NSRR annotation XML
#' file, or the annotations stored inside an EDF+ file.
#'
#' Nothing is interpreted. `type` is the text of the event as the file gives it,
#' and events are returned in file order. No hypnogram is built, so the sleep
#' stage events of an NSRR file are rows like any other (for example
#' `"Wake|0"`). Filter them on `type` if they are not wanted.
#'
#' **NSRR XML** (`format = "nsrr_xml"`). Every `<ScoredEvent>` is read. `type`
#' is its `<EventConcept>`, or its `<Name>` when there is no `<EventConcept>`
#' (the layout of the Profusion files). `onset_s` is `<Start>` and `duration_s`
#' is `<Duration>`, in seconds from the start of the recording. An event with no
#' numeric `<Start>`, such as the "Recording Start Time" event, is skipped; an
#' event without a numeric `<Duration>` has `NA`. The file is read with base R,
#' not an XML parser: the five predefined entities, numeric character references
#' and CDATA sections are decoded, and comments are ignored. The Profusion
#' `<SleepStages>` element is not read.
#'
#' **EDF+** (`format = "edf_plus"`). The annotations are read with
#' [edfReader::readEdfSignals()]: one row per annotation text, `onset_s` in
#' seconds as the file stores it, and `NA` in `duration_s` where the annotation
#' has no duration. The time-keeping annotation that starts each data record is
#' not returned.
#'
#' @param path Character. Path to an NSRR `.xml` file or an `.edf` EDF+ file.
#' @param format Character. `"auto"` (default) chooses from the file extension
#'   (`.xml` is `"nsrr_xml"`, `.edf` is `"edf_plus"`); or `"nsrr_xml"`,
#'   `"edf_plus"`.
#'
#' @return A tibble with columns `onset_s` (numeric), `duration_s` (numeric) and
#'   `type` (character).
#'
#' @seealso [mrpheus::read_edf()]
#'
#' @export
#'
#' @examples
#' \dontrun{
#' ev <- read_annotations("shhs1-200001-nsrr.xml")
#' ev[grepl("apnea", ev$type, ignore.case = TRUE), ]
#' }
read_annotations <- function(path, format = c("auto", "nsrr_xml", "edf_plus")) {
  format <- match.arg(format)
  if (!is.character(path) || length(path) != 1L || is.na(path)) {
    cli::cli_abort("{.arg path} must be a single file path.")
  }
  if (!file.exists(path)) {
    cli::cli_abort("File not found: {.path {path}}")
  }
  if (isTRUE(file.size(path) == 0)) {
    cli::cli_abort("{.path {path}} is empty.")
  }
  if (format == "auto") {
    format <- if (grepl("\\.xml$", path, ignore.case = TRUE)) {
      "nsrr_xml"
    } else if (grepl("\\.edf$", path, ignore.case = TRUE)) {
      "edf_plus"
    } else {
      cli::cli_abort(c(
        "Cannot tell the format of {.path {path}} from its extension.",
        "i" = "Set {.arg format} to {.val nsrr_xml} or {.val edf_plus}."
      ))
    }
  }
  switch(format,
    nsrr_xml = .read_nsrr_events(path),
    edf_plus = .read_edfplus_events(path)
  )
}

.events_tibble <- function(onset = numeric(), duration = numeric(), type = character()) {
  tibble::tibble(onset_s = as.numeric(onset), duration_s = as.numeric(duration),
                 type = as.character(type))
}

# Text of an XML element: CDATA unwrapped, the predefined entities and numeric
# character references decoded (&amp; last, so "&amp;lt;" stays "&lt;").
.xml_text <- function(x) {
  x <- gsub("<!\\[CDATA\\[(.*?)\\]\\]>", "\\1", x, perl = TRUE)
  num <- function(m, base) {
    vapply(m, function(v) {
      cp <- suppressWarnings(strtoi(v, base))
      if (is.na(cp)) NA_character_ else intToUtf8(cp)
    }, character(1), USE.NAMES = FALSE)
  }
  for (b in list(list("&#x([0-9A-Fa-f]+);", 16L), list("&#([0-9]+);", 10L))) {
    hits <- regmatches(x, gregexpr(b[[1L]], x, perl = TRUE))
    for (i in seq_along(x)) {
      for (h in unique(hits[[i]])) {
        ch <- num(sub(b[[1L]], "\\1", h, perl = TRUE), b[[2L]])
        if (!is.na(ch)) x[i] <- gsub(h, ch, x[i], fixed = TRUE)
      }
    }
  }
  x <- gsub("&lt;", "<", x, fixed = TRUE)
  x <- gsub("&gt;", ">", x, fixed = TRUE)
  x <- gsub("&quot;", "\"", x, fixed = TRUE)
  x <- gsub("&apos;", "'", x, fixed = TRUE)
  gsub("&amp;", "&", x, fixed = TRUE)
}

.read_nsrr_events <- function(path) {
  txt <- paste(readLines(path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  if (!grepl("<", txt, fixed = TRUE)) {
    cli::cli_abort("{.path {path}} does not look like XML.")
  }
  txt <- gsub("(?s)<!--.*?-->", "", txt, perl = TRUE)
  blocks <- regmatches(
    txt, gregexpr("(?s)<ScoredEvent(?:\\s[^>]*)?>.*?</ScoredEvent>", txt, perl = TRUE)
  )[[1L]]

  field <- function(tag) {
    re <- sprintf("(?s)<%s(?:\\s[^>]*)?>(.*?)</%s>", tag, tag)
    m  <- regmatches(blocks, regexec(re, blocks, perl = TRUE))
    v  <- vapply(m, function(z) if (length(z) < 2L) NA_character_ else z[2L], character(1))
    trimws(.xml_text(v))
  }
  concept <- field("EventConcept")
  name    <- field("Name")
  type    <- ifelse(is.na(concept) | !nzchar(concept), name, concept)
  onset    <- suppressWarnings(as.numeric(field("Start")))
  duration <- suppressWarnings(as.numeric(field("Duration")))

  keep <- is.finite(onset)
  if (any(!keep)) {
    cli::cli_alert_info("Skipped {sum(!keep)} event(s) without a numeric start time.")
  }
  .events_tibble(onset[keep], duration[keep], type[keep])
}

.read_edfplus_events <- function(path) {
  hdr <- tryCatch(
    edfReader::readEdfHeader(path),
    error = function(e) {
      msg <- conditionMessage(e)
      cli::cli_abort(c("Could not read {.path {path}} as an EDF file.", "x" = "{msg}"), parent = e)
    }
  )
  if (!isTRUE(hdr$isPlus)) {
    cli::cli_abort("{.path {path}} is not an EDF+ file, so it has no annotations.")
  }
  sig <- tryCatch(
    edfReader::readEdfSignals(hdr, signals = "Annotations", simplify = FALSE),
    error = function(e) NULL
  )
  ann <- if (is.null(sig)) NULL else if (inherits(sig, "ebdfASignal")) sig$annotations else sig[[1L]]$annotations
  if (is.null(ann) || !nrow(ann)) return(.events_tibble())
  .events_tibble(ann$onset, ann$duration, trimws(ann$annotation))
}
