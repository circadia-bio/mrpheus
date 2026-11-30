# Read scored events from NSRR XML or EDF+ annotations

Reads the event annotations that accompany a polysomnography recording
and returns them as one tibble, whatever the file format: an NSRR
annotation XML file, or the annotations stored inside an EDF+ file.

## Usage

``` r
read_annotations(path, format = c("auto", "nsrr_xml", "edf_plus"))
```

## Arguments

- path:

  Character. Path to an NSRR `.xml` file or an `.edf` EDF+ file.

- format:

  Character. `"auto"` (default) chooses from the file extension (`.xml`
  is `"nsrr_xml"`, `.edf` is `"edf_plus"`); or `"nsrr_xml"`,
  `"edf_plus"`.

## Value

A tibble with columns `onset_s` (numeric), `duration_s` (numeric) and
`type` (character).

## Details

Nothing is interpreted. `type` is the text of the event as the file
gives it, and events are returned in file order. No hypnogram is built,
so the sleep stage events of an NSRR file are rows like any other (for
example `"Wake|0"`). Filter them on `type` if they are not wanted.

**NSRR XML** (`format = "nsrr_xml"`). Every `<ScoredEvent>` is read.
`type` is its `<EventConcept>`, or its `<Name>` when there is no
`<EventConcept>` (the layout of the Profusion files). `onset_s` is
`<Start>` and `duration_s` is `<Duration>`, in seconds from the start of
the recording. An event with no numeric `<Start>`, such as the
"Recording Start Time" event, is skipped; an event without a numeric
`<Duration>` has `NA`. The file is read with base R, not an XML parser:
the five predefined entities, numeric character references and CDATA
sections are decoded, and comments are ignored. The Profusion
`<SleepStages>` element is not read.

**EDF+** (`format = "edf_plus"`). The annotations are read with
[`edfReader::readEdfSignals()`](https://rdrr.io/pkg/edfReader/man/readEdfSignals.html):
one row per annotation text, `onset_s` in seconds as the file stores it,
and `NA` in `duration_s` where the annotation has no duration. The
time-keeping annotation that starts each data record is not returned.

## See also

[`read_edf()`](https://mrpheus.circadia-lab.uk/reference/read_edf.md)

## Examples

``` r
if (FALSE) { # \dontrun{
ev <- read_annotations("shhs1-200001-nsrr.xml")
ev[grepl("apnea", ev$type, ignore.case = TRUE), ]
} # }
```
