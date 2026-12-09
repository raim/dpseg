### DATA SET OD growth curves by Tom Rohr, Anna Behle, 2018

#' Escherichia coli growth curves.
#'
#' Optical density (OD) data from a 96-well microtiter plate experiment,
#' growing Escherichia coli cells in M9 medium in a BMG Optima platereader.
#' 
#' @source Tom Rohr, Anna Behle, Rainer Machne, HHU Duesseldorf, 2018
#' @format A data frame with the measurement time in column 1 and
#'     bacterial growth data (or blanks) in
#'     \code{2:ncol(oddata)}. Column names correspond to the well on
#'     the microtiter plate.
"oddata"

### RNA-seq coverage of one yeast locus, Machne, Murray & Stadler 2017

#' RNA-seq coverage of a budding yeast locus.
#'
#' Strand-specific RNA-seq coverage of a 7.6 kb region of the budding
#' yeast genome that encompasses four genes and a regulatory upstream
#' non-coding RNA, from a time series of 24 samples taken every 4 min
#' over 2.5 cycles of the respiratory oscillation of a continuous
#' culture (Machne, Murray & Stadler 2017). The coverage is summed
#' over the 24 samples and averaged over windows of 20 nt. It is derived
#' from the example data \code{tsd} (\code{primseg436}) of the R
#' package segmenTier, where the full time series is used for
#' clustering-based segmentation.
#'
#' @source Douglas B. Murray, Rainer Machne; Machne R, Murray DB,
#'     Stadler PF (2017). Similarity-based segmentation of
#'     multi-dimensional signals. Scientific Reports 7:12355.
#'     \doi{10.1038/s41598-017-12401-8}
#' @format A data frame with 382 rows and columns:
#' \describe{
#' \item{position:}{first nucleotide of the 20-nt window, relative to
#'     the start of the region}
#' \item{coverage:}{mean coverage in the window, summed over the 24
#'     time points (normalized read counts)}
#' }
"rnaseq"
