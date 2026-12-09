main <- function() {
# Run from a fresh extraction: Rscript --vanilla render_report.R
args <- commandArgs(trailingOnly=FALSE)
f <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1L])
root <- dirname(normalizePath(f, mustWork=TRUE))
setwd(root)
needed <- c('rmarkdown','rjtools','knitr','digest','tinytex','ridgeShift')
missing <- needed[!vapply(needed,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing)) stop('Missing R packages: ',paste(missing,collapse=', '))
if(as.character(utils::packageVersion('ridgeShift'))!='0.4.2') stop('Install the authenticated ridgeShift 0.4.2 release from Project_Package_Group6.zip first.')
archive <- file.path(root,'publication','ridgeShift_0.4.2_private_reproducibility_reconciled.tar.gz')
expected <- '68594e2e31a849934f0c22604e0ff5dd25f72712efcd60a0f254f5378c4899bf'
if(!identical(digest::digest(file=archive,algo='sha256',serialize=FALSE), expected)) stop('Evidence archive checksum mismatch')
evidence <- tempfile('ridgeShift-evidence-')
dir.create(evidence)
on.exit(unlink(evidence,recursive=TRUE),add=TRUE)
utils::untar(archive,exdir=evidence)
for (name in c('faculty_predRupdate_overlap.rds','ridgeShift_0.4.2_ames_reproducibility.tar.gz')) {
  rel <- file.path('publication','ridgeShift_v042_publication_closure',name)
  dest <- file.path(evidence,rel)
  dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  if(!file.copy(file.path(root,rel),dest,overwrite=FALSE)) stop('Could not stage ',rel)
}
Sys.setenv(RIDGESHIFT_EVIDENCE_ROOT=evidence,RIDGESHIFT_PROJECT_ROOT=evidence)
tryCatch(
  rmarkdown::render('Project_Report.Rmd',output_format='rjtools::rjournal_pdf_article',
    output_file='Project_Report_Group6.pdf',knit_root_dir=root,quiet=FALSE,clean=FALSE),
  error=function(e) if(!file.exists('Project_Report_Group6.tex')) stop(e)
)
wrapper <- readLines('RJwrapper.tex',warn=FALSE)
wrapper <- sub('\\input\\{ridgeShift\\}','\\input{Project_Report_Group6}',wrapper)
writeLines(wrapper,'RJwrapper_submission.tex')
tex <- readLines('Project_Report_Group6.tex',warn=FALSE)
tex <- gsub("\\(\\\\#(tab|fig):([^)]+)\\)", "\\\\label{\\1:\\2}", tex, perl=TRUE)
writeLines(tex,'Project_Report_Group6.tex')
tinytex::latexmk('RJwrapper_submission.tex')
if(!file.copy('RJwrapper_submission.pdf','Project_Report_Group6.pdf',overwrite=TRUE)) stop('Wrapper PDF was not produced')


}
main()
