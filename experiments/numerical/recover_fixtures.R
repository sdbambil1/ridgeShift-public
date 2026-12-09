options(digits=17)
root <- Sys.getenv('RIDGESHIFT_ROOT'); if (!nzchar(root) || !dir.exists(root)) stop('Set RIDGESHIFT_ROOT to the extracted research evidence directory.')
q6 <- readRDS(file.path(root, 'outputs/ridgeShift_Q6_Evidence.rds'))
out <- file.path(root, 'publication/numerical_stability_recovery')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
for (nm in c('scale_imbalance','wide_rank_deficient','wide_larger','machine_extreme')) {
  z <- q6$stages[[paste0('conditioning_', nm)]]$value
  write.table(z$actual_x, file.path(out, paste0(nm,'_X.csv')), sep=',', row.names=FALSE, col.names=FALSE)
  write.table(z$actual_y, file.path(out, paste0(nm,'_y.csv')), sep=',', row.names=FALSE, col.names=FALSE)
  writeLines(sprintf('%a', as.vector(z$actual_x)), file.path(out, paste0(nm,'_X.hex')))
  writeLines(sprintf('%a', as.vector(z$actual_y)), file.path(out, paste0(nm,'_y.hex')))
}
writeLines(capture.output(sessionInfo()), file.path(out,'session_info.txt'))
writeLines(c('source=ridgeShift_Q6_Evidence.rds','fixture_provenance=authenticated historical Q6 object','penalty=1e-12 for qualified fixtures','machine_extreme penalties=1e-300,1,1e300','RNG not advanced; no simulation rerun'), file.path(out,'provenance.txt'))
