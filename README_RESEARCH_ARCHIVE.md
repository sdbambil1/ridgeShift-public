# ridgeShift R Journal project

This folder is the single Desktop home for the ridgeShift manuscript, software, evidence, research archive, and presentations.

## Current manuscript

- `ridgeShift_revised_v042_current_scope.Rmd` — canonical editable manuscript.
- `ridgeShift-current-scope-preview-workflowfit.pdf` — current rendered article with supplementary material.
- `RJreferences-v042.bib`, `RJournal.sty`, `RJwrapper.tex`, `_Rpackages.txt` — bibliography and render support.
- `data/` — manuscript inputs linked to the validated research records.
- `figures_v042_revision/` — figures used by the manuscript.

The current PDF is 32 pages in total; main text ends on page 19 and the supplement begins on that page. It was rendered with R 4.6.2, rjtools, and Pandoc 3.1.6.

## Software

- `Software/Source/ridgeShift-0.4.2/` — editable package source linked to the authoritative source tree in `Research_Archive/STAT8670_Ridge_Group6/development/ridgeShift-0.4.2/source/ridgeShift`.
- `Software/Releases/ridgeShift_0.4.2.tar.gz` — verified release archive linked to its retained original in `Research_Archive/STAT8670_Ridge_Group6/outputs/`.
- `Software/History/` — milestone source and assessment archives.

`Research_Archive/` contains the existing research records and frozen history, moved here without copying. `Software/Development_Skeleton/` and `Software/Archived_Test_Library_D1/` hold the separate development skeleton and referenced verification library. Links under `Software/` and `Evidence/` point into these retained originals; they do not create second copies. The former home-folder locations remain compatibility links to the moved material.

## Evidence

- `Evidence/reproducibility/ridgeShift_0.4.2_private_reproducibility_reconciled.tar.gz` — retained reconciled archive. Its verification record reports 354 members and SHA-256 `cd163cd96ebd006a30ec84ea9139379ade2862cd925330ed908103db558d83bb`.
- `Evidence/project-root/publication/ridgeShift_v042_publication_closure/` — links to the predRupdate fixture and authenticated Ames application archive used by the manuscript.
- `Evidence/software/` — software qualification record.
- `Evidence/ridgeShift_Q2_Source_Evidence.txt` — project source evidence.

For a local render, use this folder as the working directory. The manuscript defaults to the linked evidence and data in this project folder. `RIDGESHIFT_EVIDENCE_ROOT` and `RIDGESHIFT_PROJECT_ROOT` remain available as overrides.

## Presentations

`Presentations/` contains the project slides, GDP presentation, speaking script, editable PowerPoint with notes, and the earlier project meeting deck. The separate Credit Regret manuscript was moved to `~/Documents/Credit_Regret_Manuscript`.
