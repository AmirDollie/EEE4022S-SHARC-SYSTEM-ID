Montiel et al. (2013, J. Fluid Mech. 723, Part 2) Figs 2-3, extracted from the vector PDF
=========================================================================================
Plan step 4 (docs/montiel_validation_plan.tex). Extracted 3 Dec 2026.

Source: "Montiel papers/Montiel.2013_2.pdf" (not in git: copyright), page 8 = Fig. 2, page 9 = Fig. 3.
The figures are vector graphics, so nothing was clicked or traced: the curves, markers and error bars
were read as exact path coordinates and calibrated from each panel's own tick marks.

Reproduce (Git Bash, repo root; Poppler's pdftocairo and Perl are both available there):
  pdftocairo -svg -f 8 -l 8 "Montiel papers/Montiel.2013_2.pdf" fig2.svg
  pdftocairo -svg -f 9 -l 9 "Montiel papers/Montiel.2013_2.pdf" fig3.svg
  perl docs/montiel_digitised/extractMontielCurves.pl fig2.svg fig3.svg docs/montiel_digitised

Files (48 CSVs, mode in {A00 heave, A10 pitch, A20, A30, A40, A01, A11, A21}, disc in {3mm, 5mm, 10mm}):
  <mode>_<disc>_model.csv   f_Hz,RAO                 Montiel's numerical curve, ~0.01 Hz spacing. Points clipped
                                                     at the bottom of the axes (inside notches) are dropped, so a
                                                     gap in f marks a notch below the plotted range.
  <mode>_<disc>_exp.csv     f_Hz,RAO,RAO_lo,RAO_hi   measured mean of 4 repeats and the error-bar ends (+-1 std)
  extraction_log.txt        per-panel calibration and checks (rerun writes it)
RAO definitions as in montielTools / Part 2 sec. 3.1: |A_nj| / A, pitch |A_10| / (k0 A).

Checks (all in extraction_log.txt)
  x axis   frame edges = 0.5 and 1.5 Hz; the 1.0 Hz tick reads 0.9998-1.0000 Hz; every measured point
           lands within 0.004 Hz of 0.6, 0.7, ..., 1.3 Hz (the known test frequencies).
  y axis   decade ticks uniform; minor ticks on log10(2..9) to <= 0.0011 decade.
           Fig 3(b) draws its 10^-1 tick short: the decade count per gap is inferred from the minor ticks.
           Fig 3(f) has no minor ticks: its long ticks are 10^0 and 10^-2 per the printed labels (the one
           manual input, %labelDecades in the script).
  markers  each error bar's LINEAR midpoint equals its marker to < 1 % in every panel (bars are
           mean +- std), which also confirms the log calibration independently; 0 unmatched bars.
  Reading error: set by the plotting precision of the PDF (~0.01 pt), far below 0.1 % in RAO.
  The repeated-reading estimate of the plan (step 4) is therefore not needed.

Marker / line conventions (captions): Fig 2 one solid curve + crosses per panel (columns 3/5/10 mm);
Fig 3: 3 mm solid + crosses, 5 mm dotted + circles, 10 mm dashed + squares.
