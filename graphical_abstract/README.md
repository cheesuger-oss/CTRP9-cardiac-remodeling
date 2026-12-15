# Graphical abstract source

Run these commands from the root of a clean v0.2.0 checkout. The first script reads six archived tables and checks the cohort, score and gene membership. No model is refitted. The other two render and check the illustration.

    Rscript --vanilla graphical_abstract/source/extract.R
    Rscript --vanilla graphical_abstract/source/draw.R export
    Rscript --vanilla graphical_abstract/source/check.R

The reference system uses R 4.4.3, grid, Arial, macOS Quartz, svglite 2.2.2, ragg 1.5.2, png 0.1-9, xml2 and Poppler. Run the repository manifest check before rendering. For projects on other systems the exact typeface, graphics device and export bytes may vary. The paths in heart.R are original R grid drawings. No external icon library is needed.

In the same 313 left ventricles, estimates are shown pooled and after subtracting diagnosis-specific means. The final row excludes donors and adjusts for etiology. Its pointwise 95% interval uses 10,000 within-diagnosis bootstrap draws. See revision10/00_README_revision10.md for tests and multiplicity.
