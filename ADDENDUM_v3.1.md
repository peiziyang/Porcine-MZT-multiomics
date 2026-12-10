# v3.1 addendum (2026-12-07)

This version supplements v3.0 with files required for reproducibility (identified in the pre-submission audit):

## Added processed/
- m4_mofa/rna_view_for_mofa.csv, meth_view_for_mofa.csv - MOFA+ input matrices (32 x 2552), required to retrain the archived model and rerun all v3 downstream analyses
- m4_mofa/mofa_multiomics_factors.csv, m8_mofa_factors.csv - factor scores used for the multi-omics vs RNA-only correlation (Supplementary Fig. S3)
- m4_mofa/cpg_genomewide_mwu_v3.csv/.json - stored genome-wide MWU result underlying the main-text CpG P value (0.0022)
- m5_stage_matched/ - strict stage-matched displacement outputs (main text P = 0.81 / 0.70 / 0.20)
- m4_mofa/classifier_permutation_test/ - 600 label-permutation outputs (main text P = 0.32)
- m5_sensitivity_noGSE164812/ - Waddington-OT backbone sensitivity excluding GSE164812 (fate-entropy decline reproduced; see code/m5_wot_sensitivity_no_gse164812.py)

## Note on historical code

Analysis scripts under code/ that date from earlier revision rounds (e.g. build_v7*.py,
repolish_figures.py, m20_shap_donor_classifier.py and other superseded or intermediate
scripts) are retained verbatim as the historical record of what was run, and may contain
superseded terminology (e.g. the PA/IVF cohort described as bulk RNA-seq, donor-based
groupings, v2 factor semantics). The authoritative current scripts for the figures and
statistics in the revised manuscript are _build_v3_figures.py, m25*_v3*.py,
verify_table2_geneset_perm_v3.py, cpg_genomewide_mwu_v3.py and
m5_wot_sensitivity_no_gse164812.py.
