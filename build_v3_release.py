# -*- coding: utf-8 -*-
"""Build Porcine-MZT-multiomics v3.0 release package.

Syncs all v3 analysis scripts and v3 processed results into the
_github_push repository copy, updates README/CITATION, and zips
the package for Zenodo 'New version' upload.
"""
import os, shutil, zipfile, hashlib, datetime

BASE = r"E:\Workbuddy\2026-07-27-11-58-27"
REPO = os.path.join(BASE, "_github_push")
CODE = os.path.join(REPO, "code")
PROC = os.path.join(REPO, "processed")
SRC_SCRIPTS = os.path.join(BASE, "scripts")
REV_SCRIPTS = os.path.join(BASE, "_revision_20261202", "scripts")
M4 = os.path.join(BASE, "data", "processed", "m4_mofa")
DESEQ = os.path.join(BASE, "data", "processed", "deseq2")
ZGA = os.path.join(BASE, "_revision_20261202", "zga_tf_ivf_pa_v3")
OUT = os.path.join(REPO, "_v3_release")

copied, missing = [], []

def cp(src_root, names, dst_root, sub=None):
    for n in names:
        s = os.path.join(src_root, n)
        d = os.path.join(dst_root, sub or "", n)
        if not os.path.exists(s):
            missing.append(s); continue
        os.makedirs(os.path.dirname(d), exist_ok=True)
        shutil.copy2(s, d); copied.append(os.path.relpath(d, REPO))

# ---------- 1. code/ : v3 scripts + manuscript-cited scripts ----------
code_v3 = [
    "_rebuild_fig1_v3.py", "cpg_v3_recompute.py", "donor_aware_analysis_v3.py",
    "fix_refs_v3.py", "m11_cgmap_to_mofa_v3.py", "m13b_mofa_v3_fixed.py",
    "m16_factor_go_enrichment_v3.py", "m16c_embryo_pseudobulk_deseq2_v3.py",
    "m16d_nbglm_embryo_sensitivity_v3.py", "m19_silico_perturbation_v3.py",
    "m22_ortholog_crossspecies_v3.py", "m24_p1_stability_v3.py",
    "m25_v3_factor_dynamics.py", "m25b_v3_factor_dynamics_pseudobulk.py",
    "m25c_v3_lofo_bootstrap.py", "regen_tables_v3.py",
    "reviewer_fix_perturb_perm_v3.py", "sra_salmon_pipeline_v3.py",
    "verify_table2_geneset_perm_v3.py",
    # manuscript-cited / core v2-era scripts still referenced
    "cgmap_to_gene_v2.py", "m15_tximport_deseq2.py", "rebuild_supp_svgs_real.py",
]
cp(SRC_SCRIPTS, code_v3, CODE)
cp(REV_SCRIPTS, ["zga_tf_ivf_pa_v3.py"], CODE)

# ---------- 2. processed/m4_mofa/ : top-level v3 files ----------
m4_v3_top = [
    "Table_S1_cpg_stats_v3.csv", "Table_S8_cpg_depth_summary_v3.csv",
    "cgmap_v3.log", "cpg_v3_metrics.json",
    "cross_species_ortholog_mapping_formal_v3.csv",
    "cross_species_permutation_results_formal_v3.csv",
    "cross_species_symbol_consistency_log_v3.csv",
    "factor_go_enrichment_v3.csv", "factor_go_summary_v3.csv",
    "m25_v3_atlas_projection_meth.csv", "m25_v3_atlas_projection_rna.csv",
    "m25_v3_factor_dynamics_summary.csv", "m25_v3_stage_mean_meth.csv",
    "m25_v3_stage_mean_rna.csv", "m25b_v3_follicle_summary_10k.csv",
    "m25b_v3_projection_scale_check.csv", "m25b_v3_temporal_summary.csv",
    "mofa_multiomics_factors_v3.csv", "mofa_multiomics_model_v3.hdf5",
    "mofa_multiomics_r2_per_view_v3.csv",
    "mofa_multiomics_weights_METH_v3.csv", "mofa_multiomics_weights_RNA_v3.csv",
    "ortholog_vs_symbol_comparison_v3.csv", "p1_factor_sensitivity_v3.csv",
    "p1_lo_donor_stability_v3.csv", "v3_F1_cpg_summary_2026-12-03.md",
]
cp(M4, m4_v3_top, PROC, "m4_mofa")

# subdirectories
cp(os.path.join(M4, "donor_analysis"),
   ["donor_oocyte_counts_v3.csv", "factor_donor_kruskal_v3.csv",
    "factor_scores_by_donor_v3.csv"], PROC, "m4_mofa/donor_analysis")
cp(os.path.join(M4, "cpg_matched_analysis_v3"),
   ["cpg_matched_sensitivity_v3.csv", "matched_null_medians_v3.npy"],
   PROC, "m4_mofa/cpg_matched_analysis_v3")
gt_v3 = ["Table_S4_gene_set_membership_v3.csv",
         "gene_set_permutation_results_v3.csv",
         "v3_F1_overlap_summary_2026-12-03.txt",
         "v3_F1_top44_geneset_2026-12-03.csv",
         "v3_F4_structural_zeros_2026-12-03.md",
         "v3_F4_top_positive_for_fig.csv",
         "v3_geneset_definition_summary_2026-12-03.txt"]
cp(os.path.join(M4, "geneset_test"), gt_v3, PROC, "m4_mofa/geneset_test")
cp(os.path.join(M4, "geneset_test", "embryo_pseudobulk_deseq2_v3"),
   ["bootstrap_ci_summary_nbglm_v3.csv", "f3_bootstrap200_nbglm_v3.csv",
    "geneset_test_embryo_pseudobulk_nbglm_v3.csv",
    "nbglm_embryo_level_PAvsIVF_stageAdj_v3.csv",
    "pseudobulk_counts_per_embryo_nbglm_v3.csv",
    "srr_to_embryo_mapping_nbglm_v3.csv",
    "validation_cell_glm_vs_m15_v3.csv"],
   PROC, "m4_mofa/geneset_test/embryo_pseudobulk_deseq2_v3")
cp(os.path.join(M4, "lo_dataset"),
   ["lo_stage_sensitivity_v3.csv", "lo_stage_sensitivity_v3_meth.csv",
    "lofo_bootstrap_summary_v3.csv", "trajectory_bootstrap_ci_v3.csv",
    "trajectory_bootstrap_ci_v3_meth.csv"], PROC, "m4_mofa/lo_dataset")
cp(os.path.join(M4, "perturbation_perm"),
   ["perturbation_permutation_results_v3.csv"], PROC, "m4_mofa/perturbation_perm")

# ---------- 3. processed/deseq2/ : per-stage files ----------
cp(DESEQ, ["m15_deseq2_1cell_IVFvsPA.csv", "m15_deseq2_2cell_IVFvsPA.csv",
           "m15_deseq2_4cell_IVFvsPA.csv", "m15_deseq2_8cell_IVFvsPA.csv"],
   PROC, "deseq2")

# ---------- 4. processed/zga_tf_ivf_pa_v3/ : new ----------
cp(ZGA, ["zga_tf_ivf_pa_all_tests_v3.csv", "zga_tf_ivf_pa_summary_v3.json",
         "README_summary.md"], PROC, "zga_tf_ivf_pa_v3")

print("copied:", len(copied))
for c in copied: print("  +", c)
if missing:
    print("MISSING:")
    for m in missing: print("  !", m)
else:
    print("no missing files")
