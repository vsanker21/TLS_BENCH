# A1.3 Method benchmark findings

                               method  mean_auroc  mean_pr_auc  n_slides  delta_auroc_vs_bcell
             signature:meylan_tls_rcc    0.696219     0.795750         8              0.057217
   signature:pdac_tls_maturation_core    0.677378     0.787771         8              0.038376
                   deconv:nnls_meylan    0.664421     0.760135         8              0.025419
              signature:nine_gene_tls    0.646494     0.738581         8              0.007492
              signature:generic_bcell    0.639002     0.759414         8              0.000000
signature:eleven_chemokine_measurable    0.595163     0.716074         8             -0.043839
         deconv:nnls_B_plus_chemokine    0.575497     0.694906         8             -0.063505
                        deconv:nnls_B    0.568294     0.689287         8             -0.070708
    unsupervised:leiden_spatial_bcell    0.564129     0.705446         7             -0.074873
                deconv:nnls_chemokine    0.550398     0.670892         8             -0.088604

{
  "best_method": {
    "method": "signature:meylan_tls_rcc",
    "mean_auroc": 0.6962189203520708,
    "mean_pr_auc": 0.7957499993514414,
    "n_slides": 8,
    "delta_auroc_vs_bcell": 0.05721674410619926
  },
  "bcell_mean_auroc": 0.6390021762458715,
  "any_method_delta_auroc_gt_0.05": true,
  "supervised_loslo": {
    "mean_auroc": 0.6971268846195586,
    "mean_pr_auc": 0.797894726989542,
    "delta_vs_bcell": 0.058124708373687106
  },
  "spagcn_available": false,
  "note": "SpaGCN/BayesSpace/RCTD not environment-ready; Leiden-spatial + NNLS used as pre-specified substitutes"
}
