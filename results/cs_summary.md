# Crossed-seed experiment: summary (auto-generated; docs/PREREGISTERED_CROSSED_SEED.md)

Embeddings analysed: 315 of 315 planned.

## gmm: mean over the 7 sections (one per group)

| method           |   mean_ari |   within_sd |   within_range |   between_sd_uncorrected |   between_sd_corrected |   select_1 |   select_3 |   select_20 |
|:-----------------|-----------:|------------:|---------------:|-------------------------:|-----------------------:|-----------:|-----------:|------------:|
| anisost          |      0.45  |       0.05  |          0.155 |                    0.009 |                  0.002 |      0.469 |      0.464 |       0.478 |
| banksy_l0.8      |      0.473 |       0.074 |          0.224 |                    0.02  |                  0.012 |      0.468 |      0.51  |       0.494 |
| graphst          |      0.443 |       0.03  |          0.1   |                    0.018 |                  0.015 |      0.441 |      0.454 |       0.453 |
| histar           |      0.448 |       0.051 |          0.165 |                    0.037 |                  0.034 |      0.453 |      0.467 |       0.483 |
| linear_diffusion |      0.468 |       0.049 |          0.149 |                    0.011 |                  0.005 |      0.479 |      0.487 |       0.493 |
| nichepca         |      0.433 |       0.042 |          0.141 |                    0     |                  0     |      0.442 |      0.435 |       0.448 |
| pca_gmm          |      0.364 |       0.036 |          0.126 |                    0.01  |                  0.005 |      0.373 |      0.378 |       0.355 |
| spaceflow        |      0.384 |       0.034 |          0.099 |                    0.029 |                  0.027 |      0.377 |      0.378 |       0.386 |
| stagate          |      0.448 |       0.041 |          0.133 |                    0.022 |                  0.017 |      0.45  |      0.463 |       0.46  |

### gmm: per dataset (mean over methods)

| dataset   |   within_sd |   between_sd_corrected |
|:----------|------------:|-----------------------:|
| brca      |       0.031 |                  0.007 |
| dlpfc     |       0.054 |                  0.015 |
| merfish   |       0.028 |                  0.012 |
| starmap   |       0.064 |                  0.023 |
| stereo    |       0.03  |                  0.005 |

## kmeans: mean over the 7 sections (one per group)

| method           |   mean_ari |   within_sd |   within_range |   between_sd_uncorrected |   between_sd_corrected |   select_1 |   select_3 |   select_20 |
|:-----------------|-----------:|------------:|---------------:|-------------------------:|-----------------------:|-----------:|-----------:|------------:|
| anisost          |      0.402 |       0.04  |          0.124 |                    0.008 |                  0.002 |      0.42  |      0.418 |       0.422 |
| banksy_l0.8      |      0.435 |       0.062 |          0.2   |                    0.015 |                  0.008 |      0.431 |      0.451 |       0.448 |
| graphst          |      0.328 |       0.02  |          0.073 |                    0.008 |                  0.005 |      0.328 |      0.332 |       0.333 |
| histar           |      0.375 |       0.036 |          0.128 |                    0.026 |                  0.024 |      0.375 |      0.376 |       0.377 |
| linear_diffusion |      0.429 |       0.037 |          0.12  |                    0.007 |                  0.002 |      0.44  |      0.424 |       0.447 |
| nichepca         |      0.382 |       0.038 |          0.127 |                    0     |                  0     |      0.393 |      0.392 |       0.383 |
| pca_gmm          |      0.282 |       0.025 |          0.095 |                    0.006 |                  0.003 |      0.29  |      0.286 |       0.297 |
| spaceflow        |      0.378 |       0.03  |          0.087 |                    0.034 |                  0.033 |      0.369 |      0.377 |       0.39  |
| stagate          |      0.345 |       0.033 |          0.107 |                    0.016 |                  0.013 |      0.345 |      0.349 |       0.344 |

### kmeans: per dataset (mean over methods)

| dataset   |   within_sd |   between_sd_corrected |
|:----------|------------:|-----------------------:|
| brca      |       0.029 |                  0.009 |
| dlpfc     |       0.042 |                  0.009 |
| merfish   |       0.019 |                  0.008 |
| starmap   |       0.053 |                  0.022 |
| stereo    |       0.025 |                  0.003 |

## Method order, GMM vs k-means (Spearman rho of mean ARI per section)

{"block_a_1": 0.433, "151507": 0.283, "151669": 0.267, "151673": 0.383, "-0.14": 0.8, "20180419_BZ9_control": 0.867, "E9.5_E1S1": 0.117}
