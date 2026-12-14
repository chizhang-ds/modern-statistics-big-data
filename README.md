# Modern Statistics and Big Data Analysis — Coursework

Nine exercise sheets I completed for **Modern Statistics and Big Data Analysis** (Prof. Christian Hennig, University of Bologna, 2026). The course covers cluster analysis and related modern methods: K-means and the choice of the number of clusters, dissimilarity design, hierarchical and density-based clustering, model-based clustering with Gaussian and latent class mixtures, functional data, and robust statistics.

Each folder has the written report (`report.pdf`, typeset in LaTeX from `report.tex`) and the R code I used for the analysis (`code/`). The reports combine data analysis on real datasets with short proofs and derivations.

| # | Topics | Data |
|---|--------|------|
| [EX01](EX01-kmeans-olive-oil-boston/report.pdf) | K-means, effect of scaling, K-means++ initialisation | Olive oil, Boston housing |
| [EX02](EX02-gap-statistic-number-of-clusters/report.pdf) | Estimating K: gap statistic, simulation study, proof on K-means criteria | Artificial data, Vowels |
| [EX03](EX03-dissimilarities-gower-pam/report.pdf) | Gower, simple matching, Jaccard and Mahalanobis dissimilarities; metric properties; MDS and PAM | US election survey |
| [EX04](EX04-mds-rand-index-hierarchical/report.pdf) | Genetic distances and MDS, (adjusted) Rand index, linkage methods vs. PAM | Bees genetic data |
| [EX05](EX05-hierarchical-dbscan-finches-vowels/report.pdf) | Ward's method, pairwise form of the K-means criterion, DBSCAN | Darwin's finches, Vowels |
| [EX06](EX06-gaussian-mixtures-glass-breast-cancer/report.pdf) | Gaussian mixture models with `mclust`, BIC model selection, EM M-step derivation | Glass splinters, breast cancer |
| [EX07](EX07-mixtures-noise-big-data-stars/report.pdf) | Mixtures with a noise component, big-data strategy of Fraley et al. (2005), parameter counts | Stars (5000 objects) |
| [EX08](EX08-latent-class-functional-data/report.pdf) | Latent class clustering (`poLCA`, `fpc::flexmixedruns`), heatmaps, B-splines, functional residuals | US election survey, COVID-19 curves |
| [EX09](EX09-functional-clustering-robust-statistics/report.pdf) | Functional clustering with B-spline bases, influence function and breakdown point, robust regression | Phonemes, aircraft data |

## Notes

- The datasets and exercise sheets belong to the course and are not included. To rerun a script, place the corresponding data file in the working directory.
- Main R packages: `cluster`, `fpc`, `mclust`, `dbscan`, `prabclus`, `poLCA`, `fda`, `funFEM`, `robustbase`.
- The R code for EX07 was not kept; only the report is available.

Chi Zhang
