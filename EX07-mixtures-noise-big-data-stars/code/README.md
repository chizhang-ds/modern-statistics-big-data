# EX07 code

Run from a folder that contains `stars5000.dat` (course data, not included) and a subfolder `work/fit/`.

1. `01_gaussian_mixtures.R`: Gaussian mixtures with `mclust` (G = 1..15, and VVV up to 22) and the starting partitions saved to `work/starts.rds`.
2. `02_fit_t_skewt.R`: one fit per call, `Rscript 02_fit_t_skewt.R <model> <G> <start>`, with model `t`/`tc` (`teigen`, UUUU/UUUC) or `st` (`mixture::stpcm`), and start `gm`, `hc` or `km`.
3. `03_fit_skewt_mixsmsn.R`: skew-t mixtures with `mixsmsn`, `Rscript 03_fit_skewt_mixsmsn.R <G> <start>`.
4. `04_fit_skewt_MGHM.R`: skew-t mixtures with `MixtureMissing::MGHM`, `Rscript 04_fit_skewt_MGHM.R <G> <start> <max_iter>`.
5. `05_best_fits.R`: collects the best BIC for each method and G into `work/best.csv`.
6. `06_gaussian_noise.R` and `07_noise_solution.R`: Gaussian mixtures with a uniform noise component, initialised by `prabclus::NNclean`.
7. `bigMclust.R`: my implementation of the big data method of Fraley, Raftery and Wehrens (2005); `run_bigMclust.R` is a short example.
8. `08_bigMclust_vs_Mclust.R`: compares `bigMclust` with `Mclust` on the full data (time, log-likelihood, BIC, ARI).
9. `09_figures.R`: the figures of the report.

The many single fits in steps 2 to 4 were run in parallel with `xargs`, one line `<model> <G> <start>` per job.
