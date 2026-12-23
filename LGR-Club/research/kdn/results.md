# Paired peeling results

Each cell is the median update time in ms over five processes. Lower is faster. The last column is the fraction of unequal-shell bit tests retained when both parent bounds are used instead of the base filter alone.

| Graph | k | directed | half | batch | pull | forward | cone | cone / forward tests |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| football | 3 | 0.801 | 0.609 | 0.605 | 0.797 | 0.757 | 0.769 | 100.0% |
| jazz | 3 | 5.005 | 3.248 | 3.245 | 3.188 | 2.747 | 2.782 | 100.0% |
| celegansneural | 3 | 5.064 | 3.528 | 3.534 | 2.032 | 3.197 | 3.025 | 100.0% |
| netscience | 3 | 1.346 | 1.117 | 0.933 | 1.232 | 1.089 | 1.104 | 100.0% |
| power | 3 | 2.710 | 2.531 | 2.512 | 2.803 | 2.757 | 2.757 | 100.0% |
| email | 3 | 11.402 | 8.717 | 8.689 | 10.533 | 9.267 | 9.309 | 100.0% |
| polblogs | 3 | 96.290 | 44.333 | 44.144 | 42.356 | 35.043 | 35.123 | 100.0% |
| hep-th | 3 | 13.487 | 11.084 | 11.097 | 14.422 | 12.313 | 12.355 | 100.0% |
| PGPgiantcompo | 3 | 38.938 | 30.985 | 30.833 | 35.215 | 30.116 | 30.246 | 100.0% |
| football | 4 | 1.701 | 1.412 | 1.156 | 1.402 | 1.165 | 1.177 | 96.0% |
| jazz | 4 | 7.286 | 6.615 | 3.887 | 4.168 | 3.345 | 3.311 | 100.0% |
| celegansneural | 4 | 9.545 | 7.491 | 4.415 | 4.632 | 3.755 | 3.713 | 99.4% |
| netscience | 4 | 2.488 | 2.033 | 1.577 | 2.017 | 1.604 | 1.624 | 77.7% |
| power | 4 | 4.728 | 4.034 | 3.857 | 4.622 | 4.341 | 4.321 | 80.4% |
| email | 4 | 60.520 | 37.831 | 28.403 | 32.140 | 23.963 | 24.060 | 94.9% |
| polblogs | 4 | 330.290 | 216.380 | 68.668 | 69.436 | 55.925 | 55.877 | 99.6% |
| hep-th | 4 | 65.371 | 50.650 | 42.439 | 78.030 | 56.779 | 56.926 | 90.2% |
| PGPgiantcompo | 4 | 231.222 | 160.292 | 122.613 | 172.331 | 126.841 | 125.932 | 91.6% |
| football | 5 | 2.501 | 1.596 | 1.350 | 1.483 | 1.204 | 1.209 | 96.0% |
| jazz | 5 | 4.856 | 7.892 | 4.101 | 3.579 | 3.436 | 3.437 | 100.0% |
| celegansneural | 5 | 12.035 | 8.584 | 4.764 | 4.769 | 3.763 | 3.713 | 99.4% |
| netscience | 5 | 4.091 | 3.025 | 2.162 | 3.010 | 2.166 | 2.122 | 74.9% |
| power | 5 | 8.571 | 6.460 | 5.818 | 7.841 | 6.765 | 6.718 | 73.2% |
| email | 5 | 177.829 | 60.222 | 44.035 | 44.900 | 32.554 | 32.710 | 94.0% |
| polblogs | 5 | 490.332 | 269.962 | 76.643 | 73.137 | 59.046 | 59.260 | 99.6% |
| hep-th | 5 | 315.892 | 159.454 | 127.671 | 238.810 | 158.936 | 158.760 | 87.6% |
| PGPgiantcompo | 5 | 1190.810 | 480.041 | 365.273 | 531.163 | 362.415 | 363.007 | 82.4% |

## Paired ratios

Geometric mean of numerator divided by denominator, with equal weight per graph and k. The last column counts cases with ratio above 1.

| Numerator / denominator | Metric | k=3 | k=4 | k=5 | All | >1 |
|---|---|---:|---:|---:|---:|---:|
| directed / half | sources | 5.817 | 2.535 | 4.108 | 3.927 | 27/27 |
| directed / half | ms | 1.364 | 1.306 | 1.587 | 1.414 | 26/27 |
| half / batch | sources | 1.000 | 4.633 | 4.592 | 2.771 | 18/27 |
| half / batch | ms | 1.023 | 1.465 | 1.546 | 1.323 | 25/27 |
| directed / batch | sources | 5.817 | 11.743 | 18.863 | 10.882 | 27/27 |
| directed / batch | ms | 1.395 | 1.913 | 2.453 | 1.871 | 27/27 |
| pull / forward | bit_queries | 3.565 | 5.646 | 7.475 | 5.319 | 27/27 |
| pull / forward | ms | 1.059 | 1.255 | 1.289 | 1.197 | 26/27 |
| forward / cone | child_bit_queries | 1.000 | 1.089 | 1.123 | 1.069 | 16/27 |
| forward / cone | query_edges | 1.000 | 1.016 | 1.025 | 1.013 | 16/27 |
| forward / cone | ms | 1.000 | 1.001 | 1.003 | 1.001 | 11/27 |
| pull / cone | bit_queries | 3.565 | 5.746 | 7.735 | 5.411 | 27/27 |
| pull / cone | query_edges | 2.761 | 3.214 | 3.519 | 3.149 | 27/27 |
| pull / cone | ms | 1.059 | 1.255 | 1.293 | 1.198 | 26/27 |
| batch / cone | ms | 0.987 | 1.025 | 1.087 | 1.032 | 15/27 |
| directed / cone | ms | 1.377 | 1.961 | 2.668 | 1.931 | 26/27 |
