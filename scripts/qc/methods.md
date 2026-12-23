## Reading this report

The earliest configured time is baseline. Input is a separate observation. Each sample's denominator N is its matched total. Frequency is count/N. Logs use log2((count+p)/N), with no adjustment to N. Changes subtract the same construct and replicate's baseline log. Only baseline coverage gates changes. Later zeros stay. Control trajectories keep all observations with coverage flags. See run_parameters.json for thresholds, design, p, software and input hashes.

## Similarity

CLR subtracts the within-sample mean of ln(count+p). PCA centers features without scaling. Paired fits intersect baseline masks across samples. Average linkage uses 1 minus Spearman or Euclidean distance on CLR or changes. Grouping reports separate between-group shares of total squared distance to the centroid. These are descriptive, unadjusted for number of levels. Nearest neighbor agreement excludes self. Technical correlations use Spearman. Log sensitivity compares all intersample distances by rank.

## Reproducibility

Spearman uses average ranks. Within a sample log normalization preserves frequency ranks. Pearson uses log frequencies or changes. Pairs use common eligible entries. Undefined correlations (constant or fewer than three features) are NA. Difference is left minus right. MAD is unscaled median absolute deviation from the median. No missing biological values are filled.

For two references A and B, C averages their changes. D sums counts and depths within label at each time before adding p once per numerator. Both baseline thresholds apply even to A and B. Subtraction also requires test baseline eligibility. Sign flips count strictly opposite signs. Independent comparisons use different replicate labels. Equal labels do not establish pairing. Cross-series strata use minimum baseline count with lower bounds 0, 10, 30 and 100.

## DNA and controls

Initial dominance means at least 80% of a detected peptide from one encoding. Missing means any expected encoding undetected. DNA uses the same matched N. Each pair requires both DNA baselines. Range equals largest absolute difference. SD uses n−1. By-depth bins use minimum eligible baseline with edges 5, 10, 20, 50 and 100. Omission keeps N and requires remaining baseline counts to pass the peptide threshold. Summaries give absolute shifts. Controls use adjusted fold 2^change and unadjusted raw_fold where defined. Discrimination divides positive fold by negative fold. Exceptions include ties.

Full results additionally include compressed loading, reference estimate, representation and variation tables when available. Figures and summaries are descriptive. No replicate or encoding is excluded from production.
