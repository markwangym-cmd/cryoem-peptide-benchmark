# Map-level comparisons

For alignment, use only atoms assigned to a polypeptide entity in the deposited mmCIF. The raw archive includes a ligand atom named CA in each of 28KR (palmitate), 21LJ (free glycine) and 9JBT (free phenylalanine). Filtering by entity keeps modified polymer residues and excludes these three ligand atoms from the reference length. Experimental coordinates serve only as scoring references.

The primary endpoint is the whole-complex US-align TM-score normalized by experimental reference length after five cycles of Phenix refinement. Freeze eligibility, sampling order and map/coordinate checksums before inspecting performance. Keep one map per independent target family or conformational series. Report previously inspected pilot cases separately. Secondary descriptive endpoints include coverage, aligned RMSD and map correlation. Evaluate peptide recovery only for structures containing a resolved peptide.

Compare methods on the same maps. Report the median of the paired differences and counts of wins, losses and ties. Apply a two-sided exact sign test to nonzero differences. Under the null each independent, non-tied comparison has an equal chance of favoring either method. Report raw and Holm-adjusted p-values across all method pairs at 0.05. Five methods give ten comparisons. Use the same score precision across methods. Report technical failures and success rates for every method. For comparisons of structural scores, report the common complete-case set, count and reasons for attrition, alongside the full frozen cohort. Record missing runs as missing. The software requires all requested methods on every ID in the supplied analysis set.

Before any expanded-cohort comparison scores were available, inspection of the historical 10EQ template revealed an internal isoform gap at Tyr375. Both template-assisted programs collapse that gap internally. Keep all original entries and evaluate 10EQ with the partial template in a sensitivity analysis. For the primary analysis, prospectively add the next independent map with a suitable template under the original eligibility and ranking rule and omit 10EQ. Use 15 primary maps for ten pairwise comparisons. Analyze the full panel including 10EQ as a separate sensitivity analysis, with its own ten adjusted p-values. Report both sets; primary claims use the former. Keep original and reserve manifests intact.

With two independent maps the smallest possible two-sided sign-test p-value is 0.50. All six pilot Holm-adjusted p-values are 1.00. The pilot cannot establish a general ranking or equivalence.

Run from this directory:

```sh
python3 compare_maps.py ../../submission/code/baseline_scores.json --methods MICA 'EModelX(+AF)' ModelAngelo CryoAtom --cohort pilot_ids.txt
```

[Demšar (2006), Statistical Comparisons of Classifiers over Multiple Data Sets](https://jmlr.org/papers/v7/demsar06a.html)
