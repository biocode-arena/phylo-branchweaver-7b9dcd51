# BranchWeaver 0.1.0

## Algorithm

BranchWeaver is an original C++ CPU implementation of distance initialization and likelihood-based tree search. No competing phylogeny executable or implementation is called, linked, or included. The protein tables contain published numerical model parameters.

### Initialization

Bit planes and population counts give pairwise overlap, differences, and DNA transition counts. DNA distances use a Kimura two-parameter correction. Protein distances use an equal-input correction with the mean of the two observed amino-acid frequency vectors. Saturated comparisons are bounded. Pairs without adequate overlap receive a finite fallback distance. Each annotated locus contributes equally to the initial distance average.

A BioNJ-style procedure uses distance-based variances, with nonnegative reduced distances and branches. For larger inputs, sorted distance rows retain immutable cluster identifiers. A conservative bound using the largest current row sum skips candidates that cannot improve the join criterion. This searches the implemented criterion exactly; it is not a fixed shortlist. Small inputs use a direct scan. Balanced clade-distance averages then support up to twelve rounds of minimum-evolution NNI refinement. Batched changes are checked against the Pauplin objective, with a single-move fallback.

### Likelihood and topology

DNA uses empirical frequencies and a fitted six-exchangeability GTR model. Proteins start with LG and empirical frequencies. For protein inputs with at most 1,000 taxa, LG, WAG and JTT-DCMut are compared on the current topology with branch fitting; inputs of at most 300 taxa also receive local gamma-shape fitting during this comparison. Each locus can select a different model. This limited comparison is not an exhaustive model search.

The normal likelihood integrates four discrete-gamma rate categories. Category means are precomputed for a shape grid from 0.12 to 100, plus an explicit constant-rate limit. A local Jacobi eigensolver diagonalizes each reversible rate matrix. Directed conditional likelihoods use float state vectors and double log scaling, separately for each site/category. Spectral edge coefficients provide analytic branch-length derivatives. Branch optimization uses bounded Newton steps and backtracking. DNA exchangeabilities use finite-difference proposals in log space, accepting improvements.

NNI alternatives optimize local central and pendant branches. Candidate evaluations run in parallel, and sufficiently separated moves are applied together. Single-locus batches are checked against complete likelihood. At most 24 NNI rounds are attempted, normally stopping after two unchanged rounds. Single-locus inputs with at most 300 taxa also receive a bounded radius-four subtree-prune-and-regraft search. For at most 500 taxa, a second start uses fitted-model pairwise distances; the higher fitted likelihood is retained.

Pruning parallelism assigns site blocks to workers across a whole tree traversal. Transition matrices are shared when their cache fits within 256 MiB. Otherwise, node-wise pruning limits that additional allocation.

### Large alignments and loci

Protein inputs with at least 1,200 taxa and DNA inputs with at least 2,500 taxa use an assigned-site-rate approximation. Each pattern selects the best of four rate categories; assignments are updated during search. This is a different objective from a gamma mixture, so their likelihood values must not be compared directly. It reduces conditional-likelihood storage per site fourfold.

Patterns are compressed separately within loci. Deterministic column sampling, when necessary, limits the directed-likelihood cache to approximately the smaller of 8 GiB and half the detected available memory/cgroup limit. Additional column ceilings are 12,000 for up to 500 taxa, 6,000 for 501–2,000 taxa, and 6,000 assigned-rate or 3,000 mixture sites for larger inputs. Sampling weights retain each locus's original site count. Initial distances and frequency estimates use all columns.

Multilocus inference has separate frequencies, models, gamma shapes and branch lengths for each locus on one shared topology. For each NNI, all three alternatives are evaluated within every locus. The three log likelihoods are converted to normalized likelihood weights, and these are summed with equal locus weight. A long locus therefore does not dominate solely through its length. No individual gene trees are emitted. Output branch lengths are arithmetic means of locus-specific lengths.

## Workflow

Build and run:

```bash
bash treebuild/build.sh
bash treebuild/run.sh msa.fasta out.nwk 8
```

Inputs are an aligned FASTA path, a Newick output path, and a positive thread count. DNA/protein type is detected from the alphabet. Optional `loci.tsv` beside the FASTA is parsed as a locus name and two one-based inclusive coordinates. Coordinates are validated and overlaps rejected. Unannotated intervals become additional partitions. Full FASTA headers, case and UTF-8 bytes are preserved with Newick quoting and doubled apostrophes. Empty or duplicate headers are rejected. IUPAC DNA ambiguities and protein B/Z/J have compatible-state likelihoods; gaps and unknown states are missing observations.

| File | Actual role |
|---|---|
| `run.sh` | Three-argument entry point, build check, OpenMP thread count. |
| `build.sh` | Offline g++ C++17/OpenMP compilation; atomic executable replacement. |
| `main.cpp` | Tree representation, bit-packed distances, joining, orchestration, Newick output. |
| `input.hpp` | FASTA/locus parsing, model loading, memory estimate, sampling and pattern compression. |
| `bme.hpp` | Balanced clade averages and minimum-evolution refinement. |
| `ml.hpp` | Eigensolver, pruning, branch/model fitting, NNI, SPR, locus voting and rate assignments. |
| `rates.hpp` | Discrete-gamma means computed using incomplete-gamma functions. |
| `lg.txt`, `wag.txt`, `jttdcmut.txt` | Published exchangeabilities in ARNDCQEGHILKMFPSTWYV order. |
| `check_splits.py` | Development-only standard-library unrooted split scorer. |
| `check_likelihood.py` | Development-only independent NumPy/SciPy single-model likelihood check. |
| `tool.json` | Name, version, CPU DNA and CPU protein profiles. |

Runtime needs no Python packages, network, GPU, external phylogeny program or model download. Build requires g++ with OpenMP. One provisional distance tree is written before likelihood refinement and replaced by the final tree. Progress goes to stderr. Search stages check an internal 2,700-second wall-time budget with reserve time; executing stages are not forcibly interrupted. Ordinary runs stop at convergence much earlier.

## References

- Gascuel O. (1997). BIONJ: an improved version of the NJ algorithm based on a simple model of sequence data. *Molecular Biology and Evolution* 14:685–695. https://doi.org/10.1093/oxfordjournals.molbev.a025808
- Pauplin Y. (2000). Direct calculation of a tree length using a distance matrix. *Journal of Molecular Evolution* 51:41–47. https://doi.org/10.1007/s002390010065
- Felsenstein J. (1981). Evolutionary trees from DNA sequences: a maximum likelihood approach. *Journal of Molecular Evolution* 17:368–376. https://doi.org/10.1007/BF01734359
- Yang Z. (1994). Maximum likelihood phylogenetic estimation from DNA sequences with variable rates over sites: approximate methods. *Journal of Molecular Evolution* 39:306–314.
- Le SQ, Gascuel O. (2008). An improved general amino acid replacement matrix. *Molecular Biology and Evolution* 25:1307–1320. https://doi.org/10.1093/molbev/msn067
- Whelan S, Goldman N. (2001). A general empirical model of protein evolution derived from multiple protein families using a maximum-likelihood approach. *Molecular Biology and Evolution* 18:691–699. https://doi.org/10.1093/oxfordjournals.molbev.a003851
- Kosiol C, Goldman N. (2005). Different versions of the Dayhoff rate matrix. *Molecular Biology and Evolution* 22:193–199. https://doi.org/10.1093/molbev/msi005
- Model parameter tables: https://giphy.pasteur.fr/empirical-models-of-amino-acid-substitution/LG.dat , https://giphy.pasteur.fr/empirical-models-of-amino-acid-substitution/WAG.dat , https://giphy.pasteur.fr/empirical-models-of-amino-acid-substitution/DCMut-JTT.dat . These are numerical parameters, not implementations. The LG values were initially consulted at https://bioinformatics.stackexchange.com/questions/14508/amino-acids-substitution-probability .

## Development results

Only the supplied `../dev/mini/msa.fasta` and its allowed development truth `../dev/mini/true.nwk` were used to measure phylogenetic accuracy. This is a 60-taxon, 800-column DNA alignment with 57 true nontrivial unrooted splits. The required four-taxon, six-site protein example was used for partition/interface checks. Name tests changed only its headers. One-, two- and three-taxon tests used subsets of the supplied DNA alignment. No other biological test alignment was downloaded or generated.

### Measured progression

These are measurements of successive development versions, not comparisons with reference programs. Wall times include the entry point and input preparation and exclude a prior explicit build.

| Development version / mode | Threads | True splits | Recall | Wall seconds |
|---|---:|---:|---:|---:|
| Initial distance-only version with Python input preparation | 8 | 39/57 | 0.684211 | 0.57 |
| First gamma-mixture refinement, repeated run | 8 | 52/57 | 0.912281 | 5.80 |
| Native C++, balanced-distance initialization, single-start mixture | 8 | 52/57 | 0.912281 | 5.65 |
| Assigned-rate experiment, single start | 8 | 52/57 | 0.912281 | 2.43 |
| Full two-start search before site-block pruning | 1 | 52/57 | 0.912281 | 22.17 |
| Same full two-start search | 8 | 52/57 | 0.912281 | 10.55 |
| Site-block pruning, single-start mixture | 8 | 52/57 | 0.912281 | 3.23 |
| Final source, full two-start search | 8 | 52/57 | 0.912281 | 6.10 |

The one/eight-thread full runs produced byte-identical Newick files. Their maximum resident sets were 23,020 and 27,212 KiB, respectively. The eight-thread full run used 25.59 user and 0.44 system CPU seconds. Site-block pruning preserved the earlier single-start Newick byte for byte. A lower-spin OpenMP experiment took 3.69 seconds for the same single-start mixture and was not adopted.

The final full run used 32.00 user and 0.41 system CPU seconds, with a maximum resident set of 27,284 KiB. It recovered 52 of 57 splits, with unrooted Robinson–Foulds distance 10. The final source also avoids recomputing other loci's edge exponentials during an individual locus's branch optimization, and uses compiler SIMD reductions in positive pruning dot products. No large-alignment speedup was measured for those changes.

Exact development commands included:

```bash
bash treebuild/build.sh
/usr/bin/time -p bash treebuild/run.sh ../dev/mini/msa.fasta dev-results/baseline.nwk 8
/usr/bin/time -p bash treebuild/run.sh ../dev/mini/msa.fasta dev-results/ml1-repeat.nwk 8
BRANCHWEAVER_SINGLE_START=1 /usr/bin/time -p bash treebuild/run.sh ../dev/mini/msa.fasta dev-results/bme-ml.nwk 8
BRANCHWEAVER_CAT=1 BRANCHWEAVER_SINGLE_START=1 /usr/bin/time -p bash treebuild/run.sh ../dev/mini/msa.fasta dev-results/cat.nwk 8
/usr/bin/time -v bash treebuild/run.sh ../dev/mini/msa.fasta dev-results/full-one-thread.nwk 1
/usr/bin/time -v bash treebuild/run.sh ../dev/mini/msa.fasta dev-results/full-eight-threads.nwk 8
BRANCHWEAVER_SINGLE_START=1 BRANCHWEAVER_TIMING=1 /usr/bin/time -p bash treebuild/run.sh ../dev/mini/msa.fasta dev-results/tiled.nwk 8
python3 treebuild/check_splits.py ../dev/mini/true.nwk dev-results/full-eight-threads.nwk
cmp dev-results/full-one-thread.nwk dev-results/full-eight-threads.nwk
OMP_WAIT_POLICY=PASSIVE GOMP_SPINCOUNT=1000 BRANCHWEAVER_SINGLE_START=1 BRANCHWEAVER_TIMING=1 /usr/bin/time -v bash treebuild/run.sh ../dev/mini/msa.fasta dev-results/passive.nwk 8
/usr/bin/time -v bash treebuild/run.sh ../dev/mini/msa.fasta dev-results/release-simd.nwk 8
python3 treebuild/check_splits.py ../dev/mini/true.nwk dev-results/release-simd.nwk
```

Early commands refer to their earlier source versions. Current development switches include `BRANCHWEAVER_DISTANCE_ONLY=1`, `BRANCHWEAVER_NO_BME=1`, `BRANCHWEAVER_SINGLE_START=1`, `BRANCHWEAVER_CAT=1`, and `BRANCHWEAVER_GAMMA=1`; official use needs only the three arguments.

Scalar/bit-packed DNA distances and direct/sorted-row joining produced identical mini trees. The required protein partition example completed in 0.08 seconds after protein-model selection was added, preserved all four names once, and returned `a,b | c,d`. Both mixture and assigned-rate modes passed. Header checks preserved `a` and `A` as distinct taxa, plus apostrophes, spaces, punctuation and Unicode. AddressSanitizer/UndefinedBehaviorSanitizer found no errors in the tested mini run:

```bash
g++ -O1 -g -std=c++17 -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer treebuild/main.cpp -o dev-results/branchweaver-asan
BRANCHWEAVER_SINGLE_START=1 ASAN_OPTIONS=detect_leaks=1 dev-results/branchweaver-asan ../dev/mini/msa.fasta dev-results/asan-mini.nwk 2
```

An independent SciPy evaluation gave log likelihood -39429.58650522322 for the native single-start tree, consistent with the C++ diagnostic rounded to -39429.6:

```bash
BRANCHWEAVER_SINGLE_START=1 BRANCHWEAVER_DUMP_MODEL=dev-results/native-model.json bash treebuild/run.sh ../dev/mini/msa.fasta dev-results/native.nwk 8
OPENBLAS_NUM_THREADS=1 python3 treebuild/check_likelihood.py ../dev/mini/msa.fasta dev-results/native.nwk dev-results/native-model.json
```

The required partition check used the official three arguments:

```bash
tmp=$(mktemp -d ./dev-results/partition.XXXXXX)
printf '>a\nMDKLWQ\n>b\nMEKLWQ\n>c\nFHNIYA\n>d\nFHNVYA\n' > "$tmp/msa.fasta"
printf 'locus\tstart\tend\np1\t1\t3\np2\t4\t6\n' > "$tmp/loci.tsv"
bash treebuild/run.sh "$tmp/msa.fasta" "$tmp/out.nwk" 1
```

The last run of this partition example with the final source reported 0.0556 seconds internally, retained the `a,b | c,d` split, and selected JTT-DCMut and LG for its two loci. Its fitted log likelihood was -30.5632. These six sites check the interface and numerical path; they do not measure protein phylogenetic accuracy.

For an independent 20-state numerical check, the same six-site example was copied into a directory without `loci.tsv`. The final source selected WAG and constant rates. SciPy's matrix-exponential pruning calculation gave -38.925910427026665, agreeing with the C++ diagnostic -38.9259. The exact commands were:

```bash
mkdir -p dev-results/single-protein
cp dev-results/partition.Ml4TVi/msa.fasta dev-results/single-protein/msa.fasta
BRANCHWEAVER_DUMP_MODEL=dev-results/protein-simd-model.json bash treebuild/run.sh dev-results/single-protein/msa.fasta dev-results/single-protein/simd.nwk 1
OPENBLAS_NUM_THREADS=1 python3 treebuild/check_likelihood.py dev-results/single-protein/msa.fasta dev-results/single-protein/simd.nwk dev-results/protein-simd-model.json
bash treebuild/run.sh dev-results/partition.Ml4TVi/msa.fasta dev-results/partition.Ml4TVi/simd.nwk 1
```

The final source passed AddressSanitizer and UndefinedBehaviorSanitizer on both rate modes of the required two-locus protein example. A preceding source version also passed both modes on the full mini alignment, recovering 52/57 splits in each. Model tables are copied beside the standalone diagnostic executable because that executable resolves them relative to its own location:

```bash
cp treebuild/lg.txt treebuild/wag.txt treebuild/jttdcmut.txt dev-results/
g++ -O1 -std=c++17 -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer treebuild/main.cpp -o dev-results/branchweaver-asan-vector
ASAN_OPTIONS=detect_leaks=1 dev-results/branchweaver-asan-vector dev-results/partition.Ml4TVi/msa.fasta dev-results/partition.Ml4TVi/asan-vector.nwk 2
BRANCHWEAVER_CAT=1 ASAN_OPTIONS=detect_leaks=1 dev-results/branchweaver-asan-vector dev-results/partition.Ml4TVi/msa.fasta dev-results/partition.Ml4TVi/asan-vector-cat.nwk 2
```

All inference timings above used already compiled executables. Compilation succeeded locally; build time was not separately benchmarked because the build has a separate allowance.

Protein accuracy, multilocus backbone accuracy, focal quartet recovery, empirical taxon-group recovery, and thousand-taxon runtime/memory were not measured: the supplied development set has no corresponding alignments or scoring definitions. No reference-tool comparison was measured because those programs were unavailable and prohibited for submission use. No claim of beating a reference tool is made. The table reports split recall, not an official panel score.

## Limits

Search is heuristic and does not guarantee a global likelihood optimum or the generating topology. Models are stationary within loci; convergent composition, extreme saturation, model misspecification and short internodes can mislead them. Equal-locus local votes and unlinked branch lengths are not a full multispecies-coalescent analysis and can depend on the starting topology.

Distance storage and balanced refinement require quadratic memory; joining retains a cubic worst case. The likelihood-cache target is not a total process memory limit: alignment storage, transition matrices, distance stages and working buffers are additional. Sampling can lose weak signal. Assigned rates trade model fidelity for memory and speed. The finite shape grid, approximate branch range of 1e-6 to 10, and bounded searches are further limits.

Alphabet detection cannot distinguish a protein made entirely of DNA/IUPAC letters from DNA without external type metadata. Gaps are missing observations, not an indel model. Entirely unobserved taxa lack placement evidence. Duplicate full headers are rejected. Only CPU DNA/protein execution is supported. Large-input deadline behavior and use of the extra time available to four-hour cases were not benchmarked locally.
