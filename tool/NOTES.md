# CrownWeave 0.1.0

CrownWeave infers one partition of the input proteins at the root of the sampled genomes. It uses the genome boundaries in the archive. It does not require a species tree, gene coordinates, a reference database or annotations.

## Algorithm

### Homology search

Each regular tar member is a genome. The parser keeps the first FASTA header token verbatim and converts residues to integer codes. U is treated as C, unknown letters are mismatches, and gaps and stop characters are skipped. Each residue gets a small penalty based on how often it recurs and its mean substitution score against the surrounding 24 residues. The penalty discourages matches caused by biased composition. Strongly biased positions and unknowns interrupt search words.

The main index uses spaced words over 14 residue classes. For example, I and V share a code, as do D and E. The weight increases from 4 to 9 as more residues are indexed. A multiplicative hash splits the occurrences into buckets. A fingerprint filters collisions and excessively frequent buckets are skipped. A candidate seed needs support from nearby identities in a 32-residue window, with an exception for very short proteins. Ungapped extension in both directions stops after a score drop greater than 14. The best segment encountered for a pair supplies an anchor.

Each query retains a bounded list of candidates per block, ranked by ungapped score with a target length correction. Some alignment slots are reserved for different genomes when one large family dominates. A strong nearly complete ungapped segment can be used directly. Other matches use a banded affine-gap extension on both sides of the anchor. It uses BLOSUM62 with the local penalties, gap cost 10 plus gap length, and 32 or 64 cells per row. Weaker anchors get the wider band. A score drop test every 16 rows ends unproductive extensions. On AVX2 CPUs the recurrence uses 16-bit lanes and horizontal prefix maxima. There is a scalar implementation for longer extensions and for builds without AVX2.

The similarity is the alignment score divided by the geometric mean of the two unpenalized self scores. Coverage is the geometric mean of the two aligned fractions. A separate raw score filter increases logarithmically with the product of the lengths and the number of search representatives. These are heuristic scores. No calibrated significance level is claimed.

When the primary weight exceeds four, proteins with few strong cross-genome matches get a second search with an alternate pattern. Only these sparse queries are indexed, but they can match any representative. A final local search checks up to three missing neighbors per low-degree vertex by following two graph edges and aligning the endpoints using a more sensitive three-letter seed. It only adds edges with direct sequence evidence.

### From matches to groups

For each endpoint, the program ranks the edge by similarity times (0.82 + 0.18 × coverage) and divides that rank by the best rank to the opposite genome. The lower quartile of a protein's best cross-genome ranks provides a second scale for detecting unusually weak links. Mean dissimilarities of near-reciprocal matches give sparse genome distances. The 78th percentile of well-sampled distances estimates the divergence across the panel. This estimate sets a stricter match floor for closely related panels.

First, a union-find pass takes high-ranking near-reciprocal hits in decreasing order. It keeps at most one protein per genome in each initial group. Conflicting matches to different copies in multiple third genomes can veto a link. This guards against spurious reciprocal hits after complementary losses. Weak bridges between established groups are deferred.

The second pass compares whole groups. For groups with disjoint genomes it tests reciprocal support, link strength relative to each protein's other hits, coverage and how many genomes contribute evidence. For overlapping groups, it estimates the breadth of the shared genomes by two sweeps over their distances. Two copies retained across much of the panel's divergence favor separate ancestral genes. A duplicate confined to close relatives can instead have a strong match inside that lineage and competitive matches to the same family in more distant genomes. The tests also consider the fraction of a shorter sequence that aligns, to accommodate fragments. The program accepts disjoint proposals in descending confidence order and recomputes evidence after merging, for up to 16 rounds. Every protein starts as its own group, so proteins without accepted links remain singletons.

### Scaling

For 24 or more genomes, the program first sketches up to 40 low-hash spaced words of weight nine per protein. Length-compatible candidates from earlier genomes are aligned and compete for assignment to a search representative. Assignment needs similarity at least 0.68 and coverage at least 0.83. A representative can receive only one protein from each genome, and its total membership is capped. The actual scored links are kept for grouping. This stage thins the index without removing proteins from the output universe.

The index is built in blocks of approximately 48 million residues or a million representatives, whichever comes first. Later queries scan each earlier block. This trades repeated scans for bounded index space. Each query retains at most 64 outgoing matches from the first search and 24 from the second. Incoming degrees can be higher. The program stores sparse edges, per-protein adjacency lists and observed genome comparisons. It does not align every protein pair or allocate a protein-by-protein matrix. OpenMP uses the requested CPU thread limit. All scoring and grouping run on the CPU.

## Workflow

Run the following from the parent of the tool directory. The build writes its executable inside the copy of the tool.

```sh
orthologs/build.sh
orthologs/run.sh ../dev/mini/proteomes.tar orthogroups.tsv 8
```

1. `build.sh` builds `main.cpp` with C++20, OpenMP and native CPU instructions. `run.sh` takes the tar path, output path and thread count and launches the executable. It can also build a missing executable.
2. `data.h` reads the uncompressed tar directly and supplies protein records and substitution scores. `align.h` computes bias penalties and extends anchors.
3. `search.h` builds and queries the word index. `represent.h` handles representative selection. `support.h` constructs adjacency lists and tests missing links.
4. `group.h` estimates genome distances, ranks matches and makes the partition. `main.cpp` writes one headerless group ID and protein ID pair per line, separated by a tab. The group ID is based on a surviving internal record index. The file follows input order. Progress messages go to standard error.
5. `tool.json` declares the CPU protein profile. The tool itself never reads the scorer, IDs list or development truth.

## References

No outside research papers, code or web resources were consulted during development. The substitution scores use the standard BLOSUM62 matrix of S. Henikoff and J. G. Henikoff. The search, affine-gap recurrence, ranking and partitioning code were written for this submission. The task description, supplied FASTA archive and official scoring module defined the interface and checks.

## Development results

The only measured dataset was `../dev/mini`. It contains 626 proteins from six genomes and 100 scored families. The truth was used to inspect errors and refine heuristics. These results are in-sample.

| Development stage | Weighted precision | Weighted recall | Weighted F1 | Exact families |
| --- | ---: | ---: | ---: | ---: |
| Initial banded search and greedy overlap rule | 1.0000 | 0.9478 | 0.9732 | 89 |
| Reciprocal cores and group comparison, narrower band | 1.0000 | 0.9936 | 0.9968 | 98 |
| Final clean build | 1.0000 | 1.0000 | 1.0000 | 100 |

The initial eight-thread run took 0.1594 s. The wider band helped with weak alignments. Searching sparse neighborhoods separately reduced the need for short words in the main search. The final run produced 100 groups, with weighted TP 313, FP 0 and FN 0. An eight-thread invocation under GNU time measured 0.02 s at its displayed precision and maximum RSS 10,872 KiB.

| Threads | Runs | Minimum (s) | Median (s) | Maximum (s) |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 7 | 0.08673 | 0.08767 | 0.08812 |
| 8 | 7 | 0.02388 | 0.02723 | 0.02997 |

All 14 repeated outputs were byte-identical to the clean run. Times include subprocess launch, reading the archive, indexing, search, grouping and writing. They exclude compilation and the scorer. At these durations, scheduling and startup time affect results.

### Commands

These commands were run from `work/`. The clean build was made from the submission sources before adding this report.

```sh
mkdir -p clean
cp -R orthologs clean/
clean/orthologs/build.sh
/usr/bin/time -f 'elapsed=%e maxrss_kib=%M' clean/orthologs/run.sh ../dev/mini/proteomes.tar orthogroups.tsv 8
python - <<'PY'
import runpy
from pathlib import Path
score_run = runpy.run_path("../score.py")["score_run"]
dev = Path("../dev/mini")
print(score_run(dev, Path("orthogroups.tsv"), dev, None))
PY
python - <<'PY'
import runpy, statistics, subprocess, time
from pathlib import Path
score_run = runpy.run_path("../score.py")["score_run"]
dev = Path("../dev/mini")
base = Path("orthogroups.tsv").read_bytes()
for threads in (1, 8):
    times = []
    for i in range(7):
        out = Path("repeat.tsv")
        t = time.perf_counter()
        subprocess.run(["clean/orthologs/run.sh", str(dev/"proteomes.tar"), str(out), str(threads)], check=True, stderr=subprocess.DEVNULL)
        times.append(time.perf_counter()-t)
        assert out.read_bytes() == base
        assert score_run(dev, out, dev, None)["weighted_pair_f1"] == 1
    print(threads, min(times), statistics.median(times), max(times))
PY
```

The early versions were measured with `orthologs/build.sh && python test.py base.tsv` and `orthologs/build.sh && python test.py core.tsv 4`. The temporary driver was outside the submission. Its timing and scoring code was as follows.

```python
import runpy, sys, subprocess, time, resource
from pathlib import Path
score_run=runpy.run_path('../score.py')['score_run']
dev=Path('../dev/mini')
out=Path(sys.argv[1] if len(sys.argv)>1 else 'orthogroups.tsv')
t=time.perf_counter()
subprocess.run(['orthologs/run.sh',str(dev/'proteomes.tar'),str(out),sys.argv[2] if len(sys.argv)>2 else '8'],check=True)
print(time.perf_counter()-t, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
print(score_run(dev,out,dev,None))
```

The scalar build and the address and undefined-behavior sanitizer build also gave identical partitions. The sanitizer run emitted no diagnostics.

```sh
orthologs/build.sh && python test.py optimized.tsv 8
g++ -Wall -Wextra -Wpedantic -std=c++20 -O3 -fopenmp -mno-avx2 orthologs/main.cpp -o scalar
./scalar ../dev/mini/proteomes.tar scalar.tsv 4
cmp optimized.tsv scalar.tsv
g++ -g -O1 -fno-omit-frame-pointer -fsanitize=address,undefined -march=native -std=c++20 -fopenmp orthologs/main.cpp -o verify
OMP_WAIT_POLICY=PASSIVE ./verify ../dev/mini/proteomes.tar checked.tsv 8
cmp checked.tsv orthogroups.tsv
```

### Exercising the many-genome path

I ran `bash check_large_path.sh` with the contents below. This diagnostic changed a temporary copy only, forcing the representation stage on six genomes, reducing the block target to 105,000 residues and varying the primary word weight. It selected 448 representatives. Each of the five settings reached 1.0 weighted F1 and 100 exact families on mini. This checks the mechanics of multiple blocks and thinning on the supplied proteins. It does not measure throughput or accuracy on a genuinely large collection.

```bash
set -e
mkdir -p blocks
cp orthologs/*.{h,cpp} blocks/
sed -i 's/genomes<24/genomes<1/' blocks/represent.h
sed -i 's/    size_t first=edges.size();/    if(getenv("SEED")) k=atoi(getenv("SEED")); size_t first=edges.size();/;s/48000000/105000/g' blocks/search.h
g++ -std=c++20 -O3 -march=native -fopenmp blocks/main.cpp -o blocks/trial
python - <<'PY'
import os, subprocess, runpy
from pathlib import Path
score_run=runpy.run_path('../score.py')['score_run']
dev=Path('../dev/mini')
for k in range(4,9):
    out=Path(f'blocks{k}.tsv')
    subprocess.run(['blocks/trial',str(dev/'proteomes.tar'),str(out),'4'],env=dict(os.environ,SEED=str(k),OMP_WAIT_POLICY='PASSIVE'),check=True)
    d=score_run(dev,out,dev,None)
    print(k,d['weighted_pair_f1'],d['reference_families_exact'])
PY
```

## Limits

- The divergence estimate is a proxy for the root. Unbalanced sampling, gene transfer, differential loss, rapid evolution after duplication and missing genomes can all change the inferred timing of a duplication.
- Short fragments, repeated domains, low complexity and long indels can cause missed or misleading alignments. The finite seed and alignment bands trade sensitivity for runtime. Representative selection and neighbor limits can hide alternatives in large families.
- Memory grows with the sequences, representative sketches and retained edges. The block limit applies to the index only. Very large or divergent collections require more block scans. Protein indices, lengths and edge indices are signed 32-bit integers.
- The six-genome input cannot measure scaling to hundreds of genomes. No full-proteome or hidden-set accuracy, time or memory was measured because those inputs were unavailable. Comparisons with other tools were not measured because the benchmark runs them separately. No GPU was allocated or used.
