# Loomfin 0.1.0

## Algorithm

Loomfin assembles paired Illumina reads by overlap, layout and consensus. It tests offsets suggested by exact 10-base matches at the ends of either mate. The best ungapped overlap must score at least 12 after quality-dependent mismatch costs, with a margin of seven over the next candidate. The merger resolves disagreements by quality and removes sequence beyond the inferred insert. Unmerged mates retain their association.

Two hashes into a saturating counter table estimate the depth of sampled canonical 21-mers. Pairs with at least half of their sampled words already at depth 25 are skipped. Counts are updated in input order. For the retained fragments, the assembler indexes minima of hashed canonical 21-mers in sliding windows. It checks the underlying seed sequence and extends matches in either orientation. Alignments ending inside both fragments suggest possible chimeric junctions. Nearby conflicting ends and matches spanning the junction determine where to split. The algorithm keeps the best supported interval. Local base votes correct a substitution only if no aligned neighbor supports the original allele. Strong competing alleles and likely branches are marked for later checks.

A separate index of oriented prefixes finds containments and suffix-prefix overlaps. Each end chooses its highest scoring extension among reads surviving containment removal. Ties favor more overlap, then lower oriented read index. The assembler follows reciprocal choices, resolving base differences by quality. It visits paths from free ends before traversing cycles. A second round realigns contig ends with limited clipping and checks for conflicting alternatives.

Inward-facing unmerged mates with distinct best placements can support shorter sequence overlaps. Their insert length range is estimated from pairs on the same contig. Every join requires actual sequence overlap. The assembler checks for competing branches by aligning other contig ends to the interior of each draft. A match with a long discordant flank can trigger a split.

Fragments below 500 bases are excluded. The final length filter counts bases outside the union of 21-base neighborhoods of branch marks and unknown bases. Loomfin keeps contigs with at least 1,000 such bases. If none qualifies it retains the drafts of at least 500 bases. This choice sacrifices some reference coverage for contiguity and fewer erroneous joins.

## Workflow

Build with `assemble/build.sh` using the supplied GNU C++17 toolchain, OpenMP and the zlib runtime for FASTQ I/O. Run `assemble/run.sh manifest.tsv out.fa threads` on CPU. The launcher builds in its own directory if no executable is present.

* `main.cpp` runs the stages and writes FASTA to the supplied output path. Each header carries a unique ordinal and sequence length.
* `reads.h` reads a TSV with sample, tech and files columns. It resolves two comma-separated R1 and R2 paths relative to the manifest, reads plain or gzip FASTQ, combines overlapping pairs and trims poor ends. Manifest rows are pooled for coassembly.
* `anchors.h` provides minimizers and the depth sketch. `polish.h` indexes reads, extends local matches and performs clipping and quality-aware correction.
* `graph.h` constructs the initial sequences. `join.h` realigns ends. `pairs.h` maps separate mates and checks for supported extensions. `review.h` checks for branches and splits drafts before the length filter in `main.cpp`.

The code uses no random sampling. Parallel workers fill disjoint batches or blocks. Containment flags can only be set, and all graph choices are made in a fixed order after the workers finish.

## References

No external research references were used. I used the supplied task, development reads and reference FASTAs, score.py and its sparse_index dependency. Only the separate evaluation helper uses the scorer's pinned mapper.

## Development results

### Inputs and commands

All runs were in work. The only sequencing data were in `../dev/mini/`, 661,773 pairs and the supplied bacterial reference files. The smoke input was an uncompressed prefix. I used these commands to prepare it, build a separate copy and run checks. I repeated the copy and build after source changes. The optional second and third test arguments select the input directory and number of threads.

```bash
mkdir -p smoke
for i in 1 2; do gzip -dc ../dev/mini/reads_${i}.fastq.gz | head -n 40000 > smoke/reads_${i}.fastq; done
sed 's/\.gz//g' ../dev/mini/manifest.tsv > smoke/manifest.tsv
mkdir -p trial
cp assemble/* trial/
trial/build.sh
# Local wrapper "bash test NAME [DIRECTORY] [THREADS]"
ulimit -v 41943040
export SLURM_TMPDIR="$PWD"
timeout 300 /usr/bin/time -f '%e s wall, %U user, %S sys, %M KiB RSS' trial/run.sh "${2:-../dev/mini}/manifest.tsv" "$1.fa" "${3:-8}"
timeout 150 python3 check.py "$1.fa"
```

### Local scoring and diagnostics

The first smoke run exposed a buffer reset bug at EOF. After the fix `bash test smoke1 smoke 4` gave 7 contigs totaling 4,300 bp in 0.05 s. The official score.score_run on the smoke output failed because the pinned fungal decoy archive was unavailable. Official quality and decoy-adjusted figures remain unmeasured for this reason.

For bacterial-only estimates my separate `check.py` calls score.sparse_index.write_fasta on sorted ../dev/mini/refs/*.fna with reference=True into bacterial.fa, and on the prediction with reference=False into query.fa. It runs the pinned scoring mapper with `-x asm10 -k19 -w100 --secondary=no -g 1000 -r 1000,1000 -t 8 bacterial.fa query.fa`, then score.chain_metrics with the PAF lines, an in-memory sqlite3 connection, total retained query length and the 30,996,159 reference bases. There is no decoy correction. The timings below start after compilation and end before mapping. Peak RSS is from GNU time.

I inspected reads, reference matches, chain breaks, and unmerged insert distances with temporary local helpers. For example, `g++ -O3 -fopenmp stat.cpp -l:libz.so.1 -o stat` and `timeout 90 ./stat ../dev/mini/manifest.tsv > fullstats.txt` located exact runs in the supplied references, and `python3 mate.py` counted distances. I stopped one diagnostic run because it logged each base individually and reran without that logging. I also examined the effect of minimum output length with `timeout 90 python3 threshold.py review2 review3`, reusing the corresponding local PAFs and score.chain_metrics. After testing I grouped helpers and temporary artifacts under dev-runs/ in work, outside the submission. I verified that `timeout 150 python3 dev-runs/check.py released.fa` from work reproduces the final estimates.

### Iterations

The name column gives the argument to `bash test` for each historical source revision. Timings are single observations on the full mini manifest with eight CPU threads. These revisions used a minimum length of 500 bp.

| Name | Change | Wall s | N50 bp | Covered fraction | Gross breaks | Quality |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| baseline | Exact 24-base seed overlaps | 4.78 | 705 | .4271 | 226 | .000191 |
| clean | Local fragment cleanup | 6.40 | 959 | .6033 | 64 | .005855 |
| graph | Sparse prefix index and mismatch scoring | 5.03 | 1053 | .6417 | 110 | .007382 |
| mild | End realignment and milder trimming | 5.44 | 1539 | .7334 | 233 | .015482 |
| limit | Hard clip limits | 5.45 | 1173 | .6941 | 111 | .010053 |
| univ | More conservative correction and junction scoring | 5.53 | 1542 | .7489 | 152 | .018724 |
| pair1 | Support from separate mates | 5.72 | 1565 | .7530 | 154 | .019097 |
| io | Larger anchor windows and overlapping input with merging | 4.06 | 1602 | .7603 | 153 | .020108 |
| norm | Depth sketch | 3.87 | 1604 | .7604 | 157 | .019927 |
| review4 | Check alternate branches | 3.95 | 1527 | .7418 | 89 | .022288 |
| compact | Consecutive edge blocks | 3.68 | 1527 | .7418 | 89 | .022288 |
| shrink | Smaller index records and full seed comparison | 3.70 | 1528 | .7418 | 89 | .022294 |
| twenty | 21-base anchors and 27-word polishing windows | 3.63 | 1558 | .7521 | 81 | .023991 |
| twofive | 25-base anchors and 20-word polishing windows | 3.69 | 1563 | .7534 | 94 | .023098 |

The compact edge layout matched review4 byte for byte. A comparison of shrink against review4 differed after switching to full seed verification. A second run of shrink matched its first output. I retained the 21-base configuration. The measured differences are specific to this one example.

### Output selection

I compared subsets of the output using `timeout 90 python3 threshold.py twenty`, recalculating chain_metrics on retained PAF rows with the corresponding query lengths. At a simple 1,000 bp cutoff the local quality estimate was .02696 with .5648 coverage. At 1,350 bp it was .02801 with .4504 coverage. I also examined neighborhoods of conflicting bases with `bash depthtest cutoff`, `timeout 90 python3 support.py` and `timeout 60 python3 cluster.py` using temporary copies that logged the positions of disagreements. I chose the 1,000-base criterion with overlapping neighborhoods counted once, to keep more sequence than the more restrictive cutoffs. The final results below use a new mapping of the actual filtered FASTA.

### Final build and checks

These were separate local copies. All timed commands were run one at a time. The memory ceiling was 40 GiB. I started with the prefix because the full input has about 66 times as many pairs. From the read and index sizes I expected the full test to need well under 4 GiB.

```bash
ulimit -v 41943040
bash test smcut smoke 4
bash test select
mkdir -p checked
cp assemble/* checked/
timeout 90 g++ -std=c++17 -O2 -fopenmp -D_GLIBCXX_ASSERTIONS -fsanitize=undefined -fno-sanitize-recover=all -o checked/loomfin checked/main.cpp -l:libz.so.1
timeout 90 checked/run.sh smoke/manifest.tsv checked-small.fa 4
cmp smcut.fa checked-small.fa
timeout 240 checked/run.sh ../dev/mini/manifest.tsv checked.fa 8
cmp select.fa checked.fa
mkdir -p release
cp -a assemble release/
timeout 120 release/assemble/build.sh
timeout 90 release/assemble/run.sh smoke/manifest.tsv released-smoke.fa 4
cmp smcut.fa released-smoke.fa
timeout 300 /usr/bin/time -f '%e s wall, %U user, %S sys, %M KiB RSS' release/assemble/run.sh ../dev/mini/manifest.tsv released.fa 8
cmp select.fa released.fa
timeout 150 python3 check.py released.fa
timeout 300 /usr/bin/time -f '%e s wall, %U user, %S sys, %M KiB RSS' release/assemble/run.sh ../dev/mini/manifest.tsv repeated.fa 8
cmp released.fa repeated.fa
sha256sum released.fa repeated.fa
timeout 300 /usr/bin/time -f '%e s wall, %U user, %S sys, %M KiB RSS' release/assemble/run.sh ../dev/mini/manifest.tsv single.fa 1
cmp released.fa single.fa
```

The checked build reported no undefined behavior or assertion failures on either input and matched the optimized output. The final smoke run produced one 1,145 bp contig. The two eight-thread runs took 3.56 and 3.57 seconds wall time, including reading the compressed files and writing FASTA. Their peak RSS values were 402,376 and 402,476 KiB. They produced identical FASTA with SHA-256 `879fdd2a4398ab5eff993bd5b7a0159d0e38daffe642fe8ebb4e9ffdfa353be8`.

A one-thread run took 16.41 seconds and peaked at 403,428 KiB. Its FASTA also matched the eight-thread result byte for byte.

The final mini assembly had 8,843 contigs, 18,001,519 bases, N50 2,125 bp and maximum length 15,443 bp. The bacterial-only estimate gave 16,936,705 covered reference bases (.546413), 53 gross breaks, duplication ratio 1.000791, chain accuracy .415845, chain contiguity .066211 and quality .027534.

## Limits

Only paired Illumina DNA on CPU is supported. Mates must be in the same order and use Phred+33 quality. Pair names are not cross-checked. Single-read, mixed-technology and GPU inputs are unsupported. Read lengths are limited to 32,767 bases by fragment offset storage. Oriented IDs and index counts use 32 bits. The data and overlap indexes must fit in memory. High-frequency seed buckets are skipped. The depth sketch can lose rare variants in shared regions. A small alignment cache may revisit a diagonal after a collision.

Low coverage, closely related strains, repeats, indels, chimeric fragments and variable insert distributions can cause gaps, collapsed branches or false joins. The ungapped overlap model cannot correct general indel errors. Output filtering removes some authentic short sequences. No other dataset, hidden-panel quality, direct base-level error rate, comparison with competing assemblers or scaling to larger libraries was measured. Only the mini set was available, competing assemblers were excluded and the local evaluation used sparse chains.
