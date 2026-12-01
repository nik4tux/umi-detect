# umi-detect 0.1 — exploratory UMI diagnostics

`umi-detect` screens paired FASTQ reads for evidence of unique molecular identifiers (UMIs) and looks for an extraction pattern for `umi_tools extract`. It supports terminal UMIs on one mate and split UMIs with one terminal component on each mate. Fast mode proposes terminal UMI candidates from sequence profiles and can recognize the published Weng Lab split layout. Full mode also uses alignment and coordinate groups to evaluate other layouts.

### ATTENTION! This tool was created using AI (Codex GPT-6.2 sol)

## Running umi-detect

Both modes require Linux, Python 3.9 or later, Bash, and synchronized R1 and R2 FASTQ files. Pass the configuration with `--env`. The program sources it with Bash, so use a trusted file.

### Fast mode

Use [`umi-detect-fast.env`](umi-detect-fast.env). This mode uses the Python standard library to screen read headers and read ends for UMI candidates. The supplied configuration requires no external tool paths, reference genome, or STAR index.

```bash
python3 detect_umi.py --mode fast --env umi-detect-fast.env \
    --r1 R1.fastq.gz --r2 R2.fastq.gz --out qc_fast
```

The main settings for the input data are `SamplePairs`, the number of pairs to sample by default, and `MaxEnd`, the maximum number of bases to inspect at each read end. `--pairs` overrides `SamplePairs` for one run. The template also includes `NThreads`, `MinMAPQ`, and `MinGroupSize` as shared defaults for external tools and alignment analysis.

### Full mode

Copy [`umi-detect-full-template.env`](umi-detect-full-template.env) and edit the copy for your machine, reference, and FASTQs. Full mode runs STAR and uses `pysam` to inspect the alignments. FastQC is optional.

```bash
python3 -m pip install pysam
cp umi-detect-full-template.env umi-detect-full.env
```

Edit `umi-detect-full.env` using these settings:

- **Machine and tool paths.** Set `exe_base` to your local tool root. `STAR_PATH` must be the directory containing the executable `STAR`. If you enable `RunFastQC=1`, set `FASTQC_PATH` to the directory containing the executable `fastqc`. (FastQC results are intended for manual quality inspection. umi-detect does not read these reports, nor does it use them to identify UMIs or construct a UMI-tools pattern.) Set `NThreads` to the number of threads the external tools may use.
- **Reference genome and annotation.** `ref_base` is a configuration helper that points to the parent directory containing your references. `ref_base_final` identifies the directory of the selected reference. The template sets it to `$ref_base/hg38_ensembl` and derives the FASTA, GTF and index paths from it. Override `ref_base_final` if the selected reference is stored elsewhere, and adjust the filenames if needed. During analysis, STAR reads the prebuilt index in `ref_STAR_index`. To build it from `ref_genome_fa` and `ref_genome_gtf`, run `bash utils/index_ref_STAR.sh umi-detect-full.env`. To check an existing index and the configured executables, run `bash utils/check_env.sh umi-detect-full.env`.
- **FASTQ data.** Set `ReadLength` to the read length used to choose or build the STAR index. The template uses `150` and includes the value in the default index directory name. For variable-length reads, use the maximum read length for index generation. Tune `SamplePairs` and `MaxEnd` as in fast mode. `MinMAPQ` and `MinGroupSize` control which alignments and coordinate groups contribute to the diagnostics.

```bash
python3 detect_umi.py --mode full --env umi-detect-full.env \
    --r1 R1.fastq.gz --r2 R2.fastq.gz --pairs 100000 --out qc_full
```

Output directory must not exist. The program samples the first N synchronized pairs, not a random sample. It checks names and FASTQ structure within that subset. Generated diagnostic FASTQs use artificial shared IDs to ensure pairing; original headers are analyzed before renaming. Full mode aligns the sampled pairs with STAR. All original files remain untouched. Memory grows with sample size and distinct k-mers; begin with 100000 pairs. Full mode requires STAR index memory in addition. Quality assumes Phred+33; older Phred+64 files need separate interpretation.

## Outputs

After a successful run, `--clean yes` (the default) keeps `report.json`, `report.txt`, and any FastQC HTML and ZIP reports for both mates. Use `--clean no` to also retain `fastqc.log`, the sampled FASTQs, diagnostic tables and STAR output. Interrupted or failed analyses leave intermediate files available for troubleshooting.

- report.txt / report.json: candidate variable header fields, constant motifs, terminal UMI and clipping hypotheses, and warnings. Floating-point values in `report.json` are saved to six significant digits. REVIEW_REQUIRED means at least one heuristic signal; INCONCLUSIVE means no such signal, not absence of UMI. When the program finds a supported extraction layout, `report.txt` includes a shell-ready argument line and `report.json` provides the layout and argument array in `umi_tools_pattern`. For split UMIs, `components` lists the R1 and R2 positions and lengths in concatenation order.
- headers.tsv: counts, lengths, entropy and frequent sequences by header field. The standard sample-index field is not treated as a UMI candidate. A variable header token is only a hypothesis.
- positions.tsv: A/C/G/T/N counts, entropy conditional on ACGT, mean Phred+33, dominant base. Position 1 is the terminal base for either end; 3-prime positions count inward, without complementing.
- end_kmers.tsv: diversity, entropy and dominant terminal strings in original read order.
- read_lengths.tsv: observed lengths.
- softclip.tsv (full): distribution by original read end; reverse alignment orientation accounted for. Only eligible primary mapped records are counted, including zero clipping; NH>1 excluded when NH is available.
- coordinate_groups.tsv (full): exact groups of two mate alignment boundaries and splice blocks. For each candidate and adjacent same-length window, counts of groups with multiple labels or repeated labels. Compare fractions using the number of eligible groups in that row; small denominators are uninformative. Header labels also evaluated. No edit-distance clustering or consensus generation.
- star.log / star_Log.final.out and diagnostic BAM generated by STAR in full mode; FastQC reports when enabled.

## Using the extraction pattern

Copy the argument line under “Suggested umi_tools extract arguments” in `report.txt` into your `umi_tools extract` command. Use the original paired FASTQs as inputs to retain their read names and process the full dataset. The diagnostic `sample_R*.fastq` files contain only the analyzed subset and use generated read names. The public RNA-seq run [SRR38150736](https://www.ebi.ac.uk/ena/browser/view/SRR38150736) has an 8-base UMI followed by 6 technical bases at the 5′ end of R2.

```bash
umi_tools extract --extract-method=regex \
    --bc-pattern2='^(?P<umi_1>.{8})(?P<discard_1>.{6}).*' \
    --stdin=SRR38150736_1.fastq.gz --read2-in=SRR38150736_2.fastq.gz \
    --stdout=SRR38150736_1.umi.fastq.gz --read2-out=SRR38150736_2.umi.fastq.gz \
    --log=SRR38150736.extract.log
```

Each extraction component describes a fixed-length UMI at the outermost 5′ or 3′ end of its mate, with optional adjacent technical bases toward the insert. A split layout emits both `--bc-pattern` and `--bc-pattern2`. UMI-tools concatenates the R1 and R2 labels in that order. Check inferred patterns against the library protocol before using them to trim or deduplicate reads. Ambiguous or unsupported layouts leave `umi_tools_pattern` null.

The [Weng Lab split layout](https://github.com/weng-lab/umitools#how-umi-locators-are-handled) uses bases 1–5 of each mate as the UMI component and bases 6–9 as technical sequence. Detection requires a five-base terminal candidate on both mates and at least 90% of sampled pairs matching the locator pattern on both reads. The emitted regexes require a locator of `ATC`, `GGG` or `TCA`, unambiguous UMI and padding bases, and at least one remaining base per read. UMI-tools filters out pairs that fail either regex.

## Interpretation
A strong clipping mode with a variable prefix, repeated labels within coordinate groups and lower diversity in adjacent cDNA is consistent with an inline UMI, but not proof. Constant motifs can be adapters, primers or biological sequence. A high-diversity header suffix may be a UMI or other barcode. Length of a clipping peak is total putative technical sequence, not necessarily UMI length. Thresholds (5% clipping peak, minimum length 3, 90% constant motif, 10 distinct header labels) are exploratory and not calibrated. Only the most frequent qualifying nonzero clipping length per end is tested. Exact coordinates can split groups if a portion of the UMI aligns.

Terminal UMI discovery requires at least 1,000 pairs and a terminal stretch of at least four positions with entropy of at least 1.90 bits. The next two positions must each fall below 1.90 bits and average at least 0.12 bits lower than the terminal stretch. For alignment-based inference, each component additionally requires a clipping peak of at least 20%, lower entropy across any inferred spacer, and at least 100 coordinate groups with comparable UMI and adjacent insert windows. UMI labels must vary in at least 20 percentage points more groups than the adjacent insert. For a split suggestion, the concatenated label must meet the same variation criterion on the paired windows, and each half must increase label diversity over the other half alone in at least 5% of comparable groups. These thresholds are exploratory. The program leaves trimming to UMI-tools and does not infer extraction patterns for UMIs already in headers, internal UMIs, or UMIs in index reads.

Previously removed UMIs may be unrecoverable. Compare results across libraries and validate before trimming. The tool is not a validated clinical variant-calling component.

## Testing
Python syntax and fast mode tested on synthetic paired gzip FASTQs. The fast and full modes were also checked on SRR38150736, a human RNA-seq run with a documented terminal UMI.

The suite uses the `umi-tools-rs` executable configured by `UMI_TOOLS` in `test/common.env`. Install the Python dependencies for that setup from the repository root.

```bash
python3 -m pip install -r requirements.txt
```

To use Python UMI-tools instead, install `test/requirements.txt` with `pip` and set `UMI_TOOLS=umi_tools` when running the suite. See [`test/requirements.txt`](test/requirements.txt) for the external tools used by the tests.

Set the tool paths and the shared reference root `ref_base` in [`test/common.env`](test/common.env). Each full-mode test sets `ref_base_final` to the directory of its selected reference. The full-mode reports were reproduced with STAR 2.7.11b. Prepare these four indices using the per-test configuration files. The FASTA and GTF files are needed for index generation.

| Config | Reference | `ReadLength` | STAR `sjdbOverhang` |
| --- | --- | ---: | ---: |
| `umi-detect-test01.env` | hg38 | 150 | 149 |
| `umi-detect-test02.env` | hg38 | 101 | 100 |
| `umi-detect-test03.env` | GRCm39 | 150 | 149 |
| `umi-detect-test04.env` | GRCm39 | 80 | 79 |

For example, from `test/` run `../utils/index_ref_STAR.sh umi-detect-test01.env` to build the first index.

Byte-for-byte reproducibility depends on the reference, annotation and STAR version. The JSON precision makes the report insensitive to the small entropy differences observed between Python 3.9 and 3.13. These are the SHA-256 fingerprints of the configured reference files on the machine where the reports were reproduced.

```text
056974f68c0e2d006cd76b3c1218d0e6ede326653e7d92518cc7ad72ff11920c  hg38_ensembl/hg38.fa
27f492f6f9da3169287b417f0105356de6c011c8c5b53d902e7873055a571417  hg38_ensembl/hg38.ensGene.gtf
90dd134499b1d18a68f5f947c49c1d13c9f7e3bad69073dbac64111ada0be462  mouse_GRCm39_ensembl/genome.fa
ed03ce8ca5b0135677bc837729951b99c4a7decc18c92dfef4aa844c2f5e3205  mouse_GRCm39_ensembl/genes.gtf
```

With the Python environment active, run the suite from the repository's test directory.

```bash
cd test
./run_all_tests.sh
```

Each run prints its log path and saves both output streams in a new file under `test/test_logs/`, including report differences and the final summary. Earlier logs remain available when the test results directory is cleaned.

Tests `test00`–`test04` compare reports with the matching reference directories configured by `dir_expected_results` in `tests.env`. To compare one case independently, run `./compare_test_results.sh test_results_tmp/test02.full test_results_expected/test02.full`.

Tests `test05` and `test06` use the generated arguments to verify UMI extraction on the original SRR38150736 and Weng Lab fixture pairs. To override the extractor in `test/common.env` for one run, use `UMI_TOOLS=/path/to/extractor ./run_all_tests.sh`. Tests `test07`–`test10` check header UMIs, sample-index exclusion, the minimum sample size and rejection of mismatched mates. The summary counts report comparisons and verification checks separately and the runner exits with status 1 if any scenario fails.

Tests `test11`–`test14` generate deterministic pairs of gzipped FASTQs in the test results directory:

| Test | Synthetic layouts |
| --- | --- |
| `test11` | A single UMI at either end of either mate, with and without a spacer |
| `test12` | A split UMI with independent halves of different lengths in all four combinations of read ends |
| `test13` | Header suffixes, extra colon fields with single or dual labels, RX/UR/UB tags, and a sample index alone |
| `test14` | No UMI, ordinary adapter clipping, an internal UMI, a copied label, and two terminal labels on the same mate |

The synthetic alignment cases use mock BAM records with known coordinates, soft clips and strands. They test the full-mode inference on controlled alignments. The earlier full-mode tests exercise STAR on real FASTQs. The positive terminal tests run the generated extraction arguments and verify the output read names, sequences and quality strings.

Tests `test15`–`test17` use published sequencing data. Their expected reports are in `test/test_results_expected/`.

| Test | Fixture | Expected result |
| --- | --- | --- |
| `test15` | `test_data/fq5`, first 100,000 reads from Liu's Kivioja BAM | The header parser finds a 10-base UMI in every read, with 18,741 distinct UMIs. |
| `test16` | `test_data/fq6`, first 100,000 UMIc case 1 pairs | Fast mode is inconclusive. Extraction with the published layout removes 12 bases from R1 and keeps all pairs. |
| `test17` | `test_data/fq7`, all 58,141 UMIc case 2 pairs | Fast mode reports 10-base candidates at the starts of both mates. Extraction with the published layout combines the two prefixes and keeps all pairs. |

The Liu fixture comes from [`kv_1000g.bam`](https://cibiv.github.io/trumicount/kv_1000g.bam). Conversion restores the original sequencing orientation and retains QNAMEs and base qualities. Both BAMs from Liu's comparison contain single-end records, so `test15` calls the header parser directly. Keep the first 100,000 records unfiltered for this test. If you run Fastp to inspect the fixture, write its filtered FASTQ to a separate path.

The paired FASTQs come from the [UMIc example data at commit `1049bc5`](https://github.com/BiodataAnalysisGroup/UMIc/tree/1049bc566930368c5166a0ca88e35db0a0eafa06/data). The case 2 fixture concatenates samples 1 and 2 in that order. Tests `test16` and `test17` compare the fast-mode reports and verify the extracted names, sequences and quality strings using patterns based on the documented layouts.

The test runner marks the results directory it creates. Keep test data and reference reports outside that directory. If a nonempty results directory comes from an earlier version, move it aside or select a new directory in `test/tests.env` before rerunning the suite.

## References

- Fu Y, Wu P-H, Beane T, Zamore PD, Weng Z. “Elimination of PCR duplicates in RNA-seq and small RNA-seq using unique molecular identifiers.” *BMC Genomics* 19, 531 (2018). Describes the Weng Lab split-UMI library design and locator sequences used in the paired FASTQ fixture. [DOI](https://doi.org/10.1186/s12864-018-4933-1)
- Smith T, Heger A, Sudbery I. “UMI-tools: modeling sequencing errors in Unique Molecular Identifiers to improve quantification accuracy.” *Genome Research* 27, 491–499 (2017). Introduces UMI-tools and evaluates its error-aware deduplication methods on simulations, iCLIP and single-cell RNA-seq data. [DOI](https://doi.org/10.1101/gr.209601.116)
- Liu D. “Algorithms for efficiently collapsing reads with Unique Molecular Identifiers.” *PeerJ* 7, e8275 (2019). Benchmarks the `dedup` command of UMI-tools against UMICollapse. [DOI](https://doi.org/10.7717/peerj.8275)
- Tsagiopoulou M et al. “UMIc: A Preprocessing Method for UMI Deduplication and Reads Correction.” *Frontiers in Genetics* 12, 660366 (2021). Compares UMIc with UMI-tools and reports timings for UMI-tools extraction and deduplication. [DOI](https://doi.org/10.3389/fgene.2021.660366)
