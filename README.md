# umi-detect 0.1 — exploratory UMI diagnostics

`umi-detect` screens single-end and paired-end FASTQs for evidence of unique molecular identifiers (UMIs) and looks for an extraction pattern for `umi_tools extract`. It supports terminal UMIs and, for paired-end input, split UMIs with one component on each mate. Fast mode can recognize the published Weng Lab split layout. Full mode also uses alignment and coordinate groups to evaluate other layouts.

### ATTENTION! This tool was created using AI (Codex GPT-6.2 sol)

## Running umi-detect

On Linux, run `detect_umi.py` with Python 3.9 or later and Bash. Use the input options that match your files:

- **Single-end.** Supply one FASTQ with `--fastq`. Use `--reads N` to sample the first N records. See the [single-end examples](#single-end-fastq).
- **Paired-end.** Supply both FASTQs with `--r1` and `--r2`. The read names and record order must match. Use `--pairs N` to sample up to N records from each file as N pairs.

Both input layouts accept `--mode fast`, `full`, and `auto`. Pass the configuration with `--env`. The program sources it with Bash, so use a trusted file. Run `python3 detect_umi.py -h` for the options and examples.

### Fast mode

Use [`umi-detect-fast.env`](umi-detect-fast.env). This mode uses the Python standard library to screen read headers and read ends for UMI candidates. The supplied configuration requires no external tool paths, reference genome, or STAR index.

Fast mode also checks for exact terminal matches to the shared [UMI library](umi_library.py). A library-supported pattern requires at least 1,000 sampled reads or pairs, at least 95% exact matches, and at least 10 distinct labels per component. Paired split matches must occur together and both components must add diversity. The library supplies evidence for the position and length. The emitted extraction pattern also retains labels with sequencing errors. Weng is identified separately by the locator positions on both mates, including when the UMI bases come from a fixed pool.

```bash
python3 detect_umi.py --mode fast --env umi-detect-fast.env \
    --r1 R1.fastq.gz --r2 R2.fastq.gz --out qc_fast
```

The main settings for the input data are `SamplePairs`, the number of pairs to sample by default, and `MaxEnd`, the maximum number of bases to inspect at each read end. `--pairs` overrides `SamplePairs` for one run. The template also includes `NThreads`, `MinMAPQ`, and `MinGroupSize` as shared defaults for external tools and alignment analysis.

### Full mode

Copy [`umi-detect-full-template.env`](umi-detect-full-template.env) and edit the copy for your machine, reference, and FASTQs. Full mode runs FastQC on the sampled FASTQs before alignment with STAR, then uses `pysam` to inspect the alignments. The same order applies when auto falls back to full.

```bash
python3 -m pip install -r requirements.txt
cp umi-detect-full-template.env umi-detect-full.env
```

Edit `umi-detect-full.env` using these settings:

- **Machine and tool paths.** Set `exe_base` to your local tool root. `STAR_PATH` must be the directory containing `STAR`. Set `FASTQC_PATH` to the directory containing `fastqc`, or leave it empty to use `PATH`. FastQC requires Java. Set `NThreads` to control the external tools.
- **FastQC in fast mode.** Set `RunFastQC=yes` to run the same diagnostic when analysis finishes in fast mode. The default is `no`. Full analysis always runs FastQC.
- **Reference genome and annotation.** `ref_base` points to the parent directory containing references. Set `ref_base_final` to the directory of the selected reference. `ReadLength` is a static index setting that applies to all input FASTQ lengths. It defaults to `150`. The index directory defaults to `$ref_base_final/STAR_index_${ReadLength}`, and `utils/index_ref_STAR.sh` and full mode both use `sjdbOverhang=ReadLength-1`. A path named `STAR_index_<number>` resolves to the configured length in the same directory. A custom directory can point to a complete index built with the matching overhang. [STAR manual](https://github.com/alexdobin/STAR/blob/master/extras/doc-latex/STARmanual.tex)
- **Index setup.** If the target directory is absent or empty, STAR builds the index from `ref_genome_fa` and `ref_genome_gtf` before alignment. These files are needed only for generation. For a populated directory with an incomplete or incompatible index, select an empty target directory. You can also build the index in advance with `bash utils/index_ref_STAR.sh umi-detect-full.env`, or check the configuration with `bash utils/check_env.sh umi-detect-full.env`.
- **FASTQ data.** Tune `SamplePairs` and `MaxEnd` as in fast mode. `MinMAPQ` and `MinGroupSize` control which alignments and coordinate groups contribute to the diagnostics.

```bash
python3 detect_umi.py --mode full --env umi-detect-full.env \
    --r1 R1.fastq.gz --r2 R2.fastq.gz --pairs 100000 --out qc_full
```

Output directory must not exist. The program samples the first N synchronized pairs, not a random sample. It checks names and FASTQ structure within that subset. Generated diagnostic FASTQs use artificial shared IDs to ensure pairing; original headers are analyzed before renaming. Full mode aligns the sampled pairs with STAR. All original files remain untouched. Memory grows with sample size and distinct k-mers; begin with 100000 pairs. Full mode requires STAR index memory in addition. Quality assumes Phred+33; older Phred+64 files need separate interpretation.

### Automatic mode

Use `--mode auto` to run the FASTQ diagnostics first and use the same sample for STAR alignment if the layout is still uncertain. Auto stops after the fast phase when it has an inline extraction pattern or one supported header format with a fixed UMI length and at least 90% coverage for each reported header field.

```bash
python3 detect_umi.py --mode auto --env umi-detect-full.env \
    --r1 R1.fastq.gz --r2 R2.fastq.gz --out qc_auto
```

Use a full-mode configuration for fallback. If auto switches to full, it reuses the index selected by `ReadLength` or builds it when the target is absent or empty. If `--env` is omitted, auto uses the fast configuration and reports an error if it needs alignment. The JSON report shows `requested_mode: auto`, the final `mode`, and the initial `fast_umi_layout`.

## Single-end FASTQ

Use [`detect_umi.py`](detect_umi.py) with `--fastq` to screen one plain or gzip-compressed FASTQ for UMIs. Choose a new output directory with `--out`. Use `--reads N` to analyze up to the first N records in file order. The default is `SampleReads` from the environment file, falling back to its `SamplePairs` value or 100,000.

### Single-end fast mode

Fast mode is the default and uses `umi-detect-fast.env` when `--env` is omitted. It reports candidate UMI fields in FASTQ headers and candidate lengths at the 5′ and 3′ ends. It can also emit an extraction pattern for a single terminal layout supported by the shared UMI library.

```bash
python3 detect_umi.py --fastq reads.fastq.gz --reads 100000 --out qc_single_fast
```

### Single-end full mode

Install `pysam` and pass an `--env` file with `STAR_PATH` and the reference directory or index path configured. Use the same [full-mode template](umi-detect-full-template.env) and STAR index as for paired-end input. The script compares end clipping and sequence variation among reads with the same aligned boundaries, strand and alignment blocks.

```bash
python3 detect_umi.py --fastq reads.fastq.gz --mode full \
    --env umi-detect-full.env --reads 100000 --out qc_single_full
```

### Single-end reports and extraction

Open `report.txt` for the summary or `report.json` for structured results. The JSON report counts analyzed records under `reads` and eligible alignments under `eligible_reads` in full mode. `R1_5prime` and `R1_3prime` refer to the ends of the one supplied FASTQ. The same `RunFastQC` and `--clean` settings apply.

When the report suggests extraction, apply the reported `--bc-pattern` to the original FASTQ with `umi_tools extract`. The following example shows the pattern for a confirmed 8-base 5′ UMI followed by 4 technical bases.

```bash
umi_tools extract --extract-method=regex \
    --bc-pattern='^(?P<umi_1>.{8})(?P<discard_1>.{4}).*' \
    --stdin=reads.fastq.gz --stdout=reads.umi.fastq.gz --log=extract.log
```

If both ends pass the evidence checks, review the candidates before extraction. For UMIs already in the header, review the reported header field to choose how to pass the label to downstream tools. A split UMI requires both mates. A UMI stored in a separate index read requires that index FASTQ.

### Single-end protocol fallback

If the general analysis finds neither a header UMI candidate nor an inline extraction pattern, the detector checks QuantSeq FWD first and QIAseq miRNA second. In `auto` this happens after the general `fast` and `full` stages have run without a usable result. Use `--mode fast` for the same protocol checks without STAR.

| Reported scheme | Required read structure | Extraction |
| --- | --- | --- |
| `quantseq-fwd` | 6 UMI bases → exact `TATA` at cycles 7–10 → insert. [Lexogen read structure](https://faqs.lexogen.com/faq/do-my-quantseq-fwd-umi-reads-look-okay) | Move the UMI to the read name and discard the spacer. |
| `qiaseq-mirna` | 15–55 insert bases → exact `AACTGTAGGCACCATCAAT` → 12 UMI bases → optional tail. [QIAGEN workflow](https://resources.qiagenbioinformatics.com/manuals/rnaanalysisportal/4100/index.php?manual=QIAseq_miRNA_Library_Kit.html) | Move the UMI to the read name and discard the anchor and any tail. |

A protocol call requires at least 1,000 sampled reads, at least 90% matching the extraction regex, and at least 10 distinct UMI sequences. The UMI must contain only A, C, G or T. Both reports give the observed match count and fraction. Applying the reported regex with UMI-tools filters out nonmatching reads, including reads with errors in the required motif or an incomplete UMI.

### Single-end UMI layout catalog

Use the `SE-` IDs to name single-end fixtures. The current detector reports the detected field or terminal position and may use the equivalent paired catalog ID. The layouts below are written in sequencing order from 5′ to 3′. `Insert` is the biological sequence and `spacer` marks technical bases whose length depends on the protocol.

| ID | UMI placement | Current handling |
| --- | --- | --- |
| `SE-00-no-umi` | Insert only. A sample index may be present in the header. | Negative control. There is no UMI to extract. |
| `SE-01-qname-suffix` | `_UMI` at the end of the read name. | Header candidate in `fast`. |
| `SE-02-qname-colon` | `:UMI` in an extra Illumina-style read-name field. The field can hold a compound label. | Header candidate in `fast`. |
| `SE-03-qname-legacy` | Legacy read name ending in `#0:UMI`. | Header candidate in `fast`. |
| `SE-04-header-rx` | `RX:Z:UMI` annotation after the read name. | Header candidate in `fast`. |
| `SE-05-header-ur` | `UR:Z:UMI` annotation after the read name. | Header candidate in `fast`. |
| `SE-06-header-ub` | `UB:Z:UMI` annotation after the read name. | Header candidate in `fast`. |
| `SE-07-5p` | UMI → insert. | `fast` can suggest an extraction pattern for library-supported UMIs. `full` can infer the layout from alignment evidence. |
| `SE-08-3p` | Insert → UMI. | `fast` can suggest an extraction pattern for library-supported UMIs. `full` can infer the layout from alignment evidence. |
| `SE-09-5p-spacer` | UMI → spacer → insert. | `full` can infer the terminal UMI and spacer. The QuantSeq FWD fallback recognizes the specific 6 nt UMI and `TATA` layout. |
| `SE-10-3p-spacer` | Insert → spacer → UMI. | `full` can infer the terminal UMI and spacer. |
| `SE-11-5p-anchor` | Technical anchor → UMI → optional spacer → insert, as in the tagged SMART-seq3 reads. | A known landmark can be reported. Automatic extraction of a UMI preceded by an anchor is unsupported. |
| `SE-12-3p-anchor-readthrough` | Insert → technical anchor → UMI → optional adapter sequence, as in QIAseq miRNA. | The protocol fallback supports the published QIAseq miRNA anchor, insert range and UMI length. |
| `SE-13-cell-barcode-umi` | Cell barcode → UMI → optional insert. | Requires a known protocol layout. Automatic extraction is unsupported. |
| `SE-14-internal` | An internal UMI between two parts of the biological sequence. | Automatic extraction is unsupported. |
| `SE-15-dual-terminal` | One UMI component at each end of the same read. | Competing terminal components require review. |
| `SE-16-index-read` | UMI in a separate index FASTQ. | Requires the index FASTQ. |
| `SE-17-quantseq-fwd` | 6 nt UMI → `TATA` → insert. | The QuantSeq FWD fallback reports `quantseq-fwd` and a 5′ extraction pattern. |
| `SE-18-qiaseq-mirna` | 15–55 nt insert → QIAseq anchor → 12 nt UMI → optional tail. | The QIAseq miRNA fallback reports `qiaseq-mirna` and an anchor-based extraction pattern. |

Header layouts keep the UMI in the reported field. For the supported inline layouts, use the `--bc-pattern` emitted by the detector. For protocol sources, see [Sequence sources](#sequence-sources).

## Outputs

After a successful run, `--clean yes` (the default) keeps `report.json`, `report.txt`, and any FastQC HTML and ZIP reports for the analyzed input files. Use `--clean no` to also retain `fastqc.log`, the sampled FASTQs, diagnostic tables and STAR output. Interrupted or failed analyses leave intermediate files available for troubleshooting.

When FastQC runs, both detector reports include its Adapter Content and overrepresented sequences that FastQC matched to a known contaminant, per mate. The adapter percentages are the maximum of FastQC's cumulative profile across positions. The full list of overrepresented sequences is available in the FastQC reports. The detector also counts exact SMART-seq3 and QIAseq landmarks directly in sampled R1. Extraction requires the separate layout evidence shown in the reports. STAR receives the same untrimmed FASTQ sample.

- report.txt / report.json: candidate variable header fields, constant motifs, terminal UMI and clipping hypotheses, and warnings. Floating-point values in `report.json` are saved to six significant digits. REVIEW_REQUIRED means at least one heuristic signal; INCONCLUSIVE means no such signal, not absence of UMI. When the program finds a supported extraction layout, `report.txt` includes a shell-ready argument line and `report.json` provides the layout and argument array in `umi_tools_pattern`. For split UMIs, `components` lists the R1 and R2 positions and lengths in concatenation order.
- headers.tsv: counts, lengths, entropy and frequent sequences by header field. The standard sample-index field is not treated as a UMI candidate. A variable header token is only a hypothesis.
- positions.tsv: A/C/G/T/N counts, entropy conditional on ACGT, mean Phred+33, dominant base. Position 1 is the terminal base for either end; 3-prime positions count inward, without complementing.
- end_kmers.tsv: diversity, entropy and dominant terminal strings in original read order.
- read_lengths.tsv: observed lengths.
- softclip.tsv (full): distribution by original read end; reverse alignment orientation accounted for. Only eligible primary mapped records are counted, including zero clipping; NH>1 excluded when NH is available.
- coordinate_groups.tsv (full): groups defined by aligned boundaries, strands and blocks, using both alignments in paired mode or one alignment in single-end mode. For each candidate and adjacent same-length window, counts of groups with multiple labels or repeated labels. Compare fractions using the number of eligible groups in that row; small denominators are uninformative. Header labels also evaluated. No edit-distance clustering or consensus generation.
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

## Prepare a paired FASTQ for alignment

Use [`prepare_umi_fastq.sh`](test2/prepare_umi_fastq.sh) to screen a pair in `auto` mode and apply a reported inline UMI pattern to the full input files. Use `--mode fast` to skip alignment or `--mode full` to align the sampled reads.

```bash
bash test2/prepare_umi_fastq.sh --dir_in raw --r1 R1.fastq.gz --r2 R2.fastq.gz --dir_out prepared
```

The script prints the mode used, detected layout, catalog ID and action from `report.json`. It copies FASTQs with header UMIs and FASTQs for which no extraction pattern was inferred. It warns when it copies unresolved UMI candidates. For the `extract` action, `umi-tools-rs extract` trims the reported UMI and technical bases, adds the UMI to both read names, and discards pairs that fail the pattern.

Both reports show the layout status, catalog ID and FASTQ action. Header layouts include the observed fields, formats and lengths. Inline layouts include the end and lengths of each component. A missing catalog ID means the evidence did not identify an entry or the inferred layout has different component lengths or spacers. A `not_detected` status means no header or inline UMI was found by the current checks.

| Catalog entries | Detection |
| --- | --- |
| `01`–`06` | `fast` identifies candidate header formats. |
| `15` | `fast` generates the Weng extraction pattern when both mates support it. |
| `07`–`14` | `fast` can report terminal candidates. `full` can generate a pattern when clipping and coordinate groups support the layout. |
| `16`–`17` | **Unsupported for automatic detection in both modes.** The simulator can generate these layouts, and extraction requires a known pattern. |

`00-no-umi` is the catalog's negative control. A blank detection result alone leaves the layout undetermined. Auto checks alignment evidence when the fast result is uncertain. Full analysis may still leave the layout unresolved.

Pass only filenames to `--r1` and `--r2`. Both files must be in `--dir_in`. The output retains the original filenames and compression. Existing output files are protected.

The script defaults to `umi-detect-full-template.env` in auto and full modes and `umi-detect-fast.env` in fast mode. Pass `--env FILE` to select the reference and tool paths for your data. For extraction, the script reads `UMI_TOOLS_EXE` from the selected configuration and then checks the full template and `PATH` as fallbacks. Export `UMI_TOOLS_EXE` to override the configuration, or use the existing `UMI_TOOLS` override when `UMI_TOOLS_EXE` is unset. Use `TMPDIR` to choose where the diagnostic files and output pair are staged.

## Interpretation
A strong clipping mode with a variable prefix, repeated labels within coordinate groups and lower diversity in adjacent cDNA is consistent with an inline UMI, but not proof. Constant motifs can be adapters, primers or biological sequence. A high-diversity header suffix may be a UMI or other barcode. Length of a clipping peak is total putative technical sequence, not necessarily UMI length. Thresholds (5% clipping peak, minimum length 3, 90% constant motif, 10 distinct header labels) are exploratory and not calibrated. Only the most frequent qualifying nonzero clipping length per end is tested. Exact coordinates can split groups if a portion of the UMI aligns.

Entropy-based terminal UMI discovery requires at least 1,000 single-end reads or 1,000 read pairs. It also requires a terminal stretch of at least four positions with entropy of at least 1.90 bits. The next two positions must each fall below 1.90 bits and average at least 0.12 bits lower than the terminal stretch. For alignment-based inference, each component additionally requires a clipping peak of at least 20%, lower entropy across any inferred spacer, and at least 100 coordinate groups with comparable UMI and adjacent insert windows. UMI labels must vary in at least 20 percentage points more groups than the adjacent insert. For a split suggestion, the concatenated label must meet the same variation criterion on the paired windows, and each half must increase label diversity over the other half alone in at least 5% of comparable groups. These thresholds are exploratory. The program leaves trimming to UMI-tools and does not infer extraction patterns for UMIs already in headers, internal UMIs, or UMIs in index reads.

Previously removed UMIs may be unrecoverable. Compare results across libraries and validate before trimming. The tool is not a validated clinical variant-calling component.

## UMI layout catalog and paired FASTQ simulator

### Sequence sources

The [technical sequence catalog](sequence_catalog.py) separates adapter fragments and read structures from the [fixed UMI library](test2/umi_library.txt).

| Set or protocol | What the catalog contains | Source |
| --- | --- | --- |
| FastQC adapter panel | 12 nt fragments for Illumina Universal, Illumina Small RNA 3′ and 5′ and Nextera, plus poly-A and poly-G. FastQC also uses its bundled contaminant list. | [FastQC adapters](https://github.com/s-andrews/FastQC/blob/master/Configuration/adapter_list.txt) · [FastQC contaminants](https://github.com/s-andrews/FastQC/blob/master/Configuration/contaminant_list.txt) |
| Weng RNA-seq | The three locators `ATC`, `GGG` and `TCA`, a 5 nt UMI and one additional base per mate. | [Weng Lab](https://github.com/weng-lab/umitools#how-umi-locators-are-handled) |
| SMART-seq3 | The 11 nt landmark before the 8 nt UMI on tagged R1 reads. | [Sandberg Lab processing guide](https://github.com/sandberg-lab/Smart-seq3#1-processing-of-smart-seq3-data-with-zumis) |
| QIAseq miRNA | The common sequence before the 12 nt UMI. FastQC screens its first 12 nt, and the detector checks the full landmark in R1. | [QIAGEN workflow](https://resources.qiagenbioinformatics.com/manuals/rnaanalysisportal/current/index.php?manual=QIAseq_miRNA_Library_Kit.html) |
| QuantSeq FWD with UMI module | The 6 nt UMI followed by the fixed `TATA` spacer at the start of R1. | [Lexogen read structure](https://faqs.lexogen.com/faq/do-my-quantseq-fwd-umi-reads-look-okay) |
| IDT xGen cfDNA & FFPE | The 32 published fixed 8 nt UMI sequences. The pools of other lengths are simulation derivatives. | [IDT protocol, Appendix A](https://www.idtdna.com/page/wp-content/uploads/2025/10/xgen-cfdna-and-ffpe-dna-library-prep-mc-kit-with-adept-compatibility-kit-for-aviti-sequencing-demonstrated-protocol.pdf#page=15) |

### Simulated layouts

The catalog IDs also identify the fixtures generated by `test2/simulate_fastq.py`. In the table, *insert* is the original BAM read sequence. Header UMIs are written to both mates. A split UMI is the concatenation of the R1 part followed by the R2 part.

The lengths in the **Simulated layout** column are the fixture settings. Examples in the last column may match only the UMI position or the output format. For header layouts, configure the downstream tool to read the UMI from the read name or annotation.

| ID | Simulated layout | Kit, protocol, or output format |
| --- | --- | --- |
| `00-no-umi` | No explicit UMI. Align the FASTQs and run coordinate-based Picard `MarkDuplicates`. | Negative control. Standard Illumina Stranded mRNA Prep, Ligation uses two 10 nt sample indexes for demultiplexing. [Illumina reference guide](https://support.illumina.com/content/dam/illumina-support/documents/documentation/chemistry_documentation/illumina_prep/1000000124518_03-illumina-stranded-mrna-reference-guide.pdf#page=9) |
| `01-qname-suffix` | Append `_UMI` to the read name, with a 10 nt UMI. | UMI-tools writes this read-name format after extraction. [UMI-tools documentation](https://umi-tools.readthedocs.io/en/latest/reference/dedup.html) |
| `02-qname-colon` | Append a 10 nt UMI as an extra colon-delimited field in an Illumina-style read name. | BCL Convert and DRAGEN can write this header format. Agilent SureSelect XT HS is one example with a 10 nt UMI read in Index 2. [Illumina header format](https://knowledge.illumina.com/software/cloud-software/software-cloud-software-troubleshooting-list/000008107) · [DRAGEN sample sheet examples](https://support-docs.illumina.com/SW/DRAGEN_v41/Content/SW/DRAGEN/SampleSheet.htm) |
| `03-qname-legacy` | Legacy Illumina-style name ending in `#0:UMI`, with a 10 nt UMI. | Published read-name format in the Kivioja dataset used by TRUmiCount and in the Liu benchmark. [Liu benchmark and dataset](https://pmc.ncbi.nlm.nih.gov/articles/PMC6921982/) |
| `04-header-rx` | Append a space-separated `RX:Z:UMI` annotation, with a 10 nt UMI. | Standard SAM/BAM UMI tag. FASTQ export can preserve the tag as a header annotation. [SAM tag specification](https://samtools.github.io/hts-specs/SAMtags.pdf) · [samtools fastq](https://www.htslib.org/doc/samtools-fasta.html) |
| `05-header-ur` | Append a space-separated `UR:Z:UMI` annotation, with a 10 nt UMI. | Cell Ranger BAM tag for the UMI as sequenced. FASTQ export can preserve it in the header. [Cell Ranger BAM tags](https://www.10xgenomics.com/support/cn/software/cell-ranger/latest/analysis/cr-outputs-bam) · [samtools fastq](https://www.htslib.org/doc/samtools-fasta.html) |
| `06-header-ub` | Append a space-separated `UB:Z:UMI` annotation, with a 10 nt UMI. | Cell Ranger BAM tag for the corrected UMI in workflows that emit it. FASTQ export can preserve it in the header. [Cell Ranger BAM tags](https://www.10xgenomics.com/support/cn/software/cell-ranger/latest/analysis/cr-outputs-bam) · [samtools fastq](https://www.htslib.org/doc/samtools-fasta.html) |
| `07-r1-5p` | R1 begins with a 10 nt UMI. | Same position. Lexogen CORALL V2 uses a 12 nt UMI. QuantSeq FWD with the UMI module uses a 6 nt UMI followed by a 4 nt spacer. [CORALL V2 guide](https://www.lexogen.com/wp-content/uploads/2023/03/171UG394V0101_CORALL-RNA-Seq-V2-with-UDIs_2023-03-29.pdf#page=38) · [QuantSeq FWD read structure](https://faqs.lexogen.com/faq/how-are-umis-read-out-during-sequencing-what-read-) |
| `08-r1-3p` | R1 ends with a 10 nt UMI. | Related layout. QIAseq miRNA uses a 12 nt UMI after the insert and a constant sequence. Its position depends on insert length. [QIAGEN read structure](https://resources.qiagenbioinformatics.com/manuals/biomedicalgenomicsanalysis/2010/index.php?manual=Create_UMI_Reads_miRNA.html) |
| `09-r2-5p` | R2 begins with a 10 nt UMI. | Same position and length. Lexogen QuantSeq-Pool puts the UMI in the first 10 nt of R2, followed by a sample barcode. [QuantSeq-Pool](https://www.lexogen.com/quantseq-pool-sample-barcoded-3mrna-sequencing/) |
| `10-r2-3p` | R2 ends with a 10 nt UMI. | Related layout. CORALL V2 can show a 12 nt UMI before the adapter near the end of R2 when sequencing reads through a short insert. [CORALL V2 guide](https://www.lexogen.com/wp-content/uploads/2023/03/171UG394V0101_CORALL-RNA-Seq-V2-with-UDIs_2023-03-29.pdf#page=38) |
| `11-split-5p-5p` | Both mates begin with a 5 nt UMI part. | Same positions in DNA library workflows. Agilent SureSelect XT HS2 and IDT xGen Duplex Seq use a 3 nt UMI and a 2 nt spacer per mate. CleanPlex UMI uses a 16 nt UMI per mate. [DRAGEN sample sheet examples](https://support-docs.illumina.com/SW/DRAGEN_v41/Content/SW/DRAGEN/SampleSheet.htm) · [CleanPlex UMI guide](https://www.paragongenomics.com/wp-content/uploads/2016/12/UG2001-04_CleanPlex-UMI-NGS-Panel-User-Guide_Sept2023_WEB.pdf#page=31) |
| `12-split-5p-3p` | A 5 nt part at the start of R1 and a 5 nt part at the end of R2. | Related read-through example. CORALL V2 can sequence the same UMI near the end of R2 that it reads at the start of R1. The simulated layout uses two independent parts. [CORALL V2 guide](https://www.lexogen.com/wp-content/uploads/2023/03/171UG394V0101_CORALL-RNA-Seq-V2-with-UDIs_2023-03-29.pdf#page=38) |
| `13-split-3p-5p` | A 5 nt part at the end of R1 and a 5 nt part at the start of R2. | Synthetic fixture. Exact commercial kit layout unverified. |
| `14-split-3p-3p` | Both mates end with a 5 nt UMI part. | Synthetic fixture. Exact commercial kit layout unverified. |
| `15-weng-split` | Both mates begin with a 5 nt UMI part, followed by a 3 nt locator (`ATC`, `GGG`, or `TCA`) and one extra base. | Matches the published Weng Lab paired-end RNA-seq protocol. [Paper](https://doi.org/10.1186/s12864-018-4933-1) · [Data and processing guide](https://github.com/weng-lab/umitools#how-umi-locators-are-handled) |
| `16-10x-like` | R1 starts with a fixed synthetic 16 nt cell barcode and a 12 nt UMI, followed by the R1 insert. **Automatic detection unsupported.** | The R1 prefix matches 10x Chromium Single Cell 3′ v3.1. In the kit workflow, R1 reads the cell barcode and UMI and R2 reads the cDNA insert. [10x sequencing technical note](https://cdn.10xgenomics.com/image/upload/v1660261285/support-documents/CG000374_TechNote_SeqMetrics_SingleCell3-v3.1DualIndex_RevD.pdf) |
| `17-r1-internal` | Insert an 8 nt UMI after position 20 of the R1 insert. **Automatic detection unsupported.** | Synthetic control for terminal UMI detection. Exact commercial kit layout unverified. |

For `00-no-umi`, run Picard `MarkDuplicates` on the aligned BAM and set `READ_NAME_REGEX=null` to skip optical duplicate detection for the synthetic read names. Its coordinate-based duplicate rate may differ from the simulated rate if distinct source pairs align to the same coordinates. [Picard duplicate marking](https://broadinstitute.github.io/picard/faq)

```bash
python3 test2/simulate_fastq.py --list-schemes
python3 test2/simulate_fastq.py --mode single --list-schemes
python3 test2/simulate_fastq.py --bam sample.dedup.bam \
    --scheme 13-split-3p-5p --duplicate-percent 30 --reads 200000 \
    --use-lib YES --out simulated_split
python3 test2/simulate_fastq.py --mode single --bam sample.dedup.bam \
    --scheme SE-17-quantseq-fwd --duplicate-percent 30 --reads 200000 \
    --out simulated_quantseq
```

The simulator uses `pysam` from `requirements.txt` and accepts a full scheme ID or its number in the selected catalog. In `--mode paired` (the default), it writes `R1.fastq.gz` and `R2.fastq.gz`. In `--mode single`, it uses R1 from the source BAM pairs and writes `R1.fastq.gz` plus `I1.fastq.gz` for the index-read scheme. `--reads` sets the record count per output file. Each example writes 200,000 records per file, with 140,000 originals and 60,000 duplicates among the pairs or single reads. The simulator rounds the number of duplicates to the nearest integer, rounding halves up, and prints the achieved percentage. At least one original is required.

The BAM is temporarily sorted by read name using the system temporary directory (`TMPDIR` can override it). The simulator samples the required number of complete mapped primary pairs uniformly without replacement from the whole BAM, excluding pairs with the duplicate flag in either mate. It fails if there are too few eligible pairs. It restores the original sequencing orientation and base qualities, assigns UMIs per source pair, and samples extra copies of those pairs using `--seed` (default 42). Copies share the family number and UMI, with a separate pair number for each emitted pair.

`--use-lib YES` samples uniformly from the fixed pool when it contains the UMI length. Paired mode defaults to the library. Single mode follows the library or random setting of each `test2` scheme by default. [`test2/umi_library.txt`](test2/umi_library.txt) contains the 32 published IDT xGen 8 nt sequences. To preserve the lengths in the catalog, the simulator uses distinct 5 nt prefixes for split UMIs, the original sequences for 8 nt UMIs, and the original sequence followed by its first 2 or 4 bases for 10 or 12 nt UMIs. In split layouts the two components are sampled independently. These derived pools are for simulation. Use `--use-lib NO` for independent random A/C/G/T bases. Scheme `00` has no UMI under either option. [IDT protocol, Appendix A](https://www.idtdna.com/page/wp-content/uploads/2025/10/xgen-cfdna-and-ffpe-dna-library-prep-mc-kit-with-adept-compatibility-kit-for-aviti-sequencing-demonstrated-protocol.pdf#page=15)

The simulator preserves the source insert lengths and adds only the technical bases specified by the scheme. R1 and R2 may have different lengths. For internal UMI placements, it samples reads long enough to retain insert bases on both sides. Missing BAM base qualities are filled with `!`.

## Testing

`test1/` contains the numbered regression tests `test00`–`test21`. `test2/` contains the BAM-backed test sets for both paired and single-end detection.

### Simulated FASTQ tests in test2

Run these commands from the repository root. The [test2 requirements](test2/requirements.txt) list the Python packages and the external tools for simulation and testing.

```bash
python3 -m pip install -r test2/requirements.txt
python3 test2/build_test_sets_from_bam.py --bam sample.dedup.bam \
    --reads 200000 --duplicate-percent 80
python3 test2/run_all_tests.py
```

The builder samples eligible BAM pairs once with seed `42`. It writes all 18 paired cases to `test2/data_paired/` and derives all 19 single-end cases from R1 in the same source pool and writes them to `test2/data_single/`. Each set includes a no-UMI control. `--reads` sets the number of records per FASTQ, so the example writes 200,000 records to each mate file and to each single-end FASTQ. The duplicate percentage counts complete pairs for paired cases and individual records for single-end cases. Use `--reads 1000` or greater to provide the minimum sample size required by terminal detection. The builder replaces both output directories after successfully generating the new files.

Paired cases use the fixed UMI library. Single-end header and plain terminal cases also use the library. Single-end spacer and internal cases exercise random UMIs. The index-read case writes a separate `I1.fastq.gz` and the test supplies only R1, which checks behavior when the index is unavailable to the detector.

`SE-09-5p-spacer` and `SE-10-3p-spacer` use random 8 nt UMIs and the synthetic `CCGG` spacer. They expect `unresolved / copy` without extraction arguments. `SE-17-quantseq-fwd` and `SE-18-qiaseq-mirna` require their specific protocol IDs and extraction patterns. For `SE-18`, the builder shortens the source R1 inserts to 15–55 nt and adds a trailing sequence to alternating families to test anchor-based trimming.

The runner calls `detect_umi.py` in `auto` mode using [`umi-detect-full-template.env`](umi-detect-full-template.env) and its sampling settings. It checks the report decision and, for expected inline UMIs, the predicted read end, UMI length, spacer length and presence of an extraction pattern. Each run stores the reports and a combined `test.log` under `test2/test_results/run-*/`. The runner saves and prints the same `test_summary.txt` and returns a nonzero exit status on a failed case.

#### Run one paired-end and one single-end fixture

After generating the `test2` FASTQs, run these checks from the repository root. Both commands use `fast` mode and new output directories.

```bash
python3 detect_umi.py --mode fast --env umi-detect-fast.env \
    --r1 test2/data_paired/15-weng-split/R1.fastq.gz \
    --r2 test2/data_paired/15-weng-split/R2.fastq.gz \
    --pairs 10000 --out qc_test2_paired

python3 detect_umi.py --mode fast --env umi-detect-fast.env \
    --fastq test2/data_single/SE-17-quantseq-fwd/R1.fastq.gz \
    --reads 10000 --out qc_test2_single
```

In each output directory, check `report.txt` for `FASTQ action: extract` and the UMI-tools arguments. The paired case reports `15-weng-split` and the single-end case reports `quantseq-fwd`.

### Regression tests in test1
Python syntax and fast mode tested on synthetic paired gzip FASTQs. The fast and full modes were also checked on SRR38150736, a human RNA-seq run with a documented terminal UMI.

The suite uses the `umi-tools-rs` executable configured by `UMI_TOOLS` in `test1/common.env`. Install the Python dependencies for that setup from the repository root.

```bash
python3 -m pip install -r test1/requirements.txt
```

To use Python UMI-tools, also run `python3 -m pip install umi-tools` and set `UMI_TOOLS=umi_tools` in `test1/common.env`. See [`test1/requirements.txt`](test1/requirements.txt) for the external tools used by the tests.

Set the tool paths and the shared reference root `ref_base` in [`test1/common.env`](test1/common.env). The full-mode reports were reproduced with STAR 2.7.11b using one 150-base index per reference.

| Config | Reference | Index | STAR `sjdbOverhang` |
| --- | --- | --- | ---: |
| `umi-detect-test01.env`, `umi-detect-test02.env` | hg38 | `hg38_ensembl/STAR_index_150` | 149 |
| `umi-detect-test03.env`, `umi-detect-test04.env` | GRCm39 | `mouse_GRCm39_ensembl/STAR_index_150` | 149 |

For example, from `test1/` run `../utils/index_ref_STAR.sh umi-detect-test01.env` to prepare the hg38 index before running the tests.

Byte-for-byte reproducibility depends on the reference, annotation and STAR version. The JSON precision makes the report insensitive to the small entropy differences observed between Python 3.9 and 3.13. These are the SHA-256 fingerprints of the configured reference files on the machine where the reports were reproduced.

```text
056974f68c0e2d006cd76b3c1218d0e6ede326653e7d92518cc7ad72ff11920c  hg38_ensembl/hg38.fa
27f492f6f9da3169287b417f0105356de6c011c8c5b53d902e7873055a571417  hg38_ensembl/hg38.ensGene.gtf
90dd134499b1d18a68f5f947c49c1d13c9f7e3bad69073dbac64111ada0be462  mouse_GRCm39_ensembl/genome.fa
ed03ce8ca5b0135677bc837729951b99c4a7decc18c92dfef4aa844c2f5e3205  mouse_GRCm39_ensembl/genes.gtf
```

With the Python environment active, run the suite from the repository's test directory.

```bash
cd test1
./run_all_tests.sh
```

Each run prints its log path and saves both output streams in a new file under `test1/test_logs/`, including report differences and the final summary. Earlier logs remain available when the test results directory is cleaned.

Tests `test00`–`test04` compare reports with the matching reference directories configured by `dir_expected_results` in `tests.env`. To compare one case independently, run `./compare_test_results.sh test_results_tmp/test02.full test_results_expected/test02.full`.

Tests `test05` and `test06` use the generated arguments to verify UMI extraction on the original SRR38150736 and Weng Lab fixture pairs. Set `UMI_TOOLS` in `test1/common.env` to use a different extractor. Tests `test07`–`test10` check header UMIs, sample-index exclusion, the minimum sample size and rejection of mismatched mates. The summary counts report comparisons and verification checks separately and the runner exits with status 1 if any scenario fails.

Tests `test11`–`test14` generate deterministic pairs of gzipped FASTQs in the test results directory:

| Test | Synthetic layouts |
| --- | --- |
| `test11` | A single UMI at either end of either mate, with and without a spacer |
| `test12` | A split UMI with independent halves of different lengths in all four combinations of read ends |
| `test13` | Header suffixes, extra colon fields with single or dual labels, RX/UR/UB tags, and a sample index alone |
| `test14` | No UMI, ordinary adapter clipping, an internal UMI, a copied label, and two terminal labels on the same mate |

The synthetic alignment cases use mock BAM records with known coordinates, soft clips and strands. They test the full-mode inference on controlled alignments. The earlier full-mode tests exercise STAR on real FASTQs. The positive terminal tests run the generated extraction arguments and verify the output read names, sequences and quality strings.

Tests `test15`–`test17` use published sequencing data. Their expected reports are in `test1/test_results_expected/`.

| Test | Fixture | Expected result |
| --- | --- | --- |
| `test15` | `test_data/fq5`, first 100,000 reads from Liu's Kivioja BAM | The header parser finds a 10-base UMI in every read, with 18,741 distinct UMIs. |
| `test16` | `test_data/fq6`, first 100,000 UMIc case 1 pairs | Fast mode is inconclusive. Extraction with the published layout removes 12 bases from R1 and keeps all pairs. |
| `test17` | `test_data/fq7`, all 58,141 UMIc case 2 pairs | Fast mode reports 10-base candidates at the starts of both mates. Extraction with the published layout combines the two prefixes and keeps all pairs. |

The Liu fixture comes from [`kv_1000g.bam`](https://cibiv.github.io/trumicount/kv_1000g.bam). Conversion restores the original sequencing orientation and retains QNAMEs and base qualities. Both BAMs from Liu's comparison contain single-end records, so `test15` calls the header parser directly. Keep the first 100,000 records unfiltered for this test. If you run Fastp to inspect the fixture, write its filtered FASTQ to a separate path.

The paired FASTQs come from the [UMIc example data at commit `1049bc5`](https://github.com/BiodataAnalysisGroup/UMIc/tree/1049bc566930368c5166a0ca88e35db0a0eafa06/data). The case 2 fixture concatenates samples 1 and 2 in that order. Tests `test16` and `test17` compare the fast-mode reports and verify the extracted names, sequences and quality strings using patterns based on the documented layouts.

`test18` verifies FASTQ simulation from a BAM with variable read lengths. It checks mate order, orientation, preservation of source insert lengths and qualities, duplicate counts, and UMI placement. It also checks that single-end simulation produces synchronized R1 and I1 files for the index-read scheme.

`test19` runs `detect_umi.py --fastq` on the Liu header-UMI FASTQ and verifies 5′ and 3′ UMI extraction after alignment to a small synthetic STAR reference. `test20` uses synthetic single-end FASTQs to check fast-mode extraction at both ends, header UMIs, sample indexes, internal and dual-terminal controls, the minimum sample size, and invalid combinations of paired and single-end arguments.

`test21` checks the two single-end protocol signatures on synthetic FASTQs. It verifies extraction against the expected read names, inserts and qualities, and checks precedence of general detection, sample size, match fraction and the QIAseq insert length bounds.

The test runner marks the results directory it creates. Keep test data and reference reports outside that directory. If a nonempty results directory comes from an earlier version, move it aside or select a new directory in `test1/tests.env` before rerunning the suite.

## References

- Fu Y, Wu P-H, Beane T, Zamore PD, Weng Z. “Elimination of PCR duplicates in RNA-seq and small RNA-seq using unique molecular identifiers.” *BMC Genomics* 19, 531 (2018). Describes the Weng Lab split-UMI library design and locator sequences used in the paired FASTQ fixture. [DOI](https://doi.org/10.1186/s12864-018-4933-1)
- Smith T, Heger A, Sudbery I. “UMI-tools: modeling sequencing errors in Unique Molecular Identifiers to improve quantification accuracy.” *Genome Research* 27, 491–499 (2017). Introduces UMI-tools and evaluates its error-aware deduplication methods on simulations, iCLIP and single-cell RNA-seq data. [DOI](https://doi.org/10.1101/gr.209601.116)
- Liu D. “Algorithms for efficiently collapsing reads with Unique Molecular Identifiers.” *PeerJ* 7, e8275 (2019). Benchmarks the `dedup` command of UMI-tools against UMICollapse. [DOI](https://doi.org/10.7717/peerj.8275)
- Tsagiopoulou M et al. “UMIc: A Preprocessing Method for UMI Deduplication and Reads Correction.” *Frontiers in Genetics* 12, 660366 (2021). Compares UMIc with UMI-tools and reports timings for UMI-tools extraction and deduplication. [DOI](https://doi.org/10.3389/fgene.2021.660366)
