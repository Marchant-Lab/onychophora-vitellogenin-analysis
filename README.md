# onychophora-vitellogenin

Analysis code for the article *Vitellogenin is retained under purifying selection after the origin of placentotrophy
in velvet worms (Onychophora)* by Sergio Marchant, Nathaly Hernández-Díaz and Martha Patricia Ramírez-Pinilla
(Universidad Industrial de Santander, Colombia).

Every analysis of the article is a numbered script in `scripts/`, to be run in the order given in `STEPS.md`. Each
script starts with a header (purpose, input, output, software environment, usage and the steps it depends on) and its
comments explain the choices made. Helper programs are in `scripts/utils/`; the helpers with non-trivial logic test
themselves (`--test`) at the start of each run. The tables written by each step, from which the numbers of the article
are taken, are in `reports/`, so a re-run can be compared with them.

## Software
The version of every program is listed in `SOFTWARE.md`, and the complete conda environments (every package and
version) are in `envs/`. `bash scripts/00_setup_environment.sh` creates them; each can also be created with
`conda env create -f envs/<name>.yml`.

## Data
- **RNA-seq reads of the two animals**: NCBI BioProject PRJNA1442790, SRA runs SRR37786084 (animal A2) and
  SRR37786083 (A3). These are the reads after trimming (Trimmomatic) and error correction (Rcorrector), the input of
  step 02. To download them:

  ```bash
  mkdir -p data/raw/rnaseq && cd data/raw/rnaseq
  for x in A2:SRR37786084 A3:SRR37786083; do
      a=${x%%:*}; r=${x#*:}
      prefetch "$r" && fasterq-dump --split-3 --seq-defline '@$sn' --qual-defline '+' "$r"
      pigz -c "${r}_1.fastq" > "ONI_${a}.TRIM_1P.cor.fq.gz"
      pigz -c "${r}_2.fastq" > "ONI_${a}.TRIM_2P.cor.fq.gz"
  done
  cd - && RAW_DIR=data/raw/rnaseq bash scripts/02_filter_reads.sh
  ```

  Step 02 removes the pairs that Rcorrector flagged as unfixable (2.1% of pairs) by the tag in the read header. If
  the SRA copy does not keep that tag, step 02 keeps those pairs; the original submitted files can be obtained from
  NCBI (SRA Cloud Data Delivery, original format).
- **Transcriptome assembly**: NCBI TSA (accession given in the article).
- **Public data**: every other data set (reference proteins and profiles, BUSCO lineages, onychophoran genomes,
  transcriptome shotgun assemblies and RNA-seq runs, UniProt proteomes) is downloaded by the steps themselves from the
  accessions listed in `docs/` (mainly steps 04, 15, 44 and 45), with the commands written in each script (NCBI
  E-utilities, NCBI datasets, the SRA open-data mirror with `fasterq-dump`, UniProt REST).
- **Data S1 of the article**: `Data_S1.tar.gz` in this repository (MD5 in `Data_S1.tar.gz.md5`): transcriptome ORFs,
  proteins and expression tables; extracted ortholog and BUSCO sequences; alignments before and after trimming; trees
  and branch-label files; HyPhy outputs (JSON) and per-gene background results; power simulations, AU tests and RELAX
  stability runs; LDLR-family data; AlphaFold2 models. Its `README.txt` describes every folder.

## Reproduce
1. Create the environments (see Software) and download the reads (see Data).
2. Run the steps in the order of `STEPS.md`; each step `NN_name.sh` writes `results/NN_name/`, a log in `logs/` (with
   the tool versions used) and its summary tables in `reports/`.
3. Random seeds are fixed in the scripts (IQ-TREE, ColabFold, simulations). Heavy steps state their requirements in
   the header: step 13 runs ColabFold on a GPU, and step 22 needs the NCBI FCS-GX database (about 2 TB; set its folder
   with `FCS_DB`). The thread counts are arguments of each script.

## Where each table and figure comes from

The steps whose outputs give each table and figure of the article (the plotting and table-formatting code is not included):

| Item | Content | Steps |
|---|---|---|
| Table 1 | Sequencing data and reference transcriptome | 02, 05, 06 |
| Table 2 | LLTP superfamily and lipophorin-receptor paralogs of the Andean transcriptome | 06-09, 44 |
| Table 3 | Predicted structure of the Vg segments | 13 |
| Table 4 | AU tests of the placement of onychophoran Vg | 11 |
| Table 5 | Selection tests on Vg and Hc (both designs) | 26, 29, 31, 42 |
| Fig. 1, Fig. 2 | LLTP trees A and B | 09, 10 |
| Fig. 3 | Expression per animal | 05 |
| Fig. 4 | Species tree, reproductive modes and test designs | 24, 29, 42 |
| Fig. 5 | RELAX results against the BUSCO background | 29, 31, 42 |
| Fig. S2 | Histology (images, not computed) | - |
| Fig. S1 | LDLR-family tree | 44, 45 |
| Table S1 | Public libraries re-assembled | 20-29, 40, 42 |
| Table S5 | RELAX power simulations | 34 |
| Table S2 | Reproductive modes (`docs/reproductive_modes.tsv`) | - |
| Table S4 | LDLR-family genes and selection on the receptor paralogs | 44, 46, 47 |
| Table S6 | Gene-length sensitivity | 43 |
| Table S3 | RELAX stability across optimizations and models | 48 |
| Data S1 | Alignments, trees, selection outputs, sequences, structures | `Data_S1.tar.gz` (this repository) |

## Licence
Code: MIT (`LICENSE`). Data tables and reports: CC BY 4.0 (`LICENSE-DATA`).

## Citation
See `CITATION.cff`. Please cite the article and this repository.
