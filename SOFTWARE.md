# Software and versions

Versions are those of the exported conda environments in `envs/`; the environment (file `envs/onychophora-<name>.yml`) is given in parentheses. Install them with `bash scripts/00_setup_environment.sh`, or create each environment with `conda env create -f envs/<name>.yml`.

| Program | Version (environment) |
|---|---|
| ape (R) | 5.8_1 (figures, selection, transcriptome-colombia) |
| Biopython | 1.81 (mitogenome); 1.85 (structure); 1.88 (busco, phylo, sim) |
| BLAST+ | 2.17.0 (busco, mitogenome, transcriptome-colombia) |
| Bowtie 2 | 2.5.5 (mitogenome, transcriptome-colombia) |
| BUSCO | 6.1.0 (busco) |
| CD-HIT | 4.8.1 (phylo) |
| ClipKIT | 2.14.0 (phylo) |
| ColabFold | 1.6.3 (structure) |
| DendroPy | 5.1.3 (busco, phylo) |
| DIAMOND | 2.2.8 (busco, proovframe, transcriptome-colombia) |
| fastp | 0.24.3 (transcriptome-colombia) |
| GNU parallel | 20260922 (transcriptome-colombia) |
| HMMER | 3.4 (busco, mitogenome, phylo, transcriptome-colombia) |
| HyPhy | 2.5.103 (selection) |
| IQ-TREE | 3.1.4 (mitogenome, phylo) |
| JAX | 0.5.3 (structure) |
| MAFFT | 7.526 (busco, mitogenome, phylo, transcriptome-colombia) |
| minimap2 | 2.31 (mitogenome, proovframe) |
| miniprot | 0.18 (busco, phylo) |
| MMseqs2 | 18.8cc5c (structure) |
| NCBI datasets | 18.41.0 (phylo) |
| NumPy | 2.2.6 (structure); 2.3.5 (busco); 2.4.6 (mitogenome); 2.5.4 (phylo, transcriptome-colombia); 2.5.5 (sim) |
| PAML | 4.10.10 (selection) |
| pandas | 2.3.3 (structure); 3.1.1 (busco) |
| pigz | 2.8 (mitogenome) |
| proovframe | 0.9.7 (proovframe) |
| Python | 3.10.22 (structure); 3.11.18 (mitogenome); 3.12.16 (sim); 3.13.16 (busco); 3.15.0 (transcriptome-colombia); 3.15.2 (phylo) |
| R | 4.4.3 (figures); 4.5.2 (transcriptome-colombia); 4.5.3 (mitogenome, selection) |
| salmon | 1.10.3 (transcriptome-colombia) |
| SAMtools | 1.24 (busco, mitogenome, transcriptome-colombia) |
| SciPy | 1.15.3 (structure); 1.17.1 (mitogenome); 1.18.1 (sim) |
| SeqKit | 2.14.0 (mitogenome, phylo, proovframe, structure, transcriptome-colombia) |
| SRA Toolkit | 3.4.1 (mitogenome, transcriptome-colombia) |
| TransDecoder | 7.0.0 (transcriptome-colombia) |
| Trinity | 2.15.2 (transcriptome-colombia) |

Outside conda:

- NCBI Foreign Contamination Screen, FCS-GX and FCS-adaptor 0.5.5 (Singularity/Apptainer images; step 22).
- Read trimming and error correction before deposition in SRA: Trimmomatic and Rcorrector (the deposited reads are their output; step 02).
