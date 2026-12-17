# Analysis steps

Run the steps in this order (`bash scripts/<step>`); each writes `results/<step>/`, a log in `logs/` and its summary tables in `reports/`. Usage and parameters are in the header of each script.

## 00_setup_environment.sh

- **Purpose:** Create (or update) every project conda environment defined in envs/.
- **Input:** envs/*.yml (environment name = file name)
- **Output:** one conda environment per envs/*.yml
- **Depends on:** —
- **Environment:** conda (or mamba) base

## 02_filter_reads.sh

- **Purpose:** Drop read pairs that Rcorrector flagged unfixable and strip its header tags.
- **Input:** $RAW_DIR/ONI_A{2,3}.TRIM_{1,2}P.cor.fq.gz: Trimmomatic + Rcorrector output, deposited in NCBI SRA as SRR37786084 (A2) and SRR37786083 (A3); RAW_DIR defaults to data/raw/rnaseq (MD5 checked against $RAW_DIR/../md5sums.txt when present)
- **Output:** results/02_filter_reads/ONI_A{2,3}_{1,2}.fq.gz, reports/02_filter_reads_summary.tsv
- **Depends on:** —
- **Environment:** none (coreutils, awk, pigz)

## 03_trinity_assembly.sh

- **Purpose:** De novo reference transcriptome of A2 + A3 pooled with Trinity 2.15.2. With a test tag (subset made by 02) it also checks library strandedness (examine_strand_specificity.pl).
- **Input:** results/02_filter_reads[/<tag>]/ONI_A{2,3}_{1,2}.fq.gz
- **Output:** results/03_trinity_assembly[/<tag>]/{Trinity.fasta, Trinity.longest.fasta, .gene_trans_map, ss_lib_type.txt}
- **Depends on:** 02_filter_reads
- **Environment:** conda "onychophora-transcriptome-colombia" (envs/onychophora-transcriptome-colombia.yml)

## 04_download_references.sh

- **Purpose:** Download every external reference once, atomically (.tmp then mv), with release info: Swiss-Prot, Pfam-A, BUSCO lineages, and the homolog queries of docs/homolog_queries.tsv (slime proteins; vitellogenin/LLTP proteins and Pfam HMMs); for the LLTP trees the UniProt LLTP proteins of docs/lltp_reference_taxa.tsv and the onychophoran genomes / TSA assemblies of docs/onychophora_datasets.tsv.
- **Input:** docs/homolog_queries.tsv, docs/lltp_reference_taxa.tsv, docs/onychophora_datasets.tsv
- **Output:** data/ref/{uniprot_sprot.fasta, Pfam-A.hmm, busco_downloads/, queries/, lltp_refs/, onychophora/, structures/}
- **Depends on:** —
- **Environment:** conda "onychophora-transcriptome-colombia", "onychophora-busco", "onychophora-phylo" (envs/)

## 05_assembly_qc.sh

- **Purpose:** Assembly QC and quantification: salmon per individual (TPM and % reads mapped), ExN50, BUSCO 6.1.0 (metazoa, arthropoda; odb12 and odb10) on the longest isoform per gene.
- **Input:** results/03_trinity_assembly[/<tag>]/, results/02_filter_reads/ (always the full filtered reads), data/ref/busco_downloads/ (04)
- **Output:** results/05_assembly_qc[/<tag>]/, reports/05_assembly_qc_summary.tsv (tag: in the output dir)
- **Depends on:** 03_trinity_assembly, 04_download_references
- **Environment:** conda "onychophora-transcriptome-colombia" and "onychophora-busco" (envs/)

## 06_transdecoder.sh

- **Purpose:** Predict ORFs/proteins with TransDecoder 7, retaining ORFs with Swiss-Prot (DIAMOND) or Pfam-A (hmmsearch) homology; default TransDecoder parameters otherwise.
- **Input:** results/03_trinity_assembly[/<tag>]/{Trinity.fasta, .gene_trans_map}, data/ref/ (04)
- **Output:** results/06_transdecoder[/<tag>]/Trinity.fasta.transdecoder.{pep,cds,gff3,bed}
- **Depends on:** 03_trinity_assembly, 04_download_references
- **Environment:** conda "onychophora-transcriptome-colombia" (envs/onychophora-transcriptome-colombia.yml)

## 07_homolog_search.sh

- **Purpose:** Find homologs of velvet worm slime proteins and vitellogenin / LLTP proteins: tblastn (SEG off and on) vs the assembly, blastp vs TransDecoder proteins, hmmsearch --cut_ga with the LLTP Pfam models; one row per hit with salmon TPM per individual.
- **Input:** results/03_trinity_assembly[/<tag>]/Trinity.fasta, results/06_transdecoder[/<tag>]/, results/05_assembly_qc[/<tag>]/salmon.isoform.TPM.not_cross_norm, data/ref/queries/ (04)
- **Output:** results/07_homolog_search[/<tag>]/, reports/07_homologs_{slime,lltp}.tsv (tag: in the output dir)
- **Depends on:** 03, 04, 05, 06
- **Environment:** conda "onychophora-transcriptome-colombia" (envs/onychophora-transcriptome-colombia.yml)

## 08_lltp_dataset.sh

- **Purpose:** Build the LLTP sequence set for the vitellogenin trees: our LLTP proteins, LLTP loci in the onychophoran genomes / TSA assemblies (miniprot), UniProt references (length >= 600 aa, CD-HIT 90% per taxon); domains with hmmsearch --cut_ga; Tree A region = Vitellogenin_N start .. TPR_Vitellogenin end.
- **Input:** results/06_transdecoder/Trinity.fasta.transdecoder.pep, results/07_homolog_search/lltp.hmmsearch.tsv, data/ref/{queries/lltp.*, lltp_refs/, onychophora/} (04), docs/{lltp_reference_taxa,onychophora_datasets}.tsv
- **Output:** results/08_lltp_dataset/{lltp_full.faa, treeA_region.faa, lltp_metadata.tsv}
- **Depends on:** 04, 06, 07; 20 (optional: phase-2 LLTPs)
- **Environment:** conda "onychophora-phylo" (envs/onychophora-phylo.yml)

## 09_lltp_tree.sh

- **Purpose:** ML tree of an LLTP sequence set: MAFFT L-INS-i, ClipKIT smart-gap, IQ-TREE 3 ModelFinder + UFBoot2 1000 + SH-aLRT 1000. Tree A = treeA_region (Vitellogenin_N..TPR); Tree B = Vg clade (later).
- **Input:** results/08_lltp_dataset/<set>.faa or the FASTA given as 3rd argument
- **Output:** results/09_lltp_tree/<set>/{<set>.aln.faa, <set>.trim.faa, iqtree.*}, reports/09_lltp_tree_<set>_placement.txt
- **Depends on:** 08_lltp_dataset
- **Environment:** conda "onychophora-phylo" (envs/onychophora-phylo.yml)

## 10_lltp_tree_robustness.sh

- **Purpose:** Robustness of the LLTP tree: (a) stricter trimming (ClipKIT gappy, 50% gap threshold) with the same model; (b) LG+C20+F+G PMSF site-heterogeneous model on the gappy50 alignment (8% gaps; the smart-gap one has 59%), guided by the gappy50 ML tree. Each tree gets the MTP-rooted placement report.
- **Input:** results/09_lltp_tree/<set>/{<set>.aln.faa, <set>.trim.faa, iqtree.treefile, iqtree.iqtree, names.tsv}
- **Output:** results/10_lltp_tree_robustness/<set>/{gappy50,pmsf_c20}/, reports/10_lltp_tree_robustness_<set>_*.txt
- **Depends on:** 09_lltp_tree
- **Environment:** conda "onychophora-phylo" (envs/onychophora-phylo.yml)

## 11_lltp_au_test.sh

- **Purpose:** AU test of the onychophoran Vg placement under the PMSF LG+C20 model of step 10: T1 = ML tree; T2 = OnyVg + arthropod Vg clade (species-tree congruent); T3 = OnyVg + tardigrade + nematode Vg; T4 = OnyVg + arthropod + tardigrade (panarthropod Vg). Constrained ML searches, then -au with 10,000 RELL.
- **Input:** results/10_lltp_tree_robustness/<set>/{gappy50/<set>.trim.faa, pmsf_c20/{iqtree.treefile, iqtree.sitefreq, iqtree.rooted_<outgroup>.treefile, names.tsv}} Sets: treeA_region (main AU test) and treeB_vg (full-length Vg superclade)
- **Output:** results/11_lltp_au_test/<set>/, reports/11_lltp_au_test_<set>.txt
- **Depends on:** 10_lltp_tree_robustness
- **Environment:** conda "onychophora-phylo" (envs/onychophora-phylo.yml)

## 12_lltp_treeB.sh

- **Purpose:** Tree B: full-length proteins of the Vg superclade of Tree A (PMSF tree, step 10), rooted on the lophotrochozoan Vgs; built with the same tree steps as Tree A (09 ML tree, 10 robustness).
- **Input:** results/10_lltp_tree_robustness/treeA_region/pmsf_c20/, results/08_lltp_dataset/lltp_full.faa
- **Output:** results/12_lltp_treeB/treeB_vg.faa; trees in results/09_lltp_tree/treeB_vg/ and results/10_lltp_tree_robustness/treeB_vg/; reports/0{9,10}_*treeB_vg*.txt
- **Depends on:** 08, 10 (Tree A)
- **Environment:** conda "onychophora-phylo" (envs/onychophora-phylo.yml)

## 13_vg_structure.sh

- **Purpose:** Structural integrity of the onychophoran Vg: AlphaFold2 via local ColabFold (GPU), per segment (N lipid-binding module, C VWD + CTCK), with MSAs from the public ColabFold MMseqs2 server, for our Vg, the E. broadwayi genome Vg and a tardigrade Vg; pLDDT per domain and US-align TM-scores vs Apis Vg (AlphaFold DB) and lamprey lipovitellin (1LSH).
- **Input:** results/08_lltp_dataset/{lltp_full.faa, work/all.domtbl}, data/ref/structures/ (04)
- **Output:** results/13_vg_structure/{targets.faa, colabfold/}, reports/13_vg_structure.tsv
- **Depends on:** 04, 08
- **Environment:** conda "onychophora-structure" (envs/onychophora-structure.yml)

## 14_sex_markers.sh

- **Purpose:** Try to infer the sex / reproductive state of A2 and A3 from marker expression (sex unknown).
- **Input:** results/05_assembly_qc/, results/06_transdecoder/, data/ref/uniprot_sprot.fasta
- **Output:** reports/14_sex_markers.txt
- **Depends on:** 05, 06
- **Environment:** none (system python3)

## 15_public_rnaseq_assembly.sh

- **Purpose:** assemble public onychophoran RNA-seq (docs/phase2_rnaseq.tsv) one run at a time: SRA download (NCBI AWS open-data mirror, ~12x faster than ENA here), fasterq-dump, fastp (defaults, paired), Trinity 2.15.2 unstranded (strandedness of public libraries unknown); PacBio Iso-Seq reads are used directly as transcripts. Only the final FASTA is kept per run; reads and Trinity work files are deleted to save disk.
- **Input:** docs/phase2_rnaseq.tsv
- **Output:** results/15_public_rnaseq/<run>.fna, reports/15_public_rnaseq_summary.tsv
- **Depends on:** —
- **Environment:** conda "onychophora-transcriptome-colombia" (envs/onychophora-transcriptome-colombia.yml)

## 15b_isoseq_redundancy.sh

- **Purpose:** Reduce the redundancy of the PacBio Iso-Seq read sets used as transcripts: 2.3 M redundant reads (4.9 + 3.5 GB) made BUSCO and miniprot impractically slow. CD-HIT-EST at 98% identity, local identity (-G 0) with the shorter sequence covered >= 95% (-aS 0.95), keeping the longest read per cluster. The original reads are kept as <run>.reads.fna; <run>.fna is replaced by the representatives so that steps 20/24-26 use them unchanged.
- **Input:** results/15_public_rnaseq/<run>.fna for the pacbio rows of docs/phase2_rnaseq.tsv
- **Output:** results/15_public_rnaseq/<run>.fna (representatives), <run>.reads.fna, reports/15b_isoseq_redundancy.tsv
- **Depends on:** 15
- **Environment:** conda "onychophora-phylo" (CD-HIT 4.8.1, seqkit)

## 20_phase2_lltp.sh

- **Purpose:** locate LLTP genes in the public onychophoran assemblies of step 15 as in step 08 (miniprot with the step-08 queries, greedy non-overlapping hits per transcript, hmmsearch --cut_ga with the LLTP models) and classify each hit by its best blastp match among our classified LLTPs (Vg DN206, MTP DN386, apoLp DN1190 / DN566) plus its domain architecture. Runs on the assemblies present; rerun when 15 has finished.
- **Input:** results/15_public_rnaseq/<run>.fna, docs/phase2_rnaseq.tsv, results/08_lltp_dataset/work/miniprot_queries.faa
- **Output:** results/20_phase2_lltp/, reports/20_phase2_lltp.tsv (one row per run and LLTP class)
- **Depends on:** 08, 15
- **Environment:** conda "onychophora-phylo" (miniprot, HMMER, seqkit) + "onychophora-transcriptome-colombia" (BLAST+)

## 22_fcs_decontamination.sh

- **Purpose:** Contamination screening of the Trinity assembly before TSA submission with NCBI FCS: FCS-adaptor (eukaryotic vector/adaptor screen) and FCS-GX (cross-species contamination, our taxid 2603755, the NCBI Taxonomy ID under which the Andean peripatid is registered), then `fcs.py clean`: all flags (gx_clean) and, for TSA, non-animal flags only (tsa_clean). Checks that none of the genes analysed in the article (Tables 2-3) is flagged. "setup" downloads the Singularity images and the FCS-GX database (~499 GB) to a data disk; "run" screens the assembly.
- **Input:** results/03_trinity_assembly/Trinity.fasta (03)
- **Output:** results/22_fcs/, reports/22_fcs_summary.tsv; database in $FCS_DB (symlink data/ref/fcs_gx_db)
- **Depends on:** 03
- **Environment:** Singularity/Apptainer (system), images fcs-gx.sif + fcs-adaptor.sif (NCBI FCS 0.5.5)

## 24_busco_species_tree.sh

- **Purpose:** Onychophoran species tree from BUSCO metazoa_odb10 single-copy genes. BUSCO is run on every data set of docs/species_tree_datasets.tsv not yet analysed (transcriptome mode; genome mode for the E. broadwayi genome); one data set per species (most single-copy BUSCOs); genes in >= 70% of species; MAFFT L-INS-i + ClipKIT smart-gap per gene; IQ-TREE 3 partitioned MFP+MERGE (rcluster 10), UFBoot 1000, gCF/sCF. Runs on the data sets present; rerun when step 15 has finished.
- **Input:** docs/species_tree_datasets.tsv, data/ref/onychophora/, results/15_public_rnaseq/, results/05, results/20
- **Output:** reports/24_busco_species_tree_{summary,nodes}.tsv, results/24_busco_species_tree/, reports/24_busco_species_tree.tsv
- **Depends on:** 04, 05, 15, 20
- **Environment:** conda "onychophora-busco" (BUSCO 6.1.0) + "onychophora-phylo" (MAFFT, ClipKIT, IQ-TREE 3)

## 25_hemocyanin_tree.sh

- **Purpose:** Orthology of onychophoran hemocyanin: arthropod hemocyanin superfamily tree (type-3 copper proteins: hemocyanins, phenoloxidases, hexamerins, pseudo-hemocyanins), built as the LLTP tree: UniProt references with Pfam Hemocyanin_M (PF00372) from the 27 reference taxa (>= 400 aa, CD-HIT 90% per taxon); our proteins with Hemocyanin_M (TransDecoder, longest per gene); other onychophorans (best data set per species of step 24) located with miniprot using our proteins; Hemocyanin_N/M/C domains by hmmsearch --cut_ga; MAFFT L-INS-i, ClipKIT smart-gap, IQ-TREE 3 (MFP, UFBoot 1000, SH-aLRT 1000).
- **Input:** results/06_transdecoder/, reports/24_busco_species_tree.tsv, docs/species_tree_datasets.tsv, docs/lltp_reference_taxa.tsv, data/ref/Pfam-A.hmm
- **Output:** results/25_hemocyanin_tree/, reports/25_hemocyanin_onychophora.tsv
- **Depends on:** 04, 06, 15, 24
- **Environment:** conda "onychophora-phylo"

## 26_ortholog_cds.sh

- **Purpose:** Ortholog CDS for the selection tests: for each gene of docs/selection_genes.tsv (Vg, hemocyanin, slime proteins and 2-AEP enzymes) and each species (best data set of step 24), miniprot (--gff) on every data set of the species with our protein as query; best-scoring model; CDS fetched and checked (no frameshift/stop, >= 50% of the query); orthology by reciprocal best hit: the translated CDS must hit the same Trinity gene first in our whole proteome (blastp). Our own CDS from TransDecoder.
- **Input:** docs/selection_genes.tsv, reports/24_busco_species_tree.tsv, docs/species_tree_datasets.tsv, 06
- **Output:** results/26_ortholog_cds/<gene>.cds.fna, reports/26_ortholog_cds.tsv
- **Depends on:** 06, 15, 24
- **Environment:** conda "onychophora-phylo" (miniprot, seqkit) + "onychophora-mitogenome" (samtools) + "onychophora-transcriptome-colombia" (BLAST+)

## 27_selection.sh

- **Purpose:** Selection tests within Peripatidae: foreground = placentotrophic Neopatida (stem + all branches), reference = Eoperipatus (lecithotrophic). Focal genes (step 26 orthologs: Vg, Hc, slime proteins, 2-AEP enzymes): codon alignment (protein MAFFT L-INS-i, back-translated), HyPhy RELAX, BUSTED (SRV + multiple hits), aBSREL; codeml M0, two-ratio, branch-site A and its null. Background control: RELAX on every BUSCO single-copy gene with >= MIN_TAXA Peripatidae including >= 1 Eoperipatus. Species tree of step 24 rooted between families and pruned per gene.
- **Input:** results/26_ortholog_cds/, results/24_busco_species_tree/, docs/reproductive_modes.tsv
- **Output:** results/27_selection/, reports/27_selection.tsv
- **Depends on:** 24, 26
- **Environment:** conda "onychophora-selection" (HyPhy 2.5.103, PAML 4.10.10) + "onychophora-phylo" (MAFFT, Biopython) + "onychophora-figures" (ape) + "onychophora-transcriptome-colombia" (GNU parallel)

## 28_erowelli_sex_expression.sh

- **Purpose:** Vg expression in a yolk-producing onychophoran by sex: Euperipatoides rowelli whole-organism female (SRR1946792) and male (SRR1946791) RNA-seq (i5K; ENA labels them WGS/GENOMIC, but 53% of a 200k-read sample maps to the E. rowelli transcriptome and the study title is "RNAseq": RNA-seq, 2026-11-18). salmon 1.10.3 against the E. rowelli TSA GKOI (best E. rowelli data set, contains the complete Vg); TPM of the LLTP genes (step 08 coordinates) and of the hemocyanin-like contig (blastn of our Hc CDS), with their rank among all transcripts.
- **Input:** SRA runs (NCBI AWS mirror, to data/raw/public/), data/ref/onychophora/GKOI.fna, results/08_lltp_dataset/
- **Output:** results/28_erowelli_sex_expression/, reports/28_erowelli_sex_expression.tsv
- **Depends on:** 04, 08, 26
- **Environment:** conda "onychophora-transcriptome-colombia" (salmon 1.10.3, BLAST+)

## 29_selection_crossfamily.sh

- **Purpose:** Main selection analysis (step 27 = within-Peripatidae sensitivity analysis): both families, test = placentotrophic Neopatida (P), reference = yolky/oviparous taxa (V, O: Eoperipatus and Peripatopsidae), nuisance = matrotrophic taxa (M) and branches mixing groups (the deep branch between families, root). Focal genes (step 26): HyPhy RELAX (test FG vs reference REF), BUSTED (SRV + multiple hits) and aBSREL on FG; codeml M0 for branch dS (saturation of the deep branch). Background: RELAX on every BUSCO single-copy gene of the step-24 matrix with >= 3 FG and >= 2 REF taxa.
- **Input:** results/26_ortholog_cds/, results/24_busco_species_tree/, docs/reproductive_modes.tsv
- **Output:** results/29_selection_crossfamily/, reports/29_selection_crossfamily.tsv, reports/29_deep_branch_dS.tsv
- **Depends on:** 24, 26, 27 (rooted species tree)
- **Environment:** as step 27

## 31_omega_background.sh

- **Purpose:** Absolute strength of selection: is Vg under purifying selection, not only "not relaxed"? From the step-29 RELAX fits (no new runs): dN/dS of the test (placentotrophic) and reference branches under MG94xREV with separate rates per branch set, and the share of codons in the omega < 1 class of the RELAX alternative model, for Vg, Hc and every BUSCO background gene; percentile of each focal value in the background. Also the global codeml M0 omega of the focal genes.
- **Input:** results/29_selection_crossfamily/{focal,background}/*/relax.json, focal/*/codeml_M0/out.txt
- **Output:** reports/31_omega_background.tsv, reports/31_omega_background_summary.tsv
- **Depends on:** 29
- **Environment:** system python3 (standard library)

## 34_relax_power.sh

- **Purpose:** Power of RELAX to detect relaxed selection on vitellogenin. Parametric simulations of the Vg data (utils/relax_power.py, pyvolve): real tree, branch lengths, codon frequencies, GTR rates, missing-data pattern and the three-class omega distribution of the RELAX null fit; test branches get omega^k for true k in 1 (null), 0.9, 0.8, 0.7, 0.5, 0.3. Each replicate is analysed with HyPhy RELAX exactly as in step 29. (1) calibration: 4 replicates at k = 1 give the factor that converts HyPhy branch lengths to pyvolve units (real tree length / refitted tree length); (2) N replicates per k; (3) power (p < 0.05 and k < 1), false positives at k = 1, median estimated k, and the share of replicates whose estimated k reaches the observed k (1.17), an approximate test of each true k against the data.
- **Input:** results/29_selection_crossfamily/focal/Vg/{relax.json,aln.aln.fasta,tree_hyphy.nwk}
- **Output:** results/34_relax_power/, reports/34_relax_power.tsv, reports/34_relax_power_calibration.tsv
- **Depends on:** 29
- **Environment:** conda "onychophora-sim" (envs/onychophora-sim.yml), "onychophora-selection" (HyPhy), GNU parallel

## 38_site_elevation.sh

- **Purpose:** Elevation of the collection site from digital elevation models: SRTM 30 m and ASTER 30 m (OpenTopoData public API) and Open-Elevation, for the collection site of A2 and A3 (Hacienda El Roble, Mesa de Los Santos; GPS). Reported elevation = median of the three models, rounded to 10 m.
- **Input:** coordinates below (decimal degrees, WGS84)
- **Output:** reports/38_site_elevation.tsv
- **Depends on:** —
- **Environment:** system python3 (standard library); internet access to api.opentopodata.org and api.open-elevation.com

## 40_review_checks.sh

- **Purpose:** Checks requested in the co-author review of 2026-12-01: (1) cricket contamination of A2 (fed live crickets for 10 days): are transcripts that FCS-GX assigned to insects biased towards A2, and where does the apolipophorin DN1190 (TPM 389 in A2 vs 209 in A3) fall in the LLTP tree (step 09)? (2) origin of the E. rowelli TSA GKOI01 (whose Vg has TPM 0 in the whole-body libraries of step 28): tissue, sex and stage from the GenBank record; (3) tissue, sex and stage of the public RNA-seq libraries (ENA metadata); (4) LLTP genes located in the fragmented E. rowelli genome (step 08).
- **Input:** results/22_fcs/gx/*.fcs_gx_report.txt, results/05_assembly_qc/salmon.isoform.TPM.not_cross_norm, results/09_lltp_tree/treeA_region/iqtree.treefile, results/08_lltp_dataset/lltp_metadata.tsv, docs/phase2_rnaseq.tsv; NCBI E-utilities and ENA portal (network)
- **Output:** reports/40_review_checks.txt, reports/40_public_library_metadata.tsv
- **Depends on:** 05, 08, 09, 22
- **Environment:** system python3; conda "onychophora-phylo" (DendroPy)

## 42_selection_reduced_yolk.sh

- **Purpose:** Second test/reference design (co-author review): the prediction concerns the reduction of yolk, not the placenta itself, and yolk was reduced independently in the matrotrophic Peripatopsidae of South Africa and Chile. Test branches = every reduced-yolk lineage, placentotrophic (mode P) and matrotrophic (mode M), each with its stem and internal branches; reference = yolky lineages (V, O), as in step 29; branches joining groups unlabelled. Same alignments, rooted species tree and HyPhy settings as step 29: RELAX, BUSTED (SRV + multiple hits) and aBSREL on the test branches for Vg and Hc; RELAX on every BUSCO background gene with >= 3 test and >= 2 reference taxa.
- **Input:** docs/reproductive_modes.tsv (yolk column: yolky / little or no yolk / yolkless), results/29_selection_crossfamily/{species_rooted.nwk, focal/{Vg,Hc}/aln.aln.fasta, background/*/aln.aln.fasta}
- **Output:** results/42_selection_reduced_yolk/, reports/42_selection_reduced_yolk.tsv, reports/42_*_background.tsv
- **Depends on:** 29
- **Environment:** as step 29 (onychophora-selection: HyPhy 2.5.103; onychophora-phylo: python, DendroPy)

## 43_length_sensitivity.sh

- **Purpose:** Does gene length bias the comparison of Vg with the BUSCO background?. Longer alignments give more power and less noisy estimates of RELAX k, and most BUSCO genes are shorter than Vg. From the existing RELAX fits (no new runs), for both designs (steps 29 and 42): alignment length in codons of Vg, Hc and every background gene; Spearman correlation of length with |log10 k| (estimate noise) and with p; share of background genes with p < 0.05 by length tercile; and the percentile of the Vg and Hc k among background genes of similar length (0.5-2 times the focal length) next to the percentile among all genes.
- **Input:** results/{29_selection_crossfamily,42_selection_reduced_yolk}/{focal,background}/*/{aln.aln.fasta,relax.json}
- **Output:** reports/43_length_sensitivity.tsv
- **Depends on:** 29, 42
- **Environment:** system python3 (standard library)

## 44_vg_receptor.sh

- **Purpose:** The vitellogenin receptor (co-author request). Vg is taken up by oocytes through a receptor of the low-density lipoprotein receptor (LDLR) family: in insects and crustaceans a "yolkless"-type receptor with two clusters of ligand-binding (LDLa) repeats, in vertebrates (VLDLR) and nematodes (RME-2) a receptor with a single cluster. (1) LDLR-family proteins of the Andean proteome: >= 2 LDLa (Pfam Ldl_recept_a) and >= 1 YWTD (Ldl_recept_b) repeats, longest ORF per gene, LDLa clusters (repeats closer than 100 aa), expression. (2) The same family in the E. broadwayi genome and the TSA of Principapillatus hitoyensis and Euperipatoides rowelli (miniprot, queries = Andean candidates + insect and mite Vg receptors). (3) Phylogeny of the family with UniProt references (VgR of insects, crustaceans and a mite; insect lipophorin receptors; human LDLR, VLDLR, LRP8, LRP1, LRP2, LRP4, LRP6 and SorLA; chicken VLDLR, the avian VgR; C. elegans RME-2; Drosophila LRP4): MAFFT L-INS-i, ClipKIT smart-gap, IQ-TREE 3 (ModelFinder, 1,000 SH-aLRT and UFBoot).
- **Input:** results/06_transdecoder/Trinity.fasta.transdecoder.pep, results/05_assembly_qc/salmon.gene.TPM.not_cross_norm, data/ref/Pfam-A.hmm, data/ref/onychophora/{GCA_028023455.1,GKOF-GKOP,GJKN,GJKO}.fna; UniProt (network)
- **Output:** results/44_vg_receptor/, reports/44_vg_receptor.tsv, reports/44_vg_receptor_placement.txt
- **Depends on:** 05, 06
- **Environment:** conda "onychophora-transcriptome-colombia" (HMMER), "onychophora-phylo" (miniprot, MAFFT, ClipKIT, IQ-TREE 3, DendroPy)

## 45_vgr_tardigrades.sh

- **Purpose:** Is the absence of a yolkless-type Vg receptor in onychophorans (step 44) shared with their closest Vg relatives, the tardigrades?. LDLR-family proteins (>= 2 LDLa and >= 1 YWTD repeats, >= 600 aa) of the reference proteomes of Hypsibius exemplaris (UP000192578) and Ramazzottius varieornatus (UP000186922) are added to the step-44 data set, and the family tree is re-inferred with the same settings; the placement of every tardigrade and onychophoran sequence is reported.
- **Input:** results/44_vg_receptor/{family.faa,ldlr.hmm}; UniProt proteomes (network)
- **Output:** results/45_vgr_tardigrades/, reports/45_vgr_tardigrades_placement.txt
- **Depends on:** 44
- **Environment:** conda "onychophora-transcriptome-colombia" (HMMER), "onychophora-phylo" (MAFFT, ClipKIT, IQ-TREE 3, DendroPy)

## 46_lpr_selection.sh

- **Purpose:** Selection on the two lipophorin-receptor paralogs of onychophorans (LpR-a, TRINITY_DN166_c1_g2; LpR-b, DN166_c1_g1; 54% identity), the most plausible Vg receptors of the group (step 44). In parasitoid wasps that lost Vg, most species also lost the Vg receptor and some show relaxed selection on it (Zhao et al. 2025). Orthologous CDS are extracted with the procedure of step 26 (tag "receptor", so the genes of the main screen are unchanged); codon alignment, species tree and branch labels of steps 29 (main design) and 42 (reduced-yolk design); HyPhy RELAX, BUSTED (SRV + multiple hits) and aBSREL on the test branches, and whole-tree BUSTED; percentile of k in the BUSCO background of each design.
- **Input:** docs/selection_genes_receptor.tsv; results/29_selection_crossfamily/{species_rooted.nwk,fg.txt,ref.txt, names.tsv,background}; results/42_selection_reduced_yolk/{fg.txt,ref.txt,background}
- **Output:** results/26_ortholog_cds_receptor/, results/46_lpr_selection/<gene>/, reports/46_lpr_selection.tsv
- **Depends on:** 26, 29, 42, 44
- **Environment:** as steps 26 and 29

## 47_receptor_architecture.sh

- **Purpose:** Two checks on the Vg-receptor results. (1) Domain architecture of the reference receptors, the tardigrade LDLR-family proteins and the Andean candidates: length, ligand-binding (Pfam Ldl_recept_a) and YWTD (Ldl_recept_b) repeats, and LDLa clusters (repeats closer than 100 aa, as step 44), with the step-45 placement; do the tardigrade models in the yolkless-type clade have its two-cluster architecture? (2) Amino-acid identity between the two Andean lipophorin-receptor paralogs (DN166_c1_g1, DN166_c1_g2; MAFFT L-INS-i, identity over aligned positions where neither has a gap).
- **Input:** results/44_vg_receptor/{refs.faa,andean_candidates.faa,ldlr.hmm}; results/45_vgr_tardigrades/ tardigrade_candidates.faa; reports/45_vgr_tardigrades_placement.txt
- **Output:** results/47_receptor_architecture/, reports/47_receptor_architecture.tsv, reports/47_lpr_paralog_identity.txt
- **Depends on:** 44, 45
- **Environment:** conda "onychophora-transcriptome-colombia" (HMMER), "onychophora-phylo" (MAFFT)

## 48_relax_stability.sh

- **Purpose:** Is the RELAX estimate of k stable across optimizations?. Two runs of the same LpR-a data gave k = 1.03 and k = 0.28 (the second with a class of omega > 1000 on < 1% of sites), so RELAX is rerun for the focal genes (Vg, Hc, LpR-a) in both designs with 10 random starting points per run and three replicate runs; the fit with the highest likelihood of the alternative model is reported, with the range of k and LRT p over the replicates and the original run of steps 29, 42 and 46. Because the low-k fit of LpR-a acts only on that rare high-omega class, the same runs are repeated with synonymous rate variation and multiple-nucleotide substitutions (--srv Yes --multiple-hits Double+Triple), the model of BUSTED[S]+MH, which absorbs high-omega artifacts from multi-nucleotide changes (Lucaci et al. 2021).
- **Input:** results/29_selection_crossfamily/focal/{Vg,Hc}, results/42_selection_reduced_yolk/focal/{Vg,Hc}, results/46_lpr_selection/LpR-a/{main,reduced_yolk}
- **Output:** results/48_relax_stability/<gene>/<design>/{rep<N>,srv_mh_rep<N>}.json, reports/48_relax_stability.tsv
- **Depends on:** 29, 42, 46
- **Environment:** conda "onychophora-selection" (HyPhy 2.5.103), "onychophora-transcriptome-colombia" (GNU parallel)

