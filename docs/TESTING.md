# Validation — onychophora-transcriptome-colombia

## Every step
- [ ] Tested first on one sample or a subset
- [ ] Log ends with "End NN_step" and no errors
- [ ] Every expected output exists and is not empty (`find results/NN_step -empty`)
- [ ] One output per input sample (file counts match)
- [ ] Numbers make sense (reads retained, lengths, % mapped…); unexpected ones are explained in LOGBOOK
- [ ] Valid format (FASTA/FASTQ/BAM/VCF/Newick readable by the next tool)

## Project-specific
- Mitogenome: ~14.5 kb, 13 PCGs + 22 tRNAs + 2 rRNAs, invertebrate mito code (table 5)
- Transcriptome: BUSCO (arthropoda/metazoa) completeness reported; contamination screened
